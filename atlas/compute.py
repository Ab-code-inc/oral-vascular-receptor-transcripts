"""Run all analyses and write the results to a single workbook."""
from pathlib import Path
import runpy
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from models import using_counts
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.hyperlink import Hyperlink
import pandas as pd

groups = {
    "Endothelial RNA": ["Atlas_restrictions", "Endothelial_units", "Depth_summary", "Depth_by_unit",
                         "Capture_bounds", "Endothelial_thresholds", "Endothelial_marker_sensitivity",
                         "Paired_detection", "Paired_Wilcoxon"],
    "Vessel wall": ["Vessel_wall","Vessel_wall_pairs","Mural_depth","Class_by_cohort","Class_by_unit",
                    "Within_unit_class_rates","Mural_sensitivity","Class_leave_one_unit_out"],
    "Tissue contrasts": ["Discovery_origins", "Fibroblast_ADM", "Mural_groups", "Mural_Wilcoxon",
                         "Pulp_detection", "Pulp_origins", "Coronary_control"],
    "Contractile phenotype": ["Contractile_cohorts","Contractile_slopes","Contractile_effects","Marker_count"],
    "Library chemistry": ["Kit", "Disease_direction", "Disease_coefficients",
                          "Endothelial_discovery", "Replication_all", "Replication_no_smokers"],
    "Vascular phenotypes": ["Arterial_and_mural_markers","Joint_detection","Matching","Within_donor",
                             "Disease_and_ACKR1","Cell_assignment","Marker_selection","Donor_expression","Donor_transcriptome"],
    "Exploratory tests": ["Vessel_family","Mural_family","Phenotype_family","Endothelial_family",
                           "Consistent_markers", "Marker_screen"],
    "Assays and calibration": ["Protein_benchmark","Protein_predictions","Assay_control","Assay_signs",
                               "Calibration","Calibration_predictions"],
}

notes = {
    "Endothelial RNA": "The gingiva category includes periodontal samples. Units have ≥20 endothelial cells and may include unresolved libraries. RNA co-detection cannot establish receptor assembly.",
    "Vessel wall": "Within-sample comparisons. Differences in percentage points. The higher count threshold is a sensitivity analysis.",
    "Tissue contrasts": "Adult pulp, periodontal tissue and a coronary positive control. Coronary depth matching uses 20 seeded repetitions.",
    "Contractile phenotype": "Exploratory within-donor slopes. The direction is informative only when both phenotype and detection vary.",
    "Library chemistry": ("Models refitted from counts with R." if using_counts else "Models read from full gene-level estimates.") + " BH adjustment precedes the intersection of discovery and replication genes.",
    "Vascular phenotypes": "Exploratory analyses. Changes in RNA detection do not measure vessel loss, receptor function or drug response.",
    "Exploratory tests": "The marker screen uses sign counts and residual correlations. Blank adjusted P values denote descriptive analyses or tests outside the specified family.",
    "Assays and calibration": "Held-out protein benchmarks and parent-linked assay and calibration contrasts. Shared parents limit independence.",
}
colors = ["173852","205463","236455","34546B","4C526E","26596A","37516A","476155"]

details = {
    "Donor_expression": "Eleven genes from Donor_transcriptome. BH correction includes all genes in each definition and method.",
    "Donor_transcriptome": ("Refitted donor models." if using_counts else "Stored donor-model estimates.") + " Periodontitis minus control, adjusting for cohort and library chemistry. Limits are voom 95% confidence intervals.",
    "Endothelial_discovery": "Periodontitis minus control without and with adjustment for chemistry. The chemistry coefficient compares v3 with v2 at fixed disease status.",
    "Replication_all": "Periodontitis minus control adjusted for cohort, including smokers. All tested genes are shown.",
    "Replication_no_smokers": "The same model excluding the active-smoking group, with expression filtering repeated.",
    "Marker_screen": "All eligible gene–anchor tests. Study 2 is GSE283882 and study 3 is GSE299838. Follow-up FDR is evaluated only after discovery screening.",
    "Matching": "Differences in percentage points over weighted case–control pairs. Pairs share donors.",
    "Joint_detection": "Stratified permutations keep all measurements for a donor together. Percentages refer to captured cells.",
    "Within_donor": "Log-transformed CPM differences summarize marker contrasts within donors. Sign tests omit ties.",
    "Calibration": "Predictions hold out each mutation background or scaffold family in turn. The baseline is the corresponding training mean.",
    "Protein_benchmark": "GPCRs form the cross-validation groups. The two endpoint sets overlap.",
    "Capture_bounds": "One-sided binomial upper limits and hypothetical capture multipliers provide a sensitivity analysis.",
}
def prepare(sheet, labels, widths, color, rows):
    sheet.freeze_panes = "B2"
    sheet.sheet_properties.tabColor = color
    sheet.auto_filter.ref = f"A1:{get_column_letter(len(labels))}{rows+1}"
    sheet.row_dimensions[1].height = 36
    for i, width in enumerate(widths, 1):
        sheet.column_dimensions[get_column_letter(i)].width = width
    cells = []
    for text in labels:
        c = WriteOnlyCell(sheet, value=text)
        c.fill = PatternFill("solid", fgColor=color)
        c.font = Font(name="Calibri", size=11, color="FFFFFF", bold=True)
        c.alignment = Alignment(vertical="center", wrap_text=True)
        cells.append(c)
    sheet.append(cells)


def value_cell(sheet, value):
    if pd.isna(value) or value == "":
        return None
    if isinstance(value, float) and not value.is_integer():
        cell = WriteOnlyCell(sheet, value=value)
        cell.number_format = "0.000E+00" if abs(value) < .0001 else "0.0000##"
        return cell
    if isinstance(value, str) and value.startswith("="):
        cell = WriteOnlyCell(sheet, value=value)
        cell.data_type = "s"
        return cell
    return value


def write_results():
    book = Workbook(write_only=True)
    book.properties.creator = "Oral vascular receptor atlas"
    index = book.create_sheet("Results")
    index.sheet_view.showGridLines = False
    prepare(index, ["Analysis", "Results table", "Rows", "Interpretation"],
            [27, 41, 10, 78], colors[0], sum(map(len,groups.values())))
    row = 1
    for (group, tables), color in zip(groups.items(), colors, strict=True):
        for j, table in enumerate(tables):
            df = pd.read_csv(Path("results") / (table + ".csv"), keep_default_na=False)
            sheet = book.create_sheet(table)
            widths = []
            for col in df.columns:
                data = df[col]
                if data.dtype.kind in "OUS" and col != "gene":
                    numeric = pd.to_numeric(data, errors="coerce")
                    if numeric.notna().any() and ((data == "") | numeric.notna()).all():
                        df[col] = numeric
                longest = max(len(col), int(df[col].astype(str).str.len().max()))
                widths.append(min(48,max(15,longest+4)))
            prepare(sheet, df.columns, widths, color, len(df))
            for data in df.itertuples(index=False, name=None):
                sheet.append([value_cell(sheet, v) for v in data])
            row += 1
            text = notes[group] if j == 0 else details.get(table)
            entry = [WriteOnlyCell(index,value=v) for v in (group, table, len(df), text)]
            entry[1].hyperlink = Hyperlink(ref=f"B{row}", location=f"'{table}'!A1", display=table)
            entry[1].font = Font(name="Calibri", size=11, color=color, underline="single")
            if text:
                index.row_dimensions[row].height = 65
                entry[3].alignment = Alignment(wrap_text=True, vertical="center")
            if j == 0:
                for cell in entry:
                    cell.fill = PatternFill("solid", fgColor="E5F0F3")
            index.append(entry)
    book.save("CGRP_results.xlsx")


if __name__ == "__main__":
    for filename in ["atlas", "thresholds", "depth", "contractile", "tissues", "vascular"]:
        print("Calculating", filename, flush=True)
        runpy.run_path(filename + ".py", run_name="__main__")
    print("Writing results", flush=True)
    write_results()
