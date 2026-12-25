# Ambient RNA sensitivity analysis

The study compared endothelial co-detection of CALCRL with each RAMP in 63 samples with integer counts. The same cells were used for each model. The remaining sample, GSE185222, had a log-normalised matrix. Its source study reported prior [SoupX correction](https://doi.org/10.3389/fdmed.2021.806294). It is included in the ten-cohort primary analysis and excluded from these fits.

## Check the estimates

Use Python 3.12 with NumPy 2.5.4, pandas 3.1.1 and openpyxl 3.1.5. From the directory containing this script, supply both intact ZIPs and a new output directory. Adjust the paths as needed. Each wildcard must match one archive.

```sh
python3 -B check.py /path/to/*Supplementary_Data.zip /path/to/*Supplementary_Software.zip results
```

The check recounts the unadjusted endothelial events from the selected cell counts in Supplementary Software. It then uses the aggregate counts in `09_Ambient_RNA/events.csv` to recalculate percentages, paired differences and sample medians. It checks both DecontX sheets in D1 and writes four CSV tables. This step does not refit the model.

Each row of the count table identifies a sample, cell population and model. The denominator is `cells`. `RAMP1` counts cells positive for RAMP1. `pair1`, `pair2` and `pair3` count cells with CALCRL and the indicated RAMP. `triple` counts cells with CALCRL, RAMP2 and RAMP3. The number with CALCRL and either RAMP2 or RAMP3 is pair2 + pair3 − triple.

- `endothelial` covers all 54,897 eligible endothelial cells across nine cohorts.
- `paired_ec` and `paired_mural` are the linked populations at observed depth. The comparison covers 29 gingival donors, 11 healthy pulp donors and three separate pulpitis samples (X01–X03). The linked gingival subset differs from the complete endothelial series. For RAMP1 alone and CALCRL with RAMP1, positive differences favour mural cells. For CALCRL with either RAMP2 or RAMP3, positive differences favour endothelial cells.
- `raw` uses unadjusted counts. `separate` uses the original broad cell classes. `grouped` assigns endothelial and mural cells to one vascular class for model fitting only. The three pulpitis samples were assessed separately using the original classes only.

## Refit from full matrices

The optional refit requires the original gene-wide counts and matched cell assignments. The selected genes in the software archive alone are insufficient. Use R 4.6.1 with Matrix 1.7-5 and Bioconductor decontX 1.12.1. Only load trusted local inputs.

Prepare one .rds file per capture library, with 66 libraries for the 63 primary samples and three for pulpitis. Each file contains a list with the following fields.

- `unit_key` is a single character string matching the sample code in D1. Libraries belonging to the same donor share a code. X01–X03 follow ascending accession order for GSE280528.
- `counts` is a gene-by-cell dgCMatrix of nonnegative integer counts, using all retained cell classes and genes. Use unique gene symbols and cell names. Preserve the original cell order and the order of genes within each library. Resolve duplicate features before subsetting and retain the first occurrence of each target symbol.
- `cells` is a data frame with row names identical to the matrix column names. The character column `cell_class` gives the original broad labels, including Endothelial and Mural. The logical column `paired` is true for cells included in the linked vascular comparison. All other cells still contribute to model fitting.

The primary inputs are GSE164241 with GSE152042, GSE171213, GSE266897, GSE283882, GSE299838, GSE146123, GSE164157, GSE224676 and GSE274562. Use the discovery annotations supplied by L. Liu, based on [Liu et al.](https://doi.org/10.1177/00220345221099442). Preserve the study's eligibility and barcode matches. The full annotated objects and the barcode crosswalk are not distributed here.

```sh
Rscript --vanilla refit.R libraries refitted.csv
python3 -B check.py /path/to/*Supplementary_Data.zip /path/to/*Supplementary_Software.zip refit-results --refit refitted.csv
```

Each library is fitted separately with seed 12345 and supplied labels, without an empty-droplet matrix. Corrected counts are rounded to the nearest integer before applying the one-count rule. Event counts are summed across repeat libraries before calculating percentages. Each sample contributes equally to each median. Model-based correction can also remove genuine low-level expression. It cannot establish where each RNA molecule originated.

The method was described by [Yang et al., Genome Biology (2020)](https://doi.org/10.1186/s13059-020-1950-6). See the [Bioconductor manual](https://bioconductor.org/packages/release/bioc/manuals/decontX/man/decontX.pdf) for the count estimates.
