"""Replay the numerical analyses using separate input files."""
import argparse
import csv
import hashlib
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
CORE_HASHES = frozenset((
    "3f9ed96e7650e445f71b749f1ff18d6ae6250cc0e32913e7eeabefb75370e76f",
    "71c04533f9b085b5de741c8f33379ee32731879bf2d4eca8b9ae3cd8bcda7ed9",
    "ca47668ae334a005ba04b8efa2ebf0be5ba696ecc2e283f6a9dad93e8accb4b4",
))

def run(folder, script, *args):
    program = ["Rscript", "--vanilla"] if str(script).endswith(".R") else [sys.executable, "-B"]
    subprocess.run([*program, str(script), *map(str, args)], cwd=folder, check=True)

def take(archive, name, dest):
    dest.parent.mkdir(exist_ok=True, parents=True)
    with archive.open(name) as source, dest.open("xb") as output:
        shutil.copyfileobj(source, output)

def atlas(args):
    """Use only numeric inputs from the original archive and local source code."""
    target = args.output
    nested = "oral-vascular-receptor-atlas/analysis.zip"
    with ZipFile(args.inputs) as supplied:
        data = supplied.read(nested) if nested in supplied.namelist() else args.inputs.read_bytes()
    if hashlib.sha256(data).hexdigest() not in CORE_HASHES:
        raise ValueError("Unrecognised analysis inputs")
    shutil.copytree(ROOT / "atlas", target, ignore=shutil.ignore_patterns("__pycache__"))
    with ZipFile(io.BytesIO(data)) as source:
        for name in source.namelist():
            if name.startswith("inputs/") or name in ("linkage.json", "provenance.csv"):
                take(source, name, target / name)
    with (target / "provenance.csv").open(encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source):
            path = target / "inputs" / row["input"]
            if hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
                raise ValueError("Incorrect atlas input " + path.name)
    if args.refit:
        run(target, "refit.R")
    run(target, "compute.py")
    with ZipFile(target / "CGRP_results.xlsx") as result:
        if result.testzip() is not None:
            raise ValueError("Unreadable results workbook")

def panel(args):
    """Replay paired profiles, assay contrasts, receptor controls and overlap."""
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    d5 = out / "d5"
    with ZipFile(args.data) as z:
        prefix = "D5_Additional_source_tables/"
        for name in z.namelist():
            if name.startswith(prefix) and name.endswith(".csv"):
                path = d5 / name[len(prefix):]
                if not path.resolve().is_relative_to(d5):
                    raise ValueError("Unexpected data path")
                take(z, name, path)
    wall = out / "vessels"
    shutil.copytree(ROOT / "vessels", wall, ignore=shutil.ignore_patterns("__pycache__"))
    with ZipFile(args.software) as z:
        prefix = "07_Vessel_wall_checks/"
        for item in ["depth/paired.csv", "depth/summary.csv", "depth/paired_deposited.csv",
                     "depth/summary_deposited.csv", "atlas/paired_counts.csv", "atlas/summary.csv",
                     "atlas/reference_counts.csv"]:
            take(z, prefix + item, wall / item)
        take(z, "05_Vascular_revision/workflows/validation/inputs/design.csv", out / "design.csv")
        for item in ("endog_mfi.csv", "endog_well_info.csv"):
            take(z, "02_Bead_assay/" + item, out / "beads" / item)
    run(out, ROOT / "assays/check.py", d5, out / "estimates", out / "design.csv")
    reference = ["--reference", args.reference] if args.reference else []
    run(out, ROOT / "paired/paired_check.py", args.data, "--output", out / "paired", *reference)
    run(out, ROOT / "paired/endothelial_overlap.py", args.data, args.software, "--out", out / "overlap")
    run(wall, "check.py", args.data)
    run(wall, "atlas/reciprocal.py", "--replay", "atlas/paired_counts.csv", "--output", "recomputed")
    run(out / "beads", ROOT / "assays/beads.py", "endog_well_info.csv", "endog_mfi.csv", "medians.csv")
    if args.refit:
        folder = out / "estimates/validation/pharmacology"
        for name in ["published_2020.csv", "imd_2018.csv"]:
            shutil.copyfile(d5 / "pharmacology" / name, folder / "tables" / name)
        run(folder, ROOT / "assays/contrasts.R")
        run(folder, ROOT / "assays/curves.py")

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for key in ["OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"]:
        os.environ[key] = "1"
    parser = argparse.ArgumentParser(description=__doc__)
    choices = parser.add_subparsers(required=True)
    for action, inputs in [(atlas, ["inputs"]), (panel, ["data", "software"])]:
        cli = choices.add_parser(action.__name__, help=action.__doc__)
        cli.set_defaults(action=action)
        if action is panel:
            cli.add_argument("--reference", type=lambda x: Path(x).resolve(),
                             help="Recompute discovery denominators from analysis.zip or its wrapper")
        for item in inputs + ["output"]:
            cli.add_argument(item, type=lambda x: Path(x).resolve())
        cli.add_argument("--refit", action="store_true", help="Also run the optional model fits")
    opts = parser.parse_args()
    if opts.output.is_relative_to(ROOT) or opts.output.exists():
        parser.error("Use a new output directory outside the code tree")
    opts.action(opts)
    print("Completed", opts.action.__name__, "in", opts.output)
