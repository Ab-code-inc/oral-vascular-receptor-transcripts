# Endothelial CALCRL co-expression favours RAMP2 and RAMP3 across ten human oral cohorts

Python and R code for analysing transcript co-detection in vascular cells, comparing published receptor assays and checking peptide models. The scripts include aggregate reference values for verification. Input data, structures and study workbooks are supplied separately. Keep inputs and outputs outside this repository.

## Citation

Ijaz, A., & Osathanon, T. (2026). *Endothelial CALCRL co-expression favours RAMP2 and RAMP3 across ten human oral cohorts* [Computer software]. GitHub. [Source code](https://github.com/Ab-code-inc/oral-vascular-receptor-transcripts) · [Citation metadata](CITATION.cff) · [Analysis revision `b1a5fc37`](https://github.com/Ab-code-inc/oral-vascular-receptor-transcripts/tree/b1a5fc374ac0db559ec959f066ee3e4c6d7dc10c)

This citation identifies the software. The repository contains the analysis scripts and a synthetic example.

## Cell annotations and statistical inputs

Gingival cell annotations for the discovery cohort were supplied by L. Liu and were based on [Liu et al. (2022), *Journal of Dental Research*](https://doi.org/10.1177/00220345221099442). The source series are [GSE164241](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164241) and [GSE152042](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152042). The full annotated object is not included in the repository or supplementary files.

The statistical checks use three sets of inputs from Supplementary Software.

- `01_Checks/inputs/endothelial.csv.gz` contains selected per-cell transcript measurements for endothelial cells.
- `mural_counts/` contains five coded tables of gene counts for individual mural cells.
- `01_Checks/inputs/class_patterns.csv` contains grouped detection patterns by sample and cell class.

Sample codes in the mural tables are specific to each cohort. Do not match these tables to the endothelial data by row position. Reconstructing the discovery cell assignments requires the original counts and corresponding cell labels.

## Run the peptide example

Python 3.12 and the standard library are sufficient. The synthetic example AGD has no assigned receptor activity.

```sh
python3 -B peptide/chemistry.py AGD
python3 -B peptide/chemistry.py AGD --amidated --ph 7.4
```

The example calculates elemental composition, neutral mass and approximate charge with a free amino terminus. The charge calculation assumes independent ionisable groups. It cannot establish binding or selectivity.

## Reproduce the numerical analyses

Install the packages in `requirements.txt` in a Python 3.12 environment. The panel command also requires Rscript. The optional atlas refit was tested with R 4.6.1, edgeR 4.10.7, limma 3.68.5, statmod 1.5.3 and locfit 1.5.9.12. Keep assertions enabled. Run each command from the repository root with a new output directory.

The paired analyses and assay checks use the intact Supplementary Data and Supplementary Software ZIPs. Place one copy of each in the parent directory of the repository. In these shell commands, `*` matches any filename prefix, including an empty one. If the files are elsewhere or have different names, replace each pattern with the full path in quotes.

```sh
python3 -B run.py panel ../*Supplementary_Data.zip ../*Supplementary_Software.zip ../panel-results --refit
```

The atlas and two additional discovery fractions require the separate **Additional Analyses (Not for Publication)** archive supplied for peer review. To include the two fractions, append `--reference ../*Additional_Analyses_Not_for_Publication.zip` to the panel command. To recalculate the atlas, run the following command with the archive in the same parent directory.

```sh
python3 -B run.py atlas ../*Additional_Analyses_Not_for_Publication.zip ../atlas-results --refit
```

**Atlas.** Both commands accept either the complete Additional Analyses ZIP or its inner `analysis.zip`. The atlas command supports the current and both earlier versions of `analysis.zip`. It verifies the archive checksum and each input checksum before calculating the tables and results workbook. It runs the code in this repository. Omit `--refit` to use stored gene-level model estimates.

**Paired comparisons and assays.** The panel checks 244 indexed tables, regenerates 12 comparisons and calculates donor, threshold, overlap and assay summaries. With `--reference`, it computes two additional endothelial fractions from the discovery counts. Without it, those two rows are explicitly skipped. For GSE283882, the script checks for a unique subset of D2 with the eligible sample count and mural cell total reported in D3, then verifies its event total. The optional `--refit` also recalculates concentration–response fits and matched contrasts.

**Scope.** These workflows start from derived measurements. The independent depth audit in `vessels/depth` requires source matrices, a sample crosswalk and cell assignments.

## Ambient RNA sensitivity analysis

Use the two intact supplementary ZIPs to recalculate the endothelial and paired vascular estimates. The optional R refit uses gene-wide matrices and original cell assignments. See [the input specification and checks](ambient/README.md).

```sh
python3 -B ambient/check.py ../*Supplementary_Data.zip ../*Supplementary_Software.zip ../ambient-results
```

## Optional solvent sensitivity checks

Supplementary Data contains `Table_B6a/control_scores.csv`. Folder `08_Solvent_sensitivity` in Supplementary Software provides the archived snapshots and the instructions for checking them. To use the archived scores with the last two commands below, copy the score file into a new `../control-results` directory and skip the first command.

The first command reads existing simulations of two published experimental controls. Re-scoring shared trajectories tests sensitivity to solvent assumptions. It cannot establish a measured affinity, functional response or independent replication.

Use a separate environment for the first command. It was tested with Python 3.14, OpenMM 8.6.1, MDTraj 1.11.2 and NumPy 2.5.5. Supply a run directory containing `inputs/design.csv` and, for each of 12 runs, `work/<job>/solute.pdb`, `md.xtc` and `mdscore_aligned.json`. The program checks terminal amidation, covalent continuity and the reference nonbonded component. The comparison command also accepts an existing score table in a fresh directory. The R script checks the resulting contrasts and directions for each starting structure.

```sh
python3 -B peptide/solvent_controls.py ../runs ../control-results
python3 -B peptide/compare_controls.py ../control-results/control_scores.csv ../panel-results/d5/reader/S5_comparison.csv ../panel-results/d5/reader/refits.csv
Rscript --vanilla peptide/recheck.R ../control-results/control_scores.csv
```

Reference measurements come from [Babin et al.](https://doi.org/10.1021/jacs.6c13111) and the associated [experimental data](https://doi.org/10.5281/zenodo.21908026). Additional domain-binding controls use [Booe et al.](https://doi.org/10.1021/acsptsci.0c00031.s001). The software licence does not grant access to external data.
