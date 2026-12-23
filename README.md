# Endothelial CALCRL co-expression favours RAMP2 and RAMP3 across ten human oral cohorts

Python and R code for analysing transcript co-detection in vascular cells, comparing published receptor assays and checking peptide models. The scripts include aggregate reference values for verification. Input data, structures and study workbooks are supplied separately and remain subject to their original access conditions. Keep inputs and outputs outside this repository.

## Run the peptide example

Python 3.12 and the standard library are sufficient. The synthetic example AGD has no assigned receptor activity.

```sh
python3 -B peptide/chemistry.py AGD
python3 -B peptide/chemistry.py AGD --amidated --ph 7.4
```

The example calculates elemental composition, neutral mass and approximate charge with a free amino terminus. The charge calculation assumes independent ionisable groups. It cannot establish binding or selectivity.

## Reproduce the numerical analyses

Install the packages in `requirements.txt` in a Python 3.12 environment. The panel command also requires Rscript. The optional atlas refit was tested with R 4.6.1, edgeR 4.10.7, limma 3.68.5, statmod 1.5.3 and locfit 1.5.9.12. Keep assertions enabled. Run each command from the repository root with a new output directory.

The following names denote paths to separately supplied archives. No renaming is necessary.

| Example path | Required content |
| --- | --- |
| `../analysis.zip` | Atlas inputs, linkage and provenance. A wrapper containing `oral-vascular-receptor-atlas/analysis.zip` is also accepted. |
| `../data.zip` | Data workbooks D1–D3 and the indexed D5 source tables. |
| `../inputs.zip` | Analysis inputs from folders 01, 02, 05 and 07, including the design, counts and reference tables. |

```sh
python3 -B run.py atlas ../analysis.zip ../atlas-results --refit
python3 -B run.py panel ../data.zip ../inputs.zip ../panel-results --reference ../analysis.zip --refit
```

**Atlas.** The program accepts the original and revised analysis archives, either directly or inside the wrapper. It verifies the archive checksum and each input checksum before calculating the tables and results workbook. It runs the code in this repository. Omit `--refit` to use stored gene-level model estimates.

**Paired comparisons and assays.** The panel checks 244 indexed tables, regenerates 12 comparisons and calculates donor, threshold, overlap and assay summaries. With `--reference`, it computes two additional endothelial fractions from the discovery counts. Without it, those two rows are explicitly skipped. For GSE283882, the script checks for a unique subset of D2 with the eligible sample count and mural cell total reported in D3, then verifies its event total. The optional `--refit` also recalculates concentration–response fits and matched contrasts.

**Scope.** These workflows start from derived measurements. Reconstructing the original cell annotations and upstream models requires additional source material. The independent depth audit in `vessels/depth` requires source matrices, a sample crosswalk and authorised cell assignments.

## Optional solvent sensitivity checks

The first command reads existing simulations of two published experimental controls. Re-scoring shared trajectories tests sensitivity to solvent assumptions. It cannot establish a measured affinity, functional response or independent replication.

Use a separate environment for the first command. It was tested with Python 3.14, OpenMM 8.6.1, MDTraj 1.11.2 and NumPy 2.5.5. Supply a run directory containing `inputs/design.csv` and, for each of 12 runs, `work/<job>/solute.pdb`, `md.xtc` and `mdscore_aligned.json`. The program checks terminal amidation, covalent continuity and the reference nonbonded component. The comparison command also accepts an existing score table in a fresh directory. The R script checks the resulting contrasts and directions for each starting structure.

```sh
python3 -B peptide/solvent_controls.py ../runs ../control-results
python3 -B peptide/compare_controls.py ../control-results/control_scores.csv ../panel-results/d5/reader/S5_comparison.csv ../panel-results/d5/reader/refits.csv
Rscript --vanilla peptide/recheck.R ../control-results/control_scores.csv
```

Reference measurements come from [Babin et al.](https://doi.org/10.1021/jacs.6c13111) and the associated [experimental data](https://doi.org/10.5281/zenodo.21908026). Additional domain-binding controls use [Booe et al.](https://doi.org/10.1021/acsptsci.0c00031.s001). The software licence does not grant access to external data.
