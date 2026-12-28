DATA INPUTS

published_hr.csv: MMR-specific published overall survival hazard ratios and confidence intervals selected for the primary meta-analysis.

other_published_hr.csv: Inputs for sensitivity and exploratory analyses, including published and precomputed re-estimated MITO END-3 hazard ratios, the earlier RUBY Part 1 data cutoff, and PARP inhibitor-containing strategies.

published_arm_level.csv: Published sample sizes, numbers of deaths, and available landmark survival estimates.

risk_tables.csv: Published numbers at risk by trial, population, treatment arm, and time.

source_curves.csv: Digitized Kaplan–Meier curve coordinates.

pseudo_ipd.csv: Reconstructed individual-level survival records for 2,316 participants. These records were derived from published Kaplan–Meier curves and aggregate survival data and do not represent original trial participant data. The patient field is a record index and does not correspond to an original trial participant identifier.

For AtTEnd, the pMMR label represents the trial-defined non-dMMR population for analytical grouping purposes.

The original MITO END-3 dataset (Pignata et al., 2022; version v1) is publicly available from Zenodo under a Creative Commons Attribution 4.0 International license (CC BY 4.0):
https://doi.org/10.5281/zenodo.7254191

Original file: DB_zenodo.xlsx. This spreadsheet is not redistributed here. The included precomputed hazard ratios are used as fixed inputs by 02_analyze.py, which reproduces the corresponding sensitivity meta-analyses but does not re-estimate MITO END-3 hazard ratios from the spreadsheet.

