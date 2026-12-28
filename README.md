# Reproducibility archive

Mismatch Repair-Specific Overall Survival With First-Line Chemoimmunotherapy in Advanced or Recurrent Endometrial Cancer (PROSPERO CRD420261552075)

This archive contains reconstructed survival records, published aggregate inputs, analysis scripts, and generated outputs. No original individual patient records from the four phase III trials are included.

## Run
    python -m pip install -r requirements.txt
    python 01_reconstruct.py    # data/source_curves.csv + risk tables -> data/pseudo_ipd.csv
    python 02_analyze.py        # pooled and reconstructed-data estimates -> results/
    python 03_figures.py        # Figures 1-3, Supplementary Figures S2-S7, graphical abstract -> figures/

Optional: `python 00_digitize.py FOLDER` repeats digitization if the corresponding source images are obtained separately. The included `data/source_curves.csv` permits the remaining workflow without those images.

The scripts are deterministic (no random numbers).

## Data
| File | Content |
|---|---|
| data/pseudo_ipd.csv | Reconstructed records of all 8 mismatch repair-specific cohorts (2,316 patients, 16 arms): trial, population, arm, patient, time_months, event (1 = death) |
| data/source_curves.csv | Digitized Kaplan-Meier coordinates of the published or presented curves |
| data/risk_tables.csv | Published numbers at risk (278 entries) |
| data/published_arm_level.csv | Published patients, deaths, and 12-, 24-, and 36-month overall survival percentages |
| data/published_hr.csv | Published hazard ratios used in the primary meta-analysis |
| data/other_published_hr.csv | Inputs of the exploratory meta-analyses |

In all files "pMMR" denotes pMMR/non-dMMR; for AtTEnd this is the trial-defined non-dMMR population, not an assertion that the definitions are identical. "ICI" denotes the chemoimmunotherapy arm. The `patient` field in `pseudo_ipd.csv` is a record index and does not correspond to an original trial participant identifier. The analysis labels "PD-1 trials" and "PD-L1 trials" identify trial sets and do not represent head-to-head randomized comparisons of drug classes.

## Where each result comes from
| Article | File in results/ |
|---|---|
| Figure 2; Table 2 (hazard ratios); Tables S7A-D, S11B | hr_sets.csv, hr_models.csv, hr_weights.csv, hr_mito.csv |
| Table 1; Table 2 (absolute estimates); Tables S7E, S11 | standardized.csv, standardized_sets.csv |
| Table 1 (Cox models); Figure S7 | cox.csv, cox_lr.csv |
| Table S6; Figure S3 | validation.csv, reconstruction_log.csv |
| Tables S7F, S7H, S7I, S8 | censoring.csv, interaction.csv, interaction_trials.csv, trial_level.csv, rmst_meta.csv |
| Table S10D; Figure S5 | parp.csv |
| Table S11E | set_ratio.csv |

## Curve sources
- NRG-GY018: updated oral presentation at ASCO 2026 (abstract 5502; April 14, 2026 data cutoff). The [published meeting abstract](https://doi.org/10.1200/JCO.2026.44.16_suppl.5502) reports an earlier December 23, 2025 cutoff and must not be substituted for the updated oral presentation.
- RUBY Part 1: [2024 publication](https://pubmed.ncbi.nlm.nih.gov/38866180/) (pMMR) and [2026 four-year publication](https://pubmed.ncbi.nlm.nih.gov/42215378/) (dMMR), vector graphics.
- AtTEnd: ESMO 2025 final overall survival analysis, [abstract LBA39](https://doi.org/10.1016/j.annonc.2025.09.051).
- DUO-E: ESMO 2026 presentation (abstract LBA37, October 24, 2026; second interim overall survival analysis, February 2, 2026 data cutoff).

Source images are not redistributed because of copyright. `00_digitize.py` documents the digitization code and calibration constants; the digitized numerical coordinates are included.

## Not reproduced by this archive
- Risk-of-bias and GRADE judgments and extracted trial characteristics (reviewer judgments and source data).
- Re-estimation of the MITO END-3 hazard ratios from the original trial dataset. The public MITO END-3 data are available from Pignata et al. (2022), Zenodo, version v1, [DOI: 10.5281/zenodo.7254191](https://doi.org/10.5281/zenodo.7254191), file `DB_zenodo.xlsx`, CC BY 4.0. The published and re-estimated hazard ratios are provided as fixed inputs in `data/other_published_hr.csv`; the sensitivity meta-analyses using these inputs are reproduced by `02_analyze.py`. The original MITO END-3 spreadsheet is not redistributed in this archive.
- The earlier-reconstruction columns of Table S12 and the second source trace in Table S7G. They are shown for comparison only.

Reconstructed records approximate the published curves. They are not original patient data.
