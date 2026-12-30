# Supplementary Materials

Ospina-Galindez, J.A.; Ochoa-Muñoz, A.F.; García-Bermudez, C.E. *Age-adjusted multivariate functional principal component analysis of resting-state electroencephalography spectra in cognitive decline.* *Data* (MDPI), under review (revision 1, December 2026).

## Code

| File | Content | Article |
|---|---|---|
| `code/S1_caueeg_mfpca_article_colab.ipynb` | Single Colab notebook (Python runtime; R runs in `%%R` cells). Part A: spectra from the raw CAUEEG recordings. Part B: simulation study. Part C: application and sensitivity analyses. Part E: external validation on OpenNeuro ds004504. Part F: recording quality and amount of clean data. Part D: download of outputs. | All sections |
| `code/S2_simulation_fpca_eeg.R` | Simulation study as a standalone R script. | Section 3, Tables 1–4, Figures 3–7, Figure S1 |
| `code/S3_fpca_caueeg_3groups.R` | FPCA application to CAUEEG as a standalone R script. | Section 4, Tables 5–7, Figures 8–14 |

S2 and S3 contain the same R code as Parts B and C of the notebook. Figures are saved at their print width (13.7 cm), in a Helvetica-type font (Nimbus Sans), as 600 dpi PNG and as vector PDF.

## Supplementary tables

`Supplementary_Tables_S1_S2.docx`: Table S1, recording quality by group and group effects adjusted for it (CAUEEG); Table S2, amount of clean eyes-closed data in CAUEEG and ds004504 and transfer analysis with matched data (Section 4.6).

## Results

`results/simulation/` (200 replicates per condition, seed 2026):

- `sim_power_type1.csv`: rejection rates by scenario, sample size, strategy and feature set (Tables 3–4).
- `sim_recovery.csv`: eigenfunction recovery errors (Section 3.3, Q2).
- `sim_filter_edge.csv`: smoothing on 1–30 vs. 2–30 Hz (Section 3.3, Q5).
- `sim_scenarios.csv`: dementia effect of each scenario (Table 2).
- `FigureS1_normative_vs_ancova.png`: Figure S1, power with and without the normative age adjustment when ANCOVA with a spline in age is the test (script figure `simfig6`).

`results/caueeg/` (main analysis, 2–30 Hz; aggregate statistics only):

- `variance_mfpca.csv`, `variance_fpca_univariate.csv`: variance explained.
- `smoothing_gcv.csv`: selected smoothing parameter by region.
- `group_comparison_mfpca.csv`: Table 5 (all columns).
- `group_comparison_univariate.csv`, `group_comparison_bands.csv`: Figure 11.
- `sensitivity_mfpca.csv`: Table 6.

`results/external_ds004504/` (external validation, Section 4.5; aggregate statistics only):

- `transfer_group_comparison.csv`: Table 7, projection of ds004504 onto the CAUEEG components (ANCOVA with a spline in age, standardized effects, Spearman correlation with the MMSE).
- `replication_congruence.csv`: congruence between the multivariate eigenfunctions refitted on ds004504 (CN and AD) and those of CAUEEG (Figure 14).
- `replication_*.csv`: variance explained, smoothing parameters and group comparisons of the refit on ds004504.

`results/quality/` (recording quality and amount of clean data, Section 4.6; aggregate statistics only):

- `quality_by_group.csv`: quality metrics by group (Table S1a).
- `group_effects_quality_adjusted.csv`: group effects with and without the quality covariates (Table S1b).
- `group_effects_clean_subset.csv`: group effects in the subjects with the cleanest recordings (Table S1b).
- `partial_correlation_quality.csv`: partial Spearman correlations between features and quality metrics.
- `duration_caueeg_vs_ds004504.csv`: amount of clean data in the two datasets (Table S2a).
- `transfer_sensitivity_duration.csv`: transfer analysis with all clean epochs, with log(clean epochs) as a covariate and with matched data (Table S2b).
- `caueeg_dementia_effect_log_clean.csv`: dementia effects in CAUEEG with and without log(clean epochs).

Subject-level data are not included. CAUEEG is distributed by its authors (Kim et al., 2023) through https://github.com/ipis-mjkim/caueeg-dataset; ds004504 is openly available on OpenNeuro under a CC0 license (https://doi.org/10.18112/openneuro.ds004504.v1.0.9).

## How to run

1. Place the CAUEEG files (`annotation.json`, `dementia-no-overlap.json` and the `signal/` and `event/` folders) in `MyDrive/caueeg-dataset` in Google Drive. The notebook creates `derivatives/` inside that folder.
2. Open `S1_caueeg_mfpca_article_colab.ipynb` in Google Colab with the Python runtime (a CPU runtime is enough).
3. Part A writes `derivatives/export_R_3groups/`. Skip it if that folder already exists.
4. Part B (simulation) takes about 1 h on Colab with `SIM_REPS = 200`; `SIM_REPS = 50` gives a quick check. It does not need the EEG data. Its section 10 installs R and must be run even if the simulation is skipped.
5. Part C reads the export and writes `outputs_fpca_2to30/` and the sensitivity runs.
6. Part E downloads OpenNeuro ds004504 (Miltiadous et al., 2023; 88 subjects, ~2 GB) to the Colab disk, computes the regional spectra with the Part A preprocessing, projects them onto the CAUEEG eigenfunctions and refits the pipeline on ds004504. It needs the Part C output.
7. Part F computes the recording-quality metrics and the comparison of the amount of clean data between datasets (`outputs_quality/`). It needs Parts C and E.
8. Part D compresses all outputs into `derivatives/fpca_article_outputs.zip`.

To run the scripts outside Colab: `source("S2_simulation_fpca_eeg.R")`, or set `cfg_user <- list(data_dir = "export_R_3groups")` and `source("S3_fpca_caueeg_3groups.R")`.

Script figure numbers map to the article as follows: `simfig1`, `simfig5`, `simfig2`, `simfig3`, `simfig4` → Figures 3–7; `fig1`, `fig3`, `fig4`, `fig7`, `fig8` → Figures 8–12; `figE1`, `figE3` (Part E) → Figures 13 and 14. Figures 1 and 2 of the article are workflow diagrams.

## Software

R 4.3 with fda 6.3 and ggplot2 3.4 (splines and parallel are base packages). Python 3 with mne, openneuro-py, numpy, scipy, pandas, matplotlib and rpy2 (3.5 or later).

## Version history

- Revision 1 (December 2026): Part F (recording quality and amount of clean data), `results/quality/`, Tables S1–S2, figures redrawn at print size.
- Original submission (November 2026).
