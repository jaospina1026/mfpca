# Supplementary Materials

Ospina-Galindez, J.A.; Ochoa Muñoz, A.F.; García, C.E. *Age-adjusted multivariate functional principal component analysis of EEG spectra in cognitive decline.* *Data* (MDPI), submitted.

## Code

| File | Content | Article |
|---|---|---|
| `code/S1_caueeg_mfpca_article_colab.ipynb` | Single Colab notebook (Python runtime; R runs in `%%R` cells). Part A: spectra from the raw CAUEEG recordings. Part B: simulation study. Part C: application and sensitivity analyses. Part E: external validation on OpenNeuro ds004504. Part D: download of outputs. | All sections |
| `code/S2_simulation_fpca_eeg.R` | Simulation study as a standalone R script. | Section 3, Tables 1–4, Figures 1–5 |
| `code/S3_fpca_caueeg_3groups.R` | FPCA application to CAUEEG as a standalone R script. | Section 4, Tables 5–7, Figures 6–12 |

S2 and S3 contain the same R code as Parts B and C of the notebook.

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
- `group_comparison_univariate.csv`, `group_comparison_bands.csv`: Figure 9.
- `sensitivity_mfpca.csv`: Table 6.

`results/external_ds004504/` (external validation, Section 4.5; aggregate statistics only):

- `transfer_group_comparison.csv`: Table 7, projection of ds004504 onto the CAUEEG components (ANCOVA with a spline in age, standardized effects, Spearman correlation with the MMSE).
- `replication_congruence.csv`: congruence between the multivariate eigenfunctions refitted on ds004504 (CN and AD) and those of CAUEEG (Figure 12).
- `replication_*.csv`: variance explained, smoothing parameters and group comparisons of the refit on ds004504.

Subject-level data are not included; CAUEEG is available from its authors (Kim et al., 2023); ds004504 is openly available on OpenNeuro under a CC0 license (https://doi.org/10.18112/openneuro.ds004504.v1.0.9).

## How to run

1. Open `S1_caueeg_mfpca_article_colab.ipynb` in Google Colab. The dataset is read from `ROOT` (default `MyDrive/caueeg-dataset` in Google Drive).
2. Part A writes `derivatives/export_R_3groups/`. Skip it if that folder already exists.
3. Part B (simulation) takes about 1 h on Colab with `SIM_REPS = 200`; `SIM_REPS = 50` gives a quick check. It does not need the EEG data.
4. Part C reads the export and writes `outputs_fpca_2to30/` and the sensitivity runs.
5. Part E downloads OpenNeuro ds004504 (Miltiadous et al., 2023; 88 subjects, ~2 GB, eyes-closed resting EEG from Alzheimer's disease, frontotemporal dementia and controls) to the Colab disk, computes the regional spectra with the Part A preprocessing (average reference, 200 Hz, 1–45 Hz band-pass, 50 Hz notch, same epoch rejection and Welch estimator), projects them onto the CAUEEG eigenfunctions (`outputs_external/transfer_group_comparison.csv`, Figures E1–E2) and refits the pipeline on ds004504 to compare the eigenfunctions (`outputs_external/replication_congruence.csv`, Figure E3). It needs the Part C output.
6. Part D compresses all outputs into `derivatives/fpca_article_outputs.zip`.

To run the scripts outside Colab: `source("S2_simulation_fpca_eeg.R")`, or set `cfg_user <- list(data_dir = "export_R_3groups")` and `source("S3_fpca_caueeg_3groups.R")`.

Script figure numbers map to the article as follows: `simfig1`–`simfig5` → Figures 1, 3, 4, 5, 2; `fig1`, `fig3`, `fig4`, `fig7`, `fig8` → Figures 6–10; `figE1`, `figE3` (Part E) → Figures 11 and 12.

## Software

R 4.3 with fda 6.3 and ggplot2 3.4 (splines and parallel are base packages). Python 3 with mne, openneuro-py, numpy, scipy, pandas, matplotlib and rpy2 (3.5 or later).
