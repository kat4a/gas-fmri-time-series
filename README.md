# Score-driven models for fMRI BOLD signals (R)

Coursework for **Advanced Time Series**, MSc in Statistical Sciences, University of Bologna, May 2026. Full report: [gas_fmri_report.pdf](gas_fmri_report.pdf).

**Question.** Does a heavy-tailed score-driven (GAS) model beat Gaussian models on non-Gaussian data, and what does it cost when the data are Gaussian?

**Data.** Resting-state fMRI from the NKI1 Rockland sample (course dataset, 70 regions × 404 time points × 24 subjects × 2 scans, TR = 1.4 s). Two series from subject 2, scan 1:
- **ROI 5**, left corpus callosum: Gaussian-looking (skewness ≈ 0, excess kurtosis ≈ 0)
- **ROI 32**, left supramarginal gyrus: heavy-tailed (skewness ≈ 0.75, excess kurtosis ≈ 2.2, fitted Student-t ν ≈ 6.7)

**Models.** Local-level AR(1) state-space model with the Kalman filter (`KFAS`), and score-driven location models with Gaussian and Student-t conditionals (`GAS`).

**Results**
- ROI 5: all three models fit almost equally (log-likelihoods within 1.3); the heavy-tailed model costs about 4 AIC points.
- ROI 32: the likelihood-ratio test for heavy tails gives LR = 11.1, p = 0.0004 (boundary case, half-χ² reference); AIC and BIC slightly prefer the Student-t over the Gaussian GAS model.
- At a 5σ spike the Gaussian filters move the level, while the Student-t score bounds the effect of a single observation.
- Limitations: one subject and scan; mild positive skew and remaining autocorrelation suggest a skew-t conditional and a higher-order dynamic.

![Filtered paths around the largest outlier in ROI 32](figures/outlier_zoom.png)

*Largest outlier in ROI 32 (y ≈ 5.2): the Kalman and Gaussian GAS filters jump with it, the Student-t GAS filter moves much less.*

| Script | What it does |
|---|---|
| `1_eda.R` | Extracts the two series; normality, stationarity (ADF, KPSS) and Ljung-Box tests; Student-t fit by maximum likelihood; plots |
| `2_fit_models.R` | Fits the Kalman filter and the Gaussian and Student-t GAS models; comparison table (log-likelihood, AIC, BIC); likelihood-ratio test for heavy tails |
| `3_diagnostics.R` | Filtered paths, behaviour at the largest outlier, Ljung-Box tests on residuals, PIT histograms |

## Data and how to run
The data file (`fMRI-ROI-time-series.RData`) was provided by the course and is not included. The series come from the NKI-Rockland Sample, which is shared publicly through the International Neuroimaging Data-sharing Initiative (INDI). Put the file in the repository folder and run the scripts in order; outputs go to `results/`.
