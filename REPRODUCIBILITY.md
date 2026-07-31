# Reproducibility guide

## Inputs and data boundary

The analysis begins with the SOA county socioeconomic and demographic covariates,
authorized NCHS Detailed Mortality--All Counties records, and Census population
exposures. The NCHS records are aggregated into annual county mortality targets before
the main statistical comparisons begin.

The public repository does not contain the source mortality cells, `spatmort.Rdata`, or
the two release-pending county files. Analysts with authorized inputs can recreate the
intermediates by following the script guide. Other readers can inspect the complete
analysis code, software record, reported figures, and nonrestricted supporting tables.

## Analysis sequence

| Stage | Principal scripts | Main output |
|---|---|---|
| ACS preparation | `19_acs_moe.R`, `20_drivers_clean.R`, `22_multivariable_clean.R` | Clean predictors, margin-of-error checks, and level/improvement associations |
| Main comparison | `32_level_vs_improvement.R`, `33_fig_level_vs_improv.R` | Symmetric mortality-level and improvement comparison and Figure 1 |
| Exposure thresholds | `31_large_county_signal.R`, `37_nested_cv_and_figures.R` | Reliability and cross-validated performance by county size and Figure 2 |
| Robustness and transfer | `34_robustness_battery.R`, `35_sex_and_covid.R`, `40_reviewer_response.R` | Spatial, sex, COVID-window, ablation, historical-persistence, and temporal-transfer checks |
| Operational model | `41_operational_restricted.R` | Protected-characteristic-free county adjustment file and Figures 4--5 |
| Appendix analyses | `23_age_drivers_adjusted.R`, `42_decile_appendix.R` | Age-specific and socioeconomic-decile exhibits |
| Reproducibility files | `38_reproducibility_bundle.R` | County-derived analysis file, subject to release permission |

## Nested validation and credibility calibration

The operational results use nested cross-validation so the same counties are not used
to fit the structural model, calibrate its credibility weight, and evaluate its
performance. For each outer fold, the procedure is:

1. Use inner folds within the outer training sample to select the ridge penalty and
   obtain out-of-fold structural predictions.
2. Estimate the exposure-based credibility calibration using only those inner-fold
   predictions and the outer training counties.
3. Refit the ridge model on the full outer training sample and predict the untouched
   outer test counties.
4. Apply the training-sample calibration to the test predictions, restricting the
   credibility weight to the interval from zero to one.
5. Combine the held-out predictions across outer folds and compare them with the
   all-county baseline by population stratum.

The practitioner-facing specification removes racial composition, Hispanic share, and
foreign-born share. The fuller model is retained for descriptive comparison and
sensitivity testing.

## Expected local layout

Create an `analysis/` directory for intermediate R objects and place authorized source
material according to the paths documented in `code/README.md`. The relevant layout is:

```text
.
├── analysis/                 # locally generated intermediates; not committed
├── code/
├── data/                     # permitted local county files, if available
├── figures/
├── results/
├── socioeconomic-demographic-covariates/
└── spatmort.Rdata            # restricted local input; never commit
```

Scripts 38 and 41 write county-level derivative files into `data/`. Those files remain
ignored by Git and should not be published unless their release is authorized.
