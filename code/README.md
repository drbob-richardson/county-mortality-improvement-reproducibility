# Script guide

All randomized analyses use `set.seed(20260725)`. Run scripts from the repository root
so their relative paths resolve correctly.

## Reproducibility boundaries

| Stage | Required input | Public-repository status |
|---|---|---|
| Mortality cells by county, year, age, and sex | Authorized NCHS all-county files plus Census exposures | Restricted inputs do not ship |
| ACS cleaning and margins of error | `socioeconomic-demographic-covariates/acs_counties_2023.csv` | Obtain from the SOA source page |
| County target construction, age/sex checks, and COVID windows | Restricted mortality object `spatmort.Rdata` | Not included |
| County-level history and descriptive checks | `data/REPRODUCIBILITY_county_derived.csv` | Construction code included; CSV withheld pending release clearance |
| Operational adjustment inspection | `data/county_MI_assumptions_FINAL.csv` | Construction code included; CSV withheld pending release clearance |

The county CSVs are derived aggregates, not substitutes for the restricted
age-sex-year cells. Scripts that reconstruct annual age-standardized mortality rates
therefore require authorized source data.

## Analysis stages

| Script | Principal output |
|---|---|
| `19_acs_moe.R` | ACS covariates, sentinel cleaning, and MOE-based reliabilities |
| `20_drivers_clean.R` | Mortality-level and improvement driver associations |
| `22_multivariable_clean.R` | Multivariable models, VIFs, and composite test |
| `23_age_drivers_adjusted.R` | Age-specific univariate and adjusted results |
| `28_mechanism_test.R` | Comparison across period transitions |
| `29b_relative_predictability.R` | Deviation-framed predictability and oracle bounds |
| `30_age_and_ml.R` | Flexible-model and age-specific cross-validation checks |
| `31_large_county_signal.R` | Exposure-threshold curve |
| `32_level_vs_improvement.R` | Symmetric mortality-level versus improvement analysis |
| `33_fig_level_vs_improv.R` | Figure 1 |
| `34_robustness_battery.R` | Region, state-block, reliability, and growth checks |
| `35_sex_and_covid.R` | Sex and COVID-window sensitivities |
| `36_deliverable_final.R` | Full-model calibration retained for comparison |
| `37_nested_cv_and_figures.R` | Nested cross-validation and threshold figure |
| `38_reproducibility_bundle.R` | County-derived aggregate file |
| `39_deviation_framings.R` | Raw, all-county-deviation, and own-history framings |
| `40_reviewer_response.R` | Ablation, temporal transfer, state grouping, state-resampling intervals, and history calibration |
| `41_operational_restricted.R` | Protected-characteristic-free operational model, county file, and practitioner figures |
| `42_decile_appendix.R` | Mortality level and improvement across SOA socioeconomic deciles |
| `07_dag.R`, `08b_discovery.py` | Causal-identifiability checks |

Scripts 40 and 41 require restricted-source intermediate objects. Run script 41 after
script 37 so the practitioner-facing exhibits and operational county file use the
protected-characteristic-free specification.

## Exhibit provenance

| Exhibit | Generating material |
|---|---|
| Figure 1, level versus improvement | `33_fig_level_vs_improv.R` |
| Figure 2, threshold curve | `31_large_county_signal.R`, `37_nested_cv_and_figures.R` |
| Figure 3, own history | Historical-window fields in the derived county file; final rendering in `figures/` |
| Figure 4, operational credibility map | `41_operational_restricted.R` |
| Figure 5, operational value | `41_operational_restricted.R` |
| Figure A1, age drivers | `23_age_drivers_adjusted.R` |
| Figure A2, decile comparison | `42_decile_appendix.R` |
| Supporting Tables T1--T4 | Included in `results/` |

## Environment

Core analyses use base R plus `glmnet`, `ranger`, `mgcv`, `maps`, and `mapproj`. The
discovery sidebar uses Python 3 with `causal-learn`. The recorded R environment is in
`sessionInfo.txt`.
