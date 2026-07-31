# Data files

No mortality data are distributed in this public repository.

The analysis uses three source groups:

- the SOA socioeconomic and demographic covariates by U.S. county;
- authorized NCHS Detailed Mortality--All Counties records; and
- Census population exposures.

The restricted NCHS records and `spatmort.Rdata` must remain local. The scripts can also
produce two county-level derivatives:

| Local filename | Purpose | Public status |
|---|---|---|
| `REPRODUCIBILITY_county_derived.csv` | Aggregated mortality targets, standard errors, exposure, geography, socioeconomic decile, and historical windows | Omitted pending data-use review |
| `county_MI_assumptions_FINAL.csv` | Protected-characteristic-free structural deviation, credibility weight, and illustrative county value | Omitted pending data-use review |

The public `.gitignore` blocks these filenames as an additional safeguard. If authorized
copies are placed here, they remain untracked and allow the county-level scripts to run.

The nonrestricted SOA covariate file is expected locally at
`socioeconomic-demographic-covariates/acs_counties_2023.csv`; that source directory is
also ignored so analysts do not accidentally republish a downloaded copy.
