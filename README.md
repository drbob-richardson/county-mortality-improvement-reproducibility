# County Mortality Level and Improvement

This repository contains the reproducibility materials for **“County Mortality Level
and Improvement: Measurement Limits on Socioeconomic Differentiation.”** The analysis
compares how well county socioeconomic and demographic variables predict mortality
level and short-window mortality improvement, examines how target reliability changes
with county population, and evaluates an exposure-dependent credibility approach.

The repository is a public, versioned record of the methods and reported exhibits. It
does not redistribute restricted mortality records or county-level derivatives whose
release has not yet been cleared under the governing data-use agreement.

## Repository contents

| Directory | Contents |
|---|---|
| `code/` | Numbered R and Python analysis scripts, DAG specification, software environment, and script guide |
| `figures/` | Final manuscript and appendix figures |
| `results/` | Nonrestricted supporting tables used in the mortality-level and improvement comparison |
| `data/` | Data-access and placement instructions; restricted and release-pending files are omitted |

All randomized analyses use `set.seed(20260725)`. Run scripts from the repository root
so their relative paths resolve correctly. The scripts are numbered in approximate run
order, but several begin from intermediate objects created during restricted-source
processing. See [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md) and
[`code/README.md`](code/README.md) for the dependency boundary and exhibit provenance.

## Data boundary

The project uses:

1. the SOA county socioeconomic and demographic covariates;
2. NCHS Detailed Mortality--All Counties records; and
3. Census population exposures.

The underlying NCHS county-year-age-sex records and the restricted working object
`spatmort.Rdata` are not included. Two county-level derivatives,
`REPRODUCIBILITY_county_derived.csv` and `county_MI_assumptions_FINAL.csv`, are also
omitted from this public repository pending confirmation that public release is
permitted. Their construction code and field descriptions are supplied so the boundary
is explicit rather than hidden.

The included figures and supporting tables are aggregate research outputs. They do not
contain raw mortality records.

## Software

The principal run used R 4.6.1 with `glmnet` 5.0, `Matrix` 1.7-5, and `maps` 3.4.3.
Additional checks use `ranger`, `mgcv`, and `mapproj`. The causal-discovery check uses
Python 3 with `causal-learn`. The complete recorded R environment is in
[`code/sessionInfo.txt`](code/sessionInfo.txt).

## Citation

Richardson, Robert. 2026. *County Mortality Level and Improvement: Measurement Limits
on Socioeconomic Differentiation*. Reproducibility materials, version 1.0.0.

Machine-readable citation metadata are available in [`CITATION.cff`](CITATION.cff).

## Author

Robert Richardson, Ph.D., ASA<br>
Department of Statistics, Brigham Young University<br>
richardson@stat.byu.edu

No raw or restricted data are distributed through this repository.
