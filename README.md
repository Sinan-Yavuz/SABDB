# SABDB: Small Area Bayesian Dynamic Borrowing

Code for the **Small Area Bayesian Dynamic Borrowing (SABDB)** model — a Bayesian hierarchical approach to subgroup achievement estimation in large-scale educational assessments that borrows strength across areas via dynamic borrowing priors.

This repository accompanies:

> Yavuz, S. (2026). *Subgroup Achievement Estimation for Large-Scale Assessments: Small Area Bayesian Dynamic Borrowing Model* [Doctoral dissertation, University of Wisconsin–Madison].

A journal manuscript based on this work is in preparation. Related conference presentations:

- Yavuz, S. (2026). *An Area-Level Small Area Bayesian Dynamic Borrowing Model.* NCME Annual Meeting.
- Yavuz, S. (2025). *An Innovative Way of Estimating Subgroup Mean Estimates: SABDB.* NCME Annual Meeting, Denver, CO.

## What is SABDB?

Standard small-area estimation (e.g., HBSAE) stabilizes small-domain estimates by pooling across areas, but pools indiscriminately. SABDB instead applies **Bayesian dynamic borrowing** — the degree of borrowing is determined by the data, so heterogeneous areas contribute less and similar areas contribute more. The result is reduced bias and improved stability for small-subgroup estimates (e.g., state-level means for demographic subgroups) relative to both direct estimation and standard hierarchical pooling.

## Repository structure

| Folder | Study | Contents |
|---|---|---|
| [`simulation/`](simulation/) | Monte Carlo simulation study | NAEP-style synthetic population generation (`naep_generation.R`), between-state heterogeneity scoring and state selection (`compute_between_heterogeneity.R`), production simulation runs for high-throughput computing (`Production_CHTC_unw.r`), and the unit-level SABDB Stan model (`SABDB_Sim_unw.stan`) |
| [`pisa-unit-level/`](pisa-unit-level/) | PISA 2018 empirical application | Data preparation via EdSurvey (`PISA_01_data_prep.R`), production SABDB run (`PISA_run_sabdb_production.R`), SABDB Stan model (`SABDB_PISA.stan`), and the BHF-style HBSAE comparison model (`HBSAE_BHF.stan`) |
| [`naep-area-level/`](naep-area-level/) | NAEP 2019 Grade 8 Mathematics area-level application | Data preparation from public NAEP Data Explorer extracts (`naep_area_data_prep.R`), K-means clustering of states (`naep_area_clustering.R`), area-level SABDB fit (`naep_area_sabdb.R`), HBSAE control fit (`naep_area_hbsae.R`), and the area-level Stan model (`AREA_SABDB_NAEP.stan`) |

## Data

**No data are included in this repository, and none are needed for the simulation study.** All empirical analyses use publicly available data:

- **Simulation:** `simulation/naep_generation.R` generates the synthetic NAEP-style student population from public NAEP Data Explorer (NDE) and Common Core of Data (CCD) inputs.
- **PISA 2018:** downloadable via the [EdSurvey](https://cran.r-project.org/package=EdSurvey) R package (`downloadPISA(2018)`).
- **NAEP area-level:** state-level means and covariates exported from the public [NAEP Data Explorer](https://www.nationsreportcard.gov/ndecore/landing).

Set the `path/to/...` placeholders at the top of each script to your local data locations before running.

## Requirements

- R (≥ 4.2)
- [rstan](https://mc-stan.org/rstan/) (Stan ≥ 2.26)
- `dplyr`, `tidyr`, `purrr`, `readr`, `ggplot2`
- `brms`, `loo` (model comparison)
- `EdSurvey` (PISA data access)

MCMC settings used in production runs (per script headers): 4 chains, 20,000 iterations with 10,000 warmup, thinning 10.

The simulation study was executed on the [UW–Madison Center for High Throughput Computing](https://chtc.cs.wisc.edu/) (HTCondor); `Production_CHTC_unw.r` takes replication indices as command-line arguments and can be adapted to any batch system.

## Running the pipelines

Each study folder is self-contained; scripts are numbered or ordered as described in their headers:

```
simulation:       naep_generation.R → compute_between_heterogeneity.R → Production_CHTC_unw.r
pisa-unit-level:  PISA_01_data_prep.R → PISA_run_sabdb_production.R
naep-area-level:  naep_area_data_prep.R → naep_area_clustering.R → naep_area_sabdb.R (+ naep_area_hbsae.R control)
```

## Roadmap

- [ ] Journal manuscript (in preparation)
- [ ] R package wrapping the SABDB models with a formula interface

## Citing

Until the journal article is available, please cite the dissertation:

```bibtex
@phdthesis{Yavuz2026SABDB,
  author = {Yavuz, Sinan},
  title  = {Subgroup Achievement Estimation for Large-Scale Assessments: Small Area Bayesian Dynamic Borrowing Model},
  school = {University of Wisconsin--Madison},
  year   = {2026}
}
```

## Author

**Sinan Yavuz** — [ORCID 0000-0003-3131-7820](https://orcid.org/0000-0003-3131-7820) · [GitHub](https://github.com/Sinan-Yavuz) · [LinkedIn](https://www.linkedin.com/in/yavuzsinan/)

## License

GPL-3.0 — see [LICENSE](LICENSE).
