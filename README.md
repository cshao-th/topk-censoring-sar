# Top-K Nomination Censoring in Spatial Autoregressive Peer-Effect Models

R code for the MSc thesis *Top-K Nomination Censoring in Spatial Autoregressive Peer-Effect Models: Pseudo-True Values and Specification Diagnostics* (Congyang Shao, Tilburg University, January 2027). Each script produces one or more tables or figures of the thesis; the table below says which. Appendix B of the thesis describes the computation, the seeds and the running times.

## Requirements

- R 4.4.1 (2024-06-14) on Windows; later 4.x versions should also work
- Packages: `igraph` (networks), `Matrix` (sparse algebra), `AER` (the `ivreg` check), `haven` (reads the `.dta` files of Section 9.2)

```r
install.packages(c("igraph", "Matrix", "AER", "haven"))
```

## Layout

```
R/        the scripts listed below
data/     not included: see "Data" below
results/  results saved by the scripts as .rds files (for example semi_synthetic_banerjee_partial.rds)
```

Run every script from the repository root (for example `Rscript R/functions_only_v2.R`, or `source()` it from an R session whose working directory is the repository root). Paths inside the scripts are relative to the root.

## Scripts and what they produce

Table and figure numbers refer to the thesis.

| script | produces |
|---|---|
| `functions_only_v2.R` | estimators, pseudo-true 2SLS value, retention, networks; Table 2 and the estimator columns of Table 4. Sourced by the other scripts. |
| `gmm_pseudo_true.R`, `gmm_quad_only.R` | GMM and Q-GMM pseudo-true values and simulations; Tables 2, 3, C.3, C.5, C.6 |
| `clustering_mechanism_tables.R` | Tables 5, C.1 |
| `night_optional.R` (job A) | Table C.8 |
| `lambda_star_curve.R` | Figure 2 |
| `recensor_check.R` | the sub-censoring responses of Section 5.7 |
| `clustering_sweep_points.R` | Table C.2, Figure 1 |
| `coverage_just_identified.R` | Table C.7 and the coverage columns of Table 4 |
| `detection_tool_v6.R`, `detection_tool_v7.R` | the three components, pre-tests and combination rule; Tables D.2, 7 |
| `at_cap_table_rerun.R`, `at_cap_se_check.R` | Table 8 and the standard-error validation |
| `at_cap_group_size_check_v2.R` | Table D.3 |
| `threshold15_sensitivity_v2.R` | Table D.4 |
| `mdg_297_check.R` | the comparison of the constants 2.8 and 2.97 (Appendix D) |
| `misclass_check.R`, `misclass_main_networks.R` | Table D.5 |
| `headline_three_cells.R` | the 1000-replication cells of Table 7 |
| `semi_synthetic_banerjee.R` | Tables 10, D.6 |
| `cai_application.R` | Table 11 |

## Running order

1. `functions_only_v2.R` defines the functions and the baseline networks; the other scripts source it.
2. The synthetic-network scripts can then be run in any order.
3. `semi_synthetic_banerjee.R` and `cai_application.R` need the data described below.

## Seeds

Each synthetic network is drawn once with a fixed seed (`NET_SEED`), and the same seed is used for the clustered network of every table; the clustering sweep uses consecutive seeds. Retention under a cap uses one random order of each respondent's friends, drawn with a fixed retention seed and shared across caps, so the kept sets are nested. Within a cell, replication *r* uses the same X and ε at every cap. See Appendix B.3 of the thesis.

## Running times

On a laptop, one replication at n = 800 takes 0.6 s for the two original components and 1.8 s with the at-cap component, so a 300-replication cell takes 3 to 9 minutes. At n = 3200 a replication takes 5 s, so a 1000-replication cell with two caps is under three hours. A village group of 840–1,470 people takes ten minutes for 200 replications (Appendix B.4).

## Data

The data are not included in this repository.

- **Village networks** (Section 9.1): Banerjee, Chandrasekhar, Duflo and Jackson (2013), *The diffusion of microfinance*, Science 341(6144). Download their replication data and keep the folder `Data/1. Network Data/Adjacency Matrices/`, which holds one file per relation and village, named `adj_<relation>_vilno_<v>.csv`. The script `semi_synthetic_banerjee.R` reads the individual-level matrices for the relations `allVillageRelationships` (the union of all relations) and `borrowmoney`; set `DATA_DIR` at the top of the script to the path of that folder. The household-level matrices (`adj_<relation>_HH_vilno_<v>.csv`, `LEVEL = "_HH"`) are not used in the thesis.
- **Household survey** (Section 9.2): Cai, de Janvry and Sadoulet (2015), *Social networks and the decision to insure*, American Economic Journal: Applied Economics 7(2). Download their replication package and set `CAI_DIR` at the top of `cai_application.R` to the folder that holds `0422allinforawnet.dta` (the friend nominations) and `0422survey.dta` (the household survey); the two files may also sit in a `dta` subfolder of it. The script reads them with `read_dta` from the `haven` package.

## Citation

Shao, C. (2027). *Top-K Nomination Censoring in Spatial Autoregressive Peer-Effect Models: Pseudo-True Values and Specification Diagnostics.* MSc thesis, Tilburg School of Economics and Management, Tilburg University.

## License

MIT. See `LICENSE`.
