# nca-iv-validation

R code for noncompartmental analysis (NCA) of intravenous-bolus data, in two parts. Educational project.

## Part 1: validation against PKNCA (done)

`nca_validation.R` contains a small NCA function (`nca_iv`), a self-test, a comparison with the [PKNCA](https://cran.r-project.org/package=PKNCA) package on the public `Indometh` dataset (6 subjects), and a first accuracy simulation.

- AUC0-last, AUC0-inf and half-life match PKNCA to within 1e-12 % when both use the same time-0 value (`indometh_vs_pknca.csv`).
- In 1000 simulated noisy profiles, mean AUC0-inf error was +0.96% (SD 3.48%) and mean half-life error +0.09% (SD 5.44%) (`accuracy_study.csv`).

## Part 2: terminal-slope simulation study (done)

`PROTOCOL.md` describes the study (written before the run) and `nca_simulation_study.R` runs it: 48 scenarios, 1000 replicates, 12 method variants. Outputs: `sim_summary.csv`, `rule_extrapolation.csv`, `rule_adjusted_r2.csv`, `figure1_halflife_rmse.png`. The large `sim_raw.rds` is not committed.

## Part 3: real-data check and reliability flag (exploratory, added after the protocol)

`nca_realdata_and_flag.R` (about 1-2 min) does two things:

- **Real data.** On the six Indometh profiles, the three slope methods give half-lives that differ by a factor of 1.2 to 4.6 (median 2.6) on the full profile, and removing the last two samples moves the adjusted-R2 half-life by -34% to +66% (`indometh_slope_methods.csv`). There is no known true half-life, so this shows sensitivity, not error.
- **Reliability flag.** In 300 simulated profiles per scenario (same 48 scenarios), a half-life was more than 20% off in 7.1% of profiles when the three methods agreed within about 5%, and in 50-74% when they differed by more than 22% (`spread_bins.csv`). Discrimination is modest (ROC area 0.78 for spread vs 0.76 for adjusted R2, pooled; worse than adjusted R2 for sparse designs; `flag_discrimination_auc.csv`, `span_bins.csv`).

## Run

```r
install.packages(c("tidyverse", "PKNCA"))
source("nca_validation.R")
source("nca_simulation_study.R")
source("nca_realdata_and_flag.R")
```

Data: the `Indometh` dataset in base R, from Kwan et al. (1976), J Pharmacokinet Biopharm 4:255-280. PKNCA: Denney et al. (2015), J Pharmacokinet Pharmacodyn 42(1):11-107, doi:10.1007/s10928-015-9432-2. Software versions are recorded in `sessionInfo.txt` (R 4.6.0, PKNCA 0.12.1).

## Limitations

Agreement with PKNCA shows the calculations coincide on these data, not that they are the best choice. Intravenous bolus only; one real dataset of six subjects (possible enterohepatic recirculation, no known true half-life); simulated scenarios use known curve shapes; the reliability flag is exploratory and uses an arbitrary 20% error threshold.

## Citation and licence

See `CITATION.cff`. MIT licence (`LICENSE`).
