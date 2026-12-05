# nca-iv-validation

R code for noncompartmental analysis (NCA) of intravenous-bolus data, in two parts. Educational project.

## Part 1: validation against PKNCA (done)

`nca_validation.R` contains a small NCA function (`nca_iv`), a self-test, a comparison with the [PKNCA](https://cran.r-project.org/package=PKNCA) package on the public `Indometh` dataset (6 subjects), and a first accuracy simulation.

- AUC0-last, AUC0-inf and half-life match PKNCA to within 1e-12 % when both use the same time-0 value (`indometh_vs_pknca.csv`).
- In 1000 simulated noisy profiles, mean AUC0-inf error was +0.96% (SD 3.48%) and mean half-life error +0.09% (SD 5.44%) (`accuracy_study.csv`).

## Part 2: terminal-slope simulation study (protocol written, not yet run)

`PROTOCOL.md` describes the study and `nca_simulation_study.R` runs it: 48 scenarios, 1000 replicates, 12 method variants. Register the protocol before running the full simulation. Start with `n_rep <- 100` to test.

## Run

```r
install.packages(c("tidyverse", "PKNCA"))
source("nca_validation.R")
source("nca_simulation_study.R")
```

Data: the `Indometh` dataset in base R, from Kwan et al. (1976), J Pharmacokinet Biopharm 4:255-280. PKNCA: Denney et al. (2015), J Pharmacokinet Pharmacodyn 42(1):11-107, doi:10.1007/s10928-015-9432-2. Software versions are recorded in `sessionInfo.txt` (R 4.6.0, PKNCA 0.12.1).

## Limitations

Agreement with PKNCA shows the calculations coincide on these data, not that they are the best choice. Intravenous bolus only; one dataset; simulated scenarios use known curve shapes.

## Citation and licence

See `CITATION.cff`. MIT licence (`LICENSE`).
