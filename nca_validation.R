library(tidyverse)
library(PKNCA)

# ------------------------------------------------------------------------------
# ENGINE
# ------------------------------------------------------------------------------
nca_iv <- function(time, conc, dose, min_pts = 3) {
  o <- order(time); time <- time[o]; conc <- conc[o]
  cmax <- max(conc)

  # IV bolus
  if (time[1] > 0) {
    f0   <- lm(log(conc[1:2]) ~ time[1:2])
    time <- c(0, time)
    conc <- c(unname(exp(coef(f0)[1])), conc)
  }
  n <- length(time)

  # AUC and AUMC
  auc <- 0; aumc <- 0
  for (i in 1:(n - 1)) {
    dt <- time[i + 1] - time[i]; c1 <- conc[i]; c2 <- conc[i + 1]
    if (c1 == 0 || c2 == 0 || c2 >= c1) {
      auc  <- auc  + (c1 + c2) / 2 * dt
      aumc <- aumc + (time[i] * c1 + time[i + 1] * c2) / 2 * dt
    } else {
      k    <- log(c1 / c2)
      auc  <- auc  + (c1 - c2) / k * dt
      aumc <- aumc + (time[i] * c1 - time[i + 1] * c2) / k * dt +
                     (c1 - c2) / k^2 * dt^2
    }
  }


  imax <- which.max(conc)
  if (n - imax < min_pts) stop("Too few points after Cmax to estimate lambda_z")
  cand <- do.call(rbind, lapply(min_pts:(n - imax), function(k) {
    idx <- (n - k + 1):n
    fit <- lm(log(conc[idx]) ~ time[idx])
    data.frame(k = k, lz = -unname(coef(fit)[2]),
               adj_r2 = summary(fit)$adj.r.squared)
  }))
  cand <- cand[cand$lz > 0, ]
  if (nrow(cand) == 0) stop("No terminal slope is negative")
  best <- cand[cand$adj_r2 >= max(cand$adj_r2) - 1e-4, ]
  best <- best[which.max(best$k), ]

  lz       <- best$lz
  clast    <- conc[n]; tlast <- time[n]
  auc_inf  <- auc  + clast / lz
  aumc_inf <- aumc + tlast * clast / lz + clast / lz^2
  cl       <- dose / auc_inf
  mrt      <- aumc_inf / auc_inf

  data.frame(Cmax = cmax, AUClast = auc, AUCinf = auc_inf,
             pct_extrap = 100 * (clast / lz) / auc_inf,
             lambda_z = lz, adj_r2 = best$adj_r2, n_pts = best$k,
             t_half = log(2) / lz, MRT = mrt, CL = cl,
             Vss = cl * mrt, Vz = cl / lz)
}

# ------------------------------------------------------------------------------
# Self Test
# ------------------------------------------------------------------------------
tt  <- c(0, 1, 2, 4, 8, 12)
cc  <- 10 * exp(-0.2 * tt)             # true lambda_z = 0.2, true AUCinf = 50
chk <- nca_iv(tt, cc, dose = 100)
stopifnot(abs(chk$lambda_z - 0.2) < 1e-8,
          abs(chk$AUCinf - 50) / 50 < 1e-6)
cat("Self-test passed\n")

# ------------------------------------------------------------------------------
# SECTION 1: validation on real data (Indometh: IV indometacin, 6 subjects)
# Source: Kwan et al. (1976), J Pharmacokinet Biopharm 4:255-280. Dose only affects CL, Vss, Vz;
# ------------------------------------------------------------------------------
dose <- 50   
ind  <- as.data.frame(Indometh)
ind$Subject <- as.character(ind$Subject)

mine <- ind %>%
  group_by(Subject) %>%
  group_modify(~ nca_iv(.x$time, .x$conc, dose)) %>%
  ungroup()

ind_pk <- ind %>%
  group_by(Subject) %>%
  group_modify(~ {
    d  <- arrange(.x, time)
    f0 <- lm(log(conc) ~ time, data = d[1:2, ])
    bind_rows(tibble(time = 0, conc = unname(exp(coef(f0)[1]))), as_tibble(d))
  }) %>%
  ungroup()
conc_obj <- PKNCAconc(ind_pk, conc ~ time | Subject)
dose_obj <- PKNCAdose(data.frame(Subject = unique(ind$Subject), time = 0, dose = dose),
                      dose ~ time | Subject, route = "intravascular")
intervals <- data.frame(start = 0, end = Inf, cmax = TRUE, auclast = TRUE,
                        aucinf.obs = TRUE, half.life = TRUE)
pk <- as.data.frame(pk.nca(PKNCAdata(conc_obj, dose_obj, intervals = intervals)))
pk_wide <- pk %>%
  select(Subject, PPTESTCD, PPORRES) %>%
  pivot_wider(names_from = PPTESTCD, values_from = PPORRES)

comparison <- mine %>%
  select(Subject, AUClast, AUCinf, t_half, n_pts) %>%
  inner_join(pk_wide %>% select(Subject, auclast, aucinf.obs, half.life,
                                any_of("lambda.z.n.points")),
             by = "Subject") %>%
  mutate(AUClast_diff_pct = 100 * (AUClast - auclast) / auclast,
         AUCinf_diff_pct  = 100 * (AUCinf - aucinf.obs) / aucinf.obs,
         thalf_diff_pct   = 100 * (t_half - half.life) / half.life)
print(comparison, width = Inf)
write_csv(comparison, "indometh_vs_pknca.csv")

# ------------------------------------------------------------------------------
# SECTION 2: Accuracy Study
# ------------------------------------------------------------------------------
set.seed(1)
true_auc   <- 6 / 1.2 + 3 / 0.1
true_thalf <- log(2) / 0.1
ts <- c(0.25, 0.5, 1, 2, 4, 6, 8, 12, 24, 36)
sim <- map_dfr(1:1000, function(i) {
  truth <- 6 * exp(-1.2 * ts) + 3 * exp(-0.1 * ts)
  nca_iv(ts, truth * exp(rnorm(length(ts), 0, 0.1)), dose = 100)
})
accuracy <- sim %>% summarise(
  AUCinf_bias_pct  = mean(100 * (AUCinf - true_auc) / true_auc),
  AUCinf_sd_pct    = sd(100 * (AUCinf - true_auc) / true_auc),
  thalf_bias_pct   = mean(100 * (t_half - true_thalf) / true_thalf),
  thalf_sd_pct     = sd(100 * (t_half - true_thalf) / true_thalf),
  median_n_pts     = median(n_pts))
print(accuracy)
write_csv(accuracy, "accuracy_study.csv")

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
