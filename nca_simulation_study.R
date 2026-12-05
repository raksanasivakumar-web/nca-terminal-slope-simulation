# ==============================================================================
# NCA accuracy study: how do terminal-slope, AUC and C0 choices affect the
# error of AUC0-inf and half-life under different designs and noise levels?
# See PROTOCOL.md. Run top to bottom in RStudio.
# Needs: install.packages("tidyverse")
# Start with n_rep <- 100 to check it runs, then set n_rep <- 1000.
# Not run by the author of this script; send me any error with its line number.
# ==============================================================================
library(tidyverse)

n_rep <- 1000
set.seed(2026)

# ------------------------------------------------------------------------------
# 1. Fast NCA used for the simulation (IV bolus, one profile)
# ------------------------------------------------------------------------------
na_est <- c(AUCinf = NA_real_, t_half = NA_real_, pct_extrap = NA_real_,
            adj_r2 = NA_real_, n_pts = NA_real_)

# Slope and adjusted R^2 of a straight-line fit (closed form, no lm())
fit_tail <- function(t, y) {
  k <- length(t); tm <- mean(t); ym <- mean(y)
  sxx   <- sum((t - tm)^2)
  slope <- sum((t - tm) * (y - ym)) / sxx
  sst   <- sum((y - ym)^2)
  sse   <- sum((y - ym - slope * (t - tm))^2)
  r2    <- if (sst > 0) 1 - sse / sst else 1
  c(slope = slope, adj = 1 - (1 - r2) * (k - 1) / (k - 2))
}

nca_sim <- function(time, conc, lz_method, auc_rule, c0_method, min_pts = 3) {
  # C0 when there is no time-0 sample
  if (time[1] > 0) {
    c0 <- if (c0_method == "backextrap") {
      s <- log(conc[2] / conc[1]) / (time[2] - time[1])
      conc[1] * exp(-s * time[1])
    } else conc[1]                       # "first_obs": assume C0 = first sample
    time <- c(0, time); conc <- c(c0, conc)
  }
  n  <- length(time)
  c1 <- conc[-n]; c2 <- conc[-1]; dt <- diff(time)

  # AUC0-last: linear trapezoid, or linear-up / log-down
  seg <- (c1 + c2) / 2 * dt
  if (auc_rule == "linlog") {
    down <- c2 < c1 & c1 > 0 & c2 > 0
    seg[down] <- (c1[down] - c2[down]) / log(c1[down] / c2[down]) * dt[down]
  }
  auc <- sum(seg)

  # Terminal slope: candidate windows are the last k points, after Cmax
  kmax <- n - which.max(conc)
  ks <- switch(lz_method,
               best_adjr2 = if (kmax >= min_pts) min_pts:kmax else integer(0),
               last3      = if (kmax >= 3) 3L else integer(0),
               last4      = if (kmax >= 4) 4L else integer(0))
  if (length(ks) == 0) return(na_est)
  fits <- t(vapply(ks, function(k) {
    idx <- (n - k + 1):n
    fit_tail(time[idx], log(conc[idx]))
  }, c(slope = 0, adj = 0)))
  lz <- -fits[, "slope"]; adj <- fits[, "adj"]
  ok <- lz > 0 & is.finite(adj)
  if (!any(ok)) return(na_est)
  ks <- ks[ok]; lz <- lz[ok]; adj <- adj[ok]
  j <- 1
  if (lz_method == "best_adjr2") {      # best adj R^2; ties within 1e-4 -> more points
    keep <- adj >= max(adj) - 1e-4
    j <- which(keep)[which.max(ks[keep])]
  }
  auc_inf <- auc + conc[n] / lz[j]
  c(AUCinf = auc_inf, t_half = log(2) / lz[j],
    pct_extrap = 100 * (conc[n] / lz[j]) / auc_inf,
    adj_r2 = adj[j], n_pts = ks[j])
}

# ------------------------------------------------------------------------------
# 2. Scenarios (all models have terminal rate 0.1/h, so true half-life = 6.93 h)
# ------------------------------------------------------------------------------
models <- list(
  mono   = list(A = 9,           a = 0.1),
  biexp  = list(A = c(6, 3),     a = c(1.2, 0.1)),
  triexp = list(A = c(4, 3, 2),  a = c(3, 0.5, 0.1)))
conc_fun   <- function(m, t) vapply(t, function(x) sum(m$A * exp(-m$a * x)), 0)
true_auc   <- function(m) sum(m$A / m$a)
true_thalf <- log(2) / 0.1

designs <- list(
  dense_t0 = c(0, 0.25, 0.5, 1, 2, 4, 6, 8, 12, 24, 36),
  dense    = c(0.25, 0.5, 1, 2, 4, 6, 8, 12, 24, 36),
  sparse   = c(0.5, 2, 6, 12, 24),
  short    = c(0.25, 0.5, 1, 2, 4, 6, 8, 12))
cvs <- c(0.05, 0.10, 0.20, 0.30)

variants <- expand.grid(lz_method = c("best_adjr2", "last3", "last4"),
                        auc_rule  = c("linlog", "linear"),
                        c0_method = c("backextrap", "first_obs"),
                        stringsAsFactors = FALSE)
scen <- expand.grid(model = names(models), design = names(designs), cv = cvs,
                    stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 3. Self-test: noise-free mono-exponential must be recovered
# ------------------------------------------------------------------------------
tt <- designs$dense_t0
est <- nca_sim(tt, conc_fun(models$mono, tt), "best_adjr2", "linlog", "backextrap")
stopifnot(abs(est["AUCinf"] - 90) / 90 < 1e-6,
          abs(est["t_half"] - true_thalf) < 1e-6)
cat("Self-test passed\n")

# ------------------------------------------------------------------------------
# 4. Simulation: every replicate is analysed with all 12 variants (paired)
# ------------------------------------------------------------------------------
raw_list <- vector("list", nrow(scen))
for (s in seq_len(nrow(scen))) {
  m      <- models[[scen$model[s]]]
  ts     <- designs[[scen$design[s]]]
  truth  <- conc_fun(m, ts)
  sdlog  <- sqrt(log(1 + scen$cv[s]^2))          # lognormal error with this CV
  tauc   <- true_auc(m)
  rows <- vector("list", n_rep * nrow(variants)); i <- 0
  for (r in seq_len(n_rep)) {
    obs <- truth * exp(rnorm(length(ts), 0, sdlog))
    for (v in seq_len(nrow(variants))) {
      i <- i + 1
      rows[[i]] <- c(rep = r, variant = v,
                     nca_sim(ts, obs, variants$lz_method[v],
                             variants$auc_rule[v], variants$c0_method[v]))
    }
  }
  df <- as.data.frame(do.call(rbind, rows))
  df <- bind_cols(df, variants[df$variant, ])
  df$model <- scen$model[s]; df$design <- scen$design[s]; df$cv <- scen$cv[s]
  df$AUCinf_err <- 100 * (df$AUCinf - tauc) / tauc
  df$thalf_err  <- 100 * (df$t_half - true_thalf) / true_thalf
  raw_list[[s]] <- df
  cat(sprintf("scenario %d / %d done\n", s, nrow(scen)))
}
raw <- bind_rows(raw_list)
saveRDS(raw, "sim_raw.rds")        # large; do not commit to GitHub

# ------------------------------------------------------------------------------
# 5. Summaries
# ------------------------------------------------------------------------------
summ <- raw %>%
  group_by(model, design, cv, lz_method, auc_rule, c0_method) %>%
  summarise(fail_pct       = 100 * mean(is.na(AUCinf)),
            median_extrap  = median(pct_extrap, na.rm = TRUE),
            AUCinf_bias    = mean(AUCinf_err, na.rm = TRUE),
            AUCinf_bias_mcse = sd(AUCinf_err, na.rm = TRUE) / sqrt(sum(!is.na(AUCinf_err))),
            AUCinf_rmse    = sqrt(mean(AUCinf_err^2, na.rm = TRUE)),
            thalf_bias     = mean(thalf_err, na.rm = TRUE),
            thalf_bias_mcse = sd(thalf_err, na.rm = TRUE) / sqrt(sum(!is.na(thalf_err))),
            thalf_rmse     = sqrt(mean(thalf_err^2, na.rm = TRUE)),
            .groups = "drop")
write_csv(summ, "sim_summary.csv")

# Do the usual rules of thumb hold? Error by % extrapolated and by adjusted R^2
rules <- raw %>%
  filter(auc_rule == "linlog", c0_method == "backextrap", !is.na(AUCinf_err)) %>%
  mutate(extrap_bin = cut(pct_extrap, c(0, 10, 20, 30, Inf), right = FALSE,
                          labels = c("<10", "10-20", "20-30", ">=30")),
         adjr2_bin  = cut(adj_r2, c(-Inf, 0.8, 0.9, 0.95, Inf), right = FALSE,
                          labels = c("<0.80", "0.80-0.90", "0.90-0.95", ">=0.95")))
rule_extrap <- rules %>% group_by(lz_method, extrap_bin) %>%
  summarise(n = n(), AUCinf_bias = mean(AUCinf_err),
            AUCinf_rmse = sqrt(mean(AUCinf_err^2)), .groups = "drop")
rule_adjr2 <- rules %>% group_by(lz_method, adjr2_bin) %>%
  summarise(n = n(), thalf_bias = mean(thalf_err),
            thalf_rmse = sqrt(mean(thalf_err^2)), .groups = "drop")
write_csv(rule_extrap, "rule_extrapolation.csv")
write_csv(rule_adjr2,  "rule_adjusted_r2.csv")
print(rule_extrap); print(rule_adjr2)

# One overview figure: half-life RMSE by noise, design and method
p <- summ %>%
  filter(auc_rule == "linlog", c0_method == "backextrap") %>%
  ggplot(aes(factor(cv), thalf_rmse, colour = lz_method, group = lz_method)) +
  geom_point() + geom_line() +
  facet_grid(model ~ design) +
  labs(x = "Measurement error (CV)", y = "Half-life RMSE (%)", colour = "Terminal slope") +
  theme_minimal()
ggsave("thalf_rmse.png", p, width = 10, height = 7, dpi = 200)

writeLines(capture.output(sessionInfo()), "sessionInfo_simulation.txt")
