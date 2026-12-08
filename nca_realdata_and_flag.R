# ==============================================================================
# NCA add-on: (A) real-data check on Indometh, (B) method disagreement as a
# reliability flag for the terminal half-life.
# Author: Raksana Sivakumar. Needs tidyverse only. Run: source("nca_realdata_and_flag.R")
# Writes indometh_slope_methods.csv, flag_discrimination_auc.csv, span_bins.csv,
# spread_bins.csv. About 1-2 minutes. Intravenous bolus, simulation + one real dataset.
# ==============================================================================
library(tidyverse)
set.seed(2026)

# Slope and adjusted R^2 of a straight-line fit (same as nca_simulation_study.R)
fit_tail <- function(t, y) {
  k <- length(t); tm <- mean(t); ym <- mean(y)
  sxx <- sum((t - tm)^2); slope <- sum((t - tm) * (y - ym)) / sxx
  sst <- sum((y - ym)^2); sse <- sum((y - ym - slope * (t - tm))^2)
  r2 <- if (sst > 0) 1 - sse / sst else 1
  c(slope = slope, adj = 1 - (1 - r2) * (k - 1) / (k - 2))
}

# Terminal half-life by one method; returns NULL when no estimate is possible.
# time/conc may or may not include a time-0 point (a time-0 point is not needed here).
lam <- function(time, conc, method, min_pts = 3) {
  n <- length(time); kmax <- n - which.max(conc)
  ks <- switch(method,
               best  = if (kmax >= min_pts) min_pts:kmax else integer(0),
               last3 = if (kmax >= 3) 3L else integer(0),
               last4 = if (kmax >= 4) 4L else integer(0))
  if (length(ks) == 0) return(NULL)
  f <- t(vapply(ks, function(k) fit_tail(time[(n - k + 1):n], log(conc[(n - k + 1):n])),
                c(slope = 0, adj = 0)))
  lz <- -f[, "slope"]; adj <- f[, "adj"]; ok <- lz > 0 & is.finite(adj)
  if (!any(ok)) return(NULL)
  ks <- ks[ok]; lz <- lz[ok]; adj <- adj[ok]; j <- 1
  if (method == "best") { keep <- adj >= max(adj) - 1e-4; j <- which(keep)[which.max(ks[keep])] }
  list(k = ks[j], thalf = log(2) / lz[j], adj = adj[j],
       span = (time[n] - time[n - ks[j] + 1]) * lz[j] / log(2))
}

# ------------------------------------------------------------------------------
# A. Real data: Indometh (Kwan et al. 1976; IV indometacin, 6 subjects, samples to 8 h)
#    For each subject: half-life by three methods on the full profile and with the
#    last 2 or 3 samples removed (windows to 8, 6 and 5 h).
# ------------------------------------------------------------------------------
ind <- as.data.frame(Indometh); ind$Subject <- as.character(ind$Subject)
real <- ind %>% group_by(Subject) %>% group_modify(function(d, key) {
  d <- arrange(d, time)
  map_dfr(c(11, 10, 9), function(last) {
    tt <- d$time[1:last]; cc <- d$conc[1:last]
    r  <- map(c(best = "best", last3 = "last3", last4 = "last4"), ~ lam(tt, cc, .x))
    th <- unlist(map(r, "thalf"))
    tibble(window_h = max(tt),
           thalf_best  = r$best$thalf  %||% NA_real_,
           thalf_last3 = r$last3$thalf %||% NA_real_,
           thalf_last4 = r$last4$thalf %||% NA_real_,
           span_best   = r$best$span   %||% NA_real_,
           spread      = if (length(th) > 1) log(max(th) / min(th)) else NA_real_)
  })
}) %>% ungroup() %>% mutate(across(where(is.numeric), ~ round(.x, 2)))
print(real, n = Inf)
write_csv(real, "indometh_slope_methods.csv")

# ------------------------------------------------------------------------------
# B. Simulation: does disagreement between slope methods flag a bad half-life?
#    Same 48 scenarios as nca_simulation_study.R, 300 profiles each.
#    "Bad" = the adjusted-R2 half-life is more than 20% from the truth.
# ------------------------------------------------------------------------------
models <- list(mono = list(A = 9, a = 0.1), biexp = list(A = c(6, 3), a = c(1.2, 0.1)),
               triexp = list(A = c(4, 3, 2), a = c(3, 0.5, 0.1)))
designs <- list(dense_t0 = c(0, .25, .5, 1, 2, 4, 6, 8, 12, 24, 36),
                dense = c(.25, .5, 1, 2, 4, 6, 8, 12, 24, 36),
                sparse = c(.5, 2, 6, 12, 24), short = c(.25, .5, 1, 2, 4, 6, 8, 12))
TH <- log(2) / 0.1; n_rep <- 300
rows <- list(); i <- 0
for (m in names(models)) for (d in names(designs)) for (cv in c(.05, .10, .20, .30)) {
  tt <- designs[[d]]; mm <- models[[m]]
  truth <- vapply(tt, function(x) sum(mm$A * exp(-mm$a * x)), 0)
  sdl <- sqrt(log(1 + cv^2))
  for (r in seq_len(n_rep)) {
    obs <- truth * exp(rnorm(length(tt), 0, sdl))
    o <- map(c("best", "last3", "last4"), ~ lam(tt, obs, .x))
    if (is.null(o[[1]])) next
    th <- unlist(map(o, "thalf")); i <- i + 1
    rows[[i]] <- tibble(model = m, design = d, cv = cv,
                        thalf_err = 100 * (o[[1]]$thalf - TH) / TH, adj = o[[1]]$adj,
                        span = o[[1]]$span,
                        spread = if (length(th) > 1) log(max(th) / min(th)) else NA_real_)
  }
}
sim <- bind_rows(rows) %>% mutate(bad = abs(thalf_err) > 20)

# Probability that a bad profile gets a more alarming score than a good one (ROC AUC)
auc <- function(score, y) {
  ok <- is.finite(score); score <- score[ok]; y <- y[ok]
  if (sum(y) == 0 || sum(!y) == 0) return(NA_real_)
  rk <- rank(score); (sum(rk[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y))
}
preds <- list("low adjusted R2" = -sim$adj, "short span (half-lives)" = -sim$span,
              "method disagreement" = sim$spread)
disc <- map_dfr(names(preds), function(nm) {
  s <- preds[[nm]]
  tibble(predictor = nm, pooled = auc(s, sim$bad)) %>%
    bind_cols(map_dfc(names(designs), ~ tibble(!!.x := auc(s[sim$design == .x], sim$bad[sim$design == .x]))))
}) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
print(disc); write_csv(disc, "flag_discrimination_auc.csv")

bins <- function(x, br) sim %>% mutate(bin = cut(.data[[x]], br)) %>% filter(!is.na(bin)) %>%
  group_by(bin) %>% summarise(n = n(), pct_bad = round(100 * mean(bad), 1),
                              rmse = round(sqrt(mean(thalf_err^2)), 1), .groups = "drop")
span_bins   <- bins("span",   c(0, 1, 1.5, 2, 3, 4, Inf))
spread_bins <- bins("spread", c(-0.001, 0.05, 0.1, 0.2, 0.4, Inf))
print(span_bins); print(spread_bins)
write_csv(span_bins, "span_bins.csv"); write_csv(spread_bins, "spread_bins.csv")
writeLines(capture.output(sessionInfo()), "sessionInfo_flag.txt")
