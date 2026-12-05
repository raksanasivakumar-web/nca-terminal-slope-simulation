
library(PKNCA)
set.seed(1)


exprs <- parse("nca_simulation_study.R")
for (e in exprs) { eval(e, globalenv()); if (exists("nca_sim")) break }

tt  <- c(0, 0.25, 0.5, 1, 2, 4, 6, 8, 12, 24, 36)
tru <- function(t) 6 * exp(-1.2 * t) + 3 * exp(-0.1 * t)
n   <- 300
res <- lapply(seq_len(n), function(i) {
  conc <- tru(tt) * exp(rnorm(length(tt), 0, sqrt(log(1 + 0.10^2))))   # 10% lognormal error
  mine <- nca_sim(tt, conc, "best_adjr2", "linlog", "backextrap")
  d <- data.frame(id = 1, time = tt, conc = conc)
  conc_obj <- PKNCAconc(d, conc ~ time | id)
  dose_obj <- PKNCAdose(data.frame(id = 1, time = 0, dose = 1), dose ~ time | id, route = "intravascular")
  out <- pk.nca(PKNCAdata(conc_obj, dose_obj,
        intervals = data.frame(start = 0, end = Inf, aucinf.obs = TRUE, half.life = TRUE),
        options = list(auc.method = "lin up/log down")))
  r <- as.data.frame(out$result)
  data.frame(i = i,
             auc_mine = mine["AUCinf"], auc_pknca = r$PPORRES[r$PPTESTCD == "aucinf.obs"],
             th_mine  = mine["t_half"], th_pknca  = r$PPORRES[r$PPTESTCD == "half.life"])
})
res <- do.call(rbind, res)
res$auc_diff_pct <- 100 * (res$auc_mine / res$auc_pknca - 1)
res$th_diff_pct  <- 100 * (res$th_mine  / res$th_pknca  - 1)
print(summary(res[, c("auc_diff_pct", "th_diff_pct")]))
cat("Profiles with a difference above 0.01%:", sum(abs(res$auc_diff_pct) > 0.01 | abs(res$th_diff_pct) > 0.01, na.rm = TRUE), "of", n, "\n")
write.csv(res, "pknca_crosscheck.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "sessionInfo_crosscheck.txt")
