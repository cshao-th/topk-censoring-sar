if (!exists("tsls_fit") || !exists("prep_H")) stop("source functions_only_v2.R and detection_tool_v6.R first")

# ————————————————————————————————coverage function
# median, coverage and width by cap
coverage_ji <- function(G0, label, K_values = c(Inf, 8, 6, 4, 3), n_sim = 300, lambda0 = 0.4,   # uncensored plus the four caps
                        beta0 = 1, gamma0 = 0.3, sigma_eps = SIGMA_EPS, ret_seed = 1000, rng_seed = 900) {
  G <- row_normalize(G0); n <- nrow(G); S_inv <- solve(diag(n) - lambda0 * G); z <- qnorm(0.975)   # nominal 95% intervals
  cat(sprintf("\n=== %s | n=%d, reps=%d, sigma2=%.2f ===\n", label, n, n_sim, sigma_eps^2))
  cat(sprintf("%-4s %9s %9s %10s %9s %9s %10s %7s\n", "K", "2SLS md", "cov 2SLS", "width 2SLS",
              "QMLE md", "cov QMLE", "width QMLE", "F md"))
  out <- list()
  for (K in K_values) {
    P <- prep_H(G0, K, ret_seed)
    set.seed(rng_seed)
    m <- t(replicate(n_sim, {
      d <- draw_y(G, S_inv, n, beta0, gamma0, sigma_eps)
      Hy <- as.numeric(P$H %*% d$y); HX <- as.numeric(P$H %*% d$X); H2X <- as.numeric(P$H2 %*% d$X)
      t2 <- tsls_fit(d$y, d$X, HX, Hy, H2X)   # just-identified 2SLS, instrument H2X
      tq <- qmle_fit(d$y, d$X, HX, Hy, P$omega, P$grid, P$logdet)
      c(l2 = t2[["lambda"]], se2 = t2[["se"]], F1 = t2[["F1"]], lq = tq[["lambda"]], seq = tq[["se"]])
    }))
    cov2 <- mean(abs(m[, "l2"] - lambda0) <= z * m[, "se2"])   # share of intervals covering lambda0
    covq <- mean(abs(m[, "lq"] - lambda0) <= z * m[, "seq"])
    out[[ifelse(is.infinite(K), "Inf", as.character(K))]] <- m
    cat(sprintf("%-4s %9.3f %8.1f%% %10.3f %9.3f %8.1f%% %10.3f %7.0f\n", ifelse(is.infinite(K), "Inf", K),
                median(m[, "l2"]), 100 * cov2, median(2 * z * m[, "se2"]),
                median(m[, "lq"]), 100 * covq, median(2 * z * m[, "seq"]), median(m[, "F1"])))
  }
  invisible(out)
}

# ————————————————————————————————options
# noise level, networks and replications
COV_SIGMA2 <- if (exists("COV_SIGMA2")) COV_SIGMA2 else 0.1   # set 3 before sourcing for high noise
COV_NETS   <- if (exists("COV_NETS")) COV_NETS else c("clustered", "random")
COV_NSIM   <- if (exists("COV_NSIM")) COV_NSIM else 300

# ————————————————————————————————run and save
# both networks at the chosen noise
cov_res <- lapply(setNames(COV_NETS, COV_NETS), function(nm)
  coverage_ji(nets[[nm]], sprintf("%s, sigma2 = %.1f", nm, COV_SIGMA2), sigma_eps = sqrt(COV_SIGMA2), n_sim = COV_NSIM))
save_result(cov_res, sprintf("coverage_just_identified_s%s", gsub("\\.", "p", as.character(COV_SIGMA2))))
cat("\nReading: at K = Inf both coverages should be near 95%. Rough expectation at K = 4, clustered:\n",
    "2SLS about 10-15% (bias 0.31, sd 0.10), QMLE about 70% (bias 0.06, sd 0.05). The October\n",
    "draft's 0.6% is the over-identified 2SLS with a different pseudo-true value (bias 0.38).\n")
