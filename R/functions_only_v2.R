rm(list = ls())

# ————————————————————————————————settings
# global seeds, noise and results folder
RUN_ALL <- FALSE   # change to TRUE to run everything

library(igraph)
library(AER)
set.seed(42)

SIGMA_EPS   <- sqrt(0.1)   # variance 0.1 as in Bramoulle et al. (2009)
NET_SEED    <- 2024   # same network in all main tables
RESULTS_DIR <- "results"

with_seed <- function(seed, expr) {
  old <- if (exists(".Random.seed", envir = globalenv()))
    get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv())
          else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  expr
}

save_result <- function(obj, name) {
  dir.create(RESULTS_DIR, showWarnings = FALSE)
  file <- file.path(RESULTS_DIR,
                    paste0(name, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds"))
  saveRDS(list(result = obj, saved = Sys.time(), session = sessionInfo()), file)
  cat("saved:", file, "\n")
  invisible(file)
}

# ————————————————————————————————networks and censoring
# Watts-Strogatz graphs and nested Top-K retention
generate_network <- function(n, mu) {
  p <- mu / n
  G_star <- matrix(rbinom(n * n, size = 1, prob = p), n, n)
  diag(G_star) <- 0
  G_star
}

generate_network_v2 <- function(n, mu, rewire_prob = 0.1) {
  g <- sample_smallworld(dim = 1, size = n, nei = mu / 2, p = rewire_prob)
  as.matrix(as_adjacency_matrix(g))
}

row_normalize <- function(M) {
  rs <- rowSums(M)
  rs[rs == 0] <- 1
  M / rs
}

topk_core <- function(G_star, K, mode) {
  n <- nrow(G_star)
  H_star <- matrix(0, n, n)
  for (i in seq_len(n)) {
    friends_i <- which(G_star[i, ] == 1)
    if (mode == "random") {
      ord  <- friends_i[sample.int(length(friends_i))]   # random order drawn for every row
      keep <- ord[seq_len(min(length(ord), K))]
      H_star[i, keep] <- 1
      next
    }
    if (length(friends_i) <= K) { H_star[i, friends_i] <- 1; next }
    s <- ((i * 2654435761 + friends_i * 40503) %% 100000) / 100000   # hash rule, robustness check only
    keep <- friends_i[order(s, decreasing = TRUE)[1:K]]
    H_star[i, keep] <- 1
  }
  H_star
}

apply_topk <- function(G_star, K, mode, seed = NULL) {
  mode <- match.arg(mode, c("random", "ordered"))
  if (is.infinite(K)) return(G_star)
  if (mode == "ordered") return(topk_core(G_star, K, "ordered"))
  if (is.null(seed)) seed <- 1000
  with_seed(seed, topk_core(G_star, K, "random"))
}

# ————————————————————————————————data and estimators
# SAR outcomes, OLS, 2SLS, first-stage F
generate_sar_data <- function(n, G, lambda0, beta0, gamma0 = 0.3) {
  X   <- rnorm(n)
  eps <- SIGMA_EPS * rnorm(n)
  GX  <- as.numeric(G %*% X)
  S   <- diag(n) - lambda0 * G
  y   <- solve(S, X * beta0 + GX * gamma0 + eps)
  list(y = y, X = X, GX = GX, eps = eps)
}

build_regressors <- function(y, X, H) {
  list(
    Hy  = as.numeric(H %*% y),
    HX  = as.numeric(H %*% X),
    H2X = as.numeric((H %*% H) %*% X)
  )
}

estimate_ols <- function(y, X, H) {
  r <- build_regressors(y, X, H)
  fit <- lm(y ~ r$Hy + X + r$HX)
  unname(coef(fit)[2])
}

estimate_2sls <- function(y, X, H) {
  r <- build_regressors(y, X, H)
  stage1 <- lm(r$Hy ~ r$H2X + X + r$HX)
  Hy_hat <- fitted(stage1)
  stage2 <- lm(y ~ Hy_hat + X + r$HX)
  unname(coef(stage2)["Hy_hat"])
}

first_stage_F <- function(y, X, H) {
  r <- build_regressors(y, X, H)
  unrestricted <- lm(r$Hy ~ r$H2X + X + r$HX)
  restricted   <- lm(r$Hy ~ X + r$HX)
  unname(anova(restricted, unrestricted)$F[2])
}

# ————————————————————————————————Monte Carlo diagnostics
# K sweeps, coverage, placebo and consistency checks
run_one_replicate <- function(n, mu, lambda0, beta0, K,
                              gamma0 = 0.3, censor_mode = "random") {
  G_star <- generate_network_v2(n, mu, rewire_prob = 0.1)
  G      <- row_normalize(G_star)
  dat <- generate_sar_data(n, G, lambda0, beta0, gamma0)
  if (is.infinite(K)) { H <- G } else {
    H_star <- apply_topk(G_star, K, mode = censor_mode)
    H      <- row_normalize(H_star)
  }
  c(ols  = estimate_ols(dat$y, dat$X, H),
    sls2 = estimate_2sls(dat$y, dat$X, H),
    F1   = first_stage_F(dat$y, dat$X, H))
}

run_simulation_robust <- function(n = 200, mu = 8, lambda0 = 0.4, beta0 = 1,
                                  gamma0 = 0.3,
                                  K_values = c(3, 4, 5, 6, 7, 8, 10, Inf),
                                  n_sim = 500, censor_mode = "random") {
  results <- list()
  for (K in K_values) {
    cat(sprintf("Running K = %s ...\n", ifelse(is.infinite(K), "Inf", K)))
    sims <- t(replicate(n_sim,
      run_one_replicate(n, mu, lambda0, beta0, K, gamma0, censor_mode)))
    sims <- as.data.frame(sims)
    results[[as.character(K)]] <- data.frame(
      K = ifelse(is.infinite(K), Inf, K), estimator = c("OLS", "2SLS"),
      median_est  = c(median(sims$ols), median(sims$sls2)),
      bias_median = c(median(sims$ols) - lambda0, median(sims$sls2) - lambda0),
      IQR = c(IQR(sims$ols), IQR(sims$sls2)),
      mean_est = c(mean(sims$ols), mean(sims$sls2)),
      pct_extreme = c(mean(abs(sims$ols - lambda0) > 5),
                      mean(abs(sims$sls2 - lambda0) > 5)),
      median_F1 = c(NA, median(sims$F1)))
  }
  do.call(rbind, results)
}

validate_median <- function(n_rep = 200, gamma0 = 0.3) {
  cat(sprintf("\n=== Validation with gamma0 = %.1f over %d replicates ===\n",
              gamma0, n_rep))
  sims <- t(replicate(n_rep, {
    G_star <- generate_network_v2(200, mu = 8, rewire_prob = 0.1)
    G      <- row_normalize(G_star)
    dat    <- generate_sar_data(200, G, lambda0 = 0.4, beta0 = 1, gamma0 = gamma0)
    c(ols  = estimate_ols(dat$y, dat$X, G),
      sls2 = estimate_2sls(dat$y, dat$X, G),
      F1   = first_stage_F(dat$y, dat$X, G))
  }))
  sims <- as.data.frame(sims)
  cat(sprintf("  OLS median:        %.4f\n", median(sims$ols)))
  cat(sprintf("  2SLS median:       %.4f\n", median(sims$sls2)))
  cat(sprintf("  2SLS IQR:          %.4f\n", IQR(sims$sls2)))
  cat(sprintf("  median F (H2X):    %.2f\n", median(sims$F1)))
  invisible(sims)
}

if (RUN_ALL) {
  cat("================================================================================\n")
  cat("VALIDATION: Median over 200 replicates (no censoring, K = Inf)\n")
  cat("================================================================================\n")
  sims_gamma03 <- validate_median(200, gamma0 = 0.3)
  sims_gamma00 <- validate_median(200, gamma0 = 0.0)
}

if (RUN_ALL) {
  cat("\n=== Validation 2: Median F-stat across K values ===\n")
  for (K_test in c(3, 4, 5, 6, 8, 10, Inf)) {
    cat(sprintf("K = %-4s  ", ifelse(is.infinite(K_test), "Inf", K_test)))
    F_stats <- replicate(100, {
      G_star <- generate_network_v2(200, mu = 8, rewire_prob = 0.1)
      G      <- row_normalize(G_star)
      dat    <- generate_sar_data(200, G, lambda0 = 0.4, beta0 = 1, gamma0 = 0.3)
      if (is.infinite(K_test)) { H <- G } else {
        H <- row_normalize(apply_topk(G_star, K_test, mode = "random"))
      }
      first_stage_F(dat$y, dat$X, H)
    })
    cat(sprintf("median F = %6.2f  |  IQR = [%.2f, %.2f]\n",
                median(F_stats), quantile(F_stats, 0.25), quantile(F_stats, 0.75)))
  }
}

diagnose_consistency <- function(n_values = c(200, 500, 1000, 2000),
                                 mu = 8, lambda0 = 0.4, beta0 = 1,
                                 gamma0 = 0.3, rewire_prob = 0.1, n_rep = 300) {
  cat(sprintf("\n=== Consistency: fixed network per n, gamma0 = %.1f ===\n", gamma0))
  cat(sprintf("%-6s %10s %10s %10s %10s %10s\n", "n","OLS med","2SLS med","2SLS bias","IQR","med F"))
  out <- data.frame()
  for (n in n_values) {
    G_star <- generate_network_v2(n, mu, rewire_prob = rewire_prob)
    G      <- row_normalize(G_star)
    sims <- t(replicate(n_rep, {
      dat <- generate_sar_data(n, G, lambda0, beta0, gamma0)
      c(ols = estimate_ols(dat$y, dat$X, G), sls2 = estimate_2sls(dat$y, dat$X, G),
        F1 = first_stage_F(dat$y, dat$X, G))
    }))
    sims <- as.data.frame(sims)
    row <- data.frame(n=n, ols_med=median(sims$ols), sls2_med=median(sims$sls2),
                      bias=median(sims$sls2)-lambda0, iqr=IQR(sims$sls2), medF=median(sims$F1))
    out <- rbind(out, row)
    cat(sprintf("%-6d %10.4f %10.4f %10.4f %10.4f %10.2f\n",
                n, row$ols_med, row$sls2_med, row$bias, row$iqr, row$medF))
  }
  invisible(out)
}

diagnose_partial_r2 <- function(n = 200, mu = 8,
                                rewire_probs = c(0.05, 0.1, 0.3, 0.5, 1.0),
                                gamma0 = 0.3, n_rep = 100) {
  cat("\n=== Partial R^2 of H2X vs rewiring ===\n")
  cat(sprintf("%-8s %12s %12s %12s\n", "rewire", "clustering", "partial R2", "median F"))
  for (p in rewire_probs) {
    stats <- t(replicate(n_rep, {
      G_star <- generate_network_v2(n, mu, rewire_prob = p)
      G      <- row_normalize(G_star)
      dat    <- generate_sar_data(n, G, 0.4, 1, gamma0)
      r      <- build_regressors(dat$y, dat$X, G)
      resid_inst <- residuals(lm(r$H2X ~ dat$X + r$HX))
      resid_Hy   <- residuals(lm(r$Hy  ~ dat$X + r$HX))
      pr2 <- summary(lm(resid_Hy ~ resid_inst))$r.squared
      cl  <- transitivity(graph_from_adjacency_matrix(G_star, mode="undirected"), type="global")
      c(clust = cl, pr2 = pr2, F1 = first_stage_F(dat$y, dat$X, G))
    }))
    stats <- as.data.frame(stats)
    cat(sprintf("%-8.2f %12.3f %12.4f %12.2f\n",
                p, median(stats$clust, na.rm=TRUE), median(stats$pr2), median(stats$F1)))
  }
}

if (RUN_ALL) {
  cat("\n================================================================================\n")
  cat("DIAGNOSTIC A: Does 2SLS converge to lambda0 as n grows?\n")
  cat("================================================================================\n")
  diag_a <- diagnose_consistency(n_values = c(200, 500, 1000), mu = 8, gamma0 = 0.3)
  cat("\n================================================================================\n")
  cat("DIAGNOSTIC B: Where does instrument strength come from?\n")
  cat("================================================================================\n")
  diagnose_partial_r2(n = 200, rewire_probs = c(0.05, 0.1, 0.3, 0.5, 1.0), gamma0 = 0.3)
}

diagnose_ksweep_fast <- function(n = 800, mu = 8, lambda0 = 0.4, beta0 = 1, net_seed = NET_SEED,
                                 gamma0 = 0.3, rewire_prob = 0.1,
                                 K_values = c(3, 4, 5, 6, 8, 10, Inf),
                                 n_sim = 500, censor_mode = "random") {
  cat(sprintf("\n=== FAST K-sweep at n = %d, fixed network, gamma0 = %.1f, rewire = %.2f ===\n",
              n, gamma0, rewire_prob))
  cat(sprintf("%d replicates per K, censoring mode = %s\n\n", n_sim, censor_mode))
  G_star <- with_seed(net_seed, generate_network_v2(n, mu, rewire_prob = rewire_prob))
  G      <- row_normalize(G_star)
  S     <- diag(n) - lambda0 * G
  S_inv <- solve(S)
  fit_2sls_and_F <- function(y, X, H, H2X, HX, Hy) {
    stage1_un <- lm(Hy ~ H2X + X + HX); Hy_hat <- fitted(stage1_un)
    stage2 <- lm(y ~ Hy_hat + X + HX); slope <- unname(coef(stage2)["Hy_hat"])
    stage1_re <- lm(Hy ~ X + HX); Fstat <- unname(anova(stage1_re, stage1_un)$F[2])
    c(slope = slope, F = Fstat)
  }
  cat(sprintf("%-6s %10s %10s %10s %10s %10s\n", "K","2SLS med","bias","IQR","pct_ext","med F"))
  out <- data.frame()
  for (K in K_values) {
    if (is.infinite(K)) { H <- G } else {
      H <- row_normalize(apply_topk(G_star, K, mode = censor_mode))
    }
    HH <- H %*% H
    sims <- t(replicate(n_sim, {
      X   <- rnorm(n)
      eps <- SIGMA_EPS * rnorm(n)
      GX  <- as.numeric(G %*% X)
      y   <- as.numeric(S_inv %*% (X * beta0 + GX * gamma0 + eps))
      Hy  <- as.numeric(H  %*% y); HX <- as.numeric(H %*% X); H2X <- as.numeric(HH %*% X)
      fit_2sls_and_F(y, X, H, H2X, HX, Hy)
    }))
    sims <- as.data.frame(sims)
    row <- data.frame(K = ifelse(is.infinite(K), Inf, K),
      sls2_med = median(sims$slope), bias = median(sims$slope) - lambda0,
      IQR = IQR(sims$slope), pct_extreme = mean(abs(sims$slope - lambda0) > 5),
      medF = median(sims$F))
    out <- rbind(out, row)
    cat(sprintf("%-6s %10.4f %10.4f %10.4f %10.4f %10.2f\n",
                ifelse(is.infinite(K), "Inf", K),
                row$sls2_med, row$bias, row$IQR, row$pct_extreme, row$medF))
  }
  invisible(out)
}

if (RUN_ALL) {
  diag_c_final <- diagnose_ksweep_fast(
    n = 800, gamma0 = 0.3, rewire_prob = 0.1,
    K_values = c(3, 4, 5, 6, 7, 8, 10, Inf), n_sim = 500)
  save_result(diag_c_final, "ksweep")
}

robust_ksweep <- function(n = 800, mu = 8, lambda0 = 0.4, beta0 = 1,
                          gamma0 = 0.3, rewire_prob = 0.1,
                          K_values = c(3, 4, 5, 6, 7, 8, 10, Inf),
                          n_net = 30, n_sim = 150, censor_mode = "random",
                          verbose = TRUE) {
  cat(sprintf("\n=== ROBUSTNESS K-sweep: %d networks x %d reps, n = %d ===\n", n_net, n_sim, n))
  fit_2sls_and_F <- function(y, X, H, H2X, HX, Hy) {
    stage1_un <- lm(Hy ~ H2X + X + HX); Hy_hat <- fitted(stage1_un)
    stage2 <- lm(y ~ Hy_hat + X + HX); slope <- unname(coef(stage2)["Hy_hat"])
    stage1_re <- lm(Hy ~ X + HX); Fstat <- unname(anova(stage1_re, stage1_un)$F[2])
    c(slope = slope, F = Fstat)
  }
  one_network_curve <- function() {
    G_star <- generate_network_v2(n, mu, rewire_prob = rewire_prob)
    G <- row_normalize(G_star); S_inv <- solve(diag(n) - lambda0 * G)
    bias_by_K <- numeric(length(K_values)); F_by_K <- numeric(length(K_values))
    for (j in seq_along(K_values)) {
      K <- K_values[j]
      if (is.infinite(K)) { H <- G } else {
        H <- row_normalize(apply_topk(G_star, K, mode = censor_mode))
      }
      HH <- H %*% H
      sims <- t(replicate(n_sim, {
        X <- rnorm(n); eps <- SIGMA_EPS * rnorm(n)
        GX <- as.numeric(G %*% X)
        y  <- as.numeric(S_inv %*% (X * beta0 + GX * gamma0 + eps))
        fit_2sls_and_F(y, X, H, as.numeric(HH %*% X), as.numeric(H %*% X), as.numeric(H %*% y))
      }))
      sims <- as.data.frame(sims)
      bias_by_K[j] <- median(sims$slope) - lambda0; F_by_K[j] <- median(sims$F)
    }
    list(bias = bias_by_K, F = F_by_K)
  }
  bias_mat <- matrix(NA, nrow = n_net, ncol = length(K_values))
  F_mat    <- matrix(NA, nrow = n_net, ncol = length(K_values))
  colnames(bias_mat) <- colnames(F_mat) <- ifelse(is.infinite(K_values), "Inf", as.character(K_values))
  for (b in seq_len(n_net)) {
    res <- one_network_curve(); bias_mat[b, ] <- res$bias; F_mat[b, ] <- res$F
    if (verbose) cat(sprintf("  network %2d/%d done\n", b, n_net))
  }
  q10 <- apply(bias_mat, 2, quantile, 0.10); q50 <- apply(bias_mat, 2, median)
  q90 <- apply(bias_mat, 2, quantile, 0.90); Fmed <- apply(F_mat, 2, median)
  cat("\n=== BIAS distribution across networks (per K) ===\n")
  cat(sprintf("%-6s %10s %10s %10s %10s\n", "K","bias p10","bias p50","bias p90","med F"))
  for (j in seq_along(K_values))
    cat(sprintf("%-6s %10.4f %10.4f %10.4f %10.2f\n", colnames(bias_mat)[j], q10[j], q50[j], q90[j], Fmed[j]))
  if (all(c("4","3") %in% colnames(bias_mat))) {
    hump_holds <- bias_mat[,"4"] > bias_mat[,"3"]
    cat(sprintf("\n=== HUMP CHECK: bias(K=4) > bias(K=3) in %.1f%% of networks ===\n", 100*mean(hump_holds)))
  }
  invisible(list(bias_mat = bias_mat, F_mat = F_mat))
}

if (RUN_ALL) {
  probe <- robust_ksweep(n = 800, n_net = 5, n_sim = 50)
}

build_regressors_oid <- function(y, X, H, HH = NULL) {
  if (is.null(HH)) HH <- H %*% H
  HHH <- HH %*% H
  list(Hy = as.numeric(H %*% y), HX = as.numeric(H %*% X),
       H2X = as.numeric(HH %*% X), H3X = as.numeric(HHH %*% X))
}

fit_2sls_oid <- function(y, X, r) {
  df <- data.frame(y=y, Hy=r$Hy, X=X, HX=r$HX, H2X=r$H2X, H3X=r$H3X)
  fit <- ivreg(y ~ Hy + X + HX | H2X + H3X + X + HX, data = df)
  sm  <- summary(fit, diagnostics = TRUE)
  diag <- sm$diagnostics
  c(slope = unname(coef(fit)["Hy"]),
    weakF = unname(diag["Weak instruments", "statistic"]),
    sargan_p = unname(diag["Sargan", "p-value"]))
}

diagnose_ksweep_J <- function(n = 800, mu = 8, lambda0 = 0.4, beta0 = 1, net_seed = NET_SEED,
                              gamma0 = 0.3, rewire_prob = 0.1,
                              K_values = c(3, 4, 5, 6, 7, 8, 10, Inf),
                              n_sim = 500, censor_mode = "random", alpha = 0.05) {
  cat(sprintf("\n=== K-sweep with Sargan J, n = %d, fixed network, gamma0 = %.1f ===\n", n, gamma0))
  cat(sprintf("%d replicates per K, mode = %s, over-identified (H2X + H3X)\n\n", n_sim, censor_mode))
  G_star <- with_seed(net_seed, generate_network_v2(n, mu, rewire_prob = rewire_prob))
  G      <- row_normalize(G_star)
  S_inv  <- solve(diag(n) - lambda0 * G)
  cat(sprintf("%-6s %10s %10s %10s %12s\n", "K","2SLS med","bias","med weakF","Sargan rej%"))
  out <- data.frame()
  for (K in K_values) {
    if (is.infinite(K)) { H <- G } else {
      H <- row_normalize(apply_topk(G_star, K, mode = censor_mode))
    }
    HH <- H %*% H
    sims <- t(replicate(n_sim, {
      X   <- rnorm(n); eps <- SIGMA_EPS * rnorm(n)
      GX  <- as.numeric(G %*% X)
      y   <- as.numeric(S_inv %*% (X * beta0 + GX * gamma0 + eps))
      r   <- build_regressors_oid(y, X, H, HH)
      fit_2sls_oid(y, X, r)
    }))
    sims <- as.data.frame(sims)
    row <- data.frame(K = ifelse(is.infinite(K), Inf, K),
      sls2_med = median(sims$slope), bias = median(sims$slope) - lambda0,
      medWeakF = median(sims$weakF), sargan_rej = mean(sims$sargan_p < alpha, na.rm=TRUE))
    out <- rbind(out, row)
    cat(sprintf("%-6s %10.4f %10.4f %10.2f %11.1f%%\n",
                ifelse(is.infinite(K), "Inf", K),
                row$sls2_med, row$bias, row$medWeakF, 100 * row$sargan_rej))
  }
  invisible(out)
}

if (RUN_ALL) {
  diag_J <- diagnose_ksweep_J(
    n = 800, gamma0 = 0.3, rewire_prob = 0.1,
    K_values = c(3, 4, 5, 6, 7, 8, 10, Inf), n_sim = 500)
  save_result(diag_J, "sargan")
}

placebo_H_world <- function(n = 800, mu = 8, lambda0 = 0.4, beta0 = 1, net_seed = NET_SEED,
                            gamma0 = 0.3, rewire_prob = 0.1,
                            K_values = c(3, 4, 6, Inf),
                            n_sim = 300, censor_mode = "random") {
  cat("\n=== H-WORLD PLACEBO: data generated ON H, estimated WITH H ===\n")
  cat(sprintf("%-6s %10s %10s %10s %8s\n", "K","2SLS med","bias","med weakF","time(s)"))
  G_star <- with_seed(net_seed, generate_network_v2(n, mu, rewire_prob = rewire_prob))
  G      <- row_normalize(G_star)
  t_start <- Sys.time()
  for (K in K_values) {
    t_k <- Sys.time()
    if (is.infinite(K)) { H <- G } else {
      H <- row_normalize(apply_topk(G_star, K, mode = censor_mode))
    }
    HH <- H %*% H; S_inv <- solve(diag(n) - lambda0 * H)
    sims <- t(replicate(n_sim, {
      X <- rnorm(n); eps <- SIGMA_EPS * rnorm(n)
      HX_true <- as.numeric(H %*% X)
      y <- as.numeric(S_inv %*% (X * beta0 + HX_true * gamma0 + eps))
      r <- build_regressors_oid(y, X, H, HH)
      fit_2sls_oid(y, X, r)
    }))
    sims <- as.data.frame(sims)
    cat(sprintf("%-6s %10.4f %10.4f %10.2f %8.1f\n",
                ifelse(is.infinite(K), "Inf", K),
                median(sims$slope), median(sims$slope) - lambda0,
                median(sims$weakF),
                as.numeric(difftime(Sys.time(), t_k, units = "secs"))))
  }
  cat(sprintf("\n>>> Total time: %.1f s\n",
              as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
}

if (RUN_ALL) {
  placebo_H_world(n = 800, K_values = c(3, 4, 6, Inf), n_sim = 300)
}

coverage_ksweep <- function(n = 800, mu = 8, lambda0 = 0.4, beta0 = 1, net_seed = NET_SEED,
                            gamma0 = 0.3, rewire_prob = 0.1,
                            K_values = c(3, 4, 5, 6, 7, 8, 10, Inf),
                            n_sim = 500, censor_mode = "random", level = 0.95) {
  cat(sprintf("\n=== CI coverage, n = %d, nominal %.0f%% ===\n", n, 100*level))
  cat(sprintf("%-6s %10s %10s %12s %12s %8s\n", "K","2SLS med","bias","coverage%","med CI width","time(s)"))
  G_star <- with_seed(net_seed, generate_network_v2(n, mu, rewire_prob = rewire_prob))
  G      <- row_normalize(G_star)
  S_inv  <- solve(diag(n) - lambda0 * G)
  zc     <- qnorm(1 - (1 - level)/2)
  t_start <- Sys.time()
  out <- data.frame()
  for (K in K_values) {
    t_k <- Sys.time()
    if (is.infinite(K)) H <- G else
      H <- row_normalize(apply_topk(G_star, K, mode = censor_mode))
    HH <- H %*% H
    sims <- t(replicate(n_sim, {
      X   <- rnorm(n); eps <- SIGMA_EPS * rnorm(n)
      GX  <- as.numeric(G %*% X)
      y   <- as.numeric(S_inv %*% (X * beta0 + GX * gamma0 + eps))
      r   <- build_regressors_oid(y, X, H, HH)
      df  <- data.frame(y=y, Hy=r$Hy, X=X, HX=r$HX, H2X=r$H2X, H3X=r$H3X)
      fit <- ivreg(y ~ Hy + X + HX | H2X + H3X + X + HX, data = df)
      est <- unname(coef(fit)["Hy"])
      se  <- unname(sqrt(diag(vcov(fit)))["Hy"])
      lo  <- est - zc*se; hi <- est + zc*se
      c(slope = est, covered = (lo <= lambda0 && lambda0 <= hi), width = hi - lo)
    }))
    sims <- as.data.frame(sims)
    elapsed_k <- as.numeric(difftime(Sys.time(), t_k, units = "secs"))
    row <- data.frame(K = ifelse(is.infinite(K), Inf, K),
      med = median(sims$slope), bias = median(sims$slope) - lambda0,
      cov = mean(sims$covered), width = median(sims$width))
    out <- rbind(out, row)
    cat(sprintf("%-6s %10.4f %10.4f %11.1f%% %12.4f %8.1f\n",
                ifelse(is.infinite(K),"Inf",K),
                row$med, row$bias, 100*row$cov, row$width, elapsed_k))
  }
  cat(sprintf("\n>>> Total time: %.1f s\n",
              as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
  invisible(out)
}

if (RUN_ALL) {
  cov_tab <- coverage_ksweep(n = 800, K_values = c(3,4,5,6,7,8,10,Inf), n_sim = 500)
  save_result(cov_tab, "coverage")
}

cm_test_statistic <- function(y, X, r, H) {
  df  <- data.frame(y=y, Hy=r$Hy, X=X, HX=r$HX, H2X=r$H2X, H3X=r$H3X)
  fit <- ivreg(y ~ Hy + X + HX | H2X + H3X + X + HX, data = df)
  e   <- residuals(fit)
  z1 <- scale(r$H2X); z2 <- scale(r$H3X)
  psi <- cbind(exp(z1), exp(z2), z1^2, z2^2, cos(z1))
  n <- length(e); m <- crossprod(psi, e) / n
  V <- crossprod(psi * e) / n - tcrossprod(m)
  tryCatch(as.numeric(n * t(m) %*% solve(V) %*% m), error = function(err) NA)
}

cm_test_statistic_yside <- function(y, X, r, H) {
  df  <- data.frame(y=y, Hy=r$Hy, X=X, HX=r$HX, H2X=r$H2X, H3X=r$H3X)
  fit <- ivreg(y ~ Hy + X + HX | H2X + H3X + X + HX, data = df)
  e   <- residuals(fit)
  stage1 <- lm(r$Hy ~ r$H2X + r$H3X + X + r$HX)
  Hy_hat <- fitted(stage1)
  z <- as.numeric(scale(Hy_hat))
  psi <- cbind(z^2, z^3, exp(0.5 * z), cos(z))
  n <- length(e); m <- crossprod(psi, e) / n
  V <- crossprod(psi * e) / n - tcrossprod(m)
  tryCatch(as.numeric(n * t(m) %*% solve(V) %*% m), error = function(err) NA)
}

calibrate_cm_yside <- function(n = 800, mu = 8, lambda0 = 0.4, beta0 = 1, net_seed = NET_SEED,
                               gamma0 = 0.3, rewire_prob = 0.1, n_null = 300) {
  G_star <- with_seed(net_seed, generate_network_v2(n, mu, rewire_prob = rewire_prob))
  G <- row_normalize(G_star); S_inv <- solve(diag(n) - lambda0 * G); HH <- G %*% G
  null_stats <- replicate(n_null, {
    X <- rnorm(n); eps <- SIGMA_EPS * rnorm(n); GX <- as.numeric(G %*% X)
    y <- as.numeric(S_inv %*% (X*beta0 + GX*gamma0 + eps))
    r <- build_regressors_oid(y, X, G, HH)
    cm_test_statistic_yside(y, X, r, G)
  })
  quantile(null_stats, 0.95, na.rm = TRUE)
}

if (RUN_ALL) {
  t0 <- Sys.time()
  cv_y <- calibrate_cm_yside(n = 800, n_null = 200)
  cat(sprintf("95%% critical value (y-side) under H=G: %.2f   [%.1f s]\n",
              cv_y, as.numeric(difftime(Sys.time(), t0, units="secs"))))
  cat(sprintf("\n%-6s %12s %8s\n", "K", "CM-y rej%", "time(s)"))
  for (K in c(Inf, 4)) {
    t_k <- Sys.time()
    G_star <- with_seed(NET_SEED, generate_network_v2(800, 8, 0.1))
    G <- row_normalize(G_star); S_inv <- solve(diag(800) - 0.4*G)
    H <- if(is.infinite(K)) G else row_normalize(apply_topk(G_star, K, "random"))
    HH <- H %*% H
    stats <- replicate(100, {
      X <- rnorm(800); eps <- SIGMA_EPS * rnorm(800); GX <- as.numeric(G %*% X)
      y <- as.numeric(S_inv %*% (X + GX*0.3 + eps))
      r <- build_regressors_oid(y, X, H, HH)
      cm_test_statistic_yside(y, X, r, H)
    })
    cat(sprintf("%-6s %11.1f%% %8.1f\n", ifelse(is.infinite(K),"Inf",K),
                100*mean(stats > cv_y, na.rm=TRUE),
                as.numeric(difftime(Sys.time(), t_k, units="secs"))))
  }
}

fit_2sls_slope <- function(y, X, H2X, HX, Hy) {
  Hy_hat <- fitted(lm(Hy ~ H2X + X + HX))
  unname(coef(lm(y ~ Hy_hat + X + HX))["Hy_hat"])
}

step5_consistency <- function(K = 4, mu = 8, lambda0 = 0.4, beta0 = 1,
                              gamma0 = 0.3, rewire_prob = 0.1,
                              n_values = c(800, 1600, 3200),
                              n_sim = 300, censor_mode = "random") {
  cat(sprintf("\n=== STEP 5: fixed K = %s, growing n, %d reps each ===\n",
              ifelse(is.infinite(K), "Inf", K), n_sim))
  cat(sprintf("%-6s %10s %10s %10s %10s %8s\n", "n","2SLS med","bias","IQR","med F","time(s)"))
  t_start <- Sys.time(); out <- data.frame()
  for (n in n_values) {
    t_n <- Sys.time()
    G_star <- generate_network_v2(n, mu, rewire_prob = rewire_prob)
    G <- row_normalize(G_star); S_inv <- solve(diag(n) - lambda0 * G)
    if (is.infinite(K)) { H <- G } else {
      H <- row_normalize(apply_topk(G_star, K, mode = censor_mode))
    }
    HH <- H %*% H
    sims <- t(replicate(n_sim, {
      X <- rnorm(n); eps <- SIGMA_EPS * rnorm(n); GX <- as.numeric(G %*% X)
      y <- as.numeric(S_inv %*% (X * beta0 + GX * gamma0 + eps))
      Hy <- as.numeric(H %*% y); HX <- as.numeric(H %*% X); H2X <- as.numeric(HH %*% X)
      slope <- fit_2sls_slope(y, X, H2X, HX, Hy)
      un <- lm(Hy ~ H2X + X + HX); re <- lm(Hy ~ X + HX)
      Fv <- unname(anova(re, un)$F[2])
      c(slope = slope, F = Fv)
    }))
    sims <- as.data.frame(sims)
    elapsed_n <- as.numeric(difftime(Sys.time(), t_n, units = "secs"))
    row <- data.frame(n=n, med=median(sims$slope), bias=median(sims$slope)-lambda0,
                      IQR=IQR(sims$slope), medF=median(sims$F))
    out <- rbind(out, row)
    cat(sprintf("%-6d %10.4f %10.4f %10.4f %10.2f %8.1f\n",
                n, row$med, row$bias, row$IQR, row$medF, elapsed_n))
  }
  cat(sprintf("\n>>> Total time: %.1f s\n",
              as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
  invisible(out)
}

if (RUN_ALL) {
  step5_probe <- step5_consistency(K = 4, n_values = c(800, 3200), n_sim = 30)
  step5_final <- step5_consistency(K = 4, n_values = c(400, 800, 1600, 3200), n_sim = 200)
}

plim_2sls <- function(G, H, lambda0 = 0.4, beta0 = 1, gamma0 = 0.3,
                      include_intercept = TRUE) {
  n <- nrow(G); I <- diag(n)
  S <- I - lambda0 * G; S_inv <- solve(S)
  A <- S_inv %*% (beta0 * I + gamma0 * G)
  H2 <- H %*% H; Z <- matrix(0, n, n)
  MX <- list(y = A, Hy = H %*% A, X = I, HX = H, H2X = H2)
  ME <- list(y = S_inv, Hy = H %*% S_inv, X = Z, HX = Z, H2X = Z)
  mom <- function(a, b) (sum(MX[[a]] * MX[[b]]) + sum(ME[[a]] * ME[[b]])) / n
  Rn <- c("Hy", "X", "HX"); Vn <- c("H2X", "X", "HX")
  if (include_intercept) { Rn <- c("const", Rn); Vn <- c("const", Vn) }
  getmom <- function(a, b) {
    if (a == "const" && b == "const") return(1)
    if (a == "const" || b == "const") return(0)
    mom(a, b)
  }
  RV <- outer(Rn, Vn, Vectorize(getmom))
  VV <- outer(Vn, Vn, Vectorize(getmom))
  Vy <- sapply(Vn, function(v) getmom(v, "y"))
  VVi <- solve(VV)
  theta <- solve(RV %*% VVi %*% t(RV), RV %*% VVi %*% Vy)
  names(theta) <- Rn
  theta
}

validate_plim <- function(n = 800, mu = 8, lambda0 = 0.4, beta0 = 1, net_seed = NET_SEED,
                          gamma0 = 0.3, rewire_prob = 0.1,
                          K_values = c(3, 4, 5, 6, 7, 8, 10, Inf),
                          censor_mode = "random") {
  cat("\n=== ANALYTIC PLIM vs SIMULATION ===\n")
  cat(sprintf("%-6s %12s %12s %10s\n", "K","plim lambda*","plim bias","time(s)"))
  G_star <- with_seed(net_seed, generate_network_v2(n, mu, rewire_prob = rewire_prob))
  G <- row_normalize(G_star)
  for (K in K_values) {
    t_k <- Sys.time()
    H <- if (is.infinite(K)) G else row_normalize(apply_topk(G_star, K, mode = censor_mode))
    th <- plim_2sls(G, H, lambda0, beta0, gamma0)
    lam <- unname(th["Hy"])
    cat(sprintf("%-6s %12.4f %12.4f %10.1f\n", ifelse(is.infinite(K),"Inf",K),
                lam, lam - lambda0, as.numeric(difftime(Sys.time(), t_k, units="secs"))))
  }
}

if (RUN_ALL) {
  validate_plim(n = 800, K_values = c(3, 4, 5, 6, 7, 8, 10, Inf))
}

step5_improved <- function(K = 4, mu = 8, lambda0 = 0.4, beta0 = 1,
                           gamma0 = 0.3, rewire_prob = 0.1,
                           n_values = c(400, 800, 1600, 3200),
                           n_rep = 1000, sigma_eps = SIGMA_EPS,
                           censor_mode = "random") {
  cat(sprintf("\n=== STEP 5 IMPROVED: sigma_eps = %.3f, %d reps ===\n", sigma_eps, n_rep))
  cat(sprintf("%-6s %9s %9s %9s %8s %8s %8s %7s\n",
              "n","sim med","plim","diff","MCSE","diff/SE","IQR","t(s)"))
  out <- data.frame()
  for (nn in n_values) {
    t0 <- Sys.time(); set.seed(1000 + nn)
    G_star <- generate_network_v2(nn, mu, rewire_prob = rewire_prob)
    G <- row_normalize(G_star); S_inv <- solve(diag(nn) - lambda0 * G)
    H <- if (is.infinite(K)) G else row_normalize(apply_topk(G_star, K, mode = censor_mode))
    HH <- H %*% H
    lam_plim <- unname(plim_2sls(G, H, lambda0, beta0, gamma0)["Hy"])
    sims <- replicate(n_rep, {
      X <- rnorm(nn); eps <- sigma_eps * rnorm(nn)
      y <- as.numeric(S_inv %*% (X * beta0 + as.numeric(G %*% X) * gamma0 + eps))
      fit_2sls_slope(y, X, as.numeric(HH %*% X), as.numeric(H %*% X), as.numeric(H %*% y))
    })
    mcse <- 1.253 * sd(sims) / sqrt(n_rep); d <- median(sims) - lam_plim
    out <- rbind(out, data.frame(n=nn, med=median(sims), plim=lam_plim, diff=d, mcse=mcse, IQR=IQR(sims)))
    cat(sprintf("%-6d %9.4f %9.4f %+9.4f %8.4f %8.2f %8.4f %7.0f\n",
                nn, median(sims), lam_plim, d, mcse, d/mcse, IQR(sims),
                as.numeric(difftime(Sys.time(), t0, units="secs"))))
  }
  invisible(out)
}

if (RUN_ALL) {
  step5_tab <- step5_improved(K = 4, n_values = c(400, 800, 1600, 3200), n_rep = 1000)
  save_result(step5_tab, "step5")
}

clustering_sweep <- function(n = 800, mu = 8, lambda0 = 0.4, beta0 = 1,
                             gamma0 = 0.3,
                             K_values = c(Inf, 8, 7, 6, 5, 4, 3),
                             censor_mode = "random", n_draw = 5) {
  cat("\n=== CLUSTERING vs SIGN OF BIAS (bias = lambda* - 0.4) ===\n")
  cat(sprintf("%-14s %7s | %s\n", "network", "clust",
              paste(sprintf("%6s", c("Inf","8","7","6","5","4","3")), collapse=" ")))
  one <- function(G_star, label) {
    G <- row_normalize(G_star)
    cl <- transitivity(graph_from_adjacency_matrix(G_star, mode="undirected"), type="average")
    vals <- sapply(K_values, function(K) {
      if (is.infinite(K)) return(unname(plim_2sls(G, G, lambda0, beta0, gamma0)["Hy"]) - lambda0)
      draws <- if (censor_mode == "random") seq_len(n_draw) else 1
      mean(sapply(draws, function(d) {
        H <- row_normalize(apply_topk(G_star, K, censor_mode, seed = 1000 * d))
        unname(plim_2sls(G, H, lambda0, beta0, gamma0)["Hy"])
      })) - lambda0
    })
    cat(sprintf("%-14s %7.3f | %s\n", label, cl, paste(sprintf("%+6.3f", vals), collapse=" ")))
  }
  for (p in c(0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 1.0))
    one(with_seed(NET_SEED, generate_network_v2(n, mu, rewire_prob = p)), sprintf("WS p=%.2f", p))
  one(with_seed(NET_SEED, as.matrix(as_adjacency_matrix(sample_k_regular(n, mu)))), "regular")
  one(with_seed(NET_SEED, as.matrix(as_adjacency_matrix(sample_gnp(n, mu/(n-1))))), "Erdos-Renyi")
}

if (RUN_ALL) {
  clustering_sweep()
}

# ————————————————————————————————exact limits and mechanism
# trace limits, recapture decomposition, grid QMLE
ip <- function(M, N) sum(M * N) / nrow(M)   # trace inner product <M, N>

resid_tr <- function(Z, ctrl) {
  k <- length(ctrl); C <- matrix(0, k, k)
  for (a in 1:k) for (b in 1:k) C[a, b] <- ip(ctrl[[a]], ctrl[[b]])
  co <- solve(C, sapply(ctrl, function(A) ip(A, Z)))
  Z - Reduce(`+`, Map(function(cf, A) cf * A, co, ctrl))
}

lambda_star <- function(G, H, Zm, W, lambda0 = 0.4) {
  Zt <- resid_tr(Zm, list(diag(nrow(G)), H))
  lambda0 + lambda0 * ip(Zt, (G - H) %*% W) / ip(Zt, H %*% W)
}

mechanism_row <- function(G_star, K = 4, lambda0 = 0.4, mode = "random", seed = NULL) {
  n <- nrow(G_star); I <- diag(n)
  G <- row_normalize(G_star)
  H_star <- apply_topk(G_star, K, mode, seed = seed)
  H  <- row_normalize(H_star); H2 <- H %*% H
  W  <- solve(I - lambda0 * G)
  b_of <- function(Zm) { Zt <- resid_tr(Zm, list(I, H))
                         lambda0 * ip(Zt, (G - H) %*% W) / ip(Zt, H %*% W) }
  dropped <- (G_star > 0) & (H_star == 0)
  Zt   <- resid_tr(H2, list(I, H))
  H2o  <- H2; H2o[G_star > 0] <- 0; diag(H2o) <- 0
  H2d  <- H2; H2d[dropped] <- 0
  c(recap          = mean((H2 > 0)[dropped]),
    lead           = ip(Zt, G) / ip(Zt, H %*% G),   # bias as lambda0 -> 0
    bias           = b_of(H2),
    oracle_all     = b_of(H2o),
    oracle_dropped = b_of(H2d))
}

qmle_sar <- function(y, X, HX, Hy, grid, logdet) {
  qrQ <- qr(cbind(1, X, HX))
  a <- qr.resid(qrQ, y); b <- qr.resid(qrQ, Hy)
  s2 <- (sum(a * a) - 2 * grid * sum(a * b) + grid^2 * sum(b * b)) / length(y)
  grid[which.max(-length(y) / 2 * log(s2) + logdet)]
}

cat("\n=== All functions loaded. RUN_ALL =", RUN_ALL, "===\n")
cat("Version 2: random retention, SIGMA_EPS =", round(SIGMA_EPS, 3),
    ", NET_SEED =", NET_SEED, "\n")
cat("To run the three updated tables:\n")
cat("  diag_c_final <- diagnose_ksweep_fast(...)\n")
cat("  diag_J       <- diagnose_ksweep_J(...)\n")
cat("  coverage_ksweep(...)\n")
