if (!exists("prep_H") || !exists("tsls_fit")) stop("source detection_tool_v6.R first")

# ————————————————————————————————moment preparation
# zero-diagonal quadratic moments and Delta
gmm_prep <- function(P) {
  H <- P$H; H2 <- P$H2; n <- nrow(H)
  P1 <- H   # diag = 0
  P2 <- H2 - diag(diag(H2))   # diag = 0
  tr_ <- function(A, B) sum(A * t(B))   # tr(A B)
  Delta <- matrix(c(tr_(P1, P1 + t(P1)), tr_(P1, P2 + t(P2)),
                    tr_(P2, P1 + t(P1)), tr_(P2, P2 + t(P2))), 2, 2)
  list(P1 = P1, P2 = P2, P1s = P1 + t(P1), P2s = P2 + t(P2), Delta = Delta, n = n)
}

# ————————————————————————————————GMM fit
# two-step GMM with analytic gradient
gmm_fit <- function(y, X, HX, Hy, H2X, GP, lam_start = NULL, lam_start2 = NULL,
                    iterate = 1, weight = c("twostep", "identity")) {
  weight <- match.arg(weight)
  n <- length(y)
  Z <- cbind(1, X, HX); Q <- cbind(Z, H2X); D <- cbind(Hy, Z)   # d eps / d theta = -D
  th_names <- c("lambda", "alpha", "beta", "gamma")
  eps_of <- function(th) as.numeric(y - D %*% th)
  gvec <- function(th) {
    e <- eps_of(th)
    c(crossprod(Q, e), sum(e * (GP$P1 %*% e)), sum(e * (GP$P2 %*% e))) / n
  }
  Gmat <- function(th) {   # 6 x 4 Jacobian of g
    e <- eps_of(th)
    rbind(-crossprod(Q, D),
          -crossprod(as.numeric(GP$P1s %*% e), D),
          -crossprod(as.numeric(GP$P2s %*% e), D)) / n
  }
  if (is.null(lam_start)) lam_start <- tsls_fit(y, X, HX, Hy, H2X)[["lambda"]]
  start_of <- function(l) c(l, qr.coef(qr(Z), y - l * Hy))
  fit_from <- function(th) {
    W <- NULL
    for (it in seq_len(1 + iterate)) {
      e <- eps_of(th); s2 <- sum(e^2) / n
      if (weight == "identity") {
        W <- diag(6)
      } else {
        Omega <- rbind(cbind(s2 * crossprod(Q), matrix(0, 4, 2)),
                       cbind(matrix(0, 2, 4), s2^2 * GP$Delta)) / n
        W <- solve(Omega)
      }
      obj  <- function(t) { g <- gvec(t); as.numeric(t(g) %*% W %*% g) }
      grad <- function(t) { g <- gvec(t); as.numeric(2 * t(Gmat(t)) %*% W %*% g) }
      o <- optim(th, obj, grad, method = "BFGS", control = list(maxit = 300, reltol = 1e-9))
      th <- o$par
      if (weight == "identity") break
    }
    list(th = th, W = W, val = o$value, conv = o$convergence,
         gnorm = sqrt(sum(grad(th)^2)))
  }
  f1 <- fit_from(start_of(lam_start))
  gap <- NA
  if (!is.null(lam_start2)) {
    f2 <- fit_from(start_of(lam_start2))
    gap <- abs(f1$th[1] - f2$th[1])
    if (f2$val < f1$val) f1 <- f2   # keep the better optimum
  }
  th <- f1$th; W <- f1$W
  g <- gvec(th); G <- Gmat(th)
  V <- solve(t(G) %*% W %*% G) / n
  J <- n * as.numeric(t(g) %*% W %*% g)
  names(th) <- th_names
  c(lambda = th[["lambda"]], se = sqrt(V[1, 1]), J = J, p_J = 1 - pchisq(J, df = 2),
    beta = th[["beta"]], gamma = th[["gamma"]], conv = f1$conv, gnorm = f1$gnorm,
    start_gap = gap)
}

# ————————————————————————————————validation
# GMM against 2SLS and QMLE, uncensored
stage_A_gmm <- function() {
  G0 <- with_seed(NET_SEED, generate_network_v2(800, 8, 0.1))
  G <- row_normalize(G0); n <- nrow(G); S_inv <- solve(diag(n) - 0.4 * G)
  for (K in c(Inf, 4)) {
    P <- prep_H(G0, K, ret_seed = 1000); GP <- gmm_prep(P)
    set.seed(1); d <- draw_y(G, S_inv, n, 1, 0.3, SIGMA_EPS)
    Hy <- as.numeric(P$H %*% d$y); HX <- as.numeric(P$H %*% d$X); H2X <- as.numeric(P$H2 %*% d$X)
    t2 <- tsls_fit(d$y, d$X, HX, Hy, H2X)
    tq <- qmle_fit(d$y, d$X, HX, Hy, P$omega, P$grid, P$logdet)
    gm <- gmm_fit(d$y, d$X, HX, Hy, H2X, GP, lam_start = t2[["lambda"]], lam_start2 = tq[["lambda"]])
    gi <- gmm_fit(d$y, d$X, HX, Hy, H2X, GP, lam_start = t2[["lambda"]], lam_start2 = tq[["lambda"]],
                  weight = "identity")
    cat(sprintf("\n=== STAGE A (GMM), K = %s, one data set ===\n", ifelse(is.infinite(K), "Inf", K)))
    cat(sprintf("lambda : 2SLS %.4f (se %.4f) | QMLE %.4f (se %.4f) | GMM two-step %.4f (se %.4f) | GMM identity %.4f\n",
                t2[["lambda"]], t2[["se"]], tq[["lambda"]], tq[["se"]], gm[["lambda"]], gm[["se"]], gi[["lambda"]]))
    cat(sprintf("GMM    : beta %.3f gamma %.3f | J = %.2f (p = %.3f) | convergence %d, |grad| %.1e, gap between 2SLS and QMLE starts %.1e\n",
                gm[["beta"]], gm[["gamma"]], gm[["J"]], gm[["p_J"]], gm[["conv"]], gm[["gnorm"]], gm[["start_gap"]]))
  }
}

# ————————————————————————————————runner
# 2SLS, QMLE and GMM medians over caps
run_gmm_compare <- function(G0, label, K_values, n_sim = 300, lambda0 = 0.4,
                            beta0 = 1, gamma0 = 0.3, sigma_eps = SIGMA_EPS,
                            ret_seed = 1000, rng_seed = 900,
                            identity = FALSE, two_starts = FALSE) {
  G <- row_normalize(G0); n <- nrow(G); S_inv <- solve(diag(n) - lambda0 * G)
  cat(sprintf("\n=== %s | n=%d, reps=%d, lambda0=%.2f, sigma=%.3f ===\n", label, n, n_sim, lambda0, sigma_eps))
  cat(sprintf("%-4s %8s %8s %8s %8s %8s %8s %8s %8s %8s %8s\n", "K",
              "2SLS md", "QMLE md", "GMM2s md", "GMMid md", "sd2SLS", "sdQMLE", "sdGMM", "seGMM", "J rej", "max gap"))
  out <- list()
  for (K in K_values) {
    P <- prep_H(G0, K, ret_seed); GP <- gmm_prep(P)
    set.seed(rng_seed)
    m <- t(replicate(n_sim, {
      d  <- draw_y(G, S_inv, n, beta0, gamma0, sigma_eps)
      Hy <- as.numeric(P$H %*% d$y); HX <- as.numeric(P$H %*% d$X); H2X <- as.numeric(P$H2 %*% d$X)
      t2 <- tsls_fit(d$y, d$X, HX, Hy, H2X)
      tq <- qmle_fit(d$y, d$X, HX, Hy, P$omega, P$grid, P$logdet)
      gm <- gmm_fit(d$y, d$X, HX, Hy, H2X, GP, lam_start = t2[["lambda"]],
                    lam_start2 = if (two_starts) tq[["lambda"]] else NULL)
      lgi <- if (identity) gmm_fit(d$y, d$X, HX, Hy, H2X, GP, lam_start = t2[["lambda"]],
                                   weight = "identity")[["lambda"]] else NA
      c(l2 = t2[["lambda"]], lq = tq[["lambda"]], lg = gm[["lambda"]], lgi = lgi,
        se_g = gm[["se"]], p_J = gm[["p_J"]], conv = gm[["conv"]],
        gap = ifelse(is.na(gm[["start_gap"]]), 0, gm[["start_gap"]]))
    }))
    out[[ifelse(is.infinite(K), "Inf", as.character(K))]] <- m
    cat(sprintf("%-4s %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f %7.1f%% %8.1e%s\n",
                ifelse(is.infinite(K), "Inf", K),
                median(m[, "l2"]), median(m[, "lq"]), median(m[, "lg"]), median(m[, "lgi"], na.rm = TRUE),
                sd(m[, "l2"]), sd(m[, "lq"]), sd(m[, "lg"]), mean(m[, "se_g"]),
                100 * mean(m[, "p_J"] < 0.05), max(m[, "gap"]),
                ifelse(any(m[, "conv"] != 0), sprintf("  [%d non-converged]", sum(m[, "conv"] != 0)), "")))
  }
  invisible(list(settings = list(label = label, n = n, n_sim = n_sim, K_values = K_values,
                                 lambda0 = lambda0, beta0 = beta0, gamma0 = gamma0,
                                 sigma_eps = sigma_eps, ret_seed = ret_seed, rng_seed = rng_seed,
                                 moments = "Q=[1,X,HX,H2X]; P1=H; P2=H2-diag(H2)",
                                 identity = identity, two_starts = two_starts),
                 results = out))
}

# ————————————————————————————————run
# validation runs when the file is sourced
stage_A_gmm()

