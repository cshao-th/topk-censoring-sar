if (!exists("save_result") || !exists("fit_2sls_oid"))
  stop("source functions_only_v2.R first")
suppressPackageStartupMessages(library(Matrix))

# ————————————————————————————————estimators
# just-identified 2SLS and curvature-based QMLE
tsls_fit <- function(y, X, HX, Hy, H2X, extra = NULL) {
  n   <- length(y)
  Xm  <- cbind(1, X, HX); if (!is.null(extra)) Xm <- cbind(Xm, extra)
  qrQ <- qr(Xm)
  zt  <- qr.resid(qrQ, H2X)   # instrument after controls
  hyt <- qr.resid(qrQ, Hy)   # endogenous regressor after controls
  pi1 <- sum(zt * hyt) / sum(zt * zt)
  e1  <- hyt - pi1 * zt
  F1  <- pi1^2 * sum(zt * zt) / (sum(e1^2) / (n - ncol(Xm) - 1))   # partial F (= t^2)
  lam <- sum(zt * y) / sum(zt * Hy)
  u   <- qr.resid(qrQ, y - lam * Hy)   # structural residual
  s2  <- sum(u^2) / (n - ncol(Xm) - 1)
  c(lambda = lam, se = sqrt(s2 * sum(zt^2)) / abs(sum(zt * Hy)), F1 = F1)
}

qmle_fit <- function(y, X, HX, Hy, omega, grid, logdet, extra = NULL) {
  n   <- length(y)
  Xm  <- cbind(1, X, HX); if (!is.null(extra)) Xm <- cbind(Xm, extra)
  qrQ <- qr(Xm)
  a <- qr.resid(qrQ, y); b <- qr.resid(qrQ, Hy)
  A <- sum(a * a); B <- sum(a * b); C <- sum(b * b)
  s2 <- function(l) (A - 2 * l * B + l^2 * C) / n
  d1 <- function(l) -(n / 2) * (2 * (l * C - B) / n) / s2(l) +
                     Re(sum(-omega / (1 - l * omega)))
  d2 <- function(l) {
    s <- s2(l); sp <- 2 * (l * C - B) / n
    -(n / 2) * ((2 * C / n) / s - (sp / s)^2) +
      Re(sum(-omega^2 / (1 - l * omega)^2))
  }
  lam <- grid[which.max(-(n / 2) * log(s2(grid)) + logdet)]
  for (k in 1:3) {
    step <- d1(lam) / d2(lam)
    if (!is.finite(step)) break
    lam <- min(max(lam - step, -0.99), 0.99)
  }
  c(lambda = lam, se = sqrt(-1 / d2(lam)))
}

# ————————————————————————————————Hausman and Bierens-X
# the two original detection components
hausman <- function(t2, tq) {
  d <- t2[["lambda"]] - tq[["lambda"]]
  v <- t2[["se"]]^2 - tq[["se"]]^2
  if (!is.finite(v) || v <= 0)
    return(c(d = d, ci_lo = NA, ci_hi = NA, stat = NA, p = NA))
  h <- 1.96 * sqrt(v); stat <- d^2 / v
  c(d = d, ci_lo = d - h, ci_hi = d + h, stat = stat, p = 1 - pchisq(stat, df = 1))
}

bierens_x <- function(y, X, HX, Hy, H, lam, t = 1.5, robust = TRUE, centred = TRUE, extra = NULL) {
  n  <- length(y)
  Xm <- cbind(1, X, HX); if (!is.null(extra)) Xm <- cbind(Xm, extra)
  es <- y - lam * Hy
  b  <- qr.coef(qr(Xm), es); eps <- as.numeric(es - Xm %*% b)
  s2 <- mean(eps^2); mu3 <- mean(eps^3); mu4 <- mean(eps^4)
  Sinv <- solve(diag(n) - lam * H)
  R  <- as.matrix(Matrix(H, sparse = TRUE) %*% Sinv)
  Xb <- as.numeric(Xm %*% b)
  v  <- as.numeric(y - Sinv %*% Xb)   # reduced-form residual
  RXb <- as.numeric(R %*% Xb)
  Z  <- cbind(RXb, Xm)
  if (centred) {
    Rq <- R - mean(diag(R)) * diag(n)
    Rs <- Rq + t(Rq); trRs2 <- sum(Rs * Rs)
    rd <- s2 / 2 * trRs2
  } else {
    Rs <- R + t(R); trRs2 <- sum(Rs * Rs)
    rd <- s2 / 2 * (trRs2 - (2 / n) * sum(diag(R))^2)
  }
  Om <- rbind(c(rd + sum(RXb^2), crossprod(RXb, Xm)),
              cbind(crossprod(Xm, RXb), crossprod(Xm))) / (n * s2)
  Oinv <- solve(Om); w1 <- Oinv[, 1]
  SinvZ <- Sinv %*% Z
  ex <- exp(t * atan(X - mean(X)))
  Psi1 <- as.numeric(crossprod(ex, Sinv)) -
          as.numeric((crossprod(ex, SinvZ) %*% Oinv %*% t(Z)) / (n * s2))
  psi1 <- -(1 / (n * s2)) * sum(ex * (SinvZ %*% w1))
  rbar <- if (centred) diag(R) - mean(diag(R)) else diag(R)
  lead <- if (robust) sum(Psi1^2 * eps^2) / n else s2 / n * sum(Psi1^2)
  A11 <- lead + s2^2 * trRs2 / (2 * n) * psi1^2 +
         2 * mu3 / n * psi1 * sum(rbar * Psi1) + (mu4 - 3 * s2^2) / n * psi1^2 * sum(rbar^2)
  M1 <- mean(v * ex)
  T1 <- n * M1^2 / A11
  c(stat = T1, p = 1 - pchisq(T1, df = 1))
}

# ————————————————————————————————helpers
# censored network preparation and outcome draws
prep_H <- function(G0, K, ret_seed) {
  G <- row_normalize(G0)
  H <- if (is.infinite(K)) G else row_normalize(apply_topk(G0, K, "random", seed = ret_seed))
  H2 <- H %*% H
  omega <- eigen(H, only.values = TRUE)$values
  grid <- seq(-0.99, 0.99, by = 0.001)
  list(H = H, H2 = H2, H3 = H2 %*% H, omega = omega, grid = grid,
       logdet = sapply(grid, function(l) sum(log(Mod(1 - l * omega)))))
}
draw_y <- function(G, S_inv, n, beta0, gamma0, sigma_eps, errors = "normal") {
  X <- rnorm(n)
  eps <- switch(errors,
    normal = sigma_eps * rnorm(n),
    t5     = sigma_eps * rt(n, df = 5) * sqrt(3 / 5),   # sd = sigma_eps
    hetero = sigma_eps * rnorm(n) * sqrt((1 + X^2) / 2),
    hetero_odd = sigma_eps * rnorm(n) * sqrt(1 + 0.8 * tanh(X)),
    hetero_degree = {
      dg <- rowSums(G > 0); sigma_eps * rnorm(n) * sqrt(dg / mean(dg)) },
    stop("errors must be normal, t5, hetero, hetero_odd or hetero_degree"))
  list(X = X, y = as.numeric(S_inv %*% (beta0 * X + gamma0 * as.numeric(G %*% X) + eps)))
}

# ————————————————————————————————validation
# one data set checked against ivreg
stage_A <- function() {
  G0 <- with_seed(NET_SEED, generate_network_v2(800, 8, 0.1))
  G <- row_normalize(G0); n <- nrow(G); S_inv <- solve(diag(n) - 0.4 * G)
  P <- prep_H(G0, 4, ret_seed = 1000)
  set.seed(1); d <- draw_y(G, S_inv, n, beta0 = 1, gamma0 = 0.3, sigma_eps = SIGMA_EPS)
  Hy <- as.numeric(P$H %*% d$y); HX <- as.numeric(P$H %*% d$X)
  H2X <- as.numeric(P$H2 %*% d$X)
  t2 <- tsls_fit(d$y, d$X, HX, Hy, H2X)
  tq <- qmle_fit(d$y, d$X, HX, Hy, P$omega, P$grid, P$logdet)
  dat <- data.frame(y = d$y, Hy = Hy, X = d$X, HX = HX, H2X = H2X)
  iv  <- AER::ivreg(y ~ Hy + X + HX | H2X + X + HX, data = dat)
  fs  <- summary(lm(Hy ~ H2X + X + HX, data = dat))$coefficients["H2X", "t value"]^2
  cat("\n=== STAGE A: validation (one data set, K = 4) ===\n")
  cat(sprintf("2SLS lambda : new %.6f | fit_2sls_slope %.6f | ivreg %.6f\n",
              t2[["lambda"]], fit_2sls_slope(d$y, d$X, H2X, HX, Hy),
              unname(coef(iv)["Hy"])))
  cat(sprintf("2SLS SE     : new %.6f | ivreg %.6f\n",
              t2[["se"]], unname(sqrt(diag(vcov(iv)))["Hy"])))
  cat(sprintf("partial F   : new %.4f | lm t-value squared %.4f\n", t2[["F1"]], fs))
  cat(sprintf("QMLE lambda : new %.6f | grid-only qmle_sar %.6f (should differ < 0.001)\n",
              tq[["lambda"]], qmle_sar(d$y, d$X, HX, Hy, P$grid, P$logdet)))
  hz <- hausman(t2, tq)
  cat(sprintf("Hausman     : d = %.4f, 95%% CI [%.4f, %.4f], T = %.2f, p = %.4f\n",
              hz[["d"]], hz[["ci_lo"]], hz[["ci_hi"]], hz[["stat"]], hz[["p"]]))
  bx  <- bierens_x(d$y, d$X, HX, Hy, P$H, tq[["lambda"]], robust = FALSE, centred = FALSE)
  bxr <- bierens_x(d$y, d$X, HX, Hy, P$H, tq[["lambda"]], robust = TRUE,  centred = FALSE)
  bxc <- bierens_x(d$y, d$X, HX, Hy, P$H, tq[["lambda"]], robust = TRUE,  centred = TRUE)
  cat(sprintf("Bierens-X   : T1 = %.4f (LPR as written) | %.4f (robust) | %.4f (robust + centred, default)",
              bx[["stat"]], bxr[["stat"]], bxc[["stat"]]))
  if (exists("lpr_test"))
    cat(sprintf(" | lpr_test %.4f (must equal the first)",
                lpr_test(d$y, d$X, HX, Hy, P$H, tq[["lambda"]], tY = 0.4)[["T1"]]))
  cat("\n")
}

# ————————————————————————————————runner
# two-component tool over caps, with Sargan
run_detection <- function(G0, label, K_values, n_sim = 300,
                          lambda0 = 0.4, beta0 = 1, gamma0 = 0.3,
                          sigma_eps = SIGMA_EPS, ret_seed = 1000, rng_seed = 900,
                          errors = "normal", t_bierens = 1.5, robust = TRUE,
                          centred = TRUE, network_note = "") {
  G <- row_normalize(G0); n <- nrow(G); S_inv <- solve(diag(n) - lambda0 * G)
  settings <- list(label = label, network_note = network_note, n = n, n_sim = n_sim,
                   K_values = K_values, lambda0 = lambda0, beta0 = beta0,
                   gamma0 = gamma0, sigma_eps = sigma_eps, errors = errors,
                   t_bierens = t_bierens, robust = robust, centred = centred,
                   ret_seed = ret_seed, rng_seed = rng_seed,
                   NET_SEED = NET_SEED, time = Sys.time())
  cat(sprintf("\n=== %s | n=%d, reps=%d, lambda0=%.2f, beta0=%.2f, gamma0=%.2f, sigma=%.3f, errors=%s ===\n",
              label, n, n_sim, lambda0, beta0, gamma0, sigma_eps, errors))
  cat(sprintf("%-4s %7s %7s %7s %7s %7s %8s %8s %8s %7s %6s\n", "K",
              "2SLS md", "QMLE md", "sd2SLS", "sdQMLE", "F med",
              "Hausman", "Bierens", "Combined", "Sargan", "undef"))
  out <- list()
  for (K in K_values) {
    P <- prep_H(G0, K, ret_seed)
    set.seed(rng_seed)   # same X, eps for every K
    m <- t(replicate(n_sim, {
      d  <- draw_y(G, S_inv, n, beta0, gamma0, sigma_eps, errors)
      Hy <- as.numeric(P$H %*% d$y); HX <- as.numeric(P$H %*% d$X)
      H2X <- as.numeric(P$H2 %*% d$X)
      t2 <- tsls_fit(d$y, d$X, HX, Hy, H2X)
      tq <- qmle_fit(d$y, d$X, HX, Hy, P$omega, P$grid, P$logdet)
      hz <- hausman(t2, tq)
      bx <- bierens_x(d$y, d$X, HX, Hy, P$H, tq[["lambda"]], t = t_bierens, robust = robust,
                      centred = centred)
      sp <- fit_2sls_oid(d$y, d$X, list(Hy = Hy, HX = HX, H2X = H2X,
                                       H3X = as.numeric(P$H3 %*% d$X)))[["sargan_p"]]
      c(l2 = t2[["lambda"]], se2 = t2[["se"]], F1 = t2[["F1"]],
        lq = tq[["lambda"]], se_q = tq[["se"]],
        d = hz[["d"]], ci_lo = hz[["ci_lo"]], ci_hi = hz[["ci_hi"]],
        p_h = hz[["p"]], T1 = bx[["stat"]], p_b = bx[["p"]], p_s = sp)
    }))
    out[[ifelse(is.infinite(K), "Inf", as.character(K))]] <- m
    comb <- (m[, "p_h"] < 0.025 & !is.na(m[, "p_h"])) | (m[, "p_b"] < 0.025 & !is.na(m[, "p_b"]))
    cat(sprintf("%-4s %7.3f %7.3f %7.3f %7.3f %7.0f %7.1f%% %7.1f%% %7.1f%% %6.1f%% %5.1f%%\n",
                ifelse(is.infinite(K), "Inf", K),
                median(m[, "l2"]), median(m[, "lq"]), sd(m[, "l2"]), sd(m[, "lq"]),
                median(m[, "F1"]),
                100 * mean(m[, "p_h"] < 0.05, na.rm = TRUE),
                100 * mean(m[, "p_b"] < 0.05, na.rm = TRUE),
                100 * mean(comb),
                100 * mean(m[, "p_s"] < 0.05, na.rm = TRUE),
                100 * mean(is.na(m[, "p_h"]))))
  }
  invisible(list(settings = settings, results = out))
}

false_discovery <- function(res, K = "4") {
  m <- res$results[[K]]
  sig <- abs(m[, "l2"] / m[, "se2"]) > 1.96
  comb <- (m[, "p_h"] < 0.025 & !is.na(m[, "p_h"])) | (m[, "p_b"] < 0.025 & !is.na(m[, "p_b"]))
  c(false_discovery = mean(sig),
    hausman_given_fd = mean(m[sig, "p_h"] < 0.05, na.rm = TRUE),
    combined_given_fd = mean(comb[sig]))
}

nets <- list(
  clustered = with_seed(NET_SEED, generate_network_v2(800, 8, 0.1)),
  random    = with_seed(NET_SEED, as.matrix(as_adjacency_matrix(sample_k_regular(800, 8))))
)

stage_A()

