if (!exists("gmm_prep") || !exists("qmle_pseudo_lambda")) stop("source gmm_lee_v3.R and gmm_pseudo_true.R first")

# ————————————————————————————————Q-GMM fit
# GMM from quadratic moments only
gmm_quad_fit <- function(y, X, HX, Hy, GP, lam_start) {
  n <- length(y); Z <- cbind(1, X, HX); D <- cbind(Hy, Z)   # linear moments from Z only
  eps_of <- function(th) as.numeric(y - D %*% th)
  gvec <- function(th) { e <- eps_of(th)
    c(crossprod(Z, e), sum(e * (GP$P1 %*% e)), sum(e * (GP$P2 %*% e))) / n }
  Gmat <- function(th) { e <- eps_of(th)
    rbind(-crossprod(Z, D), -crossprod(as.numeric(GP$P1s %*% e), D),
          -crossprod(as.numeric(GP$P2s %*% e), D)) / n }
  th <- c(lam_start, qr.coef(qr(Z), y - lam_start * Hy))
  for (it in 1:2) {
    e <- eps_of(th); s2 <- sum(e^2) / n
    Om <- rbind(cbind(s2 * crossprod(Z), matrix(0, 3, 2)),
                cbind(matrix(0, 2, 3), s2^2 * GP$Delta)) / n
    W <- solve(Om)
    o <- optim(th, function(t) { g <- gvec(t); as.numeric(t(g) %*% W %*% g) },
               function(t) { g <- gvec(t); as.numeric(2 * t(Gmat(t)) %*% W %*% g) },
               method = "BFGS", control = list(maxit = 300, reltol = 1e-9))
    th <- o$par
  }
  th <- unname(th)   # qr.coef names would corrupt the output
  g <- gvec(th); G <- Gmat(th); V <- solve(t(G) %*% W %*% G) / n
  J <- n * as.numeric(t(g) %*% W %*% g)   # over-identification statistic, chi2(1)
  c(lambda = th[1], se = sqrt(V[1, 1]), gamma = th[4], p_J = 1 - pchisq(J, 1), conv = o$convergence)
}

# ————————————————————————————————Q-GMM pseudo-true value
# expected-moment minimiser without H2X
gmm_quad_pseudo <- function(G_star, H_star, lambda0 = 0.4, beta0 = 1, gamma0 = 0.3, sigma2 = 0.1, iters = 4,
                            trace = FALSE) {
  G <- row_normalize(G_star); H <- row_normalize(H_star); n <- nrow(G); I <- diag(n)
  WG <- solve(I - lambda0 * G); A <- WG %*% (beta0 * I + gamma0 * G)
  H2 <- H %*% H; P1 <- H; P2 <- H2 - diag(diag(H2))
  basis <- list(A, H %*% A, I, H); Nb <- list(WG, H %*% WG); Qm <- list(I, H)   # X, HX only: no H2X
  L <- sapply(basis, function(b) sapply(Qm, function(q) ip(q, b)))
  quad_tabs <- function(P) { PB <- lapply(basis, function(b) P %*% b); PN <- lapply(Nb, function(v) P %*% v)
    list(Tc = sapply(PB, function(pb) sapply(basis, function(a) ip(a, pb))),
         Tn = sapply(PN, function(pn) sapply(Nb, function(a) ip(a, pn)))) }
  T1 <- quad_tabs(P1); T2 <- quad_tabs(P2)
  TcI <- sapply(basis, function(b) sapply(basis, function(a) ip(a, b)))
  TnI <- sapply(Nb, function(b) sapply(Nb, function(a) ip(a, b)))
  EZZ <- rbind(c(1, 0, 0), c(0, ip(I, I), ip(I, H)), c(0, ip(H, I), ip(H, H)))
  tr_ <- function(M, N) sum(M * t(N))
  Delta <- matrix(c(tr_(P1, P1 + t(P1)), tr_(P1, P2 + t(P2)), tr_(P2, P1 + t(P1)), tr_(P2, P2 + t(P2))), 2, 2)
  Eg <- function(th) { cc <- c(1, -th[1], -th[2], -th[3]); nn <- c(1, -th[1])
    c(0, as.numeric(L %*% cc),
      as.numeric(cc %*% T1$Tc %*% cc) + sigma2 * as.numeric(nn %*% T1$Tn %*% nn),
      as.numeric(cc %*% T2$Tc %*% cc) + sigma2 * as.numeric(nn %*% T2$Tn %*% nn)) }
  s2_of <- function(th) { cc <- c(1, -th[1], -th[2], -th[3]); nn <- c(1, -th[1])
    as.numeric(cc %*% TcI %*% cc) + sigma2 * as.numeric(nn %*% TnI %*% nn) }
  th <- c(lambda0, beta0, gamma0); s2 <- sigma2
  gaps <- numeric(iters)
  for (it in seq_len(iters)) {
    th_old <- th; s2_old <- s2
    Om <- rbind(cbind(s2 * EZZ, matrix(0, 3, 2)), cbind(matrix(0, 2, 3), s2^2 * Delta / n)); W <- solve(Om)
    th <- optim(th, function(t) { e <- Eg(t); as.numeric(t(e) %*% W %*% e) }, method = "BFGS",
                control = list(reltol = 1e-14))$par
    s2 <- s2_of(th)
    gaps[it] <- max(abs(th[1] - th_old[1]), abs(s2 - s2_old))
    if (trace) cat(sprintf("  Q-GMM fixed point, step %d: lambda %.6f  sigma2* %.6f  change %.1e\n",
                           it, th[1], s2, gaps[it]))
  }
  c(lambda = th[1], beta = th[2], gamma = th[3], last_change = gaps[iters])
}

# ————————————————————————————————sanity check
# uncensored network must return true values
cat("\nSANITY (H = G), quad-only pseudo-true:",
    paste(sprintf("%.4f", gmm_quad_pseudo(nets$clustered, nets$clustered)[1:3]), collapse = " "), "(must be 0.4 1 0.3)\n")
cat("\nFixed-point convergence, Q-GMM (clustered, K = 4):\n")
invisible(gmm_quad_pseudo(nets$clustered, apply_topk(nets$clustered, 4, "random", seed = 1000), trace = TRUE))

# ————————————————————————————————K sweep
# medians, spread and J rejections by cap
cat(sprintf("\n%-10s %4s %8s %8s %8s %8s %8s %8s %8s %8s\n", "network", "K",
            "2SLS md", "QMLE md", "Q-GMM md", "Q-GMM *", "sd2SLS", "sdQMLE", "sdQGMM", "seQGMM"))
quad_sweep <- list()
for (nm in names(nets)) for (K in c(Inf, 6, 4, 3)) {
  G0 <- nets[[nm]]; G <- row_normalize(G0); n <- nrow(G); S_inv <- solve(diag(n) - 0.4 * G)
  P <- prep_H(G0, K, 1000); GP <- gmm_prep(P)
  H0 <- if (is.infinite(K)) G0 else apply_topk(G0, K, "random", seed = 1000)
  ps <- gmm_quad_pseudo(G0, H0)
  set.seed(900)
  m <- t(replicate(300, {
    d <- draw_y(G, S_inv, n, 1, 0.3, SIGMA_EPS)
    Hy <- as.numeric(P$H %*% d$y); HX <- as.numeric(P$H %*% d$X); H2X <- as.numeric(P$H2 %*% d$X)
    l2 <- tsls_fit(d$y, d$X, HX, Hy, H2X)[["lambda"]]
    lq <- qmle_fit(d$y, d$X, HX, Hy, P$omega, P$grid, P$logdet)[["lambda"]]
    gq <- gmm_quad_fit(d$y, d$X, HX, Hy, GP, lam_start = lq)   # start from the QMLE
    c(l2 = l2, lq = lq, lg = gq[["lambda"]], se = gq[["se"]], gam = gq[["gamma"]], p_J = gq[["p_J"]], conv = gq[["conv"]])
  }))
  key <- paste(nm, ifelse(is.infinite(K), "Inf", K)); quad_sweep[[key]] <- list(sim = m, pseudo = ps)
  cat(sprintf("%-10s %4s %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f%s\n", nm, ifelse(is.infinite(K), "Inf", K),
              median(m[, "l2"]), median(m[, "lq"]), median(m[, "lg"]), ps[["lambda"]],
              sd(m[, "l2"]), sd(m[, "lq"]), sd(m[, "lg"]), mean(m[, "se"]),
              ifelse(any(m[, "conv"] != 0), sprintf("  [%d non-conv]", sum(m[, "conv"] != 0)), "")))
}
cat(sprintf("\n(J rejection at 5%%: %s)\n",
            paste(sapply(names(quad_sweep), function(k) sprintf("%s %.1f%%", k, 100 * mean(quad_sweep[[k]]$sim[, "p_J"] < 0.05))), collapse = "; ")))
save_result(quad_sweep, "gmm_quad_only_ksweep")

# ————————————————————————————————noise dependence
# three limits as the error variance changes
cat(sprintf("\n%-8s %9s %9s %9s\n", "sigma2", "QMLE #", "GMM *", "Q-GMM *"))
H4 <- apply_topk(nets$clustered, 4, "random", seed = 1000)   # the Table 2 clustered pair
noise_q <- t(sapply(c(0.001, 0.01, 0.1, 1, 3, 30), function(s2) c(sigma2 = s2,
  qmle = qmle_pseudo_lambda(nets$clustered, H4, sigma2 = s2),
  gmm  = gmm_pseudo_true(nets$clustered, H4, sigma2 = s2)[["lambda"]],
  quad = gmm_quad_pseudo(nets$clustered, H4, sigma2 = s2)[["lambda"]])))
for (i in seq_len(nrow(noise_q))) cat(sprintf("%-8g %9.3f %9.3f %9.3f\n", noise_q[i, 1], noise_q[i, 2], noise_q[i, 3], noise_q[i, 4]))
save_result(noise_q, "gmm_quad_only_noise")

cat("\nquad-only gamma* (true 0.3):",
    paste(sapply(names(quad_sweep), function(k) sprintf("%s %.3f", k, quad_sweep[[k]]$pseudo[["gamma"]])), collapse = "; "), "\n")
