if (!exists("gmm_prep") || !exists("ip")) stop("source functions_only_v2.R, detection_tool_v6.R, gmm_lee_v3.R first")

# ————————————————————————————————GMM pseudo-true value
# iterated minimiser of the expected moments
gmm_pseudo_true <- function(G_star, H_star, lambda0 = 0.4, beta0 = 1, gamma0 = 0.3,
                            sigma2 = 0.1, iters = 4, trace = FALSE) {
  G <- row_normalize(G_star); H <- row_normalize(H_star); n <- nrow(G); I <- diag(n)
  WG <- solve(I - lambda0 * G); A <- WG %*% (beta0 * I + gamma0 * G)
  H2 <- H %*% H; P1 <- H; P2 <- H2 - diag(diag(H2))
  basis <- list(A, H %*% A, I, H)   # C = A - lam HA - beta I - gamma H
  Nb    <- list(WG, H %*% WG)   # N = N0 - lam N1
  Qm    <- list(I, H, H2)   # instruments X, HX, H2X
  L  <- sapply(basis, function(b) sapply(Qm, function(q) ip(q, b)))
  quad_tabs <- function(P) {
    PB <- lapply(basis, function(b) P %*% b); PN <- lapply(Nb, function(v) P %*% v)
    list(Tc = sapply(PB, function(pb) sapply(basis, function(a) ip(a, pb))),
         Tn = sapply(PN, function(pn) sapply(Nb, function(a) ip(a, pn))))
  }
  T1 <- quad_tabs(P1); T2 <- quad_tabs(P2)
  TcI <- sapply(basis, function(b) sapply(basis, function(a) ip(a, b)))
  TnI <- sapply(Nb, function(b) sapply(Nb, function(a) ip(a, b)))
  EQQ <- rbind(c(1, 0, 0, 0),
               c(0, ip(I, I), ip(I, H), ip(I, H2)),
               c(0, ip(H, I), ip(H, H), ip(H, H2)),
               c(0, ip(H2, I), ip(H2, H), ip(H2, H2)))
  tr_ <- function(M, N) sum(M * t(N))
  Delta <- matrix(c(tr_(P1, P1 + t(P1)), tr_(P1, P2 + t(P2)),
                    tr_(P2, P1 + t(P1)), tr_(P2, P2 + t(P2))), 2, 2)
  Eg <- function(th) {
    cc <- c(1, -th[1], -th[2], -th[3]); nn <- c(1, -th[1])
    c(0, as.numeric(L %*% cc),
      as.numeric(cc %*% T1$Tc %*% cc) + sigma2 * as.numeric(nn %*% T1$Tn %*% nn),
      as.numeric(cc %*% T2$Tc %*% cc) + sigma2 * as.numeric(nn %*% T2$Tn %*% nn))
  }
  s2_of <- function(th) {
    cc <- c(1, -th[1], -th[2], -th[3]); nn <- c(1, -th[1])
    as.numeric(cc %*% TcI %*% cc) + sigma2 * as.numeric(nn %*% TnI %*% nn)
  }
  th <- c(lambda0, beta0, gamma0); s2 <- sigma2
  gaps <- numeric(iters)   # change per fixed-point step
  for (it in seq_len(iters)) {
    th_old <- th; s2_old <- s2
    Om <- rbind(cbind(s2 * EQQ, matrix(0, 4, 2)), cbind(matrix(0, 2, 4), s2^2 * Delta / n))
    W <- solve(Om)
    th <- optim(th, function(t) { e <- Eg(t); as.numeric(t(e) %*% W %*% e) },
                method = "BFGS", control = list(reltol = 1e-14))$par
    s2 <- s2_of(th)
    gaps[it] <- max(abs(th[1] - th_old[1]), abs(s2 - s2_old))
    if (trace) cat(sprintf("  GMM fixed point, step %d: lambda %.6f  sigma2* %.6f  change %.1e\n",
                           it, th[1], s2, gaps[it]))
  }
  c(lambda = th[1], beta = th[2], gamma = th[3], sigma2_star = s2, last_change = gaps[iters])
}

# ————————————————————————————————QMLE pseudo-true value
# grid maximiser of the limiting criterion
qmle_pseudo_lambda <- function(G_star, H_star, lambda0 = 0.4, beta0 = 1, gamma0 = 0.3, sigma2 = 0.1) {
  G <- row_normalize(G_star); H <- row_normalize(H_star); n <- nrow(G); I <- diag(n)
  W <- solve(I - lambda0 * G); B <- beta0 * I + gamma0 * G
  A0 <- W %*% B; A1 <- H %*% A0; N1 <- H %*% W
  At0 <- resid_tr(A0, list(I, H)); At1 <- resid_tr(A1, list(I, H))
  a <- c(ip(At0, At0), ip(At0, At1), ip(At1, At1)); e <- c(ip(W, W), ip(W, N1), ip(N1, N1))
  omega <- eigen(H, only.values = TRUE)$values; grid <- seq(-0.99, 0.99, by = 0.001)
  logdet <- sapply(grid, function(l) sum(log(Mod(1 - l * omega))))
  s2 <- (a[1] + sigma2 * e[1]) - 2 * grid * (a[2] + sigma2 * e[2]) + grid^2 * (a[3] + sigma2 * e[3])
  grid[which.min(log(s2) - (2 / n) * logdet)]
}

# ————————————————————————————————sanity check
# uncensored network must return true values
cat("\nSANITY (H = G):", paste(sprintf("%.4f", gmm_pseudo_true(nets$clustered, nets$clustered)[1:3]), collapse = " "),
    "(must be 0.4000 1.0000 0.3000)\n")
cat("\nFixed-point convergence (clustered, K = 4):\n")
invisible(gmm_pseudo_true(nets$clustered, apply_topk(nets$clustered, 4, "random", seed = 1000), trace = TRUE))

sim_gmm <- list(clustered = c("8" = 0.410, "6" = 0.452, "4" = 0.454, "3" = 0.424),   # simulated GMM medians, for comparison
                random    = c("8" = 0.396, "6" = 0.333, "4" = 0.255, "3" = 0.212))

# ————————————————————————————————K sweep
# limits and simulated medians by cap
cat(sprintf("\n%-10s %3s %9s %9s %9s %9s %9s\n", "network", "K", "2SLS lim", "QMLE #", "GMM *", "GMM sim", "gamma *"))
tab <- list()
for (nm in names(nets)) for (K in c(8, 6, 4, 3)) {
  G0 <- nets[[nm]]; H0 <- apply_topk(G0, K, "random", seed = 1000)
  G <- row_normalize(G0); H <- row_normalize(H0); W <- solve(diag(nrow(G)) - 0.4 * G)
  l2 <- lambda_star(G, H, H %*% H, W, 0.4)
  lq <- qmle_pseudo_lambda(G0, H0)
  gp <- gmm_pseudo_true(G0, H0)
  tab[[paste(nm, K)]] <- c(tsls = l2, qmle = lq, gmm = gp[["lambda"]], gmm_sim = sim_gmm[[nm]][[as.character(K)]],
                           gamma = gp[["gamma"]])
  cat(sprintf("%-10s %3d %9.3f %9.3f %9.3f %9.3f %9.3f\n", nm, K, l2, lq, gp[["lambda"]],
              sim_gmm[[nm]][[as.character(K)]], gp[["gamma"]]))
}

# ————————————————————————————————noise dependence
# limits as the error variance changes
cat(sprintf("\n%-8s %9s %9s\n", "sigma2", "QMLE #", "GMM *"))
H4 <- apply_topk(nets$clustered, 4, "random", seed = 1000)   # the Table 2 clustered pair
noise <- t(sapply(c(0.01, 0.1, 1, 3), function(s2)
  c(sigma2 = s2, qmle = qmle_pseudo_lambda(nets$clustered, H4, sigma2 = s2),
    gmm = gmm_pseudo_true(nets$clustered, H4, sigma2 = s2)[["lambda"]])))
for (i in seq_len(nrow(noise))) cat(sprintf("%-8.2f %9.3f %9.3f\n", noise[i, 1], noise[i, 2], noise[i, 3]))

save_result(list(ksweep = tab, noise = noise), "gmm_pseudo_true")
