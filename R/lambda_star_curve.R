local({

# ————————————————————————————————helpers and benchmarks
# trace inner product, 2SLS and QMLE benchmarks
ip      <- function(M, N) sum(M * N) / nrow(M)   # <M, N> = tr(M N)/n
rownorm <- function(A) { d <- rowSums(A); d[d == 0] <- 1; A / d }

censor <- function(Astar, K, seed = 1) {
  set.seed(seed)
  H <- matrix(0, nrow(Astar), ncol(Astar))
  for (i in seq_len(nrow(Astar))) {
    nb <- which(Astar[i, ] > 0)
    if (length(nb) > 0) {
      ord <- nb[sample.int(length(nb))]
      H[i, ord[seq_len(min(K, length(nb)))]] <- 1
    }
  }
  H
}

pmat <- function(H) {
  n  <- nrow(H); H2 <- H %*% H
  a  <- sum(diag(H2)) / n
  b  <- ip(H, H2) / ip(H, H)
  H2 - a * diag(n) - b * H
}

tsls_star <- function(G, H, l0, P = pmat(H)) {
  if (l0 == 0) return(ip(P, G) / ip(P, H %*% G))   # the recapture term R
  Si <- solve(diag(nrow(G)) - l0 * G)
  ip(P, Si) / ip(P, H %*% Si)
}

tsls_general <- function(G, H, l0, b0, g0, P = pmat(H)) {
  n <- nrow(G)
  A <- solve(diag(n) - l0 * G, b0 * diag(n) + g0 * G)
  ip(P, A) / ip(P, H %*% A)
}

qmle_star <- function(G, H, l0, b0 = 1, g0 = 0.3, sigma2 = 0.1,
                      omega = eigen(H, only.values = TRUE)$values) {
  n <- nrow(G); I <- diag(n)
  Si  <- solve(I - l0 * G)
  A   <- Si %*% (b0 * I + g0 * G)
  HA  <- H %*% A; HSi <- H %*% Si
  hh  <- ip(H, H)
  cA  <- c(ip(A, A),   ip(A, HA),   ip(HA, HA))
  cB  <- c(ip(Si, Si), ip(Si, HSi), ip(HSi, HSi))
  tA  <- c(sum(diag(A)) / n, sum(diag(HA)) / n)
  hA  <- c(ip(H, A), ip(H, HA))
  obj <- function(l) {
    s2 <- (cA[1] - 2 * l * cA[2] + l^2 * cA[3]) +
          sigma2 * (cB[1] - 2 * l * cB[2] + l^2 * cB[3]) -
          (tA[1] - l * tA[2])^2 - (hA[1] - l * hA[2])^2 / hh
    mean(log(Mod(1 - l * omega))) - 0.5 * log(s2)
  }
  optimize(obj, c(-0.99, 0.99), maximum = TRUE, tol = 1e-8)$maximum
}

# ————————————————————————————————network pairs
# Table 2 pairs, or igraph fallback
USER_FUNS <- all(sapply(c("generate_network_v2", "apply_topk", "with_seed",
                          "NET_SEED"), exists))
RET_SEED_T2 <- 1000   # retention seed of the Table 2 pairs
if (USER_FUNS) {
  suppressPackageStartupMessages(library(igraph))
  message("Using generate_network_v2 / apply_topk of functions_only_v2.R ",
          "(NET_SEED = ", NET_SEED, ", retention seed = ", RET_SEED_T2, ").")
  Gstar_cl <- with_seed(NET_SEED, generate_network_v2(800, 8, 0.1))
  Gstar_rr <- with_seed(NET_SEED, as.matrix(as_adjacency_matrix(sample_k_regular(800, 8))))
  topk <- function(Gs, K, seed) apply_topk(Gs, K, "random", seed = seed)
} else {
  if (!requireNamespace("igraph", quietly = TRUE)) install.packages("igraph")
  if (!exists("NET_SEED")) NET_SEED <- 1
  message("functions_only_v2.R not loaded: rebuilding the networks with igraph ",
          "(NET_SEED = ", NET_SEED, "); values will differ slightly from Table 2.")
  set.seed(NET_SEED)
  Gstar_cl <- as.matrix(igraph::as_adjacency_matrix(
    igraph::sample_smallworld(1, 800, 4, 0.1), sparse = FALSE))
  set.seed(NET_SEED)
  Gstar_rr <- as.matrix(igraph::as_adjacency_matrix(
    igraph::sample_k_regular(800, 8), sparse = FALSE))
  topk <- function(Gs, K, seed) censor(Gs, K, seed)
}
Gstar_cl <- as.matrix(Gstar_cl); Gstar_rr <- as.matrix(Gstar_rr)
G_cl <- rownorm(Gstar_cl); H_cl <- rownorm(topk(Gstar_cl, 4, RET_SEED_T2))
G_rr <- rownorm(Gstar_rr); H_rr <- rownorm(topk(Gstar_rr, 4, RET_SEED_T2))

# ————————————————————————————————checks against Table 2
# benchmarks must reproduce the table
check <- function(x, target, label)
  cat(sprintf("%-26s %.3f   Table 2: %.3f%s\n", label, x, target,
              if (abs(x - target) > 0.002) "   <-- not the Table 2 pair" else ""))
check(tsls_star(G_cl, H_cl, 0.4), 0.720, "2SLS, clustered")
check(tsls_star(G_rr, H_rr, 0.4), 0.229, "2SLS, random regular")
check(tsls_star(G_cl, H_cl, 0),   0.539, "2SLS, clustered, l0 = 0")
check(qmle_star(G_cl, H_cl, 0.4), 0.462, "QMLE, clustered")
check(qmle_star(G_rr, H_rr, 0.4), 0.271, "QMLE, random regular")
check(qmle_star(G_cl, G_cl, 0.4), 0.400, "QMLE, no censoring (H = G)")

coefs <- rbind(c(1, 0.3), c(2, 0.3), c(1, 1), c(1, -0.3), c(0.5, 0.6))
inv <- data.frame(beta0 = coefs[, 1], gamma0 = coefs[, 2],
  tsls = apply(coefs, 1, function(cf) tsls_general(G_cl, H_cl, 0.4, cf[1], cf[2])),
  qmle = apply(coefs, 1, function(cf) qmle_star(G_cl, H_cl, 0.4, cf[1], cf[2])))
cat("\nInvariance check (clustered, K = 4, lambda0 = 0.4, sigma2 = 0.1):\n")
print(round(inv, 3))

# ————————————————————————————————curves and figure
# benchmarks over lambda0, two-panel figure
grid <- seq(0, 0.9, by = 0.05)   # true peer effects of Figure 2
om_cl <- eigen(H_cl, only.values = TRUE)$values
om_rr <- eigen(H_rr, only.values = TRUE)$values
P_cl <- pmat(H_cl); P_rr <- pmat(H_rr)
res <- data.frame(
  lambda0 = grid,
  tsls_cl = sapply(grid, function(l) tsls_star(G_cl, H_cl, l, P_cl)),
  tsls_rr = sapply(grid, function(l) tsls_star(G_rr, H_rr, l, P_rr)),
  qmle_cl = sapply(grid, function(l) qmle_star(G_cl, H_cl, l, omega = om_cl)),
  qmle_rr = sapply(grid, function(l) qmle_star(G_rr, H_rr, l, omega = om_rr)))
res$bias_tsls_cl <- res$tsls_cl - grid
res$bias_tsls_rr <- res$tsls_rr - grid
res$bias_qmle_cl <- res$qmle_cl - grid
res$bias_qmle_rr <- res$qmle_rr - grid
cat("\nBenchmarks by lambda0 (K = 4, beta0 = 1, gamma0 = 0.3, sigma2 = 0.1):\n")
print(round(res, 3))
write.csv(round(res, 4), "lambda_star_curve.csv", row.names = FALSE)

pdf("fig_lambda_star.pdf", width = 7.5, height = 3.6)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 0.8), cex = 0.85)
yl <- range(0, 1, res[, 2:5])
panel <- function(ycl, yrr, title) {
  plot(grid, ycl, type = "b", pch = 19, xlim = c(0, 0.9), ylim = yl,
       xlab = expression("true peer effect " * lambda[0]),
       ylab = "finite-network benchmark", main = title)
  lines(grid, yrr, type = "b", pch = 1)
  abline(0, 1, lty = 2)   # no-bias line
  legend("topleft", c("clustered", "random regular", "no bias"),
         pch = c(19, 1, NA), lty = c(1, 1, 2), bty = "n")
}
panel(res$tsls_cl, res$tsls_rr, "2SLS")
panel(res$qmle_cl, res$qmle_rr, expression("QMLE (" * sigma^2 * " = 0.1)"))
dev.off()
cat("\nWritten: lambda_star_curve.csv, fig_lambda_star.pdf\n")

# ————————————————————————————————sub-censoring
# responses to a stricter cap, two readings
Bfun <- function(T, W, l0) {
  P <- pmat(W); Si <- solve(diag(nrow(T)) - l0 * T)
  ip(P, Si) / ip(P, W %*% Si)
}
nested <- function(Astar, Ks, seed) {   # nested retention, one order
  set.seed(seed); n <- nrow(Astar)
  ord <- lapply(seq_len(n), function(i) {
    nb <- which(Astar[i, ] > 0); nb[sample.int(length(nb))] })
  lapply(Ks, function(K) {
    H <- matrix(0, n, n)
    for (i in seq_len(n)) { o <- ord[[i]]; H[i, o[seq_len(min(K, length(o)))]] <- 1 }
    rownorm(H) })
}
sub <- NULL
for (nm in c("clustered", "random regular")) {
  Gs <- if (nm == "clustered") Gstar_cl else Gstar_rr
  G  <- rownorm(Gs)
  for (kk in list(c(6, 4), c(4, 3))) {
    Hs <- topk(Gs, kk[1], RET_SEED_T2); H <- rownorm(Hs)
    Hp <- rownorm(topk(Hs, kk[2], 2000)); lt <- Bfun(G, H, 0.4)   # stricter cap on the observed H
    sub <- rbind(sub, data.frame(network = nm, K = kk[1], K_strict = kk[2],
      observed = lt,
      response_if_censored = Bfun(G, Hp, 0.4) - lt,
      response_if_complete = Bfun(H, Hp, lt) - lt))
  }
}
sub$difference <- sub$response_if_censored - sub$response_if_complete
cat("\nSub-censoring responses (Section 5.7), lambda0 = 0.4:\n")
print(sub, digits = 3, row.names = FALSE)
write.csv(sub, "subcensoring.csv", row.names = FALSE)
cat("Written: subcensoring.csv\n")
assign("lambda_star_results", list(curves = res, invariance = inv, subcensoring = sub),
       envir = globalenv())
})
