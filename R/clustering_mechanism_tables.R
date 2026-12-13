if (!exists("lambda_star") || !exists("mechanism_row")) stop("source functions_only_v2.R first")
RET_SEED <- 1000   # same retention draw as the detection tables
n <- 800; mu <- 8

# ————————————————————————————————networks
# nine graphs spanning the clustering range
nets <- list()
for (p in c(0.05, 0.10, 0.20, 0.25, 0.30, 0.40, 1.00))
  nets[[sprintf("WS p=%.2f", p)]] <- with_seed(NET_SEED, generate_network_v2(n, mu, rewire_prob = p))
nets[["random regular"]] <- with_seed(NET_SEED, as.matrix(as_adjacency_matrix(sample_k_regular(n, mu))))   # every degree equals 8
nets[["Erdos-Renyi"]]    <- with_seed(NET_SEED, as.matrix(as_adjacency_matrix(sample_gnp(n, mu / (n - 1)))))   # mean degree 8, no clustering
clust <- sapply(nets, function(A) transitivity(graph_from_adjacency_matrix(A, mode = "undirected"), type = "average"))

# ————————————————————————————————bias function
# analytic 2SLS bias for one cap
bias_at <- function(G_star, K, lambda0) {
  G <- row_normalize(G_star); H <- row_normalize(apply_topk(G_star, K, "random", seed = RET_SEED))
  W <- solve(diag(n) - lambda0 * G)
  lambda_star(G, H, H %*% H, W, lambda0) - lambda0
}

# ————————————————————————————————A bias grid
# nine networks by six caps
cat("\n==== A. 2SLS bias (lambda* - 0.4), random retention, by network and cap ====\n")
Ks <- c(8, 7, 6, 5, 4, 3)   # every integer cap, Table C.1
A <- t(sapply(names(nets), function(nm) sapply(Ks, function(K) bias_at(nets[[nm]], K, 0.4))))
colnames(A) <- paste0("K=", Ks)
print(cbind(clustering = round(clust, 3), round(A, 3)))

# ————————————————————————————————B decomposition
# recapture share, term and oracles along caps
cat("\n==== B. main network (WS p=0.10): recapture share, recapture term, oracle, bias ====\n")
B <- t(sapply(c(7, 6, 5, 4, 3), function(K) {
  r <- mechanism_row(nets[["WS p=0.10"]], K = K, lambda0 = 0.4, mode = "random", seed = RET_SEED)
  c(K = K, recaptured = r[["recap"]], recapture_term = r[["lead"]], bias = r[["bias"]],
    oracle_dropped = r[["oracle_dropped"]], oracle_all = r[["oracle_all"]])
}))
print(round(B, 3))
cat(" oracle_dropped: H^2 entries to DROPPED friends set to zero (cuts the recapture path only).\n",
    "oracle_all: entries to any true friend and to self set to zero (the October draft's oracle).\n")

# ————————————————————————————————C and D
# sign change by lambda0; recapture at zero
cat("\n==== C. sign of the K=4 bias across clustering, by lambda0 ====\n")
lams <- c(0.05, 0.2, 0.4, 0.6)   # true peer effects of Section 6.3
C <- sapply(lams, function(l0) sapply(names(nets), function(nm) bias_at(nets[[nm]], 4, l0)))
colnames(C) <- paste0("lambda0=", lams)
print(cbind(clustering = round(clust, 3), round(C, 3)))
cat(" Read the clustering level at which each column changes sign: it should rise with lambda0\n",
    "(attenuation grows with lambda0, recapture does not).\n")

r0 <- mechanism_row(nets[["WS p=0.10"]], K = 4, lambda0 = 0.4, mode = "random", seed = RET_SEED)   # recapture term at lambda0 = 0
cat(sprintf("\n==== D. recapture term R on the main network, K=4: %.3f (simulated median at lambda0=0: 0.521) ====\n",
            r0[["lead"]]))

dir.create("results", showWarnings = FALSE)
saveRDS(list(A = A, B = B, C = C, clustering = clust, R0 = r0[["lead"]], RET_SEED = RET_SEED),
        sprintf("results/clustering_mechanism_%s.rds", format(Sys.time(), "%Y%m%d_%H%M%S")))
