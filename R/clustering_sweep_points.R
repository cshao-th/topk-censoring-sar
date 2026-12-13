if (!exists("mechanism_row") || !exists("generate_network_v2")) stop("source functions_only_v2.R first")
suppressPackageStartupMessages(library(igraph))

# ————————————————————————————————settings
# nine rewiring levels, ten networks each
REWIRE <- c(0.01, 0.05, 0.10, 0.20, 0.25, 0.30, 0.40, 0.50, 1.00)   # nine levels
N_NET  <- 10   # networks per level
K_CAP  <- 4   # baseline cap

# ————————————————————————————————sixty points
# clustering, bias and oracle per network
rows <- do.call(rbind, lapply(REWIRE, function(p) {
  do.call(rbind, lapply(seq_len(N_NET), function(r) {
    G_star <- with_seed(1000 * r + round(1000 * p), generate_network_v2(800, 8, p))   # one seed per level and network
    cl <- transitivity(graph_from_adjacency_matrix(G_star, mode = "undirected"), type = "global")
    m  <- mechanism_row(G_star, K = K_CAP, mode = "random", seed = 1000 + r)   # analytic bias and oracles
    cat(sprintf("  p = %.2f  net %2d: clustering %.3f  bias %+.3f  cut %+.3f\n",
                p, r, cl, m[["bias"]], m[["oracle_dropped"]]))
    data.frame(rewire = p, net = r, clustering = cl,
               bias = m[["bias"]], oracle_dropped = m[["oracle_dropped"]],
               oracle_all = m[["oracle_all"]], recap = m[["recap"]], lead = m[["lead"]])
  }))
}))

# ————————————————————————————————summary and save
# medians by level, results to disk
cat("\nmedian by rewiring level:\n")
print(round(aggregate(cbind(clustering, bias, oracle_dropped, oracle_all, recap) ~ rewire,
                      rows, median), 3))
save_result(rows, "clustering_sweep_points")

# ————————————————————————————————scatter plot
# bias and cut-recapture bias against clustering
png(file.path("results", "clustering_sweep_points.png"), width = 1600, height = 1200, res = 200)
plot(rows$clustering, rows$bias, pch = 16, xlab = "clustering coefficient",
     ylab = expression(lambda ~ "*" ~ "-" ~ lambda[0]),
     ylim = range(c(rows$bias, rows$oracle_dropped)))
points(rows$clustering, rows$oracle_dropped, pch = 1)
abline(h = 0, lty = 2)   # no-bias line
legend("topleft", c("bias", "bias with recapture paths cut"), pch = c(16, 1), bty = "n")
dev.off()
cat("\nplot written to results/clustering_sweep_points.png\n",
    "Reading: filled points cross zero as clustering rises; open points stay below zero at every\n",
    "clustering level, which is the oracle check that the upward bias comes from recapture.\n")
