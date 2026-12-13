if (!exists("lambda_star") || !exists("mechanism_row")) stop("source functions_only_v2.R first")
if (!exists("JOBS")) JOBS <- c("A", "B", "C")   # or a subset
dir.create("results", showWarnings = FALSE)
RET_SEED <- 1000   # same retention draw as the main tables

# ————————————————————————————————A mean-degree sweep
# analytic bias by cap and mean degree
if ("A" %in% JOBS) {
  cat("\n==== A. 2SLS bias (lambda* - 0.4) by cap and mean degree, analytic ====\n")
  n <- 800; lambda0 <- 0.4
  bias_at <- function(G_star, K) {
    G <- row_normalize(G_star); H <- row_normalize(apply_topk(G_star, K, "random", seed = RET_SEED))
    W <- solve(diag(n) - lambda0 * G)
    lambda_star(G, H, H %*% H, W, lambda0) - lambda0
  }
  out <- list()
  for (mu in c(6, 8, 10, 12)) {   # mean degrees of Table C.8
    nets <- list(
      "WS p=0.10"      = with_seed(NET_SEED, generate_network_v2(n, mu, rewire_prob = 0.10)),
      "random regular" = with_seed(NET_SEED, as.matrix(as_adjacency_matrix(sample_k_regular(n, mu)))))
    for (nm in names(nets)) {
      G_star <- nets[[nm]]
      cl <- transitivity(graph_from_adjacency_matrix(G_star, mode = "undirected"), type = "average")
      Ks <- c(mu + 1, mu, mu - 1, round(mu * 0.75), round(mu / 2), 3)   # caps at fixed fractions of mu
      Ks <- unique(Ks[Ks >= 3])
      b  <- sapply(Ks, function(K) bias_at(G_star, K))
      out[[length(out) + 1]] <- data.frame(mu = mu, network = nm, clustering = round(cl, 3),
                                           K = Ks, K_over_mu = round(Ks / mu, 2), bias = round(b, 3))
      cat(sprintf("  mu=%2d %-15s clustering %.3f :", mu, nm, cl))
      cat(sprintf("  K=%d %+.3f", Ks, b), "\n")
    }
  }
  mu_sweep <- do.call(rbind, out)
  f <- sprintf("results/mu_sweep_%s.rds", format(Sys.time(), "%Y%m%d_%H%M%S"))
  saveRDS(mu_sweep, f)
  cat("saved:", f, "\n")
  cat(" Reading. If the cap acts through K/mu, rows with the same K_over_mu should show\n",
      "similar biases across mu within a network type (compare K = mu, K = mu + 1, K = mu/2).\n")
}

# ————————————————————————————————B directed gamma
# inspect the saved directed pseudo-true file
if ("B" %in% JOBS) {
  cat("\n==== B. directed network pseudo-true values: what the saved file holds ====\n")
  ff <- list.files("results", "directed_gmm_pseudo_.*rds", full.names = TRUE)   # saved directed pseudo-true file
  if (length(ff)) {
    r <- readRDS(tail(ff, 1)); cat("file:", tail(ff, 1), "\n"); str(r, max.level = 2)
    cat(" Reading. Look for a gamma (contextual) entry for the QMLE at K = 4 on the directed\n",
        "network; if present it fills the dash in Appendix Table D.5. If absent, say so.\n")
  } else cat("no directed_gmm_pseudo_*.rds found in results/\n")
}

# ————————————————————————————————C at-cap table, 1000
# at-cap table rerun with 1000 replications
if ("C" %in% JOBS) {
  if (!exists("at_cap_test") || !exists("PLa")) stop("source detection_tool_v7.R first (job C)")
  cat("\n==== C. at-cap table at 1000 replications ====\n")
  src <- readLines("at_cap_table_rerun.R")   # reuse run_row and the networks
  eval(parse(text = src[1:(grep("^specs <- list\\(", src) - 1)]))
  specs <- list(
    list(G0 = PLa,    K = Inf, label = "normal errors",                        D_split = 6, n_sim = 1000),
    list(G0 = PLa,    K = Inf, label = "t(5) errors",                          D_split = 6, errors = "t5", n_sim = 1000),
    list(G0 = PLa,    K = Inf, label = "heteroskedastic (own X)",              D_split = 6, errors = "hetero", n_sim = 1000),
    list(G0 = PLa,    K = Inf, label = "variance ~ degree",                    D_split = 6, errors = "hetero_degree", n_sim = 1000),
    list(G0 = PLa,    K = Inf, label = "degree effect on y (0.5 D)",           D_split = 6, degree_effect = 0.5, n_sim = 1000),
    list(G0 = PLa,    K = Inf, label = "small comparison group (deg>=3 split)", D_split = 3, n_sim = 1000),
    list(G0 = net$G0, K = Inf, label = "homophily, latent-space",              D_split = 8, u = net$u, rho = 0.5, n_sim = 1000),
    list(G0 = PLa,    K = 6,   label = "censored", n_sim = 1000),
    list(G0 = PLa,    K = 4,   label = "censored", n_sim = 1000),
    list(G0 = PLd,    K = 6,   label = "censored, reciprocity 0.50", n_sim = 1000),
    list(G0 = PLd,    K = 4,   label = "censored, reciprocity 0.50", n_sim = 1000))
  if (exists("ROWS")) specs <- specs[ROWS]
  partial_file <- "results/at_cap_table_1000_partial.rds"
  rows <- list(); t0 <- Sys.time()
  for (i in seq_along(specs)) {
    rows[[i]] <- do.call(run_row, specs[[i]])
    names(rows)[i] <- paste(specs[[i]]$label, specs[[i]]$K)
    saveRDS(rows, partial_file)
    cat(sprintf("  row %d/%d done (%.0f min elapsed)\n", i, length(specs),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  save_result(rows, "at_cap_table_1000")
  cat(" Reading. Compare with the 200-replication table: size rows near 5%, censored rows\n",
      "near 100%; differences beyond 1.5 points at 5% or 95% are more than Monte Carlo error.\n")
}
