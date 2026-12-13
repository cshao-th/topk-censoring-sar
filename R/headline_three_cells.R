if (!exists("run_detection3") || !exists("bierens_ff_pretest") || !exists("generate_network_v2"))
  stop("source functions_only_v2.R, detection_tool_v6.R and the current detection_tool_v7.R first")
if (!exists("N_SIM")) N_SIM <- 1000   # replications per cell
if (!exists("CELLS")) CELLS <- 1:3   # which cells to run
dir.create("results", showWarnings = FALSE)

# ————————————————————————————————networks and cells
# clustered networks at n 800 and 3200
G800  <- nets$clustered   # the main clustered network (NET_SEED)
G3200 <- if (3 %in% CELLS) with_seed(NET_SEED, generate_network_v2(3200, 8, 0.1)) else NULL   # a separate network pair at n = 3200

cells <- list(
  list(id = 1, label = "clustered, n=800, sigma2=0.1",  G0 = G800,  s2 = 0.1, old = "95.0% (first report)"),
  list(id = 2, label = "clustered, n=800, sigma2=3",    G0 = G800,  s2 = 3,   old = "7.7% (first report), 8.3% under B1 (9 Nov)"),
  list(id = 3, label = "clustered, n=3200, sigma2=3",   G0 = G3200, s2 = 3,   old = "39% (first report, 100 reps)")
)

# ————————————————————————————————combined rate
# alarm rate under the Bonferroni rule
comb_rate <- function(m, alpha = 0.05) {
  appl_r <- m[, "appl"] == 1 & !is.na(m[, "appl"]); a3 <- alpha / (2 + appl_r)
  rej <- function(p) !is.na(p) & p < a3
  mean(rej(m[, "p_h"]) | rej(m[, "p_b"]) | (appl_r & rej(m[, "p_c"])))
}

# ————————————————————————————————run
# each cell saved as it finishes
summary_rows <- list()
for (cl in cells[CELLS]) {
  t0 <- Sys.time()
  r <- run_detection3(cl$G0, cl$label, K_values = c(Inf, 4), n_sim = N_SIM, sigma_eps = sqrt(cl$s2))   # size and power from the same run
  f <- sprintf("results/headline_cell%d_%s.rds", cl$id, format(Sys.time(), "%Y%m%d_%H%M%S"))
  saveRDS(r, f)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  for (K in c("Inf", "4")) {
    m <- r$results[[K]]; p <- comb_rate(m); se <- sqrt(p * (1 - p) / nrow(m))   # Monte Carlo standard error
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      cell = cl$id, setting = cl$label, K = K, combined = 100 * p, mc_se = 100 * se,
      H_cannot_judge = 100 * mean(is.na(m[, "p_h"])), BX_cannot_judge = 100 * mean(is.na(m[, "p_b"])),
      F_median = median(m[, "F1"]), old = if (K == "4") cl$old else "")
  }
  cat(sprintf("  saved %s (%.0f min)\n", f, el))
}

# ————————————————————————————————summary
# alarm rates with Monte Carlo errors
cat("\n==== Headline cells under the final rule ====\n")
S <- do.call(rbind, summary_rows)
print(format(S, digits = 3), row.names = FALSE)
cat("\nReading. 'combined' is the tool's alarm rate (K = Inf: false-alarm rate; K = 4: power);\n",
    "mc_se is its Monte Carlo standard error. Report integers in the text. Expected: cell 1 at\n",
    "about 93-95% (the functional-form pre-test sets a few Bierens-X replications to 'cannot judge'),\n",
    "cell 2 near 8%, cell 3 uncertain. Size rows should be near 5% (the first report had 4.3%).\n")
