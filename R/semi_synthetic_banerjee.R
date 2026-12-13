if (!exists("run_detection3") || !exists("bierens_ff_pretest")) stop("source the current detection_tool_v7.R first")
if (!exists("K_VALUES")) K_VALUES <- c(5)   # c(Inf, 5, 3) for the full set
if (!exists("N_SIM"))    N_SIM    <- 200   # replications per group
PARTIAL <- "results/semi_synthetic_banerjee_partial.rds"
if (!exists("DATA_DIR")) DATA_DIR <- "../data/banerjee"

if (!exists("LEVEL")) LEVEL <- ""

# ————————————————————————————————read villages
# adjacency files, block-diagonal combination, statistics
read_village <- function(relation, v, dir = DATA_DIR) {
  f <- file.path(dir, sprintf("adj_%s%s_vilno_%d.csv", relation, LEVEL, v))
  if (!file.exists(f)) return(NULL)
  A <- as.matrix(read.csv(f, header = FALSE)); A[A != 0] <- 1; diag(A) <- 0
  storage.mode(A) <- "numeric"; A
}
block_diag <- function(mats) {
  n <- sum(sapply(mats, nrow)); M <- matrix(0, n, n); at <- 0
  for (A in mats) { k <- nrow(A); M[at + 1:k, at + 1:k] <- A; at <- at + k }
  M
}
drop_isolates <- function(A) { keep <- rowSums(A) + colSums(A) > 0; A[keep, keep] }   # isolated people carry no peer effect

net_stats <- function(A, K_list = c(3, 5)) {
  g <- graph_from_adjacency_matrix(A, mode = if (isSymmetric(A)) "undirected" else "directed")
  od <- rowSums(A)
  c(n = nrow(A), mean_outdeg = mean(od), sd_outdeg = sd(od),
    clustering = transitivity(g, type = "average"),
    reciprocity = if (isSymmetric(A)) 1 else sum(A * t(A)) / sum(A),
    setNames(sapply(K_list, function(K) mean(od >= K)), paste0("share_deg_ge_", K_list)))
}

# ————————————————————————————————available villages
# which village files exist
villages <- 1:77
avail <- villages[sapply(villages, function(v) file.exists(file.path(DATA_DIR, sprintf("adj_allVillageRelationships%s_vilno_%d.csv", LEVEL, v))))]
cat(sprintf("villages with files: %d\n", length(avail)))
if (length(avail) == 0) {
  cat("No adjacency files found in DATA_DIR =", DATA_DIR, "\n")
  cat(sprintf("Expected names like adj_allVillageRelationships%s_vilno_1.csv. First files in that folder:\n", LEVEL))
  print(utils::head(list.files(DATA_DIR), 10))
  stop("set DATA_DIR to the folder that contains the adj_*_vilno_*.csv files, then source again")
}

# ————————————————————————————————groups and runs
# villages combined to 800 people, tool run
make_groups <- function(relation, target_n = 800) {
  groups <- list(); cur <- c(); cur_n <- 0
  for (v in avail) {
    A <- read_village(relation, v); if (is.null(A)) next
    k <- nrow(A); cur <- c(cur, v); cur_n <- cur_n + k
    if (cur_n >= target_n) { groups[[length(groups) + 1]] <- cur; cur <- c(); cur_n <- 0 }   # villages combined to about 800 people
  }
  groups
}

run_relation <- function(relation, K_values = K_VALUES, n_sim = N_SIM, max_groups = 10) {
  groups <- make_groups(relation)
  cat(sprintf("\n######## relation = %s: %d groups of villages ########\n", relation, length(groups)))
  out <- list()
  for (gi in seq_len(min(length(groups), max_groups))) {
    G0 <- drop_isolates(block_diag(lapply(groups[[gi]], function(v) read_village(relation, v))))
    st <- net_stats(G0)
    cat(sprintf("\n-- group %d: villages %s | n=%d, mean outdeg %.2f (sd %.2f), clustering %.3f, reciprocity %.2f, share deg>=5: %.2f, >=3: %.2f\n",
                gi, paste(groups[[gi]], collapse = ","), st[["n"]], st[["mean_outdeg"]], st[["sd_outdeg"]],
                st[["clustering"]], st[["reciprocity"]], st[["share_deg_ge_5"]], st[["share_deg_ge_3"]]))
    out[[gi]] <- list(villages = groups[[gi]], stats = st,
                      det = run_detection3(G0, sprintf("%s, group %d", relation, gi), K_values, n_sim = n_sim))
    semi_partial[[relation]] <<- out   # keep what is finished
    dir.create("results", showWarnings = FALSE); saveRDS(semi_partial, PARTIAL)
  }
  out
}
semi_partial <- list()

# ————————————————————————————————run and save
# union and borrowing relations
semi <- list(
  all    = run_relation("allVillageRelationships"),   # undirected union of all relations
  borrow = run_relation("borrowmoney"))   # directed: i borrows from j
save_result(semi, "semi_synthetic_banerjee_finalrule")

# ————————————————————————————————summary
# median and range across groups
summarise_semi <- function(res, K) {
  rates <- t(sapply(res, function(r) {
    m <- r$det$results[[as.character(K)]]; if (is.null(m)) return(rep(NA, 8))
    appl_r <- m[, "appl"] == 1 & !is.na(m[, "appl"]); a3 <- 0.05 / (2 + appl_r)
    rej <- function(p, a) !is.na(p) & p < a
    comb <- rej(m[, "p_h"], a3) | rej(m[, "p_b"], a3) | (appl_r & rej(m[, "p_c"], a3))
    c(hausman = mean(m[, "p_h"] < 0.05, na.rm = TRUE), h_cj = mean(is.na(m[, "p_h"])),
      bierens = mean(m[, "p_b"] < 0.05, na.rm = TRUE), bx_cj = mean(is.na(m[, "p_b"])),
      atcap = if (mean(appl_r) > 0.5) mean(m[, "p_c"] < 0.05, na.rm = TRUE) else NA,
      comb = mean(comb), bias2sls = median(m[, "l2"]) - 0.4, biasqmle = median(m[, "lq"]) - 0.4)
  }))
  apply(rates, 2, function(x) sprintf("%.2f [%.2f, %.2f]", median(x, na.rm = TRUE), min(x, na.rm = TRUE), max(x, na.rm = TRUE)))
}
for (rel in names(semi)) for (K in setdiff(K_VALUES, Inf)) {
  cat(sprintf("\n%s, K = %d (median [min, max] over groups):\n", rel, K)); print(summarise_semi(semi[[rel]], K))
}
