if (!exists("at_cap_test") || !exists("PLa")) stop("source detection_tool_v7.R (current version) first")
if (!exists("F_MIN")) F_MIN <- 10   # same first-stage gate as the tool

# ————————————————————————————————one table row
# all three components for one design
run_row <- function(G0, K, label, n_sim = 200, D_split = NULL, errors = "normal", degree_effect = 0,
                    u = NULL, rho = 0, lambda0 = 0.4, beta0 = 1, gamma0 = 0.3, sigma_eps = SIGMA_EPS,
                    ret_seed = 1000, rng_seed = 900) {
  G <- row_normalize(G0); n <- nrow(G); S_inv <- solve(diag(n) - lambda0 * G)
  P <- prep_H(G0, K, ret_seed); Hd <- as.matrix(P$H)
  D <- if (is.infinite(K)) as.numeric(rowSums(G0) >= D_split) else NULL   # at K = Inf: a degree split
  Dtrue <- if (is.null(D)) as.numeric(rowSums(Hd > 0) == K) else D
  ex <- extra_from_D(Dtrue)   # D in the base model
  set.seed(rng_seed)
  m <- t(replicate(n_sim, {
    if (rho > 0) {
      X <- rnorm(n); eps <- sigma_eps * (rho * u + sqrt(1 - rho^2) * rnorm(n))
      d <- list(X = X, y = as.numeric(S_inv %*% (beta0 * X + gamma0 * as.numeric(G %*% X) + eps)))
    } else {
      d <- draw_y(G, S_inv, n, beta0, gamma0, sigma_eps, errors = errors)
      if (degree_effect != 0) d$y <- d$y + as.numeric(S_inv %*% (degree_effect * Dtrue))   # direct degree effect on y
    }
    Hy <- as.numeric(P$H %*% d$y); HX <- as.numeric(P$H %*% d$X); H2X <- as.numeric(P$H2 %*% d$X)
    t2 <- tsls_fit(d$y, d$X, HX, Hy, H2X, extra = ex)
    tq <- qmle_fit(d$y, d$X, HX, Hy, P$omega, P$grid, P$logdet, extra = ex)
    hz <- hausman(t2, tq)
    bx <- bierens_x(d$y, d$X, HX, Hy, P$H, tq[["lambda"]], extra = ex)
    ff <- bierens_ff_pretest(d$y, d$X, extra = ex)
    ac <- if (SKIP_ATCAP) c(lambdaD = NA, p = NA, p_cens = NA, p_loss = NA, se_lamD = NA, mde_lamD = NA, applicable = NA)
          else at_cap_test(d$y, d$X, HX, Hy, Hd, K, tq[["lambda"]], D = D)
    c(lamD = ac[["lambdaD"]], p2 = ac[["p"]], p_cens = ac[["p_cens"]], p_loss = ac[["p_loss"]],
      se = ac[["se_lamD"]], mde = ac[["mde_lamD"]], appl = ac[["applicable"]], p_b = bx[["p"]], p_h = hz[["p"]],
      p_ff = ff[["p"]], F1 = t2[["F1"]])
  }))
  m[m[, "F1"] < F_MIN, "p_h"] <- NA   # weak first stage: Hausman cannot judge
  m[m[, "p_ff"] < FF_LEVEL, "p_b"] <- NA   # nonlinear E[y|X]: Bierens-X cannot judge
  below <- if (is.null(D)) sum(rowSums(Hd > 0) < K) else sum(D == 0)
  rej <- function(p, a) !is.na(p) & p < a
  comb2 <- rej(m[, "p_h"], 0.025) | rej(m[, "p_b"], 0.025)   # two components at 2.5% each
  comb3 <- rej(m[, "p_h"], 0.05 / 3) | rej(m[, "p_b"], 0.05 / 3) | rej(m[, "p_cens"], 0.05 / 3)
  cat(sprintf("%-34s %4s %6d %8.3f %8.3f %8.3f %7.1f%% %7.1f%% %7.1f%% %7.1f%% %7.1f%% %7.1f%% %7.1f%%\n", label,
              if (is.infinite(K)) "Inf" else K, below, median(m[, "lamD"]), median(m[, "se"]), median(m[, "mde"]),
              100 * mean(m[, "p2"] < 0.05), 100 * mean(m[, "p_cens"] < 0.05), 100 * mean(m[, "mde"] <= MDE_MAX),
              100 * mean(m[, "p_b"] < 0.05, na.rm = TRUE), 100 * mean(m[, "p_h"] < 0.05, na.rm = TRUE),
              100 * mean(comb2), 100 * mean(comb3)))
  invisible(list(label = label, K = K, below = below, m = m))
}

cat(sprintf("%-34s %4s %6s %8s %8s %8s %8s %8s %8s %8s %8s %8s %8s\n", "setting", "K", "below", "lamD md", "se md", "mde md",
            "2-sided", "1-sided", "mde<=.17", "Bierens", "Hausman", "comb2", "comb3"))

# ————————————————————————————————networks
# latent-space, dense power-law and directed graphs
latent_network <- function(n = 800, mean_deg = 8, tau = 0.5, seed = NET_SEED) {
  set.seed(seed); u <- rnorm(n)
  Pm <- exp(-outer(u, u, "-")^2 / (2 * tau^2)); diag(Pm) <- 0
  Pm <- pmin(mean_deg / mean(rowSums(Pm)) * Pm, 1)
  U <- matrix(runif(n * n), n, n); U[lower.tri(U)] <- t(U)[lower.tri(U)]
  G0 <- (U < Pm) * 1; G0[lower.tri(G0)] <- t(G0)[lower.tri(G0)]; diag(G0) <- 0
  for (i in which(rowSums(G0) == 0)) { j <- order(abs(u - u[i]))[2]; G0[i, j] <- G0[j, i] <- 1 }
  list(G0 = G0, u = u)
}
PL16 <- with_seed(NET_SEED, as.matrix(as_adjacency_matrix(sample_fitness_pl(800, no.of.edges = 6400, exponent.out = 2.5))))
diag(PL16) <- 0; PL16[PL16 > 1] <- 1
set.seed(7); PLd <- PL16 * (matrix(runif(800^2), 800, 800) < 0.5); diag(PLd) <- 0
for (i in which(rowSums(PLd) == 0)) { f <- which(PL16[i, ] > 0); if (length(f)) PLd[i, f[1]] <- 1 else PLd[i, sample(800, 1)] <- 1 }
net <- latent_network()

# ————————————————————————————————options
# quick run, skip at-cap, selected rows
if (!exists("QUICK")) QUICK <- FALSE
if (!exists("SKIP_ATCAP")) SKIP_ATCAP <- FALSE

# ————————————————————————————————rows and run
# the eleven designs, saved after each row
specs <- list(
  list(G0 = PLa,    K = Inf, label = "normal errors",                        D_split = 6),
  list(G0 = PLa,    K = Inf, label = "t(5) errors",                          D_split = 6, errors = "t5"),
  list(G0 = PLa,    K = Inf, label = "heteroskedastic (own X)",              D_split = 6, errors = "hetero"),
  list(G0 = PLa,    K = Inf, label = "variance ~ degree",                    D_split = 6, errors = "hetero_degree"),
  list(G0 = PLa,    K = Inf, label = "degree effect on y (0.5 D)",           D_split = 6, degree_effect = 0.5),
  list(G0 = PLa,    K = Inf, label = "small comparison group (deg>=3 split)", D_split = 3),
  list(G0 = net$G0, K = Inf, label = "homophily, latent-space",              D_split = 8, u = net$u, rho = 0.5, n_sim = 500),
  list(G0 = PLa,    K = 6,   label = "censored"),
  list(G0 = PLa,    K = 4,   label = "censored"),
  list(G0 = PLd,    K = 6,   label = "censored, reciprocity 0.50"),
  list(G0 = PLd,    K = 4,   label = "censored, reciprocity 0.50"))
if (QUICK) specs <- specs[c(5, 9)]
if (exists("ROWS")) specs <- specs[ROWS]
partial_file <- "results/at_cap_table_rerun_partial.rds"
rows <- list()
for (i in seq_along(specs)) {
  rows[[i]] <- do.call(run_row, specs[[i]])
  names(rows)[i] <- paste(specs[[i]]$label, specs[[i]]$K)
  dir.create("results", showWarnings = FALSE); saveRDS(rows, partial_file)
}
save_result(rows, paste0("at_cap_table_rerun",
                         if (QUICK) "_quick" else "", if (exists("ROWS")) paste0("_rows", paste(ROWS, collapse = "-")) else "",
                         if (BASE_WITH_D) "_baseD" else "_noD", if (SKIP_ATCAP) "_noatcap" else ""))
cat("\nReading. '2-sided' is the old table's column (LR > 3.84); '1-sided' is the tool's censoring\n",
    "alarm at 5% (a one-sided test at level 5% rejects 5% of the time under the null, so BOTH\n",
    "columns should sit near 5% in the size rows); 'mde<=.17' is the share of samples whose\n",
    "non-rejection would be labelled 'no evidence' rather than 'cannot judge' (MDE_MAX = 0.17;\n",
    "recomputable from m[, 'mde'] for any other cutoff). Censored rows near 100%.\n",
    "The small-comparison-group row is the new size check at ~57 below-cap people.\n",
    "The old table's 'degree effect, no delta_D' row cannot be produced here (the current\n",
    "at_cap_test always includes D); keep it from at_cap_v3.R and say so in the table note.\n")
