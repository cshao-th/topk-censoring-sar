if (!exists("at_cap_test") || !exists("bierens_ff_pretest")) stop("source the current detection_tool_v7.R first")

# ————————————————————————————————misclassified network
# symmetric link deletion and false additions
misclassify <- function(G0, q_del = 0, q_add = 0, seed = 11) {
  set.seed(seed); n <- nrow(G0); H0 <- G0
  if (q_del > 0) {
    ut <- which(upper.tri(H0) & H0 > 0); drop <- ut[runif(length(ut)) < q_del]   # symmetric deletion
    H0[drop] <- 0; H0[lower.tri(H0)] <- t(H0)[lower.tri(H0)]
  }
  if (q_add > 0) {
    n_add <- round(q_add * sum(G0) / 2)
    cand <- which(upper.tri(H0) & H0 == 0 & G0 == 0); add <- sample(cand, n_add); H0[add] <- 1   # false links added
    H0[lower.tri(H0)] <- t(H0)[lower.tri(H0)]
  }
  for (i in which(rowSums(H0) == 0)) { j <- sample(setdiff(seq_len(n), i), 1); H0[i, j] <- H0[j, i] <- 1 }
  H0
}

# ————————————————————————————————one setting
# three components under the final rule
run_misclass <- function(G0, H0, label, n_sim = 200, lambda0 = 0.4, beta0 = 1, gamma0 = 0.3,
                         sigma_eps = SIGMA_EPS, split_deg = 6, rng_seed = 900, alpha = 0.05) {
  G <- row_normalize(G0); n <- nrow(G); S_inv <- solve(diag(n) - lambda0 * G)
  P <- prep_H(H0, Inf, 1000); Hd <- as.matrix(P$H)   # no cap: estimation on the misclassified H
  D <- as.numeric(rowSums(Hd > 0) >= split_deg)   # observed-degree split for the at-cap test
  ex <- extra_from_D(D)
  set.seed(rng_seed)
  m <- t(replicate(n_sim, {
    d <- draw_y(G, S_inv, n, beta0, gamma0, sigma_eps)
    Hy <- as.numeric(P$H %*% d$y); HX <- as.numeric(P$H %*% d$X); H2X <- as.numeric(P$H2 %*% d$X)
    t2 <- tsls_fit(d$y, d$X, HX, Hy, H2X, extra = ex)
    tq <- qmle_fit(d$y, d$X, HX, Hy, P$omega, P$grid, P$logdet, extra = ex)
    hz <- hausman(t2, tq)
    bx <- bierens_x(d$y, d$X, HX, Hy, P$H, tq[["lambda"]], extra = ex)
    ff <- bierens_ff_pretest(d$y, d$X, extra = ex)
    ac <- at_cap_test(d$y, d$X, HX, Hy, Hd, Inf, tq[["lambda"]], D = D)
    c(l2 = t2[["lambda"]], lq = tq[["lambda"]], F1 = t2[["F1"]], p_h = hz[["p"]], p_b = bx[["p"]], p_ff = ff[["p"]],
      p_c = ac[["p_cens"]], p_l = ac[["p_loss"]], lamD = ac[["lambdaD"]], mde = ac[["mde_lamD"]], appl = ac[["applicable"]])
  }))
  m[m[, "F1"] < F_MIN, "p_h"] <- NA   # Hausman cannot judge
  m[m[, "p_ff"] < FF_LEVEL, "p_b"] <- NA   # Bierens-X cannot judge (functional form)
  appl_r <- m[, "appl"] == 1 & !is.na(m[, "appl"]); appl <- mean(appl_r) > 0.5
  a3 <- alpha / (2 + appl_r)
  rej <- function(p, a) !is.na(p) & p < a
  comb <- rej(m[, "p_h"], a3) | rej(m[, "p_b"], a3) | (appl_r & rej(m[, "p_c"], a3))
  pct <- function(p) if (all(is.na(p))) "   n/a " else sprintf("%6.1f%%", 100 * mean(p < alpha, na.rm = TRUE))
  cat(sprintf("%-26s %6.0f%% %8.3f %8.3f %7s %6.1f%% %7s %6.1f%% %7s %7s %7.1f%% %8s\n", label, 100 * (1 - mean(D)),
              median(m[, "l2"]), median(m[, "lq"]),
              pct(m[, "p_h"]), 100 * mean(is.na(m[, "p_h"])),
              pct(m[, "p_b"]), 100 * mean(is.na(m[, "p_b"])),
              if (appl) pct(m[, "p_c"]) else "   n/a ", if (appl) pct(m[, "p_l"]) else "   n/a ",
              100 * mean(comb),
              if (appl) sprintf("%+.3f", median(m[, "lamD"], na.rm = TRUE)) else "   n/a "))
  invisible(m)
}

# ————————————————————————————————run and save
# link loss on clustered and random graphs
misclass_header <- function() cat(sprintf("%-26s %7s %8s %8s %7s %7s %7s %7s %7s %7s %8s %8s\n", "setting", "below6", "2SLS md", "QMLE md",
                                          "Hausman", "H CJ", "Bierens", "BX CJ", "cens.", "loss", "Comb", "lamD md"))

out <- list()
for (nm in c("clustered", "random")) {
  G0 <- nets[[nm]]
  cat(sprintf("\n=== %s network: random link loss, no cap (true lambda 0.4) ===\n", nm))
  misclass_header()
  out[[nm]] <- list(
    none  = run_misclass(G0, G0,                              "no error"),
    del20 = run_misclass(G0, misclassify(G0, q_del = 0.2),    "20% links lost"),
    del40 = run_misclass(G0, misclassify(G0, q_del = 0.4),    "40% links lost"),
    add20 = run_misclass(G0, misclassify(G0, q_add = 0.2),    "20% false links added"))
}
save_result(out, "misclassification_main_networks")
cat("\nReading. 'cens.' = one-sided censoring alarm (lambdaD < 0), 'loss' = one-sided link-loss\n",
    "indicator (lambdaD > 0). In the clustered network, if Hausman fires under deletion, the\n",
    "'blind spot' statement must be restricted to low-clustering networks.\n")
