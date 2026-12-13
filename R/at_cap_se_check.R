if (!exists("PLa")) stop("source detection_tool_v7.R first")

# ————————————————————————————————setup
# power-law network and its SAR inverse
G <- row_normalize(PLa); n <- nrow(G); S_inv <- solve(diag(n) - 0.4 * G)   # power-law network of the tool
cat(sprintf("%4s %6s %9s %9s %9s %9s\n", "K", "below", "sd lamD", "med se", "med mde", "usable"))

# ————————————————————————————————four caps
# curvature se against simulated spread, sixty draws
out <- lapply(c(3, 4, 6, 8), function(K) {
  P <- prep_H(PLa, K, 1000); Hd <- as.matrix(P$H)   # censored network, retention seed 1000
  set.seed(900)   # same draws as the detection tables
  m <- t(replicate(60, {   # sixty replications per cap
    d <- draw_y(G, S_inv, n, 1, 0.3, SIGMA_EPS)
    Hy <- as.numeric(P$H %*% d$y); HX <- as.numeric(P$H %*% d$X)
    tq <- qmle_fit(d$y, d$X, HX, Hy, P$omega, P$grid, P$logdet)
    ac <- at_cap_test(d$y, d$X, HX, Hy, Hd, K, tq[["lambda"]])   # curvature se and mde
    c(lamD = ac[["lambdaD"]], se = ac[["se_lamD"]], mde = ac[["mde_lamD"]], appl = ac[["applicable"]])
  }))
  cat(sprintf("%4d %6d %9.3f %9.3f %9.3f %8.0f%%\n", K, sum(rowSums(Hd > 0) < K), sd(m[, "lamD"], na.rm = TRUE),
              median(m[, "se"], na.rm = TRUE), median(m[, "mde"], na.rm = TRUE), 100 * mean(m[, "appl"] == 1, na.rm = TRUE)))
  m
})

# ————————————————————————————————save
# store the four result matrices
save_result(out, "at_cap_se_check")
cat("\nReading: 'med se' should be close to 'sd lamD' (within ~20%). If so, the curvature\n",
    "standard error is trustworthy and the rule 'mde <= 0.15' has a basis.\n")
