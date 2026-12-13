if (!exists("lambda_star") || !exists("apply_topk")) stop("source functions_only_v2.R first")

# ————————————————————————————————2SLS limit
# plim for a true and observed pair
plim_2sls <- function(G0, H0, lambda0) {
  G <- row_normalize(G0); H <- row_normalize(H0)
  W <- solve(diag(nrow(G)) - lambda0 * G)
  lambda_star(G, H, H %*% H, W, lambda0)
}

# ————————————————————————————————actual against predicted
# further censoring under truth and null
cat(sprintf("\n%-10s %3s %3s %9s %9s %9s %9s %9s\n", "network", "K", "K'",
            "lam(H)", "actual", "predict", "diff", "diff/true"))
out <- list()
for (nm in names(nets)) for (K in c(6, 4)) {
  G0 <- nets[[nm]]
  H0 <- apply_topk(G0, K, "random", seed = 1000)   # what the researcher sees
  lamH <- plim_2sls(G0, H0, 0.4)   # the researcher's own limit
  for (Kp in c(K - 1, K - 2)) {
    Hp0 <- apply_topk(H0, Kp, "random", seed = 2000)   # researcher censors further (nested)
    actual  <- plim_2sls(G0, Hp0, 0.4) - lamH   # truth is G
    predict <- plim_2sls(H0, Hp0, lamH) - lamH   # null: H is the truth
    out[[paste(nm, K, Kp)]] <- c(lamH = lamH, actual = actual, predict = predict)
    cat(sprintf("%-10s %3d %3d %9.3f %+9.3f %+9.3f %+9.3f %9.2f\n", nm, K, Kp,
                lamH, actual, predict, actual - predict, (actual - predict) / abs(lamH - 0.4)))
  }
}

# ————————————————————————————————reading and save
# how to read diff; store results
cat("\nReading: 'actual' is how much the 2SLS limit moves when the researcher censors\n",
    "further; 'predict' is how much it would move if H were the true network.\n",
    "'diff' is the signal of the test. The last column puts it next to the bias\n",
    "the test is trying to detect. Sampling noise of a paired difference of two\n",
    "2SLS estimates on the same data is roughly 0.03-0.06 at n = 800.\n")
save_result(out, "recensor_feasibility")
