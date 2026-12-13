if (!exists("prep_H") || !exists("bierens_x")) stop("source detection_tool_v6.R first")
suppressPackageStartupMessages(library(Matrix))

# ————————————————————————————————likelihood
# concentrated log-likelihood with person-specific lambda
lc_general <- function(Lam, y, Hy, Z, Hs) {
  M_y <- y - Lam * Hy
  r <- M_y - Z %*% qr.coef(qr(Z), M_y)
  s2 <- sum(r^2) / length(y)
  ld <- determinant(Diagonal(length(y)) - Diagonal(x = Lam) %*% Hs, logarithm = TRUE)$modulus
  as.numeric(ld) - length(y) / 2 * log(s2)
}

MDE_MAX <- 0.17   # label threshold for a non-rejection

# ————————————————————————————————at-cap component
# LR test of a separate at-cap slope
at_cap_test <- function(y, X, HX, Hy, H, K, lambda_hat, min_n = 20, mde_max = MDE_MAX, min_share = 0,
                        D = NULL, null_window = 0.2) {
  n <- length(y)
  outdeg <- rowSums(H > 0)
  D_given <- !is.null(D)
  if (!D_given) D <- as.numeric(outdeg == K)
  below <- n - sum(D)
  na_out <- function() c(LR = NA, p = NA, p_cens = NA, p_loss = NA, lambda0 = NA, lambdaD = NA,
                         se_lamD = NA, mde_lamD = NA, share_below = below / n, applicable = 0, mde_ok = NA, conv = NA)
  if ((is.infinite(K) && !D_given) || below < min_n || sum(D) < min_n || below / n < min_share) return(na_out())
  Z <- cbind(1, X, HX, D); Hs <- as(as(H, "generalMatrix"), "CsparseMatrix")
  obj <- function(th) { Lam <- th[1] + th[2] * D
    if (max(abs(Lam)) >= 0.99) return(1e10); -lc_general(Lam, y, Hy, Z, Hs) }
  if (!exists("ATCAP_OPTIM")) ATCAP_OPTIM <- "NM"
  o <- if (ATCAP_OPTIM == "BFGS")
         optim(c(lambda_hat, 0), obj, method = "BFGS", control = list(reltol = 1e-8, maxit = 100))
       else
         optim(c(lambda_hat, 0), obj, method = "Nelder-Mead", control = list(reltol = 1e-8, maxit = 300))
  l1 <- -o$value
  o0 <- optimize(function(l) -lc_general(rep(l, n), y, Hy, Z, Hs), c(lambda_hat - null_window, lambda_hat + null_window))
  l0 <- max(-o0$objective, lc_general(rep(lambda_hat, n), y, Hy, Z, Hs))
  LR <- 2 * (l1 - l0); p2 <- 1 - pchisq(max(LR, 0), 1); lamD <- o$par[2]
  f <- function(th) lc_general(th[1] + th[2] * D, y, Hy, Z, Hs)
  h <- 1e-3; th <- o$par; Hm <- matrix(NA, 2, 2)
  for (i in 1:2) for (j in 1:2) {
    ei <- c(0, 0); ei[i] <- h; ej <- c(0, 0); ej[j] <- h
    Hm[i, j] <- (f(th + ei + ej) - f(th + ei - ej) - f(th - ei + ej) + f(th - ei - ej)) / (4 * h^2)
  }
  V <- tryCatch(solve(-Hm), error = function(e) matrix(NA, 2, 2))
  se_lamD <- if (is.na(V[2, 2]) || V[2, 2] <= 0) NA else sqrt(V[2, 2])
  mde <- 2.8 * se_lamD
  mde_ok <- !is.na(mde) && mde <= mde_max   # labels a non-rejection; never a gate
  c(LR = LR, p = p2,
    p_cens = if (lamD < 0) p2 / 2 else 1 - p2 / 2,   # one-sided, H1: lambdaD < 0 (censoring)
    p_loss = if (lamD > 0) p2 / 2 else 1 - p2 / 2,   # one-sided, H1: lambdaD > 0 (link loss)
    lambda0 = o$par[1], lambdaD = lamD, se_lamD = se_lamD, mde_lamD = mde,
    share_below = below / n, applicable = 1, mde_ok = as.numeric(mde_ok), conv = o$convergence)
}

at_cap_verdict <- function(ac, level) {
  if (is.na(ac[["applicable"]]) || ac[["applicable"]] == 0) return("not applicable")
  if (!is.na(ac[["p_cens"]]) && ac[["p_cens"]] < level) return("alarm")
  if (!is.na(ac[["mde_ok"]]) && ac[["mde_ok"]] == 1) "no evidence" else "cannot judge"
}

FF_LEVEL <- 0.05

# ————————————————————————————————functional-form pre-test
# Bierens statistic without the network
bierens_ff_pretest <- function(y, X, extra = NULL, t = 1.5) {
  Xm <- cbind(1, X); if (!is.null(extra)) Xm <- cbind(Xm, extra)
  e   <- as.numeric(y - Xm %*% qr.coef(qr(Xm), y))
  w   <- exp(t * atan(X - mean(X)))
  Psi <- as.numeric(w - Xm %*% qr.coef(qr(Xm), w))
  Tn  <- length(y) * mean(e * Psi)^2 / mean(Psi^2 * e^2)
  c(stat = Tn, p = 1 - pchisq(Tn, 1))
}

F_MIN <- 10   # Hausman cannot judge below this F
BASE_WITH_D <- TRUE
extra_from_D <- function(D, min_n = 20) {
  if (!BASE_WITH_D || is.null(D)) return(NULL)
  if (sum(D == 0) < min_n || sum(D == 1) < min_n) return(NULL)
  D
}

# ————————————————————————————————runner, three components
# Bonferroni combination over applicable components
run_detection3 <- function(G0, label, K_values, n_sim = 200, lambda0 = 0.4, beta0 = 1,
                           gamma0 = 0.3, sigma_eps = SIGMA_EPS, errors = "normal",
                           ret_seed = 1000, rng_seed = 900, alpha = 0.05) {
  G <- row_normalize(G0); n <- nrow(G); S_inv <- solve(diag(n) - lambda0 * G)
  cat(sprintf("\n=== %s | n=%d, reps=%d, errors=%s ===\n", label, n, n_sim, errors))
  cat(sprintf("%-4s %7s %8s %8s %8s %8s %8s %8s %8s %8s %8s %8s\n", "K", "below", "2SLS md", "QMLE md",
              "Hausman", "H CJ", "Bierens", "BX CJ", "At-cap", "Comb", "LinkLoss", "lamD md"))
  out <- list()
  for (K in K_values) {
    P <- prep_H(G0, K, ret_seed); Hd <- as.matrix(P$H)
    Dk <- if (is.infinite(K)) NULL else as.numeric(rowSums(Hd > 0) == K)
    ex <- extra_from_D(Dk)
    set.seed(rng_seed)
    m <- t(replicate(n_sim, {
      d <- draw_y(G, S_inv, n, beta0, gamma0, sigma_eps, errors = errors)
      Hy <- as.numeric(P$H %*% d$y); HX <- as.numeric(P$H %*% d$X); H2X <- as.numeric(P$H2 %*% d$X)
      t2 <- tsls_fit(d$y, d$X, HX, Hy, H2X, extra = ex)
      tq <- qmle_fit(d$y, d$X, HX, Hy, P$omega, P$grid, P$logdet, extra = ex)
      hz <- hausman(t2, tq)
      bx <- bierens_x(d$y, d$X, HX, Hy, P$H, tq[["lambda"]], extra = ex)
      ff <- bierens_ff_pretest(d$y, d$X, extra = ex)
      ac <- at_cap_test(d$y, d$X, HX, Hy, Hd, K, tq[["lambda"]])
      c(l2 = t2[["lambda"]], lq = tq[["lambda"]], F1 = t2[["F1"]], p_h = hz[["p"]], p_b = bx[["p"]], p_ff = ff[["p"]],
        p_c = ac[["p_cens"]], p_l = ac[["p_loss"]], lamD = ac[["lambdaD"]], mde = ac[["mde_lamD"]],
        below = ac[["share_below"]], appl = ac[["applicable"]])
    }))
    m[m[, "F1"] < F_MIN, "p_h"] <- NA   # weak first stage: Hausman cannot judge
    m[m[, "p_ff"] < FF_LEVEL, "p_b"] <- NA   # nonlinear E[y|X]: Bierens-X cannot judge
    appl_r <- m[, "appl"] == 1 & !is.na(m[, "appl"])
    appl <- mean(appl_r) > 0.5
    a3 <- alpha / (2 + appl_r)
    comb <- (m[, "p_h"] < a3 & !is.na(m[, "p_h"])) | (m[, "p_b"] < a3 & !is.na(m[, "p_b"])) |
            (appl_r & m[, "p_c"] < a3 & !is.na(m[, "p_c"]))
    out[[ifelse(is.infinite(K), "Inf", as.character(K))]] <- m
    cat(sprintf("%-4s %6.0f%% %8.3f %8.3f %7.1f%% %7.1f%% %7.1f%% %7.1f%% %8s %7.1f%% %8s %8s\n",
                ifelse(is.infinite(K), "Inf", K), 100 * m[1, "below"],
                median(m[, "l2"]), median(m[, "lq"]),
                100 * mean(m[, "p_h"] < alpha, na.rm = TRUE),
                100 * mean(is.na(m[, "p_h"])),
                100 * mean(m[, "p_b"] < alpha, na.rm = TRUE),
                100 * mean(is.na(m[, "p_b"])),
                if (appl) sprintf("%6.1f%%", 100 * mean(m[, "p_c"] < alpha, na.rm = TRUE)) else "  n/a ",
                100 * mean(comb),
                if (appl) sprintf("%6.1f%%", 100 * mean(m[, "p_l"] < alpha, na.rm = TRUE)) else "  n/a ",
                if (appl) sprintf("%8.3f", median(m[, "lamD"], na.rm = TRUE)) else "  n/a "))
  }
  invisible(list(settings = list(label = label, n = n, n_sim = n_sim, K_values = K_values, lambda0 = lambda0,
                                 sigma_eps = sigma_eps, errors = errors, rule = "Bonferroni over applicable components, cannot-judge included (B1); FF pre-test for Bierens-X"),
                 results = out))
}

# ————————————————————————————————stage A check
# power-law network built, one data set
{ PLa <- with_seed(NET_SEED, as.matrix(as_adjacency_matrix(sample_fitness_pl(800, no.of.edges = 3200, exponent.out = 2.5))))
  diag(PLa) <- 0; PLa[PLa > 1] <- 1
  set.seed(NET_SEED + 1)
  for (i in which(rowSums(PLa) == 0)) { j <- sample(setdiff(seq_len(800), i), 1); PLa[i, j] <- PLa[j, i] <- 1 }
  for (nm in c("power-law", "clustered")) {
    G0 <- if (nm == "power-law") PLa else nets$clustered
    G <- row_normalize(G0); n <- nrow(G); S_inv <- solve(diag(n) - 0.4 * G); P <- prep_H(G0, 4, 1000)
    set.seed(1); d <- draw_y(G, S_inv, n, 1, 0.3, SIGMA_EPS)
    Hy <- as.numeric(P$H %*% d$y); HX <- as.numeric(P$H %*% d$X)
    tq <- qmle_fit(d$y, d$X, HX, Hy, P$omega, P$grid, P$logdet)
    ac <- at_cap_test(d$y, d$X, HX, Hy, as.matrix(P$H), 4, tq[["lambda"]])
    cat(sprintf("STAGE A (%s, K = 4): applicable %d, share below cap %.2f, LR %.2f, p_cens %.3f, p_loss %.3f, lambdaD %.3f, se %.3f, mde %.3f\n",
                nm, ac[["applicable"]], ac[["share_below"]], ac[["LR"]], ac[["p_cens"]], ac[["p_loss"]], ac[["lambdaD"]], ac[["se_lamD"]], ac[["mde_lamD"]]))
  } }
