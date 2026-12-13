suppressPackageStartupMessages({ library(igraph); library(Matrix); library(parallel) })

local({
  VERSION <- "v2"
  args   <- commandArgs(trailingOnly = TRUE)

# ————————————————————————————————arguments
# replications, cores, optimiser from command line
  glob   <- function(nm, default) if (exists(nm, envir = globalenv())) get(nm, envir = globalenv()) else default
  VERIFY <- length(args) >= 1 && args[1] == "verify"
  V7     <- if (VERIFY) (if (length(args) >= 2) args[2] else "detection_tool_v7.R") else NULL

# ————————————————————————————————verify mode
# this script against the tool, same data
  if (VERIFY) args <- c(if (length(args) >= 3) args[3] else "8", if (length(args) >= 4) args[4] else "1")
  N_REP  <- if (length(args) >= 1) as.integer(args[1]) else as.integer(glob("N_REP", 1000L))
  CORES  <- if (length(args) >= 2) as.integer(args[2]) else as.integer(glob("CORES", 1L))
  OPTIM  <- if (length(args) >= 3) args[3] else glob("ATCAP_OPTIM", "BFGS")
  stopifnot(OPTIM %in% c("BFGS", "NM"), N_REP >= 1, CORES >= 1)
  NET_SEED <- 2024; TIE_SEED <- 20261206; REP_SEED <- 610000L
  GROUP_SIZES <- c(10L, 20L, 40L, 57L)
  lambda0 <- 0.4; beta0 <- 1; gamma0 <- 0.3; sigma2 <- 0.1
  n <- 800L
  BOUND <- 0.98; LR_TOL <- -1e-6   # diagnostic conventions of this check

# ————————————————————————————————network and groups
# power-law network, nested low-degree comparison groups
  set.seed(NET_SEED)
  PLa <- as.matrix(as_adjacency_matrix(sample_fitness_pl(n, no.of.edges = 3200, exponent.out = 2.5)))
  diag(PLa) <- 0; PLa[PLa > 1] <- 1
  set.seed(NET_SEED + 1)
  for (i in which(rowSums(PLa) == 0)) { j <- sample(setdiff(seq_len(n), i), 1); PLa[i, j] <- PLa[j, i] <- 1 }
  deg <- rowSums(PLa)
  stopifnot(all(deg > 0), isSymmetric(PLa), sum(deg < 3) == 57)   # 57 = the comparison group of Table D.2
  H  <- PLa / deg
  Hs <- as(as(Matrix(H, sparse = TRUE), "generalMatrix"), "CsparseMatrix")
  Sinv <- solve(diag(n) - lambda0 * H)

  set.seed(TIE_SEED); tie <- sample.int(n)
  ord <- order(deg, tie)
  D_list <- lapply(GROUP_SIZES, function(m) { D <- rep(1, n); D[ord[seq_len(m)]] <- 0; D })
  names(D_list) <- GROUP_SIZES
  cat(sprintf("network: n = %d, mean degree %.2f, sd %.2f; respondents with degree < 3: %d\n",
              n, mean(deg), sd(deg), sum(deg < 3)))
  for (m in GROUP_SIZES) { dm <- deg[D_list[[as.character(m)]] == 0]
    cat(sprintf("  group size %2d: %d respondents with degree 1, %d with degree 2\n", m, sum(dm == 1), sum(dm == 2))) }

# ————————————————————————————————at-cap test
# tool steps with numerical diagnostics and refit
  lc_general <- function(Lam, y, Hy, Z, Hs) {
    M_y <- y - Lam * Hy
    r <- M_y - Z %*% qr.coef(qr(Z), M_y)
    s2 <- sum(r^2) / length(y)
    ld <- determinant(Diagonal(length(y)) - Diagonal(x = Lam) %*% Hs, logarithm = TRUE)$modulus
    as.numeric(ld) - length(y) / 2 * log(s2)
  }

  at_cap_test_diag <- function(y, X, HX, Hy, D, null_window = 0.2, lam_start = NULL) {
    nn <- length(y)
    Z <- cbind(1, X, HX, D)
    lc0 <- function(l) lc_general(rep(l, nn), y, Hy, Z, Hs)   # restricted: one slope
    f   <- function(th) lc_general(th[1] + th[2] * D, y, Hy, Z, Hs)   # unrestricted: two slopes
    lam_hat <- if (is.null(lam_start)) optimize(function(l) -lc0(l), c(-0.99, 0.99))$minimum else lam_start
    obj <- function(th) { Lam <- th[1] + th[2] * D
      if (max(abs(Lam)) >= 0.99) return(1e10); -lc_general(Lam, y, Hy, Z, Hs) }
    curv <- function(th) {
      h <- 1e-3; Hm <- matrix(NA, 2, 2)
      for (i in 1:2) for (j in 1:2) {
        ei <- c(0, 0); ei[i] <- h; ej <- c(0, 0); ej[j] <- h
        Hm[i, j] <- (f(th + ei + ej) - f(th + ei - ej) - f(th - ei + ej) + f(th - ei - ej)) / (4 * h^2)
      }
      ev <- tryCatch(eigen(-(Hm + t(Hm)) / 2, symmetric = TRUE, only.values = TRUE)$values, error = function(e) c(NA, NA))
      V  <- tryCatch(solve(-Hm), error = function(e) matrix(NA, 2, 2))
      list(se = if (!is.finite(V[2, 2]) || V[2, 2] <= 0) NA_real_ else sqrt(V[2, 2]),
           pd = as.numeric(all(is.finite(ev)) && min(ev) > 0))
    }
    o <- if (OPTIM == "BFGS")
           optim(c(lam_hat, 0), obj, method = "BFGS", control = list(reltol = 1e-8, maxit = 100))
         else
           optim(c(lam_hat, 0), obj, method = "Nelder-Mead", control = list(reltol = 1e-8, maxit = 300))
    l1 <- -o$value
    o0 <- optimize(function(l) -lc0(l), c(lam_hat - null_window, lam_hat + null_window))
    l0 <- max(-o0$objective, lc0(lam_hat))
    LR <- 2 * (l1 - l0); p2 <- 1 - pchisq(max(LR, 0), 1); lamD <- o$par[2]
    cv <- curv(o$par); se <- cv$se
    max_abs_lam <- max(abs(o$par[1] + o$par[2] * c(0, 1)))
    null_edge   <- abs(o0$minimum - lam_hat) > null_window - 0.01   # restricted optimum at the window edge
    l0_full     <- -optimize(function(l) -lc0(l), c(-0.99, 0.99))$objective
    flagged <- o$convergence != 0 || !is.finite(LR) || LR < LR_TOL || cv$pd == 0 || !is.finite(se) ||
               max_abs_lam >= BOUND || null_edge
    out <- c(LR = LR, p2 = p2,
             p_cens = if (lamD < 0) p2 / 2 else 1 - p2 / 2,
             p_loss = if (lamD > 0) p2 / 2 else 1 - p2 / 2,
             lambda0 = o$par[1], lambdaD = lamD, se_lamD = se, mde = 2.8 * se,
             conv = o$convergence, hess_pd = cv$pd, max_abs_lam = max_abs_lam, lam_hat = lam_hat,
             null_edge = as.numeric(null_edge), l0_gain_full = l0_full - l0, flagged = as.numeric(flagged))
    refit <- c(refit_run = 0, conv_refit = NA, hess_pd_refit = NA, boundary_refit = NA, refit_success = NA,
               LR_refit = NA, lambdaD_refit = NA, se_refit = NA, p_cens_refit = NA)
    if (flagged) refit <- tryCatch({
      start <- if (all(is.finite(o$par)) && max(abs(o$par[1] + o$par[2] * c(0, 1))) < 0.99) o$par else c(lam_hat, 0)
      o2 <- optim(start, obj, method = "Nelder-Mead", control = list(reltol = 1e-10, maxit = 600))
      l0r <- max(l0, l0_full); LRr <- 2 * (-o2$value - l0r); cv2 <- curv(o2$par)
      bnd <- max(abs(o2$par[1] + o2$par[2] * c(0, 1))) >= BOUND
      p2r <- 1 - pchisq(max(LRr, 0), 1)
      ok  <- o2$convergence == 0 && is.finite(LRr) && LRr >= LR_TOL && cv2$pd == 1 && is.finite(cv2$se) && !bnd
      c(refit_run = 1, conv_refit = o2$convergence, hess_pd_refit = cv2$pd, boundary_refit = as.numeric(bnd),
        refit_success = as.numeric(ok), LR_refit = LRr, lambdaD_refit = o2$par[2], se_refit = cv2$se,
        p_cens_refit = if (o2$par[2] < 0) p2r / 2 else 1 - p2r / 2)
    }, error = function(e) { r <- refit; r[["refit_run"]] <- 1; r[["refit_success"]] <- 0; r })
    c(out, refit)
  }
  COLS <- c("LR", "p2", "p_cens", "p_loss", "lambda0", "lambdaD", "se_lamD", "mde", "conv", "hess_pd",
            "max_abs_lam", "lam_hat", "null_edge", "l0_gain_full", "flagged",
            "refit_run", "conv_refit", "hess_pd_refit", "boundary_refit", "refit_success",
            "LR_refit", "lambdaD_refit", "se_refit", "p_cens_refit")

# ————————————————————————————————replications
# fixed seed per replication, parallel runner
  draw <- function(r) {
    set.seed(REP_SEED + r)
    X <- rnorm(n); eps <- rnorm(n, sd = sqrt(sigma2))
    HX <- as.numeric(H %*% X)
    y  <- as.numeric(Sinv %*% (beta0 * X + gamma0 * HX + eps))
    list(X = X, HX = HX, y = y, Hy = as.numeric(H %*% y))
  }
  one_rep <- function(r) {
    d <- draw(r)
    do.call(rbind, lapply(GROUP_SIZES, function(m) {
      res <- tryCatch(at_cap_test_diag(d$y, d$X, d$HX, d$Hy, D_list[[as.character(m)]]),
                      error = function(e) rep(NA_real_, length(COLS)))
      c(rep = r, m = m, res)
    }))
  }
  cl <- NULL
  if (CORES > 1) { cl <- makeCluster(CORES); on.exit(stopCluster(cl), add = TRUE)
    clusterEvalQ(cl, suppressPackageStartupMessages(library(Matrix))) }
  run <- function(idx, fun) if (is.null(cl)) lapply(idx, fun) else parLapply(cl, idx, fun)

  if (VERIFY) {
    stopifnot(file.exists(V7))
    env <- new.env(parent = globalenv()); assign("ATCAP_OPTIM", OPTIM, envir = env)
    for (e in parse(V7)) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
                             as.character(e[[2]]) %in% c("lc_general", "at_cap_test", "MDE_MAX")) eval(e, env)
    stopifnot(exists("at_cap_test", envir = env), exists("lc_general", envir = env))
    tool <- get("at_cap_test", envir = env)
    one_verify <- function(r) {
      d <- draw(r)
      do.call(rbind, lapply(GROUP_SIZES, function(m) {
        D <- D_list[[as.character(m)]]
        a <- at_cap_test_diag(d$y, d$X, d$HX, d$Hy, D)
        tl <- function(lh) tool(d$y, d$X, d$HX, d$Hy, H, Inf, lh, min_n = 1, D = D)
        b <- tl(a[["lam_hat"]]); bp <- tl(a[["lam_hat"]] + 0.01); bm <- tl(a[["lam_hat"]] - 0.01)
        c(rep = r, m = m, applicable = b[["applicable"]],
          d_LR = a[["LR"]] - b[["LR"]], d_lamD = a[["lambdaD"]] - b[["lambdaD"]],
          d_se = a[["se_lamD"]] - b[["se_lamD"]], d_p = a[["p_cens"]] - b[["p_cens"]],
          start_LR = max(abs(bp[["LR"]] - b[["LR"]]), abs(bm[["LR"]] - b[["LR"]])),
          start_p  = max(abs(bp[["p_cens"]] - b[["p_cens"]]), abs(bm[["p_cens"]] - b[["p_cens"]])),
          start_flip = as.numeric(length(unique(c(b[["p_cens"]], bp[["p_cens"]], bm[["p_cens"]]) < 0.05)) > 1 ||
                                  length(unique(c(b[["p_cens"]], bp[["p_cens"]], bm[["p_cens"]]) < 0.05 / 3)) > 1),
          LR = b[["LR"]], p_cens = b[["p_cens"]])
      }))
    }
    v <- as.data.frame(do.call(rbind, run(seq_len(N_REP), one_verify)))
    cat(sprintf("\nVERIFY: %d replications x 4 group sizes = %d fits, optimiser %s, tool file %s\n", N_REP, nrow(v), OPTIM, V7))
    cat("(a) same data, same starting value: this script minus at_cap_test() of the tool, largest absolute difference\n")
    cat(sprintf("    LR %.2e | lambda_D %.2e | se %.2e | one-sided p %.2e | tool reports applicable in %d of %d fits\n",
                max(abs(v$d_LR)), max(abs(v$d_lamD)), max(abs(v$d_se)), max(abs(v$d_p)), sum(v$applicable == 1), nrow(v)))
    cat("(b) tool with the starting value moved by +0.01 and -0.01: largest absolute change\n")
    cat(sprintf("    LR %.2e | one-sided p %.2e | fits whose 5%% or 1.67%% decision changes: %d of %d\n",
                max(v$start_LR), max(v$start_p), sum(v$start_flip), nrow(v)))
    saveRDS(list(verify = v, settings = list(N_REP = N_REP, optimiser = OPTIM, REP_SEED = REP_SEED, tool_file = V7),
                 session = sessionInfo()), "at_cap_group_size_v2_verify.rds")
    cat("saved: at_cap_group_size_v2_verify.rds\n")
    return(invisible(NULL))
  }

  settings <- list(version = VERSION, N_REP = N_REP, NET_SEED = NET_SEED, TIE_SEED = TIE_SEED, REP_SEED = REP_SEED,
                   GROUP_SIZES = GROUP_SIZES, lambda0 = lambda0, beta0 = beta0, gamma0 = gamma0,
                   sigma2 = sigma2, optimiser = OPTIM, n = n, BOUND = BOUND, LR_TOL = LR_TOL)
  key <- settings[setdiff(names(settings), "N_REP")]
  PARTIAL <- "at_cap_group_size_v2_partial.rds"
  done <- list()
  if (file.exists(PARTIAL)) { p <- readRDS(PARTIAL)
    if (identical(p$key, key)) { done <- p$done; cat(sprintf("resuming: %d replications found in %s\n", length(done), PARTIAL)) }
    else cat(sprintf("%s has other settings and is ignored (it will be overwritten)\n", PARTIAL)) }
  todo <- setdiff(seq_len(N_REP), as.integer(names(done)))
  t0 <- Sys.time()
  blocks <- split(todo, ceiling(seq_along(todo) / (25 * CORES)))
  for (b in blocks) {
    out <- run(b, one_rep)
    names(out) <- b; done <- c(done, out)
    saveRDS(list(key = key, done = done), PARTIAL)
    cat(sprintf("  %4d / %d replications, %.1f minutes\n", length(done), N_REP,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  done <- done[as.character(seq_len(N_REP))]
  res <- as.data.frame(do.call(rbind, done))
  names(res) <- c("rep", "m", COLS)
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  ci <- function(k, N) sprintf("[%.1f, %.1f]", 100 * if (k == 0) 0 else qbeta(0.025, k, N - k + 1),
                               100 * if (k == N) 1 else qbeta(0.975, k + 1, N - k))
  summ <- do.call(rbind, lapply(GROUP_SIZES, function(m) {
    d <- res[res$m == m, ]; N <- nrow(d)
    failed <- is.na(d$LR)   # the fit stopped with an error
    valid  <- !failed & d$flagged == 0   # same definition as flagged in the fit
    cnt <- function(x) sum(x, na.rm = TRUE)
    p_ref <- ifelse(!is.na(d$refit_run) & d$refit_run == 1 & !is.na(d$p_cens_refit), d$p_cens_refit, d$p_cens)
    k5 <- cnt(d$p_cens < 0.05); k1 <- cnt(d$p_cens < 0.05 / 3)
    data.frame(group_size = m, share = 100 * m / n, n_rep = N,
               rej5 = k5, size5_all = 100 * k5 / N, ci5 = ci(k5, N),
               rej167 = k1, size167_all = 100 * k1 / N, ci167 = ci(k1, N),
               n_valid = sum(valid), flagged_pct = 100 * (N - sum(valid)) / N,
               size5_valid = 100 * cnt(d$p_cens[valid] < 0.05) / max(sum(valid), 1),
               size167_valid = 100 * cnt(d$p_cens[valid] < 0.05 / 3) / max(sum(valid), 1),
               size5_refit = 100 * cnt(p_ref < 0.05) / N, size167_refit = 100 * cnt(p_ref < 0.05 / 3) / N,
               size5_wald  = 100 * cnt(d$lambdaD / d$se_lamD < qnorm(0.05)) / N,
               two_sided5  = 100 * cnt(d$p2 < 0.05) / N, loss_tail5 = 100 * cnt(d$p_loss < 0.05) / N,
               error = sum(failed), not_conv = cnt(d$conv != 0), hess_not_pd = cnt(d$hess_pd == 0),
               se_not_finite = cnt(!failed & !is.finite(d$se_lamD)), neg_LR = cnt(d$LR < LR_TOL),
               near_bound = cnt(d$max_abs_lam >= BOUND), null_edge = cnt(d$null_edge == 1),
               max_l0_gain = if (all(failed)) NA else max(d$l0_gain_full, na.rm = TRUE),
               flagged = cnt(d$flagged == 1), refit_run = cnt(d$refit_run == 1),
               refit_ok = cnt(d$refit_success == 1), refit_not_ok = cnt(d$refit_run == 1 & d$refit_success == 0),
               mean_lamD = mean(d$lambdaD, na.rm = TRUE), median_lamD = median(d$lambdaD, na.rm = TRUE),
               sd_lamD = sd(d$lambdaD, na.rm = TRUE), median_se = median(d$se_lamD, na.rm = TRUE),
               se_over_sd = median(d$se_lamD, na.rm = TRUE) / sd(d$lambdaD, na.rm = TRUE),
               median_mde = median(d$mde, na.rm = TRUE), mde_le_017 = 100 * cnt(d$mde <= 0.17) / N,
               stringsAsFactors = FALSE)
  }))
  cat(sprintf("\n%d replications, optimiser %s, script %s, %.1f minutes in this run\n", N_REP, OPTIM, VERSION, elapsed))
  show <- function(cols) { print(format(summ[, c("group_size", cols)], digits = 3), row.names = FALSE); cat("\n") }
  cat("\n1. Raw false-alarm rates in % (one-sided, against lambda_D < 0), every replication in the denominator;\n",
      "  a fit that stopped with an error counts as a non-rejection. ci = exact binomial 95% interval.\n", sep = "")
  show(c("share", "n_rep", "rej5", "size5_all", "ci5", "rej167", "size167_all", "ci167"))
  cat("2. Next to the raw rates, not instead of them: rate among unflagged fits ('valid'), rate with refits of\n",
      "  flagged fits ('refit'), Wald version (lambda_D / se below -1.645), two-sided and link-loss tail at 5%.\n", sep = "")
  show(c("n_valid", "flagged_pct", "size5_valid", "size167_valid", "size5_refit", "size167_refit", "size5_wald", "two_sided5", "loss_tail5"))
  cat("3. Numerical diagnostics (counts of fits). max_l0_gain: largest gain of an independent restricted fit on (-0.99, 0.99).\n")
  show(c("error", "not_conv", "hess_not_pd", "se_not_finite", "neg_LR", "near_bound", "null_edge", "max_l0_gain", "flagged", "refit_run", "refit_ok", "refit_not_ok"))
  cat("4. Estimate of lambda_D (true value 0), reported standard error and minimum detectable gap:\n")
  show(c("mean_lamD", "median_lamD", "sd_lamD", "median_se", "se_over_sd", "median_mde", "mde_le_017"))
  cat(sprintf("If the true rate equals the nominal level, the central 95%% range of the number of rejections in %d replications is %d-%d (5%%) and %d-%d (1.67%%).\n",
              N_REP, qbinom(0.025, N_REP, 0.05), qbinom(0.975, N_REP, 0.05), qbinom(0.025, N_REP, 0.05 / 3), qbinom(0.975, N_REP, 0.05 / 3)))
  file <- "at_cap_group_size_v2_result.rds"
  saveRDS(list(summary = summ, replications = res, settings = settings, degree_table = table(deg),
               elapsed_min_this_run = elapsed, session = sessionInfo()), file)
  cat("saved:", file, "\n")
})
