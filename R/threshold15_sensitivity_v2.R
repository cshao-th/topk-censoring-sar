suppressPackageStartupMessages({ library(igraph); library(Matrix); library(parallel) })

local({
  args <- commandArgs(trailingOnly = TRUE); args <- args[!grepl("^--", args)]

# ————————————————————————————————arguments
# replications, cores, thresholds, optional summarise
  glob <- function(nm, default) if (exists(nm, envir = globalenv())) get(nm, envir = globalenv()) else default
  num  <- args[grepl("^[0-9]+$", args)]
  N_REP <- as.integer(if (length(num) >= 1) num[1] else glob("N_REP", 1000L))
  CORES <- as.integer(if (length(num) >= 2) num[2] else glob("CORES", max(1L, min(8L, detectCores() - 1L))))
  OPTIM <- if (any(args %in% c("BFGS", "NM"))) args[args %in% c("BFGS", "NM")][1] else glob("ATCAP_OPTIM", "BFGS")
  THRESH <- as.integer(glob("SENS_THRESHOLDS", c(20L, 15L)))   # the experiment is 20 against 15
  TEST_MODE <- isTRUE(glob("SENS_TEST_MODE", FALSE))   # only for testing on another network
  SUMMARISE <- glob("SENS_SUMMARISE", NULL)   # summarise a finished run, no simulation
  DIR <- getwd()
  need <- c("functions_only_v2.R", "detection_tool_v6.R", "detection_tool_v7.R")
  if (!all(file.exists(need))) stop("missing in ", DIR, ": ", paste(need[!file.exists(need)], collapse = ", "))
  stopifnot(OPTIM %in% c("BFGS", "NM"), N_REP >= 1, CORES >= 1, length(THRESH) == 2)
  RNG_SEED <- 900L; n <- 800L

# ————————————————————————————————designs and tool
# three designs built from the thesis files
  build <- function(DIR, OPTIM, THRESH) {
    suppressPackageStartupMessages({ library(igraph); library(Matrix) })
    env <- new.env(parent = globalenv())
    for (f in file.path(DIR, c("functions_only_v2.R", "detection_tool_v6.R", "detection_tool_v7.R"))) for (e in parse(f)) {
      if (!(is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) && is.name(e[[2]]))) next
      rhs <- e[[3]]
      if ((is.call(rhs) && identical(rhs[[1]], as.name("function"))) || (is.atomic(rhs) && length(rhs) == 1)) eval(e, env)
    }
    assign("ATCAP_OPTIM", OPTIM, envir = env); assign("SIGMA_EPS", sqrt(0.1), envir = env)
    g <- function(nm) get(nm, envir = env)
    lambda0 <- 0.4; beta0 <- 1; gamma0 <- 0.3; sig <- sqrt(0.1); alpha <- 0.05
    G0 <- g("with_seed")(g("NET_SEED"), g("generate_network_v2")(800, 8, 0.1))   # nets$clustered of detection_tool_v6.R
    G  <- g("row_normalize")(G0); nn <- nrow(G)
    PA <- g("prep_H")(G0, 6, 1000); PB <- g("prep_H")(G0, Inf, 1000)
    HA <- as.matrix(PA$H); HB <- as.matrix(PB$H)
    DA <- as.numeric(rowSums(HA > 0) == 6); DB <- as.numeric(rowSums(HB > 0) >= 6)
    designs <- list(
      A = list(label = "A power: clustered, K = 6",                 P = PA, Hd = HA, D = DA, K = 6,   Gtrue = G,  S_inv = solve(diag(nn) - lambda0 * G)),
      B = list(label = "B size: clustered, no cap, split at 6",     P = PB, Hd = HB, D = DB, K = Inf, Gtrue = G,  S_inv = solve(diag(nn) - lambda0 * G)),
      C = list(label = "C placebo: H and D of A, H true",           P = PA, Hd = HA, D = DA, K = 6,   Gtrue = HA, S_inv = solve(diag(nn) - lambda0 * HA)))
    NAMES <- c("cmin", "D_in_base", "l2", "lq", "F1", "p_h", "p_b", "p_ff", "appl", "LR", "p_c", "p_l", "lamD", "se", "mde", "conv", "atcap_error", "arm_error")
    one_arm <- function(ds, y, X, cmin) {
      P <- ds$P; ex <- g("extra_from_D")(ds$D, min_n = cmin)
      Hy <- as.numeric(P$H %*% y); HX <- as.numeric(P$H %*% X); H2X <- as.numeric(P$H2 %*% X)
      t2 <- g("tsls_fit")(y, X, HX, Hy, H2X, extra = ex)
      tq <- g("qmle_fit")(y, X, HX, Hy, P$omega, P$grid, P$logdet, extra = ex)
      hz <- g("hausman")(t2, tq)
      bx <- g("bierens_x")(y, X, HX, Hy, P$H, tq[["lambda"]], extra = ex)
      ff <- g("bierens_ff_pretest")(y, X, extra = ex)
      msg <- NA_character_
      ac <- tryCatch(g("at_cap_test")(y, X, HX, Hy, ds$Hd, ds$K, tq[["lambda"]], min_n = cmin, D = ds$D),
                     error = function(e) { msg <<- conditionMessage(e); NULL })
      v  <- function(nm) if (!is.null(ac) && nm %in% names(ac)) unname(ac[[nm]]) else NA_real_
      list(val = c(cmin = cmin, D_in_base = as.numeric(!is.null(ex)), l2 = t2[["lambda"]], lq = tq[["lambda"]], F1 = t2[["F1"]],
                   p_h = hz[["p"]], p_b = bx[["p"]], p_ff = ff[["p"]], appl = v("applicable"), LR = v("LR"), p_c = v("p_cens"), p_l = v("p_loss"),
                   lamD = v("lambdaD"), se = v("se_lamD"), mde = v("mde_lamD"), conv = v("conv"),
                   atcap_error = as.numeric(is.null(ac)), arm_error = 0),
           msg = if (is.na(msg)) NULL else paste("at-cap:", msg))
    }
    one_rep <- function(task) {
      out <- list(); errs <- list()
      for (dn in names(designs)) { ds <- designs[[dn]]
        y <- as.numeric(ds$S_inv %*% (beta0 * task$X + gamma0 * as.numeric(ds$Gtrue %*% task$X) + sig * task$z))   # as draw_y()
        for (cmin in THRESH) {
          amsg <- NULL
          r <- tryCatch(one_arm(ds, y, task$X, cmin), error = function(e) { amsg <<- conditionMessage(e); NULL })
          if (is.null(r)) { val <- setNames(rep(NA_real_, length(NAMES)), NAMES); val[["cmin"]] <- cmin; val[["arm_error"]] <- 1; msg <- paste("arm:", amsg) }
          else { val <- r$val; msg <- r$msg }
          if (!is.null(msg)) errs[[length(errs) + 1]] <- data.frame(rep = task$r, design = dn, cmin = cmin, message = msg, stringsAsFactors = FALSE)
          out[[length(out) + 1]] <- c(rep = task$r, design = match(dn, names(designs)), val)
        } }
      list(mat = do.call(rbind, out), errs = if (length(errs)) do.call(rbind, errs) else NULL)
    }
    w <- outer(seq_len(nn), seq_len(nn), function(i, j) (31 * i + 17 * j) %% 1009)
    list(one_rep = one_rep, labels = sapply(designs, function(d) d$label),
         groups = sapply(designs, function(d) c(below = sum(d$D == 0), at = sum(d$D == 1))),
         F_MIN = g("F_MIN"), FF_LEVEL = g("FF_LEVEL"), MDE_MAX = g("MDE_MAX"), NAMES = NAMES,
         fingerprint = c(G = sum(w * (G0 > 0)), H_A = sum(w * (HA > 0)), H_B = sum(w * (HB > 0))))
  }
  environment(build) <- globalenv()

# ————————————————————————————————run
# checkpointed replications, workers rebuild the networks
  B <- build(DIR, OPTIM, THRESH)
  cat(sprintf("replications %d | cores %d | optimiser %s | minimum group sizes %s\n", N_REP, CORES, OPTIM, paste(THRESH, collapse = " and ")))
  cat("at-cap groups (below / at):", paste(sprintf("%s %d / %d", colnames(B$groups), B$groups["below", ], B$groups["at", ]), collapse = " | "), "\n")
  small <- pmin(B$groups["below", ], B$groups["at", ])
  if (any(small != 18)) { txt <- "the smaller group is not 18 respondents in A, B and C: this is not the network of the thesis (other igraph version)"
    if (TEST_MODE) cat("TEST MODE:", txt, "\n") else stop(txt, ". Nothing was run.") }

  key <- list(version = "2", RNG_SEED = RNG_SEED, THRESH = THRESH, OPTIM = OPTIM, groups = B$groups, fingerprint = B$fingerprint,
              source_md5 = unname(tools::md5sum(file.path(DIR, need))), R_version = R.version.string,
              igraph_version = as.character(packageVersion("igraph")), rng_kind = RNGkind())
  errs <- NULL
  if (!is.null(SUMMARISE)) {
    old <- readRDS(SUMMARISE); res <- old$replications
    stopifnot(identical(as.integer(old$settings$THRESH), THRESH), identical(old$groups, B$groups))
    if (is.null(res$atcap_error)) { res$atcap_error <- NA; res$arm_error <- as.numeric(is.na(res$l2)) }
    errs <- old$errors; N_REP <- length(unique(res$rep)); OPTIM <- old$settings$optimiser
    cat(sprintf("summarising %s: %d replications, optimiser %s; no simulation is run\n", SUMMARISE, N_REP, OPTIM))
  } else {
  set.seed(RNG_SEED)
  tasks <- lapply(seq_len(N_REP), function(r) list(r = r, X = rnorm(n), z = rnorm(n)))

  cl <- NULL
  if (CORES > 1) { cl <- makeCluster(CORES); on.exit(stopCluster(cl), add = TRUE)
    init <- function(build, DIR, OPTIM, THRESH) { b <- build(DIR, OPTIM, THRESH); assign(".sens15", b, envir = globalenv()); b$fingerprint }
    environment(init) <- globalenv()
    fp <- clusterCall(cl, init, build, DIR, OPTIM, THRESH)
    if (!all(sapply(fp, function(x) identical(x, B$fingerprint)))) stop("a worker built other networks than the main process") }
  wf <- function(task) get(".sens15", envir = globalenv())$one_rep(task); environment(wf) <- globalenv()
  run <- function(idx) if (is.null(cl)) lapply(tasks[idx], B$one_rep) else parLapply(cl, tasks[idx], wf)

  PARTIAL <- "threshold15_sensitivity_v2_partial.rds"; done <- list()
  if (file.exists(PARTIAL)) { p <- readRDS(PARTIAL)
    if (identical(p$key, key)) { done <- p$done; cat(sprintf("resuming: %d replications found in %s\n", length(done), PARTIAL)) }
    else cat(PARTIAL, "comes from other files, versions or settings and is ignored (it will be overwritten)\n") }
  todo <- setdiff(seq_len(N_REP), as.integer(names(done))); t0 <- Sys.time()
  for (b in split(todo, ceiling(seq_along(todo) / (10 * CORES)))) {
    out <- run(b); names(out) <- b; done <- c(done, out); saveRDS(list(key = key, done = done), PARTIAL)
    cat(sprintf("  %4d / %d replications, %.1f minutes\n", length(done), N_REP, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  done <- done[as.character(seq_len(N_REP))]
  res <- as.data.frame(do.call(rbind, lapply(done, function(d) d$mat)))
  names(res) <- c("rep", "design", B$NAMES)
  errs <- do.call(rbind, lapply(done, function(d) d$errs))
  }

# ————————————————————————————————summary
# rates at both minimum group sizes
  alpha <- 0.05; pc <- function(x) sprintf("%.1f%%", 100 * x); na <- "n/a"
  summ <- list(); dec <- list()
  for (di in seq_along(B$labels)) for (cmin in THRESH) {
    m <- res[res$design == di & res$cmin == cmin, ]; N <- nrow(m)
    p_h <- ifelse(m$F1 < B$F_MIN, NA, m$p_h); p_b <- ifelse(m$p_ff < B$FF_LEVEL, NA, m$p_b)
    appl <- min(B$groups[, di]) >= cmin   # fixed by the group sizes, Section 7.4
    appl_r <- rep(appl, N); a3 <- alpha / (2 + as.integer(appl))
    appl_mismatch <- sum(m$arm_error %in% 0 & m$atcap_error %in% c(0, NA) & (is.na(m$appl) | (m$appl == 1) != appl))
    arm_fail <- is.na(m$l2); ac_fail <- appl & !arm_fail & (is.na(m$p_c) | is.na(m$conv) | !is.finite(m$se))
    rj <- function(p, a) !is.na(p) & p < a
    comb <- rj(p_h, a3) | rj(p_b, a3) | (appl_r & rj(m$p_c, a3))
    dec[[paste(di, cmin)]] <- comb
    lab <- if (appl) ifelse(rj(m$p_c, a3), "alarm", ifelse(!is.na(m$mde) & m$mde <= B$MDE_MAX, "no evidence", "cannot judge")) else NA
    summ[[length(summ) + 1]] <- data.frame(design = B$labels[di], min_group = cmin, stringsAsFactors = FALSE,
      at_cap_applicable = if (appl) "yes" else "no", D_in_base = if (all(m$D_in_base == 1, na.rm = TRUE)) "yes" else "no",
      tsls_median = sprintf("%.3f", median(m$l2, na.rm = TRUE)), qmle_median = sprintf("%.3f", median(m$lq, na.rm = TRUE)),
      hausman_5 = pc(mean(p_h < alpha, na.rm = TRUE)), hausman_cannot_judge = pc(mean(is.na(p_h))),
      bierens_5 = pc(mean(p_b < alpha, na.rm = TRUE)), bierens_cannot_judge = pc(mean(is.na(p_b))),
      at_cap_5 = if (appl) pc(mean(m$p_c < alpha, na.rm = TRUE)) else na, loss_tail_5 = if (appl) pc(mean(m$p_l < alpha, na.rm = TRUE)) else na,
      combined = pc(mean(comb)), combined_count = sum(comb),
      hausman_at_share = pc(mean(rj(p_h, a3))), bierens_at_share = pc(mean(rj(p_b, a3))), at_cap_at_share = if (appl) pc(mean(rj(m$p_c, a3))) else na,
      lamD_median = if (appl) sprintf("%+.3f", median(m$lamD, na.rm = TRUE)) else na,
      se_median = if (appl) sprintf("%.4f", median(m$se, na.rm = TRUE)) else na, lamD_sd = if (appl) sprintf("%.4f", sd(m$lamD, na.rm = TRUE)) else na,
      gap_median = if (appl) sprintf("%.3f", median(m$mde, na.rm = TRUE)) else na, gap_le_017 = if (appl) pc(mean(m$mde <= B$MDE_MAX, na.rm = TRUE)) else na,
      label_alarm = if (appl) pc(mean(lab == "alarm")) else na, label_no_evidence = if (appl) pc(mean(lab == "no evidence")) else na,
      label_cannot_judge = if (appl) pc(mean(lab == "cannot judge")) else na,
      arm_failed = sum(arm_fail), combined_without_failed = pc(mean(comb[!arm_fail])),
      at_cap_incomplete = if (appl) sum(ac_fail) else NA, not_conv = if (appl) sum(m$conv != 0, na.rm = TRUE) else NA,
      neg_LR = if (appl) sum(m$LR < -1e-6, na.rm = TRUE) else NA, se_missing = if (appl) sum(!arm_fail & !is.finite(m$se)) else NA,
      applicable_mismatch = appl_mismatch)
  }
  summ <- do.call(rbind, summ)
  op <- options(width = 250); on.exit(options(op), add = TRUE)
  show <- function(title, cols) { cat("\n", title, "\n", sep = ""); print(summ[, c("design", "min_group", cols)], row.names = FALSE, right = FALSE) }
  cat(sprintf("\n%d replications, optimiser %s\n", N_REP, OPTIM))
  show("1. Applicability, estimates, and each component on its own at the 5% level (Hausman and Bierens-X among the replications that can judge)",
       c("at_cap_applicable", "D_in_base", "tsls_median", "qmle_median", "hausman_5", "hausman_cannot_judge", "bierens_5", "bierens_cannot_judge", "at_cap_5", "loss_tail_5"))
  show("2. The tool: combined alarm rate, and each component at its Bonferroni share (2.5% with two components, 1.67% with three; every replication in the denominator)",
       c("combined", "combined_count", "hausman_at_share", "bierens_at_share", "at_cap_at_share"))
  show("3. At-cap component: slope difference, standard error, minimum detectable gap and label at the tool's level",
       c("lamD_median", "se_median", "lamD_sd", "gap_median", "gap_le_017", "label_alarm", "label_no_evidence", "label_cannot_judge"))
  show(paste0("4. Failures and numerical diagnostics (counts). arm_failed: a component other than at-cap stopped with an error, the replication counts as no alarm\n",
              "   in 'combined'. at_cap_incomplete: applicable, but no p-value, no convergence code or no standard error; the component keeps its share and does\n",
              "   not reject. applicable_mismatch: at_cap_test() returned another applicability than the group sizes imply. All of these should be 0."),
       c("arm_failed", "combined_without_failed", "at_cap_incomplete", "not_conv", "neg_LR", "se_missing", "applicable_mismatch"))
  if (!is.null(errs) && nrow(errs)) { cat(sprintf("\nERROR MESSAGES: %d (first 20 shown; all are in the result file)\n", nrow(errs))); print(utils::head(errs, 20), row.names = FALSE) }
  else cat("\nNo error message was recorded.\n")
  cat(sprintf("\n5. Same data, two minimum group sizes: decisions of the tool (n11: alarm at both; n10: alarm at %d only; n01: alarm at %d only; n00: no alarm at either)\n", THRESH[1], THRESH[2]))
  for (di in seq_along(B$labels)) { a <- dec[[paste(di, THRESH[1])]]; b <- dec[[paste(di, THRESH[2])]]
    cat(sprintf("   %-42s n11 = %4d | n10 = %4d | n01 = %4d | n00 = %4d | net change of the alarm rate from %d to %d: %+.1f points\n", B$labels[di],
                sum(a & b), sum(a & !b), sum(!a & b), sum(!a & !b), THRESH[1], THRESH[2], 100 * (sum(!a & b) - sum(a & !b)) / length(a))) }
  cat("\n6. Check against Table 7 (K = 6, clustered; 1000 replications): 2SLS 0.624, QMLE 0.451, Hausman 63.0%, Bierens-X 37.8%, combined 63.7%\n")
  s <- summ[1, ]; cat(sprintf("   design A at minimum group size %d here: 2SLS %s, QMLE %s, Hausman %s, Bierens-X %s, combined %s%s\n", THRESH[1], s$tsls_median, s$qmle_median,
      s$hausman_5, s$bierens_5, s$combined, if (N_REP != 1000) "   (not comparable: other number of replications)" else ""))
  outfile <- if (is.null(SUMMARISE)) "threshold15_sensitivity_v2_result.rds" else "threshold15_sensitivity_v2_summary_of_earlier_run.rds"
  saveRDS(list(summary = summ, replications = res, errors = errs, design_labels = B$labels, groups = B$groups, key = key,
               settings = list(N_REP = N_REP, RNG_SEED = RNG_SEED, THRESH = THRESH, optimiser = OPTIM), session = sessionInfo()), outfile)
  cat("saved:", outfile, "\n")
})
