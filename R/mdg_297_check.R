local({

# ————————————————————————————————read results
# load the saved group-size replications
  f <- "at_cap_group_size_v2_result.rds"   # output of the group-size experiment
  if (!file.exists(f)) stop("put this script in the folder that contains ", f)
  d <- readRDS(f)$replications
  stopifnot(all(c("m", "p_cens", "se_lamD") %in% names(d)))
  dmin <- 0.17   # the label threshold of the tool

# ————————————————————————————————relabel
# non-rejections under constants 2.8 and 2.97
  out <- do.call(rbind, lapply(sort(unique(d$m)), function(m) do.call(rbind, lapply(c(0.05, 0.05 / 3), function(a) {
    x <- d[d$m == m & !is.na(d$p_cens) & !is.na(d$se_lamD), ]; N <- nrow(x)
    nonrej <- x$p_cens >= a   # non-rejections at this level
    ok28 <- 2.8 * x$se_lamD <= dmin; ok297 <- 2.97 * x$se_lamD <= dmin   # gap under each constant
    data.frame(group = m, level = round(100 * a, 2), N = N,
               median_mdg_2.8 = round(median(2.8 * x$se_lamD), 3), median_mdg_2.97 = round(median(2.97 * x$se_lamD), 3),
               pct_mdg_ok_2.8 = round(100 * mean(ok28), 1), pct_mdg_ok_2.97 = round(100 * mean(ok297), 1),
               rejections = sum(!nonrej),
               no_evidence_2.8 = sum(nonrej & ok28), no_evidence_2.97 = sum(nonrej & ok297),
               cannot_judge_2.8 = sum(nonrej & !ok28), cannot_judge_2.97 = sum(nonrej & !ok297),
               relabelled = sum(nonrej & ok28 & !ok297),   # no evidence with 2.8, cannot judge with 2.97
               pct_of_all = round(100 * sum(nonrej & ok28 & !ok297) / N, 1),
               pct_of_nonrej = round(100 * sum(nonrej & ok28 & !ok297) / max(sum(nonrej), 1), 1))
  }))))

# ————————————————————————————————print and save
# table to console and CSV
  print(out, row.names = FALSE)
  cat("\n'relabelled': non-rejections that are 'no evidence' with 2.8 and 'cannot judge' with 2.97.\n",
      "Rejection decisions are the same under both constants by construction.\n", sep = "")
  write.csv(out, "mdg_297_check.csv", row.names = FALSE)
  cat("saved: mdg_297_check.csv\n")
})
