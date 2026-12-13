if (!exists("at_cap_test")) stop("source detection_tool_v7.R first")
library(haven)
if (!exists("MDE_MAX")) MDE_MAX <- 0.17
if (!exists("F_MIN")) F_MIN <- 10
if (!exists("FF_LEVEL")) FF_LEVEL <- 0.05
if (!exists("CAI_DIR")) CAI_DIR <- "../data/cai"

# ————————————————————————————————data files
# locate the two Stata files
cai_file <- function(f) { p1 <- file.path(CAI_DIR, f); if (file.exists(p1)) p1 else file.path(CAI_DIR, "dta", f) }

# ————————————————————————————————nominations to network
# directed adjacency and original list lengths
raw <- read_dta(cai_file("0422allinforawnet.dta"))
raw <- raw[!(raw$network_missname == 1 & is.na(raw$network_id)), ]
edges_all <- unique(raw[!is.na(raw$network_id) & raw$network_id != 99, c("id", "network_id")])
nom_count <- table(edges_all$id)   # original list length per household
hh <- read_dta(cai_file("0422survey.dta"))
ids <- sort(unique(hh$id))
edges <- edges_all[edges_all$id %in% ids & edges_all$network_id %in% ids, ]
cat(sprintf("nominations %d, of which to households in the survey file: %d (%.1f%%)\n",
            nrow(edges_all), nrow(edges), 100 * nrow(edges) / nrow(edges_all)))
n <- length(ids); idx <- setNames(seq_len(n), ids)
H0 <- matrix(0, n, n); H0[cbind(idx[as.character(edges$id)], idx[as.character(edges$network_id)])] <- 1
diag(H0) <- 0
hh <- hh[match(ids, hh$id), ]
hh$nom_orig <- as.numeric(nom_count[as.character(hh$id)]); hh$nom_orig[is.na(hh$nom_orig)] <- 0
outdeg <- rowSums(H0); indeg <- colSums(H0)
cat(sprintf("households %d | in-sample links %d | mean in-sample out-degree %.2f | original list = 5: %.1f%% | isolated in sample: %d\n",
            n, sum(H0), mean(outdeg), 100 * mean(hh$nom_orig == 5), sum(outdeg == 0)))
cat(sprintf("reciprocity %.3f | clustering %.3f | in-degree sd %.2f | within-village nominations %.1f%%\n",
            sum(H0 * t(H0)) / sum(H0),
            transitivity(graph_from_adjacency_matrix(H0, "directed"), type = "average"),
            sd(indeg), 100 * mean(raw$address == raw$network_address, na.rm = TRUE)))

# ————————————————————————————————variables
# sample, outcome, rice area and controls
keep <- outdeg > 0 & !is.na(hh$takeup_survey) & !is.na(hh$ricearea_2010) & hh$nom_orig > 0
ctrl_names <- c("male", "age", "agpop", "literacy", "intensive", "delay", "info_none", "risk_averse", "disaster_prob")
keep <- keep & complete.cases(hh[, ctrl_names])
H0 <- H0[keep, keep]; hh <- hh[keep, ]; n <- nrow(H0)
keep2 <- rowSums(H0) > 0; H0 <- H0[keep2, keep2]; hh <- hh[keep2, ]; n <- nrow(H0)
D_orig <- as.numeric(hh$nom_orig == 5)   # at the cap in the original survey
cat(sprintf("analysis sample: %d households, %d natural villages, at original cap %.1f%%, below %d\n",
            n, length(unique(hh$address)), 100 * mean(D_orig), sum(D_orig == 0)))

y  <- as.numeric(hh$takeup_survey)
X  <- as.numeric(scale(hh$ricearea_2010))   # own characteristic: rice area, standardised
Cm <- model.matrix(~ factor(address) + male + age + agpop + literacy + intensive + delay + info_none +
                     risk_averse + disaster_prob, data = hh)   # controls incl. natural-village dummies
partial <- function(v, C) as.numeric(v - C %*% qr.coef(qr(C), v))

# ————————————————————————————————one run of the tool
# partialled regressors, three components, verdicts
run_once <- function(Hadj, label, D) {
  P <- prep_H(Hadj, Inf, 1000); Hm <- as.matrix(P$H)
  Hy <- as.numeric(P$H %*% y); HX <- as.numeric(P$H %*% X); H2X <- as.numeric(P$H2 %*% X)
  yt <- partial(y, Cm); Hyt <- partial(Hy, Cm); Xt <- partial(X, Cm); HXt <- partial(HX, Cm); H2Xt <- partial(H2X, Cm)
  ex <- extra_from_D(D); if (!is.null(ex)) ex <- partial(ex, Cm)   # D in the base model, partialled (FWL)
  t2 <- tsls_fit(yt, Xt, HXt, Hyt, H2Xt, extra = ex)
  tq <- qmle_fit(yt, Xt, HXt, Hyt, P$omega, P$grid, P$logdet, extra = ex)
  hz <- hausman(t2, tq)
  bx <- bierens_x(yt, Xt, HXt, Hyt, P$H, tq[["lambda"]], extra = ex)
  ff <- bierens_ff_pretest(yt, Xt, extra = ex)   # functional-form pre-test, no network
  ac <- at_cap_test(yt, Xt, HXt, Hyt, Hm, Inf, tq[["lambda"]], D = D, mde_max = MDE_MAX)
  c(n = n, F1 = t2[["F1"]], l2 = t2[["lambda"]], se2 = t2[["se"]], lq = tq[["lambda"]], seq = tq[["se"]],
    d = hz[["d"]], p_h = hz[["p"]], T_B = bx[["stat"]], p_b = bx[["p"]], T_ff = ff[["stat"]], p_ff = ff[["p"]],
    appl = ac[["applicable"]], mde_ok = ac[["mde_ok"]], lamD = ac[["lambdaD"]], se_lamD = ac[["se_lamD"]], mde = ac[["mde_lamD"]],
    p_cens = ac[["p_cens"]], p_loss = ac[["p_loss"]], below = ac[["share_below"]])
}

verdicts <- function(r, alpha = 0.05) {
  appl <- !is.na(r[["appl"]]) && r[["appl"]] == 1
  lev  <- alpha / (2 + appl)
  h <- if (r[["F1"]] < F_MIN) "cannot judge (F < 10)"
       else if (is.na(r[["p_h"]])) "cannot judge (variance difference <= 0)"
       else if (r[["p_h"]] < lev) "rejects" else "does not reject"
  b <- if (r[["p_ff"]] < FF_LEVEL) sprintf("cannot judge (functional form: T = %.2f without the network)", r[["T_ff"]])
       else if (r[["p_b"]] < lev) "rejects" else "does not reject"
  a <- if (!appl) "not applicable"
       else if (r[["p_cens"]] < lev) "rejects"
       else if (!is.na(r[["mde"]]) && r[["mde"]] <= MDE_MAX) sprintf("does not reject (minimum detectable gap %.2f)", r[["mde"]])
       else sprintf("cannot judge (minimum detectable gap %.2f > %.2f)", r[["mde"]], MDE_MAX)
  st <- c(h, b, a)
  tool <- if (any(startsWith(st, "rejects"))) "ALARM"
          else if (any(startsWith(st, "cannot judge"))) "CANNOT JUDGE"
          else "no evidence"
  cat(sprintf("%-22s components share %.2f%% each | Hausman: %s | Bierens-X: %s | at-cap: %s | tool: %s\n",
              "", 100 * lev, h, b, a, tool))
  invisible(list(overall = tool, components = setNames(st, c("Hausman", "Bierens-X", "at-cap")), level = lev))
}
fmt <- function(r, label) cat(sprintf("%-22s F=%5.0f | 2SLS %.3f (%.3f) | QMLE %.3f (%.3f) | d=%+.3f p_H=%.3f%s | T_B=%.2f p_B=%.3f | at-cap %s\n",
  label, r[["F1"]], r[["l2"]], r[["se2"]], r[["lq"]], r[["seq"]], r[["d"]], r[["p_h"]],
  if (r[["F1"]] < F_MIN) " (F<10: cannot judge)" else "", r[["T_B"]], r[["p_b"]],
  if (!is.na(r[["lamD"]])) sprintf("lamD %+.3f se %.3f mde %.3f p_cens %.3f p_loss %.3f (below %.1f%%, %s)", r[["lamD"]], r[["se_lamD"]], r[["mde"]],
                                   r[["p_cens"]], r[["p_loss"]], 100 * r[["below"]], if (r[["appl"]] == 1) "applicable" else "not applicable") else "n/a"))

# ————————————————————————————————observed cap and sub-caps
# cap 5 run, optional stricter caps
cat("\n=== observed network (cap 5) ===\n")
obs <- run_once(H0, "K = 5 (observed)", D = D_orig); fmt(obs, "K = 5 (observed)"); verdicts(obs)

if (!exists("CAI_SUBCENSOR")) CAI_SUBCENSOR <- FALSE   # TRUE reruns the sub-censoring rows (hours)
sub <- list()
if (CAI_SUBCENSOR) cat("\n=== sub-censoring (random nested retention), 20 draws each ===\n")
for (Kp in if (CAI_SUBCENSOR) c(4, 3) else integer(0)) {
  rs <- t(sapply(1:20, function(s) { Hs <- apply_topk(H0, Kp, "random", seed = 3000 + s)
    run_once(Hs, sprintf("K' = %d", Kp), D = as.numeric(rowSums(Hs) == Kp)) }))
  sub[[as.character(Kp)]] <- rs
  med <- apply(rs, 2, median); rej <- c(h = mean(rs[, "p_h"] < 0.05), b = mean(rs[, "p_b"] < 0.05),
                                          c = mean(rs[, "p_cens"] < 0.05, na.rm = TRUE))
  fmt(med, sprintf("K' = %d (median)", Kp)); verdicts(med)
  cat(sprintf("%-22s share of draws rejecting at 5%%: Hausman %.2f, Bierens-X %.2f, at-cap %.2f\n", "", rej[["h"]], rej[["b"]], rej[["c"]]))
}
save_result(list(obs = obs, sub = sub, sample_n = n), "cai_application")
