## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## compare_ndmm_baselines.R — compare the S->P baseline-hazard forms for the NDMM illustrative
## example: main Weibull (data/ndmm/fit_ndmm.rds) vs 2nd-order fractional polynomial
## (fit_ndmm_fp2.rds) vs M-spline (fit_ndmm_mspline.rds). Produces (1) a LOO comparison on the IPD
## contribution and, as separate criteria, on the aggregate PFS and aggregate OS contributions (each
## endpoint's binomial likelihood is exact; only their sum, the composite likelihood, is not), by study
## and in total, and (2) an overlay of the fitted S->P baseline hazard over time. Run AFTER the two
## variant fits exist and the aggregate pointwise log-likelihoods are computed:
##   Rscript R/fit_ndmm_baselines.R fp2 ; Rscript R/fit_ndmm_baselines.R mspline
##   Rscript R/ndmm_agd_loglik.R
##   Rscript R/compare_ndmm_baselines.R
suppressWarnings(suppressMessages({ library(rstan); library(loo); source("R/base_numerics.R")
  trt_levels <- c("Pbo","Len","Thal"); source("R/prep_ipd.R"); source("R/prep_agd.R") }))

need <- c(main = "data/ndmm/fit_ndmm.rds", fp2 = "data/ndmm/fit_ndmm_fp2.rds",
          mspline = "data/ndmm/fit_ndmm_mspline.rds")
miss <- need[!file.exists(need)]
if (length(miss)) stop("missing fit(s): ", paste(names(miss), miss, sep="=", collapse=", "),
                       "\nRun R/fit_ndmm_baselines.R {fp2,mspline} first.")

## ---- rebuild the IPD standata (t1/eventS/prog/t2/eventP/study/trt/X), same prep as the fits -----
ipd <- readRDS("data/ndmm/ndmm_ipd_st.rds"); lt <- readRDS("data/ndmm/ndmm_agd_lt.rds")
cov <- readRDS("data/ndmm/ndmm_agd_cov.rds"); meta <- readRDS("data/ndmm/ndmm_meta.rds")
studies <- c("Attal2012","McCarthy2012","Palumbo2014","Jackson2019","Morgan2012")
for (dn in c("ipd","lt","cov")) { d <- get(dn); if (is.character(d$study)) d$study <- match(d$study, studies); assign(dn, d) }
sd <- prep_full_standata(ipd, lt, cov, meta$cor13, Ntilde = 32L)
N <- sd$N; J <- sd$J; Q <- sd$Q
X <- sd$X; study <- sd$study; trt <- sd$trt; t1 <- sd$t1; t2 <- sd$t2
eventS <- sd$eventS; prog <- sd$prog; eventP <- sd$eventP; grid <- sd$grid

## ---- Weibull main model: compute the IPD log-likelihood post-hoc from its posterior -------------
pm <- rstan::extract(readRDS(need["main"]))          # c_base[D,J,3], v[D,J,2], gSP/gSPt/gPD[D,K], beta1[D,Q,3], beta2SP[D,Q]
D  <- dim(pm$c_base)[1]
loglik_weibull <- matrix(0, D, N)
for (i in seq_len(N)) {
  j <- study[i]; k <- trt[i]; xi <- X[i, ]; act <- as.integer(k != 1)
  lpSP <- pm$beta1[, , 1] %*% xi + act * (pm$beta2SP %*% xi) + pm$gSP[, k]
  lpSD <- pm$beta1[, , 2] %*% xi
  lpPD <- pm$beta1[, , 3] %*% xi + pm$gPD[, k]
  vSP <- pm$v[, j, 1] + pm$gSPt[, k]; vSD <- pm$v[, j, 2]
  ll <- -(exp(pm$c_base[, j, 1] + lpSP) / vSP * t1[i]^vSP + exp(pm$c_base[, j, 2] + lpSD) / vSD * t1[i]^vSD)
  if (eventS[i] == 1) ll <- ll + pm$c_base[, j, 1] + (vSP - 1) * log(t1[i]) + lpSP
  else if (eventS[i] == 2) ll <- ll + pm$c_base[, j, 2] + (vSD - 1) * log(t1[i]) + lpSD
  if (prog[i] == 1) { ll <- ll - exp(pm$c_base[, j, 3] + lpPD) * (t2[i] - t1[i])
    if (eventP[i] == 1) ll <- ll + pm$c_base[, j, 3] + lpPD }
  loglik_weibull[, i] <- ll
}
ll_list <- list(Weibull = loglik_weibull,
                FP2     = readRDS("data/ndmm/loglik_ndmm_fp2.rds"),
                Mspline = readRDS("data/ndmm/loglik_ndmm_mspline.rds"))

## ---- LOO comparison (IPD contribution) ----------------------------------------------------------
loos <- lapply(ll_list, function(m) suppressWarnings(loo::loo(m)))
cmp  <- loo::loo_compare(loos)
cat("\n=== LOO comparison of S->P baseline forms (NDMM IPD contribution) ===\n")
print(cmp, simplify = FALSE)
## models in order of preference: row names in older versions of loo, a "model" column in newer ones
cmp_models <- if (is.data.frame(cmp) && "model" %in% names(cmp)) as.character(cmp$model) else rownames(cmp)
tab <- data.frame(model = cmp_models, elpd_diff = round(as.numeric(cmp[, "elpd_diff"]), 1),
                  se_diff = round(as.numeric(cmp[, "se_diff"]), 1),
                  looic = round(sapply(loos[cmp_models], function(l) l$estimates["looic","Estimate"]), 1))
cat("\n"); print(tab, row.names = FALSE)

## ---- the aggregate PFS and OS contributions, each a separate criterion (Section 2.3.3) -------------
## Each endpoint's binomial likelihood is exact for that endpoint, so LOO over its own life-table intervals
## is valid; the PFS and OS criteria are never added to each other. Pointwise terms: R/ndmm_agd_loglik.R.
rows_agd <- readRDS("data/ndmm/agd_rows.rds")
ll_agd <- list(Weibull = readRDS("data/ndmm/loglik_agd_weibull.rds"), FP2 = readRDS("data/ndmm/loglik_agd_fp2.rds"),
               Mspline = readRDS("data/ndmm/loglik_agd_mspline.rds"))
loos_agd <- lapply(c(PFS = "PFS", OS = "OS"), function(e) { ix <- rows_agd$endpoint == e
  lapply(ll_agd, function(m) suppressWarnings(loo::loo(m[, ix]))) })
## leave-interval-out: the PFS and OS counts of an interval share patients, so a per-endpoint criterion is
## conditional on the other endpoint's count for the left-out interval. Leaving both out together, and
## scoring one endpoint, removes that overlap (PSIS with the summed log-likelihood of the pair).
stopifnot(identical(rows_agd$endpoint, lt$endpoint), identical(rows_agd$study, studies[lt$study]))   # same rows
key <- paste(lt$study, lt$arm, lt$u_start, lt$u_eval)
iP <- which(lt$endpoint == "PFS"); iO <- which(lt$endpoint == "OS")[match(key[iP], key[lt$endpoint == "OS"])]
stopifnot(!anyNA(iO), identical(key[iP], key[iO]))
lio <- function(M, score, other) {
  lw <- weights(suppressWarnings(loo::psis(-(M[, score] + M[, other]), r_eff = 1)), log = TRUE, normalize = TRUE)
  sapply(seq_along(score), function(j) { x <- lw[, j] + M[, score[j]]; max(x) + log(sum(exp(x - max(x)))) })
}
pw_lio <- list(PFS = sapply(ll_agd, lio, score = iP, other = iO), OS = sapply(ll_agd, lio, score = iO, other = iP))
saveRDS(list(compare = cmp, table = tab, loos = loos, loos_agd = loos_agd, rows_agd = rows_agd, pw_lio = pw_lio),
        "data/ndmm/baseline_loo.rds")

## ---- by study and in total (paper/baseline_loo_table.tex) -------------------------------------------
## LOOIC per study = -2 x the sum of that study's pointwise ELPD; Delta ELPD against the best model on
## the IPD, with the SE of the paired pointwise differences (sqrt(n) x their SD). One panel per criterion.
mods <- c("Weibull", "FP2", "Mspline"); lab <- c(Weibull = "Weibull", FP2 = "FP2", Mspline = "M-spline")
best <- cmp_models[1]; oth <- setdiff(mods, best)
dsum <- function(pw, m, ix) { d <- pw[ix, m] - pw[ix, best]; c(sum(d), sqrt(length(d)) * sd(d)) }
f1 <- function(x) sub("^-(0\\.0)$", "\\1", sprintf("%.1f", x))   # no negative zero
panel <- function(title, L, by) {
  pw  <- sapply(L, function(l) l$pointwise[, "elpd_loo"])
  grp <- c(split(seq_along(by), by), list(Total = seq_along(by)))
  c(sprintf("\\multicolumn{6}{l}{\\textit{%s}}\\\\", title),
    sapply(names(grp), function(g) { ix <- grp[[g]]
      sprintf("%s & %s & %s \\\\", if (g == "Total") g else sprintf("%s ($n=%d$)", g, length(ix)),
        paste(sapply(mods, function(m) sprintf("$%.0f$", -2 * sum(pw[ix, m]))), collapse = " & "),
        paste(sapply(oth, function(m) { d <- dsum(pw, m, ix); sprintf("$%s\\;(%s)$", f1(d[1]), f1(d[2])) }), collapse = " & ")) }),
    sprintf("Largest $\\hat k$ & %s & \\\\", paste(sapply(mods, function(m) sprintf("$%.2f$", max(L[[m]]$diagnostics$pareto_k))), collapse = " & ")))
}
by_agd <- function(e) rows_agd$study[rows_agd$endpoint == e]
rows <- c(panel("IPD ($n$: patients)", loos, studies[study]), "\\midrule",
          panel("Aggregate PFS ($n$: life-table intervals)", loos_agd$PFS, by_agd("PFS")), "\\midrule",
          panel("Aggregate OS ($n$: life-table intervals)", loos_agd$OS, by_agd("OS")))
writeLines(c("\\begin{table}[htbp]\\centering\\footnotesize",
  "\\caption{Leave-one-out comparison of the S$\\to$P baseline-hazard forms on the IPD contribution and, as",
  "separate criteria, on the aggregate PFS and aggregate OS contributions, by study and in total; the aggregate",
  "PFS and OS criteria are not added to each other (Section~\\ref{sec:com_multinomial}). LOOIC $=-2\\,$ELPD (lower",
  "is better). $\\Delta$ELPD: difference in expected log pointwise predictive density from the best model on the IPD",
  sprintf("(%s; negative: worse than %s), with the SE of the paired differences. $\\hat k$: Pareto-smoothed", lab[best], lab[best]),
  "importance-sampling diagnostic; above $0.7$ the estimate for that patient or interval is unreliable. In the",
  "aggregate panels the SEs treat the intervals as independent; adjacent intervals of a curve are correlated,",
  "so they may understate the uncertainty. FP2: second-order fractional polynomial; M-spline: degree-3 M-spline.}",
  "\\label{tab:baseline-loo}",
  "\\begin{tabular}{lrrrcc}", "\\toprule",
  sprintf(" & \\multicolumn{3}{c}{LOOIC} & \\multicolumn{2}{c}{$\\Delta$ELPD (SE) vs %s}\\\\", lab[best]),
  "\\cmidrule(lr){2-4}\\cmidrule(lr){5-6}",
  sprintf("Study & %s & %s\\\\", paste(lab[mods], collapse = " & "), paste(lab[oth], collapse = " & ")),
  "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "paper/baseline_loo_table.tex")
cat("Saved paper/baseline_loo_table.tex\n")

## ---- the aggregate numbers quoted in Section 3.2 and Appendix I.3 -----------------------------------
fmt <- function(d) sprintf("%s (SE %s)", f1(d[1]), f1(d[2]))
cat(sprintf("\nQUOTED IN TEXT: aggregate criteria, Delta ELPD against %s\n", best))
for (e in names(loos_agd)) {
  L <- loos_agd[[e]]; by <- by_agd(e); pw <- sapply(L, function(l) l$pointwise[, "elpd_loo"])
  k <- sapply(L, function(l) l$diagnostics$pareto_k); bad <- apply(k, 1, max) > 0.7
  for (m in oth) cat(sprintf("  %-3s %-8s total %s | %s%s\n", e, lab[m], fmt(dsum(pw, m, seq_along(by))),
    paste(sapply(unique(by), function(s) sprintf("%s %s", s, fmt(dsum(pw, m, which(by == s))))), collapse = " | "),
    if (any(bad)) sprintf(" | without the intervals with k > 0.7: total %s, %s", fmt(dsum(pw, m, which(!bad))),
      paste(sapply(unique(by), function(s) sprintf("%s %s", s, fmt(dsum(pw, m, which(by == s & !bad))))), collapse = ", ")) else ""))
  rr <- if (e == "PFS") iP else iO
  cat(sprintf("  %-3s intervals with k > 0.7: %d (%s); per form: %s\n", e, sum(bad),
    if (any(bad)) paste(sprintf("%s arm %d, months %g-%g", by[bad], lt$arm[rr][bad], lt$u_start[rr][bad], lt$u_eval[rr][bad]), collapse = "; ") else "none",
    paste(sprintf("%s %d", lab[mods], colSums(k[, mods] > 0.7)), collapse = ", ")))
  pwl <- pw_lio[[e]]
  for (m in oth) cat(sprintf("  %-3s %-8s leave-interval-out: total %s | %s | change from the per-endpoint total %s\n", e, lab[m],
    fmt(dsum(pwl, m, seq_along(by))), paste(sapply(unique(by), function(s) sprintf("%s %s", s, fmt(dsum(pwl, m, which(by == s))))), collapse = " | "),
    f1(dsum(pwl, m, seq_along(by))[1] - dsum(pw, m, seq_along(by))[1])))
}

## ---- fitted S->P baseline hazard over time (reference study/treatment, mean covariates) ----------
j0 <- 2L                                              # McCarthy2012 (young IPD study), Pbo, x = 0
u  <- seq(1, 72, by = 1); nb <- 400
band <- function(mat) apply(mat, 2, quantile, c(.5, .025, .975))   # 3 x length(u)
si <- function(D) round(seq(1, D, length.out = min(nb, D)))

## Weibull: h0(u) = exp(c[j0,1]) u^{v[j0,1]-1}
sW <- si(D)
hW <- sapply(u, function(uu) exp(pm$c_base[sW, j0, 1]) * uu^(pm$v[sW, j0, 1] - 1)); bW <- band(hW)
## FP2: h0(u) = exp(c[j0,1] + a1 log u + a2 u)   (powers p = 0,1)
pf <- rstan::extract(readRDS(need["fp2"])); Df <- dim(pf$c_base)[1]; sF <- si(Df)
hF <- sapply(u, function(uu) exp(pf$c_base[sF, j0, 1] + pf$a_SP[sF, j0, 1]*log(uu) + pf$a_SP[sF, j0, 2]*uu)); bF <- band(hF)
## M-spline: h0(u) = exp(c[j0,1]) * (w . M(u)), same knots as the fit
tmax <- max(c(t1, grid)); ev <- t1[eventS == 1]; iknots <- as.numeric(quantile(ev, c(1/3, 2/3)))
Mu <- mspline_basis(u, iknots, c(0, tmax))
pmi <- rstan::extract(readRDS(need["mspline"])); Dm <- dim(pmi$c_base)[1]; sM <- si(Dm)
hM <- exp(pmi$c_base[sM, j0, 1]) * (pmi$w_SP[sM, ] %*% t(Mu)); bM <- band(hM)

dir.create("paper/figures", showWarnings = FALSE, recursive = TRUE)
png("paper/figures/fig_ndmm_baseline_forms.png", width = 820, height = 520, res = 130)
par(mar = c(4.2, 4.4, 0.8, 0.8))   # no in-figure title: described in the caption
cols <- c(Weibull = "#555555", FP2 = "#1b9e77", `M-spline` = "#d95f02")
ymax <- max(bW[3,], bF[3,], bM[3,]) * 1.02
plot(NA, xlim = c(0, 72), ylim = c(0, ymax), xlab = "Months since randomization",
     ylab = expression(paste("S", symbol("\256"), "P baseline hazard")))
for (b in list(list(bW, cols["Weibull"]), list(bF, cols["FP2"]), list(bM, cols["M-spline"]))) {
  bb <- b[[1]]; cc <- b[[2]]
  polygon(c(u, rev(u)), c(bb[2,], rev(bb[3,])), col = adjustcolor(cc, .15), border = NA)
  lines(u, bb[1,], col = cc, lwd = 2)
}
legend("topright", names(cols), col = cols, lwd = 2, bty = "n")
dev.off(); cat("\nSaved paper/figures/fig_ndmm_baseline_forms.png\n")
