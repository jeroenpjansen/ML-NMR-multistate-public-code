## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## build_param_tables.R -- write the parameter tables of the illustrative example as LaTeX, so that no
## posterior summary in the manuscript is transcribed by hand. Each table reports the posterior MEDIAN
## and the 2.5%/97.5% quantiles, the convention used throughout (summary_tables.tex likewise).
##   paper/recovery_table.tex  <- data/ndmm/fit_ndmm.rds          (tab:recovery, main text)
##   paper/fp2_table.tex       <- data/ndmm/fit_ndmm_fp2.rds      (tab:fp2-params, Appendix I.1)
##   paper/mspline_table.tex   <- data/ndmm/fit_ndmm_mspline.rds  (tab:mspline-params, Appendix I.2)
## Usage: Rscript R/build_param_tables.R
suppressMessages(library(rstan))
studies <- c("Attal2012", "McCarthy2012", "Palumbo2014", "Jackson2019", "Morgan2012")
cov_lab <- c("age", "ISS-III", "ASCT response")

## "$-1.31\,[-1.75,-0.92]$": median [2.5%, 97.5%], explicit sign when signed = TRUE
fmt <- function(q, signed = TRUE) {
  f <- function(x) { s <- sprintf("%.2f", x)
    if (s %in% c("0.00", "-0.00")) return("0.00")          # a rounded zero carries no sign
    if (signed && x > 0) paste0("+", s) else s }
  sprintf("$%s\\,[%s,%s]$", f(q[2]), f(q[1]), f(q[3]))
}
qs <- function(draws) quantile(draws, c(.025, .5, .975), names = FALSE)

recovery_table <- function(fit) {
  p <- rstan::extract(fit)
  row <- function(lab, cells) paste0("\\quad ", lab, " & ", paste(cells, collapse = " & "), "\\\\")
  hdr <- function(txt) paste0("\\multicolumn{4}{l}{\\textit{", txt, "}}\\\\")
  out <- c(
    "\\begin{table}[htbp]\\centering\\footnotesize\\setlength{\\tabcolsep}{4.5pt}",
    "\\caption{Estimated model parameters, by transition (posterior median [95\\% CrI]).",
    "Treatment effects are versus placebo: $\\gamma^{SP}_k,\\gamma^{PD}_k$ are the log-hazard-ratios (scale) and $\\gamma^{SPt}_k$ the",
    "stable$\\to$progression time-variation; progression$\\to$death has a constant effect and",
    "stable$\\to$death none. $\\bet_1$ are prognostic effects; $\\bet_2$ effect modifiers on the treatment",
    "effect, shared across the active treatments. A dash denotes a parameter not in the model.",
    "Time in months; age centered at 60 years, per 10 years. $c^r_j$ and $\\gamma^{SP}_k$ are the log baseline",
    "hazard and log-hazard ratio at $u=1$ month and $\\xv=\\bm 0$.}",
    "\\label{tab:recovery}", "\\begin{tabular}{lccc}", "\\toprule",
    "Parameter & $S\\!\\to\\!P$ & $S\\!\\to\\!D$ & $P\\!\\to\\!D$\\\\", "\\midrule")
  for (k in 1:2) {
    out <- c(out, hdr(sprintf("Treatment effect, %s vs placebo", c("lenalidomide", "thalidomide")[k])),
      row("$\\gamma^r_k$ (scale)     ", c(fmt(qs(p$gamma_SP[, k])), "---", fmt(qs(p$gamma_PD[, k])))),
      row("$\\gamma^{SPt}_k$ (time-var.)", c(fmt(qs(p$gamma_SPt[, k])), "---", "---")))
  }
  out <- c(out, hdr("Effect modifiers on the treatment effect ($\\bet_2$; shared across active treatments)"))
  for (q in 1:3) out <- c(out, row(sprintf("$\\beta^{SP}_{2}$, %s", cov_lab[q]),
                                   c(fmt(qs(p$beta2SP[, q])), "---", "---")))
  out <- c(out, hdr("Prognostic effects ($\\bet_1$)"))
  for (q in 1:3) out <- c(out, row(sprintf("$\\beta^r_{1}$, %s", cov_lab[q]),
                                   sapply(1:3, function(r) fmt(qs(p$beta1[, q, r])))))
  out <- c(out, hdr("Study baseline log-intercepts $c^r_j$"))
  for (j in 1:5) out <- c(out, row(sprintf("%-14s", studies[j]),
                                   sapply(1:3, function(r) fmt(qs(p$c_base[, j, r])))))
  out <- c(out, hdr("Study baseline Weibull shapes $v^r_j$ ($P\\!\\to\\!D$ fixed at 1)"))
  for (j in 1:5) out <- c(out, row(sprintf("%-14s", studies[j]),
                                   c(sapply(1:2, function(r) fmt(qs(p$v[, j, r]), signed = FALSE)), "$1$")))
  c(out, "\\bottomrule", "\\end{tabular}", "\\end{table}")
}

## alternative S->P baselines (Appendix I): "$-1.43\ (-1.81,-1.04)$", median (2.5%, 97.5%)
fmt_v <- function(q, d = 2) {
  f <- function(x) { s <- sprintf(paste0("%.", d, "f"), x); if (grepl("^-0\\.0*$", s)) sub("^-", "", s) else s }
  sprintf("$%s\\ (%s,%s)$", f(q[2]), f(q[1]), f(q[3]))
}
variant_table <- function(fit, model) {
  p <- rstan::extract(fit); trt <- c("Len", "Thal")
  blk <- function(lab, labs, cells) c(sprintf("\\multirow{%d}{*}{%s} & %s & %s\\\\", length(labs), lab, labs[1], cells[1]),
    if (length(labs) > 1) sprintf("                                                       & %s & %s\\\\", labs[-1], cells[-1]))
  out <- c("\\begin{table}[htbp]\\centering\\footnotesize",
    if (model == "fp2") c(
      "\\caption{Posterior estimates (median, 95\\% CrI) under the second-order fractional-polynomial S$\\to$P",
      "baseline (study~2 shown). $\\gamma^{SP}_k,\\gamma^{SPt}_k$: intercept and log-time components of the",
      "S$\\to$P log-HR, $\\mathrm{HR}^{SP}_k(u)=\\exp(\\gamma^{SP}_k+\\xv^{\\!\\top}\\bet^{SP}_2)u^{\\gamma^{SPt}_k}$;",
      "$\\gamma^{PD}_k$: P$\\to$D log-HR; $\\bet^{SP}_2$: S$\\to$P effect modifiers; $a_1,a_2$: FP2 baseline coefficients on $\\log u$ and",
      "$u$.}", "\\label{tab:fp2-params}")
    else c("\\caption{Posterior estimates (median, 95\\% CrI) under the degree-3 M-spline S$\\to$P baseline.}",
           "\\label{tab:mspline-params}"),
    "\\begin{tabular}{llc}", "\\toprule", "Parameter & & Estimate (95\\% CrI)\\\\", "\\midrule",
    blk("S$\\to$P log-HR $\\gamma^{SP}_k$", trt, sapply(1:2, function(k) fmt_v(qs(p$gamma_SP[, k])))),
    blk("S$\\to$P time-varying $\\gamma^{SPt}_k$", trt, sapply(1:2, function(k) fmt_v(qs(p$gamma_SPt[, k])))),
    blk("P$\\to$D log-HR $\\gamma^{PD}_k$", trt, sapply(1:2, function(k) fmt_v(qs(p$gamma_PD[, k])))),
    blk("S$\\to$P effect modifiers $\\bet^{SP}_2$", cov_lab, sapply(1:3, function(q) fmt_v(qs(p$beta2SP[, q])))),
    if (model == "fp2") blk("FP2 baseline shape (study~2)", c("$a_1$ ($\\log u$)", "$a_2$ ($u$)"),
                            c(fmt_v(qs(p$a_SP[, 2, 1])), fmt_v(qs(p$a_SP[, 2, 2]), d = 3)))
    else blk("M-spline weights $w_l$", sprintf("$w_%d$", seq_len(ncol(p$w_SP))),
             sapply(seq_len(ncol(p$w_SP)), function(l) fmt_v(qs(p$w_SP[, l])))),
    "\\bottomrule", "\\end{tabular}", "\\end{table}")
  out
}

writeLines(recovery_table(readRDS("data/ndmm/fit_ndmm.rds")), "paper/recovery_table.tex")
cat("wrote paper/recovery_table.tex\n")
for (m in c("fp2", "mspline")) {
  f <- sprintf("data/ndmm/fit_ndmm_%s.rds", m); if (!file.exists(f)) next
  writeLines(variant_table(readRDS(f), m), sprintf("paper/%s_table.tex", m))
  cat(sprintf("wrote paper/%s_table.tex\n", m))
}
