## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## ndmm_diagnostics.R -- MCMC adequacy and prior sensitivity for the illustrative example, so that the
## manuscript's convergence and precision claims are generated rather than transcribed.
##   paper/mcmc_diagnostics.tex          sampler settings, run time, ESS, R-hat, MCSE by parameter group
##   paper/figures/fig_ndmm_prior_post.png  prior vs posterior densities for representative parameters
##   data/ndmm/prior_contraction.rds      1 - var(posterior)/var(prior), per parameter
## Diagnostics are rank-normalized R-hat and bulk/tail ESS (Vehtari et al. 2021, package posterior).
## Usage: Rscript R/ndmm_diagnostics.R
suppressMessages({ library(rstan); library(posterior) })
fits <- c(Weibull = "data/ndmm/fit_ndmm.rds", FP2 = "data/ndmm/fit_ndmm_fp2.rds",
          `M-spline` = "data/ndmm/fit_ndmm_mspline.rds")
fits <- fits[file.exists(fits)]

## parameter groups as reported in the tables; regexes on the stanfit names
groups <- list(`Treatment effects ($\\gamma$)`       = "^(gamma_SP|gamma_SPt|gamma_PD)\\[",
               `Effect modifiers ($\\bet_2$)`        = "^beta2SP\\[",
               `Prognostic effects ($\\bet_1$)`      = "^beta1\\[",
               `Baseline intercepts ($c^r_j$)`      = "^c_base\\[",
               `Baseline shape parameters`          = "^(logv|logv_SD|a_SP|w_SP)\\[")

diag_one <- function(f) {
  fit <- readRDS(f); dr <- as_draws_array(fit)
  sm  <- summarise_draws(dr, median, sd, rhat, ess_bulk, ess_tail,
                         function(x) mcse_quantile(x, 0.5))   # column: mcse_q50
  et  <- get_elapsed_time(fit)
  list(sm = sm, chains = fit@sim$chains, draws = nrow(as_draws_df(dr)),
       div = get_num_divergent(fit), warm = range(et[, "warmup"]) / 60, samp = range(et[, "sample"]) / 60)
}
D <- lapply(fits, diag_one)

cell <- function(d, rx, what) {
  s <- d$sm[grepl(rx, d$sm$variable), ]; if (!nrow(s)) return("---")
  switch(what, ess  = sprintf("%.0f / %.0f", min(s$ess_bulk), min(s$ess_tail)),
               rhat = sprintf("%.3f", max(s$rhat)),
               mcse = sprintf("%.3f", max(s$mcse_q50 / s$sd)))
}
nc <- length(D); al <- paste0("l", strrep("c", nc))
rng <- function(r) { a <- sprintf("%.1f", r); if (a[1] == a[2]) a[1] else paste(a, collapse = "--") }  # minutes
rt <- function(m, r) rng(r)
## the fits were run one at a time on a laptop with an 18-core Apple M5 Pro processor (R 4.6.1, rstan 2.32.7)
L <- c("\\begin{table}[htbp]\\centering\\footnotesize",
  "\\caption{MCMC diagnostics for the illustrative example, by S$\\to$P baseline form (FP2: second-order",
  "fractional polynomial). ESS: minimum bulk / tail",
  "effective sample size over the parameters in the group; $\\hat R$: maximum rank-normalized split-$\\hat R$;",
  "MCSE/SD: maximum Monte Carlo standard error of the posterior median relative to the posterior SD. Run",
  "times are per chain and exclude model compilation; the chains ran in parallel on a laptop (Apple M5 Pro).}",
  "\\label{tab:mcmc-diag}", sprintf("\\begin{tabular}{%s}", al), "\\toprule",
  paste0(" & ", paste(names(D), collapse = " & "), "\\\\"), "\\midrule",
  paste0("Chains $\\times$ post-warmup draws & ", paste(sapply(D, function(d) sprintf("%d $\\times$ %d", d$chains, d$draws / d$chains)), collapse = " & "), "\\\\"),
  paste0("Divergent transitions & ", paste(sapply(D, `[[`, "div"), collapse = " & "), "\\\\"),
  paste0("Warmup per chain (min) & ", paste(sapply(names(D), function(m) rt(m, D[[m]]$warm)), collapse = " & "), "\\\\"),
  paste0("Sampling per chain (min) & ", paste(sapply(names(D), function(m) rt(m, D[[m]]$samp)), collapse = " & "), "\\\\"))
for (g in names(groups)) {
  L <- c(L, "\\midrule", sprintf("\\multicolumn{%d}{l}{\\textit{%s}}\\\\", nc + 1, g))
  for (w in c("ess", "rhat", "mcse"))
    L <- c(L, paste0("\\quad ", c(ess = "ESS bulk / tail", rhat = "$\\hat R$", mcse = "MCSE/SD")[w], " & ",
                     paste(sapply(D, cell, rx = groups[[g]], what = w), collapse = " & "), "\\\\"))
}
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "paper/mcmc_diagnostics.tex")
cat("wrote paper/mcmc_diagnostics.tex for:", paste(names(D), collapse = ", "), "\n")

## where any divergent transitions sit (Appendix app:mcmc): chain, draw, and the parameters in their outer 1% there
for (m in names(fits)) { fit <- readRDS(fits[m]); sp <- get_sampler_params(fit, inc_warmup = FALSE)
  ar <- as.array(fit); pn <- grep("^(lp__|log_lik)", dimnames(ar)[[3]], value = TRUE, invert = TRUE)
  for (ch in seq_along(sp)) for (it in which(sp[[ch]][, "divergent__"] == 1)) {
    q <- sapply(pn, function(p) mean(ar[, , p] <= ar[it, ch, p]))
    cat(sprintf("%s divergent transition: chain %d, draw %d; parameters in the outer 1%%: %s\n", m, ch, it,
                paste(names(q)[q < .01 | q > .99], collapse = ", "))) } }

## ---- prior vs posterior (main Weibull model) ------------------------------------------------------
## priors exactly as in stan/mlnmr_multistate_ndmm.stan (normal(mean, sd))
prior <- list(c_base = c(-3, 2), logv = c(0, 0.5), gamma_SP = c(0, 2), gamma_SPt = c(0, 1),
              gamma_PD = c(0, 2), beta1 = c(0, 2), beta2SP = c(0, 2))
sm <- D$Weibull$sm
sm$family <- sub("\\[.*", "", sm$variable)
sm <- sm[sm$family %in% names(prior), ]
sm$contraction <- 1 - sm$sd^2 / sapply(sm$family, function(f) prior[[f]][2]^2)
saveRDS(sm[, c("variable", "family", "median", "sd", "contraction")], "data/ndmm/prior_contraction.rds")
cat("prior-to-posterior contraction, by parameter family (min / median):\n")
for (f in names(prior)) { x <- sm$contraction[sm$family == f]
  cat(sprintf("  %-10s %.3f / %.3f\n", f, min(x), median(x))) }

pd <- rstan::extract(readRDS(fits["Weibull"]))
show <- list(list("c_base", c(1, 1), "c^{SP}~(Attal2012)"), list("c_base", c(4, 2), "c^{SD}~(Jackson2019)"),
             list("c_base", c(5, 3), "c^{PD}~(Morgan2012)"), list("gamma_SP", 2, "gamma[Thal]^{SP}"),
             list("gamma_SPt", 1, "gamma[Len]^{SPt}"), list("beta2SP", 2, "beta[2]^{SP}~(\"ISS-III\")"),
             list("beta1", c(2, 2), "beta[1]^{SD}~(\"ISS-III\")"), list("logv", c(4, 2), "log~v^{SD}~(Jackson2019)"))
png("paper/figures/fig_ndmm_prior_post.png", width = 1400, height = 700, res = 130)
par(mfrow = c(2, 4), mar = c(4, 3.2, 2.4, 0.8))
for (s in show) {
  arr <- pd[[s[[1]]]]; idx <- s[[2]]
  x <- if (length(idx) == 1) arr[, idx] else arr[, idx[1], idx[2]]
  pr <- prior[[s[[1]]]]; dn <- density(x)
  xl <- range(c(dn$x, pr[1] + c(-3, 3) * pr[2]))
  plot(NA, xlim = xl, ylim = c(0, max(dn$y)), xlab = "", ylab = "", main = parse(text = s[[3]]), cex.main = 1)
  curve(dnorm(x, pr[1], pr[2]), from = xl[1], to = xl[2], add = TRUE, lty = 2, col = "grey40", lwd = 1.5)
  lines(dn, lwd = 2, col = "#1b6ca8")
  c1 <- sm$contraction[sm$variable == sprintf("%s[%s]", s[[1]], paste(idx, collapse = ","))]
  mtext(sprintf("contraction %.2f", c1), side = 1, line = 2.3, cex = 0.72)
}
dev.off(); cat("wrote paper/figures/fig_ndmm_prior_post.png\n")
