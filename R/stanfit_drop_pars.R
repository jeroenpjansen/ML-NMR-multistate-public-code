## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## stanfit_drop_pars.R -- drop parameters (here the per-patient log-likelihood) from a saved stanfit, so the
## variant fits stay small enough for git. The pointwise log-likelihood is kept in its own file
## (data/ndmm/loglik_ndmm_<model>.rds), which is what the LOO comparison reads; every other draw, the sampler
## diagnostics, run times and the permutation used by rstan::extract are left untouched.
## Run as a script to slim the two variant fits in place:  Rscript R/stanfit_drop_pars.R
suppressWarnings(suppressMessages(library(rstan)))

drop_pars <- function(fit, drop) {
  keep <- !sub("\\[.*", "", fit@sim$fnames_oi) %in% drop
  fit@sim$samples <- lapply(fit@sim$samples, function(ch) {
    a <- attributes(ch); s <- ch[keep]
    for (nm in setdiff(names(a), "names")) attr(s, nm) <- a[[nm]]
    ## mean_pars follows the flattened model parameters (lp__ excluded); drop the same entries there
    mp  <- setdiff(fit@model_pars, "lp__")
    len <- sapply(fit@par_dims[mp], function(d) if (length(d)) prod(d) else 1)
    attr(s, "mean_pars") <- attr(s, "mean_pars")[!rep(mp, len) %in% drop]
    s
  })
  fit@sim$fnames_oi   <- fit@sim$fnames_oi[keep]
  fit@sim$n_flatnames <- sum(keep)
  fit@sim$dims_oi     <- fit@sim$dims_oi[!names(fit@sim$dims_oi) %in% drop]
  fit@sim$pars_oi     <- setdiff(fit@sim$pars_oi, drop)
  fit@par_dims        <- fit@par_dims[!names(fit@par_dims) %in% drop]
  fit@model_pars      <- setdiff(fit@model_pars, drop)
  fit@inits           <- lapply(fit@inits, function(i) i[!names(i) %in% drop])
  if (exists("summary", envir = fit@.MISC, inherits = FALSE)) rm("summary", envir = fit@.MISC)  # stale cache
  fit
}

if (sys.nframe() == 0) {
  for (m in c("fp2", "mspline")) {
    f <- sprintf("data/ndmm/fit_ndmm_%s.rds", m); fit <- readRDS(f)
    if (!"log_lik_ipd" %in% fit@model_pars) { cat(f, "already slim\n"); next }
    saveRDS(drop_pars(fit, "log_lik_ipd"), f)
    cat(sprintf("slimmed %s: %.1f MB\n", f, file.size(f) / 2^20))
  }
}
