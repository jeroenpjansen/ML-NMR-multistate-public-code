## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## Integration doubling-rule check for the NDMM example: fit at Ntilde=16,32,64 and compare
## across-resolution Rhat vs within-resolution Rhat (Phillippo et al. 2024). If across ~= within,
## the QMC integration error is negligible relative to MCMC error at the smaller Ntilde.
## Each fit uses the data and sampler settings of the main fit (R/fit_ndmm_main.R run as 32 3000 4):
## four chains of 3000 iterations (1500 warmup), dense metric, chains started at the main fit's
## posterior means with seeded jitter. Only the draws the check compares are saved.
## Usage: Rscript R/ndmm_doubling.R <Ntilde>   one fit, saved to data/ndmm/doubling_draws_<Ntilde>.rds
##                                             (run 16, 32 and 64 concurrently)
##        Rscript R/ndmm_doubling.R compare    the check on the three saved fits
suppressWarnings(suppressMessages({ library(rstan)
  trt_levels <- c("Pbo","Len","Thal"); source("R/prep_ipd.R"); source("R/prep_agd.R") }))
rstan_options(auto_write = TRUE)
mode <- commandArgs(TRUE)[1]
Nts <- c(16, 32, 64); draws_file <- function(nt) sprintf("data/ndmm/doubling_draws_%d.rds", nt)

if (mode != "compare") {
  Nt <- as.integer(mode)
  ipd <- readRDS("data/ndmm/ndmm_ipd_st.rds"); lt <- readRDS("data/ndmm/ndmm_agd_lt.rds")
  cov <- readRDS("data/ndmm/ndmm_agd_cov.rds"); meta <- readRDS("data/ndmm/ndmm_meta.rds")
  studies <- c("Attal2012","McCarthy2012","Palumbo2014","Jackson2019","Morgan2012")
  for (dn in c("ipd","lt","cov")) { d <- get(dn); if (is.character(d$study)) d$study <- match(d$study, studies); assign(dn, d) }
  mod <- stan_model("stan/mlnmr_multistate_ndmm.stan")
  ## The NDMM posterior is strongly correlated (treedepth-saturating, seed-fragile), so default random
  ## inits + diagonal metric do NOT converge (Rhat ~ 3-30). Robust recipe (verified): dense mass matrix
  ## + chains initialised at the converged main fit's posterior means (small jitter for Rhat validity).
  pm <- rstan::extract(readRDS("data/ndmm/fit_ndmm.rds"))
  J <- dim(pm$c_base)[2]; K <- ncol(pm$gamma_SP) + 1; Q <- dim(pm$beta1)[2]
  cbar <- apply(pm$c_base,c(2,3),mean); lvbar <- apply(pm$logv,c(2,3),mean)
  gSPb <- colMeans(pm$gamma_SP); gSPtb <- colMeans(pm$gamma_SPt); gPDb <- colMeans(pm$gamma_PD)
  b1b <- apply(pm$beta1,c(2,3),mean); b2b <- colMeans(pm$beta2SP)
  set.seed(20261027 + Nt)                                       # the jitter of the starting values
  initf <- function() list(c_base=cbar+matrix(rnorm(J*3,0,.05),J,3), logv=lvbar+matrix(rnorm(J*2,0,.05),J,2),
    gamma_SP=gSPb+rnorm(K-1,0,.05), gamma_SPt=gSPtb+rnorm(K-1,0,.05), gamma_PD=gPDb+rnorm(K-1,0,.05),
    beta1=b1b+matrix(rnorm(Q*3,0,.05),Q,3), beta2SP=b2b+rnorm(Q,0,.05))
  sd <- prep_full_standata(ipd, lt, cov, meta$cor13, Ntilde = Nt)
  f <- sampling(mod, data = sd, chains = 4, cores = 4, iter = 3000, warmup = 1500, refresh = 0, seed = 42,
           init = initf, control = list(metric = "dense_e", adapt_delta = 0.9, max_treedepth = 11))
  a <- as.array(f); pars <- grep("^(gamma_SP|gamma_SPt|gamma_PD|beta2SP)\\[", dimnames(a)$parameters, value = TRUE)
  rh <- max(rstan::summary(f)$summary[,"Rhat"], na.rm = TRUE); nd <- rstan::get_num_divergent(f)
  saveRDS(list(draws = a[, , pars, drop = FALSE], Ntilde = Nt, max_rhat = rh, n_div = nd,
               minutes = rstan::get_elapsed_time(f) / 60), draws_file(Nt))
  cat(sprintf("Ntilde=%d fitted: max Rhat=%.3f, divergences=%d; saved %s\n", Nt, rh, nd, draws_file(Nt)))
} else {
  d <- lapply(setNames(Nts, Nts), function(nt) readRDS(draws_file(nt)))
  pars <- dimnames(d[[1]]$draws)[[3]]
  wr <- function(a) sapply(pars, function(p) rstan::Rhat(a[, , p]))
  ar <- function(a, b) sapply(pars, function(p) rstan::Rhat(cbind(a[, , p], b[, , p])))
  w <- lapply(d, function(x) wr(x$draws))
  res <- data.frame(
    comparison  = c("16 vs 32", "32 vs 64"),
    max_within  = c(max(w[["16"]], w[["32"]]), max(w[["32"]], w[["64"]])),
    max_across  = c(max(ar(d[["16"]]$draws, d[["32"]]$draws)), max(ar(d[["32"]]$draws, d[["64"]]$draws))))
  res$inflation <- res$max_across - res$max_within
  ## largest move of a posterior median between resolutions, in posterior SDs of the finer fit. Rhat
  ## responds only weakly to a small shift between resolutions, so the moves are also given on the
  ## log-hazard-ratio scale and in Monte-Carlo SEs of the difference (posterior::mcse_median)
  shift <- function(a, b) max(sapply(pars, function(p) abs(median(a[, , p]) - median(b[, , p])) / sd(b[, , p])))
  moves <- function(a, b) do.call(rbind, lapply(pars, function(p) { x <- a[, , p]; y <- b[, , p]
    dm <- median(x) - median(y)
    data.frame(par = p, sd_units = abs(dm) / sd(y), log_scale = abs(dm),
               mcse_units = abs(dm) / sqrt(posterior::mcse_median(x)^2 + posterior::mcse_median(y)^2)) }))
  m3264 <- moves(d[["32"]]$draws, d[["64"]]$draws); top <- m3264[which.max(m3264$sd_units), ]
  saveRDS(list(res = res, within = w, pars = pars, fits = lapply(d, `[`, c("Ntilde", "max_rhat", "n_div", "minutes"))),
          "data/ndmm/doubling_check.rds")
  cat("\n=== DOUBLING-RULE CHECK (NDMM example) ===\n"); print(res, row.names = FALSE, digits = 4)
  cat("verdict: if max_across ~= max_within (inflation ~ 0), the smaller Ntilde is already adequate.\n")
  cat(sprintf("QUOTED IN TEXT (App C): within-resolution Rhat <= %.3f; |across - within| %.4f (16 vs 32), %.4f (32 vs 64)\n",
              max(unlist(w)), abs(res$inflation[1]), abs(res$inflation[2])))
  cat(sprintf("  largest median move %.3f SD (16 vs 32), %.3f SD (32 vs 64); max Rhat over all parameters %s; divergences %s\n",
              shift(d[["16"]]$draws, d[["32"]]$draws), shift(d[["32"]]$draws, d[["64"]]$draws),
              paste(sprintf("%.3f", sapply(d, `[[`, "max_rhat")), collapse = " / "),
              paste(sapply(d, `[[`, "n_div"), collapse = " / ")))
  cat(sprintf("  32 vs 64: largest move %.3f SD for %s (%.1f Monte-Carlo SEs of the difference); largest on the log scale %.4f\n",
              top$sd_units, top$par, top$mcse_units, max(m3264$log_scale)))
}
