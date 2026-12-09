## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## fit_ndmm_main.R — re-fit the main (Weibull S->P) NDMM headline model with the current AgD
## life-table (grouped-survival: monthly bins, each with its own interval-start risk set). The
## multistate posterior is strongly correlated, so we use a dense mass matrix and warm-start the
## chains at the previous fit's posterior means (small jitter). Saves data/ndmm/fit_ndmm.rds.
## Usage: Rscript R/fit_ndmm_main.R [Ntilde] [iter] [chains]
suppressWarnings(suppressMessages({ library(rstan)
  trt_levels <- c("Pbo","Len","Thal"); source("R/prep_ipd.R"); source("R/prep_agd.R") }))
rstan_options(auto_write = TRUE)
args   <- commandArgs(trailingOnly = TRUE)
Ntilde <- if (length(args) >= 1) as.integer(args[1]) else 32L
iter   <- if (length(args) >= 2) as.integer(args[2]) else 1500L
chains <- if (length(args) >= 3) as.integer(args[3]) else 2L

ipd <- readRDS("data/ndmm/ndmm_ipd_st.rds"); lt <- readRDS("data/ndmm/ndmm_agd_lt.rds")
cov <- readRDS("data/ndmm/ndmm_agd_cov.rds"); meta <- readRDS("data/ndmm/ndmm_meta.rds")
studies <- c("Attal2012","McCarthy2012","Palumbo2014","Jackson2019","Morgan2012")
for (dn in c("ipd","lt","cov")) { d <- get(dn); if (is.character(d$study)) d$study <- match(d$study, studies); assign(dn, d) }
mod <- stan_model("stan/mlnmr_multistate_ndmm.stan")

## warm-start inits from the previous fit's posterior means (backup taken before this re-run)
pm <- rstan::extract(readRDS("data/ndmm/fit_ndmm_prev.rds"))
J <- dim(pm$c_base)[2]; K <- ncol(pm$gamma_SP) + 1; Q <- dim(pm$beta1)[2]
cbar <- apply(pm$c_base,c(2,3),mean); lvbar <- apply(pm$logv,c(2,3),mean)
gSPb <- colMeans(pm$gamma_SP); gSPtb <- colMeans(pm$gamma_SPt); gPDb <- colMeans(pm$gamma_PD)
b1b <- apply(pm$beta1,c(2,3),mean); b2b <- colMeans(pm$beta2SP)
initf <- function() list(c_base=cbar+matrix(rnorm(J*3,0,.05),J,3), logv=lvbar+matrix(rnorm(J*2,0,.05),J,2),
  gamma_SP=gSPb+rnorm(K-1,0,.05), gamma_SPt=gSPtb+rnorm(K-1,0,.05), gamma_PD=gPDb+rnorm(K-1,0,.05),
  beta1=b1b+matrix(rnorm(Q*3,0,.05),Q,3), beta2SP=b2b+rnorm(Q,0,.05))

cat(sprintf("Fitting main Weibull: Ntilde=%d iter=%d chains=%d\n", Ntilde, iter, chains))
sd <- prep_full_standata(ipd, lt, cov, meta$cor13, Ntilde = Ntilde)
set.seed(42)   # reproducible jittered inits
fit <- sampling(mod, data = sd, chains = chains, cores = chains, iter = iter, warmup = iter %/% 2,
  refresh = 0, seed = 42, init = initf,
  control = list(metric = "dense_e", adapt_delta = 0.9, max_treedepth = 11))
rh <- max(rstan::summary(fit)$summary[,"Rhat"], na.rm = TRUE); nd <- rstan::get_num_divergent(fit)
cat(sprintf("DONE main Weibull: Ntilde=%d max Rhat=%.3f divergences=%d\n", Ntilde, rh, nd))
saveRDS(fit, "data/ndmm/fit_ndmm.rds")
cat("saved data/ndmm/fit_ndmm.rds\n")
