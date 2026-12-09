## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## fit_ndmm_baselines.R — fit an alternative S->P baseline-hazard form for the NDMM illustrative
## example (2nd-order fractional polynomial or M-spline), keeping S->D (Weibull) and P->D
## (exponential) as in the main model and a time-varying S->P treatment effect throughout. The IPD
## S->P cumulative hazard is evaluated by Gauss-Legendre quadrature; the M-spline basis is precomputed
## here (both in base R, R/base_numerics.R). Saves the fit and the IPD log-likelihood for a LOO comparison against the main
## Weibull fit (see compare_ndmm_baselines.R).
## Usage:  Rscript R/fit_ndmm_baselines.R <fp2|mspline> [Ntilde] [n_q] [iter] [chains]
suppressWarnings(suppressMessages({ library(rstan); source("R/base_numerics.R")
  trt_levels <- c("Pbo","Len","Thal"); source("R/prep_ipd.R"); source("R/prep_agd.R") }))
rstan_options(auto_write = TRUE)

args   <- commandArgs(trailingOnly = TRUE)
which  <- if (length(args) >= 1) args[1] else "fp2"
Ntilde <- if (length(args) >= 2) as.integer(args[2]) else 32L
n_q    <- if (length(args) >= 3) as.integer(args[3]) else 15L
iter   <- if (length(args) >= 4) as.integer(args[4]) else 1500L
chains <- if (length(args) >= 5) as.integer(args[5]) else 2L
stopifnot(which %in% c("fp2","mspline"))

## ---- data ------------------------------------------------------------------------------------
ipd <- readRDS("data/ndmm/ndmm_ipd_st.rds"); lt <- readRDS("data/ndmm/ndmm_agd_lt.rds")
cov <- readRDS("data/ndmm/ndmm_agd_cov.rds"); meta <- readRDS("data/ndmm/ndmm_meta.rds")
studies <- c("Attal2012","McCarthy2012","Palumbo2014","Jackson2019","Morgan2012")
for (dn in c("ipd","lt","cov")) { d <- get(dn); if (is.character(d$study)) d$study <- match(d$study, studies); assign(dn, d) }
sd <- prep_full_standata(ipd, lt, cov, meta$cor13, Ntilde = Ntilde)   # base IPD + AgD standata

## ---- Gauss-Legendre quadrature nodes/weights on (0, t1_i) for each IPD patient ----------------
gl <- gauss_legendre(n_q)                    # nodes/weights on [-1,1]
t1 <- sd$t1; N <- sd$N
qu <- matrix(0, N, n_q); qw <- matrix(0, N, n_q)
for (i in seq_len(N)) { half <- t1[i]/2; qu[i,] <- half*(gl$nodes + 1); qw[i,] <- gl$weights*half }
sd$n_q <- n_q; sd$qu <- qu; sd$qw <- qw

## grid interval midpoints used by the AgD occupancy recursion (m = 2..n_grid); mid[1] unused
grid <- sd$grid; n_grid <- sd$n_grid
mid <- numeric(n_grid); mid[1] <- grid[1]
for (m in 2:n_grid) mid[m] <- (grid[m] + grid[m-1])/2

if (which == "fp2") {
  sd$p1 <- 0; sd$p2 <- 1                                             # Box-Tidwell FP2: log(u) and u
  model <- "stan/mlnmr_multistate_ndmm_fp2.stan"
  pars_shape <- c("a_SP")
} else {
  ## M-spline basis (degree 3), boundary [0, tmax], internal knots at S->P event-time quantiles
  tmax <- max(c(t1, grid))
  ev   <- t1[sd$eventS == 1]
  iknots <- as.numeric(quantile(ev, c(1/3, 2/3)))
  msp <- function(x) mspline_basis(pmax(x, 1e-8), iknots, c(0, tmax))
  L  <- ncol(msp(1))
  Mq  <- array(0, c(N, n_q, L)); for (i in seq_len(N)) Mq[i,,] <- msp(qu[i,])
  Mt1 <- msp(t1)
  Mmid <- msp(mid)
  sd$L <- L; sd$Mq <- Mq; sd$Mt1 <- Mt1; sd$Mmid <- Mmid
  model <- "stan/mlnmr_multistate_ndmm_mspline.stan"
  pars_shape <- c("w_SP")
  cat(sprintf("M-spline: L=%d basis, internal knots at %s, tmax=%.0f\n",
              L, paste(round(iknots,1), collapse=","), tmax))
}

## Robust convergence for the correlated NDMM posterior (verified on the Weibull fit): dense mass
## matrix + chains initialised near the main Weibull fit's posterior means for the SHARED parameters,
## with sensible values for the new S->P shape parameters (a_SP for FP2, w_SP for M-spline).
J <- sd$J; K <- sd$K; Q <- sd$Q
prevfile <- sprintf("data/ndmm/fit_ndmm_%s_prev.rds", which)
if (file.exists(prevfile)) {
  ## warm-start EVERY parameter at the previous converged baseline fit's posterior means (incl. the
  ## S->P shape a_SP/w_SP), which avoids the treedepth-saturating warmup seen from a rough shape guess.
  pm <- rstan::extract(readRDS(prevfile))
  cbar <- apply(pm$c_base,c(2,3),mean); lv2 <- colMeans(pm$logv_SD)
  gSPb <- colMeans(pm$gamma_SP); gSPtb <- colMeans(pm$gamma_SPt); gPDb <- colMeans(pm$gamma_PD)
  b1b  <- apply(pm$beta1,c(2,3),mean); b2b <- colMeans(pm$beta2SP)
  sharedInit <- function() list(c_base=cbar+matrix(rnorm(J*3,0,.04),J,3), logv_SD=lv2+rnorm(J,0,.04),
    gamma_SP=gSPb+rnorm(K-1,0,.04), gamma_SPt=gSPtb+rnorm(K-1,0,.04), gamma_PD=gPDb+rnorm(K-1,0,.04),
    beta1=b1b+matrix(rnorm(Q*3,0,.04),Q,3), beta2SP=b2b+rnorm(Q,0,.04))
  if (which == "fp2") { aSPb <- apply(pm$a_SP,c(2,3),mean)
    initf <- function() c(sharedInit(), list(a_SP=aSPb+matrix(rnorm(J*2,0,.04),J,2)))
  } else { wSPb <- colMeans(pm$w_SP)
    initf <- function(){ w<-pmax(wSPb+rnorm(length(wSPb),0,.02),1e-4); c(sharedInit(), list(w_SP=w/sum(w))) }
  }
  cat(sprintf("warm-start from %s\n", prevfile))
} else {
  ## fallback: shared params from the main Weibull fit + a rough shape init
  pm <- rstan::extract(readRDS("data/ndmm/fit_ndmm.rds"))
  cbar <- apply(pm$c_base,c(2,3),mean); lv2 <- apply(pm$logv,c(2,3),mean)[,2]
  vSP1 <- apply(pm$v,c(2,3),mean)[,1]
  gSPb <- colMeans(pm$gamma_SP); gSPtb <- colMeans(pm$gamma_SPt); gPDb <- colMeans(pm$gamma_PD)
  b1b  <- apply(pm$beta1,c(2,3),mean); b2b <- colMeans(pm$beta2SP)
  sharedInit <- function() list(c_base=cbar+matrix(rnorm(J*3,0,.05),J,3), logv_SD=lv2+rnorm(J,0,.05),
    gamma_SP=gSPb+rnorm(K-1,0,.05), gamma_SPt=gSPtb+rnorm(K-1,0,.05), gamma_PD=gPDb+rnorm(K-1,0,.05),
    beta1=b1b+matrix(rnorm(Q*3,0,.05),Q,3), beta2SP=b2b+rnorm(Q,0,.05))
  if (which == "fp2") initf <- function() c(sharedInit(), list(a_SP=cbind(vSP1-1, rep(0,J))+matrix(rnorm(J*2,0,.05),J,2)))
  else { L <- sd$L; initf <- function() c(sharedInit(), list(w_SP=rep(1/L,L))) }
}
cat(sprintf("Fitting NDMM %s: Ntilde=%d n_q=%d iter=%d chains=%d\n", which, Ntilde, n_q, iter, chains))
mod <- stan_model(model)
set.seed(42)   # reproducible jittered inits
fit <- sampling(mod, data = sd, chains = chains, cores = chains, iter = iter, warmup = iter %/% 2,
                refresh = 0, seed = 42,
                init = initf, control = list(metric = "dense_e", adapt_delta = 0.9, max_treedepth = 11),
                pars = c("c_base", pars_shape, "logv_SD", "gamma_SP", "gamma_SPt", "gamma_PD",
                         "beta1", "beta2SP", "log_lik_ipd"))
rh <- max(rstan::summary(fit)$summary[, "Rhat"], na.rm = TRUE)
nd <- rstan::get_num_divergent(fit)
cat(sprintf("DONE %s: max Rhat=%.3f, divergences=%d\n", which, rh, nd))

## IPD log-likelihood matrix (draws x N) for LOO
ll <- rstan::extract(fit, "log_lik_ipd")$log_lik_ipd
saveRDS(ll, sprintf("data/ndmm/loglik_ndmm_%s.rds", which))
## the fit itself is saved without the pointwise log-likelihood (kept above), which would push it past 100 MB
source("R/stanfit_drop_pars.R")
saveRDS(drop_pars(fit, "log_lik_ipd"), sprintf("data/ndmm/fit_ndmm_%s.rds", which))
cat(sprintf("saved fit_ndmm_%s.rds and loglik_ndmm_%s.rds\n", which, which))
