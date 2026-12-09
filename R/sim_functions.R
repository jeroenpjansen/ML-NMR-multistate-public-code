## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## sim_functions.R — data generation + one-replicate driver for the simulation study.
## Reuses the DGM (R/dgm.R) and the Stan data prep (R/prep_agd.R -> prep_ipd.R).
suppressWarnings(suppressMessages({
  library(survival); source("R/dgm.R"); source("R/prep_ipd.R"); source("R/prep_agd.R")   # + randtoolbox
}))

## KM-based life-table (same construction as generate-synthetic-network.R, Jansen App A)
km_stepfun <- function(time, event) {
  sf <- survival::survfit(survival::Surv(time, event) ~ 1)
  stepfun(sf$time, c(1, sf$surv))
}
## Grouped-survival (life-table) reduction: one conditional-survival count per interval, each with
## its OWN interval-start risk set n(u_m). Consecutive intervals are disjoint, so the binomial terms
## are a proper likelihood factorization rather than a composite of nested points sharing a denominator.
## interval = 1 -> monthly bins.
build_lifetable <- function(arm_df, interval = 1, min_atrisk = 10) {
  breaks <- seq(0, ceiling(max(arm_df$pfs_time, arm_df$os_time)), by = interval)
  km_pfs <- km_stepfun(arm_df$pfs_time, arm_df$pfs_event)
  km_os  <- km_stepfun(arm_df$os_time,  arm_df$os_event)
  rows <- list(); z <- 0
  for (m in seq_len(length(breaks) - 1)) {
    u_m <- breaks[m]; u_next <- breaks[m + 1]
    for (endpoint in c("PFS","OS")) {
      tt <- if (endpoint == "PFS") arm_df$pfs_time else arm_df$os_time
      km <- if (endpoint == "PFS") km_pfs else km_os
      n_c <- sum(tt >= u_m); S_um <- km(u_m)          # fresh at-risk count at this interval's start
      if (n_c < min_atrisk || S_um <= 1e-8) next
      r_c <- round(n_c * min(max(km(u_next) / S_um, 0), 1)); z <- z + 1
      rows[[z]] <- data.frame(study = arm_df$study[1], arm = arm_df$arm[1], trt = arm_df$trt[1],
        endpoint = endpoint, interval_id = m, u_start = u_m, u_eval = u_next, dt = u_next - u_m,
        n_c = n_c, r_c = r_c)
    }
  }
  do.call(rbind, rows)
}

## Base network definition (scenario can override n_arm and covariate imbalance)
base_network <- function() data.frame(
  study = 1:6, arm1 = c("A","A","B","A","C","A"), arm2 = c("B","C","C","D","D","B"),
  data = c("IPD","IPD","AgD","AgD","AgD","AgD"),
  horizon = c(30,36,30,24,36,30),
  mean_x1 = c(0,0.3,-0.2,0.5,0.1,-0.4), prob_x2 = c(.4,.6,.3,.7,.5,.2),
  mean_x3 = c(0,0.5,-0.3,0.2,0,-0.5), stringsAsFactors = FALSE)

## Three target populations at which the population-adjusted estimand is scored (covariate means
## (mean_x1, prob_x2, mean_x3)): a favorable, a network-mean-like, and an unfavorable population.
target_pops <- function() list(
  Favorable      = c(-0.5, 0.20,  0.5),
  `Network-mean` = c( 0.0, 0.40,  0.0),
  Unfavorable    = c( 0.5, 0.60, -0.5))

## Generate one synthetic network + the target-population truth. scenario: list(n_arm, em_scale, ...).
gen_network <- function(seed, scenario = list()) {
  set.seed(seed)
  truth <- dgm_truth()
  if (!is.null(scenario$em_scale)) truth$beta2 <- truth$beta2 * scenario$em_scale
  if (!is.null(scenario$gamma_SP_tv)) truth$gamma_SP_tv <- scenario$gamma_SP_tv   # non-PH truth (S->P)
  if (!is.null(scenario$gamma_PD_tv)) truth$gamma_PD_tv <- scenario$gamma_PD_tv   # non-PH truth (P->D)
  n_arm <- if (!is.null(scenario$n_arm)) scenario$n_arm else 300
  fv <- if (!is.null(scenario$frailty_var)) scenario$frailty_var else 0   # shared-frailty violation
  net <- base_network()
  if (!is.null(scenario$ipd_studies))                                     # override IPD/AgD split
    net$data <- ifelse(net$study %in% scenario$ipd_studies, "IPD", "AgD")
  sim_study <- function(row) {
    cs <- list(mean_x1 = row$mean_x1, prob_x2 = row$prob_x2, mean_x3 = row$mean_x3)
    d <- rbind(cbind(arm = 1, sim_arm(n_arm, row$arm1, cs, row$horizon, truth, 0.004, fv)),
               cbind(arm = 2, sim_arm(n_arm, row$arm2, cs, row$horizon, truth, 0.004, fv)))
    d$study <- row$study; d$data <- row$data; d
  }
  ipd_all <- do.call(rbind, lapply(1:6, function(s) sim_study(net[s, ])))
  ipd_st <- ipd_all[ipd_all$data == "IPD",
    c("study","arm","trt","x1","x2","x3","t_prog","t_death","progressed","prog_observed",
      "pfs_time","pfs_event","os_time","os_event")]
  agd <- ipd_all[ipd_all$data == "AgD", ]
  agd_lt <- do.call(rbind, lapply(split(agd, list(agd$study, agd$arm), drop = TRUE), build_lifetable))
  agd_studies <- sort(unique(agd$study))
  agd_cov <- do.call(rbind, lapply(agd_studies, function(s){ d <- ipd_all[ipd_all$study==s,]
    data.frame(study=s, mean_x1=mean(d$x1), sd_x1=sd(d$x1), prop_x2=mean(d$x2),
               mean_x3=mean(d$x3), sd_x3=sd(d$x3)) }))
  ipd_dat <- ipd_all[ipd_all$data == "IPD", ]
  cor13 <- if (nrow(ipd_dat) > 2) cor(ipd_dat$x1, ipd_dat$x3) else 0.30
  if (!is.null(scenario$cor_override)) cor13 <- scenario$cor_override   # copula misspecification
  # target-population truth: conditional S->P log-HR for B,C,D vs A, at each of the target populations
  tps <- target_pops()
  truth_condHR <- lapply(tps, function(xb) sapply(c("B","C","D"), function(k)
    truth$gamma[k,"SP"] + sum(xb * truth$beta2[,"SP"])))
  list(ipd_st = ipd_st, ipd_all = ipd_all, agd_lt = agd_lt, agd_cov = agd_cov, cor13 = cor13,
       targets = tps, truth_condHR = truth_condHR, truth = truth)
}

## One replicate. For PH scenarios: fit ML-NMR-MS (IPD + AgD mix) and the full-IPD gold standard,
## scoring the conditional S->P log-HR (B,C,D vs A) at each of the three target populations. For a
## non-PH scenario (scenario$tv=TRUE): fit the time-varying-coefficient model (mod_tvc) and, as a
## misspecified comparator, the PH model, and score the TIME-VARYING conditional S->P log-HR at
## landmark times u = 6, 12, 24 months, again at each target population.
run_replicate <- function(seed, scenario, mod_mlnmr, mod_ipd, mod_tvc = NULL,
                          Ntilde = 32L, chains = 2L, iter = 600L) {
  gd <- gen_network(seed, scenario)
  init_ph  <- function(sd) function() list(
    c_base = matrix(rnorm(sd$J*3,-3,.3), sd$J,3), logv = matrix(rnorm(sd$J*3,0,.2), sd$J,3),
    gamma_SP = rnorm(sd$K-1,0,.2), gamma_PD = rnorm(sd$K-1,0,.2),
    beta1 = matrix(rnorm(sd$Q*3,0,.2), sd$Q,3), beta2SP = rnorm(sd$Q,0,.2))
  init_tvc <- function(sd) function() list(
    c_base = matrix(rnorm(sd$J*3,-3,.3), sd$J,3), logv = matrix(rnorm(sd$J*3,0,.2), sd$J,3),
    gamma_SP = rnorm(sd$K-1,0,.2), gamma_SPt = rnorm(sd$K-1,0,.1),
    gamma_PD = rnorm(sd$K-1,0,.2), gamma_PDt = rnorm(sd$K-1,0,.1),
    beta1 = matrix(rnorm(sd$Q*3,0,.2), sd$Q,3), beta2SP = rnorm(sd$Q,0,.2))
  fitx <- function(mod, sd, init) {
    fit <- tryCatch(rstan::sampling(mod, data = sd, chains = chains, iter = iter, warmup = iter%/%2,
             refresh = 0, init = init, seed = seed, control = list(adapt_delta = 0.9)),
             error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    ## draws stacked chain by chain (as.matrix does not permute), rebuilt into the list-of-arrays shape
    ## of rstan::extract(), so per-fit ESS and MCSE can be computed from one column per chain
    m <- as.matrix(fit)
    post <- lapply(setNames(nm = setdiff(fit@model_pars, "lp__")), function(par) {
      d <- fit@par_dims[[par]]
      if (!length(d)) return(m[, par])
      array(m[, grep(paste0("^", par, "\\["), colnames(m))], dim = c(nrow(m), d))
    })
    list(post = post, rhat = max(rstan::summary(fit)$summary[,"Rhat"], na.rm = TRUE), nch = fit@sim$chains,
         ndiv = sum(sapply(rstan::get_sampler_params(fit, inc_warmup = FALSE), function(x) sum(x[, "divergent__"]))))
  }

  ## ---- scoring: recover every DGM model parameter (+ the transportability estimand) ----
  ct <- c("B","C","D"); trn <- c("SP","SD","PD"); cvn <- c("age","ISS","resp")
  row1 <- function(draws, truth, quantity, param, pop, method, r) {
    q <- quantile(draws, c(.025,.975), names = FALSE)
    mm <- matrix(draws, ncol = r$nch)   # one column per chain (draws are in chain order)
    data.frame(seed = seed, scenario = scenario$name, quantity = quantity, param = param, pop = pop,
      method = method, truth = truth, est = mean(draws), se = sd(draws),
      lo = q[1], hi = q[2], covered = (truth >= q[1] && truth <= q[2]), rhat = r$rhat,
      ess_bulk = posterior::ess_bulk(mm), ess_tail = posterior::ess_tail(mm), mcse_mean = posterior::mcse_mean(mm),
      mcse_lo = unname(posterior::mcse_quantile(mm, probs = .025)),
      mcse_hi = unname(posterior::mcse_quantile(mm, probs = .975)), ndiv = r$ndiv)
  }
  ## score every recoverable parameter for one fit; estimand=TRUE also scores the conditional S->P
  ## log-HR at each target population (the transportability estimand); tv=TRUE also scores gamma_SPt.
  score_fit <- function(r, method, tv = FALSE, estimand = TRUE) {
    if (is.null(r)) return(NULL); p <- r$post; tr <- gd$truth; L <- list()
    add <- function(...) L[[length(L)+1]] <<- row1(...)
    for (ii in 1:3) {
      if (!is.null(p$gamma_SP)) add(p$gamma_SP[,ii], tr$gamma[ct[ii],"SP"], "gamma_SP", paste0(ct[ii],"vsA"), "-", method, r)
      if (!is.null(p$gamma_PD)) add(p$gamma_PD[,ii], tr$gamma[ct[ii],"PD"], "gamma_PD", paste0(ct[ii],"vsA"), "-", method, r)
      if (tv && !is.null(p$gamma_SPt)) add(p$gamma_SPt[,ii], if (is.null(tr$gamma_SP_tv)) 0 else tr$gamma_SP_tv,
        "gamma_SPt", paste0(ct[ii],"vsA"), "-", method, r)
    }
    if (!is.null(p$beta2SP)) for (q in 1:3) add(p$beta2SP[,q], tr$beta2[q,"SP"], "beta2_SP", cvn[q], "-", method, r)
    if (!is.null(p$beta1))   for (q in 1:3) for (rr in 1:3)
      add(p$beta1[,q,rr], tr$beta1[q,rr], "beta1", paste0(cvn[q],":",trn[rr]), "-", method, r)
    if (estimand && !is.null(p$gamma_SP) && !is.null(p$beta2SP))
      for (pn in names(gd$targets)) { xb <- gd$targets[[pn]]; th <- gd$truth_condHR[[pn]]
        for (ii in 1:3) add(p$gamma_SP[,ii] + as.numeric(p$beta2SP %*% xb), th[ii], "condHR_SP", paste0(ct[ii],"vsA"), pn, method, r) }
    if (!length(L)) return(NULL); do.call(rbind, L)
  }

  ## ---- non-PH scenario: time-varying S->P log-HR at landmark times + parameter recovery ----
  if (isTRUE(scenario$tv)) {
    sd1   <- prep_full_standata(gd$ipd_st, gd$agd_lt, gd$agd_cov, gd$cor13, Ntilde = Ntilde)
    r_tvc <- fitx(mod_tvc,   sd1, init_tvc(sd1))   # correctly-specified time-varying model
    r_ph  <- fitx(mod_mlnmr, sd1, init_ph(sd1))    # PH model fitted to non-PH data (misspecified)
    us <- c(6, 12, 24); gtv <- if (is.null(gd$truth$gamma_SP_tv)) 0 else gd$truth$gamma_SP_tv
    tvrows <- function(r, method, use_slope) {
      if (is.null(r)) return(NULL)
      do.call(rbind, lapply(names(gd$targets), function(pn){ xb <- gd$targets[[pn]]
        do.call(rbind, lapply(1:3, function(ii) do.call(rbind, lapply(us, function(u) {
          slope <- if (use_slope) r$post$gamma_SPt[, ii] * log(u) else 0
          draws <- r$post$gamma_SP[, ii] + as.numeric(r$post$beta2SP %*% xb) + slope
          tv <- gd$truth$gamma[ct[ii],"SP"] + gtv*log(u) + sum(xb * gd$truth$beta2[,"SP"])
          row1(draws, tv, "condHR_SP_tv", sprintf("%svsA@u%d", ct[ii], u), pn, method, r)
        })))) }))
    }
    out <- rbind(tvrows(r_tvc, "ML-NMR-MS-TVC", TRUE), tvrows(r_ph, "ML-NMR-MS-PH", FALSE),
                 score_fit(r_tvc, "ML-NMR-MS-TVC", tv = TRUE,  estimand = FALSE),
                 score_fit(r_ph,  "ML-NMR-MS-PH",  tv = FALSE, estimand = FALSE))
    if (is.null(out) || nrow(out) == 0) return(NULL)
    return(out)
  }

  ## ---- PH scenarios: ML-NMR-MS vs full-IPD gold standard ----
  sd1 <- prep_full_standata(gd$ipd_st, gd$agd_lt, gd$agd_cov, gd$cor13, Ntilde = Ntilde)
  r1  <- fitx(mod_mlnmr, sd1, init_ph(sd1))                                   # 1) ML-NMR-MS
  sd3 <- prep_ipd_standata(gd$ipd_all)
  r3  <- fitx(mod_ipd, sd3, init_ph(sd3))                                     # 2) Full-IPD gold standard
  out <- rbind(score_fit(r1, "ML-NMR-MS"), score_fit(r3, "Full-IPD"))
  if (is.null(out) || nrow(out) == 0) return(NULL)
  out
}
