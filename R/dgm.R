## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## dgm.R — Data-generating mechanism for the illness-death multistate model
## Truth for the ML-NMR-MS worked example and simulation study.
## See data/synthetic/dgm-spec.md for the full specification and true parameter values.
##
## Time u is in months, from randomisation. Transitions r in {SP, SD, PD}.
## Baseline log-hazard is Weibull form: log h^r_0(u) = c^r + s^r * log(u)
##   => h^r_0(u) = exp(c^r) * u^{s^r},  shape p^r = s^r + 1.
## Full individual log-hazard (paper eq:lp, the transition log-intensity regression):
##   log h^r(u | x, t) = c^r + s^r*log(u) + x'beta1^r + x'beta2_t^r + gamma^r_t
## The (x'beta1 + x'beta2 + gamma) part is constant in u (proportional hazards on each
## transition), so cumulative hazards have Weibull closed form.

# ---- True parameter object -------------------------------------------------

dgm_truth <- function() {
  list(
    transitions = c("SP", "SD", "PD"),
    treatments  = c("A", "B", "C", "D"),
    ref         = "A",
    # baseline: intercept c^r and log-time slope s^r  (Weibull shape p = s + 1)
    c = c(SP = -2.30, SD = -4.00, PD = -2.60),
    s = c(SP =  0.20, SD =  0.00, PD =  0.10),
    # prognostic main effects beta1^r[covariate]  (rows: x1 age, x2 stage, x3 biomarker)
    beta1 = rbind(
      x1 = c(SP = 0.15, SD = 0.25, PD = 0.20),
      x2 = c(SP = 0.30, SD = 0.35, PD = 0.30),
      x3 = c(SP = 0.00, SD = 0.00, PD = 0.00)
    ),
    # effect-modifier interactions beta2^r[covariate], shared across active treatments
    # (zero for reference A; nonzero only on SP here)
    beta2 = rbind(
      x1 = c(SP =  0.00, SD = 0, PD = 0),
      x2 = c(SP =  0.40, SD = 0, PD = 0),
      x3 = c(SP = -0.30, SD = 0, PD = 0)
    ),
    # treatment main effects gamma^r_t (conditional log-HR vs A at x = 0); A = 0
    gamma = rbind(
      A = c(SP =  0.00, SD = 0.00, PD =  0.00),
      B = c(SP = -0.50, SD = 0.00, PD = -0.10),
      C = c(SP = -0.70, SD = 0.00, PD = -0.15),
      D = c(SP = -0.60, SD = 0.00, PD = -0.10)
    )
  )
}

# treatment is "active" (carries beta2 effect-modifier interaction) if not the reference
.is_active <- function(trt, truth) trt != truth$ref

# effective log-time slope for a transition/treatment. For a non-PH data-generating truth,
# truth$gamma_SP_tv / truth$gamma_PD_tv (default absent/0) add to the S->P / P->D slope for active
# treatments, making that transition's hazard ratio time-varying: HR^r(u) = exp(gamma^r) * u^{tv}.
.sslope <- function(r, trt, truth) {
  s <- truth$s[[r]]
  if (.is_active(trt, truth)) {
    if (r == "SP" && !is.null(truth$gamma_SP_tv)) s <- s + truth$gamma_SP_tv
    if (r == "PD" && !is.null(truth$gamma_PD_tv)) s <- s + truth$gamma_PD_tv
  }
  s
}

# ---- Hazard and cumulative hazard ------------------------------------------

# Linear-predictor offset (constant in u) for one individual, one transition
# x: named numeric vector c(x1, x2, x3); trt: character treatment label
.lp_offset <- function(x, trt, r, truth) {
  b1 <- truth$beta1[, r]
  progn <- sum(x * b1)
  em <- 0
  gam <- truth$gamma[trt, r]
  if (.is_active(trt, truth)) {
    b2 <- truth$beta2[, r]
    em <- sum(x * b2)
  }
  progn + em + gam
}

# hazard h^r(u | x, trt)
haz_r <- function(u, x, trt, r, truth) {
  off <- .lp_offset(x, trt, r, truth)
  exp(truth$c[r] + off) * u^(.sslope(r, trt, truth))
}

# cumulative hazard H^r(t | x, trt) = exp(c^r + off)/(slope+1) * t^{slope+1}
cumhaz_r <- function(t, x, trt, r, truth) {
  off <- .lp_offset(x, trt, r, truth)
  p <- .sslope(r, trt, truth) + 1
  exp(truth$c[r] + off) / p * t^p
}

# ---- Individual illness-death simulator ------------------------------------

# Simulate one individual's illness-death path. Returns list with transition times.
# frailty z (default 1) multiplies all transition intensities (shared Gamma frailty); a hazard
# scaled by z is equivalent to dividing the Exp(1) driver by z.
sim_individual <- function(x, trt, truth, u_max = 1e4, frailty = 1) {
  # S-exit: total cumulative hazard H_SP(t) + H_SD(t) = E1 ~ Exp(1)
  E1 <- rexp(1) / frailty
  p_SP <- .sslope("SP", trt, truth) + 1
  p_SD <- .sslope("SD", trt, truth) + 1
  A_SP <- exp(truth$c["SP"] + .lp_offset(x, trt, "SP", truth)) / p_SP
  A_SD <- exp(truth$c["SD"] + .lp_offset(x, trt, "SD", truth)) / p_SD
  Hs <- function(t) A_SP * t^p_SP + A_SD * t^p_SD - E1
  # root-find S-exit time T1
  T1 <- uniroot(Hs, lower = 1e-8, upper = u_max, extendInt = "upX", tol = 1e-9)$root
  # cause at T1: progression vs pre-progression death
  hSP <- haz_r(T1, x, trt, "SP", truth)
  hSD <- haz_r(T1, x, trt, "SD", truth)
  progressed <- runif(1) < hSP / (hSP + hSD)
  if (progressed) {
    t_p <- T1
    # death from P (clock-forward): H_PD(t_d) - H_PD(t_p) = E2 ~ Exp(1)  (closed form)
    E2 <- rexp(1) / frailty
    p_PD <- .sslope("PD", trt, truth) + 1
    A_PD <- exp(truth$c["PD"] + .lp_offset(x, trt, "PD", truth)) / p_PD
    t_d <- (t_p^p_PD + E2 / A_PD)^(1 / p_PD)
  } else {
    t_p <- NA_real_
    t_d <- T1
  }
  list(t_prog = t_p, t_death = t_d, progressed = progressed)
}

# ---- Covariate draws (Gaussian copula for x1,x3; independent x2) ------------

draw_covariates <- function(n, mean_x1, prob_x2, mean_x3, rho13 = 0.30) {
  # correlated standard normals for x1, x3, then shift means
  L <- chol(matrix(c(1, rho13, rho13, 1), 2, 2))
  z <- matrix(rnorm(2 * n), ncol = 2) %*% L
  x1 <- z[, 1] + mean_x1
  x3 <- z[, 2] + mean_x3
  x2 <- rbinom(n, 1, prob_x2)
  data.frame(x1 = x1, x2 = x2, x3 = x3)
}

# ---- Simulate a full trial arm ---------------------------------------------

sim_arm <- function(n, trt, cov_spec, horizon, truth, dropout_rate = 0.004, frailty_var = 0) {
  X <- draw_covariates(n, cov_spec$mean_x1, cov_spec$prob_x2, cov_spec$mean_x3)
  # shared Gamma frailty (mean 1, variance frailty_var) per individual; 0 => no frailty
  z <- if (frailty_var > 0) rgamma(n, shape = 1/frailty_var, rate = 1/frailty_var) else rep(1, n)
  out <- vector("list", n)
  for (i in seq_len(n)) {
    xi <- c(x1 = X$x1[i], x2 = X$x2[i], x3 = X$x3[i])
    path <- sim_individual(xi, trt, truth, frailty = z[i])
    # censoring: administrative horizon and (if rate>0) exponential dropout
    dropout <- if (dropout_rate > 0) rexp(1, rate = dropout_rate) else Inf
    cens <- min(horizon, dropout)
    pfs_event_time <- if (path$progressed) path$t_prog else path$t_death # S-exit = PFS event
    pfs_time <- min(pfs_event_time, cens); pfs_ev <- as.integer(pfs_event_time <= cens)
    os_time <- min(path$t_death, cens);    os_ev <- as.integer(path$t_death <= cens)
    prog_obs <- as.integer(path$progressed && !is.na(path$t_prog) && path$t_prog <= cens)
    out[[i]] <- data.frame(
      x1 = xi["x1"], x2 = xi["x2"], x3 = xi["x3"],
      trt = trt,
      t_prog = path$t_prog, t_death = path$t_death, progressed = path$progressed,
      cens = cens,
      pfs_time = pfs_time, pfs_event = pfs_ev,
      os_time = os_time, os_event = os_ev,
      prog_observed = prog_obs
    )
  }
  df <- do.call(rbind, out); rownames(df) <- NULL; df
}

# ---- Exact truth: population-average state occupancy over a covariate sample --

# Individual occupancy S(u|x,trt), P(u|x,trt) via fine piecewise-constant ODE solve.
# grid: vector of times (must start > 0). Returns matrix rows=times, cols=S,P,D.
occupancy_indiv <- function(x, trt, truth, grid) {
  S <- P <- D <- numeric(length(grid))
  s_prev <- 1; p_prev <- 0; u_prev <- 0
  for (m in seq_along(grid)) {
    u <- grid[m]
    umid <- (u_prev + u) / 2
    if (umid <= 0) umid <- u / 2
    hSP <- haz_r(umid, x, trt, "SP", truth)
    hSD <- haz_r(umid, x, trt, "SD", truth)
    hPD <- haz_r(umid, x, trt, "PD", truth)
    dt <- u - u_prev
    s_new <- s_prev * exp(-(hSP + hSD) * dt)
    denom <- hPD - hSP - hSD
    if (abs(denom) < 1e-8) {
      p_new <- p_prev * exp(-hPD * dt) + s_prev * hSP * dt * exp(-hPD * dt)
    } else {
      p_new <- p_prev * exp(-hPD * dt) +
        s_prev * hSP * (exp(-(hSP + hSD) * dt) - exp(-hPD * dt)) / denom
    }
    S[m] <- s_new; P[m] <- p_new; D[m] <- 1 - s_new - p_new
    s_prev <- s_new; p_prev <- p_new; u_prev <- u
  }
  cbind(S = S, P = P, D = D)
}

# Vectorised individual log-linear-predictor offsets for a covariate matrix Xpop (cols x1,x2,x3)
# Returns an n-vector of hazards h^r(u | x_i, trt) at scalar time u.
.haz_vec <- function(u, Xmat, trt, r, truth) {
  b1 <- truth$beta1[, r]
  off <- Xmat %*% b1 + truth$gamma[trt, r]
  if (.is_active(trt, truth)) off <- off + Xmat %*% truth$beta2[, r]
  as.numeric(exp(truth$c[r] + off) * u^(.sslope(r, trt, truth)))
}

# Population-average marginal occupancy over a covariate data.frame Xpop for treatment trt.
# Vectorised across individuals: 1 pass over the time grid, vector ops of length n per step.
occupancy_marginal <- function(Xpop, trt, truth, grid) {
  Xmat <- as.matrix(Xpop[, c("x1","x2","x3")])
  n <- nrow(Xmat)
  s_prev <- rep(1, n); p_prev <- rep(0, n); u_prev <- 0
  Sbar <- Pbar <- numeric(length(grid))
  for (m in seq_along(grid)) {
    u <- grid[m]; umid <- (u_prev + u) / 2; if (umid <= 0) umid <- u / 2
    hSP <- .haz_vec(umid, Xmat, trt, "SP", truth)
    hSD <- .haz_vec(umid, Xmat, trt, "SD", truth)
    hPD <- .haz_vec(umid, Xmat, trt, "PD", truth)
    dt <- u - u_prev
    s_new <- s_prev * exp(-(hSP + hSD) * dt)
    denom <- hPD - hSP - hSD
    p_new <- p_prev * exp(-hPD * dt) +
      s_prev * hSP * (exp(-(hSP + hSD) * dt) - exp(-hPD * dt)) / denom
    sing <- abs(denom) < 1e-8
    if (any(sing)) p_new[sing] <- (p_prev * exp(-hPD * dt) +
                                     s_prev * hSP * dt * exp(-hPD * dt))[sing]
    Sbar[m] <- mean(s_new); Pbar[m] <- mean(p_new)
    s_prev <- s_new; p_prev <- p_new; u_prev <- u
  }
  data.frame(u = grid, S = Sbar, P = Pbar, D = 1 - Sbar - Pbar,
             PFS = Sbar, OS = Sbar + Pbar)
}

# RMST from a marginal occupancy table (trapezoid up to t_star)
rmst_from_occ <- function(occ, which = c("PFS", "OS"), t_star = Inf) {
  which <- match.arg(which)
  u <- occ$u; y <- occ[[which]]
  keep <- u <= t_star
  u <- c(0, u[keep]); y <- c(1, y[keep])
  sum(diff(u) * (head(y, -1) + tail(y, -1)) / 2)
}

# Conditional transition log-HR in a target population (paper eq:condHR)
cond_logHR <- function(trt_b, trt_a, xbar, truth, r) {
  gb <- truth$gamma[trt_b, r] + if (.is_active(trt_b, truth)) sum(xbar * truth$beta2[, r]) else 0
  ga <- truth$gamma[trt_a, r] + if (.is_active(trt_a, truth)) sum(xbar * truth$beta2[, r]) else 0
  gb - ga
}
