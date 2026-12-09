## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## ndmm_grid_check.R -- solution-grid check for the NDMM illustrative example (Section 2.5 guidance):
## does halving the occupancy grid from monthly to half-monthly change the fit? Done from the SAVED
## Weibull fit, without refitting: the aggregate likelihood is re-evaluated on both grids at every
## posterior draw, and the draws are importance-reweighted (PSIS) to the half-month grid.
## Validation: the R likelihood plus the log prior must reproduce Stan's lp__ draw by draw.
##   data/ndmm/grid_check.rds   occupancy differences, Pareto k, shifts of posterior medians
## Run: Rscript R/ndmm_grid_check.R
suppressWarnings(suppressMessages({ library(rstan); library(loo); library(posterior)
  trt_levels <- c("Pbo","Len","Thal"); source("R/prep_ipd.R"); source("R/prep_agd.R") }))
studies <- c("Attal2012","McCarthy2012","Palumbo2014","Jackson2019","Morgan2012")
ipd <- readRDS("data/ndmm/ndmm_ipd_st.rds"); lt <- readRDS("data/ndmm/ndmm_agd_lt.rds")
cov <- readRDS("data/ndmm/ndmm_agd_cov.rds"); meta <- readRDS("data/ndmm/ndmm_meta.rds")
for (dn in c("ipd","lt","cov")) { d <- get(dn); d$study <- match(d$study, studies); assign(dn, d) }
sdat <- prep_full_standata(ipd, lt, cov, meta$cor13, Ntilde = 32L)
fit <- readRDS("data/ndmm/fit_ndmm.rds")
pm <- rstan::extract(fit)        # chains merged; one (permuted) draw order shared by all parameters
D <- length(pm$lp__)

## ---- IPD log-likelihood and log prior (as in the Stan model block; ~ drops constants) -----------
ll_ipd <- numeric(D)
for (i in seq_len(sdat$N)) {
  j <- sdat$study[i]; k <- sdat$trt[i]; xi <- sdat$X[i, ]; act <- as.integer(k != 1); t1 <- sdat$t1[i]
  lpSP <- pm$beta1[, , 1] %*% xi + act * (pm$beta2SP %*% xi) + pm$gSP[, k]
  lpSD <- pm$beta1[, , 2] %*% xi; lpPD <- pm$beta1[, , 3] %*% xi + pm$gPD[, k]
  vSP <- pm$v[, j, 1] + pm$gSPt[, k]; vSD <- pm$v[, j, 2]
  ll <- -(exp(pm$c_base[, j, 1] + lpSP) / vSP * t1^vSP + exp(pm$c_base[, j, 2] + lpSD) / vSD * t1^vSD)
  if (sdat$eventS[i] == 1) ll <- ll + pm$c_base[, j, 1] + (vSP - 1) * log(t1) + lpSP
  else if (sdat$eventS[i] == 2) ll <- ll + pm$c_base[, j, 2] + (vSD - 1) * log(t1) + lpSD
  if (sdat$prog[i] == 1) { ll <- ll - exp(pm$c_base[, j, 3] + lpPD) * (sdat$t2[i] - t1)
    if (sdat$eventP[i] == 1) ll <- ll + pm$c_base[, j, 3] + lpPD }
  ll_ipd <- ll_ipd + as.numeric(ll)
}
nl <- function(x, m, s) -rowSums(matrix((x - m)^2, nrow = D)) / (2 * s^2)
lprior <- nl(pm$c_base, -3, 2) + nl(pm$logv, 0, .5) + nl(pm$gamma_SP, 0, 2) + nl(pm$gamma_SPt, 0, 1) +
          nl(pm$gamma_PD, 0, 2) + nl(pm$beta1, 0, 2) + nl(pm$beta2SP, 0, 2)

## ---- aggregate occupancies on a given grid, vectorized over draws (rows) x QMC points (cols) -----
occ_agd <- function(grid) {
  out <- vector("list", sdat$n_agd_arms)
  for (a in seq_len(sdat$n_agd_arms)) {
    j <- sdat$agd_study[a]; k <- sdat$agd_trt[a]; act <- as.integer(k != 1); Xa <- matrix(sdat$Xtilde[a, , ], ncol = sdat$Q)
    oSP <- pm$beta1[, , 1] %*% t(Xa) + pm$gSP[, k] + act * (pm$beta2SP %*% t(Xa))
    oSD <- pm$beta1[, , 2] %*% t(Xa); oPD <- pm$beta1[, , 3] %*% t(Xa) + pm$gPD[, k]
    vSP <- pm$v[, j, 1] + pm$gSPt[, k]; vSD <- pm$v[, j, 2]
    S <- matrix(1, D, sdat$Ntilde); P <- matrix(0, D, sdat$Ntilde)
    Sb <- Pb <- matrix(NA, D, length(grid)); Sb[, 1] <- 1; Pb[, 1] <- 0
    for (m in 2:length(grid)) {
      dt <- grid[m] - grid[m - 1]; lu <- log((grid[m] + grid[m - 1]) / 2)
      hSP <- exp(pm$c_base[, j, 1] + (vSP - 1) * lu + oSP); hSD <- exp(pm$c_base[, j, 2] + (vSD - 1) * lu + oSD)
      hPD <- exp(pm$c_base[, j, 3] + oPD)
      eS <- exp(-(hSP + hSD) * dt); eP <- exp(-hPD * dt); den <- hPD - hSP - hSD; x <- den * dt
      Pn <- P * eP - S * hSP * eS * expm1(-x) / den
      sg <- abs(x) < 1e-4; if (any(sg)) Pn[sg] <- (P * eP + S * hSP * dt * eS * (1 - x / 2 + x * x / 6))[sg]
      S <- S * eS; P <- Pn; Sb[, m] <- rowMeans(S); Pb[, m] <- rowMeans(P)
    }
    out[[a]] <- list(S = Sb, P = Pb)
  }
  out
}
## life-table log-likelihood; idx maps a whole month g to its column on the grid
ll_lt <- function(occ, idx) {
  ll <- numeric(D)
  for (l in seq_len(sdat$n_lt)) {
    o <- occ[[sdat$lt_arm[l]]]; s0 <- idx(sdat$grid[sdat$lt_idx_start[l]]); s1 <- idx(sdat$grid[sdat$lt_idx_eval[l]])
    p <- if (sdat$lt_endpoint[l] == 1) o$S[, s1] / o$S[, s0] else (o$S[, s1] + o$P[, s1]) / (o$S[, s0] + o$P[, s0])
    ll <- ll + dbinom(sdat$lt_r[l], sdat$lt_n[l], pmin(pmax(p, 1e-12), 1 - 1e-12), log = TRUE)
  }
  ll
}
g1 <- sdat$grid; g2 <- seq(0, max(g1), by = 0.5)
occ1 <- occ_agd(g1); occ2 <- occ_agd(g2)
ll1 <- ll_lt(occ1, function(g) g + 1); ll2 <- ll_lt(occ2, function(g) 2 * g + 1)

## ---- validation against Stan: lp__ minus (log prior + IPD + AgD) must be constant ---------------
resid <- pm$lp__ - (lprior + ll_ipd + ll1)
cat(sprintf("validation: lp__ - R log posterior: mean %.6f, sd %.2e, range %.2e\n",
            mean(resid), sd(resid), diff(range(resid))))

## ---- occupancy differences at whole months, half-month minus monthly grid -----------------------
dS <- dO <- matrix(NA, D, sdat$n_agd_arms)
for (a in seq_len(sdat$n_agd_arms)) { cm <- 2 * g1 + 1
  dS[, a] <- apply(abs(occ2[[a]]$S[, cm] - occ1[[a]]$S), 1, max)
  dO[, a] <- apply(abs(occ2[[a]]$S[, cm] + occ2[[a]]$P[, cm] - occ1[[a]]$S - occ1[[a]]$P), 1, max) }
## where on the time axis the difference sits: posterior-mean |dS| by month, worst arm
by_month <- sapply(seq_len(sdat$n_agd_arms), function(a) colMeans(abs(occ2[[a]]$S[, 2 * g1 + 1] - occ1[[a]]$S)))
by_month_os <- sapply(seq_len(sdat$n_agd_arms), function(a)
  colMeans(abs(occ2[[a]]$S[, 2 * g1 + 1] + occ2[[a]]$P[, 2 * g1 + 1] - occ1[[a]]$S - occ1[[a]]$P)))
cat("posterior-mean |dPFS| and |dOS| by month (max over arms), months 1-6, 12, 24, 48:\n")
print(rbind(PFS = signif(apply(by_month, 1, max)[1 + c(1:6, 12, 24, 48)], 2),
            OS  = signif(apply(by_month_os, 1, max)[1 + c(1:6, 12, 24, 48)], 2)))
occ_diff <- c(PFS_median = median(apply(dS, 1, max)), PFS_max = max(dS),
              OS_median = median(apply(dO, 1, max)), OS_max = max(dO))
print(round(occ_diff, 5))

## ---- PSIS reweighting of the draws to the half-month grid --------------------------------------
dll <- ll2 - ll1
cat(sprintf("delta log-lik (half - monthly): median %.3f, IQR %.3f, range [%.3f, %.3f]\n",
            median(dll), IQR(dll), min(dll), max(dll)))
ps <- psis(dll, r_eff = NA); w <- weights(ps, log = FALSE, normalize = TRUE)
k_hat <- pareto_k_values(ps)
wq <- function(x, w, p = .5) { o <- order(x); cw <- cumsum(w[o]); x[o][which(cw >= p)[1]] }
pars <- c("c_base", "logv", "gamma_SP", "gamma_SPt", "gamma_PD", "beta1", "beta2SP")
dr <- as_draws_matrix(fit)     # chain order, for the MCSE
keep <- grepl(paste0("^(", paste(pars, collapse = "|"), ")\\["), colnames(dr))
dr <- dr[, keep]
sm <- summarise_draws(dr, median, sd, function(x) mcse_quantile(x, 0.5))
## weighted medians need the draws in the order of dll, i.e. the permuted extract
flat <- do.call(cbind, lapply(pars, function(p) { x <- pm[[p]]; matrix(x, nrow = D) }))
nm <- unlist(lapply(pars, function(p) { x <- pm[[p]]; d <- dim(x)[-1]
  if (length(d) == 1) sprintf("%s[%d]", p, seq_len(d)) else
    apply(expand.grid(lapply(d, seq_len)), 1, function(r) sprintf("%s[%s]", p, paste(r, collapse = ","))) }))
colnames(flat) <- nm; flat <- flat[, sm$variable]
shift <- apply(flat, 2, wq, w = w) - apply(flat, 2, median)
res <- data.frame(variable = sm$variable, shift = shift, shift_sd = shift / sm$sd, shift_mcse = shift / sm$mcse_q50)
cat(sprintf("PSIS Pareto k = %.3f; max |shift|/SD = %.4f; max |shift|/MCSE = %.3f (%s)\n",
            k_hat, max(abs(res$shift_sd)), max(abs(res$shift_mcse)), res$variable[which.max(abs(res$shift_mcse))]))
## reported precision: the tab:recovery quantities (v on the natural scale), median and 95% CrI at 2 dp
rep <- flat[, !grepl("^logv", colnames(flat))]
v <- matrix(pm$v, nrow = D); colnames(v) <- sprintf("v[%d,%d]", rep(1:dim(pm$v)[2], 2), rep(1:2, each = dim(pm$v)[2]))
rep <- cbind(rep, v)
f2 <- function(x) { s <- sprintf("%.2f", x); s[s == "-0.00"] <- "0.00"; dim(s) <- dim(x); s }
q0 <- apply(rep, 2, quantile, c(.025, .5, .975), names = FALSE)
q1 <- apply(rep, 2, function(x) sapply(c(.025, .5, .975), wq, x = x, w = w))
chg <- which(f2(q0) != f2(q1), arr.ind = TRUE)
changed <- data.frame(variable = colnames(rep)[chg[, 2]], stat = c("2.5%", "50%", "97.5%")[chg[, 1]],
                      monthly = f2(q0)[chg], half = f2(q1)[chg])
cat(sprintf("reported 2-dp numbers that change: %d of %d\n", nrow(changed), length(q0))); print(changed, row.names = FALSE)
saveRDS(list(occ_diff = occ_diff, dll = summary(dll), pareto_k = k_hat, shifts = res, changed_2dp = changed,
             validation = c(mean = mean(resid), sd = sd(resid))), "data/ndmm/grid_check.rds")
cat("Saved data/ndmm/grid_check.rds\n")
