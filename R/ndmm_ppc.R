## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## ndmm_ppc.R -- check of fit for the NDMM fit, for EVERY study arm and both endpoints: model-implied
## population-average PFS and OS (each arm's own covariates and its study baseline; median and 95% CrI,
## i.e. parameter uncertainty only) vs the observed Kaplan-Meier curve. IPD arms average over the
## patients' recorded covariates; AgD arms over the same reconstructed covariate distribution (Gaussian
## copula, Ntilde = 32 Sobol' points) that the fit integrates over. From the SAVED fit; no re-fit.
##   paper/figures/fig_ndmm_ppc.png    5 studies (rows) x {PFS, OS} (columns), both arms per panel
##   data/ndmm/ppc_summary.rds          per arm/endpoint: share of months (>= 10 at risk) with the KM
##                                      above / below the 95% CrI band, and the largest |KM - median|
##   data/ndmm/ppc_separation.rds       per trial/endpoint: the same for the separation between the arms
##                                      (active minus placebo, KM against the model), and its value at 48 months
##   paper/ppc_oe_table.tex             IPD arms: observed vs model-expected transition counts
##                                      (E = summed cumulative intensity over time at risk)
## Run: Rscript R/ndmm_ppc.R
suppressWarnings(suppressMessages({ library(rstan); library(survival)
  trt_levels <- c("Pbo","Len","Thal"); source("R/prep_ipd.R"); source("R/prep_agd.R") }))
study_levels <- c("Attal2012","McCarthy2012","Palumbo2014","Jackson2019","Morgan2012")
post <- rstan::extract(readRDS("data/ndmm/fit_ndmm.rds"))
ipd <- readRDS("data/ndmm/ndmm_ipd_st.rds"); ipd$src <- "IPD"
agd <- readRDS("data/ndmm/ndmm_agd_pat.rds"); agd$src <- "AgD"
dat <- rbind(ipd, agd); dat$sid <- match(dat$study, study_levels)
## the AgD integration points exactly as in fit_ndmm_main.R (arms ordered by study, then arm)
lt <- readRDS("data/ndmm/ndmm_agd_lt.rds"); cv <- readRDS("data/ndmm/ndmm_agd_cov.rds")
ipd_s <- ipd; for (dn in c("ipd_s","lt","cv")) { d <- get(dn); d$study <- match(d$study, study_levels); assign(dn, d) }
sdat <- prep_full_standata(ipd_s, lt, cv, readRDS("data/ndmm/ndmm_meta.rds")$cor13, Ntilde = 32L)
grid <- seq(1, 72, 1); u <- grid; ND <- 200
sel <- round(seq(1, length(post$lp__), length.out = ND))
arms <- unique(dat[, c("study","sid","arm","trt","src")]); arms <- arms[order(arms$sid, arms$arm), ]

## occupancy for one draw, averaged over an arm's covariates (unchanged from the validated version)
occ1 <- function(Xm,k,cv,vS0,vD0,gspt,b1,b2,gsp,gpd){active<-as.integer(k!=1)
  oS<-as.numeric(Xm%*%b1[,1]+active*(Xm%*%b2)+gsp); oD<-as.numeric(Xm%*%b1[,2]); oP<-as.numeric(Xm%*%b1[,3]+gpd)
  vS<-vS0+gspt; n<-nrow(Xm); S<-rep(1,n);P<-rep(0,n);up<-0; Sb<-Pb<-numeric(length(grid))
  for(m in seq_along(grid)){uu<-grid[m];lu<-log((up+uu)/2);if(!is.finite(lu))lu<-log(uu/2);dt<-uu-up
    hS<-exp(cv[1]+(vS-1)*lu+oS);hD<-exp(cv[2]+(vD0-1)*lu+oD);hP<-exp(cv[3]+oP)
    ## progressed-state step as in the Stan pstep(): series near the removable singularity
    eS<-exp(-(hS+hD)*dt);eD<-exp(-hP*dt);den<-hP-hS-hD;xs<-den*dt;Sn<-S*eS;Pn<-P*eD-S*hS*eS*expm1(-xs)/den
    sg<-abs(xs)<1e-4;if(any(sg))Pn[sg]<-(P*eD+S*hS*dt*eS*(1-xs/2+xs^2/6))[sg];S<-Sn;P<-Pn;up<-uu;Sb[m]<-mean(S);Pb[m]<-mean(P)}
  list(PFS=Sb,OS=Sb+Pb)}

## KM step function evaluated on the grid, restricted to follow-up with at least 10 at risk
km_on_grid <- function(time, event) { sf <- survfit(Surv(time, event) ~ 1)
  s <- stepfun(sf$time, c(1, sf$surv))(u); s[u > max(sf$time[sf$n.risk >= 10])] <- NA; s }

res <- list(); summ <- NULL
for (a in seq_len(nrow(arms))) {
  d <- dat[dat$sid == arms$sid[a] & dat$arm == arms$arm[a], ]
  k <- match(arms$trt[a], trt_levels); jb <- arms$sid[a]
  Xm <- if (arms$src[a] == "IPD") as.matrix(d[, c("x1","x2","x3")]) else {
    ia <- which(sdat$agd_study == jb & sdat$agd_trt == k); stopifnot(length(ia) == 1)
    matrix(sdat$Xtilde[ia, , ], ncol = 3) }
  PF <- OS <- matrix(NA, ND, length(grid))
  for (ii in seq_along(sel)) { dd <- sel[ii]
    o <- occ1(Xm,k,post$c_base[dd,jb,],post$v[dd,jb,1],post$v[dd,jb,2],post$gSPt[dd,k],
              post$beta1[dd,,],post$beta2SP[dd,],post$gSP[dd,k],post$gPD[dd,k])
    PF[ii,] <- o$PFS; OS[ii,] <- o$OS }
  for (ep in c("PFS","OS")) {
    q  <- t(apply(if (ep == "PFS") PF else OS, 2, quantile, c(.5,.025,.975)))
    km <- if (ep == "PFS") km_on_grid(d$pfs_time, d$pfs_event) else km_on_grid(d$os_time, d$os_event)
    ok <- !is.na(km)
    res[[paste(a, ep)]] <- list(q = q, km = km, d = d, ep = ep, dr = if (ep == "PFS") PF else OS)
    summ <- rbind(summ, data.frame(study = arms$study[a], trt = arms$trt[a], src = arms$src[a], endpoint = ep,
      n = nrow(d), months_compared = sum(ok),
      share_km_above = mean(km[ok] > q[ok,3]),     # model under-predicts survival
      share_km_below = mean(km[ok] < q[ok,2]),     # model over-predicts survival
      max_abs_dev    = max(abs(km[ok] - q[ok,1]))))
  }
}
saveRDS(summ, "data/ndmm/ppc_summary.rds")

## separation between the arms: the observed KM difference (active minus placebo) against the posterior of the
## model's difference, draw by draw, over the months both arms are compared
sep <- NULL
for (s in seq_along(study_levels)) for (ep in c("PFS", "OS")) {
  ai <- which(arms$sid == s); a0 <- ai[arms$trt[ai] == "Pbo"]; a1 <- ai[arms$trt[ai] != "Pbo"]
  r0 <- res[[paste(a0, ep)]]; r1 <- res[[paste(a1, ep)]]
  q  <- t(apply(r1$dr - r0$dr, 2, quantile, c(.5,.025,.975)))
  ob <- r1$km - r0$km; ok <- !is.na(ob)
  sep <- rbind(sep, data.frame(study = study_levels[s], trt = arms$trt[a1], endpoint = ep, months_compared = sum(ok),
    share_obs_above = mean(ob[ok] > q[ok,3]),     # model understates the separation
    share_obs_below = mean(ob[ok] < q[ok,2]),     # model overstates it
    max_abs_gap     = max(abs(ob[ok] - q[ok,1])),
    obs_48 = ob[u == 48], model_48 = q[u == 48, 1]))
}
saveRDS(sep, "data/ndmm/ppc_separation.rds")
print(sep, digits = 2, row.names = FALSE)

cols <- c(Pbo = "#555555", Len = "#1b9e77", Thal = "#d95f02")   # as in the main-text figures
png("paper/figures/fig_ndmm_ppc.png", width = 1400, height = 1850, res = 150)
par(mfrow = c(5, 2), mar = c(3.4, 3.6, 2.2, 0.8), mgp = c(2.1, 0.7, 0))
for (s in seq_along(study_levels)) for (ep in c("PFS", "OS")) {
  ai <- which(arms$sid == s)
  plot(NA, xlim = c(0, 72), ylim = c(0, 1), xlab = "Months", ylab = paste(ep, "probability"),
       main = sprintf("%s (%s): %s", study_levels[s], arms$src[ai[1]], ep), cex.main = 0.95)
  for (a in ai) { r <- res[[paste(a, ep)]]; q <- r$q; cl <- cols[arms$trt[a]]
    polygon(c(0, u, rev(u), 0), c(1, q[,2], rev(q[,3]), 1), col = adjustcolor(cl, .20), border = NA)
    lines(c(0, u), c(1, q[,1]), col = cl, lwd = 2.2)
    sf <- if (ep == "PFS") survfit(Surv(pfs_time, pfs_event) ~ 1, data = r$d) else survfit(Surv(os_time, os_event) ~ 1, data = r$d)
    lines(c(0, sf$time), c(1, sf$surv), type = "s", col = cl, lwd = 1) }
  legend("bottomleft", arms$trt[ai], col = cols[arms$trt[ai]], lwd = 2.2, bty = "n", cex = .85)
  if (s == 1 && ep == "PFS")
    legend("topright", c("model, median (95% CrI)", "observed (Kaplan-Meier)"), lwd = c(2.2, 1), bty = "n", cex = .85)
}
dev.off(); cat("Saved paper/figures/fig_ndmm_ppc.png and data/ndmm/ppc_summary.rds\n")

## ---- transition-level observed vs expected counts in the IPD arms --------------------------------
## E = sum_i of the cumulative intensity over patient i's observed time at risk in the origin state
## (S: 0 to the PFS time; P: progression to death/censoring), which has the same expectation as the event count.
ipd_arms <- arms[arms$src == "IPD", ]; sel2 <- round(seq(1, length(post$lp__), length.out = 400))
oe_cell <- function(O, E) sprintf("%d & %.1f [%.1f, %.1f]", O, median(E), quantile(E, .025), quantile(E, .975))
rows <- character(0)
for (a in seq_len(nrow(ipd_arms))) {
  d <- dat[dat$sid == ipd_arms$sid[a] & dat$arm == ipd_arms$arm[a], ]; j <- ipd_arms$sid[a]
  k <- match(ipd_arms$trt[a], trt_levels); act <- as.integer(k != 1); X <- as.matrix(d[, c("x1","x2","x3")])
  tS <- d$pfs_time; pr <- d$progressed; tP <- (d$os_time - d$t_prog)[pr]; XP <- X[pr, , drop = FALSE]
  E <- matrix(NA, length(sel2), 3)
  for (i in seq_along(sel2)) { dd <- sel2[i]
    vS <- post$v[dd,j,1] + post$gSPt[dd,k]; vD <- post$v[dd,j,2]
    lS <- post$c_base[dd,j,1] + X %*% post$beta1[dd,,1] + act * (X %*% post$beta2SP[dd,]) + post$gSP[dd,k]
    lD <- post$c_base[dd,j,2] + X %*% post$beta1[dd,,2]
    lP <- post$c_base[dd,j,3] + XP %*% post$beta1[dd,,3] + post$gPD[dd,k]
    E[i,] <- c(sum(exp(lS) * tS^vS / vS), sum(exp(lD) * tS^vD / vD), sum(exp(lP) * tP)) }
  O <- c(sum(pr), sum(d$pfs_event == 1 & !pr), sum(d$os_event[pr]))
  rows <- c(rows, sprintf("%s & %s & %s & %s & %s \\\\", ipd_arms$study[a], ipd_arms$trt[a],
    oe_cell(O[1], E[,1]), oe_cell(O[2], E[,2]), oe_cell(O[3], E[,3])))
}
writeLines(c("\\begin{table}[htbp]\\centering\\footnotesize",
  "\\caption{Observed (O) and model-expected (E) numbers of transitions in each IPD arm. E is the posterior",
  sprintf("median [95\\%% CrI], over %d equally spaced posterior draws, of the cumulative transition intensity summed", length(sel2)),
  "over each patient's observed time at",
  "risk in the origin state, which under the model has the same expectation as the observed count; the intervals reflect",
  "parameter uncertainty only.}",
  "\\label{tab:ppc-oe}",
  "\\begin{tabular}{llrlrlrl}", "\\toprule",
  " & & \\multicolumn{2}{c}{stable$\\to$progression} & \\multicolumn{2}{c}{stable$\\to$death} & \\multicolumn{2}{c}{progression$\\to$death}\\\\",
  "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
  "Trial & Arm & O & E & O & E & O & E\\\\", "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}"),
  "paper/ppc_oe_table.tex")
cat("Saved paper/ppc_oe_table.tex\n")
