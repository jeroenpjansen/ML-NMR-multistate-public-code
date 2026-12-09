## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## build_ndmm_multistate.R — SEMI-SYNTHETIC multistate NDMM dataset for the worked example.
## Backbone is REAL: the newly-diagnosed multiple myeloma network from the multinma package
## (Phillippo et al. 2024) supplies the real PFS event times, the real covariates, and the real
## IPD/AgD study structure. We AUGMENT it with a realistic, clock-forward overall-survival (OS) layer
## so the network becomes a genuine illness-death (S=stable, P=progressed, D=dead) multistate problem:
##   (1) each observed PFS event is split into progression (prob pi) vs pre-progression death (1-pi);
##   (2) progressors get a simulated post-progression death time from a clock-forward Weibull P->D
##       intensity with prognostic covariate effects and a MODEST treatment main effect, so the OS
##       benefit is largely INHERITED from the (real) progression delay -- as in MM maintenance.
## OS is therefore SIMULATED (the paper states this plainly); PFS, covariates and network are real.
## Injected P->D truth is saved for a recovery check. Run: Rscript R/build_ndmm_multistate.R
suppressWarnings(suppressMessages({ library(multinma); source("R/sim_functions.R") }))  # build_lifetable
set.seed(20260707)

## ---- covariate coding: x1 = age centred/scaled, x2 = ISS stage III, x3 = CR/VGPR response ----
AGE_C <- 60; AGE_S <- 10
std_age <- function(a) (a - AGE_C) / AGE_S

## ---- injected OS-augmentation truth (clock-forward, months) --------------------------------------
truth_os <- list(
  ## progression vs pre-progression-death split among PFS events: pi = plogis(a0 + a_age x1 + a_iss x2)
  split = c(a0 = 2.0, a_age = -0.15, a_iss = -0.30),      # ~0.85-0.90 progress; older/ISS3 more death
  ## P->D Weibull baseline  log h = cPD + (pPD-1) log u + x'b1PD + gammaPD[trt]
  cPD = -4.5, pPD = 1.2,
  b1PD = c(age = 0.20, iss = 0.40, resp = -0.15),          # prognostic on post-progression death
  gammaPD = c(Pbo = 0.0, Len = -0.12, Thal = -0.08)        # modest direct OS benefit (HR .89/.92)
)
trt_levels <- c("Pbo", "Len", "Thal")

## censoring time beyond each patient's PFS event, from the arm's PFS censoring distribution (reverse
## Kaplan-Meier G(t) = P(C > t)) conditional on C > event time, by inversion; the study horizon when
## the distribution has no mass left. The uniforms come from a separate random stream (seeded by study
## and arm), so the main stream, and with it every other draw in this script, is unchanged.
censor_after <- function(df, horizon) {
  out <- rep(horizon, nrow(df))
  old <- .Random.seed; on.exit(assign(".Random.seed", old, envir = globalenv()))
  for (a in unique(df$arm)) {
    i <- which(df$arm == a)
    set.seed(20261029L + sum(utf8ToInt(paste(df$study[1], a))))
    u <- runif(length(i))
    G <- survival::survfit(survival::Surv(df$pfs_time[i], 1L - df$pfs_event[i]) ~ 1)
    Gt <- stepfun(G$time, c(1, G$surv))
    for (j in seq_along(i)) {
      g0 <- Gt(df$pfs_time[i[j]]); if (g0 <= 0) next
      hit <- which(G$surv <= u[j] * g0)
      if (length(hit)) out[i[j]] <- min(G$time[hit[1]], horizon)
    }
  }
  out
}

## simulate the multistate path for a set of patients given real PFS (pfs_time, pfs_event), covariates
## (x1,x2,x3), treatment label and a per-study OS administrative horizon.
augment_os <- function(df, horizon) {
  n <- nrow(df); tr <- truth_os
  x1 <- df$x1; x2 <- df$x2; x3 <- df$x3
  pi_prog <- plogis(tr$split["a0"] + tr$split["a_age"]*x1 + tr$split["a_iss"]*x2)
  progressed <- df$pfs_event == 1 & (runif(n) < pi_prog)          # PFS event that is a progression
  preprog_death <- df$pfs_event == 1 & !progressed                # PFS event that is a death
  t_prog <- ifelse(progressed, df$pfs_time, NA_real_)
  ## clock-forward P->D: H(td)-H(tp)=E~Exp(1), H(u)=exp(cPD+lp)/pPD * u^pPD
  lpPD <- tr$b1PD["age"]*x1 + tr$b1PD["iss"]*x2 + tr$b1PD["resp"]*x3 + tr$gammaPD[df$trt]
  A_PD <- exp(tr$cPD + lpPD) / tr$pPD
  E <- rexp(n)
  t_death <- rep(NA_real_, n)
  idx <- which(progressed)
  t_death[idx] <- (t_prog[idx]^tr$pPD + E[idx] / A_PD[idx])^(1 / tr$pPD)
  t_death[preprog_death] <- df$pfs_time[preprog_death]           # S->D at the PFS event time
  ## censoring independent of the state, as in the simulation study: each patient has one censoring
  ## time for both endpoints. Stable-censored patients keep their PFS censoring time; a patient with a
  ## PFS event gets one drawn from the arm's PFS censoring distribution conditional on exceeding the
  ## event time. (Following progressors to the study horizon instead would put too many of them in the
  ## OS risk sets and bias the OS Kaplan-Meier curve downward.)
  cens <- ifelse(df$pfs_event == 1, censor_after(df, horizon), df$pfs_time)
  os_time <- ifelse(progressed, pmin(t_death, cens), df$pfs_time)   # stable-censored: OS censored at PFS time
  os_event <- ifelse(progressed, as.integer(t_death <= cens),
               ifelse(preprog_death, 1L, 0L))
  data.frame(study = df$study, arm = df$arm, trt = df$trt, x1 = x1, x2 = x2, x3 = x3,
    t_prog = t_prog, t_death = t_death, progressed = progressed,
    prog_observed = as.integer(progressed),
    pfs_time = df$pfs_time, pfs_event = df$pfs_event,
    os_time = os_time, os_event = os_event, stringsAsFactors = FALSE)
}

## ---- IPD studies (real covariates) --------------------------------------------------------------
ip <- ndmm_ipd
ipd_in <- data.frame(
  study = as.character(ip$studyf), arm = ifelse(as.character(ip$trtf) == "Pbo", 1L, 2L),
  trt = as.character(ip$trtf), x1 = std_age(ip$age), x2 = as.integer(ip$iss_stage3),
  x3 = as.integer(ip$response_cr_vgpr), pfs_time = ip$eventtime, pfs_event = as.integer(ip$status),
  stringsAsFactors = FALSE)
hor_ipd <- tapply(ipd_in$pfs_time, ipd_in$study, max)
ndmm_ipd_st <- do.call(rbind, lapply(split(ipd_in, ipd_in$study),
  function(d) augment_os(d, hor_ipd[[d$study[1]]])))
rownames(ndmm_ipd_st) <- NULL

## ---- AgD studies: assign covariates to reconstructed PFS pseudo-patients from the summaries -------
covs <- as.data.frame(ndmm_agd_covs)
ag <- ndmm_agd
agd_rows <- do.call(rbind, lapply(split(ag, list(ag$studyf, ag$trtf), drop = TRUE), function(d) {
  s <- as.character(d$studyf[1]); tr <- as.character(d$trtf[1]); n <- nrow(d)
  cv <- covs[as.character(covs$studyf) == s & as.character(covs$trtf) == tr, ]
  data.frame(study = s, arm = ifelse(tr == "Pbo", 1L, 2L), trt = tr,
    x1 = std_age(rnorm(n, cv$age_mean, cv$age_sd)),
    x2 = rbinom(n, 1, cv$iss_stage3), x3 = rbinom(n, 1, cv$response_cr_vgpr),
    pfs_time = d$eventtime, pfs_event = as.integer(d$status), stringsAsFactors = FALSE)
}))
hor_agd <- tapply(agd_rows$pfs_time, agd_rows$study, max)
agd_pat <- do.call(rbind, lapply(split(agd_rows, list(agd_rows$study, agd_rows$arm), drop = TRUE),
  function(d) augment_os(d, hor_agd[[d$study[1]]])))
saveRDS(agd_pat, "data/ndmm/ndmm_agd_pat.rds")   # augmented AgD pseudo-patients (for the PPC)
## aggregate AgD to PFS+OS conditional-survival life-tables (grouped-survival, monthly bins with
## a fresh interval-start risk set per bin)
ndmm_agd_lt <- do.call(rbind, lapply(split(agd_pat, list(agd_pat$study, agd_pat$arm), drop = TRUE),
  function(d) build_lifetable(d, interval = 1)))
rownames(ndmm_agd_lt) <- NULL
## per-study covariate summaries (pool arms; randomisation => balanced)
ndmm_agd_cov <- do.call(rbind, lapply(split(agd_pat, agd_pat$study), function(d) data.frame(
  study = d$study[1], mean_x1 = mean(d$x1), sd_x1 = sd(d$x1), prop_x2 = mean(d$x2),
  mean_x3 = mean(d$x3), sd_x3 = sd(d$x3))))

## cor(x1,x3) from IPD for the AgD copula reconstruction
cor13 <- cor(ndmm_ipd_st$x1, ndmm_ipd_st$x3)

dir.create("data/ndmm", showWarnings = FALSE, recursive = TRUE)
saveRDS(ndmm_ipd_st, "data/ndmm/ndmm_ipd_st.rds")
saveRDS(ndmm_agd_lt, "data/ndmm/ndmm_agd_lt.rds")
saveRDS(ndmm_agd_cov, "data/ndmm/ndmm_agd_cov.rds")
saveRDS(list(truth_os = truth_os, trt_levels = trt_levels, cor13 = cor13,
             age_center = AGE_C, age_scale = AGE_S), "data/ndmm/ndmm_meta.rds")

## ---- sanity checks ------------------------------------------------------------------------------
km_med <- function(t, e) { s <- survival::survfit(survival::Surv(t, e) ~ 1)
  m <- summary(s)$table["median"]; if (is.na(m)) max(t) else m }
cat("=== NDMM semi-synthetic multistate dataset ===\n")
cat("IPD:", nrow(ndmm_ipd_st), "patients,", length(unique(ndmm_ipd_st$study)), "studies |",
    "AgD:", nrow(agd_pat), "pseudo-patients,", length(unique(agd_pat$study)), "studies\n\n")
allp <- rbind(ndmm_ipd_st, agd_pat)
tab <- do.call(rbind, lapply(split(allp, list(allp$study, allp$trt), drop = TRUE), function(d) data.frame(
  study = d$study[1], trt = d$trt[1], n = nrow(d),
  medPFS = round(km_med(d$pfs_time, d$pfs_event), 1),
  medOS = round(km_med(d$os_time, d$os_event), 1),
  pct_prog = round(100*mean(d$progressed), 0),
  pct_preprogD = round(100*mean(d$pfs_event==1 & !d$progressed), 0),
  OSevrate = round(mean(d$os_event), 2))))
rownames(tab) <- NULL
print(tab)
cat("\nInjected P->D truth: gammaPD Len =", truth_os$gammaPD["Len"], "(HR",
    round(exp(truth_os$gammaPD["Len"]),2), "), Thal =", truth_os$gammaPD["Thal"],
    "(HR", round(exp(truth_os$gammaPD["Thal"]),2), ")\n")
cat("Saved to data/ndmm/\n")
