## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## ndmm_agd_loglik.R -- pointwise log-likelihood of every aggregate life-table row, PFS and OS rows
## separately, for the three NDMM fits (Weibull, FP2, M-spline), recomputed from the SAVED posterior
## draws: no refit. Each model's aggregate-likelihood code is lifted unchanged from its model block into
## a generated-quantities program run with rstan::gqs, so the model code printed in the supplement is
## unchanged. Each endpoint's binomial likelihood is exact for that endpoint, so leave-one-out on the
## PFS rows alone, or on the OS rows alone, does not count their shared information twice; adding the two
## would (Section 2.3.3).
##   data/ndmm/loglik_agd_<model>.rds   draws x rows, model = weibull, fp2, mspline
##   data/ndmm/agd_rows.rds             one line per row: arm, study, treatment, endpoint (PFS or OS)
## Checks: for each fit, the model's own log density at saved draws, given the data rebuilt here, must
## reproduce the fit's lp__, so these are the data it was fitted to (IPD and aggregate); for the Weibull
## fit, the aggregate rows of one draw are also recomputed in R.
## Run: Rscript R/ndmm_agd_loglik.R   (then Rscript R/compare_ndmm_baselines.R, which reads the output)
suppressWarnings(suppressMessages({ library(rstan); source("R/base_numerics.R")
  trt_levels <- c("Pbo","Len","Thal"); source("R/prep_ipd.R"); source("R/prep_agd.R") }))
rstan_options(auto_write = TRUE)
studies <- c("Attal2012","McCarthy2012","Palumbo2014","Jackson2019","Morgan2012")
model_file <- c(weibull = "stan/mlnmr_multistate_ndmm.stan", fp2 = "stan/mlnmr_multistate_ndmm_fp2.stan",
                mspline = "stan/mlnmr_multistate_ndmm_mspline.stan")
fit_file <- c(weibull = "data/ndmm/fit_ndmm.rds", fp2 = "data/ndmm/fit_ndmm_fp2.rds",
              mspline = "data/ndmm/fit_ndmm_mspline.rds")

## ---- Stan data, as fit_ndmm_main.R and fit_ndmm_baselines.R build it (Ntilde = 32, n_q = 15) ----
ndmm_standata <- function(which, Ntilde = 32L, n_q = 15L) {
  ipd <- readRDS("data/ndmm/ndmm_ipd_st.rds"); lt <- readRDS("data/ndmm/ndmm_agd_lt.rds")
  cov <- readRDS("data/ndmm/ndmm_agd_cov.rds"); meta <- readRDS("data/ndmm/ndmm_meta.rds")
  for (dn in c("ipd","lt","cov")) { d <- get(dn); if (is.character(d$study)) d$study <- match(d$study, studies); assign(dn, d) }
  sd <- prep_full_standata(ipd, lt, cov, meta$cor13, Ntilde = Ntilde)
  if (which == "weibull") return(sd)
  ## Gauss-Legendre nodes and weights on (0, t1_i) for the IPD S->P cumulative hazard
  gl <- gauss_legendre(n_q); t1 <- sd$t1; N <- sd$N
  qu <- matrix(0, N, n_q); qw <- matrix(0, N, n_q)
  for (i in seq_len(N)) { half <- t1[i]/2; qu[i,] <- half*(gl$nodes + 1); qw[i,] <- gl$weights*half }
  sd$n_q <- n_q; sd$qu <- qu; sd$qw <- qw
  if (which == "fp2") { sd$p1 <- 0; sd$p2 <- 1; return(sd) }
  ## M-spline basis (degree 3), boundary [0, tmax], internal knots at S->P event-time quantiles
  grid <- sd$grid; n_grid <- sd$n_grid
  mid <- numeric(n_grid); mid[1] <- grid[1]
  for (m in 2:n_grid) mid[m] <- (grid[m] + grid[m-1])/2
  tmax <- max(c(t1, grid)); ev <- t1[sd$eventS == 1]
  iknots <- as.numeric(quantile(ev, c(1/3, 2/3)))
  msp <- function(x) mspline_basis(pmax(x, 1e-8), iknots, c(0, tmax))
  L <- ncol(msp(1)); Mq <- array(0, c(N, n_q, L)); for (i in seq_len(N)) Mq[i,,] <- msp(qu[i,])
  sd$L <- L; sd$Mq <- Mq; sd$Mt1 <- msp(t1); sd$Mmid <- msp(mid)
  sd
}

## ---- a generated-quantities program from a model file: its own aggregate-likelihood code, with each
## row's binomial term stored instead of added to the target, after any generated quantities it has ----
gq_program <- function(file) {
  code <- readLines(file)
  ms <- grep("^model \\{", code); me <- ms + which(code[(ms + 1):length(code)] == "}")[1]
  ags <- ms - 1 + grep("^  if \\(n_agd_arms > 0\\) \\{", code[ms:me])
  stopifnot(length(ms) == 1, length(ags) == 1)
  agd <- code[ags:(me - 1)]
  term <- "target += binomial_lpmf(lt_r[l] | lt_n[l], p);"
  hit <- grep(term, agd, fixed = TRUE); stopifnot(length(hit) == 1)
  agd[hit] <- sub("target += ", "log_lik_agd[l] = ", agd[hit], fixed = TRUE)
  gs <- grep("^generated quantities \\{", code)
  old <- if (length(gs)) { ge <- gs + which(code[(gs + 1):length(code)] == "}")[1]; code[(gs + 1):(ge - 1)] } else character(0)
  paste(c(code[seq_len(ms - 1)], "generated quantities {",
          "  vector[n_lt] log_lik_agd;   // each aggregate life-table row", old, agd, "}"), collapse = "\n")
}

## ---- the Weibull aggregate rows of one draw in R, for the check ---------------------------------
pstep_r <- function(S, P, hSP, hSD, hPD, dt) {
  eS <- exp(-(hSP + hSD)*dt); eP <- exp(-hPD*dt); den <- hPD - hSP - hSD; x <- den*dt
  ifelse(abs(x) < 1e-4, P*eP + S*hSP*dt*eS*(1 - x/2 + x^2/6), P*eP - S*hSP*eS*expm1(-x)/den)
}
agd_loglik_weibull <- function(dr, sd) {
  g <- function(nm, dims) array(dr[grep(paste0("^", nm, "\\["), names(dr))], dims)   # column-major, as Stan
  J <- sd$J; K <- sd$K; Q <- sd$Q
  c_base <- g("c_base", c(J, 3)); v <- exp(g("logv", c(J, 2))); beta1 <- g("beta1", c(Q, 3)); beta2SP <- g("beta2SP", Q)
  gSP <- c(0, g("gamma_SP", K - 1)); gSPt <- c(0, g("gamma_SPt", K - 1)); gPD <- c(0, g("gamma_PD", K - 1))
  Sbar <- Pbar <- matrix(0, sd$n_agd_arms, sd$n_grid)
  for (a in seq_len(sd$n_agd_arms)) {
    j <- sd$agd_study[a]; k <- sd$agd_trt[a]; Xa <- matrix(sd$Xtilde[a, , ], sd$Ntilde, Q)
    offSP <- drop(Xa %*% beta1[, 1]) + gSP[k] + (k != 1) * drop(Xa %*% beta2SP)
    offSD <- drop(Xa %*% beta1[, 2]); offPD <- drop(Xa %*% beta1[, 3]) + gPD[k]; vSP <- v[j, 1] + gSPt[k]
    S <- rep(1, sd$Ntilde); P <- rep(0, sd$Ntilde); Sbar[a, 1] <- 1
    for (m in 2:sd$n_grid) {
      dt <- sd$grid[m] - sd$grid[m - 1]; lu <- log((sd$grid[m] + sd$grid[m - 1])/2)
      hSP <- exp(c_base[j, 1] + (vSP - 1)*lu + offSP); hSD <- exp(c_base[j, 2] + (v[j, 2] - 1)*lu + offSD)
      hPD <- exp(c_base[j, 3] + offPD)
      Snew <- S*exp(-(hSP + hSD)*dt); P <- pstep_r(S, P, hSP, hSD, hPD, dt); S <- Snew
      Sbar[a, m] <- mean(S); Pbar[a, m] <- mean(P)
    }
  }
  st <- cbind(sd$lt_arm, sd$lt_idx_start); ev <- cbind(sd$lt_arm, sd$lt_idx_eval)
  p <- ifelse(sd$lt_endpoint == 1, Sbar[ev]/Sbar[st], (Sbar[ev] + Pbar[ev])/(Sbar[st] + Pbar[st]))
  dbinom(sd$lt_r, sd$lt_n, pmin(pmax(p, 1e-12), 1 - 1e-12), log = TRUE)
}

## ---- the check: the model, given the data rebuilt here, reproduces the fit's lp__ at saved draws ----
param_names <- function(file) {   # the names declared in a model's parameters block
  code <- sub("//.*", "", readLines(file)); ps <- grep("^parameters \\{", code)
  pe <- ps + which(code[(ps + 1):length(code)] == "}")[1]
  sub(".*?([A-Za-z_][A-Za-z0-9_]*)\\s*;.*", "\\1", grep(";", code[(ps + 1):(pe - 1)], value = TRUE), perl = TRUE)
}
lp_check <- function(file, sd, fit, n = 20) {
  invisible(capture.output(f0 <- suppressMessages(sampling(stan_model(file), data = sd, chains = 0))))
  pn <- param_names(file); E <- rstan::extract(fit, pars = c(pn, "lp__"), permuted = FALSE)
  draws <- round(seq(1, dim(E)[1] * dim(E)[2], length.out = n))
  max(sapply(draws, function(d) {
    x <- E[(d - 1) %% dim(E)[1] + 1, (d - 1) %/% dim(E)[1] + 1, ]
    pl <- lapply(pn, function(p) { v <- x[grep(paste0("^", p, "(\\[|$)"), names(x))]
      if (length(fit@par_dims[[p]])) array(v, fit@par_dims[[p]]) else v })
    names(pl) <- pn
    abs(log_prob(f0, unconstrain_pars(f0, pl)) - x[["lp__"]]) }))
}

rows <- NULL
for (m in names(model_file)) {
  sd  <- ndmm_standata(m)
  fit <- readRDS(fit_file[m]); dr <- as.matrix(fit)
  mod <- stan_model(model_code = gq_program(model_file[m]), model_name = paste0("agd_loglik_", m))
  gq  <- rstan::gqs(mod, data = sd, draws = dr)
  ll  <- unname(as.matrix(gq, pars = "log_lik_agd"))                  # draws x rows, in draw order
  dev_lp <- lp_check(model_file[m], sd, fit)
  cat(sprintf("check %-7s the model's log density at 20 saved draws against the fit's lp__: largest difference %.1e\n", m, dev_lp))
  dev_r <- if (m == "weibull") max(abs(agd_loglik_weibull(dr[1, ], sd) - ll[1, ])) else 0
  if (m == "weibull") cat(sprintf("check weibull aggregate rows of draw 1 recomputed in R: largest difference %.1e\n", dev_r))
  stopifnot(dev_lp < 1e-6, dev_r < 1e-6)
  saveRDS(ll, sprintf("data/ndmm/loglik_agd_%s.rds", m))
  if (is.null(rows)) rows <- data.frame(arm = sd$lt_arm, study = studies[sd$agd_study[sd$lt_arm]],
                                        trt = trt_levels[sd$agd_trt[sd$lt_arm]],
                                        endpoint = c("PFS", "OS")[sd$lt_endpoint])
  cat(sprintf("%-8s %d draws x %d rows (PFS %d, OS %d)\n", m, nrow(ll), ncol(ll),
              sum(rows$endpoint == "PFS"), sum(rows$endpoint == "OS")))
}
saveRDS(rows, "data/ndmm/agd_rows.rds")
print(table(rows$study, rows$endpoint))
