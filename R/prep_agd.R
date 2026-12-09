## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## prep_agd.R — build the AgD portion of the Stan data for the full ML-NMR-MS model.
## For each AgD arm: reconstruct the joint covariate distribution from reported summaries
## (Gaussian copula: correlated x1,x3 with borrowed correlation; independent binary x2),
## draw Ntilde quasi-Monte-Carlo (Sobol') integration points, and index the life-table
## onto a common monthly occupancy grid.
suppressWarnings(suppressMessages(library(randtoolbox)))

## Reconstruct Ntilde Sobol integration points for one AgD arm from its covariate summary.
## summary: list(mean_x1, sd_x1, prop_x2, mean_x3, sd_x3); cor13 = borrowed cor(x1,x3).
make_integration_points <- function(summ, cor13, Ntilde = 64L, seed = 1L) {
  U <- sobol(Ntilde, dim = 3, scrambling = 1, seed = seed)  # Ntilde x 3 in (0,1)
  # correlated standard normals for x1, x3 via Gaussian copula
  Z <- qnorm(U[, 1:2])
  L <- chol(matrix(c(1, cor13, cor13, 1), 2, 2))
  Zc <- Z %*% L
  x1 <- Zc[, 1] * summ$sd_x1 + summ$mean_x1
  x3 <- Zc[, 2] * summ$sd_x3 + summ$mean_x3
  x2 <- as.numeric(U[, 3] < summ$prop_x2)   # binary, independent (matches DGM)
  cbind(x1 = x1, x2 = x2, x3 = x3)
}

if (!exists("trt_levels")) trt_levels <- c("A","B","C","D")   # caller may set a different network

## Build the full Stan data list combining IPD (studies with IPD) and AgD (life-table) parts.
## ipd: virtual IPD rows for IPD studies only. agd_lt: life-table. agd_cov: covariate summaries.
prep_full_standata <- function(ipd, agd_lt, agd_cov, cor13, Ntilde = 64L) {
  source("R/prep_ipd.R", local = TRUE)
  Jtot <- length(unique(c(ipd$study, agd_lt$study)))   # total studies (IPD + AgD)
  # ---- IPD part ----
  ipd_part <- prep_ipd_standata(ipd)
  # use actual study ids as baseline indices (IPD studies must be 1..) and set total J
  ipd_part$study <- as.integer(ipd$study[order(ipd$study, ipd$arm)])
  ipd_part$J <- Jtot

  # ---- AgD arms ----
  agd_lt$armkey <- paste(agd_lt$study, agd_lt$arm, sep = "_")
  arms <- unique(agd_lt[, c("study","arm","trt","armkey")])
  arms <- arms[order(arms$study, arms$arm), ]
  n_arms <- nrow(arms)

  # common monthly occupancy grid 0..Tmax
  Tmax <- ceiling(max(agd_lt$u_eval))
  grid <- 0:Tmax
  n_grid <- length(grid)

  # integration points per arm
  Xtilde <- array(0, dim = c(n_arms, Ntilde, 3))
  agd_study <- integer(n_arms); agd_trt <- integer(n_arms)
  for (a in seq_len(n_arms)) {
    s <- arms$study[a]
    summ <- agd_cov[agd_cov$study == s, ]
    Xtilde[a, , ] <- make_integration_points(
      list(mean_x1 = summ$mean_x1, sd_x1 = summ$sd_x1, prop_x2 = summ$prop_x2,
           mean_x3 = summ$mean_x3, sd_x3 = summ$sd_x3),
      cor13 = cor13, Ntilde = Ntilde, seed = 100 + a)
    agd_study[a] <- s
    agd_trt[a]   <- match(arms$trt[a], trt_levels)
  }

  # life-table rows -> arm index + grid indices (+1 for Stan 1-based; grid time g maps to index g+1)
  arm_index <- match(agd_lt$armkey, arms$armkey)
  idx_start <- match(agd_lt$u_start, grid)
  idx_eval  <- match(agd_lt$u_eval,  grid)
  stopifnot(!anyNA(idx_start), !anyNA(idx_eval))
  endpoint  <- ifelse(agd_lt$endpoint == "PFS", 1L, 2L)

  c(ipd_part, list(
    # AgD dims
    n_agd_arms = n_arms,
    Ntilde = Ntilde,
    n_grid = n_grid,
    grid = as.numeric(grid),
    agd_study = as.integer(agd_study),
    agd_trt = as.integer(agd_trt),
    Xtilde = Xtilde,
    n_lt = nrow(agd_lt),
    lt_arm = as.integer(arm_index),
    lt_endpoint = as.integer(endpoint),
    lt_idx_start = as.integer(idx_start),
    lt_idx_eval = as.integer(idx_eval),
    lt_n = as.integer(agd_lt$n_c),
    lt_r = as.integer(agd_lt$r_c)
  ))
}
