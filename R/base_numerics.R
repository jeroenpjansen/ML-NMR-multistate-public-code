## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## base_numerics.R -- the two numerical building blocks of the alternative S->P baselines, in base R, so
## that the fits and figures need neither statmod nor splines2. Sourced by R/fit_ndmm_baselines.R and
## R/compare_ndmm_baselines.R.

## Gauss-Legendre rule on [-1, 1] by the Golub-Welsch eigen-decomposition; the same nodes and weights as
## statmod::gauss.quad(n, kind = "legendre"), exact for polynomials up to degree 2n - 1
gauss_legendre <- function(n) {
  k <- seq_len(n - 1); b <- k / sqrt(4 * k^2 - 1)
  J <- matrix(0, n, n); J[cbind(k, k + 1)] <- b; J[cbind(k + 1, k)] <- b
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(nodes = e$values[o], weights = 2 * e$vectors[1, o]^2)
}

## degree-3 M-spline basis with intercept on [bk[1], bk[2]] with interior knots iknots: B-splines rescaled
## to integrate to one, as splines2::mSpline(x, knots = iknots, degree = 3, Boundary.knots = bk,
## intercept = TRUE)
mspline_basis <- function(x, iknots, bk) {
  k <- 4; t <- c(rep(bk[1], k), iknots, rep(bk[2], k))
  B <- splines::splineDesign(t, x, ord = k, outer.ok = TRUE); l <- seq_len(ncol(B))
  sweep(B, 2, k / (t[l + k] - t[l]), `*`)
}
