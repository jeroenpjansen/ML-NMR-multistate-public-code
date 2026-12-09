## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## prep_ipd.R — build the Stan data list for ipd_multistate.stan from virtual IPD.
## Maps the illness-death path to the (t1, eventS, prog, t2, eventP) event structure.

if (!exists("trt_levels")) trt_levels <- c("A","B","C","D")   # caller may set a different network

prep_ipd_standata <- function(ipd) {
  ipd <- ipd[order(ipd$study, ipd$arm), ]
  k <- match(ipd$trt, trt_levels)
  # exit from S (= PFS event): 0 censored, 1 progression, 2 pre-progression death
  eventS <- integer(nrow(ipd))
  eventS[ipd$pfs_event == 1 &  ipd$progressed] <- 1L   # progressed & S-exit observed
  eventS[ipd$pfs_event == 1 & !ipd$progressed] <- 2L   # died pre-progression
  # progression observed => a P sojourn exists
  prog <- as.integer(eventS == 1L)
  t1 <- ipd$pfs_time
  t2 <- ifelse(prog == 1L, ipd$os_time, ipd$pfs_time)  # OS time in P (else unused = t1)
  eventP <- ifelse(prog == 1L, ipd$os_event, 0L)
  # guard: t2 must be >= t1 for progressed individuals
  stopifnot(all(t2[prog == 1L] >= t1[prog == 1L] - 1e-8))
  list(
    N = nrow(ipd),
    J = length(unique(ipd$study)),
    K = length(trt_levels),
    Q = 3L,
    study = as.integer(factor(ipd$study)),
    trt = as.integer(k),
    X = as.matrix(ipd[, c("x1","x2","x3")]),
    t1 = pmax(t1, 1e-6),
    eventS = as.integer(eventS),
    prog = as.integer(prog),
    t2 = pmax(t2, 1e-6),
    eventP = as.integer(eventP)
  )
}
