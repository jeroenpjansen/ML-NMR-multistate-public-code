## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## ndmm_supplement.R — online-supplement material for the NDMM worked example:
## (1) trial-specific Kaplan-Meier curves (PFS and OS) by arm, and
## (2) a baseline patient-characteristics table by trial and arm.
## PFS is the real (reconstructed) data; OS is the semi-synthetic augmentation (Appendix). Covariate
## x1 is standardized age ((age-60)/10); back-transformed to years here. Run: Rscript R/ndmm_supplement.R
suppressWarnings(suppressMessages(library(survival)))
ipd <- readRDS("data/ndmm/ndmm_ipd_st.rds")
agd <- readRDS("data/ndmm/ndmm_agd_pat.rds")
common <- c("study","arm","trt","x1","x2","x3","pfs_time","pfs_event","os_time","os_event")
dat <- rbind(ipd[, common], agd[, common])
studies <- c("Attal2012","McCarthy2012","Palumbo2014","Jackson2019","Morgan2012")
dtype   <- c(Attal2012="IPD", McCarthy2012="IPD", Palumbo2014="IPD",     # data available for each study
             Jackson2019="AgD", Morgan2012="AgD")
dat$study <- factor(dat$study, levels = studies)
cols <- c(Pbo = "#555555", Len = "#1b9e77", Thal = "#d95f02")

## ---- (1) KM curves with numbers-at-risk: rows = PFS / OS, columns = studies ---------------------
png("paper/figures/fig_ndmm_km.png", width = 1250, height = 660, res = 120)
par(mfrow = c(2, 5), mar = c(6, 4, 2.4, 0.6), oma = c(0,0,0,0))
risk_t <- c(0, 20, 40, 60)
for (ep in c("PFS","OS")) for (s in studies) {
  d <- dat[dat$study == s, ]; tt <- if (ep=="PFS") "pfs" else "os"
  d$time <- d[[paste0(tt,"_time")]]; d$ev <- d[[paste0(tt,"_event")]]
  arms <- sort(unique(as.character(d$trt)))
  plot(NA, xlim = c(0, 78), ylim = c(0,1), xlab = "", ylab = paste(ep, "probability"), xaxt = "n",
       main = sprintf("%s [%s]: %s", s, dtype[s], ep), cex.main = .92)
  axis(1, at = risk_t)   # ticks at the times of the numbers at risk below
  mtext("Months", side = 1, line = 2, cex = .7)
  for (a in arms) { sf <- survfit(Surv(time, ev) ~ 1, data = d[d$trt == a, ])
    lines(c(0, sf$time), c(1, sf$surv), type = "s", col = cols[a], lwd = 2) }   # from (0, 1)
  legend("topright", arms, col = cols[arms], lwd = 2, bty = "n", cex = .8)
  ## numbers at risk, one colour-coded row per arm
  mtext("N at risk", side = 1, line = 3.1, at = 0, adj = 0, cex = .6, font = 3)
  for (i in seq_along(arms)) { a <- arms[i]; ta <- d$time[d$trt == a]
    for (t in risk_t) mtext(sum(ta >= t), side = 1, line = 3.8 + (i-1)*0.85, at = t, cex = .6, col = cols[a]) }
}
dev.off(); cat("Saved paper/figures/fig_ndmm_km.png\n")

## ---- (2) baseline characteristics by trial and arm ----------------------------------------------
med <- function(t,e){ m <- summary(survfit(Surv(t,e)~1))$table["median"]; if (is.na(m)) NA else round(m,0) }
tab <- do.call(rbind, lapply(split(dat, list(dat$study, dat$arm), drop = TRUE), function(d){
  data.frame(Trial = as.character(d$study[1]), Arm = as.character(d$trt[1]), n = nrow(d),
    Age = sprintf("%.0f (%.0f)", mean(d$x1*10+60), sd(d$x1*10+60)),
    ISS3 = sprintf("%.0f%%", 100*mean(d$x2)), Resp = sprintf("%.0f%%", 100*mean(d$x3)),
    PFSev = sprintf("%.0f%%", 100*mean(d$pfs_event)), OSev = sprintf("%.0f%%", 100*mean(d$os_event)),
    medPFS = med(d$pfs_time,d$pfs_event), medOS = med(d$os_time,d$os_event)) }))
tab <- tab[order(match(tab$Trial, studies), tab$Arm), ]; rownames(tab) <- NULL
cat("=== Baseline characteristics by trial and arm ===\n"); print(tab, row.names = FALSE)
## emit LaTeX rows for pasting
cat("\n--- LaTeX rows ---\n")
for (i in seq_len(nrow(tab))) with(tab[i,],
  cat(sprintf("%s & %s & %d & %s & %s & %s & %s & %s & %s & %s\\\\\n",
      Trial, Arm, n, Age, ISS3, Resp, PFSev, OSev, medPFS, medOS)))
