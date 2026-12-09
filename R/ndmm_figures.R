## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## ndmm_figures.R — evidence-network diagram for the NDMM worked example (Figure 1; self-contained,
## no fit required). The survival/HR/occupancy figures are produced by ndmm_transport_figs.R and
## ndmm_occupancy.R; the posterior predictive check by ndmm_ppc.R. Run: Rscript R/ndmm_figures.R
dir.create("paper/figures", showWarnings = FALSE, recursive = TRUE)
png("paper/figures/fig_ndmm_network.png", width = 620, height = 520, res = 130)
par(mar = c(1,1,2,1))
th  <- c(Pbo = pi/2, Len = pi/2 + 2*pi/3, Thal = pi/2 + 4*pi/3)
pos <- t(sapply(th, function(a) c(cos(a), sin(a))))
plot(NA, xlim = c(-1.4,1.4), ylim = c(-1.4,1.4), axes = FALSE, xlab = "", ylab = "",
     main = "NDMM evidence network")
edges <- list(c("Pbo","Len","IPD x3 + AgD x1"), c("Pbo","Thal","AgD x1"))
for (e in edges) { p1 <- pos[e[1],]; p2 <- pos[e[2],]
  lines(c(p1[1],p2[1]), c(p1[2],p2[2]), lwd = 3, col = "grey55")
  ## label beside the edge, offset outward from the centre of the triangle so the edge does not cross it
  m <- (p1 + p2)/2; n <- m / sqrt(sum(m^2))
  text(m[1] + .12*n[1], m[2] + .12*n[2], e[3], adj = c(if (n[1] < 0) 1 else 0, .5), cex = .7, col = "grey30") }
points(pos, pch = 21, bg = c("#555555","#1b9e77","#d95f02"), cex = 6)
text(pos[,1], pos[,2], rownames(pos), col = "white", font = 2, cex = .9)
dev.off(); cat("Saved fig_ndmm_network.png\n")
