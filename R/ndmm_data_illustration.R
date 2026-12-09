## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## ndmm_data_illustration.R — supplement tables illustrating the two data modalities that enter the
## joint likelihood:
##   Table (tab:ipd): individual participant data (IPD) records.
##   Table (tab:agd): aggregate data (AgD) — (a) the covariate summaries used in the analysis
##                    and (b) the reconstructed conditional-survival life-table counts.
## Writes paper/data_illustration.tex (\input from the supplement). Run: Rscript R/ndmm_data_illustration.R
ipd <- readRDS("data/ndmm/ndmm_ipd_st.rds")
cov <- readRDS("data/ndmm/ndmm_agd_cov.rds")
lt  <- readRDS("data/ndmm/ndmm_agd_lt.rds")
studies <- c("Attal2012","McCarthy2012","Palumbo2014","Jackson2019","Morgan2012")
yn <- function(z) ifelse(z==1,"yes","no")
age <- function(x1) round(x1*10 + 60)
out <- file("paper/data_illustration.tex","w"); w <- function(...) cat(..., "\n", file=out, sep="")

## ================= Table 5: individual participant data (IPD) =================
w("\\begin{table}[htbp]\\centering\\footnotesize\\setlength{\\tabcolsep}{4pt}")
w("\\caption{Individual participant data (IPD), illustrative excerpt (McCarthy2012): one record per patient,")
w("with covariates, event/censoring times, and whether the stable-state exit was progression or")
w("pre-progression death.}")
w("\\label{tab:ipd}")
w("\\begin{tabular}{llcccccccc}\\toprule")
w("Study & Arm & Age & ISS-III & ASCT resp. & PFS (mo) & PFS event & OS (mo) & OS event & Stable exit\\\\\\midrule")
d <- ipd[ipd$study=="McCarthy2012" | ipd$study==2, ]
if (nrow(d)==0) d <- ipd[ipd$trt %in% c("Len","Pbo"), ]
## three lenalidomide and three placebo records, one of them a pre-progression death
pre <- d[d$pfs_event == 1 & !d$progressed, ]
ex <- rbind(head(d[d$trt=="Len",],3), head(d[d$trt=="Pbo",],2), head(pre[pre$trt=="Pbo",],1))
for (i in seq_len(nrow(ex))) with(ex[i,],
  w("McCarthy2012 & ",trt," & ",age(x1)," & ",yn(x2)," & ",yn(x3),
    " & ",sprintf("%.1f",pfs_time)," & ",pfs_event," & ",sprintf("%.1f",os_time)," & ",os_event,
    " & ",ifelse(pfs_event==1 & progressed==1,"progression",ifelse(pfs_event==1,"death","--")),"\\\\"))
w(paste(rep("$\\vdots$",10),collapse=" & "),"\\\\")   # remaining patients and IPD trials
w("\\bottomrule\\end{tabular}\\end{table}")

## ================= Table 6: aggregate data (AgD): (a) characteristics + (b) life-table =========
w("\\begin{table}[htbp]\\centering\\footnotesize")
w("\\caption{Aggregate data (AgD) as used in the analysis. \\textbf{(a)} Baseline covariate summaries,")
w("pooled over arms and computed from the pseudo-patient covariates (Appendix~\\ref{sec:ndmm-data}), from")
w("which a joint covariate distribution is reconstructed by Gaussian copula.")
w("\\textbf{(b)} Reconstructed conditional-survival life-table for an AgD arm (Jackson2019")
w("lenalidomide), for PFS and OS: per interval $[u_m,u_{m'})$, the at-risk count $n^{c}$ and expected")
w("event-free survivors $r^{c}$ that enter the binomial likelihood \\eqref{eq:agdbinom}.}")
w("\\label{tab:agd}")

## ---- (a) reported patient characteristics ----
w("\\textbf{(a) Covariate summaries used in the analysis}\\\\[2pt]")
w("\\begin{tabular}{lccc}\\toprule")
w("Study & Mean age (SD) & \\%\\ ISS-III & \\%\\ response\\\\\\midrule")
for (s in c("Jackson2019","Morgan2012")) { r <- cov[cov$study==s | cov$study==match(s,studies), ]
  if (nrow(r)>=1){ r<-r[1,]
    w(s," & ",age(r$mean_x1)," (",round(r$sd_x1*10,1),") & ",round(100*r$prop_x2),"\\% & ",round(100*r$mean_x3),"\\%\\\\") } }
w("\\bottomrule\\end{tabular}\\\\[10pt]")

## ---- (b) reconstructed conditional-survival life-table (with study/arm identifiers) ----
lifetab <- function(study, arm){
  lj <- lt[(lt$study==study | lt$study==match(study,studies)) & lt$trt==arm, ]
  lj <- lj[order(lj$endpoint, lj$u_start, lj$u_eval), ]            # keep the interval-END eval point
  lj <- lj[!duplicated(paste(lj$endpoint, lj$u_start), fromLast=TRUE), ]  # (max u_eval per interval)
  pf <- lj[lj$endpoint=="PFS", c("u_start","u_eval","n_c","r_c")]
  os <- lj[lj$endpoint=="OS",  c("u_start","u_eval","n_c","r_c")]
  mm <- merge(pf, os, by="u_start", suffixes=c(".pf",".os")); mm[order(mm$u_start), ]
}
w("\\textbf{(b) Reconstructed conditional-survival life-table}\\\\[2pt]")
w("\\begin{tabular}{ll c cc cc}\\toprule")
w("& & & \\multicolumn{2}{c}{PFS} & \\multicolumn{2}{c}{OS}\\\\\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}")
w("Study & Arm & Interval $[u_m,u_{m'})$ (mo) & $n^{c}$ & $r^{c}$ & $n^{c}$ & $r^{c}$\\\\\\midrule")
sa <- data.frame(study="Jackson2019", arm="Len", stringsAsFactors=FALSE)
ncap <- 15L                                            # show the first ncap monthly bins, then vdots
blocks <- lapply(seq_len(nrow(sa)), function(k) head(lifetab(sa$study[k], sa$arm[k]), ncap))
ntot <- sum(sapply(blocks, nrow))
for (k in seq_len(nrow(sa))) { mm <- blocks[[k]]; nb <- nrow(mm)
  for (i in seq_len(nb)) {
    c1 <- if (k==1 && i==1) sprintf("\\multirow{%d}{*}{%s}", ntot, sa$study[k]) else ""
    c2 <- if (i==1)         sprintf("\\multirow{%d}{*}{%s}", nb, sa$arm[k])    else ""
    with(mm[i,],
      w(c1," & ",c2," & $[",round(u_start),",",round(u_eval.pf),")$ & ",
        n_c.pf," & ",r_c.pf," & ",n_c.os," & ",r_c.os,"\\\\")) }
  if (k < nrow(sa)) w("\\cmidrule(l){2-7}") }
w(paste(rep("$\\vdots$",7),collapse=" & "),"\\\\")    # remaining months, arms and AgD studies
w("\\bottomrule\\end{tabular}\\end{table}")
close(out); cat("wrote paper/data_illustration.tex\n")
