## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## build_summary_tables.R — assemble the three supplement summary tables (3 baseline-form models x 3
## target populations x t=12/24/48 mo) from data/ndmm/summ_<model>.rds, writing LaTeX sideways tables
## to paper/summary_tables.tex (\input from the supplement). Order: S->P HR, OS HR, then absolute
## outcomes. Run after the three R/ndmm_baseline_figs.R runs have produced the summary files.
mkeys <- c("weibull","fp2","mspline"); mlab <- c(weibull="Weibull", fp2="FP2", mspline="M-spline")
A <- do.call(rbind, lapply(mkeys, function(m) transform(readRDS(sprintf("data/ndmm/summ_%s.rds",m))$abs, mk=m)))
H <- do.call(rbind, lapply(mkeys, function(m) transform(readRDS(sprintf("data/ndmm/summ_%s.rds",m))$hr,  mk=m)))
## the posterior draws behind the summaries, as recorded by R/ndmm_baseline_figs.R (the same for all three forms)
nd <- unique(t(sapply(mkeys, function(m) unlist(readRDS(sprintf("data/ndmm/summ_%s.rds",m))[c("nd","n_draws")]))))
stopifnot(nrow(nd) == 1)
draws_txt <- if (nd[1] == nd[2]) sprintf("all %d posterior draws", nd[1]) else sprintf("%d of the %d posterior draws", nd[1], nd[2])
pops <- c("Favorable","Intermediate","Unfavorable"); tts <- c(12,24,48)
ci  <- function(m,lo,hi) sprintf("$%.2f$ [$%.2f$, $%.2f$]", m, lo, hi)   # for HR tables (roomy)
ciC <- function(m,lo,hi) sprintf("$%.2f$ [$%.2f$,$%.2f$]", m, lo, hi)     # compact, for the 9-col abs table
out <- file("paper/summary_tables.tex","w"); w <- function(...) cat(..., "\n", file=out, sep="")

## ---- HR tables (S->P and OS): conditional & marginal, Len & Thal vs placebo, median [95% CrI] ----
hr_table <- function(cols, lab, tag){
  w("\\begin{sidewaystable}\\centering\\scriptsize\\setlength{\\tabcolsep}{5pt}")
  w(sprintf("\\caption{%s hazard ratio versus placebo, conditional and marginal, by treatment, target",lab))
  w("population, and S$\\to$P baseline form, at 12, 24 and 48 months. Posterior median [95\\% CrI] from")
  w(draws_txt, ".}")
  w(sprintf("\\label{tab:%s}",tag))
  w("\\begin{tabular}{llr cccc}\\toprule")
  w(" & & & \\multicolumn{2}{c}{Lenalidomide} & \\multicolumn{2}{c}{Thalidomide}\\\\")
  w("\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}")
  w("Model & Pop.\\ & $u$ & conditional & marginal & conditional & marginal\\\\\\midrule")
  for(m in mkeys){ first_m<-TRUE
    for(p in pops){ first_p<-TRUE
      for(t in tts){
        g<-function(k) H[H$mk==m & H$pop==p & H$t==t & H$trt==k,]
        ln<-g("Len"); th<-g("Thal")
        c1<-if(first_m){sprintf("\\multirow{9}{*}{%s}",mlab[m])}else{""}
        c2<-if(first_p){sprintf("\\multirow{3}{*}{%s}",p)}else{""}
        w(c1," & ",c2," & ",t," & ",ci(ln[[cols[1]]],ln[[cols[2]]],ln[[cols[3]]]),
          " & ",ci(ln[[cols[4]]],ln[[cols[5]]],ln[[cols[6]]]),
          " & ",ci(th[[cols[1]]],th[[cols[2]]],th[[cols[3]]]),
          " & ",ci(th[[cols[4]]],th[[cols[5]]],th[[cols[6]]]),"\\\\")
        first_m<-FALSE; first_p<-FALSE }
      if(p!="Unfavorable") w("\\cmidrule(l){2-7}") }
    if(m!="mspline") w("\\midrule") }
  w("\\bottomrule\\end{tabular}\\end{sidewaystable}")
}
hr_table(c("spc","spc_lo","spc_hi","spm","spm_lo","spm_hi"), "Stable$\\to$progression", "summ-sphr")
hr_table(c("pdc","pdc_lo","pdc_hi","pdm","pdm_lo","pdm_hi"), "Progression$\\to$death",  "summ-pdhr")
hr_table(c("osc","osc_lo","osc_hi","osm","osm_lo","osm_hi"), "Overall-survival",        "summ-oshr")

## ---- Table: marginal PFS / OS / % progressed with 95% CrI ----
w("\\begin{sidewaystable}\\centering\\scriptsize\\setlength{\\tabcolsep}{2.5pt}")
w("\\caption{Marginal (population-average) progression-free survival (PFS), overall survival (OS), and")
w("probability of being alive and progressed (Prog., OS $-$ PFS) by treatment, target population, and S$\\to$P")
w("baseline form, at 12, 24 and 48 months. Posterior median [95\\% CrI] from ", draws_txt, ".}")
w("\\label{tab:summ-abs}")
w("\\begin{tabular}{llr *{9}{c}}\\toprule")
w(" & & & \\multicolumn{3}{c}{Placebo} & \\multicolumn{3}{c}{Lenalidomide} & \\multicolumn{3}{c}{Thalidomide}\\\\")
w("\\cmidrule(lr){4-6}\\cmidrule(lr){7-9}\\cmidrule(lr){10-12}")
w("Model & Pop.\\ & $u$ & PFS & OS & Prog. & PFS & OS & Prog. & PFS & OS & Prog.\\\\\\midrule")
for(m in mkeys){ first_m<-TRUE
  for(p in pops){ first_p<-TRUE
    for(t in tts){
      g<-function(k) A[A$mk==m & A$pop==p & A$t==t & A$trt==k,]
      pb<-g("Pbo"); ln<-g("Len"); th<-g("Thal")
      c1<-if(first_m){sprintf("\\multirow{9}{*}{%s}",mlab[m])}else{""}
      c2<-if(first_p){sprintf("\\multirow{3}{*}{%s}",p)}else{""}
      w(c1," & ",c2," & ",t,
        " & ",ciC(pb$pfs,pb$pfs_lo,pb$pfs_hi)," & ",ciC(pb$os,pb$os_lo,pb$os_hi)," & ",ciC(pb$prog,pb$prog_lo,pb$prog_hi),
        " & ",ciC(ln$pfs,ln$pfs_lo,ln$pfs_hi)," & ",ciC(ln$os,ln$os_lo,ln$os_hi)," & ",ciC(ln$prog,ln$prog_lo,ln$prog_hi),
        " & ",ciC(th$pfs,th$pfs_lo,th$pfs_hi)," & ",ciC(th$os,th$os_lo,th$os_hi)," & ",ciC(th$prog,th$prog_lo,th$prog_hi),"\\\\")
      first_m<-FALSE; first_p<-FALSE }
    if(p!="Unfavorable") w("\\cmidrule(l){2-12}") }
  if(m!="mspline") w("\\midrule") }
w("\\bottomrule\\end{tabular}\\end{sidewaystable}")
close(out); cat("wrote paper/summary_tables.tex\n")

## numbers quoted in the prose of Appendix I (intermediate population, conditional S->P HR)
iq <- function(trt, t) H[H$pop == "Intermediate" & H$trt == trt & H$t == t, ]
cat(sprintf("Appendix I text: lenalidomide conditional S->P HR across baseline forms, intermediate population: %.2f-%.2f at 12 months, %.2f-%.2f at 48\n",
            min(iq("Len", 12)$spc), max(iq("Len", 12)$spc), min(iq("Len", 48)$spc), max(iq("Len", 48)$spc)))
x <- iq("Thal", 48); x <- x[match(mkeys, x$mk), ]
cat(sprintf("Appendix I text: thalidomide conditional S->P HR at 48 months, intermediate population: %s (%s)\n",
            paste(sprintf("%.2f", x$spc), collapse = ", "), paste(mlab[x$mk], collapse = ", ")))
