## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## ndmm_baseline_figs.R — generate the results-section figure set (baseline transition hazards,
## PFS/OS survival, hazard ratios, and state occupancy) across the three target populations, for a
## chosen S->P baseline form: Weibull (main), FP2, or M-spline. Only the S->P baseline hazard differs
## between forms; S->D (Weibull) and P->D (exponential) and the time-varying S->P treatment effect
## HR^SP(u)=exp(gSP[k]) u^{gSPt[k]} are common. Figures are written with a per-model suffix.
## Usage:  Rscript R/ndmm_baseline_figs.R <weibull|fp2|mspline> [ND = all posterior draws]
##
## !! This is the AUTHORITATIVE source for the main (weibull, empty-suffix) figure set: it is the only
## !! script drawing both the conditional (solid) and marginal (dashed) curves that the manuscript
## !! captions describe. R/ndmm_transport_figs.R and R/ndmm_occupancy.R overwrite the same filenames
## !! with conditional-only versions, so run this one LAST. It also refreshes data/ndmm/summ_<model>.rds,
## !! which R/build_summary_tables.R keys by target-population name: rename a population and all three
## !! models must be re-run before rebuilding the tables, or rows silently render blank.
suppressWarnings(suppressMessages({ library(rstan)
  trt_levels <- c("Pbo","Len","Thal"); source("R/prep_ipd.R"); source("R/prep_agd.R") }))
args  <- commandArgs(trailingOnly = TRUE); model <- if (length(args)>=1) args[1] else "weibull"
stopifnot(model %in% c("weibull","fp2","mspline"))
fitfile <- c(weibull="data/ndmm/fit_ndmm.rds", fp2="data/ndmm/fit_ndmm_fp2.rds",
             mspline="data/ndmm/fit_ndmm_mspline.rds")[model]
sfx <- if (model=="weibull") "" else paste0("_", model)
post <- rstan::extract(readRDS(fitfile))
ipd  <- readRDS("data/ndmm/ndmm_ipd_st.rds")
## ND draws for every derived summary; the default, all draws, keeps the summaries free of thinning noise,
## so that they agree with the parameter tables (R/build_param_tables.R), which use all draws
ND <- if (length(args) >= 2) as.integer(args[2]) else length(post$lp__)
TRT <- c("Pbo","Len","Thal"); jb <- 2; grid <- seq(1,72,1); u <- grid
sel <- round(seq(1, length(post$lp__), length.out = ND))

## ---- reconstruct the parameter pieces (variant fits store reduced parameter sets) ---------------
appK <- function(g) if (is.null(dim(g))) c(0,g) else cbind(0, g)
gSP  <- if (!is.null(post$gSP))  post$gSP  else appK(post$gamma_SP)
gSPt <- if (!is.null(post$gSPt)) post$gSPt else appK(post$gamma_SPt)
gPD  <- if (!is.null(post$gPD))  post$gPD  else appK(post$gamma_PD)
vSD  <- if (model=="weibull") post$v[,,2] else exp(post$logv_SD)               # [D,J]
## grid interval midpoints (matching the occupancy recursion: up starts at 0)
mid <- (c(0, grid[-length(grid)]) + grid)/2; lu <- log(mid)
## M-spline basis at midpoints (same knots as the fit). msp() reproduces splines2::mSpline(x, knots,
## degree = 3, Boundary.knots, intercept = TRUE), which the fit used, from base R's B-splines:
## M_l = k B_l / (t_{l+k} - t_l) with order k = 4 on the clamped knot sequence t
msp <- function(x, iknots, bk) { k <- 4; t <- c(rep(bk[1], k), iknots, rep(bk[2], k))
  B <- splines::splineDesign(t, x, ord = k, outer.ok = TRUE); l <- seq_len(ncol(B))
  sweep(B, 2, k / (t[l + k] - t[l]), `*`) }
if (model=="mspline") {
  studies<-c("Attal2012","McCarthy2012","Palumbo2014","Jackson2019","Morgan2012")
  ip<-ipd; lt<-readRDS("data/ndmm/ndmm_agd_lt.rds"); cov<-readRDS("data/ndmm/ndmm_agd_cov.rds")
  meta<-readRDS("data/ndmm/ndmm_meta.rds")
  for(dn in c("ip","lt","cov")){d<-get(dn); if(is.character(d$study)) d$study<-match(d$study,studies); assign(dn,d)}
  sd0<-prep_full_standata(ip,lt,cov,meta$cor13,Ntilde=8L)
  tmax<-max(c(sd0$t1,grid)); ev<-sd0$t1[sd0$eventS==1]; iknots<-as.numeric(quantile(ev,c(1/3,2/3)))
  Mmid<-msp(mid,iknots,c(0,tmax)); Mgrid<-msp(grid,iknots,c(0,tmax)) # n_grid x L, at midpoints / grid points
}
## S->P log-shape term T(t) at times tt for one draw d, treatment k (baseline shape + time-varying
## treatment); M is the M-spline basis at tt
sp_shape <- function(d,k,tt,M) { lt <- log(tt)
  if (model=="weibull") (post$v[d,jb,1] + gSPt[d,k] - 1)*lt
  else if (model=="fp2") post$a_SP[d,jb,1]*lt + post$a_SP[d,jb,2]*tt + gSPt[d,k]*lt
  else log(as.numeric(M %*% post$w_SP[d,])) + gSPt[d,k]*lt
}

## occupancy for one draw; returns PFS,OS and occupancy-weighted marginal S->P,P->D hazards
occ_ext <- function(Xm,d,k){ active<-as.integer(k!=1)
  oS<-as.numeric(Xm%*%post$beta1[d,,1]+active*(Xm%*%post$beta2SP[d,])+gSP[d,k])
  oD<-as.numeric(Xm%*%post$beta1[d,,2]); oP<-as.numeric(Xm%*%post$beta1[d,,3]+gPD[d,k])
  Tsp<-sp_shape(d,k,mid,if(model=="mspline") Mmid); Tu<-sp_shape(d,k,grid,if(model=="mspline") Mgrid)
  n<-nrow(Xm); S<-rep(1,n);P<-rep(0,n);up<-0
  Sb<-Pb<-hSPb<-hSDb<-hPDb<-numeric(length(grid))
  for(m in seq_along(grid)){uu<-grid[m];dt<-uu-up
    hS<-exp(post$c_base[d,jb,1]+Tsp[m]+oS); hD<-exp(post$c_base[d,jb,2]+(vSD[d,jb]-1)*lu[m]+oD)
    hP<-exp(post$c_base[d,jb,3]+oP)
    ## progressed-state step as in the Stan pstep(): series near the removable singularity
    eS<-exp(-(hS+hD)*dt);eD<-exp(-hP*dt);den<-hP-hS-hD;xs<-den*dt;Sn<-S*eS;Pn<-P*eD-S*hS*eS*expm1(-xs)/den
    sg<-abs(xs)<1e-4;if(any(sg))Pn[sg]<-(P*eD+S*hS*dt*eS*(1-xs/2+xs^2/6))[sg]
    S<-Sn;P<-Pn;up<-uu; Sb[m]<-mean(S);Pb[m]<-mean(P)
    ## marginal (occupancy-weighted) hazards at u = uu, the time the conditional ones are evaluated at:
    ## the intensities at uu weighted by the occupancy at uu (hS, hD above belong to the midpoint uu - 0.5)
    hSu<-exp(post$c_base[d,jb,1]+Tu[m]+oS); hDu<-exp(post$c_base[d,jb,2]+(vSD[d,jb]-1)*log(uu)+oD)
    hSPb[m]<-sum(hSu*S)/sum(S); hSDb[m]<-sum(hDu*S)/sum(S)  # marginal S->P, S->D
    hPDb[m]<-if(sum(P)>1e-9) sum(hP*P)/sum(P) else NA}     # marginal P->D (among progressed; constant intensity)
  list(PFS=Sb,OS=Sb+Pb,hSP=hSPb,hSD=hSDb,hPD=hPDb)}
haz<-function(S){lS<--log(pmax(S,1e-12));c(NA,diff(lS)/diff(grid))}
qb<-function(M) t(apply(M,2,quantile,c(.5,.025,.975),na.rm=TRUE))

mk_pop<-function(am,as_,iss,rsp,n=1200){set.seed(11);data.frame(x1=rnorm(n,am,as_),x2=rbinom(n,1,iss),x3=rbinom(n,1,rsp))}
pops<-list("Favorable"=mk_pop(-0.7,0.6,0.05,0.85),
           "Intermediate"=ipd[ipd$study=="McCarthy2012",c("x1","x2","x3")],
           "Unfavorable"=mk_pop(0.7,0.6,0.40,0.55))
cols<-c(Pbo="#555555",Len="#1b9e77",Thal="#d95f02"); tcol<-c(Len="#1b9e77",Thal="#d95f02")
xbar_pop<-lapply(pops,function(P) colMeans(P[,c("x1","x2","x3")]))

store<-list()
for(pn in names(pops)){ Xm<-as.matrix(pops[[pn]][,c("x1","x2","x3")]); Xb<-matrix(xbar_pop[[pn]],1,3); store[[pn]]<-list()
  for(k in 1:3){ PF<-OS<-HSP<-HSD<-HPD<-PFc<-OSc<-Sm<-Pm<-Dm<-matrix(NA,ND,length(grid))
    for(ii in seq_along(sel)){d<-sel[ii]; o<-occ_ext(Xm,d,k); oc<-occ_ext(Xb,d,k)
      PF[ii,]<-o$PFS;OS[ii,]<-o$OS;HSP[ii,]<-o$hSP;HSD[ii,]<-o$hSD;HPD[ii,]<-o$hPD;PFc[ii,]<-oc$PFS;OSc[ii,]<-oc$OS
      Sm[ii,]<-o$PFS;Pm[ii,]<-o$OS-o$PFS;Dm[ii,]<-1-o$OS}
    store[[pn]][[TRT[k]]]<-list(PFS=PF,OS=OS,hSP=HSP,hSD=HSD,hPD=HPD,PFSc=PFc,OSc=OSc,
                                Sq=qb(Sm),Pq=qb(Pm),Dq=qb(Dm))}
  cat("computed",pn,"\n")}

## ---------- Figure: baseline placebo transition hazards (S->P/S->D/P->D x pops) ----------
haz_base<-function(xb,r){
  if(r==1){ if(model=="weibull") exp(sapply(u,function(uu) post$c_base[sel,jb,1]+(post$v[sel,jb,1]-1)*log(uu)+as.numeric(post$beta1[sel,,1]%*%xb)))
    else if(model=="fp2") exp(sapply(u,function(uu) post$c_base[sel,jb,1]+post$a_SP[sel,jb,1]*log(uu)+post$a_SP[sel,jb,2]*uu+as.numeric(post$beta1[sel,,1]%*%xb)))
    else { Mu<-msp(u,iknots,c(0,tmax))
      t(sapply(sel,function(d) as.numeric(Mu%*%post$w_SP[d,])*exp(post$c_base[d,jb,1]+as.numeric(post$beta1[d,,1]%*%xb)))) } }
  else if(r==2) exp(sapply(u,function(uu) post$c_base[sel,jb,2]+(vSD[sel,jb]-1)*log(uu)+as.numeric(post$beta1[sel,,2]%*%xb)))
  else exp(sapply(u,function(uu) post$c_base[sel,jb,3]+as.numeric(post$beta1[sel,,3]%*%xb))) }
## conditional (placebo hazard at the population-mean covariates) AND marginal (occupancy-weighted
## population-average placebo hazard) per transition x population.
rlab<-c("S %->% P","S %->% D","P %->% D"); rc<-c("#d95f02","#7570b3","#1b6ca8"); mkey<-c("hSP","hSD","hPD")
qC<-qM<-list()
for(r in 1:3){
  qC[[r]]<-lapply(names(pops),function(pn) qb(haz_base(xbar_pop[[pn]],r))); names(qC[[r]])<-names(pops)
  qM[[r]]<-lapply(names(pops),function(pn) qb(store[[pn]][["Pbo"]][[mkey[r]]])); names(qM[[r]])<-names(pops)
}
rowmax<-sapply(1:3,function(r) max(sapply(names(pops),function(pn)
  max(qC[[r]][[pn]][,3], qM[[r]][[pn]][,3], na.rm=TRUE))))
png(sprintf("paper/figures/fig_ndmm_baseline_pops%s.png",sfx),width=1150,height=1020,res=125);par(mfrow=c(3,3),mar=c(4.2,4.4,2.6,1))
for(r in 1:3) for(pn in names(pops)){ qc<-qC[[r]][[pn]]; qm<-qM[[r]][[pn]]; okm<-!is.na(qm[,1])
  plot(NA,xlim=c(0,72),ylim=c(0,rowmax[r]),xlab="Months",ylab="Placebo hazard (/mo)",main=parse(text=paste0("'",pn,": '*",rlab[r])),cex.main=.9)
  polygon(c(u,rev(u)),c(qc[,2],rev(qc[,3])),col=adjustcolor(rc[r],.14),border=NA)                       # conditional band
  polygon(c(u[okm],rev(u[okm])),c(qm[okm,2],rev(qm[okm,3])),col=adjustcolor(rc[r],.10),border=NA)       # marginal band
  lines(u,qc[,1],col=rc[r],lwd=2,lty=1)                                  # conditional (at mean)
  lines(u[okm],qm[okm,1],col=rc[r],lwd=2,lty=2)                          # marginal (pop.-average)
  if(r==1 && pn==names(pops)[1]) legend("topleft",c("conditional (at mean)","marginal (pop.-average)"),
    lty=c(1,2),lwd=2,col=rc[r],bty="n",cex=.72)}
dev.off()

## ---------- Figure: PFS/OS survival by treatment ----------
png(sprintf("paper/figures/fig_ndmm_surv_pops%s.png",sfx),width=1150,height=720,res=125);par(mfrow=c(2,3),mar=c(4.2,4.2,2.6,1))
for(ep in c("PFS","OS")) for(pn in names(pops)){
  plot(NA,xlim=c(0,72),ylim=c(0,1),xlab="Months",ylab=paste(ep,"probability"),main=sprintf("%s: %s",pn,ep),cex.main=.9)
  for(k in TRT){q<-qb(store[[pn]][[k]][[ep]]);polygon(c(u,rev(u)),c(q[,2],rev(q[,3])),col=adjustcolor(cols[k],.14),border=NA);lines(u,q[,1],col=cols[k],lwd=2)}
  if(ep=="PFS"&&pn=="Favorable") legend("topright",TRT,col=cols,lwd=2,bty="n",cex=.85)}
dev.off()

## ---------- Figure: hazard ratios (conditional solid, marginal dashed) ----------
## conditional and marginal HR draws for one row (transition or endpoint), population and treatment
hr_draws<-function(rowq,pn,k){kk<-match(k,trt_levels)
  if(rowq=="S->P") list(cond=exp(sapply(u,function(uu) gSP[sel,kk]+as.numeric(post$beta2SP[sel,]%*%xbar_pop[[pn]])+gSPt[sel,kk]*log(uu))),
                        marg=store[[pn]][[k]]$hSP/store[[pn]][["Pbo"]]$hSP)
  else if(rowq=="P->D") list(cond=matrix(exp(gPD[sel,kk]),ND,length(grid)),
                             marg=store[[pn]][[k]]$hPD/store[[pn]][["Pbo"]]$hPD)
  else { ep<-rowq; epc<-paste0(ep,"c")
    list(cond=t(sapply(1:ND,function(i) haz(store[[pn]][[k]][[epc]][i,])/haz(store[[pn]][["Pbo"]][[epc]][i,]))),
         marg=t(sapply(1:ND,function(i) haz(store[[pn]][[k]][[ep]][i,]) /haz(store[[pn]][["Pbo"]][[ep]][i,])))) } }
hrrows<-c("S->P","P->D","PFS","OS")
hrq<-lapply(setNames(hrrows,hrrows),function(rq) lapply(setNames(names(pops),names(pops)),function(pn)
  lapply(setNames(c("Len","Thal"),c("Len","Thal")),function(k) lapply(hr_draws(rq,pn,k),qb))))
## y-limits per row: the former fixed range (transitions 0.25-1.3, endpoints 0.3-1.15), widened to
## every band in the row so that none is clipped
yl<-lapply(setNames(hrrows,hrrows),function(rq) range(c(if(rq%in%c("S->P","P->D")) c(0.25,1.3) else c(0.3,1.15),
  unlist(lapply(hrq[[rq]],function(pop) lapply(pop,function(trt) lapply(trt,function(q) q[,2:3]))))),na.rm=TRUE))
addb<-function(q,col,lty){ok<-!is.na(q[,1]);polygon(c(u[ok],rev(u[ok])),c(q[ok,2],rev(q[ok,3])),col=adjustcolor(col,.10),border=NA);lines(u[ok],q[ok,1],col=col,lwd=2,lty=lty)}
png(sprintf("paper/figures/fig_ndmm_hr_pops%s.png",sfx),width=1150,height=1360,res=125);par(mfrow=c(4,3),mar=c(4.2,4.2,2.6,1))
for(rowq in hrrows) for(pn in names(pops)){
  plot(NA,xlim=c(0,72),ylim=yl[[rowq]],xlab="Months",ylab="HR vs Pbo",main=sprintf("%s: %s",pn,rowq),cex.main=.9);abline(h=1,col="gray70",lty=3)
  for(k in c("Len","Thal")){ addb(hrq[[rowq]][[pn]][[k]]$cond,tcol[k],1); addb(hrq[[rowq]][[pn]][[k]]$marg,tcol[k],2) }
  if(rowq=="S->P"&&pn=="Favorable") legend("topleft",c("Len","Thal","conditional","marginal"),col=c(tcol,"black","black"),lwd=2,lty=c(1,1,1,2),bty="n",cex=.7)}
dev.off()
cat("HR figure y-limits:", paste(sprintf("%s %.2f-%.2f",hrrows,sapply(yl,`[`,1),sapply(yl,`[`,2)),collapse="; "),"\n")

## ---------- Figure: state occupancy (Stable/Progressed/Dead) ----------
states<-c("Stable","Progressed","Dead")
pmax_prog<-max(sapply(names(pops),function(pn) max(sapply(TRT,function(k) max(store[[pn]][[k]]$Pq[,3])))))
ylims<-list(S=c(0,1),P=c(0,pmax_prog*1.05),D=c(0,1))
png(sprintf("paper/figures/fig_ndmm_occupancy%s.png",sfx),width=1150,height=1000,res=125);par(mfrow=c(3,3),mar=c(4,4.4,2.6,1))
for(pn in names(pops)) for(si in 1:3){ stk<-c("Sq","Pq","Dq")[si]; ylk<-c("S","P","D")[si]
  plot(NA,xlim=c(0,72),ylim=ylims[[ylk]],xlab="Months",ylab="Probability in state",main=sprintf("%s: %s",pn,states[si]),cex.main=.95)
  for(k in TRT){q<-store[[pn]][[k]][[stk]];polygon(c(u,rev(u)),c(q[,2],rev(q[,3])),col=adjustcolor(cols[k],.15),border=NA);lines(u,q[,1],col=cols[k],lwd=2)}
  if(pn==names(pops)[1]&&si==1) legend("topright",TRT,col=cols,lwd=2,bty="n",cex=.85)}
dev.off()

## ---------- summary numbers at key time points (for the supplement summary tables) ----------
tt <- c(12,24,48)
qz <- function(x){ x<-x[is.finite(x)]; unname(c(median(x), quantile(x,.025), quantile(x,.975))) }
abs_rows<-list(); hr_rows<-list(); za<-0; zh<-0
for(pn in names(pops)){
  for(k in TRT) for(t in tt){ pf<-store[[pn]][[k]]$PFS[,t]; os<-store[[pn]][[k]]$OS[,t]
    qf<-qz(pf); qo<-qz(os); qp<-qz(os-pf)
    za<-za+1; abs_rows[[za]]<-data.frame(model=model,pop=pn,t=t,trt=k,
      pfs=qf[1],pfs_lo=qf[2],pfs_hi=qf[3], os=qo[1],os_lo=qo[2],os_hi=qo[3],
      prog=qp[1],prog_lo=qp[2],prog_hi=qp[3]) }
  xb<-xbar_pop[[pn]]
  for(k in c("Len","Thal")){ kk<-match(k,TRT)
    hkc<-apply(store[[pn]][[k]]$OSc,1,haz); hac<-apply(store[[pn]][["Pbo"]]$OSc,1,haz)  # grid x ND
    hkm<-apply(store[[pn]][[k]]$OS ,1,haz); ham<-apply(store[[pn]][["Pbo"]]$OS ,1,haz)
    for(t in tt){
      a<-qz(exp(gSP[sel,kk]+as.numeric(post$beta2SP[sel,]%*%xb)+gSPt[sel,kk]*log(t)))       # S->P conditional HR
      b<-qz(store[[pn]][[k]]$hSP[,t]/store[[pn]][["Pbo"]]$hSP[,t])                           # S->P marginal HR
      pc<-qz(exp(gPD[sel,kk])); pm<-qz(store[[pn]][[k]]$hPD[,t]/store[[pn]][["Pbo"]]$hPD[,t])# P->D conditional (constant) / marginal HR
      cc<-qz(hkc[t,]/hac[t,]); dd<-qz(hkm[t,]/ham[t,])                                       # OS conditional / marginal HR
      zh<-zh+1; hr_rows[[zh]]<-data.frame(model=model,pop=pn,t=t,trt=k,
        spc=a[1],spc_lo=a[2],spc_hi=a[3], spm=b[1],spm_lo=b[2],spm_hi=b[3],
        pdc=pc[1],pdc_lo=pc[2],pdc_hi=pc[3], pdm=pm[1],pdm_lo=pm[2],pdm_hi=pm[3],
        osc=cc[1],osc_lo=cc[2],osc_hi=cc[3], osm=dd[1],osm_lo=dd[2],osm_hi=dd[3]) } } }
saveRDS(list(abs=do.call(rbind,abs_rows), hr=do.call(rbind,hr_rows), nd=ND, n_draws=length(post$lp__)),  # draws used / available
        sprintf("data/ndmm/summ_%s.rds",model))
cat(sprintf("Done %s: wrote baseline/surv/hr/occupancy figures with suffix '%s' and summary\n", model, sfx))

