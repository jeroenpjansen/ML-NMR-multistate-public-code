// Reference: Jansen JP. Multilevel network meta-regression for multistate models:
//   population-adjusted joint synthesis of progression and survival from individual and
//   aggregate data. Research Synthesis Methods (accepted for publication).

// =============================================================================
// mlnmr_multistate_ndmm_mspline.stan
//
// ML-NMR-MS: multilevel network meta-regression for an ILLNESS-DEATH multistate
// model, fitted jointly to individual participant data (IPD) and aggregate data
// (AgD). This is an ALTERNATIVE BASELINE-HAZARD specification of the NDMM
// illustrative example: it is identical to mlnmr_multistate_ndmm.stan except
// that the stable->progression baseline is a flexible degree-3 M-SPLINE instead
// of a Weibull.
//
//   States       S = stable, P = progressed, D = dead
//   Transitions  S->P progression, S->D pre-progression death,
//                P->D post-progression death
//   Endpoints    PFS = time spent in S;  OS = time spent in S or P
//
// Specification fitted here:
//   S->P  M-spline baseline (weights w_SP shared across studies, study-specific
//         log-scale c[j,1]); TIME-VARYING treatment effect (non-PH), so that
//         HR^SP(u) = exp(gSP[k]) * u^gSPt[k]
//   S->D  Weibull baseline; NO treatment effect (HR = 1)
//   P->D  exponential baseline (constant hazard); CONSTANT treatment effect,
//         HR^PD = exp(gPD[k])
//
// THE M-SPLINE BASELINE. The baseline hazard shape is a non-negative mixture of
// L degree-3 M-spline basis functions,
//     h^SP_0(u) = sum_l w[l] M_l(u),
// with w_SP a SIMPLEX: the weights are non-negative (so the hazard cannot go
// negative anywhere, which an unconstrained spline could) and sum to one. The
// simplex therefore carries only the SHAPE of the baseline; its overall LEVEL is
// absorbed by the study-specific log-scale c[j,1], which is what makes the two
// identifiable together. The knots and the basis itself are chosen and evaluated
// OUTSIDE Stan (in R, via splines2) and passed in as data, so the spline enters
// here as fixed design quantities Mq / Mt1 / Mmid times estimated weights.
//
// The full S->P log hazard, with the log link, is
//     log h^SP(u|x,k) = c[j,1] + log( sum_l w[l] M_l(u) )        // spline baseline
//                     + gSPt[k] * log u                          // time-varying HR
//                     + x'beta1[,1] + x'beta2SP (active arms)    // covariates
//                     + gSP[k]                                   // treatment
//
// WHY NUMERICAL QUADRATURE. In the Weibull version the S->P cumulative hazard
// integrates in closed form. An M-spline integrates in closed form on its own
// (to the corresponding I-spline), but here it is multiplied by the
// time-varying factor u^gSPt, and that product has no closed-form integral. The
// IPD cumulative hazard H^SP(t1) = int_0^t1 h^SP(u) du is therefore evaluated by
// n_q-point GAUSS-LEGENDRE quadrature, with nodes qu and weights qw already
// rescaled to each patient's interval (0, t1) in R, and the basis Mq evaluated
// at those nodes in R as well. The aggregate side needs no extra machinery: the
// occupancy grid already holds the intensities constant at each interval
// midpoint (basis Mmid), which is its own quadrature.
//
// The two evidence types enter ONE likelihood:
//   IPD arms  the full multistate likelihood over the linked transitions.
//   AgD arms  the SAME individual model, integrated over the study's
//             reconstructed covariate distribution (quasi-Monte-Carlo over
//             Ntilde points) to give covariate-marginal state-occupancy
//             probabilities, which enter a conditional-survival (life-table)
//             binomial likelihood.
// Both contributions share every transition parameter, so IPD and AgD inform a
// single coherent network of treatment effects.
// =============================================================================


// -----------------------------------------------------------------------------
// FUNCTIONS -- one exact step of the Kolmogorov forward system for occupancy
//
// The illness-death state occupancies solve
//     dS/du = -(h^SP + h^SD) S
//     dP/du =   h^SP S - h^PD P
// Holding the intensities constant over an interval of width dt (the grid step
// used in the model block) these have closed-form solutions:
//     S(u+dt) = S(u) exp(-(h^SP + h^SD) dt)
//     P(u+dt) = P(u) e^{-h^PD dt}
//               + h^SP S(u) [e^{-(h^SP+h^SD)dt} - e^{-h^PD dt}]/(h^PD-h^SP-h^SD)
// The ratio has a REMOVABLE SINGULARITY when h^PD = h^SP + h^SD; its l'Hopital
// limit is h^SP S(u) dt e^{-h^PD dt}. Near it, the branch below replaces the
// ratio by its series expansion, which also keeps the gradient exact (see there).
// -----------------------------------------------------------------------------
functions {
  vector pstep(vector S, vector P, vector hSP, vector hSD, vector hPD, real dt) {
    int M = num_elements(S);
    vector[M] eS = exp(-(hSP + hSD) * dt);   // survival in S over the interval
    vector[M] eP = exp(-hPD * dt);           // survival in P over the interval
    vector[M] denom = hPD - hSP - hSD;       // vanishes at the singularity
    vector[M] Pnew;
    for (n in 1:M) {
      // x = denom*dt is the DIMENSIONLESS quantity that controls both the series
      // truncation error and the cancellation error, so the branch tests x, not
      // denom: an absolute test on denom is scale-correct only when dt = 1.
      real x = denom[n]*dt;
      if (abs(x) < 1e-4)
        // Near the singularity, expand (eS-eP)/denom = dt*eS*(1 - x/2 + x^2/6 - ...).
        // Truncating after x^2/6 keeps the VALUE to ~x^3/24 and, unlike the bare
        // l'Hopital limit dt*eP, reproduces BOTH partial derivatives exactly at
        // x = 0: d/d(hPD) and d/d(hSP+hSD) are each -dt^2*eS/2 there. The bare
        // limit gives -dt^2*eP for the first (twice too large) and zero for the
        // second, so Stan's autodiff would see a wrong gradient on this branch.
        Pnew[n] = P[n]*eP[n] + S[n]*hSP[n]*dt*eS[n]*(1 - x/2 + x*x/6);
      else
        // Algebraically identical to (eS-eP)/denom, but eS-eP loses precision to
        // cancellation for small x; expm1 computes 1-exp(-x) accurately instead.
        Pnew[n] = P[n]*eP[n] - S[n]*hSP[n]*eS[n]*expm1(-x)/denom[n];
    }
    return Pnew;
  }
}


// -----------------------------------------------------------------------------
// DATA (1/2): INDIVIDUAL PARTICIPANT DATA
// One row per patient: which study and treatment, the covariates, and the
// observed multistate history (exit from S, and if progressed, exit from P).
// Plus the per-patient Gauss-Legendre quadrature rule and the PRECOMPUTED
// M-spline basis evaluated wherever the model needs it.
// -----------------------------------------------------------------------------
data {
  // ---- network sizes ----
  int<lower=0> N;   // IPD patients
  int<lower=1> J;   // studies in the network
  int<lower=2> K;   // treatments in the network (k = 1 is the network reference)
  int<lower=1> Q;   // covariates

  // ---- IPD records ----
  array[N] int<lower=1,upper=J> study;    // study index j of patient i
  array[N] int<lower=1,upper=K> trt;      // treatment index k of patient i
  matrix[N,Q] X;                          // covariates (row i = patient i)
  vector<lower=0>[N] t1;                  // time of exit from S (or censoring)
  array[N] int<lower=0,upper=2> eventS;   // 0 censored, 1 progression, 2 death in S
  array[N] int<lower=0,upper=1> prog;     // 1 if the patient entered P
  vector<lower=0>[N] t2;                  // time of exit from P (or censoring)
  array[N] int<lower=0,upper=1> eventP;   // 1 if post-progression death observed

  // ---- Gauss-Legendre rule for int_0^t1 h^SP(u) du, one rule per patient ----
  int<lower=1> n_q;               // quadrature points per patient
  array[N,n_q] real qu;           // GL nodes/weights on (0,t1)
  array[N,n_q] real qw;           // GL nodes/weights on (0,t1)

  // ---- M-spline design, built in R (splines2); knots never enter Stan ----
  int<lower=1> L;                 // number of M-spline basis functions
  array[N,n_q,L] real Mq;         // S->P basis at quadrature nodes
  array[N,L] real Mt1;            // S->P basis at t1

  // ---------------------------------------------------------------------------
  // DATA (2/2): AGGREGATE DATA
  // Each aggregate arm supplies (i) a cloud of Ntilde reconstructed covariate
  // points -- the ML-NMR integration cloud -- and (ii) life-table counts giving,
  // per interval, how many were at risk and how many remained event-free.
  // ---------------------------------------------------------------------------
  int<lower=0> n_agd_arms;   // aggregate arms
  int<lower=1> Ntilde;       // integration points per aggregate arm (QMC cloud)
  int<lower=2> n_grid;       // points on the shared occupancy time grid
  vector[n_grid] grid;       // the occupancy grid itself

  array[n_agd_arms] int<lower=1,upper=J> agd_study;   // study index of each arm
  array[n_agd_arms] int<lower=1,upper=K> agd_trt;     // treatment index of each arm
  array[n_agd_arms,Ntilde,Q] real Xtilde;             // the reconstructed covariates

  array[n_grid,L] real Mmid;   // S->P basis at grid midpoints

  // ---- life-table rows (conditional-survival counts) ----
  int<lower=0> n_lt;                                   // number of life-table rows
  array[n_lt] int<lower=1,upper=n_agd_arms> lt_arm;    // which aggregate arm
  array[n_lt] int<lower=1,upper=2> lt_endpoint;        // 1 = PFS, 2 = OS
  array[n_lt] int<lower=1,upper=n_grid> lt_idx_start;  // grid index, interval start
  array[n_lt] int<lower=1,upper=n_grid> lt_idx_eval;   // grid index, interval end
  array[n_lt] int<lower=0> lt_n;   // n^c at risk at start
  array[n_lt] int<lower=0> lt_r;   // r^c event-free at end
}
transformed data {
  // The occupancy march hard-codes the initial condition (S,P,D)(0) = (1,0,0) at
  // grid index 1, so the grid must start at 0 and be strictly increasing. The R
  // pipeline always supplies 0:Tmax; assert it rather than trust the caller.
  if (grid[1] != 0)
    reject("occupancy grid must start at 0; got grid[1] = ", grid[1]);
  for (m in 2:n_grid)
    if (grid[m] <= grid[m-1])
      reject("occupancy grid must be strictly increasing at index ", m);
}


// -----------------------------------------------------------------------------
// PARAMETERS
// Split as in any NMA: STUDY-SPECIFIC baselines (nuisance, never pooled) plus
// NETWORK-WIDE relative effects (the quantities of interest), here estimated for
// each transition separately. The one deliberate exception is the S->P spline
// SHAPE w_SP, which is pooled across studies (only its scale c[j,1] is
// study-specific) -- otherwise L free weights per study would be unidentifiable
// from the data the smaller studies contribute.
// -----------------------------------------------------------------------------
parameters {
  // ---- study effects: baseline hazards ----
  matrix[J,3] c_base;              // intercepts: S->P scale, S->D, P->D
  simplex[L] w_SP;                 // S->P baseline M-spline weights (shared across studies)
  vector[J] logv_SD;               // S->D Weibull log-shape (study-specific)

  // ---- treatment effects: the BASIC PARAMETERS of the network ----
  // K-1 free effects per transition, each versus the reference treatment k = 1.
  vector[K-1] gamma_SP;    // S->P log-hazard-ratio (scale)
  vector[K-1] gamma_SPt;   // S->P log-time slope: makes the HR time-varying
  vector[K-1] gamma_PD;    // P->D log-hazard-ratio

  // ---- covariate effects ----
  matrix[Q,3] beta1;   // PROGNOSTIC effects, per transition (columns SP, SD, PD)
  vector[Q] beta2SP;   // EFFECT MODIFIERS: treatment-by-covariate INTERACTIONS on
                       // S->P, shared across the active treatments
}

transformed parameters {
  vector<lower=0>[J] vSD = exp(logv_SD);   // S->D Weibull shapes, natural scale

  // ---- NMA CONSISTENCY ASSUMPTION ----
  // Prepending 0 fixes the reference treatment at zero (gamma^r_1 = 0), so the
  // K-1 estimated effects above are the BASIC parameters. A contrast between two
  // non-reference treatments b and a is then the FUNCTIONAL parameter
  // gamma[b] - gamma[a], which is the same in every study. Direct and indirect
  // evidence are thereby forced to agree: this is what makes the model a network
  // meta-analysis rather than a set of separate pairwise comparisons.
  vector[K] gSP  = append_row(0, gamma_SP);
  vector[K] gSPt = append_row(0, gamma_SPt);
  vector[K] gPD  = append_row(0, gamma_PD);

  // Baseline spline sum_l w[l] M_l(u) at every grid midpoint. It depends only on
  // time, not on study, treatment or covariates, so it is formed once per
  // iteration and reused by every aggregate arm and every integration point.
  vector[n_grid] base_mid;                          // S->P baseline shape at grid midpoints
  for (m in 1:n_grid) {
    real s = 0;
    for (l in 1:L) s += w_SP[l]*Mmid[m,l];
    base_mid[m] = s;
  }
}


// -----------------------------------------------------------------------------
// LOG POSTERIOR (Stan's model block): the priors, then the likelihood
// contributions. The linear predictors and the log link that turn parameters into
// transition intensities are built inside the likelihood loops below.
// -----------------------------------------------------------------------------
model {
  // ---------------------------------------------------------------------------
  // PRIORS -- weakly informative and independent
  // ---------------------------------------------------------------------------
  to_vector(c_base) ~ normal(-3,2);   // low monthly baseline hazards a priori
  logv_SD ~ normal(0,0.5);            // keeps the S->D shape near proportional hazards
  // Dirichlet with all shapes > 1 pulls the simplex towards equal weights, i.e.
  // towards a flat baseline, damping wiggles the data do not support.
  w_SP ~ dirichlet(rep_vector(2.0, L));   // mild smoothing of the spline weights
  gamma_SP ~ normal(0,2);             // diffuse on the log-hazard-ratio scale
  gamma_SPt ~ normal(0,1);            // tighter: time-variation is a smaller effect
  gamma_PD ~ normal(0,2);
  to_vector(beta1) ~ normal(0,2);
  beta2SP ~ normal(0,2);

  // ---------------------------------------------------------------------------
  // LIKELIHOOD (1/2): INDIVIDUAL PARTICIPANT DATA
  // Each patient contributes: survival in S up to t1, times the intensity of the
  // exit actually observed, times (if progression occurred) the post-progression
  // survival and death intensity.
  // ---------------------------------------------------------------------------
  for (i in 1:N) {
    int j=study[i]; int k=trt[i]; row_vector[Q] xi=X[i]; real active=(k==1)?0:1;

    // LINEAR PREDICTORS. The LINK IS LOG: log hazard = linear predictor.
    // prognostic effect + effect modification (active arms only) + treatment effect
    real lpSP = dot_product(xi,beta1[,1]) + active*dot_product(xi,beta2SP) + gSP[k];
    real lpSD = dot_product(xi,beta1[,2]);                   // no treatment effect
    real lpPD = dot_product(xi,beta1[,3]) + gPD[k];

    // S->P CUMULATIVE HAZARD BY QUADRATURE. The spline baseline times the
    // time-varying factor u^gSPt[k] has no closed-form integral, so
    // H^SP(t1) = int_0^t1 h^SP(u) du is summed over the Gauss-Legendre nodes.
    // At each node `base` is the spline sum_l w[l] M_l(u); it multiplies the
    // exponentiated linear predictor (equivalently, log(base) is added on the
    // log-hazard scale). The TIME-VARYING HAZARD RATIO enters as gSPt[k]*log u,
    // i.e. HR^SP(u) = exp(gSP[k]) * u^gSPt[k] rather than a constant ratio.
    real HSP = 0;                       // IPD S->P cumulative hazard, by quadrature
    for (g in 1:n_q) {
      real u=qu[i,g];
      real base=0;
      for (l in 1:L) base += w_SP[l]*Mq[i,g,l];
      HSP += qw[i,g]*exp(c_base[j,1]+lpSP+gSPt[k]*log(u))*base;
    }

    // S->D cumulative hazard is still WEIBULL, so it stays in closed form:
    // H(t) = exp(c + lp)/v * t^v
    real HSD = exp(c_base[j,2]+lpSD)/vSD[j]*pow(t1[i],vSD[j]);

    // survival in S = exp(-(H^SP + H^SD))
    real logL = -(HSP + HSD);

    // log-intensity of the exit observed (a censored exit adds neither term).
    // For progression the spline is evaluated at the event time itself (basis
    // Mt1) and enters as log(b1), the log baseline shape.
    if (eventS[i]==1) { real b1=0; for (l in 1:L) b1 += w_SP[l]*Mt1[i,l];
      logL += c_base[j,1]+lpSP+gSPt[k]*log(t1[i])+log(b1); }         // progression
    else if (eventS[i]==2) logL += c_base[j,2]+(vSD[j]-1)*log(t1[i])+lpSD;  // death in S

    // post-progression: EXPONENTIAL survival over (t2 - t1), plus the death
    // intensity when the death is observed
    if (prog[i]==1) { logL += -(exp(c_base[j,3]+lpPD)*(t2[i]-t1[i]));
      if (eventP[i]==1) logL += c_base[j,3]+lpPD; }

    target += logL;
  }

  // ---------------------------------------------------------------------------
  // LIKELIHOOD (2/2): AGGREGATE DATA
  // The ML-NMR step. For each aggregate arm the individual model is evaluated at
  // all Ntilde covariate points, the occupancies are marched along the grid, and
  // only THEN averaged across points (marginalizing last). The resulting
  // covariate-marginal occupancies feed a conditional-survival binomial.
  // ---------------------------------------------------------------------------
  if (n_agd_arms > 0) {
    matrix[n_agd_arms,n_grid] SbarM;   // marginal P(stable) on the grid, per arm
    matrix[n_agd_arms,n_grid] PbarM;   // marginal P(progressed) on the grid, per arm

    for (a in 1:n_agd_arms) {
      int j=agd_study[a]; int k=agd_trt[a]; real active=(k==1)?0:1;
      matrix[Ntilde,Q] Xa=to_matrix(Xtilde[a]);   // this arm's QMC covariate cloud

      // The SAME linear predictors as the IPD block, at all Ntilde points.
      vector[Ntilde] offSP = Xa*beta1[,1] + gSP[k]; if (active==1) offSP += Xa*beta2SP;
      vector[Ntilde] offSD = Xa*beta1[,2];
      vector[Ntilde] offPD = Xa*beta1[,3] + gPD[k];

      // everyone starts in the stable state
      vector[Ntilde] S=rep_vector(1,Ntilde); vector[Ntilde] P=rep_vector(0,Ntilde);
      SbarM[a,1]=1; PbarM[a,1]=0;

      // KOLMOGOROV GRID: march interval by interval, holding the intensities
      // constant at the interval midpoint (lu = log midpoint). The spline
      // baseline at that midpoint is base_mid[m], already formed above, and it
      // multiplies the exponentiated predictor for all Ntilde points at once.
      for (m in 2:n_grid) {
        real dt=grid[m]-grid[m-1]; real lu=log((grid[m]+grid[m-1])/2);
        vector[Ntilde] hSP = base_mid[m]*exp(c_base[j,1]+gSPt[k]*lu+offSP);  // spline
        vector[Ntilde] hSD = exp(c_base[j,2]+(vSD[j]-1)*lu+offSD);           // Weibull
        vector[Ntilde] hPD = exp(c_base[j,3]+offPD);                         // exponential
        vector[Ntilde] Snew = S .* exp(-(hSP+hSD)*dt);                       // exact S step
        P=pstep(S,P,hSP,hSD,hPD,dt);                                         // exact P step
        S=Snew;
        SbarM[a,m]=mean(S); PbarM[a,m]=mean(P);   // MARGINALIZE over the cloud
      }
    }

    // Life-table (conditional-survival) likelihood: of the n^c at risk at the
    // interval start, r^c remain event-free at its end, with probability p given
    // by a ratio of marginal occupancies.
    for (l in 1:n_lt) {
      int a=lt_arm[l]; real p;
      if (lt_endpoint[l]==1)         // PFS: still stable
        p = SbarM[a,lt_idx_eval[l]]/SbarM[a,lt_idx_start[l]];
      else                           // OS: stable OR progressed, i.e. still alive
        p = (SbarM[a,lt_idx_eval[l]]+PbarM[a,lt_idx_eval[l]])
            /(SbarM[a,lt_idx_start[l]]+PbarM[a,lt_idx_start[l]]);
      p = fmin(fmax(p,1e-12),1-1e-12);   // guard the binomial away from 0 and 1
      target += binomial_lpmf(lt_r[l] | lt_n[l], p);
    }
  }
}


// -----------------------------------------------------------------------------
// GENERATED QUANTITIES
// A pointwise replay of the IPD likelihood above (identical arithmetic), stored
// per patient so that the competing baseline specifications -- Weibull, FP2 and
// this M-spline -- can be compared by LOO/WAIC on the same records.
// -----------------------------------------------------------------------------
generated quantities {
  vector[N] log_lik_ipd;              // IPD log-likelihood for LOO comparison
  for (i in 1:N) {
    int j=study[i]; int k=trt[i]; row_vector[Q] xi=X[i]; real active=(k==1)?0:1;
    real lpSP=dot_product(xi,beta1[,1])+active*dot_product(xi,beta2SP)+gSP[k];
    real lpSD=dot_product(xi,beta1[,2]); real lpPD=dot_product(xi,beta1[,3])+gPD[k];

    real HSP=0;                       // S->P cumulative hazard, quadrature
    for (g in 1:n_q){
      real u=qu[i,g];
      real base=0;
      for(l in 1:L) base+=w_SP[l]*Mq[i,g,l];
      HSP+=qw[i,g]*exp(c_base[j,1]+lpSP+gSPt[k]*log(u))*base;
    }
    real HSD=exp(c_base[j,2]+lpSD)/vSD[j]*pow(t1[i],vSD[j]);   // Weibull, closed form
    real ll=-(HSP+HSD);

    if (eventS[i]==1){
      real b1=0;
      for(l in 1:L) b1+=w_SP[l]*Mt1[i,l];
      ll+=c_base[j,1]+lpSP+gSPt[k]*log(t1[i])+log(b1);
    }
    else if (eventS[i]==2) ll+=c_base[j,2]+(vSD[j]-1)*log(t1[i])+lpSD;

    if (prog[i]==1){
      ll+=-(exp(c_base[j,3]+lpPD)*(t2[i]-t1[i]));
      if(eventP[i]==1) ll+=c_base[j,3]+lpPD;
    }

    log_lik_ipd[i]=ll;
  }
}
