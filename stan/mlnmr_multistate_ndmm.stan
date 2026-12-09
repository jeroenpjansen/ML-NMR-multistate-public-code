// Reference: Jansen JP. Multilevel network meta-regression for multistate models:
//   population-adjusted joint synthesis of progression and survival from individual and
//   aggregate data. Research Synthesis Methods (accepted for publication).

// =============================================================================
// mlnmr_multistate_ndmm.stan
//
// ML-NMR-MS: multilevel network meta-regression for an ILLNESS-DEATH multistate
// model, fitted jointly to individual participant data (IPD) and aggregate data
// (AgD). This is the specification used for the NDMM illustrative example.
//
//   States       S = stable, P = progressed, D = dead
//   Transitions  S->P progression, S->D pre-progression death,
//                P->D post-progression death
//   Endpoints    PFS = time spent in S;  OS = time spent in S or P
//
// Specification fitted here:
//   S->P  Weibull baseline; TIME-VARYING treatment effect (non-PH), so that
//         HR^SP(u) = exp(gSP[k] + x'beta2SP) * u^gSPt[k]
//   S->D  Weibull baseline; NO treatment effect (HR = 1)
//   P->D  exponential baseline (constant hazard); CONSTANT treatment effect,
//         HR^PD = exp(gPD[k])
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

  // ---- life-table rows (conditional-survival counts) ----
  int<lower=0> n_lt;                                   // number of life-table rows
  array[n_lt] int<lower=1,upper=n_agd_arms> lt_arm;    // which aggregate arm
  array[n_lt] int<lower=1,upper=2> lt_endpoint;        // 1 = PFS, 2 = OS
  array[n_lt] int<lower=1,upper=n_grid> lt_idx_start;  // grid index, interval start
  array[n_lt] int<lower=1,upper=n_grid> lt_idx_eval;   // grid index, interval end
  array[n_lt] int<lower=0> lt_n;                       // n^c at risk at start
  array[n_lt] int<lower=0> lt_r;                       // r^c event-free at end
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
// each transition separately.
// -----------------------------------------------------------------------------
parameters {
  // ---- study effects: baseline hazards, one set per study ----
  matrix[J,3] c_base;   // log baseline intercept per study, per transition
  matrix[J,2] logv;     // log Weibull shape per study: (,1) S->P, (,2) S->D
                        // (P->D is exponential, so its shape is fixed at 1)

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
  matrix<lower=0>[J,2] v = exp(logv);   // Weibull shapes on the natural scale

  // ---- NMA CONSISTENCY ASSUMPTION ----
  // Prepending 0 pins the reference treatment at zero (gamma^r_1 = 0), so the K-1
  // estimated effects are the BASIC parameters: each is a contrast against that
  // reference. Every other contrast is a FUNCTIONAL parameter, obtained by
  // DIFFERENCING the basic ones rather than estimated in its own right. Writing
  // d^r_XY for the transition-r treatment coefficient of Y versus X, with A the reference:
  //     d^r_AB = gamma^r[B],    d^r_AC = gamma^r[C],
  //     d^r_BC = d^r_AC - d^r_AB = gamma^r[C] - gamma^r[B].
  // That identity IS the consistency assumption, and it holds in every study, so
  // a direct B-vs-C trial and the indirect A-anchored path are forced to agree.
  // It is what makes this a network meta-analysis rather than a set of separate
  // pairwise comparisons.
  //
  // A contrast between two non-reference treatments therefore needs no extra
  // parameters, only the difference. Because the S->P effect here is
  // time-varying, that contrast is a FUNCTION of time u:
  //     log HR^SP_{C vs B}(u) = (gSP[C] - gSP[B]) + (gSPt[C] - gSPt[B]) * log(u)
  //     log HR^PD_{C vs B}    =  gPD[C] - gPD[B]                (constant in u)
  // Here these differences are formed from the posterior draws after fitting. To
  // have Stan report them directly, append e.g. (with B = 2 and C = 3):
  //     generated quantities {
  //       vector[n_grid-1] log_HR_SP_CvsB;        // grid[1] = 0, so start at m = 2
  //       for (m in 2:n_grid)
  //         log_HR_SP_CvsB[m-1] = (gSP[3] - gSP[2])
  //                               + (gSPt[3] - gSPt[2]) * log(grid[m]);
  //     }
  // Such quantities are pure transformations of the basic parameters: they add no
  // parameters and change no inference.
  vector[K] gSP  = append_row(0, gamma_SP);
  vector[K] gSPt = append_row(0, gamma_SPt);
  vector[K] gPD  = append_row(0, gamma_PD);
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
  to_vector(logv) ~ normal(0,0.5);    // centers the Weibull shapes at 1 (constant hazard)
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

    // TIME-VARYING HAZARD RATIO on S->P: the treatment shifts the Weibull SHAPE,
    // giving HR^SP(u) = exp(gSP[k] + x'beta2SP) * u^gSPt[k] instead of a constant ratio.
    real vSP = v[j,1] + gSPt[k];
    // v[j,*] is constrained positive, the log-time slope is not; for shape <= 0 the
    // cumulative hazard below diverges, so reject rather than evaluate it
    if (vSP <= 0) reject("S->P shape v[j,1]+gSPt[k] must be positive; got ", vSP);
    real vSD = v[j,2];

    // WEIBULL cumulative hazards H(t) = exp(c + lp)/v * t^v, for both exits from S
    real logL = -(exp(c_base[j,1]+lpSP)/vSP*pow(t1[i],vSP)
                  + exp(c_base[j,2]+lpSD)/vSD*pow(t1[i],vSD));

    // log-intensity of the exit observed (a censored exit adds neither term)
    if (eventS[i]==1) logL += c_base[j,1]+(vSP-1)*log(t1[i])+lpSP;       // progression
    else if (eventS[i]==2) logL += c_base[j,2]+(vSD-1)*log(t1[i])+lpSD;  // death in S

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
      real vSP = v[j,1] + gSPt[k];                // time-varying S->P shape
      // guard as in the IPD block: v[j,1] is constrained positive, gSPt is not
      if (vSP <= 0) reject("S->P shape v[j,1]+gSPt[k] must be positive; got ", vSP);

      // everyone starts in the stable state
      vector[Ntilde] S=rep_vector(1,Ntilde); vector[Ntilde] P=rep_vector(0,Ntilde);
      SbarM[a,1]=1; PbarM[a,1]=0;

      // KOLMOGOROV GRID: march interval by interval, holding the intensities
      // constant at the interval midpoint (lu = log midpoint).
      for (m in 2:n_grid) {
        real dt=grid[m]-grid[m-1]; real lu=log((grid[m]+grid[m-1])/2);
        vector[Ntilde] hSP = exp(c_base[j,1]+(vSP-1)*lu+offSP);     // Weibull
        vector[Ntilde] hSD = exp(c_base[j,2]+(v[j,2]-1)*lu+offSD);  // Weibull
        vector[Ntilde] hPD = exp(c_base[j,3]+offPD);                // exponential
        vector[Ntilde] Snew = S .* exp(-(hSP+hSD)*dt);              // exact S step
        P = pstep(S,P,hSP,hSD,hPD,dt);                              // exact P step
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
