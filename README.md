# ML-NMR-MS public code for replication

Code and data that reproduce the illustrative example of

> Jansen JP. Multilevel network meta-regression for multistate models: population-adjusted joint
> synthesis of progression and survival from individual and aggregate data. *Research Synthesis
> Methods* (accepted for publication).

The example (Section 3) synthesizes five maintenance-therapy trials in newly diagnosed multiple
myeloma. This folder holds the analysis data, the R and Stan code used for the paper, and a driver
script that runs the whole analysis. The code is unchanged except for a reference to the paper at
the top of each file. Table and figure numbers refer to the manuscript (Table 1, Figures 1 to 5)
and its Supplementary Material (Tables S2 to S13, Figures S1 to S12).

## Quick start

1. Install R (the paper used R 4.6.1), a C++ toolchain for Stan (see the
   [RStan Getting Started guide](https://github.com/stan-dev/rstan/wiki/RStan-Getting-Started)), and
   the R packages:
   ```r
   install.packages(c("rstan", "loo", "posterior", "survival", "randtoolbox"))
   ```
2. From this folder, run:
   ```
   Rscript run_example.R
   ```
   This fits the three models of the example and writes all its tables and figures. It took about
   an hour on a laptop with an Apple M5 Pro processor.

Tables are written to `paper/` as LaTeX fragments, figures to `paper/figures/`, and the console
output of every step to `logs/`. The driver runs each step in a fresh R session and stops at the
first step that fails.

## Contents

| Path | Contents |
| --- | --- |
| `run_example.R` | Driver script: runs the steps below in order. |
| `R/` | Analysis scripts used for the paper. The scripts in the Steps table can also be run on their own, from this folder. `sim_functions.R` and `dgm.R` are used only to rebuild the data. |
| `stan/` | The three Stan models, one for each form of the stable-to-progression (S→P) baseline hazard: Weibull, second-order fractional polynomial (FP2) and M-spline. |
| `data/ndmm/` | The analysis data (`.rds`), and three preliminary fits used only for initial values. |
| `data/csv/` | CSV copies of the analysis data, for use outside R. The scripts read the `.rds` files. |
| `LICENSE` | GNU General Public License, version 3. |

## Steps

`run_example.R` runs these commands, from this folder, in this order:

| Step | Command | Does |
| --- | --- | --- |
| 1 | `Rscript R/fit_ndmm_main.R 32 3000 4` | Fits the main model (Weibull S→P baseline) |
| 2 | `Rscript R/fit_ndmm_baselines.R fp2 32 15 3000 4` | Fits the FP2 S→P baseline model |
| 3 | `Rscript R/fit_ndmm_baselines.R mspline 32 15 3000 4` | Fits the M-spline S→P baseline model |
| 4 | `Rscript R/ndmm_agd_loglik.R` | Pointwise log-likelihood of the aggregate PFS and OS life-table intervals, from the saved fits |
| 5 | `Rscript R/compare_ndmm_baselines.R` | Leave-one-out comparison of the three baseline forms |
| 6 | `Rscript R/build_param_tables.R` | Parameter tables |
| 7 | `Rscript R/ndmm_figures.R` | Evidence-network diagram |
| 8 to 10 | `Rscript R/ndmm_baseline_figs.R weibull` (then `fp2`, `mspline`) | Figures across the three target populations, and their summaries |
| 11 | `Rscript R/build_summary_tables.R` | Summary tables across the three baseline forms |
| 12 | `Rscript R/ndmm_ppc.R` | Fit to the observed Kaplan-Meier curves and transition counts |
| 13 | `Rscript R/ndmm_supplement.R` | Kaplan-Meier curves and trial characteristics |
| 14 | `Rscript R/ndmm_data_illustration.R` | Tables illustrating the IPD and aggregate data |
| 15 | `Rscript R/ndmm_diagnostics.R` | MCMC diagnostics and prior-posterior comparison |
| 16 | `Rscript R/ndmm_grid_check.R` | Solution-grid check (Supplementary Appendix H.4): monthly versus half-monthly grid, from the saved main fit |

Each fit uses 32 quasi-Monte Carlo integration points for the aggregate trials and four chains of
3000 iterations (1500 warmup), 6000 posterior draws in all. The two variant fits evaluate the IPD
S→P cumulative hazard with 15-point Gauss-Legendre quadrature. The fits are saved in `data/ndmm/`,
and the compiled Stan models are cached next to the Stan files on the first run.

Options of `run_example.R` (they can be combined):

| Option | Adds | Run time |
| --- | --- | --- |
| `--checks` | Integration doubling-rule check (Supplementary Appendix C): the main model refitted with 16, 32 and 64 integration points (`Rscript R/ndmm_doubling.R 16`, `32`, `64`, then `compare`) | about 25 min |
| `--rebuild-data` | Rebuilds `data/ndmm` from the `multinma` package before the analysis (see Data) | under 1 min |

## Outputs

| Output | In the paper | Script |
| --- | --- | --- |
| `paper/recovery_table.tex` | Table 1 | `build_param_tables.R` |
| `paper/figures/fig_ndmm_network.png` | Figure 1 | `ndmm_figures.R` |
| `paper/figures/fig_ndmm_hr_pops.png` | Figure 2 | `ndmm_baseline_figs.R weibull` |
| `paper/figures/fig_ndmm_baseline_pops.png` | Figure 3 | `ndmm_baseline_figs.R weibull` |
| `paper/figures/fig_ndmm_occupancy.png` | Figure 4 | `ndmm_baseline_figs.R weibull` |
| `paper/figures/fig_ndmm_surv_pops.png` | Figure 5 | `ndmm_baseline_figs.R weibull` |
| `logs/13_km_and_trials.log` (printed rows) | Table S2 | `ndmm_supplement.R` |
| `paper/figures/fig_ndmm_km.png` | Figure S1 | `ndmm_supplement.R` |
| `paper/data_illustration.tex` | Tables S3 and S4 | `ndmm_data_illustration.R` |
| `paper/figures/fig_ndmm_ppc.png` | Figure S2 | `ndmm_ppc.R` |
| `paper/ppc_oe_table.tex` | Table S5 | `ndmm_ppc.R` |
| `paper/mcmc_diagnostics.tex` | Table S6 | `ndmm_diagnostics.R` |
| `paper/figures/fig_ndmm_prior_post.png` | Figure S3 | `ndmm_diagnostics.R` |
| `paper/baseline_loo_table.tex` | Table S7 | `compare_ndmm_baselines.R` |
| `paper/figures/fig_ndmm_baseline_forms.png` | Figure S4 | `compare_ndmm_baselines.R` |
| `paper/fp2_table.tex` | Table S8 | `build_param_tables.R` |
| `paper/figures/fig_ndmm_{hr_pops,baseline_pops,occupancy,surv_pops}_fp2.png` | Figures S5 to S8 | `ndmm_baseline_figs.R fp2` |
| `paper/mspline_table.tex` | Table S9 | `build_param_tables.R` |
| `paper/figures/fig_ndmm_{hr_pops,baseline_pops,occupancy,surv_pops}_mspline.png` | Figures S9 to S12 | `ndmm_baseline_figs.R mspline` |
| `paper/summary_tables.tex` | Tables S10 to S13 | `build_summary_tables.R` |

Numbers that the text quotes from these analyses are printed in the logs, for example the
leave-one-out values by study (step 5), the fit to the Kaplan-Meier curves (step 12), the
solution-grid check (step 16) and the doubling-rule check (`--checks`). The supporting summaries are
also saved in `data/ndmm/` (`baseline_loo.rds`, `ppc_summary.rds`, `ppc_separation.rds`,
`prior_contraction.rds`, `grid_check.rds` and `doubling_check.rds`).

## Data

**Source.** The example network has five maintenance-therapy trials in newly diagnosed multiple
myeloma (NDMM), comparing placebo/observation (Pbo), lenalidomide (Len) and thalidomide (Thal).
Three trials contribute individual participant data (IPD): Attal2012, McCarthy2012 and
Palumbo2014, each Len versus Pbo. Two contribute aggregate data (AgD): Jackson2019 (Len versus Pbo)
and Morgan2012 (Thal versus Pbo).

The network, the progression-free survival (PFS) event times and the covariates come from the
[`multinma`](https://cran.r-project.org/package=multinma) R package (Phillippo, 2026;
doi:[10.5281/zenodo.3904454](https://doi.org/10.5281/zenodo.3904454)), described by Phillippo,
Dias, Ades and Welton (*J R Stat Soc A* 2026;189:1856-1875,
doi:[10.1093/jrsssa/qnaf169](https://doi.org/10.1093/jrsssa/qnaf169)). In `multinma` the IPD are
simulated to resemble the original trials, and the aggregate PFS event times are reconstructed from
digitized published Kaplan-Meier curves. The package provides only PFS, so
`R/build_ndmm_multistate.R` adds a simulated overall survival (OS) layer, as described in Appendix E
of the Supplementary Material: each PFS event is split into a progression or a pre-progression
death, and progressors are given a simulated progression-to-death time. The data are therefore
semi-synthetic, and the example illustrates the method rather than reporting empirical findings
about these treatments.

**Files.**

| File | Contents |
| --- | --- |
| `ndmm_ipd_st.rds` | IPD of the three IPD trials, one row per patient (1325 rows). |
| `ndmm_agd_lt.rds` | AgD of the two aggregate trials: PFS and OS life tables in one-month intervals (560 rows). |
| `ndmm_agd_cov.rds` | Covariate summaries of the two aggregate trials, pooled over arms (2 rows). |
| `ndmm_agd_pat.rds` | The pseudo-patients (2819 rows) from which the aggregate life tables and covariate summaries were computed. The model is fitted to the life tables and summaries only; these records are used for the Kaplan-Meier curves (Figure S1), Table S2 and the fit to the observed curves (Figure S2). |
| `ndmm_meta.rds` | The correlation of age and response in the IPD, used to reconstruct the covariate distribution of the aggregate trials; the age coding; and the parameters of the simulated OS layer. |

Variables in `ndmm_ipd_st` and `ndmm_agd_pat` (times in months):

| Variable | Meaning |
| --- | --- |
| `study`, `trt` | Trial; treatment (`Pbo`, `Len`, `Thal`) |
| `arm` | 1 = placebo/observation, 2 = active treatment |
| `x1` | Age, standardized: (age − 60)/10 |
| `x2` | ISS stage III (1 = yes) |
| `x3` | Complete or very good partial response after autologous stem-cell transplantation (1 = yes) |
| `pfs_time`, `pfs_event` | PFS time; event indicator (1 = progression or death) |
| `progressed`, `prog_observed` | The PFS event is a progression (`TRUE`/1) rather than a pre-progression death; `FALSE`/0 without a PFS event |
| `t_prog` | Time of progression (missing without progression) |
| `t_death` | Time of death before censoring, for patients with a PFS event: simulated for progressors, the PFS event time for pre-progression deaths (missing without a PFS event) |
| `os_time`, `os_event` | OS time; event indicator (1 = death) |

Variables in `ndmm_agd_lt`: `study`, `arm`, `trt` as above; `endpoint` (PFS or OS); `interval_id`;
`u_start` and `u_eval`, the start and end of the interval; `dt`, its width; `n_c`, the number at risk
at the start of the interval; and `r_c`, the number among them still event-free at its end, computed
as `n_c` times the Kaplan-Meier probability of surviving the interval and rounded. Intervals with
fewer than 10 patients at risk are omitted. Variables in `ndmm_agd_cov`: the mean and SD of `x1`
(`mean_x1`, `sd_x1`), the proportion with `x2` (`prop_x2`), and the mean and SD of `x3` (`mean_x3`,
`sd_x3`). `data/csv/ndmm_meta.csv` lists the contents of `ndmm_meta.rds`.

**Rebuilding the data.** `Rscript R/build_ndmm_multistate.R` (or `Rscript run_example.R
--rebuild-data`) rebuilds the five data files from `multinma` (version 0.9.1 was used). It
reproduces `ndmm_ipd_st`, `ndmm_agd_lt` and `ndmm_agd_pat` exactly. The covariate summaries in
`ndmm_agd_cov` and the correlation in `ndmm_meta` agree to about 1e-15, a rounding difference, so
fits to rebuilt data agree with the paper's within Monte Carlo error but not to the last digit. The
data files supplied here are the ones the paper's fits used.

**Preliminary fits.** `fit_ndmm_prev.rds`, `fit_ndmm_fp2_prev.rds` and `fit_ndmm_mspline_prev.rds`
hold posterior draws from preliminary fits of the three models (two chains of 1500 iterations). The
fit scripts use only their posterior means, plus a small seeded jitter, as initial values: the
posterior is strongly correlated, and from random initial values the chains do not converge reliably
(see the comments in `R/fit_ndmm_main.R` and `R/ndmm_doubling.R`). The pointwise log-likelihood was
removed from the two variant files to keep them small (`R/stanfit_drop_pars.R`); this leaves the
initial values unchanged.

## Reproducibility

Every random step in the code is seeded: the data build (`set.seed(20260707)`, with a separate seeded stream
for censoring), the fits (Stan seed 42; `set.seed(42)` for the jitter of the initial values) and the
doubling check (Stan seed 42; `set.seed(20261027 + Ntilde)` for the jitter).

On the machine and software listed below, a clean run of `run_example.R` reproduced the paper's
posterior draws exactly. It also reproduced every table and figure byte for byte, with two kinds of
exception. First, the run times in Table S6 differ. Second, Table S5 and Figures S2 and S4 differ
slightly, within Monte Carlo error. These three outputs use evenly spaced subsets of the draws
(200 or 400 of the 6000), taken in the order that `rstan::extract()` returns them. When the chains
run in parallel, rstan shuffles that order in each chain's worker process with a random permutation
that `set.seed()` does not control, so the subsets change from run to run. The doubling-rule check
(`--checks`) also reproduced the paper's draws and numbers exactly; only its recorded run times
differ.

On other hardware, operating systems or compilers, Stan's floating-point arithmetic differs, so the
posterior draws differ and the results agree with the paper's within Monte Carlo error. Run times
depend on the machine.

The quasi-Monte Carlo integration points come from `randtoolbox::sobol()`. The code asks for
scrambling, but randtoolbox 2.0.5 ignores this (it warns that scrambling is disabled), so the points
are the unscrambled Sobol' sequence. A randtoolbox version that scrambles would give different
points and slightly different results.

Software used for the paper: R 4.6.1 on macOS; rstan 2.32.7 (StanHeaders 2.39.1); loo 2.10.1;
posterior 1.7.0; survival 3.8.6; randtoolbox 2.0.5 (rngWELL 0.10.10); multinma 0.9.1, for rebuilding
the data only.

## License

The code and data in this folder are released under the GNU General Public License, version 3
(`LICENSE`). The example data derive from the `multinma` package, which is also released under the
GPL-3.
