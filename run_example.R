## Reference: Jansen JP. Multilevel network meta-regression for multistate models:
##   population-adjusted joint synthesis of progression and survival from individual and
##   aggregate data. Research Synthesis Methods (accepted for publication).

## run_example.R -- rerun the illustrative example (newly diagnosed multiple myeloma, NDMM) of the
## paper cited above, from the data in data/ndmm.
## Run from this folder:
##   Rscript run_example.R                  main analysis: three fits, all example tables and figures
##   Rscript run_example.R --checks         also the integration doubling-rule check (three more fits)
##   Rscript run_example.R --rebuild-data   first rebuild data/ndmm from the multinma package (see README)
## Each step is a separate R session; its console output goes to logs/<step>.log. The run stops at
## the first step that fails. Tables are written to paper/, figures to paper/figures/.

args <- commandArgs(trailingOnly = TRUE)
known <- c("--checks", "--rebuild-data")
if (length(setdiff(args, known))) stop("unknown option(s): ", paste(setdiff(args, known), collapse = " "),
                                       "\n  options: ", paste(known, collapse = " "))
if (!all(file.exists(c("R", "stan", "data/ndmm")))) stop("run this script from the folder that holds README.md")
dir.create("paper/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("logs", showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")

steps <- list()
add <- function(label, script, ...) steps[[length(steps) + 1]] <<- list(label = label, cmd = c(script, ...))

if ("--rebuild-data" %in% args)
  add("00_build_data", "R/build_ndmm_multistate.R")
## the three fits: Ntilde = 32 integration points, 4 chains of 3000 iterations (1500 warmup)
add("01_fit_weibull", "R/fit_ndmm_main.R", "32", "3000", "4")
add("02_fit_fp2",     "R/fit_ndmm_baselines.R", "fp2",     "32", "15", "3000", "4")
add("03_fit_mspline", "R/fit_ndmm_baselines.R", "mspline", "32", "15", "3000", "4")
## tables and figures from the saved fits
add("04_agd_loglik",        "R/ndmm_agd_loglik.R")
add("05_compare_baselines", "R/compare_ndmm_baselines.R")
add("06_param_tables",      "R/build_param_tables.R")
add("07_network_figure",    "R/ndmm_figures.R")
add("08_figs_weibull",      "R/ndmm_baseline_figs.R", "weibull")
add("09_figs_fp2",          "R/ndmm_baseline_figs.R", "fp2")
add("10_figs_mspline",      "R/ndmm_baseline_figs.R", "mspline")
add("11_summary_tables",    "R/build_summary_tables.R")
add("12_ppc",               "R/ndmm_ppc.R")
add("13_km_and_trials",     "R/ndmm_supplement.R")
add("14_data_illustration", "R/ndmm_data_illustration.R")
add("15_diagnostics",       "R/ndmm_diagnostics.R")
add("16_grid_check",        "R/ndmm_grid_check.R")
if ("--checks" %in% args) {
  for (nt in c("16", "32", "64")) add(paste0("17_doubling_", nt), "R/ndmm_doubling.R", nt)
  add("18_doubling_compare", "R/ndmm_doubling.R", "compare")
}

t_all <- Sys.time()
for (s in steps) {
  log <- file.path("logs", paste0(s$label, ".log"))
  cat(sprintf("%s  %-22s Rscript %s", format(Sys.time(), "%H:%M:%S"), s$label, paste(s$cmd, collapse = " ")))
  t0 <- Sys.time()
  status <- system2(rscript, s$cmd, stdout = log, stderr = log)
  cat(sprintf("   (%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (status != 0) stop(sprintf("step %s failed (exit status %d); see %s", s$label, status, log))
}
cat(sprintf("Done in %.0f minutes. Tables: paper/*.tex; figures: paper/figures/*.png; console output: logs/.\n",
            as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
