# scripts/sim_setup.R
#
# Shared setup for the simulation scripts (deterministic_grid.R, crappie_sim.R,
# crappie_sim_dome.R, walleye_sim.R, walleye_sim_dome.R, lmb_sim.R,
# sensitivity_runs.R). Each one
# sources this file, so it runs on its own or from scripts/sim_everything.R.
# Sourced from the regSim folder (each script moves there first).
#
# Options (set with options() before running a script):
#   regsim.workers  parallel workers (default: all available cores)
#   regsim.log      progress log (default: worker.log in the repo root)
#   regsim.nsim     replicates per combination (default: the script's own
#                   value, 10,000; set a small number for a quick test run)

# regSim needs FSA 0.10.0 or later, where psdVal() gained group =; an older
# FSA stops the runs with "unused argument (group = group)". Update it before
# anything loads it. system.file() and packageVersion() check the installed
# copy without loading it.
if (!nzchar(system.file(package = "FSA")) ||
    utils::packageVersion("FSA") < "0.10.0") {
  if ("FSA" %in% loadedNamespaces())
    stop("FSA is older than 0.10.0 and already loaded. Restart R, run ",
         "install.packages(\"FSA\"), and run the script again.")
  message("Updating FSA to 0.10.0 or later, which regSim needs...")
  install.packages("FSA", repos = "https://cloud.r-project.org")
  if (utils::packageVersion("FSA") < "0.10.0")
    stop("FSA could not be updated to 0.10.0 or later. Run ",
         "install.packages(\"FSA\") and check its messages.")
}

library(future.apply)
library(progressr)

# Stop before any runs if the installed regSim is out of date: it still uses
# the old logistic PSD-M curves, or it does not report MPR, TPR, QPR and PSD
# (memorable, trophy and quality fish per 100 recruits, and quality-size fish
# as a proportion of stock-size fish). Reinstall regSim from this repo first.
local({
  vc <- regSim::make_vulnerability_curves(c(295, 305), 100, 0, 100, 300,
                                          1e-5, 3, 0.3, 1)
  if (!isTRUE(all.equal(vc$trophyvul_bins, c(0, 1))))
    stop("The installed regSim uses the old logistic PSD-M. Reinstall it from ",
         "this repo (devtools::install()) and run the script again.")
  outdated <- paste("The installed regSim does not report MPR, TPR, QPR and PSD.",
                    "Reinstall it from this repo (devtools::install(), or",
                    "remotes::install_github(\"dsmi313/regSim\")) and run the script again.")
  if (!all(c("trophy_size", "quality_size") %in%
           names(formals(regSim::make_vulnerability_curves))))
    stop(outdated)
  vc <- regSim::make_vulnerability_curves(c(295, 305), 100, 0, 100, 300,
                                          1e-5, 3, 0.3, 1, trophy_size = 300,
                                          quality_size = 300, stock_size = 290)
  out <- regSim::run_population_simulation(
    bin_midpoints = c(295, 305), length_bins = c(290, 300, 310),
    Growth_matrix = diag(2), recruit_dist = c(1, 0),
    Vulcap_bins = vc$Vulcap_bins, Vulharv_bins = vc$Vulharv_bins,
    trophyvul_bins = vc$trophyvul_bins, trophy_bins = vc$trophy_bins,
    quality_bins = vc$quality_bins, stockvul_bins = vc$stockvul_bins,
    Fec_bins = vc$Fec_bins, Wt_bins = vc$Wt_bins, S_bins = vc$S_bins,
    Amax = 2, Ymax = 30, Ro = 100, rec_cv = 0, U = 0, DisMort = 0, nsim = 1,
    collect_full_output = FALSE)
  need <- c("MPR", "TPR", "QPR", "PSD", "Ueff")
  if (!all(need %in% names(out$sim_df)) || anyNA(out$sim_df[need]))
    stop(outdated)
  # PSD-P, RSD, the Froese and ICES length-based indicators, angler catch and
  # year-to-year CVs need the all-metrics version.
  if (!"metric_info" %in% getNamespaceExports("regSim") ||
      !all(c("preferred_size", "rsd_size", "linf", "vbk") %in%
           names(formals(regSim::make_vulnerability_curves))))
    stop("The installed regSim does not report PSD-P, RSD, the length-based ",
         "indicators or angler catch. Reinstall it with scripts/install_regsim.R, ",
         "restart R and run the script again.")
  # Lorenzen mortality, data-based fecundity and the length-based maturity
  # ogive; an older install stops with an unused-argument error.
  if (!"calibrate_mort_ref" %in% getNamespaceExports("regSim") ||
      !all(c("mat_sd", "eggs_per_kg", "female_frac", "mort_method") %in%
           names(formals(regSim::make_vulnerability_curves))) ||
      is.null(regSim::get_species_preset("walleye")$eggs_per_kg))
    stop("The installed regSim predates Lorenzen mortality and the data-based fecundity presets. ",
         "Reinstall it with scripts/install_regsim.R, restart R and run the script again.")
})

sim_workers <- getOption("regsim.workers", parallelly::availableCores())
if (parallelly::supportsMulticore()) {
  plan(multicore,    workers = sim_workers)
} else {
  plan(multisession, workers = sim_workers)
}
handlers(handler_progress(
  format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || ETA: :eta]",
  clear  = FALSE,
  width  = 100
))

sim_nsim <- function(default) as.integer(getOption("regsim.nsim", default))

# Time-stamped line in the progress log. The full log path is kept inside the
# function, so every worker writes to the same file.
log_line <- local({
  log_file <- getOption("regsim.log", "worker.log")
  path     <- file.path(normalizePath(dirname(log_file)), basename(log_file))
  function(...) {
    cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ..., "\n",
        sep = "", file = path, append = TRUE)
  }
})

# One line per finished combination, written by the worker that ran it.
log_combo <- function(script, i, n, desc, t0) {
  log_line(sprintf("%s  %d/%d  %s  (%.0f s)", script, i, n, desc,
                   as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
