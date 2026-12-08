# scripts/plot_main_saved.R
#
# Remakes the main-text figures (Figures 1 to 7), the six main-result violin
# figures (Figures S1 to S6) and the deterministic tables from the saved
# results. Runs no simulations. Everything goes to figures/manuscript; both
# Largemouth Bass release shares (55% and 90%) are in the same figures.
#
# Needs scripts/deterministic_grid.rds and the three main results files
# (scripts/lmb_sim_results.rds, scripts/walleye_sim_results_dome.rds,
# scripts/crappie_sim_results_dome.rds).

# Work from the regSim folder: stay there if R is already in it, otherwise go
# to Shiny/regSim in this computer's OneDrive folder.
local({
  if (!file.exists("scripts/sim_setup.R")) {
    dir <- file.path(Sys.getenv("OneDrive", file.path(Sys.getenv("USERPROFILE"), "OneDrive")),
                     "Shiny", "regSim")
    if (!dir.exists(dir))
      stop("Can't find the regSim folder. Open R in it, or put it at ", dir)
    setwd(dir)
  }
})

old <- options(regsim.figure_stage = "main")
source("scripts/ms_figures.R", local = new.env())
options(old)

# Note in worker.log that the main figures are made, so sim_everything.R
# skips them while they stay newer than the results and the figure code
cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  Finished ms_figures.R [main] (plot_main_saved.R)\n",
    sep = "", file = getOption("regsim.log", "worker.log"), append = TRUE)
