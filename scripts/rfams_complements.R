# scripts/rfams_complements.R
#
# One regSim figure for each figure in the rFAMS articles
# (https://fishr-core-team.github.io/rFAMS/), plus figures for the options
# added alongside them. regSim builds on rFAMS and FSA here rather than
# redoing what they do: natural mortality estimates (rFAMS::est_natmort(),
# which calls FSA::metaM()), FAMS mortality conversions (rFAMS::seeMorts()),
# strong year classes (rFAMS::genRecruits()), growth fits
# (FSA::findGrowthStarts() and FSA::makeGrowthFun()), and the Lake Erie
# Walleye data the rFAMS articles use (FSAdata::WalleyeErie2).
#
#   C01_growth.png              rFAMS Growth
#   C02_mortality.png           rFAMS Mortality
#   C03_weight_length.png       rFAMS Weight-Length
#   C04_benchmark.png           rFAMS Comparing FAMS and Ricker YPR equations
#                               (regSim against rFAMS yprBH_MinLL)
#   C05_minimum_length.png      rFAMS YPR_MinLL: yield against exploitation
#   C06_reach_length.png        rFAMS YPR_MinLL: fish reaching lengths of interest
#   C07_isopleths.png           rFAMS YPR_MinLL: isopleths
#   C08_slot.png                rFAMS YPR_SlotLL
#   C09_by_age.png              rFAMS dynamic pool model: by age
#   C10_recruitment.png         rFAMS dynamic pool model: by year
#   C11_catch.png               rFAMS ggplot2 introduction: harvest and deaths
#   C12_regulation_change.png   added: regulation change part way through
#   C13_stock_recruitment.png   added: Beverton-Holt recruitment, h 0.7
#   C14_release.png             added: voluntary release of legal fish
#   C15_release_big_fish.png    added: release of memorable-size fish only
#   C16_m_estimates.png         rFAMS est_natmort: every FSA::metaM() method for
#                               each growth rate (scripts/m_estimates.R)
#
# Needs the current regSim (scripts/install_regsim.R), rFAMS, FSA (0.10.0 or
# later) and FSAdata.
# Takes several minutes (the isopleth grids and the 500-replicate runs).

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
local({
  need <- c("rFAMS", "FSA", "FSAdata", "RColorBrewer")
  miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss))
    stop("These figures need ", paste(miss, collapse = ", "), ". Install with install.packages(c(",
         paste0('"', miss, '"', collapse = ", "), ")).")
  if (!"release_legal" %in% names(formals(regSim::run_population_simulation)) ||
      !"natural_mortality_estimates" %in% getNamespaceExports("regSim"))
    stop("These figures need the current regSim: run scripts/install_regsim.R")
})

suppressMessages(source("scripts/figure_functions.R"))
source("scripts/complement_functions.R")
out_dir <- "figures/rfams"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_fig <- function(p, name, width, height) {
  f <- file.path(out_dir, paste0(name, ".png"))
  ggsave(f, p, width = width, height = height, dpi = 300, bg = "white")
  cat("  Saved", f, "\n")
}

# Lake Erie Walleye, location 3 in 2010, as in the rFAMS growth article
data("WalleyeErie2", package = "FSAdata")
erie <- WalleyeErie2[WalleyeErie2$loc == 3 & WalleyeErie2$year == 2010, ]

save_fig(fig_c_growth(erie), "C01_growth", 10, 4)
save_fig(fig_c_mortality(), "C02_mortality", 12, 4.6)
save_fig(fig_c_weight(erie), "C03_weight_length", 9, 4.2)

source("scripts/benchmark_rfams.R")         # makes `bench`
save_fig(fig_c_benchmark(bench), "C04_benchmark", 11, 6.5)

save_fig(fig_c_minll_curves(), "C05_minimum_length", 11, 7.5)
save_fig(fig_c_reach(), "C06_reach_length", 10, 7)
grids <- iso_grids()
saveRDS(grids, file.path(out_dir, "isopleth_grids.rds"))
save_fig(fig_c_isopleths(grids), "C07_isopleths", 12, 9.5)
save_fig(fig_c_slot(), "C08_slot", 10, 6.5)
save_fig(fig_c_by_age(), "C09_by_age", 11, 7)
save_fig(fig_c_recruitment(recruitment_runs()), "C10_recruitment", 10, 8.5)
save_fig(fig_c_catch(), "C11_catch", 12, 8)
save_fig(fig_c_regulation_change(regulation_change_runs()), "C12_regulation_change", 11, 7.5)
save_fig(fig_c_sr(), "C13_stock_recruitment", 12, 4.2)
save_fig(fig_c_release(), "C14_release", 12, 5.5)
save_fig(fig_c_release_big(), "C15_release_big_fish", 12, 5.5)
source("scripts/m_estimates.R", local = new.env())  # C16 and scripts/m_estimates.csv
