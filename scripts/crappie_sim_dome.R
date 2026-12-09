# scripts/crappie_sim_dome.R
#
# Same as scripts/crappie_sim.R except capture vulnerability is dome-shaped
# (largest fish less vulnerable to angling; Miranda and Dorr 2000).
# These are the main manuscript results; crappie_sim.R gives the no-dome
# sensitivity run.
#
# White crappie regulation scenario simulations
#
# Citation:
#   Smith, D.R., Bennett, D.L., Norman, J.D., Allen, M.S. 2025.
#   Live-imaging sonar use in Texas crappie fisheries: Examining
#   population-level responses due to potential increases in exploitation.
#   Fisheries, vuae015. https://doi.org/10.1093/fshmag/vuae015
#
# This script runs every regSim function call explicitly (no wrappers) so the
# model mechanics are visible at each step. The output is crappie_simulations_df,
# raw per-replicate data for you to summarize and plot yourself.
#
# To combine with other species later:
#   all_sims <- dplyr::bind_rows(crappie_simulations_df,
#                                walleye_simulations_df,
#                                lmb_simulations_df)

# Work from the regSim folder: stay there if R is already in it, otherwise go
# to Shiny/regSim in this computer's OneDrive folder. The OneDrive folder
# comes from the system, so this works under any Windows user name.
local({
  if (!file.exists("scripts/sim_setup.R")) {
    dir <- file.path(Sys.getenv("OneDrive", file.path(Sys.getenv("USERPROFILE"), "OneDrive")),
                     "Shiny", "regSim")
    if (!dir.exists(dir))
      stop("Can't find the regSim folder. Open R in it, or put it at ", dir)
    setwd(dir)
  }
})

library(regSim)
library(dplyr)
# Workers, progress bar, and the worker.log progress log
source("scripts/sim_setup.R")

# ── Species preset ────────────────────────────────────────────────────────────
# wl_a = 2.40991e-6, wl_b = 3.375  (W in g, L in mm)
# mat_size = 180 mm, memorable_size = 300 mm (Gabelhouse 1984, 30 cm)
# capsize = 204 mm (50% capture vulnerability)
# rec_cv = 0.8, amax = 8, ymax = 128, fec_exp = 1.27
sp <- get_species_preset("white_crappie")

# Capture vulnerability shape. cap_spread is the spread of the capture
# logistic as a fraction of capsize: 0.10 follows Allen et al. (2013), and
# 0.01 is near knife-edge. Set dome_start (mm) to make the largest fish less
# vulnerable; vulnerability is 99% at dome_start and 50% at dome_half
# (default 1.2 * dome_start). NULL keeps the curve flat for large fish.
cap_spread <- 0.10
# Dome-shaped capture vulnerability from the species preset
# (Miranda and Dorr (2000)): vulnerability is 99% at dome_start and 50% at dome_half.
stopifnot(isTRUE(sp$dome_on))
dome_start <- sp$dome_start
dome_half  <- sp$dome_half

# ── Growth presets ────────────────────────────────────────────────────────────
# Same growth rates as Smith et al. (2025): slow and moderate are the Allen and
# Miranda (1995) curves (mean minus 1 SD and mean of 65 lake-years), and fast
# is the curve Smith et al. (2025) fit to TPWD age-length data from five Texas
# reservoirs, which grow faster than 1 SD above the mean. M comes from
# growth (PaulyLNoT in FSA::metaM(); see get_growth_preset()).
#   Slow:     Linf=333 mm, K=0.325 yr-1, t0= 0.174
#   Moderate: Linf=353 mm, K=0.374 yr-1, t0= 0.197
#   Fast:     Linf=356 mm, K=0.691 yr-1, t0=-0.056
growth_slow     <- get_growth_preset("white_crappie", "slow")
growth_moderate <- get_growth_preset("white_crappie", "moderate")
growth_fast     <- get_growth_preset("white_crappie", "fast")

# ── Exploitation rates: Smith et al. 2025 ────────────────────────────────────
# Six rates: prior creel-survey estimates paired with live-sonar-inflated
# Three representative exploitation levels for scenario comparison.
U_df <- data.frame(
  U_label    = c("Low", "Moderate", "High"),
  U          = c(0.30,  0.50,       0.70) / 0.9,   # Ueff 0.30/0.50/0.70 at 10% release
  U_category = c("Low", "Moderate", "High"),
  stringsAsFactors = FALSE
)

# ── Simulation settings ───────────────────────────────────────────────────────
Ro   <- 10000L    # unfished recruitment (Ro is scaled; use relative comparisons)
nsim <- sim_nsim(10000L)   # Monte Carlo replicates per scenario × growth × U combination

# Fixed seed so reruns reproduce the published numbers. future.seed = TRUE
# below derives each worker's random stream from this, so results are the
# same regardless of how many cores run them.
set.seed(2026)

# ── Regulation scenario parameters ───────────────────────────────────────────
# Five regulations that differ in how long fish are open to harvest before
# they reach memorable length (300 mm). Every scenario uses 9% release
# mortality (Smith et al. 2025).

# Scenario 1: Maximum length limit 305 mm (12 in.), no minimum.
# All fish up to 12 in. may be harvested; fish over 12 in. must be released.
# Illustrates growth overfishing: large fecund fish are protected, but
# removing fish before they reach full size suppresses YPR and egg production.
scen1_name        <- "Max. 305 mm"
scen1_Harvlim     <- 0
scen1_enable_slot <- FALSE
scen1_slot_type   <- "harvest"   # slot args are ignored when enable_slot=FALSE
scen1_slot_upper  <- NA_real_
scen1_enable_max  <- TRUE
scen1_max_size    <- 305
scen1_DisMort     <- 0.09        # 9% release mortality (Smith et al. 2025)

# Scenario 2: No regulation.
# Common in many crappie fisheries; all fish are harvestable regardless of
# size. Serves as the unregulated baseline.
scen2_name        <- "No regulation"
scen2_Harvlim     <- 0
scen2_enable_slot <- FALSE
scen2_slot_type   <- "harvest"
scen2_slot_upper  <- NA_real_
scen2_enable_max  <- FALSE
scen2_max_size    <- NA_real_
scen2_DisMort     <- 0.09

# Scenario 3: Harvest slot 254-356 mm (10-14 in.)
# Fish within the 10-14 in. slot are harvestable; fish below 10 in. or above
# 14 in. must be released. L-infinity is 333-356 mm for the three growth
# rates, so few fish reach 356 mm and the slot works almost like the 254-mm
# minimum.
scen3_name        <- "Harvest slot 254-356 mm"
scen3_Harvlim     <- 254
scen3_enable_slot <- TRUE
scen3_slot_type   <- "harvest"   # fish WITHIN [Harvlim, slot_upper] are harvestable
scen3_slot_upper  <- 356         # 14 in. = 355.6 mm, rounded to 356 mm
scen3_enable_max  <- FALSE
scen3_max_size    <- NA_real_
scen3_DisMort     <- 0.09

# Scenario 4: Minimum length 254 mm (10 in.)
# Most common state minimum for white crappie. Status quo benchmark.
scen4_name        <- "Min. 254 mm"
scen4_Harvlim     <- 254
scen4_enable_slot <- FALSE
scen4_slot_type   <- "harvest"
scen4_slot_upper  <- NA_real_
scen4_enable_max  <- FALSE
scen4_max_size    <- NA_real_
scen4_DisMort     <- 0.09

# Scenario 5: Minimum length 279 mm (11 in.)
# A stricter minimum, closer to memorable length.
scen5_name        <- "Min. 279 mm"
scen5_Harvlim     <- 279
scen5_enable_slot <- FALSE
scen5_slot_type   <- "harvest"
scen5_slot_upper  <- NA_real_
scen5_enable_max  <- FALSE
scen5_max_size    <- NA_real_
scen5_DisMort     <- 0.09

# ── Scenario table ────────────────────────────────────────────────────────────
scen_params <- data.frame(
  scenario         = c(scen1_name,        scen2_name,        scen3_name,        scen4_name,        scen5_name),
  Harvlim          = c(scen1_Harvlim,     scen2_Harvlim,     scen3_Harvlim,     scen4_Harvlim,     scen5_Harvlim),
  enable_slot      = c(scen1_enable_slot, scen2_enable_slot, scen3_enable_slot, scen4_enable_slot, scen5_enable_slot),
  slot_type        = c(scen1_slot_type,   scen2_slot_type,   scen3_slot_type,   scen4_slot_type,   scen5_slot_type),
  slot_upper       = c(scen1_slot_upper,  scen2_slot_upper,  scen3_slot_upper,  scen4_slot_upper,  scen5_slot_upper),
  enable_max_limit = c(scen1_enable_max,  scen2_enable_max,  scen3_enable_max,  scen4_enable_max,  scen5_enable_max),
  max_harvest_size = c(scen1_max_size,    scen2_max_size,    scen3_max_size,    scen4_max_size,    scen5_max_size),
  DisMort          = c(scen1_DisMort,     scen2_DisMort,     scen3_DisMort,     scen4_DisMort,     scen5_DisMort),
  stringsAsFactors = FALSE
)

growth_labels <- c("slow", "moderate", "fast")

# Growth CV = coefficient of variation in length at age. 0.15 is the default
# and is used for the manuscript figures; 0.10 and 0.20 are the sensitivity
# runs reported alongside it in Supplementary Table S1.
cv_levels <- c(0.10, 0.15, 0.20)

# Full crossing: 5 scenarios × 3 growth × 3 U × 3 growth CV = 135 combinations
combos <- merge(
  merge(
    merge(scen_params,
          data.frame(growth_preset = growth_labels, stringsAsFactors = FALSE),
          by = character()),
    U_df,
    by = character()
  ),
  data.frame(growth_cv = cv_levels),
  by = character()
)
combos <- combos[order(combos$scenario, combos$growth_preset, combos$U, combos$growth_cv), ]
rownames(combos) <- NULL

n_combos <- nrow(combos)  # 135

# ── Pre-compute cached inputs (bins depend on growth_preset, gmat on
#    growth_preset x growth CV;
#    vc depends on scenario × growth_preset but NOT on U) ─────────────────────
growth_presets_list <- list(
  slow     = growth_slow,
  moderate = growth_moderate,
  fast     = growth_fast
)

bins_cache <- vector("list", length(growth_presets_list))
names(bins_cache) <- names(growth_presets_list)
gmat_cache <- list()   # keyed by "<growth preset> <growth CV>"

for (gp in names(growth_presets_list)) {
  g <- growth_presets_list[[gp]]
  bins_cache[[gp]] <- make_length_bins(Linf = g$linf)
  for (cv in cv_levels) {
    gmat_cache[[paste(gp, cv)]] <- make_growth_matrix(
      Linf          = g$linf,
      vbk           = g$vbk,
      t0            = g$t0,
      bin_midpoints = bins_cache[[gp]]$bin_midpoints,
      length_bins   = bins_cache[[gp]]$length_bins,
      growth_cv     = cv,
      Amax          = sp$amax
    )
  }
}

vc_cache <- list()
for (i in seq_len(nrow(combos))) {
  combo <- combos[i, ]
  key   <- paste(combo$scenario, combo$growth_preset, sep = "\n")
  if (is.null(vc_cache[[key]])) {
    vc_cache[[key]] <- make_vulnerability_curves(
      bin_midpoints    = bins_cache[[combo$growth_preset]]$bin_midpoints,
      Capsize          = sp$capsize,
      cap_spread       = cap_spread,
      dome_start       = dome_start,
      dome_half        = dome_half,
      Harvlim          = combo$Harvlim,
      mat_size         = sp$mat_size,
      memorable_size   = sp$memorable_size,
      stock_size       = sp$stock_size,
      trophy_size      = sp$trophy_size,
      quality_size     = sp$quality_size,
      preferred_size   = sp$preferred_size,
      rsd_size         = min(combos$Harvlim[combos$Harvlim > 0]),
      linf             = growth_presets_list[[combo$growth_preset]]$linf,
      vbk              = growth_presets_list[[combo$growth_preset]]$vbk,
      wl_a             = sp$wl_a,
      wl_b             = sp$wl_b,
      nat_mort         = growth_presets_list[[combo$growth_preset]]$nat_mort,
      fec_exp          = sp$fec_exp,
      mat_sd           = sp$mat_sd,
      eggs_per_kg      = sp$eggs_per_kg,
      female_frac      = sp$female_frac,
      mort_method      = "lorenzen",
      Growth_matrix    = gmat_cache[[paste(combo$growth_preset, 0.15)]]$Growth_matrix,
      recruit_dist     = gmat_cache[[paste(combo$growth_preset, 0.15)]]$recruit_dist,
      enable_slot      = combo$enable_slot,
      slot_type        = combo$slot_type,
      slot_upper       = if (!is.na(combo$slot_upper)) combo$slot_upper else NULL,
      enable_max_limit = isTRUE(combo$enable_max_limit),
      max_harvest_size = if (!is.na(combo$max_harvest_size)) combo$max_harvest_size else NULL
    )
  }
}

cat("White crappie simulation (dome-shaped capture)\n")
cat("  Combinations :", n_combos, "(5 scenarios x 3 growth x 3 U x 3 growth CV)\n")
cat("  Replicates   :", nsim, "per combination\n\n")
log_line("Started crappie_sim_dome.R: ", n_combos, " combinations x ", nsim, " replicates, ",
         sim_workers, " workers")

# ── Main simulation loop ──────────────────────────────────────────────────────
# sim_df columns: sim, YPR, SPR, PSD, PSDM, QPR, MPR, TPR, MeanLengthHarvested, Recruit
#   MPR = memorable-size fish in the population per 100 recruits
#   TPR = trophy-size fish in the population per 100 recruits
#   QPR = quality-size fish in the population per 100 recruits
#   PSD = proportion of stock-size fish that are quality size
#   SPR = stock egg production relative to the unfished equilibrium
#         (stochastic; may exceed 1 in favourable recruitment years)
results_list <- with_progress({
  # NB: do not name this `p`; with_progress() evaluates this block in the
  # caller's environment, so `p` would leak into .GlobalEnv and shadow
  # shiny::p() (the <p> tag), breaking any Shiny app launched in the same
  # session.
  prog <- progressr::progressor(steps = n_combos)
  future_lapply(seq_len(n_combos), function(i) {
    t0    <- Sys.time()
    combo <- combos[i, ]
    key   <- paste(combo$scenario, combo$growth_preset, sep = "\n")

    bins <- bins_cache[[combo$growth_preset]]
    gmat <- gmat_cache[[paste(combo$growth_preset, combo$growth_cv)]]
    vc   <- vc_cache[[key]]

    sim_out <- run_population_simulation(
      bin_midpoints       = bins$bin_midpoints,
      length_bins         = bins$length_bins,
      Growth_matrix       = gmat$Growth_matrix,
      recruit_dist        = gmat$recruit_dist,
      Vulcap_bins         = vc$Vulcap_bins,
      Vulharv_bins        = vc$Vulharv_bins,
      trophyvul_bins      = vc$trophyvul_bins,
      stockvul_bins       = vc$stockvul_bins,
      trophy_bins         = vc$trophy_bins,
      quality_bins        = vc$quality_bins,
      preferred_bins      = vc$preferred_bins,
      rsd_bins            = vc$rsd_bins,
      length_ref          = vc$length_ref,
      Fec_bins            = vc$Fec_bins,
      Wt_bins             = vc$Wt_bins,
      S_bins              = vc$S_bins,
      Amax                = sp$amax,
      Ymax                = sp$ymax,
      Ro                  = Ro,
      rec_cv              = sp$rec_cv,
      U                   = combo$U,
      release_legal       = 0.10,
      DisMort             = combo$DisMort,
      nsim                = nsim,
      collect_full_output = FALSE
    )

    d               <- sim_out$sim_df
    d$species       <- "white_crappie"
    d$scenario      <- combo$scenario
    d$growth_preset <- combo$growth_preset
    d$growth_cv     <- combo$growth_cv
    d$U_label       <- combo$U_label
    d$release_legal <- 0.10
    d$U             <- combo$U
    d$U_category    <- combo$U_category
    d$Harvlim       <- combo$Harvlim
    d$DisMort       <- combo$DisMort

    prog()
    log_combo("crappie_sim_dome.R", i, n_combos,
              paste(combo$scenario, combo$growth_preset, sprintf("U %.2f", combo$U),
                    sprintf("CV %.2f", combo$growth_cv), sep = " | "), t0)
    d
  }, future.seed = TRUE)
})

# ── Assemble and save ─────────────────────────────────────────────────────────
crappie_simulations_df <- bind_rows(results_list)

cat("\nDone.\n")
cat("  crappie_simulations_df:", nrow(crappie_simulations_df), "rows,",
    ncol(crappie_simulations_df), "cols\n")
cat("  Columns:", paste(names(crappie_simulations_df), collapse = ", "), "\n")

saveRDS(crappie_simulations_df, "scripts/crappie_sim_results_dome.rds")
cat("  Saved -> scripts/crappie_sim_results_dome.rds\n")
log_line("Finished crappie_sim_dome.R -> scripts/crappie_sim_results_dome.rds")
