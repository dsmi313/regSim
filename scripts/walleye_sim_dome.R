# scripts/walleye_sim_dome.R
#
# Same as scripts/walleye_sim.R except capture vulnerability is dome-shaped
# (largest fish less vulnerable to angling; Serns and Kempinger 1981).
# These are the main manuscript results; walleye_sim.R gives the no-dome
# sensitivity run.
#
# Walleye regulation scenario simulations
#
# Growth parameters: Walleye presets, quartiles of the FishBase records and the
# populations in Quist et al. (2003, Table A.1; see R/growth_presets.R):
#   Quist, M.C., Guy, C.S., Schultz, R.D., Stephen, J.L. 2003.
#   Latitudinal comparisons of walleye growth in North America and factors
#   influencing growth of walleyes in Kansas reservoirs.
#   North American Journal of Fisheries Management 23:677-692.
#
# Exploitation rates span documented walleye fisheries. Exploitation typically
# averages 20-30% (Colby et al. 1979; 17.5-26.8% at Escanaba Lake, Wisconsin);
# Haglund, Isermann, and Sass (2016, NAJFM 36:1315-1324) reported an average of
# ~34% at Escanaba Lake over several decades before harvest elimination.
# Upper range represents heavily exploited systems.
#
# DisMort = 0.10: Payer et al. (1989, NAJFM 9:188-192) found 5% hooking
# mortality of walleyes released by anglers in Klawitter's Pond (10% on
# leeches, 0% on artificial lures) and 16% in Clubhouse Pond, unadjusted for
# natural mortality. Reeves and Bruesewitz (2007, NAJFM 27:443-452) found 0%
# in May, below 20 C, and 12.2% in July-August at Mille Lacs. 0.10 is within
# that range, toward the warm-water end.
#
# To combine with other species:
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
# wl_a = 3.52e-6, wl_b = 3.18  (W in g, L in mm; Allen et al. 2013, Table 1)
# mat_size = 451 mm (~18 in.; L50, SD 61 mm), memorable_size = 630 mm (Gabelhouse 1984, 63 cm)
# capsize = 300 mm (50% capture vulnerability; Allen et al. 2013)
# rec_cv = 1.1, amax = 15, ymax = 135, fec_exp = 0.95 (eggs_per_kg 57,600)
sp <- get_species_preset("walleye")

# Capture vulnerability shape. cap_spread is the spread of the capture
# logistic as a fraction of capsize: 0.10 follows Allen et al. (2013), and
# 0.01 is near knife-edge. Set dome_start (mm) to make the largest fish less
# vulnerable; vulnerability is 99% at dome_start and 50% at dome_half
# (default 1.2 * dome_start). NULL keeps the curve flat for large fish.
cap_spread <- 0.10
# Dome-shaped capture vulnerability from the species preset
# (Serns and Kempinger (1981)): vulnerability is 99% at dome_start and 50% at dome_half.
stopifnot(isTRUE(sp$dome_on))
dome_start <- sp$dome_start
dome_half  <- sp$dome_half

# ── Growth presets ────────────────────────────────────────────────────────────
# Quartiles of 118 Walleye growth records: 44 FishBase records plus the 74
# populations in Quist et al. (2003) Table A.1 (inst/extdata/growth_records.csv;
# built by inst/extdata/growth_defaults.R). Slow = 75th percentile Linf with
# 25th percentile K and t0; moderate = medians; fast = 25th percentile Linf
# with 75th percentile K and t0. M comes from growth (PaulyLNoT in
# FSA::metaM(); see get_growth_preset()).
#   Slow:     Linf=779 mm, K=0.216 yr-1, t0=-0.62
#   Moderate: Linf=694 mm, K=0.262 yr-1, t0=-0.33
#   Fast:     Linf=603 mm, K=0.342 yr-1, t0= 0.00
growth_slow     <- get_growth_preset("walleye", "slow")
growth_moderate <- get_growth_preset("walleye", "moderate")
growth_fast     <- get_growth_preset("walleye", "fast")

# ── Exploitation rates: Colby et al. 1979; Haglund et al. 2016 ───────────────
# Prior and elevated estimates at low / moderate / high effort.
# Typical exploitation 20-30% (Colby et al. 1979; 17.5-26.8% at Escanaba Lake);
# long-term Escanaba mean ~34% (Haglund et al. 2016). Range capped at 50%.
U_df <- data.frame(
  U_label    = c("Low", "Moderate", "High"),
  U          = c(0.15,  0.30,       0.50) / 0.9,   # Ueff 0.15/0.30/0.50 at 10% release
  U_category = c("Low", "Moderate", "High"),
  stringsAsFactors = FALSE
)

# ── Simulation settings ───────────────────────────────────────────────────────
Ro   <- 10000L
nsim <- sim_nsim(10000L)

# Fixed seed so reruns reproduce the published numbers. future.seed = TRUE
# below derives each worker's random stream from this, so results are the
# same regardless of how many cores run them.
set.seed(2026)

# ── Regulation scenario parameters ───────────────────────────────────────────
# Five regulations that differ in where harvest falls relative to length at
# maturity (L50 451 mm). Every scenario uses 10% release mortality:
# conservative; Payer et al. 1989 (0-16%), Reeves and Bruesewitz 2007 (0-12.2%).

# Scenario 1: No regulation. Every fish caught can be harvested, so nothing
# is released and release mortality has no effect. Reference regulation for
# the Walleye comparisons, as for the other two species.
scen1_name        <- "No regulation"
scen1_Harvlim     <- 0
scen1_enable_slot <- FALSE
scen1_slot_type   <- "harvest"
scen1_slot_upper  <- NA_real_
scen1_DisMort     <- 0.10

# Scenario 2: Minimum length 457 mm (18 in.)
# Conservative regulation used in trophy-focused or recovering stocks.
scen2_name        <- "Min. 457 mm"
scen2_Harvlim     <- 457
scen2_enable_slot <- FALSE
scen2_slot_type   <- "harvest"
scen2_slot_upper  <- NA_real_
scen2_DisMort     <- 0.10

# Scenario 3: Minimum length 508 mm (20 in.)
# A minimum above L50: about 82% of females are mature at 508 mm.
scen3_name        <- "Min. 508 mm"
scen3_Harvlim     <- 508
scen3_enable_slot <- FALSE
scen3_slot_type   <- "harvest"
scen3_slot_upper  <- NA_real_
scen3_DisMort     <- 0.10

# Scenario 4: Harvest slot 356-457 mm (14-18 in.)
# Fish within the slot may be harvested; fish below 356 mm or above 457 mm
# must be released.
scen4_name        <- "Harvest slot 356-457 mm"
scen4_Harvlim     <- 356
scen4_enable_slot <- TRUE
scen4_slot_type   <- "harvest"   # fish WITHIN [Harvlim, slot_upper] are harvestable
scen4_slot_upper  <- 457
scen4_DisMort     <- 0.10

# Scenario 5: Harvest slot 406-559 mm (16-22 in.)
# Fish within the slot may be harvested; fish below 406 mm or above 559 mm
# must be released. One slot for every growth rate, since a regulation can't
# be set for one growth rate.
scen5_name        <- "Harvest slot 406-559 mm"
scen5_Harvlim     <- 406
scen5_enable_slot <- TRUE
scen5_slot_type   <- "harvest"
scen5_slot_upper  <- 559
scen5_DisMort     <- 0.10

# ── Scenario table ────────────────────────────────────────────────────────────
scen_params <- data.frame(
  scenario    = c(scen1_name,        scen2_name,        scen3_name,        scen4_name,        scen5_name),
  Harvlim     = c(scen1_Harvlim,     scen2_Harvlim,     scen3_Harvlim,     scen4_Harvlim,     scen5_Harvlim),
  enable_slot = c(scen1_enable_slot, scen2_enable_slot, scen3_enable_slot, scen4_enable_slot, scen5_enable_slot),
  slot_type   = c(scen1_slot_type,   scen2_slot_type,   scen3_slot_type,   scen4_slot_type,   scen5_slot_type),
  slot_upper  = c(scen1_slot_upper,  scen2_slot_upper,  scen3_slot_upper,  scen4_slot_upper,  scen5_slot_upper),
  DisMort     = c(scen1_DisMort,     scen2_DisMort,     scen3_DisMort,     scen4_DisMort,     scen5_DisMort),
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
      bin_midpoints  = bins_cache[[combo$growth_preset]]$bin_midpoints,
      Capsize        = sp$capsize,
      cap_spread       = cap_spread,
      dome_start       = dome_start,
      dome_half        = dome_half,
      Harvlim        = combo$Harvlim,
      mat_size       = sp$mat_size,
      memorable_size = sp$memorable_size,
      stock_size       = sp$stock_size,
      trophy_size      = sp$trophy_size,
      quality_size     = sp$quality_size,
      preferred_size   = sp$preferred_size,
      rsd_size         = min(combos$Harvlim[combos$Harvlim > 0]),
      linf             = growth_presets_list[[combo$growth_preset]]$linf,
      vbk              = growth_presets_list[[combo$growth_preset]]$vbk,
      wl_a           = sp$wl_a,
      wl_b           = sp$wl_b,
      nat_mort       = growth_presets_list[[combo$growth_preset]]$nat_mort,
      fec_exp        = sp$fec_exp,
      mat_sd         = sp$mat_sd,
      eggs_per_kg    = sp$eggs_per_kg,
      female_frac    = sp$female_frac,
      mort_method    = "lorenzen",
      Growth_matrix  = gmat_cache[[paste(combo$growth_preset, 0.15)]]$Growth_matrix,
      recruit_dist   = gmat_cache[[paste(combo$growth_preset, 0.15)]]$recruit_dist,
      enable_slot    = combo$enable_slot,
      slot_type      = combo$slot_type,
      slot_upper     = if (!is.na(combo$slot_upper)) combo$slot_upper else NULL
    )
  }
}

cat("Walleye simulation (dome-shaped capture)\n")
cat("  Combinations :", n_combos, "(5 scenarios x 3 growth x 3 U x 3 growth CV)\n")
cat("  Replicates   :", nsim, "per combination\n\n")
log_line("Started walleye_sim_dome.R: ", n_combos, " combinations x ", nsim, " replicates, ",
         sim_workers, " workers")

# ── Main simulation loop ──────────────────────────────────────────────────────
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
    d$species       <- "walleye"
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
    log_combo("walleye_sim_dome.R", i, n_combos,
              paste(combo$scenario, combo$growth_preset, sprintf("U %.2f", combo$U),
                    sprintf("CV %.2f", combo$growth_cv), sep = " | "), t0)
    d
  }, future.seed = TRUE)
})

# ── Assemble and save ─────────────────────────────────────────────────────────
walleye_simulations_df <- bind_rows(results_list)

cat("\nDone.\n")
cat("  walleye_simulations_df:", nrow(walleye_simulations_df), "rows,",
    ncol(walleye_simulations_df), "cols\n")
cat("  Columns:", paste(names(walleye_simulations_df), collapse = ", "), "\n")

saveRDS(walleye_simulations_df, "scripts/walleye_sim_results_dome.rds")
cat("  Saved -> scripts/walleye_sim_results_dome.rds\n")
log_line("Finished walleye_sim_dome.R -> scripts/walleye_sim_results_dome.rds")
