# scripts/lmb_sim.R
#
# Largemouth bass regulation scenario simulations
#
# Growth parameters: Largemouth Bass (South) presets (lmb_south). The southern
# growth pool and how the presets were built are documented in
# R/growth_presets.R and inst/extdata/lmb_growth_presets.xlsx. The manuscript
# case study uses southern moderate growth; slow and fast are still run for the
# sensitivity results in Supplementary Table S1. See also:
#   Allen, M.S., Walters, C.J., Myers, R. 2008. Temporal trends in largemouth
#   bass mortality, with fishery implications. North American Journal of
#   Fisheries Management 28:418-427.
#
# Catch rates (U0, the share of fully vulnerable fish caught each year):
# 0.10, 0.25 and 0.50, each run at 55% and 90% voluntary release, so the
# exploitation rate U is 0.045 to 0.225 at 55% release and 0.01 to 0.05 at 90%.
# Kerns et al. (2015, NAJFM 35:681-689, p. 687) estimated an annual capture
# rate of 23% in central Florida. Allen, Walters, and Myers (2008, NAJFM
# 28:418-427) synthesized 32 estimates spanning 51 years; mean
# exploitation was 0.35 (1976-1989) declining to 0.18 (1990-2003) as voluntary
# release increased.
#
# DisMort low (0.05): low end of the 5-10% catch-and-release mortality of
# non-tournament black bass (Muoneke and Childress 1994, Reviews in Fisheries
# Science 2:123-156, as cited in Sylvia et al. 2021, CJFAS 78:1597-1610).
#
# DisMort high (0.30): Allen, Walters, and Myers (2008) found that discard
# mortality would not negate the benefit of lower exploitation unless it was
# 0.3 or higher, so 0.30 tests that threshold. Tournament conditions (summer
# heat, live-well stress, delayed weigh-in) raise discard mortality: Neal and
# Lopez-Clayton (2001, NAJFM 21:834-842) reported total tournament mortality
# averaging 42% in tropical conditions.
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
# wl_a = 2.75e-6 (north) or 2.96e-6 (south), wl_b = 3.273  (W in g, L in mm; Beamesderfer and North 1995, Table 1)
# mat_size = 230 mm (~9 in.; L50, SD 82 mm), memorable_size = 510 mm (Gabelhouse 1984, 51 cm)
# capsize = 200 mm (50% capture vulnerability; Allen et al. 2008)
# rec_cv = 0.5, amax = 12, ymax = 132, fec_exp = 0.97 (eggs_per_kg 14,600)
sp <- get_species_preset("lmb_south")

# Capture vulnerability shape. cap_spread is the spread of the capture
# logistic as a fraction of capsize: 0.10 follows Allen et al. (2013), and
# 0.01 is near knife-edge. Set dome_start (mm) to make the largest fish less
# vulnerable; vulnerability is 99% at dome_start and 50% at dome_half
# (default 1.2 * dome_start). NULL keeps the curve flat for large fish.
cap_spread <- 0.10
# Dome defaults come from the species preset: on for crappie (Miranda and Dorr
# 2000) and Walleye (Serns and Kempinger 1981), off (sigmoid) otherwise.
dome_start <- if (isTRUE(sp$dome_on)) sp$dome_start else NULL
dome_half  <- if (isTRUE(sp$dome_on)) sp$dome_half  else NULL

# ── Growth presets ────────────────────────────────────────────────────────────
# Largemouth Bass (South): 21 southern growth records (37 N or below). K at the
# 25th/50th/75th percentiles with Linf inversely paired; t0 ordered the same way.
#   Slow:     Linf=666 mm, K=0.160 yr-1, t0=-0.75
#   Moderate: Linf=619 mm, K=0.254 yr-1, t0=-0.33  (manuscript case study)
#   Fast:     Linf=563 mm, K=0.280 yr-1, t0=-0.07
growth_slow     <- get_growth_preset("lmb_south", "slow")
growth_moderate <- get_growth_preset("lmb_south", "moderate")
growth_fast     <- get_growth_preset("lmb_south", "fast")

# ── Catch rates (U0) ─────────────────────────────────────────────────────────
# Low, moderate and high catch rates, each run at 55% and 90% voluntary
# release (see the header). These are U0, not U.
U_df <- data.frame(
  U_label    = c("Low", "Moderate", "High"),
  U          = c(0.10,  0.25,       0.50),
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
# No regulation, a 305-mm minimum, and a 305-508 mm protected slot, each run
# at low and high discard mortality to test Allen, Walters, and Myers (2008):
# discard mortality of 0.3 or higher could negate the benefit of lower
# exploitation.

# Scenario 1: No regulation, low discard mortality. Every fish caught can be
# harvested, but anglers still release 55% or 90% of them voluntarily, and
# those fish die at the discard mortality rate. Scenario 6 runs it at the high
# rate, so each regulation can be compared with no regulation at the same
# discard mortality.
scen1_name        <- "No regulation"
scen1_Harvlim     <- 0
scen1_enable_slot <- FALSE
scen1_slot_type   <- "harvest"
scen1_slot_upper  <- NA_real_
scen1_DisMort     <- 0.05

# Scenario 2: Minimum length 305 mm, low discard mortality
scen2_name        <- "Min. 305 mm, D = 0.05"
scen2_Harvlim     <- 305
scen2_enable_slot <- FALSE
scen2_slot_type   <- "harvest"
scen2_slot_upper  <- NA_real_
scen2_DisMort     <- 0.05   # low end of 5-10% (Muoneke and Childress 1994, as cited in Sylvia et al. 2021)

# Scenario 3: Minimum length 305 mm, high discard mortality
scen3_name        <- "Min. 305 mm, D = 0.30"
scen3_Harvlim     <- 305
scen3_enable_slot <- FALSE
scen3_slot_type   <- "harvest"
scen3_slot_upper  <- NA_real_
scen3_DisMort     <- 0.30   # threshold in Allen, Walters, and Myers 2008

# Scenario 4: Protected slot 305-508 mm, low discard mortality
# Fish 305-508 mm must be released; fish below 305 mm or above 508 mm may be
# harvested.
scen4_name        <- "Protected slot 305-508 mm, D = 0.05"
scen4_Harvlim     <- 305
scen4_enable_slot <- TRUE
scen4_slot_type   <- "protective"
scen4_slot_upper  <- 508
scen4_DisMort     <- 0.05   # low end of 5-10% (Muoneke and Childress 1994, as cited in Sylvia et al. 2021)

# Scenario 5: Protected slot 305-508 mm, high discard mortality
scen5_name        <- "Protected slot 305-508 mm, D = 0.30"
scen5_Harvlim     <- 305
scen5_enable_slot <- TRUE
scen5_slot_type   <- "protective"
scen5_slot_upper  <- 508
scen5_DisMort     <- 0.30   # threshold in Allen, Walters, and Myers 2008

# Scenario 6: No regulation, high discard mortality
scen6_name        <- "No regulation, D = 0.30"
scen6_Harvlim     <- 0
scen6_enable_slot <- FALSE
scen6_slot_type   <- "harvest"
scen6_slot_upper  <- NA_real_
scen6_DisMort     <- 0.30   # threshold in Allen, Walters, and Myers 2008

# ── Scenario table ────────────────────────────────────────────────────────────
scen_params <- data.frame(
  scenario    = c(scen1_name,        scen2_name,        scen3_name,        scen4_name,        scen5_name,        scen6_name),
  Harvlim     = c(scen1_Harvlim,     scen2_Harvlim,     scen3_Harvlim,     scen4_Harvlim,     scen5_Harvlim,     scen6_Harvlim),
  enable_slot = c(scen1_enable_slot, scen2_enable_slot, scen3_enable_slot, scen4_enable_slot, scen5_enable_slot, scen6_enable_slot),
  slot_type   = c(scen1_slot_type,   scen2_slot_type,   scen3_slot_type,   scen4_slot_type,   scen5_slot_type,   scen6_slot_type),
  slot_upper  = c(scen1_slot_upper,  scen2_slot_upper,  scen3_slot_upper,  scen4_slot_upper,  scen5_slot_upper,  scen6_slot_upper),
  DisMort     = c(scen1_DisMort,     scen2_DisMort,     scen3_DisMort,     scen4_DisMort,     scen5_DisMort,     scen6_DisMort),
  stringsAsFactors = FALSE
)

growth_labels <- c("slow", "moderate", "fast")

# Growth CV = coefficient of variation in length at age. 0.15 is the default
# and is used for the manuscript figures; 0.10 and 0.20 are the sensitivity
# runs reported alongside it in Supplementary Table S1.
cv_levels <- c(0.10, 0.15, 0.20)

# Full crossing includes both voluntary release rates.
combos <- merge(
  merge(
    merge(scen_params,
          data.frame(growth_preset = growth_labels, stringsAsFactors = FALSE),
          by = character()),
    U_df,
    by = character()
  ),
  expand.grid(growth_cv = cv_levels, release_legal = c(0.55, 0.90)),
  by = character()
)
combos <- combos[order(combos$scenario, combos$growth_preset, combos$U, combos$growth_cv), ]
rownames(combos) <- NULL

n_combos <- nrow(combos)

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

cat("Largemouth bass (South) simulation\n")
cat("  Combinations :", n_combos, "(5 scenarios x 3 growth x 3 U x 3 growth CV x 2 release rates)\n")
cat("  Replicates   :", nsim, "per combination\n\n")
log_line("Started lmb_sim.R: ", n_combos, " combinations x ", nsim, " replicates, ",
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
      release_legal       = combo$release_legal,
      DisMort             = combo$DisMort,
      nsim                = nsim,
      collect_full_output = FALSE
    )

    d               <- sim_out$sim_df
    d$species       <- "lmb_south"
    d$scenario      <- combo$scenario
    d$growth_preset <- combo$growth_preset
    d$growth_cv     <- combo$growth_cv
    d$U_label       <- combo$U_label
    d$release_legal <- combo$release_legal
    d$U             <- combo$U
    d$U_category    <- combo$U_category
    d$Harvlim       <- combo$Harvlim
    d$DisMort       <- combo$DisMort

    prog()
    log_combo("lmb_sim.R", i, n_combos,
              paste(combo$scenario, combo$growth_preset, sprintf("U %.2f", combo$U),
                    sprintf("CV %.2f", combo$growth_cv), sprintf("release %.2f", combo$release_legal), sep = " | "), t0)
    d
  }, future.seed = TRUE)
})

# ── Assemble and save ─────────────────────────────────────────────────────────
lmb_simulations_df <- bind_rows(results_list)

cat("\nDone.\n")
cat("  lmb_simulations_df:", nrow(lmb_simulations_df), "rows,",
    ncol(lmb_simulations_df), "cols\n")
cat("  Columns:", paste(names(lmb_simulations_df), collapse = ", "), "\n")

saveRDS(lmb_simulations_df, "scripts/lmb_sim_results.rds")
cat("  Saved -> scripts/lmb_sim_results.rds\n")
log_line("Finished lmb_sim.R -> scripts/lmb_sim_results.rds")
