# scripts/deterministic_sensitivity.R
#
# Deterministic runs for the sensitivity figures in the supplement: every
# regulation in the main simulation scripts, at every growth rate, across
# exploitation rates from 0 to 100% in steps of 1%, under the main settings
# and under nine sensitivity settings. Recruitment is constant (rec_cv = 0,
# one replicate), so outputs are the per-recruit values the stochastic runs
# average to. Settings match scripts/deterministic_grid.R and
# scripts/sensitivity_runs.R: growth CV 0.15, capture spread 10% of capsize,
# dome-shaped capture for White Crappie and Walleye, sigmoid capture for
# Largemouth Bass, and Lorenzen natural mortality.
#
# Settings (label in the `setting` column, same labels as sensitivity_runs.R):
#   "Main"                      main settings
#   "M_multiplier 0.75", "M_multiplier 1.25"
#                               natural mortality input times 0.75 or 1.25
#   "Growth CV 0.10", "Growth CV 0.20"
#                               CV of length at age 0.10 or 0.20 instead of 0.15
#   "capture_multiplier 0.75", "capture_multiplier 1.25"
#                               capture length (Capsize) times 0.75 or 1.25
#   "No dome"                   sigmoid capture for White Crappie and Walleye
#   "DD recruitment"            Beverton-Holt recruitment, steepness 0.7
#   "DD growth"                 density-dependent growth, tau = 1.11
#
# Output: scripts/deterministic_sensitivity.rds, one row per setting,
# species, regulation, growth rate and U, with every output in
# run_population_simulation()'s sim_df.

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

# ── Settings (same as the main scripts) ──────────────────────────────────────
growth_cv  <- 0.15
cap_spread <- 0.10                    # capture logistic spread, fraction of capsize
U_grid     <- sort(unique(c(seq(0, 1, by = 0.01), c(0.15, 0.30, 0.50, 0.70) / 0.9)))
Ro         <- 1000                    # outputs are per recruit, so Ro only scales
growths    <- c("slow", "moderate", "fast")

# ── Regulations (copied from the main simulation scripts; keep them in step) ─
# slot_type NA = no slot; max_size NA = no maximum length limit
reg <- function(scenario, Harvlim = 0, slot_type = NA_character_, slot_upper = NA_real_,
                max_size = NA_real_, DisMort)
  data.frame(scenario, Harvlim, slot_type, slot_upper, max_size, DisMort)
species_runs <- list(
  white_crappie = list(dome = TRUE, regs = rbind(        # crappie_sim_dome.R
    reg("Max. 305 mm", max_size = 305, DisMort = 0.09),
    reg("No regulation", DisMort = 0.09),
    reg("Harvest slot 254-356 mm", 254, "harvest", 356, DisMort = 0.09),
    reg("Min. 254 mm", 254, DisMort = 0.09),
    reg("Min. 279 mm", 279, DisMort = 0.09))),
  walleye = list(dome = TRUE, regs = rbind(              # walleye_sim_dome.R
    reg("No regulation", DisMort = 0.10),
    reg("Min. 457 mm", 457, DisMort = 0.10),
    reg("Min. 508 mm", 508, DisMort = 0.10),
    reg("Harvest slot 356-457 mm", 356, "harvest", 457, DisMort = 0.10),
    reg("Harvest slot 406-559 mm", 406, "harvest", 559, DisMort = 0.10))),
  lmb_south = list(dome = FALSE, regs = rbind(           # lmb_sim.R
    reg("No regulation", DisMort = 0.05),
    reg("No regulation, D = 0.30", DisMort = 0.30),
    reg("Min. 305 mm, D = 0.05", 305, DisMort = 0.05),
    reg("Min. 305 mm, D = 0.30", 305, DisMort = 0.30),
    reg("Protected slot 305-508 mm, D = 0.05", 305, "protective", 508, DisMort = 0.05),
    reg("Protected slot 305-508 mm, D = 0.30", 305, "protective", 508, DisMort = 0.30)))
)

# Each setting: the changes from the main settings, and the species it covers
settings <- list(
  "Main"                    = list(),
  "M_multiplier 0.75"       = list(M_multiplier = 0.75),
  "M_multiplier 1.25"       = list(M_multiplier = 1.25),
  "Growth CV 0.10"          = list(growth_cv = 0.10),
  "Growth CV 0.20"          = list(growth_cv = 0.20),
  "capture_multiplier 0.75" = list(capture_multiplier = 0.75),
  "capture_multiplier 1.25" = list(capture_multiplier = 1.25),
  "No dome"                 = list(no_dome = TRUE, species = c("white_crappie", "walleye")),
  "DD recruitment"          = list(enable_ddr = TRUE, steepness = 0.7),
  "DD growth"               = list(enable_ddg = TRUE, ddg_tau = 1.11)
)
`%||%` <- function(a, b) if (is.null(a)) b else a

# ── One setting, species, growth rate and regulation across the U grid ──────
run_one <- function(setting, species_key, growth, i, release_legal) {
  t0   <- Sys.time()
  s    <- settings[[setting]]
  sp   <- get_species_preset(species_key)
  runs <- species_runs[[species_key]]
  r    <- runs$regs[i, ]
  g    <- get_growth_preset(species_key, growth)
  dome <- runs$dome && !isTRUE(s[["no_dome"]])
  b    <- make_length_bins(Linf = g$linf)
  gm   <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0,
                             bin_midpoints = b$bin_midpoints, length_bins = b$length_bins,
                             growth_cv = s[["growth_cv"]] %||% growth_cv, Amax = sp$amax)
  vc <- make_vulnerability_curves(
    bin_midpoints    = b$bin_midpoints,
    Capsize          = sp$capsize * (s[["capture_multiplier"]] %||% 1),
    cap_spread       = cap_spread,
    dome_start       = if (dome) sp$dome_start else NULL,
    dome_half        = if (dome) sp$dome_half else NULL,
    Harvlim          = r$Harvlim,
    mat_size         = sp$mat_size,
    memorable_size   = sp$memorable_size,
    stock_size       = sp$stock_size,
    trophy_size      = sp$trophy_size,
    quality_size     = sp$quality_size,
    preferred_size   = sp$preferred_size,
    rsd_size         = min(runs$regs$Harvlim[runs$regs$Harvlim > 0]),
    linf             = g$linf,
    vbk              = g$vbk,
    wl_a             = sp$wl_a,
    wl_b             = sp$wl_b,
    nat_mort         = g$nat_mort * (s[["M_multiplier"]] %||% 1),
    fec_exp          = sp$fec_exp,
    mat_sd           = sp$mat_sd,
    eggs_per_kg      = sp$eggs_per_kg,
    female_frac      = sp$female_frac,
    mort_method      = "lorenzen",
    Growth_matrix    = gm$Growth_matrix,
    recruit_dist     = gm$recruit_dist,
    enable_slot      = !is.na(r$slot_type),
    slot_type        = if (is.na(r$slot_type)) "harvest" else r$slot_type,
    slot_upper       = if (is.na(r$slot_upper)) NULL else r$slot_upper,
    enable_max_limit = !is.na(r$max_size),
    max_harvest_size = if (is.na(r$max_size)) NULL else r$max_size
  )
  out <- vector("list", length(U_grid))
  for (j in seq_along(U_grid)) {
    o <- run_population_simulation(
      bin_midpoints  = b$bin_midpoints,
      length_bins    = b$length_bins,
      Growth_matrix  = gm$Growth_matrix,
      recruit_dist   = gm$recruit_dist,
      Vulcap_bins    = vc$Vulcap_bins,
      Vulharv_bins   = vc$Vulharv_bins,
      trophyvul_bins = vc$trophyvul_bins,
      stockvul_bins  = vc$stockvul_bins,
      trophy_bins    = vc$trophy_bins,
      quality_bins   = vc$quality_bins,
      preferred_bins = vc$preferred_bins,
      rsd_bins       = vc$rsd_bins,
      length_ref     = vc$length_ref,
      Fec_bins       = vc$Fec_bins,
      Wt_bins        = vc$Wt_bins,
      S_bins         = vc$S_bins,
      Amax           = sp$amax,
      Ymax           = sp$ymax,
      Ro             = Ro,
      rec_cv         = 0,
      U              = U_grid[j],
      release_legal  = release_legal,
      DisMort        = r$DisMort,
      nsim           = 1,
      enable_ddr     = isTRUE(s[["enable_ddr"]]),
      steepness      = s[["steepness"]] %||% 0.7,
      enable_ddg     = isTRUE(s[["enable_ddg"]]),
      ddg_tau        = s[["ddg_tau"]] %||% 1.11,
      mean_length_at_age = gm$mean_length_at_age,
      vbk            = g$vbk,
      collect_full_output = FALSE
    )
    out[[j]] <- cbind(data.frame(setting = setting, species = species_key, scenario = r$scenario,
                                 growth_preset = growth, DisMort = r$DisMort, U = U_grid[j], release_legal = release_legal),
                      o$sim_df)
  }
  log_combo("deterministic_sensitivity.R", i, nrow(runs$regs),
            paste(setting, species_key, growth, r$scenario, sep = " | "), t0)
  bind_rows(out)
}

tasks <- do.call(rbind, lapply(names(settings), function(st) {
  sps <- settings[[st]][["species"]] %||% names(species_runs)
  do.call(rbind, lapply(sps, function(k)
    expand.grid(setting = st, species = k, growth = growths,
                i = seq_len(nrow(species_runs[[k]]$regs)),
                release_legal = if (k == "lmb_south") c(0.55, 0.90) else 0.10, stringsAsFactors = FALSE)))
}))

cat("Deterministic sensitivity runs:", nrow(tasks), "setting x species x growth x regulation runs,",
    length(U_grid), "exploitation rates each\n")
log_line("Started deterministic_sensitivity.R: ", nrow(tasks), " runs x ", length(U_grid),
         " exploitation rates, ", sim_workers, " workers")

out <- with_progress({
  prog <- progressr::progressor(steps = nrow(tasks))
  future_lapply(seq_len(nrow(tasks)), function(k) {
    res <- run_one(tasks$setting[k], tasks$species[k], tasks$growth[k], tasks$i[k], tasks$release_legal[k])
    prog()
    res
  }, future.seed = TRUE)
})
det_sens <- bind_rows(out)

cat("\nDone.\n")
print(count(det_sens, setting, species))
saveRDS(det_sens, "scripts/deterministic_sensitivity.rds")
cat("  Saved -> scripts/deterministic_sensitivity.rds\n")
log_line("Finished deterministic_sensitivity.R -> scripts/deterministic_sensitivity.rds")
