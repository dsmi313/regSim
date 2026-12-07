# scripts/sensitivity_runs.R
#
# Sensitivity runs for the manuscript limitations section. Each run changes one
# assumption from the main case-study settings and holds everything else fixed
# (growth CV = 0.15, capture spread 10% of capsize, same scenarios,
# exploitation rates, discard mortality, replicates, and seed). Main settings: dome-shaped capture for crappie and
# Walleye (crappie_sim_dome.R, walleye_sim_dome.R), sigmoid capture for
# largemouth bass (lmb_sim.R).
#
# Sensitivity runs (label in the `sensitivity` column):
#   "Fixed M"            Crappie and Walleye, slow and fast growth only. Natural
#                        mortality held at the moderate-growth value, so growth
#                        scenarios no longer differ in M (crappie and Walleye M
#                        come from growth with the PaulyLNoT equation). Moderate
#                        growth is unchanged from the main run.
#   "Fecundity exp 1.0"  All three species. Fecundity proportional to weight
#                        (isometric) instead of the preset exponents (White
#                        Crappie 1.27, Walleye 0.95, Largemouth Bass 0.97).
#   "Walleye dome 560-620 mm"  Walleye dome from Newby et al. (2000) ages 3-5 vs
#                        6-8 converted to lengths with moderate growth, instead
#                        of 430-600 mm (Serns and Kempinger 1981).
#   "LMB dome 510-619 mm"  Largemouth bass with a placeholder dome (memorable
#                        length to L-infinity). No data support a dome for
#                        largemouth bass; this shows what one would do.
#   "DD recruitment"     All three species. Beverton-Holt recruitment with
#                        steepness 0.7 (the regSim default; recruitment falls
#                        as egg production falls), instead of recruitment
#                        independent of spawners. SPR is then egg production
#                        relative to the unfished equilibrium.
#   "DD growth"          All three species, with tau = 1.11 and K fixed.
#                        Growth responds to abundance; mortality follows length.
#                        The same tau is an experimental sensitivity assumption
#                        for each species, not a species-specific fitted value.
#   "DD recruitment and growth"  All three species, both mechanisms together.
# The no-dome crappie and Walleye runs and the growth CV 0.10/0.20 runs come
# from the main scripts and are combined in manuscript_figures.R.
#
# Output: scripts/sensitivity_results.rds (per-replicate rows, same columns as
# the main results plus `sensitivity`).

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

# ── Simulation settings (same as the main scripts) ───────────────────────────
Ro        <- 10000L
nsim      <- sim_nsim(10000L)
default_nsim <- nsim
growth_cv <- 0.15
# Capture logistic spread as a fraction of capsize (Allen et al. 2013), as in
# the main scripts.
cap_spread <- 0.10
set.seed(2026)

# ── Scenario tables (copied from the main scripts) ───────────────────────────
crappie_scen <- data.frame(
  scenario         = c("Max. 305 mm", "No regulation", "Harvest slot 254-356 mm",
                       "Min. 254 mm", "Min. 279 mm"),
  Harvlim          = c(0, 0, 254, 254, 279),
  enable_slot      = c(FALSE, FALSE, TRUE, FALSE, FALSE),
  slot_type        = c("harvest", "harvest", "harvest", "harvest", "harvest"),
  slot_upper       = c(NA_real_, NA_real_, 356, NA_real_, NA_real_),
  enable_max_limit = c(TRUE, FALSE, FALSE, FALSE, FALSE),
  max_harvest_size = c(305, NA_real_, NA_real_, NA_real_, NA_real_),
  DisMort          = c(0.09, 0.09, 0.09, 0.09, 0.09),
  stringsAsFactors = FALSE
)
crappie_U <- data.frame(U_label = c("Low", "Moderate", "High"),
                        U = c(0.30, 0.50, 0.70) / 0.9,
                        U_category = c("Low", "Moderate", "High"))

walleye_scen <- data.frame(
  scenario         = c("No regulation", "Min. 457 mm", "Min. 508 mm",
                       "Harvest slot 356-457 mm", "Harvest slot 406-559 mm"),
  Harvlim          = c(0, 457, 508, 356, 406),
  enable_slot      = c(FALSE, FALSE, FALSE, TRUE, TRUE),
  slot_type        = c("harvest", "harvest", "harvest", "harvest", "harvest"),
  slot_upper       = c(NA_real_, NA_real_, NA_real_, 457, 559),
  enable_max_limit = c(FALSE, FALSE, FALSE, FALSE, FALSE),
  max_harvest_size = c(NA_real_, NA_real_, NA_real_, NA_real_, NA_real_),
  DisMort          = c(0.10, 0.10, 0.10, 0.10, 0.10),
  stringsAsFactors = FALSE
)
walleye_U <- data.frame(U_label = c("Low", "Moderate", "High"),
                        U = c(0.15, 0.30, 0.50) / 0.9,
                        U_category = c("Low", "Moderate", "High"))

lmb_scen <- data.frame(
  scenario         = c("No regulation",
                       "Min. 305 mm, D = 0.05", "Min. 305 mm, D = 0.30",
                       "Protected slot 305-508 mm, D = 0.05",
                       "Protected slot 305-508 mm, D = 0.30"),
  Harvlim          = c(0, 305, 305, 305, 305),
  enable_slot      = c(FALSE, FALSE, FALSE, TRUE, TRUE),
  slot_type        = c("harvest", "harvest", "harvest", "protective", "protective"),
  slot_upper       = c(NA_real_, NA_real_, NA_real_, 508, 508),
  enable_max_limit = c(FALSE, FALSE, FALSE, FALSE, FALSE),
  max_harvest_size = c(NA_real_, NA_real_, NA_real_, NA_real_, NA_real_),
  DisMort          = c(0.05, 0.05, 0.30, 0.05, 0.30),
  stringsAsFactors = FALSE
)
lmb_U <- data.frame(U_label = c("Low", "Moderate", "High"),
                    U = c(0.10, 0.25, 0.50),
                    U_category = c("Low", "Moderate", "High"))

# ── One sensitivity run ──────────────────────────────────────────────────────
# species_key: preset key; growth: which growth presets to run;
# dome_start/dome_half: NULL for sigmoid capture; fec_exp: fecundity exponent;
# fixed_M: TRUE holds natural mortality at the moderate-growth value.
run_sensitivity <- function(label, species_key, scen, U_df,
                            growth = c("slow", "moderate", "fast"),
                            dome_start = NULL, dome_half = NULL,
                            fec_exp = NULL, fixed_M = FALSE,
                            enable_ddr = FALSE, enable_ddg = FALSE,
                            M_multiplier = 1, maturity_multiplier = 1, capture_multiplier = 1,
                            steepness = 0.7, ddg_tau = 1.11,
                            nsim = default_nsim) {
  sp <- get_species_preset(species_key)
  if (is.null(fec_exp)) fec_exp <- sp$fec_exp
  gp_list <- lapply(setNames(growth, growth),
                    function(g) get_growth_preset(species_key, g))
  M_moderate <- get_growth_preset(species_key, "moderate")$nat_mort

  combos <- merge(merge(scen, data.frame(growth_preset = growth), by = character()),
                  U_df, by = character())
  release_rates <- if (species_key == "lmb_south") c(0.55, 0.90) else sp$release_legal
  combos <- merge(combos, data.frame(release_legal = release_rates), by = character())
  combos <- combos[order(combos$scenario, combos$growth_preset, combos$U, combos$release_legal), ]
  rownames(combos) <- NULL

  bins_cache <- lapply(gp_list, function(g) make_length_bins(Linf = g$linf))
  gmat_cache <- lapply(names(gp_list), function(gp) {
    g <- gp_list[[gp]]
    make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0,
                       bin_midpoints = bins_cache[[gp]]$bin_midpoints,
                       length_bins   = bins_cache[[gp]]$length_bins,
                       growth_cv = growth_cv, Amax = sp$amax)
  })
  names(gmat_cache) <- names(gp_list)

  vc_cache <- list()
  for (i in seq_len(nrow(combos))) {
    combo <- combos[i, ]
    key   <- paste(combo$scenario, combo$growth_preset, sep = "\n")
    if (is.null(vc_cache[[key]])) {
      vc_cache[[key]] <- make_vulnerability_curves(
        bin_midpoints    = bins_cache[[combo$growth_preset]]$bin_midpoints,
        Capsize          = sp$capsize * capture_multiplier,
        cap_spread       = cap_spread,
        dome_start       = dome_start,
        dome_half        = dome_half,
        Harvlim          = combo$Harvlim,
        mat_size         = sp$mat_size * maturity_multiplier,
        memorable_size   = sp$memorable_size,
        stock_size       = sp$stock_size,
        trophy_size      = sp$trophy_size,
        quality_size     = sp$quality_size,
        preferred_size   = sp$preferred_size,
        rsd_size         = min(combos$Harvlim[combos$Harvlim > 0]),
        linf             = gp_list[[combo$growth_preset]]$linf,
        vbk              = gp_list[[combo$growth_preset]]$vbk,
        wl_a             = sp$wl_a,
        wl_b             = sp$wl_b,
        nat_mort         = M_multiplier * (if (fixed_M) M_moderate else gp_list[[combo$growth_preset]]$nat_mort),
        fec_exp          = fec_exp,
        mat_sd           = sp$mat_sd * maturity_multiplier,
        eggs_per_kg      = sp$eggs_per_kg,
        female_frac      = sp$female_frac,
        mort_method      = "lorenzen",
        Growth_matrix    = gmat_cache[[combo$growth_preset]]$Growth_matrix,
        recruit_dist     = gmat_cache[[combo$growth_preset]]$recruit_dist,
        enable_slot      = combo$enable_slot,
        slot_type        = combo$slot_type,
        slot_upper       = if (!is.na(combo$slot_upper)) combo$slot_upper else NULL,
        enable_max_limit = isTRUE(combo$enable_max_limit),
        max_harvest_size = if (!is.na(combo$max_harvest_size)) combo$max_harvest_size else NULL
      )
    }
  }

  cat(sprintf("%s: %s, %d combinations x %d replicates\n",
              label, species_key, nrow(combos), nsim))
  log_line("Started sensitivity run ", label, ", ", species_key, ": ", nrow(combos),
           " combinations x ", nsim, " replicates, ", sim_workers, " workers")

  res <- with_progress({
    prog <- progressr::progressor(steps = nrow(combos))
    future_lapply(seq_len(nrow(combos)), function(i) {
      t0    <- Sys.time()
      combo <- combos[i, ]
      bins  <- bins_cache[[combo$growth_preset]]
      gmat  <- gmat_cache[[combo$growth_preset]]
      vc    <- vc_cache[[paste(combo$scenario, combo$growth_preset, sep = "\n")]]
      sim_out <- run_population_simulation(
        bin_midpoints  = bins$bin_midpoints,
        length_bins    = bins$length_bins,
        Growth_matrix  = gmat$Growth_matrix,
        recruit_dist   = gmat$recruit_dist,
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
        rec_cv         = sp$rec_cv,
        U              = combo$U,
        release_legal  = combo$release_legal,
        DisMort        = combo$DisMort,
        nsim           = nsim,
        enable_ddr     = enable_ddr,
        steepness      = steepness,
        enable_ddg     = enable_ddg,
        ddg_tau        = ddg_tau,
        mean_length_at_age = gmat$mean_length_at_age,
        vbk            = gp_list[[combo$growth_preset]]$vbk,
        collect_full_output = FALSE
      )
      d               <- sim_out$sim_df
      d$species       <- species_key
      d$sensitivity   <- label
      d$scenario      <- combo$scenario
      d$growth_preset <- combo$growth_preset
      d$growth_cv     <- growth_cv
      d$U_label       <- combo$U_label
      d$release_legal <- combo$release_legal
      d$U             <- combo$U
      d$U_category    <- combo$U_category
      d$Harvlim       <- combo$Harvlim
      d$DisMort       <- combo$DisMort
      prog()
      log_combo("sensitivity_runs.R", i, nrow(combos),
                paste(label, species_key, combo$scenario, combo$growth_preset,
                      sprintf("U %.2f", combo$U), sep = " | "), t0)
      d
    }, future.seed = TRUE)
  })
  bind_rows(res)
}

# Save each complete sensitivity run and its RNG state for safe restart.
checkpoint_dir <- file.path("scripts", ".sensitivity_checkpoints")
dir.create(checkpoint_dir, showWarnings = FALSE, recursive = TRUE)
checkpoint_files <- c(list.files("R", pattern = "[.]R$", full.names = TRUE),
                      "scripts/sensitivity_runs.R", "scripts/sim_setup.R")
checkpoint_signature <- tools::md5sum(checkpoint_files)
run_sensitivity_uncached <- run_sensitivity
run_sensitivity <- function(...) {
  args <- list(...)
  seed_before <- .Random.seed
  key_file <- tempfile()
  saveRDS(list(args = args, nsim = default_nsim, seed = seed_before, signature = checkpoint_signature,
               package = as.character(utils::packageVersion("regSim"))), key_file)
  key <- unname(tools::md5sum(key_file))
  unlink(key_file)
  path <- file.path(checkpoint_dir, paste0(key, ".rds"))
  if (file.exists(path)) {
    saved <- tryCatch(readRDS(path), error = function(e) NULL)
    if (is.list(saved) && !is.null(saved$result) && !is.null(saved$seed)) {
      assign(".Random.seed", saved$seed, envir = .GlobalEnv)
      cat("Resuming completed sensitivity run:", args$label, args$species_key, "\n")
      return(saved$result)
    }
  }
  result <- do.call(run_sensitivity_uncached, args)
  tmp <- tempfile(tmpdir = checkpoint_dir)
  saveRDS(list(result = result, seed = .Random.seed), tmp)
  if (!file.rename(tmp, path)) stop("Could not save sensitivity checkpoint: ", path)
  result
}

wc <- get_species_preset("white_crappie")
wy <- get_species_preset("walleye")
lm <- get_species_preset("lmb_south")

# One-at-a-time parameter changes use the same scenarios and capture settings.
# Keep completed runs on disk so future workers do not serialize prior results.
extra_sensitivity <- character()
extra_dir <- tempfile("regsim_sensitivity_")
dir.create(extra_dir)
save_extra <- function(result) {
  path <- file.path(extra_dir, sprintf("run_%03d.rds", length(extra_sensitivity) + 1L))
  saveRDS(result, path)
  extra_sensitivity <<- c(extra_sensitivity, path)
}
for (species in c("white_crappie", "walleye", "lmb_south")) {
  sp <- get_species_preset(species)
  scen <- switch(species, white_crappie = crappie_scen, walleye = walleye_scen, lmb_south = lmb_scen)
  rates <- switch(species, white_crappie = crappie_U, walleye = walleye_U, lmb_south = lmb_U)
  dome_start <- if (species == "lmb_south") NULL else sp$dome_start
  dome_half <- if (species == "lmb_south") NULL else sp$dome_half
  base <- list(species_key = species, scen = scen, U_df = rates,
               dome_start = dome_start, dome_half = dome_half)
  for (factor in c(0.75, 1.25)) {
    for (parameter in c("M_multiplier", "maturity_multiplier", "capture_multiplier")) {
      label <- paste(parameter, factor)
      args <- c(list(label = label), base, setNames(list(factor), parameter))
      save_extra(do.call(run_sensitivity, args))
    }
  }
  for (h in c(0.5, 0.9)) {
    args <- c(list(label = paste("DD recruitment steepness", h)), base,
              list(enable_ddr = TRUE, steepness = h))
    save_extra(do.call(run_sensitivity, args))
  }
  for (both in c(FALSE, TRUE)) {
    label <- if (both) "DD recruitment and growth tau 1.25" else "DD growth tau 1.25"
    args <- c(list(label = label), base,
              list(enable_ddr = both, enable_ddg = TRUE, ddg_tau = 1.25))
    save_extra(do.call(run_sensitivity, args))
  }
}

sensitivity_df <- bind_rows(
  # Natural mortality held at the moderate value (slow and fast growth only)
  run_sensitivity("Fixed M", "white_crappie", crappie_scen, crappie_U,
                  growth = c("slow", "fast"),
                  dome_start = wc$dome_start, dome_half = wc$dome_half,
                  fixed_M = TRUE),
  run_sensitivity("Fixed M", "walleye", walleye_scen, walleye_U,
                  growth = c("slow", "fast"),
                  dome_start = wy$dome_start, dome_half = wy$dome_half,
                  fixed_M = TRUE),

  # Isometric fecundity
  run_sensitivity("Fecundity exp 1.0", "white_crappie", crappie_scen, crappie_U,
                  dome_start = wc$dome_start, dome_half = wc$dome_half,
                  fec_exp = 1.0),
  run_sensitivity("Fecundity exp 1.0", "walleye", walleye_scen, walleye_U,
                  dome_start = wy$dome_start, dome_half = wy$dome_half,
                  fec_exp = 1.0),
  run_sensitivity("Fecundity exp 1.0", "lmb_south", lmb_scen, lmb_U,
                  fec_exp = 1.0),

  # Alternative Walleye dome (Newby et al. 2000 ages converted to lengths)
  run_sensitivity("Walleye dome 560-620 mm", "walleye", walleye_scen, walleye_U,
                  dome_start = 560, dome_half = 620),

  # Placeholder largemouth bass dome (memorable length to L-infinity)
  run_sensitivity("LMB dome 510-619 mm", "lmb_south", lmb_scen, lmb_U,
                  dome_start = lm$dome_start, dome_half = lm$dome_half),

  # Beverton-Holt recruitment (main capture settings for each species)
  run_sensitivity("DD recruitment", "white_crappie", crappie_scen, crappie_U,
                  dome_start = wc$dome_start, dome_half = wc$dome_half, enable_ddr = TRUE),
  run_sensitivity("DD recruitment", "walleye", walleye_scen, walleye_U,
                  dome_start = wy$dome_start, dome_half = wy$dome_half, enable_ddr = TRUE),
  run_sensitivity("DD recruitment", "lmb_south", lmb_scen, lmb_U, enable_ddr = TRUE),

  # Density-dependent growth alone and with Beverton-Holt recruitment
  run_sensitivity("DD growth", "white_crappie", crappie_scen, crappie_U,
                  dome_start = wc$dome_start, dome_half = wc$dome_half, enable_ddg = TRUE),
  run_sensitivity("DD growth", "lmb_south", lmb_scen, lmb_U, enable_ddg = TRUE),
  run_sensitivity("DD recruitment and growth", "white_crappie", crappie_scen, crappie_U,
                  dome_start = wc$dome_start, dome_half = wc$dome_half,
                  enable_ddr = TRUE, enable_ddg = TRUE),
  run_sensitivity("DD recruitment and growth", "lmb_south", lmb_scen, lmb_U,
                  enable_ddr = TRUE, enable_ddg = TRUE),
  run_sensitivity("DD growth", "walleye", walleye_scen, walleye_U,
                  dome_start = wy$dome_start, dome_half = wy$dome_half, enable_ddg = TRUE),
  run_sensitivity("DD recruitment and growth", "walleye", walleye_scen, walleye_U,
                  dome_start = wy$dome_start, dome_half = wy$dome_half,
                  enable_ddr = TRUE, enable_ddg = TRUE)
)

# Read completed runs only after the workers have finished.
sensitivity_df <- bind_rows(sensitivity_df, lapply(extra_sensitivity, readRDS))
unlink(extra_dir, recursive = TRUE)

cat("\nDone.\n")
cat("  sensitivity_df:", nrow(sensitivity_df), "rows\n")
print(count(sensitivity_df, sensitivity, species))

saveRDS(sensitivity_df, "scripts/sensitivity_results.rds")
cat("  Saved -> scripts/sensitivity_results.rds\n")
log_line("Finished sensitivity_runs.R -> scripts/sensitivity_results.rds")
