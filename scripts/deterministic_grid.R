# scripts/deterministic_grid.R
#
# Deterministic runs for the manuscript line figures: every regulation in the
# main simulation scripts, at every growth rate, across exploitation rates
# from 0 to 100% in steps of 1%. Recruitment is constant (rec_cv = 0, one
# replicate), so SPR, YPR, MPR and TPR are the traditional per-recruit values,
# which the stochastic runs average to. Settings match the main scripts:
# growth CV 0.15, capture spread 10% of capsize, dome-shaped capture for White
# Crappie and Walleye, sigmoid capture for Largemouth Bass, and Lorenzen
# natural mortality.
#
# For each regulation and growth rate it also works out how long fish are open
# to harvest before they reach memorable and trophy length, and for Walleye,
# egg production by length and the share of mega-spawners (fish at least
# 1.1 times Lopt, Froese 2004).
#
# Output: scripts/deterministic_grid.rds, a list with
#   results   one row per species, regulation, growth rate and U, with every
#             output in run_population_simulation()'s sim_df
#   exposure  years vulnerable to harvest before memorable and trophy length
#             (mean over the fish that reach it) and the share of recruits
#             that reach each length with natural mortality only
#   walleye   Walleye eggs per recruit, mega-spawner eggs per recruit, and
#             mega-spawners as a share of stock-length and of mature fish, by U
#   profile   Walleye eggs per recruit in each 10-mm length class, unfished
#             and at U = 30%
#   settings  the settings above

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
    reg("Min. 305 mm, D = 0.05", 305, DisMort = 0.05),
    reg("Min. 305 mm, D = 0.30", 305, DisMort = 0.30),
    reg("Protected slot 305-508 mm, D = 0.05", 305, "protective", 508, DisMort = 0.05),
    reg("Protected slot 305-508 mm, D = 0.30", 305, "protective", 508, DisMort = 0.30)))
)

# ── Years open to harvest before a length ────────────────────────────────────
# Follows one recruit through the growth matrix with natural mortality only.
# Each year a fish adds its harvest vulnerability at its length (0 to 1) to
# its years open to harvest; when it first reaches `target` mm it leaves the
# count. Returns the mean years open to harvest among the fish that reach the
# length, and the share of recruits that reach it.
exposure_to <- function(target, Vulharv, S, gm, mids) {
  G <- gm$Growth_matrix; w <- mids[2] - mids[1]
  f <- pmin(1, pmax(0, (mids + w / 2 - target) / w))   # share of each class at or past target
  n <- gm$recruit_dist; e <- rep(0, length(n))          # fish, and their years open to harvest
  reached <- sum(n * f); years <- 0; n <- n * (1 - f)
  for (a in seq_len(dim(G)[3])) {
    e <- e + Vulharv * n
    n <- n * S; e <- e * S
    n <- as.vector(n %*% G[, , a]); e <- as.vector(e %*% G[, , a])
    reached <- reached + sum(n * f); years <- years + sum(e * f)
    n <- n * (1 - f); e <- e * (1 - f)
  }
  c(years = years / reached, reach = reached)
}

# ── One species, growth rate and regulation across the U grid ───────────────
run_one <- function(species_key, growth, i, release_legal) {
  t0   <- Sys.time()
  sp   <- get_species_preset(species_key)
  runs <- species_runs[[species_key]]
  r    <- runs$regs[i, ]
  g    <- get_growth_preset(species_key, growth)
  b    <- make_length_bins(Linf = g$linf)
  gm   <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0,
                             bin_midpoints = b$bin_midpoints, length_bins = b$length_bins,
                             growth_cv = growth_cv, Amax = sp$amax)
  vc <- make_vulnerability_curves(
    bin_midpoints    = b$bin_midpoints,
    Capsize          = sp$capsize,
    cap_spread       = cap_spread,
    dome_start       = if (runs$dome) sp$dome_start else NULL,
    dome_half        = if (runs$dome) sp$dome_half else NULL,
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
    nat_mort         = g$nat_mort,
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

  em <- exposure_to(sp$memorable_size, vc$Vulharv_bins, vc$S_bins, gm, b$bin_midpoints)
  et <- exposure_to(sp$trophy_size,    vc$Vulharv_bins, vc$S_bins, gm, b$bin_midpoints)
  exposure <- data.frame(species = species_key, scenario = r$scenario, growth_preset = growth,
                         release_legal = release_legal,
                         memorable_size = sp$memorable_size, memorable_years = em[["years"]],
                         memorable_reach = em[["reach"]], trophy_size = sp$trophy_size,
                         trophy_years = et[["years"]], trophy_reach = et[["reach"]])

  # Walleye needs abundance by length (full output) for its egg figure
  full <- species_key == "walleye"
  L <- b$bin_midpoints; w <- L[2] - L[1]
  at_least <- function(x) pmin(1, pmax(0, (L + w / 2 - x) / w))   # share of each class at or above x
  results <- walleye <- profile <- vector("list", length(U_grid))
  for (j in seq_along(U_grid)) {
    U <- U_grid[j]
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
      U              = U,
      release_legal  = release_legal,
      DisMort        = r$DisMort,
      nsim           = 1,
      collect_full_output = full
    )
    results[[j]] <- cbind(data.frame(species = species_key, scenario = r$scenario,
                                     growth_preset = growth, DisMort = r$DisMort, U = U, release_legal = release_legal),
                          o$sim_df)
    if (full) {
      N    <- o$all_Abundance[, 1] / Ro       # fish per recruit in each length class
      eggs <- N * vc$Fec_bins
      Lopt <- vc$length_ref$Lopt
      mega <- at_least(1.1 * Lopt)
      walleye[[j]] <- data.frame(scenario = r$scenario, growth_preset = growth, U = U, Ueff = o$sim_df$Ueff,
                                 Lopt = Lopt, eggs = sum(eggs), mega_eggs = sum(eggs * mega),
                                 pop_mega = sum(N * mega) / sum(N * at_least(sp$stock_size)),
                                 mature_mega = sum(N * mega) / sum(N * vc$maturity_ogive_bins))
      if (any(abs(U - c(0, 0.30 / 0.9)) < 1e-9))
        profile[[j]] <- data.frame(scenario = r$scenario, growth_preset = growth, U = U, Ueff = o$sim_df$Ueff,
                                   L = L, eggs = eggs, Lopt = Lopt)
    }
  }
  log_combo("deterministic_grid.R", i, nrow(runs$regs),
            paste(species_key, growth, r$scenario, sep = " | "), t0)
  list(results = bind_rows(results), exposure = exposure,
       walleye = bind_rows(walleye), profile = bind_rows(profile))
}

tasks <- do.call(rbind, lapply(names(species_runs), function(k)
  expand.grid(species = k, growth = growths, i = seq_len(nrow(species_runs[[k]]$regs)),
              release_legal = if (k == "lmb_south") c(0.55, 0.90) else 0.10, stringsAsFactors = FALSE)))

cat("Deterministic grid:", nrow(tasks), "species x growth x regulation runs,",
    length(U_grid), "exploitation rates each\n")
log_line("Started deterministic_grid.R: ", nrow(tasks), " runs x ", length(U_grid),
         " exploitation rates, ", sim_workers, " workers")

out <- with_progress({
  prog <- progressr::progressor(steps = nrow(tasks))
  future_lapply(seq_len(nrow(tasks)), function(k) {
    res <- run_one(tasks$species[k], tasks$growth[k], tasks$i[k], tasks$release_legal[k])
    prog()
    res
  }, future.seed = TRUE)
})

grid <- list(
  results  = bind_rows(lapply(out, `[[`, "results")),
  exposure = bind_rows(lapply(out, `[[`, "exposure")),
  walleye  = bind_rows(lapply(out, `[[`, "walleye")),
  profile  = bind_rows(lapply(out, `[[`, "profile")),
  settings = list(growth_cv = growth_cv, cap_spread = cap_spread, U = U_grid, Ro = Ro,
                  regulations = lapply(species_runs, `[[`, "regs"))
)

cat("\nDone.\n")
cat("  results :", nrow(grid$results), "rows\n")
cat("  exposure:", nrow(grid$exposure), "rows\n")
saveRDS(grid, "scripts/deterministic_grid.rds")
cat("  Saved -> scripts/deterministic_grid.rds\n")
log_line("Finished deterministic_grid.R -> scripts/deterministic_grid.rds")
