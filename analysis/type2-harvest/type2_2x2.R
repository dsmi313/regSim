# analysis/type2-harvest/type2_2x2.R
#
# Matched 2 x 2: harvest timing (type 1 pulse, type 2 continuous) x spawning
# point (before any deaths of the year, after all of them), plus regSim as
# published (pulse; spawning after fishing, before natural deaths) for
# reference. Case studies at moderate growth, 10,000 runs each.
#
# Matching:
# - Recruitment: every cell of a case uses the same seed, so the same draws.
# - Inputs: growth, M, vulnerability, release, discard mortality and all
#   other settings are identical; only harvest_timing and spawn_time change.
# - Harvest: type 2's U input is raised until its realized exploitation equals
#   type 1's. Realized exploitation (Ueff) = fish harvested / legal fish at the
#   start of the year (legal before voluntary release), summed over the final
#   50 years, as regSim reports it. Spawning point does not change harvest, so
#   both type 2 cells share one U input. Ueff is reported for every cell.
# - Unfished baseline: unfished eggs are counted at the same point in the year
#   as fished eggs in every cell.
#
# Two SPR tests, kept apart:
# - pct_runs_below30: share of runs whose 50-year mean SPR is below 30% (the
#   manuscript's Methods test).
# - pct_years_below30: share of individual years, final 50 years of all runs,
#   whose egg output is below 30% of unfished (a simulated annual egg-output
#   crossing, not a probability of recruitment failure).
# Writes output/type2_2x2.csv. Takes a few minutes.

local({
  if (!file.exists("scripts/sim_setup.R")) {
    dir <- file.path(Sys.getenv("OneDrive", file.path(Sys.getenv("USERPROFILE"), "OneDrive")),
                     "Shiny", "regSim")
    if (!dir.exists(dir))
      stop("Can't find the regSim folder. Open R in it, or put it at ", dir)
    setwd(dir)
  }
})
out <- "analysis/type2-harvest/output"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
suppressMessages(library(regSim))

# Shared settings and helpers from type2_compare.R (everything before its run loop)
src <- readLines("analysis/type2-harvest/type2_compare.R")
eval(parse(text = src[grep("^growth_cv", src):(grep("^rows <- list\\(\\)", src) - 1)]))
nsim <- 10000L

run_cell <- function(s, vc, r, U0, rel, timing, spawn_time, nsim, rec_cv, seed, full) {
  set.seed(seed)
  run_population_simulation(bin_midpoints = s$b$bin_midpoints, length_bins = s$b$length_bins,
    Growth_matrix = s$gm$Growth_matrix, recruit_dist = s$gm$recruit_dist, Vulcap_bins = vc$Vulcap_bins,
    Vulharv_bins = vc$Vulharv_bins, trophyvul_bins = vc$trophyvul_bins, stockvul_bins = vc$stockvul_bins,
    trophy_bins = vc$trophy_bins, quality_bins = vc$quality_bins, preferred_bins = vc$preferred_bins,
    rsd_bins = vc$rsd_bins, length_ref = vc$length_ref, Fec_bins = vc$Fec_bins, Wt_bins = vc$Wt_bins,
    S_bins = vc$S_bins, Amax = s$sp$amax, Ymax = s$sp$ymax, Ro = Ro, rec_cv = rec_cv, U = U0,
    release_legal = rel, DisMort = r$DisMort, nsim = nsim, mean_length_at_age = s$gm$mean_length_at_age,
    vbk = s$g$vbk, collect_full_output = full, harvest_timing = timing, spawn_time = spawn_time)
}
cells <- list(
  published   = list(timing = "pulse",      spawn = NULL),
  t1_before   = list(timing = "pulse",      spawn = 0),
  t1_after    = list(timing = "pulse",      spawn = 1),
  t2_before   = list(timing = "continuous", spawn = 0),
  t2_after    = list(timing = "continuous", spawn = 1))
case <- list(white_crappie = list(rel = 0.10, U0 = c(0.5, 0.7) / 0.9),
             walleye       = list(rel = 0.10, U0 = c(0.3, 0.5) / 0.9),
             lmb_south     = list(rel = 0.55, U0 = 0.25))
rows <- list(); seed <- 2026L
for (k in names(case)) {
  R <- runs[[k]]; s <- setup(k, "moderate"); rel <- case[[k]]$rel
  for (i in seq_len(nrow(R$regs))) {
    r <- R$regs[i, ]; vc <- curves(s, R, r)
    for (U0 in case[[k]]$U0) {
      seed <- seed + 1L
      # Type 2 U input matching type 1's realized exploitation (constant recruitment)
      target <- run_cell(s, vc, r, U0, rel, "pulse", NULL, 1L, 0, seed, FALSE)$sim_df$Ueff
      f <- function(u) run_cell(s, vc, r, u, rel, "continuous", 0, 1L, 0, seed, FALSE)$sim_df$Ueff - target
      U2 <- tryCatch(uniroot(f, c(U0, 0.999999), tol = 1e-8)$root, error = function(e) NA_real_)
      for (cn in names(cells)) {
        cl <- cells[[cn]]
        u <- if (cl$timing == "pulse") U0 else U2
        if (is.na(u)) next
        o <- run_cell(s, vc, r, u, rel, cl$timing, cl$spawn, nsim, s$sp$rec_cv, seed, TRUE)
        d <- o$sim_df
        yrs <- tail(seq_len(nrow(o$all_SPR)), 50)
        rows[[length(rows) + 1]] <- data.frame(species = k, release = rel, Ueff_target = round(target, 3),
          scenario = r$scenario, cell = cn, timing = cl$timing,
          spawn = if (is.null(cl$spawn)) "after fishing, before natural deaths" else if (cl$spawn == 0) "before any deaths" else "after all deaths",
          U_input = u, Ueff = mean(d$Ueff),
          SPR_mean = 100 * mean(d$SPR), SPR_lo = 100 * quantile(d$SPR, 0.025, names = FALSE),
          pct_runs_below30 = 100 * mean(d$SPR < 0.3),
          pct_years_below30 = 100 * mean(o$all_SPR[yrs, ] < 0.3),
          YPR_mean = mean(d$YPR))
      }
    }
  }
}
res <- do.call(rbind, rows)
write.csv(res, file.path(out, "type2_2x2.csv"), row.names = FALSE)
print(res[, c("species", "Ueff_target", "scenario", "cell", "Ueff", "SPR_mean", "pct_runs_below30", "pct_years_below30")],
      row.names = FALSE, digits = 3)
