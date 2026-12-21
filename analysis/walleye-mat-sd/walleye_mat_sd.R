# analysis/walleye-mat-sd/walleye_mat_sd.R
#
# Does the Walleye maturity SD change a case-study answer? Table 1 uses
# mat_sd = 61 mm (0.136 x L50, a cross-species ratio, no Walleye source).
# Reruns the five Walleye case-study regulations as published (type 1 pulse,
# eggs after harvest) at mat_sd = 29 mm (one-lake width, Ontario benchmarks as
# relayed by Muse), 41 mm (pooled Lake Erie probit, FSAdata WalleyeErie2) and
# 61 mm (Table 1). Slow, moderate and fast growth; Ueff 0.15, 0.30 and 0.50;
# growth CV 0.15; 10,000 runs per cell. Each scenario, growth and U uses one
# seed for all three SDs, so only the maturity ogive differs.
#
# Two SPR tests, kept apart:
# - pct_runs_below30: share of runs whose 50-year mean SPR is below 30%.
# - pct_years_below30: share of individual years (final 50, all runs) with egg
#   output below 30% of unfished, a simulated annual crossing, not a
#   probability of recruitment failure.
# Writes output/walleye_mat_sd.csv and output/walleye_mat_sd_changes.csv.

local({
  if (!file.exists("scripts/sim_setup.R")) {
    dir <- file.path(Sys.getenv("OneDrive", file.path(Sys.getenv("USERPROFILE"), "OneDrive")),
                     "Shiny", "regSim")
    if (!dir.exists(dir))
      stop("Can't find the regSim folder. Open R in it, or put it at ", dir)
    setwd(dir)
  }
})
out <- "analysis/walleye-mat-sd/output"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
suppressMessages(library(regSim))

growth_cv <- 0.15; cap_spread <- 0.10; Ro <- 10000L; rel <- 0.10; nsim <- 10000L
sd_levels <- c(29, 41, 61)
Ueff_levels <- c(0.15, 0.30, 0.50)
regs <- data.frame(
  scenario   = c("No regulation", "Min. 457 mm", "Min. 508 mm", "Harvest slot 356-457 mm", "Harvest slot 406-559 mm"),
  Harvlim    = c(0, 457, 508, 356, 406),
  slot_type  = c(NA, NA, NA, "harvest", "harvest"),
  slot_upper = c(NA, NA, NA, 457, 559),
  DisMort    = 0.10)

sp0 <- get_species_preset("walleye")
rows <- list(); seed <- 2026L
for (gr in c("slow", "moderate", "fast")) {
  g <- get_growth_preset("walleye", gr)
  b <- make_length_bins(Linf = g$linf)
  gm <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0, bin_midpoints = b$bin_midpoints,
                           length_bins = b$length_bins, growth_cv = growth_cv, Amax = sp0$amax)
  for (i in seq_len(nrow(regs))) {
    r <- regs[i, ]
    for (Ueff in Ueff_levels) {
      seed <- seed + 1L
      for (msd in sd_levels) {
        sp <- sp0; sp$mat_sd <- msd
        vc <- make_vulnerability_curves(bin_midpoints = b$bin_midpoints, Capsize = sp$capsize,
          cap_spread = cap_spread, dome_start = sp$dome_start, dome_half = sp$dome_half,
          Harvlim = r$Harvlim, mat_size = sp$mat_size, memorable_size = sp$memorable_size,
          stock_size = sp$stock_size, trophy_size = sp$trophy_size, quality_size = sp$quality_size,
          preferred_size = sp$preferred_size, rsd_size = min(regs$Harvlim[regs$Harvlim > 0]),
          linf = g$linf, vbk = g$vbk, wl_a = sp$wl_a, wl_b = sp$wl_b, nat_mort = g$nat_mort,
          fec_exp = sp$fec_exp, mat_sd = sp$mat_sd, eggs_per_kg = sp$eggs_per_kg,
          female_frac = sp$female_frac, mort_method = "lorenzen", Growth_matrix = gm$Growth_matrix,
          recruit_dist = gm$recruit_dist, enable_slot = !is.na(r$slot_type),
          slot_type = if (is.na(r$slot_type)) "harvest" else r$slot_type,
          slot_upper = if (is.na(r$slot_upper)) NULL else r$slot_upper,
          enable_max_limit = FALSE, max_harvest_size = NULL)
        set.seed(seed)
        o <- run_population_simulation(bin_midpoints = b$bin_midpoints, length_bins = b$length_bins,
          Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist, Vulcap_bins = vc$Vulcap_bins,
          Vulharv_bins = vc$Vulharv_bins, trophyvul_bins = vc$trophyvul_bins, stockvul_bins = vc$stockvul_bins,
          trophy_bins = vc$trophy_bins, quality_bins = vc$quality_bins, preferred_bins = vc$preferred_bins,
          rsd_bins = vc$rsd_bins, length_ref = vc$length_ref, Fec_bins = vc$Fec_bins, Wt_bins = vc$Wt_bins,
          S_bins = vc$S_bins, Amax = sp$amax, Ymax = sp$ymax, Ro = Ro, rec_cv = sp$rec_cv,
          U = Ueff / (1 - rel), release_legal = rel, DisMort = r$DisMort, nsim = nsim,
          mean_length_at_age = gm$mean_length_at_age, vbk = g$vbk, collect_full_output = TRUE)
        d <- o$sim_df
        yrs <- tail(seq_len(nrow(o$all_SPR)), 50)
        rows[[length(rows) + 1]] <- data.frame(growth = gr, Ueff = Ueff, scenario = r$scenario, mat_sd = msd,
          SPR_mean = 100 * mean(d$SPR), pct_runs_below30 = 100 * mean(d$SPR < 0.3),
          pct_years_below30 = 100 * mean(o$all_SPR[yrs, ] < 0.3), YPR_mean = mean(d$YPR))
      }
    }
  }
}
res <- do.call(rbind, rows)
res$below30 <- res$SPR_mean < 30
res$rank <- ave(-res$SPR_mean, res$growth, res$Ueff, res$mat_sd, FUN = function(x) rank(x, ties.method = "first"))
write.csv(res, file.path(out, "walleye_mat_sd.csv"), row.names = FALSE)

# Changes against Table 1's 61 mm: 30% call and SPR rank within growth x Ueff
ref <- subset(res, mat_sd == 61)[, c("growth", "Ueff", "scenario", "SPR_mean", "below30", "rank")]
names(ref)[4:6] <- c("SPR_61", "below30_61", "rank_61")
chg <- merge(subset(res, mat_sd != 61), ref)
chg$SPR_diff <- chg$SPR_mean - chg$SPR_61
chg$call_flips <- chg$below30 != chg$below30_61
chg$rank_moves <- chg$rank != chg$rank_61
write.csv(chg, file.path(out, "walleye_mat_sd_changes.csv"), row.names = FALSE)

cat("SPR change from 61 mm, by SD (points):\n")
print(aggregate(SPR_diff ~ mat_sd, chg, function(x) round(range(x), 1)))
cat("\n30% calls that flip:\n")
print(subset(chg, call_flips)[, c("growth", "Ueff", "scenario", "mat_sd", "SPR_61", "SPR_mean")], row.names = FALSE, digits = 3)
cat("\nRank moves:\n")
print(subset(chg, rank_moves)[, c("growth", "Ueff", "scenario", "mat_sd", "rank_61", "rank", "SPR_61", "SPR_mean")], row.names = FALSE, digits = 3)
