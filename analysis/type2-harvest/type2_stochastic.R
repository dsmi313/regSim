# analysis/type2-harvest/type2_stochastic.R
#
# The case studies at moderate growth with random recruitment (10,000 runs),
# type 1 (pulse) against type 2 (continuous fishing, fish spawn before the
# season). Type 2 uses the U input that matches the pulse run's realized
# exploitation of legal fish, from output/type2_runs.csv (run
# type2_compare.R first). Both use the same random draws (same seed).
# Reports mean SPR, its 2.5% and 97.5% quantiles across runs, the share of
# runs whose 50-year mean SPR is below 30% (the paper's Methods test), and
# mean YPR. Writes output/type2_stochastic.csv. Takes a few minutes.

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
suppressMessages(library(regSim))
runs_csv <- read.csv(file.path(out, "type2_runs.csv"))

# Shared settings and helpers from type2_compare.R (everything before its run loop)
src <- readLines("analysis/type2-harvest/type2_compare.R")
eval(parse(text = src[grep("^growth_cv", src):(grep("^rows <- list\\(\\)", src) - 1)]))
nsim <- 10000L

sim_r <- function(s, vc, r, U0, rel, timing, seed) {
  set.seed(seed)
  run_population_simulation(bin_midpoints = s$b$bin_midpoints, length_bins = s$b$length_bins,
    Growth_matrix = s$gm$Growth_matrix, recruit_dist = s$gm$recruit_dist, Vulcap_bins = vc$Vulcap_bins,
    Vulharv_bins = vc$Vulharv_bins, trophyvul_bins = vc$trophyvul_bins, stockvul_bins = vc$stockvul_bins,
    trophy_bins = vc$trophy_bins, quality_bins = vc$quality_bins, preferred_bins = vc$preferred_bins,
    rsd_bins = vc$rsd_bins, length_ref = vc$length_ref, Fec_bins = vc$Fec_bins, Wt_bins = vc$Wt_bins,
    S_bins = vc$S_bins, Amax = s$sp$amax, Ymax = s$sp$ymax, Ro = Ro, rec_cv = s$sp$rec_cv, U = U0,
    release_legal = rel, DisMort = r$DisMort, nsim = nsim, mean_length_at_age = s$gm$mean_length_at_age,
    vbk = s$g$vbk, collect_full_output = FALSE, harvest_timing = timing,
    spawn_time = if (timing == "pulse") NULL else 0)$sim_df
}
case <- list(white_crappie = list(rel = 0.10, U0 = c(0.5, 0.7) / 0.9),
             walleye       = list(rel = 0.10, U0 = c(0.3, 0.5) / 0.9),
             lmb_south     = list(rel = c(0.55, 0.90), U0 = 0.25))
rows <- list(); seed <- 2026L
for (k in names(case)) {
  R <- runs[[k]]; s <- setup(k, "moderate")
  for (rel in case[[k]]$rel) for (i in seq_len(nrow(R$regs))) {
    r <- R$regs[i, ]; vc <- curves(s, R, r)
    for (U0 in case[[k]]$U0) {
      m <- subset(runs_csv, species == k & growth == "moderate" & abs(release - rel) < 1e-9 &
                    abs(U0_pulse - U0) < 1e-9 & scenario == r$scenario & method == "cont_matched_U")
      seed <- seed + 1L
      for (tm in c("pulse", "continuous")) {
        u <- if (tm == "pulse") U0 else if (nrow(m)) m$U0_input else NA
        if (is.na(u)) next
        d <- sim_r(s, vc, r, u, rel, tm, seed)
        rows[[length(rows) + 1]] <- data.frame(species = k, release = rel, Ueff = round(U0 * (1 - rel), 3),
          scenario = r$scenario, timing = tm, U0_input = u,
          SPR_mean = 100 * mean(d$SPR), SPR_lo = 100 * quantile(d$SPR, 0.025, names = FALSE),
          SPR_hi = 100 * quantile(d$SPR, 0.975, names = FALSE), pct_below30 = 100 * mean(d$SPR < 0.3),
          YPR_mean = mean(d$YPR))
      }
    }
  }
}
res <- do.call(rbind, rows)
write.csv(res, file.path(out, "type2_stochastic.csv"), row.names = FALSE)
print(res[, c("species", "release", "Ueff", "scenario", "timing", "SPR_mean", "SPR_lo", "pct_below30", "YPR_mean")],
      row.names = FALSE, digits = 3)
