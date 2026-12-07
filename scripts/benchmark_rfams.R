# scripts/benchmark_rfams.R
#
# Yield per recruit from regSim against rFAMS::yprBH_MinLL(), the
# Beverton-Holt yield-per-recruit model of FAMS, for each species' moderate
# growth and studied minimum length limits.
#
# regSim is set up as close to rFAMS's assumptions as it can be:
#   constant natural mortality (the preset M at every length),
#   knife-edge capture and harvest at the minimum length (no fish caught
#     below it, so no discard deaths),
#   growth CV 0.01 (nearly every fish on the von Bertalanffy curve),
#   recruits at age 1, maximum age as in the preset, constant recruitment.
# rFAMS gets the same L-infinity, K, t0, weight-length parameters (LWalpha =
# log10 of regSim's a) and M (cm = 1 - exp(-M)), and cf = U, so the
# instantaneous fishing mortality F = -log(1 - U) is the same. regSim's
# oldest age class, Amax, holds fish from age Amax until they leave the model
# at Amax + 1, so rFAMS gets tmax = Amax + 1.
# rFAMS yield (g per N0 fish at age 0) is divided by exp(-M) to put it per
# age-1 recruit, like regSim, and by 1000 for kg.
#
# What still differs: regSim harvests at the start of each year (a type-1
# fishery: survival exp(-M) (1 - U)) and weighs fish at their start-of-year
# length, while rFAMS fishes continuously through the year (type 2) as fish
# grow, and fish become harvestable in regSim at the first birthday at or
# above the limit rather than the moment they reach it.
#
# Output: scripts/benchmark_rfams.csv and a printed summary.
# scripts/rfams_complements.R sources this script and draws the comparison
# (figures/rfams/C04_benchmark.png).

local({
  if (!file.exists("scripts/sim_setup.R")) {
    dir <- file.path(Sys.getenv("OneDrive", file.path(Sys.getenv("USERPROFILE"), "OneDrive")),
                     "Shiny", "regSim")
    if (!dir.exists(dir))
      stop("Can't find the regSim folder. Open R in it, or put it at ", dir)
    setwd(dir)
  }
})
if (!requireNamespace("rFAMS", quietly = TRUE))
  stop("The benchmark needs rFAMS: install.packages(\"rFAMS\")")
library(regSim)

bench_limits <- list(lmb_south = c(305, 356), walleye = c(457, 508), white_crappie = c(254, 279))
bench_U <- seq(0.05, 0.95, by = 0.05)

benchmark_one <- function(k, minLL) {
  sp <- get_species_preset(k); g <- get_growth_preset(k, "moderate")
  M  <- g$nat_mort
  b  <- make_length_bins(Linf = g$linf)
  gm <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0, bin_midpoints = b$bin_midpoints,
                           length_bins = b$length_bins, growth_cv = 0.01, Amax = sp$amax)
  w  <- diff(b$length_bins)[1]
  knife <- pmin(1, pmax(0, (b$bin_midpoints + w / 2 - minLL) / w))   # share of each bin at or above
  Wt <- sp$wl_a * b$bin_midpoints ^ sp$wl_b / 1000
  regsim <- vapply(bench_U, function(U) {
    run_population_simulation(
      bin_midpoints = b$bin_midpoints, length_bins = b$length_bins,
      Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist,
      Vulcap_bins = knife, Vulharv_bins = knife, trophyvul_bins = rep(0, length(Wt)),
      Fec_bins = Wt, Wt_bins = Wt, S_bins = rep(exp(-M), length(Wt)),
      Amax = sp$amax, Ymax = sp$ymax, Ro = 1000, rec_cv = 0, U = U, DisMort = 0, nsim = 1,
      collect_full_output = FALSE)$sim_df$YPR
  }, numeric(1))
  lh <- rFAMS::makeLH(N0 = 1, tmax = sp$amax + 1, Linf = g$linf, K = g$vbk, t0 = g$t0,
                      LWalpha = log10(sp$wl_a), LWbeta = sp$wl_b)
  rf <- suppressWarnings(rFAMS::yprBH_MinLL(minLL = minLL, cf = bench_U, cm = 1 - exp(-M),
                                            lhparms = lh))
  rf <- rf[order(rf$cf), ]
  data.frame(species = k, minLL = minLL, U = bench_U, M = M,
             ypr_regsim = regsim, ypr_rfams = rf$yield / 1000 / exp(-M),
             u_rfams = rf$exploitation, tr_rfams = rf$tr)
}

bench <- do.call(rbind, lapply(names(bench_limits), function(k)
  do.call(rbind, lapply(bench_limits[[k]], function(L) benchmark_one(k, L)))))
bench$pct_diff <- 100 * (bench$ypr_regsim - bench$ypr_rfams) / bench$ypr_rfams
write.csv(bench, "scripts/benchmark_rfams.csv", row.names = FALSE)

# Summary: the U giving the most yield in each model, and the size of the
# difference
for (k in names(bench_limits)) for (L in bench_limits[[k]]) {
  x <- bench[bench$species == k & bench$minLL == L, ]
  cat(sprintf("%-14s %3d mm: U at max yield regSim %.2f, rFAMS %.2f; difference %+.1f%% to %+.1f%%\n",
              k, L, x$U[which.max(x$ypr_regsim)], x$U[which.max(x$ypr_rfams)],
              min(x$pct_diff), max(x$pct_diff)))
}

