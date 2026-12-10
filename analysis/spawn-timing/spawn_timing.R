# Spawning before or after the year's harvest: effect on SPR.
#
# regSim counted each year's eggs from the population at the start of the
# year, before that year's harvest, so fish harvested in a year still spawned
# that year. It now counts them after the harvest and dead discards and before
# natural deaths, so the fish that die from fishing that year do not spawn.
# This compares SPR under the two timings; the comparison is what the change
# was decided on. Unfished eggs are the same either way.
#
# Settings follow the case-study scripts (main settings): growth CV 0.15,
# capture spread 10% of the 50% capture length, Lorenzen natural mortality,
# each preset's dome, every regulation, growth rate, catch rate (U0) and
# release share. Runs are deterministic per-recruit calculations; the
# after-harvest column equals regSim's deterministic SPR. Run from the repo
# root after installing this branch. Writes
# analysis/spawn-timing/spr_spawn_timing.csv.

suppressPackageStartupMessages(library(regSim))
out_dir <- "analysis/spawn-timing"

scenarios <- rbind(
  data.frame(species = "white_crappie",
             scenario = c("Max. 305 mm", "No regulation", "Harvest slot 254-356 mm",
                          "Min. 254 mm", "Min. 279 mm"),
             Harvlim = c(0, 0, 254, 254, 279),
             slot_type = c(NA, NA, "harvest", NA, NA),
             slot_upper = c(NA, NA, 356, NA, NA),
             max_size = c(305, NA, NA, NA, NA),
             DisMort = 0.09),
  data.frame(species = "walleye",
             scenario = c("No regulation", "Min. 457 mm", "Min. 508 mm",
                          "Harvest slot 356-457 mm", "Harvest slot 406-559 mm"),
             Harvlim = c(0, 457, 508, 356, 406),
             slot_type = c(NA, NA, NA, "harvest", "harvest"),
             slot_upper = c(NA, NA, NA, 457, 559),
             max_size = NA,
             DisMort = 0.10),
  data.frame(species = "lmb_south",
             scenario = c("No regulation", "Min. 305 mm, D = 0.05", "Min. 305 mm, D = 0.30",
                          "Protected slot 305-508 mm, D = 0.05",
                          "Protected slot 305-508 mm, D = 0.30"),
             Harvlim = c(0, 305, 305, 305, 305),
             slot_type = c(NA, NA, NA, "protective", "protective"),
             slot_upper = c(NA, NA, NA, 508, 508),
             max_size = NA,
             DisMort = c(0.05, 0.05, 0.30, 0.05, 0.30))
)

# Catch rates U0 and release shares, as in the case-study scripts: crappie and
# Walleye U0 give exploitation rates of 0.30/0.50/0.70 and 0.15/0.30/0.50 at
# 10% release; Largemouth Bass U0 are catch rates at 55% and 90% release.
rates <- list(
  white_crappie = expand.grid(U0 = c(0.30, 0.50, 0.70) / 0.9, release = 0.10),
  walleye       = expand.grid(U0 = c(0.15, 0.30, 0.50) / 0.9, release = 0.10),
  lmb_south     = expand.grid(U0 = c(0.10, 0.25, 0.50), release = c(0.55, 0.90))
)

opt <- function(x) if (is.na(x)) NULL else x

rows <- list()
for (i in seq_len(nrow(scenarios))) {
  s <- scenarios[i, ]
  for (growth in c("slow", "moderate", "fast")) {
    for (j in seq_len(nrow(rates[[s$species]]))) {
      U0 <- rates[[s$species]]$U0[j]; rel <- rates[[s$species]]$release[j]
      a <- preset_inputs(s$species, growth, Harvlim = s$Harvlim,
                         slot_type = opt(s$slot_type), slot_upper = opt(s$slot_upper),
                         max_size = opt(s$max_size), U = U0, DisMort = s$DisMort,
                         release_legal = rel)
      a0 <- a; a0$U <- 0
      N  <- per_recruit_profile(a)$by_length$N     # fish per recruit at the start of the year
      N0 <- per_recruit_profile(a0)$by_length$N
      vh <- a$Vulharv_bins * (1 - rel)              # harvest curve after voluntary release
      fished <- vh * U0 + (a$Vulcap_bins - vh) * U0 * s$DisMort   # share killed by fishing
      E0 <- sum(N0 * a$Fec_bins)
      rows[[length(rows) + 1]] <- data.frame(
        species = s$species, growth = growth, scenario = s$scenario,
        U0 = round(U0, 3), release = rel, U = round(U0 * (1 - rel), 3), DisMort = s$DisMort,
        SPR_eggs_before_harvest = sum(N * a$Fec_bins) / E0,
        SPR_eggs_after_harvest  = sum(N * (1 - fished) * a$Fec_bins) / E0)
    }
  }
}
res <- do.call(rbind, rows)
res$change <- res$SPR_eggs_after_harvest - res$SPR_eggs_before_harvest
res$crosses_30 <- res$SPR_eggs_before_harvest >= 0.30 & res$SPR_eggs_after_harvest < 0.30
write.csv(res, file.path(out_dir, "spr_spawn_timing.csv"), row.names = FALSE)

cat("SPR with eggs counted after the harvest minus SPR with eggs counted before it\n")
print(aggregate(change ~ species, res, function(x) round(c(min = min(x), median = median(x), max = max(x)), 3)))
cat("\nRuns at or above 30% SPR with eggs counted before the harvest that fall below 30% with eggs counted after it:\n")
print(aggregate(crosses_30 ~ species, res, function(x) paste(sum(x), "of", length(x))))
cat("\nThose runs:\n")
print(res[res$crosses_30, c("species", "growth", "scenario", "U", "release",
                            "SPR_eggs_before_harvest", "SPR_eggs_after_harvest")], digits = 3, row.names = FALSE)
