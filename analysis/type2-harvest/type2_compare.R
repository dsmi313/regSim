# analysis/type2-harvest/type2_compare.R
#
# Does the manuscript's answer change if fishing is spread through the year
# (type 2, as in FAMS and rFAMS) instead of a pulse at the start of the year
# (type 1, regSim's default)? Constant recruitment, so outputs are the
# per-recruit values the random runs average to. Each case study's
# regulations at each growth rate and exploitation level are run four ways:
#   pulse            regSim as published (harvest_timing = "pulse")
#   cont_same_U      continuous, same U input (U as conditional capture rate,
#                    like rFAMS's cf); spawning before any deaths
#   cont_matched_U   continuous, U input raised so realized exploitation of
#                    legal fish (Ueff) equals the pulse run's; spawning before
#                    any deaths
#   cont_matched_end as cont_matched_U, spawning after all deaths
# Writes output/type2_runs.csv (every run) and output/type2_summary.csv
# (ranking and 30% SPR changes against the pulse runs).
# Runs top to bottom in under a minute.

# Work from the regSim folder: stay there if R is already in it, otherwise go
# to Shiny/regSim in this computer's OneDrive folder (same rule as scripts/).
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
stopifnot("harvest_timing" %in% names(formals(run_population_simulation)))

growth_cv <- 0.15; cap_spread <- 0.10; Ro <- 1000
reg <- function(scenario, Harvlim = 0, slot_type = NA_character_, slot_upper = NA_real_, DisMort)
  data.frame(scenario, Harvlim, slot_type, slot_upper, DisMort)
# Regulations, release and exploitation from the case-study scripts
# (crappie_sim_dome.R, walleye_sim_dome.R, lmb_sim.R). U is exploitation of
# legal fish, Ueff = U0 * (1 - release).
runs <- list(
  white_crappie = list(dome = TRUE, rel = 0.10, Ueff = c(0.3, 0.5, 0.7), regs = rbind(
    reg("No regulation", DisMort = 0.09), reg("Min. 254 mm", 254, DisMort = 0.09),
    reg("Harvest slot 254-356 mm", 254, "harvest", 356, DisMort = 0.09),
    reg("Min. 279 mm", 279, DisMort = 0.09), reg("Min. 305 mm", 305, DisMort = 0.09))),
  walleye = list(dome = TRUE, rel = 0.10, Ueff = c(0.15, 0.3, 0.5), regs = rbind(
    reg("No regulation", DisMort = 0.10), reg("Min. 457 mm", 457, DisMort = 0.10),
    reg("Min. 508 mm", 508, DisMort = 0.10),
    reg("Harvest slot 356-457 mm", 356, "harvest", 457, DisMort = 0.10),
    reg("Harvest slot 406-559 mm", 406, "harvest", 559, DisMort = 0.10))),
  lmb_south = list(dome = FALSE, rel = c(0.55, 0.90), U0 = c(0.10, 0.25, 0.50), regs = rbind(
    reg("No regulation", DisMort = 0.05), reg("Min. 305 mm", 305, DisMort = 0.05),
    reg("Protected slot 305-508 mm", 305, "protective", 508, DisMort = 0.05),
    reg("No regulation, D = 0.30", DisMort = 0.30), reg("Min. 305 mm, D = 0.30", 305, DisMort = 0.30),
    reg("Protected slot 305-508 mm, D = 0.30", 305, "protective", 508, DisMort = 0.30))))

setup <- function(k, gr) {
  sp <- get_species_preset(k); g <- get_growth_preset(k, gr)
  b <- make_length_bins(Linf = g$linf)
  gm <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0, bin_midpoints = b$bin_midpoints,
                           length_bins = b$length_bins, growth_cv = growth_cv, Amax = sp$amax)
  list(sp = sp, g = g, b = b, gm = gm)
}
curves <- function(s, R, r) {
  sp <- s$sp; g <- s$g
  make_vulnerability_curves(bin_midpoints = s$b$bin_midpoints, Capsize = sp$capsize, cap_spread = cap_spread,
    dome_start = if (R$dome) sp$dome_start else NULL, dome_half = if (R$dome) sp$dome_half else NULL,
    Harvlim = r$Harvlim, mat_size = sp$mat_size, memorable_size = sp$memorable_size, stock_size = sp$stock_size,
    trophy_size = sp$trophy_size, quality_size = sp$quality_size, preferred_size = sp$preferred_size,
    rsd_size = min(R$regs$Harvlim[R$regs$Harvlim > 0]), linf = g$linf, vbk = g$vbk, wl_a = sp$wl_a, wl_b = sp$wl_b,
    nat_mort = g$nat_mort, fec_exp = sp$fec_exp, mat_sd = sp$mat_sd, eggs_per_kg = sp$eggs_per_kg,
    female_frac = sp$female_frac, mort_method = "lorenzen", Growth_matrix = s$gm$Growth_matrix,
    recruit_dist = s$gm$recruit_dist, enable_slot = !is.na(r$slot_type),
    slot_type = if (is.na(r$slot_type)) "harvest" else r$slot_type,
    slot_upper = if (is.na(r$slot_upper)) NULL else r$slot_upper, enable_max_limit = FALSE, max_harvest_size = NULL)
}
sim <- function(s, vc, r, U0, rel, timing, spawn_time = NULL) {
  o <- run_population_simulation(bin_midpoints = s$b$bin_midpoints, length_bins = s$b$length_bins,
    Growth_matrix = s$gm$Growth_matrix, recruit_dist = s$gm$recruit_dist, Vulcap_bins = vc$Vulcap_bins,
    Vulharv_bins = vc$Vulharv_bins, trophyvul_bins = vc$trophyvul_bins, stockvul_bins = vc$stockvul_bins,
    trophy_bins = vc$trophy_bins, quality_bins = vc$quality_bins, preferred_bins = vc$preferred_bins,
    rsd_bins = vc$rsd_bins, length_ref = vc$length_ref, Fec_bins = vc$Fec_bins, Wt_bins = vc$Wt_bins,
    S_bins = vc$S_bins, Amax = s$sp$amax, Ymax = s$sp$ymax, Ro = Ro, rec_cv = 0, U = U0,
    release_legal = rel, DisMort = r$DisMort, nsim = 1, mean_length_at_age = s$gm$mean_length_at_age,
    vbk = s$g$vbk, collect_full_output = FALSE, harvest_timing = timing, spawn_time = spawn_time)
  o$sim_df
}
rows <- list()
for (k in names(runs)) {
  R <- runs[[k]]
  for (gr in c("slow", "moderate", "fast")) {
    s <- setup(k, gr)
    for (rel in R$rel) {
      U0s <- if (!is.null(R$U0)) R$U0 else R$Ueff / (1 - rel)
      for (i in seq_len(nrow(R$regs))) {
        r <- R$regs[i, ]; vc <- curves(s, R, r)
        for (U0 in U0s) {
          p <- sim(s, vc, r, U0, rel, "pulse")
          target <- p$Ueff
          c1 <- sim(s, vc, r, U0, rel, "continuous", 0)
          # Raise the continuous U input until realized exploitation matches
          f <- function(u) sim(s, vc, r, u, rel, "continuous", 0)$Ueff - target
          U0m <- if (is.na(target) || target <= 0) U0 else
            tryCatch(uniroot(f, c(U0, 0.999999), tol = 1e-7)$root, error = function(e) NA_real_)
          c2 <- if (is.na(U0m)) NULL else sim(s, vc, r, U0m, rel, "continuous", 0)
          c3 <- if (is.na(U0m)) NULL else sim(s, vc, r, U0m, rel, "continuous", 1)
          add <- function(lab, d, u) if (!is.null(d))
            rows[[length(rows) + 1]] <<- data.frame(species = k, growth = gr, release = rel,
              U0_pulse = U0, scenario = r$scenario, method = lab, U0_input = u,
              Ueff = d$Ueff, SPR = 100 * d$SPR, YPR = d$YPR, MPR = d$MPR)
          add("pulse", p, U0); add("cont_same_U", c1, U0)
          add("cont_matched_U", c2, U0m); add("cont_matched_end", c3, U0m)
        }
      }
    }
  }
}
res <- do.call(rbind, rows)
key <- c("species", "growth", "release", "U0_pulse", "method")
res$rank_SPR <- ave(-res$SPR, res[key], FUN = rank)
res$rank_YPR <- ave(-res$YPR, res[key], FUN = rank)
res$below30  <- res$SPR < 30
write.csv(res, file.path(out, "type2_runs.csv"), row.names = FALSE)

base <- subset(res, method == "pulse")
cmp  <- merge(subset(res, method != "pulse"),
              base[, c("species", "growth", "release", "U0_pulse", "scenario", "SPR", "YPR", "rank_SPR", "rank_YPR", "below30")],
              by = c("species", "growth", "release", "U0_pulse", "scenario"), suffixes = c("", "_pulse"))
summ <- do.call(rbind, lapply(split(cmp, cmp[c("species", "method")], drop = TRUE), function(d) data.frame(
  species = d$species[1], method = d$method[1], runs = nrow(d),
  SPR_rank_changes = sum(d$rank_SPR != d$rank_SPR_pulse),
  YPR_rank_changes = sum(d$rank_YPR != d$rank_YPR_pulse),
  crossings_30_changed = sum(d$below30 != d$below30_pulse),
  SPR_change_min = round(min(d$SPR - d$SPR_pulse), 1), SPR_change_max = round(max(d$SPR - d$SPR_pulse), 1),
  YPR_pct_min = round(100 * min(d$YPR / d$YPR_pulse - 1, na.rm = TRUE), 1),
  YPR_pct_max = round(100 * max(d$YPR / d$YPR_pulse - 1, na.rm = TRUE), 1))))
rownames(summ) <- NULL
write.csv(summ, file.path(out, "type2_summary.csv"), row.names = FALSE)
print(summ)
cat("\n30% SPR crossings that change:\n")
print(subset(cmp, below30 != below30_pulse)[, c("species", "growth", "release", "U0_pulse", "scenario", "method", "SPR_pulse", "SPR")], row.names = FALSE)
