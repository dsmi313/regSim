# In-house comparison: stepped natural mortality (current default) vs a
# Lorenzen (1996) size-dependent curve calibrated to each preset's adult M.
#
# Calibration: M_l = nat_mort * (L_l / L_ref)^c (c = -1, Lorenzen 2022). L_ref
# is chosen so the unfished, abundance-weighted mean M of stock-size and larger
# fish equals nat_mort. Unfished abundance depends on M, so the reference is
# solved with uniroot, once per species x growth preset; it never depends on
# fishing or regulation. Stock length, not maturity length, defines adults, so
# maturity and mortality stay independent.
#
# Deterministic (rec_cv = 0, one replicate): with no stock-recruitment link the
# model is linear in recruits, so these equal the stochastic expectations.
# Run from the repo root after installing this branch. Writes CSVs to
# analysis/lorenzen/.

suppressPackageStartupMessages(library(regSim))
out_dir <- "analysis/lorenzen"
Ro <- 10000; growth_cv <- 0.15; D <- 0.09

species <- c("white_crappie", "black_crappie", "walleye", "lmb_north",
             "lmb_south", "smb", "channel_catfish", "blue_catfish")
growths <- c("slow", "moderate", "fast")
# Length exponents: -1 (Lorenzen 2022, within populations) and 0.75 / 1.25 x
b_set   <- c(central = -1, lower = -1.25, upper = -0.75)

setup <- function(spn, gp) {
  sp <- get_species_preset(spn); g <- get_growth_preset(spn, gp)
  # Crappie presets carry no default limit: use a 254-mm (10-in) minimum
  if (is.null(sp$harvlim)) sp$harvlim <- 254
  bins <- make_length_bins(Linf = g$linf)
  gm <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0,
                           bin_midpoints = bins$bin_midpoints,
                           length_bins = bins$length_bins,
                           growth_cv = growth_cv, Amax = sp$amax)
  list(sp = sp, g = g, bins = bins, gm = gm)
}

curves <- function(s, harvlim, method, ref = NULL, b = -1, mat_size = s$sp$mat_size) {
  make_vulnerability_curves(
    bin_midpoints = s$bins$bin_midpoints, Capsize = s$sp$capsize,
    Harvlim = harvlim, mat_size = mat_size,
    memorable_size = s$sp$memorable_size, stock_size = s$sp$stock_size,
    wl_a = s$sp$wl_a, wl_b = s$sp$wl_b, nat_mort = s$g$nat_mort,
    fec_exp = s$sp$fec_exp, mat_spread = s$sp$mat_spread,
    eggs_per_kg = s$sp$eggs_per_kg, female_frac = s$sp$female_frac,
    mort_method = method, mort_ref_length = ref, mort_exponent = b)
}

simulate <- function(s, vc, U) {
  o <- run_population_simulation(
    bin_midpoints = s$bins$bin_midpoints, length_bins = s$bins$length_bins,
    Growth_matrix = s$gm$Growth_matrix, recruit_dist = s$gm$recruit_dist,
    Vulcap_bins = vc$Vulcap_bins, Vulharv_bins = vc$Vulharv_bins,
    trophyvul_bins = vc$trophyvul_bins, stockvul_bins = vc$stockvul_bins,
    Fec_bins = vc$Fec_bins, Wt_bins = vc$Wt_bins, S_bins = vc$S_bins,
    Amax = s$sp$amax, Ymax = s$sp$ymax, Ro = Ro, rec_cv = 0, U = U,
    DisMort = D, nsim = 1, collect_full_output = TRUE)
  idx <- (s$sp$ymax - 49):s$sp$ymax
  list(SPR = o$sim_df$SPR, YPR = o$sim_df$YPR,
       EPR = mean(o$all_EggProd[idx, 1]) / Ro,
       N_len = o$all_Abundance[, 1], N_age = o$all_AgeAbundance[, 1])
}

# Unfished abundance-weighted adult mean M minus nat_mort, for a reference length
gap <- function(ref, s, b) {
  vc <- curves(s, 0, "lorenzen", ref, b)
  N  <- simulate(s, vc, 0)$N_len * vc$stockvul_bins
  sum(N * vc$M_bins) / sum(N) - s$g$nat_mort
}
calibrate <- function(s, b)
  calibrate_mort_ref(s$bins$bin_midpoints, s$gm$Growth_matrix, s$gm$recruit_dist,
                     s$g$nat_mort, s$sp$stock_size, b)

rows <- list(); mrows <- list(); checks <- list()
for (spn in species) for (gp in growths) {
  s <- setup(spn, gp)
  if (is.null(s$g)) next
  methods <- list(step = list(method = "step", ref = NULL, b = -0.288))
  for (nm in names(b_set))
    methods[[paste0("lorenzen_", nm)]] <-
      list(method = "lorenzen", ref = calibrate(s, b_set[[nm]]), b = b_set[[nm]])
  for (mn in names(methods)) {
    m  <- methods[[mn]]
    v0 <- curves(s, 0, m$method, m$ref, m$b)
    u0 <- simulate(s, v0, 0)
    # M and survival at reference lengths
    L <- c(stock = s$sp$stock_size, maturity = s$sp$mat_size,
           harvlim = s$sp$harvlim, memorable = s$sp$memorable_size,
           linf_75 = 0.75 * s$g$linf)
    Mi <- approx(s$bins$bin_midpoints, v0$M_bins, L, rule = 2)$y
    surv_age <- s$sp$amax
    mrows[[length(mrows) + 1]] <- data.frame(
      species = spn, growth = gp, method = mn, ref_length = if (is.null(m$ref)) NA else m$ref,
      nat_mort = s$g$nat_mort, t(setNames(Mi, paste0("M_at_", names(L)))),
      N_age5_per_recruit = u0$N_age[min(5, surv_age)] / Ro,
      N_age10_per_recruit = u0$N_age[min(10, surv_age)] / Ro,
      EPR0_eggs = u0$EPR)
    for (U in c(0.2, 0.4)) for (hl in c(0, s$sp$harvlim)) {
      r <- simulate(s, curves(s, hl, m$method, m$ref, m$b), U)
      rows[[length(rows) + 1]] <- data.frame(species = spn, growth = gp,
        method = mn, U = U, min_length = hl, SPR = r$SPR, YPR = r$YPR, EPR = r$EPR)
    }
  }
  # Check: under Lorenzen, changing maturity alone leaves M and YPR unchanged
  ref <- methods$lorenzen_central$ref
  va <- curves(s, s$sp$harvlim, "lorenzen", ref, -1)
  vb <- curves(s, s$sp$harvlim, "lorenzen", ref, -1, mat_size = 1.25 * s$sp$mat_size)
  checks[[length(checks) + 1]] <- data.frame(species = spn, growth = gp,
    M_identical = isTRUE(all.equal(va$M_bins, vb$M_bins)),
    YPR_identical = isTRUE(all.equal(simulate(s, va, 0.4)$YPR, simulate(s, vb, 0.4)$YPR)),
    step_M_changes = !isTRUE(all.equal(
      curves(s, s$sp$harvlim, "step")$M_bins,
      curves(s, s$sp$harvlim, "step", mat_size = 1.25 * s$sp$mat_size)$M_bins)))
}
res <- do.call(rbind, rows); mres <- do.call(rbind, mrows); chk <- do.call(rbind, checks)
write.csv(res,  file.path(out_dir, "spr_ypr_by_method.csv"), row.names = FALSE)
write.csv(mres, file.path(out_dir, "mortality_by_method.csv"), row.names = FALSE)
write.csv(chk,  file.path(out_dir, "maturity_independence_checks.csv"), row.names = FALSE)

# Differences from the step method (Lorenzen central minus step)
st <- res[res$method == "step", ]; lz <- res[res$method == "lorenzen_central", ]
cmp <- merge(st, lz, by = c("species", "growth", "U", "min_length"), suffixes = c("_step", "_lor"))
cmp$dSPR_points <- 100 * (cmp$SPR_lor - cmp$SPR_step)
cmp$YPR_ratio   <- cmp$YPR_lor / cmp$YPR_step
write.csv(cmp, file.path(out_dir, "lorenzen_vs_step.csv"), row.names = FALSE)
print(aggregate(cbind(dSPR_points, YPR_ratio) ~ species, cmp, function(x) round(range(x), 2)))
print(mres[mres$method %in% c("step", "lorenzen_central"),
           c("species", "growth", "method", "ref_length", "nat_mort", "M_at_stock",
             "M_at_harvlim", "M_at_linf_75", "EPR0_eggs")], digits = 3)
print(chk)
