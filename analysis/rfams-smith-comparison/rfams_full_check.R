# analysis/rfams-smith-comparison/rfams_full_check.R
#
# regSim against rFAMS yield per recruit, every case-study species, growth rate
# and length limit, at U = 0.05 to 0.95, with inputs matched as in
# scripts/benchmark_rfams.R (constant M, knife-edge limit, no release or
# discard deaths, constant recruitment, tmax = Amax + 1, cf = U).
#
# It also runs an independent age model that switches the three structural
# differences on one at a time, so each part of the gap is measured:
#   harvest timing  regSim harvests at the start of the year; rFAMS all year
#   weight          regSim weighs a fish at its birthday length all year; rFAMS lets it grow
#   entry           regSim opens harvest at the first birthday at or above the limit;
#                   rFAMS the moment the fish reaches it
# and runs regSim with 1-mm bins to measure the 10-mm binning error that the
# benchmark's growth CV of 0.01 creates.
#
# Runs top to bottom (about 8 minutes, most of it the 1-mm runs). Writes:
#   output/rfams_full_check.csv    every run
#   output/rfams_full_summary.csv  one row per species, growth and limit
#   output/rfams_attribution_U50.csv  the step-by-step breakdown at U = 0.5
# and prints the summary and the breakdown.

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
out <- "analysis/rfams-smith-comparison/output"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

if (!requireNamespace("rFAMS", quietly = TRUE)) stop("This check needs rFAMS: install.packages(\"rFAMS\")")
suppressMessages({library(regSim); library(rFAMS)})

regs <- list(
  lmb_south     = list(min305 = c("min", 305), min356 = c("min", 356), pslot305_508 = c("protect", 305, 508)),
  walleye       = list(min457 = c("min", 457), min508 = c("min", 508), hslot356_457 = c("harvest", 356, 457), hslot406_559 = c("harvest", 406, 559)),
  white_crappie = list(min254 = c("min", 254), min279 = c("min", 279), min305 = c("min", 305), hslot254_356 = c("harvest", 254, 356)))
Ugrid <- seq(0.05, 0.95, by = 0.05)

vfun <- function(r) {            # harvest vulnerability (0/1) by length
  type <- r[1]; lo <- as.numeric(r[2]); hi <- if (length(r) > 2) as.numeric(r[3]) else Inf
  switch(type, min = function(L) as.numeric(L >= lo),
         harvest = function(L) as.numeric(L >= lo & L < hi),
         protect = function(L) as.numeric(L < lo | L >= hi))
}
binshare <- function(r, mids, w) {   # share of each 10-mm bin open to harvest
  above <- function(x) pmin(1, pmax(0, (mids + w / 2 - x) / w))
  type <- r[1]; lo <- as.numeric(r[2]); hi <- if (length(r) > 2) as.numeric(r[3]) else Inf
  switch(type, min = above(lo), harvest = above(lo) - above(hi), protect = 1 - (above(lo) - above(hi)))
}

regsim_ypr <- function(sp, g, r, U, bw = 10) {
  b  <- make_length_bins(Linf = g$linf, bin_width = bw)
  gm <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0, bin_midpoints = b$bin_midpoints,
                           length_bins = b$length_bins, growth_cv = 0.01, Amax = sp$amax)
  v  <- binshare(r, b$bin_midpoints, diff(b$length_bins)[1])
  Wt <- sp$wl_a * b$bin_midpoints ^ sp$wl_b / 1000
  run_population_simulation(bin_midpoints = b$bin_midpoints, length_bins = b$length_bins,
    Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist, Vulcap_bins = v, Vulharv_bins = v,
    trophyvul_bins = rep(0, length(Wt)), Fec_bins = Wt, Wt_bins = Wt, S_bins = rep(exp(-g$nat_mort), length(Wt)),
    Amax = sp$amax, Ymax = sp$ymax, Ro = 1000, rec_cv = 0, U = U, DisMort = 0, nsim = 1,
    collect_full_output = FALSE)$sim_df$YPR
}

# Independent age model per age-1 recruit, from age 1 to Amax + 1.
# timing: "pulse" = harvest U at each birthday (regSim); "cont" = F = -log(1 - U) all year (rFAMS)
# weight: "bday" = weight at the birthday length all year; "cont" = weight grows through the year
# entry:  "bday" = open to harvest for the year if the birthday length is legal; "exact" = the moment it is
age_ypr <- function(sp, g, r, U, timing, weight, entry, dt = 0.002) {
  Lt <- function(t) g$linf * (1 - exp(-g$vbk * (t - g$t0)))
  Wf <- function(t) sp$wl_a * Lt(t) ^ sp$wl_b / 1000
  v <- vfun(r); M <- g$nat_mort; F <- -log(1 - U); N <- 1; Y <- 0
  for (a in 1:sp$amax) {
    va <- v(Lt(a))
    if (timing == "pulse") {
      Y <- Y + N * U * va * Wf(a); N <- N * (1 - U * va) * exp(-M)
    } else {
      for (t in seq(a, a + 1 - dt / 2, by = dt)) {
        tm <- t + dt / 2
        vv <- if (entry == "exact") v(Lt(tm)) else va
        w  <- if (weight == "cont") Wf(tm) else Wf(a)
        Z  <- M + F * vv
        Y  <- Y + N * F * vv / Z * (1 - exp(-Z * dt)) * w
        N  <- N * exp(-Z * dt)
      }
    }
  }
  Y
}

rfams_ypr <- function(sp, g, r, Us) {
  lh <- makeLH(N0 = 1, tmax = sp$amax + 1, Linf = g$linf, K = g$vbk, t0 = g$t0,
               LWalpha = log10(sp$wl_a), LWbeta = sp$wl_b)
  cm <- 1 - exp(-g$nat_mort)
  lo <- as.numeric(r[2]); hi <- if (length(r) > 2) as.numeric(r[3]) else Inf
  # rFAMS refuses an upper slot limit above Linf; with no fish that long, a harvest slot
  # is then the same as a minimum length limit at its lower bound
  if (r[1] == "min" || (r[1] == "harvest" && hi >= g$linf)) {
    x <- suppressWarnings(yprBH_MinLL(minLL = lo, cf = Us, cm = cm, lhparms = lh))
    x <- x[order(x$cf), ]; y <- x$yield
  } else {
    rtl <- floor(g$linf * (1 - exp(-g$vbk * (1 - g$t0))))
    y <- vapply(Us, function(u) {
      if (r[1] == "protect") {
        z <- yprBH_SlotLL(lowerSL = lo, upperSL = min(hi, g$linf - 1), cfBelow = u, cfIn = 0, cfAbove = u,
                          cm = cm, lhparms = lh, recruitmentTL = min(rtl, lo))
      } else {
        z <- yprBH_SlotLL(lowerSL = lo, upperSL = hi, cfBelow = 0, cfIn = u, cfAbove = 0, cm = cm, lhparms = lh)
      }
      suppressWarnings(z$yieldTotal)
    }, numeric(1))
  }
  y / 1000 / exp(-g$nat_mort)     # per age-1 recruit, kg (same convention as scripts/benchmark_rfams.R)
}

rows <- list()
for (k in names(regs)) {
  sp <- get_species_preset(k)
  for (gr in c("slow", "moderate", "fast")) {
    g <- get_growth_preset(k, gr)
    for (rn in names(regs[[k]])) {
      r <- regs[[k]][[rn]]
      rf <- rfams_ypr(sp, g, r, Ugrid)
      for (i in seq_along(Ugrid)) {
        U <- Ugrid[i]
        rows[[length(rows) + 1]] <- data.frame(species = k, growth = gr, regulation = rn, U = U, M = g$nat_mort,
          regsim = regsim_ypr(sp, g, r, U),
          regsim_1mm = regsim_ypr(sp, g, r, U, bw = 1),
          A_pulse_bday = age_ypr(sp, g, r, U, "pulse", "bday", "bday"),
          B_cont_bdayW_bdayE = age_ypr(sp, g, r, U, "cont", "bday", "bday"),
          C_cont_contW_bdayE = age_ypr(sp, g, r, U, "cont", "cont", "bday"),
          D_cont_contW_exactE = age_ypr(sp, g, r, U, "cont", "cont", "exact"),
          rfams = rf[i])
      }
      cat(k, gr, rn, "done\n")
    }
  }
}
d <- do.call(rbind, rows)
d$pct_regsim_vs_rfams <- 100 * (d$regsim - d$rfams) / d$rfams
d$pct_regsim1mm_vs_rfams <- 100 * (d$regsim_1mm - d$rfams) / d$rfams
write.csv(d, file.path(out, "rfams_full_check.csv"), row.names = FALSE)

# Summary per scenario
s <- do.call(rbind, lapply(split(d, list(d$species, d$growth, d$regulation), drop = TRUE), function(x) {
  data.frame(species = x$species[1], growth = x$growth[1], regulation = x$regulation[1], M = x$M[1],
    min_pct = min(x$pct_regsim_vs_rfams), max_pct = max(x$pct_regsim_vs_rfams),
    min_pct_1mm = min(x$pct_regsim1mm_vs_rfams), max_pct_1mm = max(x$pct_regsim1mm_vs_rfams),
    Umax_regsim_1mm = x$U[which.max(x$regsim_1mm)],
    check_ageA_vs_regsim1mm_pct = 100 * max(abs(x$A_pulse_bday - x$regsim_1mm) / x$regsim_1mm),
    pct_at_U30 = x$pct_regsim_vs_rfams[abs(x$U - 0.30) < 1e-9], pct_at_U50 = x$pct_regsim_vs_rfams[abs(x$U - 0.50) < 1e-9],
    Umax_regsim = x$U[which.max(x$regsim)], Umax_rfams = x$U[which.max(x$rfams)],
    check_ageA_vs_regsim_pct = 100 * max(abs(x$A_pulse_bday - x$regsim) / x$regsim),
    check_ageD_vs_rfams_pct  = 100 * max(abs(x$D_cont_contW_exactE - x$rfams) / x$rfams))
}))
s <- s[order(s$species, s$regulation, match(s$growth, c("slow", "moderate", "fast"))), ]
write.csv(s, file.path(out, "rfams_full_summary.csv"), row.names = FALSE)
options(width = 200); print(s, row.names = FALSE, digits = 3)

# Attribution at U = 0.5 (percent change of each step relative to rFAMS)
a <- d[abs(d$U - 0.5) < 1e-9, ]
a$step_harvest_timing <- 100 * (a$A_pulse_bday - a$B_cont_bdayW_bdayE) / a$rfams
a$step_weight_growth  <- 100 * (a$B_cont_bdayW_bdayE - a$C_cont_contW_bdayE) / a$rfams
a$step_entry_rule     <- 100 * (a$C_cont_contW_bdayE - a$D_cont_contW_exactE) / a$rfams
a$step_binning        <- 100 * (a$regsim - a$regsim_1mm) / a$rfams
a$step_bins1mm_vs_age <- 100 * (a$regsim_1mm - a$A_pulse_bday) / a$rfams
a$step_rfams_vs_exact <- 100 * (a$D_cont_contW_exactE - a$rfams) / a$rfams
write.csv(a, file.path(out, "rfams_attribution_U50.csv"), row.names = FALSE)
print(a[, c("species", "growth", "regulation", "pct_regsim_vs_rfams", "step_harvest_timing", "step_weight_growth",
            "step_entry_rule", "step_binning", "step_bins1mm_vs_age", "step_rfams_vs_exact")], row.names = FALSE, digits = 3)
