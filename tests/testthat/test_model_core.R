# Shared grid setup used across multiple tests
make_wc_grid <- function(Linf = 353) {
  max_length  <- ceiling(Linf * 1.6)
  length_bins <- seq(0, max_length, by = 10)
  L_bins      <- length(length_bins) - 1
  bin_midpoints <- (length_bins[-1] + length_bins[-(L_bins + 1)]) / 2
  list(length_bins = length_bins, bin_midpoints = bin_midpoints, L_bins = L_bins)
}

# ---- make_growth_matrix --------------------------------------------------------

test_that("make_growth_matrix holds the CV of length at age and tracks the VB mean", {
  g  <- make_wc_grid()
  gm <- make_growth_matrix(353, 0.374, 0.197, g$bin_midpoints, g$length_bins, 0.20, Amax = 8L)
  v  <- gm$recruit_dist
  for (a in 1:8) {
    mu <- sum(v * g$bin_midpoints)
    cv <- sqrt(sum(v * (g$bin_midpoints - mu)^2)) / mu
    expect_lt(abs(mu - gm$mean_length_at_age[a]), 2)
    expect_lt(abs(cv - 0.20), 0.02)
    if (a < 8) v <- drop(v %*% gm$Growth_matrix[, , a])
  }
  # Spread grows with age, so some age-8 fish are longer than Linf
  expect_gt(sum(v[g$bin_midpoints > 353]), 0.2)
})

test_that("make_growth_matrix requires Amax", {
  g <- make_wc_grid()
  expect_error(make_growth_matrix(353, 0.374, 0.197, g$bin_midpoints, g$length_bins, 0.20),
               "Amax")
})


test_that("make_growth_matrix row-sums are 1 (stochastic matrix)", {
  g <- make_wc_grid()
  gm <- make_growth_matrix(353, 0.374, 0.197, g$bin_midpoints, g$length_bins, 0.20, Amax = 8L)
  expect_true(all(abs(apply(gm$Growth_matrix, 3, rowSums) - 1) < 1e-9))
})

test_that("make_growth_matrix recruit_dist sums to 1", {
  g <- make_wc_grid()
  gm <- make_growth_matrix(353, 0.374, 0.197, g$bin_midpoints, g$length_bins, 0.20, Amax = 8L)
  expect_equal(sum(gm$recruit_dist), 1, tolerance = 1e-9)
})

test_that("make_growth_matrix all values non-negative", {
  g <- make_wc_grid()
  gm <- make_growth_matrix(353, 0.374, 0.197, g$bin_midpoints, g$length_bins, 0.20, Amax = 8L)
  expect_true(all(gm$Growth_matrix >= 0))
  expect_true(all(gm$recruit_dist  >= 0))
})

test_that("make_growth_matrix deterministic (CV = 0): each row has exactly one 1", {
  g <- make_wc_grid()
  gm <- make_growth_matrix(353, 0.374, 0.197, g$bin_midpoints, g$length_bins, 0, Amax = 8L)
  expect_true(all(apply(gm$Growth_matrix > 0, 3, rowSums) == 1))
  expect_equal(sum(gm$recruit_dist > 0), 1)
})

test_that("make_growth_matrix returns correct structure", {
  g  <- make_wc_grid()
  gm <- make_growth_matrix(353, 0.374, 0.197, g$bin_midpoints, g$length_bins, 0.20, Amax = 8L)
  expect_named(gm, c("Growth_matrix", "recruit_dist", "mean_length_at_age"))
  expect_equal(dim(gm$Growth_matrix), c(g$L_bins, g$L_bins, 7L))
  expect_length(gm$mean_length_at_age, 8L)
  expect_length(gm$recruit_dist, g$L_bins)
})

# ---- make_vulnerability_curves -----------------------------------------------

test_that("fecundity defaults reproduce the relative-units formula exactly", {
  g  <- make_wc_grid()
  vc <- make_vulnerability_curves(
    g$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27
  )
  W    <- 2.40991e-6 * g$bin_midpoints^3.38 / 1000
  Wmat <- 2.40991e-6 * 180^3.38 / 1000
  mat  <- 1 / (1 + exp(-(W - Wmat) / (Wmat * 0.1)))
  expect_equal(vc$maturity_ogive_bins, mat)
  expect_equal(vc$Fec_bins, W^1.27 * mat)
})

test_that("mat_spread widens the maturity ogive around mat_size", {
  g  <- make_wc_grid()
  b  <- g$bin_midpoints
  narrow <- make_vulnerability_curves(b, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27)
  wide   <- make_vulnerability_curves(b, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27,
                                      mat_spread = 0.4)
  below <- b < 170; above <- b > 190
  expect_true(all(wide$maturity_ogive_bins[below] >= narrow$maturity_ogive_bins[below]))
  expect_true(all(wide$maturity_ogive_bins[above] <= narrow$maturity_ogive_bins[above]))
  expect_error(make_vulnerability_curves(b, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374,
                                         1.27, mat_spread = 0), "mat_spread")
  expect_error(make_vulnerability_curves(b, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374,
                                         1.27, female_frac = 1.5), "female_frac")
})

test_that("make_vulnerability_curves returns values in [0, 1]", {
  g  <- make_wc_grid()
  vc <- make_vulnerability_curves(
    g$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27
  )
  expect_true(all(vc$Vulcap_bins    >= 0 & vc$Vulcap_bins    <= 1))
  expect_true(all(vc$Vulharv_bins   >= 0 & vc$Vulharv_bins   <= 1))
  expect_true(all(vc$trophyvul_bins >= 0 & vc$trophyvul_bins <= 1))
  expect_true(all(vc$S_bins         >  0 & vc$S_bins         <= 1))
})

test_that("PSD-M curves are length cutoffs, not logistic curves", {
  g  <- make_wc_grid()
  b  <- g$bin_midpoints
  # Memorable 300 mm and stock 130 mm fall on bin edges: 0 below, 1 at or above
  vc <- make_vulnerability_curves(
    b, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27, stock_size = 130
  )
  expect_equal(vc$trophyvul_bins, as.numeric(b >= 300))
  expect_equal(vc$stockvul_bins,  as.numeric(b >= 130))
  # A cutoff inside a bin counts the share of that bin at or above it
  vc2 <- make_vulnerability_curves(
    b, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27
  )
  expect_equal(vc2$trophyvul_bins[b == 305], 0.5)
  expect_equal(vc2$trophyvul_bins[b == 295], 0)
  expect_equal(vc2$trophyvul_bins[b == 315], 1)
})

test_that("trophy length is a cutoff too, and is NULL unless given", {
  g  <- make_wc_grid()
  b  <- g$bin_midpoints
  vc <- make_vulnerability_curves(
    b, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27, trophy_size = 380
  )
  expect_equal(vc$trophy_bins, as.numeric(b >= 380))
  # The memorable cutoff is unchanged by the trophy length
  expect_equal(vc$trophyvul_bins, as.numeric(b >= 300))
  expect_null(make_vulnerability_curves(
    b, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27)$trophy_bins)
  expect_null(make_vulnerability_curves(
    b, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27, trophy_size = NA)$trophy_bins)
})

test_that("quality length is a cutoff too, and is NULL unless given", {
  g  <- make_wc_grid()
  b  <- g$bin_midpoints
  vc <- make_vulnerability_curves(
    b, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27, quality_size = 200
  )
  expect_equal(vc$quality_bins, as.numeric(b >= 200))
  # The memorable cutoff is unchanged by the quality length
  expect_equal(vc$trophyvul_bins, as.numeric(b >= 300))
  expect_null(make_vulnerability_curves(
    b, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27)$quality_bins)
  expect_null(make_vulnerability_curves(
    b, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27, quality_size = NA)$quality_bins)
})

test_that("make_vulnerability_curves fecundity and weight are non-negative", {
  g  <- make_wc_grid()
  vc <- make_vulnerability_curves(
    g$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27
  )
  expect_true(all(vc$Fec_bins >= 0))
  expect_true(all(vc$Wt_bins  >= 0))
})

test_that("harvest slot limits harvest to within-slot fish only", {
  g <- make_wc_grid(Linf = 600)
  vc <- make_vulnerability_curves(
    g$bin_midpoints, 200, 300, 200, 500, 8.16e-6, 3.10, 0.22, 1.18,
    enable_slot = TRUE, slot_type = "harvest", slot_upper = 450
  )
  # Fish well below min (100 mm) and well above max (550 mm) should have ~0 harvest vuln
  small_idx <- which(g$bin_midpoints < 150)
  large_idx <- which(g$bin_midpoints > 520)
  expect_true(all(vc$Vulharv_bins[small_idx] < 0.01))
  expect_true(all(vc$Vulharv_bins[large_idx] < 0.01))
})

test_that("max length limit restricts harvest above ceiling", {
  g <- make_wc_grid(Linf = 600)
  vc <- make_vulnerability_curves(
    g$bin_midpoints, 200, 250, 200, 500, 8.16e-6, 3.10, 0.22, 1.18,
    enable_max_limit = TRUE, max_harvest_size = 400
  )
  large_idx <- which(g$bin_midpoints > 450)
  expect_true(all(vc$Vulharv_bins[large_idx] < 0.01))
})

test_that("make_vulnerability_curves returns expected named list", {
  g  <- make_wc_grid()
  vc <- make_vulnerability_curves(
    g$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27
  )
  expected_names <- c("Vulcap_bins", "Vulharv_bins", "trophyvul_bins", "trophy_bins",
                      "quality_bins", "preferred_bins", "rsd_bins", "stockvul_bins", "Fec_bins",
                      "Wt_bins", "M_bins", "S_bins", "maturity_ogive_bins", "length_ref",
                      "mort_ref_length")
  expect_named(vc, expected_names, ignore.order = TRUE)
})

# ---- run_population_simulation -----------------------------------------------

# Helper: build white-crappie inputs for a fast test run
make_wc_inputs <- function(nsim = 20) {
  g  <- make_wc_grid()
  gm <- make_growth_matrix(353, 0.374, 0.197, g$bin_midpoints, g$length_bins, 0.20, Amax = 8L)
  vc <- make_vulnerability_curves(
    g$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27
  )
  list(
    bin_midpoints = g$bin_midpoints, length_bins = g$length_bins,
    Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist,
    Vulcap_bins = vc$Vulcap_bins, Vulharv_bins = vc$Vulharv_bins,
    trophyvul_bins = vc$trophyvul_bins, Fec_bins = vc$Fec_bins,
    Wt_bins = vc$Wt_bins, S_bins = vc$S_bins,
    Amax = 8L, Ymax = 128L,
    Ro = 1000, rec_cv = 0.8, U = 0.34, DisMort = 0.09, nsim = nsim
  )
}

test_that("eggs_per_kg and female_frac scale fecundity but leave SPR alone", {
  g   <- make_wc_grid()
  vc1 <- make_vulnerability_curves(
    g$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27
  )
  vc2 <- make_vulnerability_curves(
    g$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27,
    eggs_per_kg = 220000, female_frac = 0.5
  )
  expect_equal(vc2$Fec_bins, 110000 * vc1$Fec_bins)
  inp <- make_wc_inputs(nsim = 5)
  set.seed(3)
  o1 <- do.call(run_population_simulation, inp)
  inp$Fec_bins <- vc2$Fec_bins
  set.seed(3)
  o2 <- do.call(run_population_simulation, inp)
  expect_equal(o2$sim_df$SPR, o1$sim_df$SPR, tolerance = 1e-10)
  expect_equal(o2$sim_df$YPR, o1$sim_df$YPR, tolerance = 1e-10)
})

test_that("run_population_simulation returns expected structure (full output)", {
  set.seed(1)
  inp <- make_wc_inputs()
  out <- do.call(run_population_simulation,
                 c(inp, collect_full_output = TRUE))

  expect_named(out, c("sim_df", "burnin_years",
                      "all_YPR", "all_SPR", "all_PSDM", "all_MPR", "all_EggProd",
                      "all_BB0", "all_Recruit", "all_Abundance", "all_AgeAbundance"),
               ignore.order = TRUE)
  expect_named(out$sim_df, c("sim", "YPR", "SPR", "PSD", "PSDM", "QPR", "MPR", "TPR",
                             "MeanLengthHarvested", "Recruit", "Ro",
                             "PSDP", "PSDT", "RSDX", "PSD_SQ", "PSD_QP", "PSD_PM", "PSD_MT",
                             "BB0", "Ueff", "PPR", "HPR", "CPR", "MCPR", "TCPR", "DPR",
                             "Pmat", "Popt", "Pmega", "Pobj", "Lc_Lmat", "L25_Lmat",
                             "Lmax5_Linf", "Lmean_Lopt", "Lmean_LFM",
                             paste0("CV_", c("YPR", "SPR", "PSD", "PSDP", "PSDM", "PSDT", "RSDX",
                                             "QPR", "PPR", "MPR", "TPR", "HPR", "CPR"))))
  # Every output is described in metric_info()
  expect_setequal(setdiff(names(out$sim_df), c("sim", "Recruit", "Ro")), metric_info()$metric)
  # No trophy or quality length: TPR, PSD and QPR are NA, with no all_TPR,
  # all_PSD or all_QPR
  expect_true(all(is.na(out$sim_df$TPR)))
  expect_true(all(is.na(out$sim_df$PSD)))
  expect_true(all(is.na(out$sim_df$QPR)))
  expect_equal(nrow(out$sim_df), inp$nsim)
  expect_equal(ncol(out$all_YPR), inp$nsim)
  expect_equal(nrow(out$all_YPR), inp$Ymax)
})

test_that("run_population_simulation SPR is non-negative and finite", {
  set.seed(2)
  out <- do.call(run_population_simulation, c(make_wc_inputs(), collect_full_output = FALSE))
  spr <- out$sim_df$SPR
  # SPR = stock egg production relative to unfished equilibrium.
  # Stochastic (lognormal recruitment); may exceed 1 in favourable recruitment
  # years. Guaranteed invariants are finiteness and non-negativity.
  expect_true(all(is.finite(spr)))
  expect_true(all(spr >= 0))
})

test_that("run_population_simulation YPR is non-negative", {
  set.seed(3)
  out <- do.call(run_population_simulation, c(make_wc_inputs(), collect_full_output = FALSE))
  expect_true(all(out$sim_df$YPR >= 0, na.rm = TRUE))
})

test_that("run_population_simulation with U = 0 gives higher SPR than U = 0.5", {
  set.seed(42)
  inp0   <- make_wc_inputs(nsim = 50); inp0$U   <- 0.0
  inp50  <- make_wc_inputs(nsim = 50); inp50$U  <- 0.5
  out0  <- do.call(run_population_simulation, c(inp0,  collect_full_output = FALSE))
  out50 <- do.call(run_population_simulation, c(inp50, collect_full_output = FALSE))
  expect_gt(mean(out0$sim_df$SPR), mean(out50$sim_df$SPR))
})

test_that("collect_full_output = FALSE omits matrix outputs", {
  set.seed(5)
  out <- do.call(run_population_simulation, c(make_wc_inputs(), collect_full_output = FALSE))
  expect_false("all_YPR" %in% names(out))
  expect_false("all_Abundance" %in% names(out))
})

test_that("burnin_years equals min(Ymax, Amax + 20)", {
  set.seed(6)
  inp <- make_wc_inputs()
  out <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))
  expect_equal(out$burnin_years, min(inp$Ymax, inp$Amax + 20))
})

test_that("fast path (collect_full_output=FALSE) gives same sim_df as full path at same seed", {
  inp <- make_wc_inputs(nsim = 200)
  set.seed(42)
  out_full <- do.call(run_population_simulation, c(inp, list(collect_full_output = TRUE)))
  set.seed(42)
  out_fast <- do.call(run_population_simulation, c(inp, list(collect_full_output = FALSE)))
  expect_equal(out_full$sim_df, out_fast$sim_df, tolerance = 1e-8)
})

test_that("fast path matches full path with DDR enabled", {
  inp <- make_wc_inputs(nsim = 100)
  set.seed(99)
  out_full <- do.call(run_population_simulation,
                      c(inp, list(collect_full_output = TRUE,
                                  enable_ddr = TRUE, steepness = 0.7)))
  set.seed(99)
  out_fast <- do.call(run_population_simulation,
                      c(inp, list(collect_full_output = FALSE,
                                  enable_ddr = TRUE, steepness = 0.7)))
  expect_equal(out_full$sim_df, out_fast$sim_df, tolerance = 1e-8)
})

test_that("fast path matches full path at U = 0 (MeanLengthHarvested is NA, not NaN)", {
  inp   <- make_wc_inputs(nsim = 50)
  inp$U <- 0.0
  set.seed(77)
  out_full <- do.call(run_population_simulation, c(inp, list(collect_full_output = TRUE)))
  set.seed(77)
  out_fast <- do.call(run_population_simulation, c(inp, list(collect_full_output = FALSE)))
  expect_equal(out_full$sim_df, out_fast$sim_df, tolerance = 1e-8)
  expect_true(all(is.na(out_full$sim_df$MeanLengthHarvested)))
  expect_false(any(is.nan(out_full$sim_df$MeanLengthHarvested)))
})

test_that("fast path sim_df columns are finite and biologically plausible", {
  set.seed(7)
  inp <- make_wc_inputs(nsim = 50)
  out <- do.call(run_population_simulation, c(inp, list(collect_full_output = FALSE)))
  df  <- out$sim_df
  expect_true(all(is.finite(df$SPR)))
  expect_true(all(df$SPR    >= 0))
  expect_true(all(df$YPR    >= 0, na.rm = TRUE))
  expect_true(all(df$PSDM   >= 0 & df$PSDM   <= 1, na.rm = TRUE))
  expect_true(all(is.finite(df$MPR) & df$MPR >= 0))
  expect_true(all(df$Recruit > 0, na.rm = TRUE))
})

# Two bins; every fish moves to the memorable bin at age 2 and survival is 0.5
# per year with no fishing, so each recruit adds 0.5 + 0.25 = 0.75 memorable
# fish to the population (ages 2 and 3): MPR = 75 per 100 recruits.
make_mpr_inputs <- function() {
  list(
    bin_midpoints = c(5, 15), length_bins = c(0, 10, 20),
    Growth_matrix = matrix(c(0, 0, 1, 1), 2, 2), recruit_dist = c(1, 0),
    Vulcap_bins = c(0, 0), Vulharv_bins = c(0, 0), trophyvul_bins = c(0, 1),
    Fec_bins = c(0, 1), Wt_bins = c(0, 0), S_bins = c(0.5, 0.5),
    Amax = 3L, Ymax = 100L, Ro = 1000, rec_cv = 0, U = 0, DisMort = 0, nsim = 1
  )
}

test_that("MPR is memorable fish in the population per 100 recruits", {
  inp <- make_mpr_inputs()
  vectorized <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))
  full       <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))
  # DDR at U = 0 keeps recruitment at Ro and runs the year-by-year loop
  loop       <- do.call(run_population_simulation,
                        c(inp, collect_full_output = FALSE, enable_ddr = TRUE))
  expect_equal(vectorized$sim_df$MPR, 75)
  expect_equal(full$sim_df$MPR, 75)
  expect_equal(loop$sim_df$MPR, 75)
})

# Three bins; fish reach the memorable bin at age 2 and the trophy bin at
# age 3, with survival 0.5 per year and no fishing. Memorable fish per recruit
# = 0.5 + 0.25 (ages 2 and 3), trophy fish per recruit = 0.25 (age 3):
# MPR = 75 and TPR = 25 per 100 recruits.
make_tpr_inputs <- function() {
  list(
    bin_midpoints = c(5, 15, 25), length_bins = c(0, 10, 20, 30),
    Growth_matrix = matrix(c(0, 0, 0, 1, 0, 0, 0, 1, 1), 3, 3),
    recruit_dist = c(1, 0, 0),
    Vulcap_bins = c(0, 0, 0), Vulharv_bins = c(0, 0, 0),
    trophyvul_bins = c(0, 1, 1), trophy_bins = c(0, 0, 1),
    Fec_bins = c(0, 1, 1), Wt_bins = c(0, 0, 0), S_bins = c(0.5, 0.5, 0.5),
    Amax = 3L, Ymax = 100L, Ro = 1000, rec_cv = 0, U = 0, DisMort = 0, nsim = 1
  )
}

test_that("TPR is trophy fish in the population per 100 recruits", {
  inp <- make_tpr_inputs()
  vectorized <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))
  full       <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))
  loop       <- do.call(run_population_simulation,
                        c(inp, collect_full_output = FALSE, enable_ddr = TRUE))
  for (out in list(vectorized, full, loop)) {
    expect_equal(out$sim_df$MPR, 75)
    expect_equal(out$sim_df$TPR, 25)
  }
  expect_true("all_TPR" %in% names(full))
})

test_that("TPR is NA on every path when no trophy bins are given", {
  inp <- make_tpr_inputs()
  inp$trophy_bins <- NULL
  vectorized <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))
  full       <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))
  loop       <- do.call(run_population_simulation,
                        c(inp, collect_full_output = FALSE, enable_ddr = TRUE))
  for (out in list(vectorized, full, loop)) {
    expect_true(is.na(out$sim_df$TPR))
    expect_equal(out$sim_df$MPR, 75)
  }
  expect_false("all_TPR" %in% names(full))
})

test_that("TPR matches between the fast and full paths and averages to all_TPR", {
  inp <- make_wc_inputs(nsim = 10)
  inp$trophy_bins <- make_vulnerability_curves(
    make_wc_grid()$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27,
    trophy_size = 330)$trophy_bins
  set.seed(29)
  full <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))
  set.seed(29)
  fast <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))
  expect_equal(fast$sim_df$TPR, full$sim_df$TPR, tolerance = 1e-8)
  expect_true(all(full$sim_df$TPR > 0 & full$sim_df$TPR < full$sim_df$MPR))
  idx <- (inp$Ymax - 49L):inp$Ymax
  expect_equal(colMeans(full$all_TPR[idx, , drop = FALSE]), full$sim_df$TPR)
})

# make_tpr_inputs() with stock-size fish in bins 2 and 3 and quality-size
# fish in bin 3. Each year there are 500 fish in bin 2 and 250 in bin 3, so
# PSD = 250 / 750 = 1/3 and PSD-M (memorable = bins 2 and 3) = 1. Quality
# fish per recruit = 0.25 (age 3), so QPR = 25 per 100 recruits.
make_psd_inputs <- function() {
  inp <- make_tpr_inputs()
  inp$stockvul_bins <- c(0, 1, 1)
  inp$quality_bins  <- c(0, 0, 1)
  inp
}

test_that("PSD is quality-size fish as a proportion of stock-size fish", {
  inp <- make_psd_inputs()
  vectorized <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))
  full       <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))
  loop       <- do.call(run_population_simulation,
                        c(inp, collect_full_output = FALSE, enable_ddr = TRUE))
  for (out in list(vectorized, full, loop)) {
    expect_equal(out$sim_df$PSD, 1 / 3)
    expect_equal(out$sim_df$PSDM, 1)
    expect_equal(out$sim_df$QPR, 25)
  }
  expect_true(all(c("all_PSD", "all_QPR") %in% names(full)))
})

test_that("PSD is NA on every path when no quality bins are given", {
  inp <- make_psd_inputs()
  inp$quality_bins <- NULL
  vectorized <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))
  full       <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))
  loop       <- do.call(run_population_simulation,
                        c(inp, collect_full_output = FALSE, enable_ddr = TRUE))
  for (out in list(vectorized, full, loop)) {
    expect_true(is.na(out$sim_df$PSD))
    expect_true(is.na(out$sim_df$QPR))
    expect_equal(out$sim_df$PSDM, 1)
  }
  expect_false(any(c("all_PSD", "all_QPR") %in% names(full)))
})

test_that("PSD matches between the fast and full paths and averages to all_PSD", {
  inp <- make_wc_inputs(nsim = 10)
  vc  <- make_vulnerability_curves(
    make_wc_grid()$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27,
    stock_size = 130, quality_size = 200)
  inp$stockvul_bins <- vc$stockvul_bins
  inp$quality_bins  <- vc$quality_bins
  set.seed(31)
  full <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))
  set.seed(31)
  fast <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))
  expect_equal(fast$sim_df$PSD, full$sim_df$PSD, tolerance = 1e-8)
  expect_equal(fast$sim_df$QPR, full$sim_df$QPR, tolerance = 1e-8)
  # Quality length (200 mm) is below memorable length (305 mm), so PSD > PSD-M
  # and QPR > MPR
  expect_true(all(full$sim_df$PSD > full$sim_df$PSDM & full$sim_df$PSD < 1))
  expect_true(all(full$sim_df$QPR > full$sim_df$MPR))
  idx <- (inp$Ymax - 49L):inp$Ymax
  expect_equal(colMeans(full$all_PSD[idx, , drop = FALSE]), full$sim_df$PSD)
  expect_equal(colMeans(full$all_QPR[idx, , drop = FALSE]), full$sim_df$QPR)
})

test_that("annual MPR time series averages to the reported MPR", {
  inp <- make_wc_inputs(nsim = 10)
  set.seed(23)
  out <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))
  idx <- (inp$Ymax - 49L):inp$Ymax
  expect_equal(colMeans(out$all_MPR[idx, , drop = FALSE]), out$sim_df$MPR)
})

test_that("MPR does not depend on the stock-size length, unlike PSD-M", {
  g  <- make_wc_grid()
  vc <- make_vulnerability_curves(g$bin_midpoints, 204, 254, 180, 305,
                                  2.40991e-6, 3.38, 0.374, 1.27, stock_size = 127)
  inp <- make_wc_inputs(nsim = 1); inp$rec_cv <- 0
  all_fish <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))
  inp$stockvul_bins <- vc$stockvul_bins
  stock    <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))
  expect_equal(stock$sim_df$MPR, all_fish$sim_df$MPR)
  expect_false(isTRUE(all.equal(stock$sim_df$PSDM, all_fish$sim_df$PSDM)))
})

test_that("stochastic YPR is not inflated relative to deterministic YPR", {
  # Averaging annual yield / recruits inflates YPR by about 1 + rec_cv^2.
  # Total yield / total recruits should match the deterministic value.
  inp_det <- make_wc_inputs(nsim = 1);  inp_det$rec_cv <- 0
  inp_sto <- make_wc_inputs(nsim = 50); inp_sto$rec_cv <- 0.8
  set.seed(21)
  det <- do.call(run_population_simulation, c(inp_det, collect_full_output = FALSE))
  for (full in c(FALSE, TRUE)) {
    set.seed(21)
    sto <- do.call(run_population_simulation, c(inp_sto, collect_full_output = full))
    expect_lt(abs(mean(sto$sim_df$YPR) / det$sim_df$YPR - 1), 0.10)
  }
})

test_that("annual YPR time series averages to the reported YPR", {
  inp <- make_wc_inputs(nsim = 10)
  set.seed(22)
  out <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))
  idx <- (inp$Ymax - 49L):inp$Ymax
  expect_equal(colMeans(out$all_YPR[idx, , drop = FALSE]), out$sim_df$YPR)
})

test_that("'traditional' is still accepted as the old name for a harvest slot", {
  g    <- make_wc_grid()
  args <- list(g$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27,
               enable_slot = TRUE, slot_upper = 356)
  new <- do.call(make_vulnerability_curves, c(args, slot_type = "harvest"))
  old <- do.call(make_vulnerability_curves, c(args, slot_type = "traditional"))
  expect_equal(new$Vulharv_bins, old$Vulharv_bins)
})

test_that("run_population_simulation still accepts a single growth matrix", {
  set.seed(9)
  inp <- make_wc_inputs(nsim = 3)
  inp$Growth_matrix <- inp$Growth_matrix[, , 1]
  out <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))
  expect_true(all(is.finite(out$sim_df$SPR)))
})

test_that("run_population_simulation rejects an array with the wrong number of ages", {
  inp <- make_wc_inputs(nsim = 2)
  inp$Amax <- 9L
  expect_error(do.call(run_population_simulation, c(inp, collect_full_output = FALSE)), "Amax")
})

test_that("harvest slot and minimum length treat a shared lower limit the same", {
  # With the slot's upper edge far above the grid, a 254-mm harvest slot is a
  # 254-mm minimum length: both edges use SD = 1% of the limit.
  g   <- make_wc_grid()
  arg <- list(g$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27)
  mll  <- do.call(make_vulnerability_curves, arg)
  slot <- do.call(make_vulnerability_curves, c(arg, enable_slot = TRUE,
                                              slot_type = "harvest", slot_upper = 1e5))
  expect_equal(slot$Vulharv_bins, mll$Vulharv_bins, tolerance = 1e-6)
})

test_that("slot and maximum length edges have SD = 1% of the edge length", {
  g  <- make_wc_grid()
  vc <- make_vulnerability_curves(g$bin_midpoints, 204, 0, 180, 305, 2.40991e-6, 3.38,
                                  0.374, 1.27, enable_max_limit = TRUE, max_harvest_size = 305)
  i  <- which(g$bin_midpoints == 305)
  if (length(i)) expect_equal(vc$Vulharv_bins[i] / vc$Vulcap_bins[i], 0.5, tolerance = 1e-9)
  # 10 mm past a 305-mm maximum is 10/3.05 SDs: about 4% still harvestable
  j  <- which(g$bin_midpoints == 315)
  expect_equal(vc$Vulharv_bins[j] / vc$Vulcap_bins[j], 1 / (1 + exp(10 / 3.05)), tolerance = 1e-9)
})

test_that("cap_spread defaults to 1% of Capsize and can be widened", {
  g   <- make_wc_grid()
  arg <- list(g$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27)
  def <- do.call(make_vulnerability_curves, arg)
  one <- do.call(make_vulnerability_curves, c(arg, cap_spread = 0.01))
  expect_identical(def$Vulcap_bins, one$Vulcap_bins)
  ten <- do.call(make_vulnerability_curves, c(arg, cap_spread = 0.10))
  L   <- g$bin_midpoints
  expect_equal(ten$Vulcap_bins, 1 / (1 + exp(-(L - 204) / 20.4)), tolerance = 1e-12)
  # A wider spread catches more fish below Capsize and fewer just above it
  i <- which(L == 185); j <- which(L == 225)
  expect_gt(ten$Vulcap_bins[i], def$Vulcap_bins[i])
  expect_lt(ten$Vulcap_bins[j], def$Vulcap_bins[j])
  expect_error(do.call(make_vulnerability_curves, c(arg, cap_spread = 0)), "cap_spread")
})

test_that("dome is off by default and declines from 99% to 50% when set", {
  g   <- make_wc_grid()
  L   <- g$bin_midpoints
  arg <- list(L, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27)
  flat <- do.call(make_vulnerability_curves, arg)
  dome <- do.call(make_vulnerability_curves, c(arg, dome_start = 345, dome_half = 405))
  ratio <- dome$Vulcap_bins / flat$Vulcap_bins
  expect_equal(ratio[L == 345], 0.99, tolerance = 1e-9)
  expect_equal(ratio[L == 405], 0.50, tolerance = 1e-9)
  expect_true(all(diff(ratio) <= 0))
  # Harvest follows capture, so the dome lowers harvest of the largest fish too
  big <- which(L > 405)
  expect_true(all(dome$Vulharv_bins[big] < flat$Vulharv_bins[big]))
  # dome_half defaults to 1.2 * dome_start
  d2 <- do.call(make_vulnerability_curves, c(arg, dome_start = 300))
  expect_equal(d2$Vulcap_bins[L == 365] / flat$Vulcap_bins[L == 365],
               1 / (1 + exp((365 - 360) / (60 / log(99)))), tolerance = 1e-9)
  expect_error(do.call(make_vulnerability_curves, c(arg, dome_start = 400, dome_half = 350)),
               "dome_half")
})

test_that("harvest slot harvest requires capture", {
  # With a wide capture curve, fish inside a harvest slot are harvested only
  # in proportion to their capture vulnerability.
  g   <- make_wc_grid()
  L   <- g$bin_midpoints
  vc  <- make_vulnerability_curves(L, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27,
                                   enable_slot = TRUE, slot_type = "harvest",
                                   slot_upper = 356, cap_spread = 0.10)
  expect_true(all(vc$Vulharv_bins <= vc$Vulcap_bins + 1e-12))
  i <- which(L == 265)
  expect_lt(vc$Vulharv_bins[i], 0.96)
})

test_that("PSD-M is relative to stock-size fish", {
  g   <- make_wc_grid()
  arg <- list(g$bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27)
  vc_all   <- do.call(make_vulnerability_curves, arg)
  vc_stock <- do.call(make_vulnerability_curves, c(arg, stock_size = 127))
  expect_true(all(vc_all$stockvul_bins == 1))
  inp <- make_wc_inputs(nsim = 1); inp$rec_cv <- 0
  all_fish <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))
  inp$stockvul_bins <- vc_stock$stockvul_bins
  stock    <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))
  N <- stock$all_Abundance[, 1]
  expect_equal(stock$sim_df$PSDM,
               sum(inp$trophyvul_bins * N) / sum(vc_stock$stockvul_bins * N), tolerance = 1e-6)
  expect_gt(stock$sim_df$PSDM, all_fish$sim_df$PSDM)
})

test_that("recruitment noise under density-dependent recruitment is mean-corrected", {
  inp <- make_wc_inputs(nsim = 40); inp$U <- 0
  det <- inp; det$rec_cv <- 0; det$nsim <- 1
  set.seed(31)
  d <- do.call(run_population_simulation, c(det, enable_ddr = TRUE, steepness = 0.95, collect_full_output = FALSE))
  set.seed(31)
  s <- do.call(run_population_simulation, c(inp, enable_ddr = TRUE, steepness = 0.95, collect_full_output = FALSE))
  # Uncorrected noise would inflate mean recruitment by exp(sigma^2 / 2) = 1.28 at CV 0.8
  expect_lt(abs(mean(s$sim_df$Recruit) / d$sim_df$Recruit - 1), 0.10)
})

test_that("Lorenzen mortality equals nat_mort at the reference length and ignores maturity", {
  g <- make_wc_grid(); b <- g$bin_midpoints
  v <- make_vulnerability_curves(b, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27,
                                 mort_method = "lorenzen", mort_ref_length = 225)
  expect_equal(v$M_bins, 0.374 * (b / 225)^-1)
  expect_equal(v$mort_ref_length, 225)
  expect_true(all(diff(v$M_bins) < 0) && all(is.finite(v$S_bins)))
  v2 <- make_vulnerability_curves(b, 204, 254, 230, 305, 2.40991e-6, 3.38, 0.374, 1.27,
                                  mort_method = "lorenzen", mort_ref_length = 225)
  expect_equal(v2$M_bins, v$M_bins)
  expect_error(make_vulnerability_curves(b, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374,
                                         1.27, mort_method = "lorenzen"), "mort_ref_length")
})

test_that("calibrated Lorenzen M averages nat_mort over unfished stock-size fish", {
  sp <- get_species_preset("white_crappie"); gp <- get_growth_preset("white_crappie", "moderate")
  bins <- make_length_bins(Linf = gp$linf)
  gm <- make_growth_matrix(Linf = gp$linf, vbk = gp$vbk, t0 = gp$t0,
                           bin_midpoints = bins$bin_midpoints, length_bins = bins$length_bins,
                           growth_cv = 0.15, Amax = sp$amax)
  v <- make_vulnerability_curves(bins$bin_midpoints, sp$capsize, 0, sp$mat_size,
                                 sp$memorable_size, sp$wl_a, sp$wl_b, gp$nat_mort, sp$fec_exp,
                                 stock_size = sp$stock_size, mort_method = "lorenzen",
                                 Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist)
  o <- run_population_simulation(bins$bin_midpoints, bins$length_bins, gm$Growth_matrix,
         gm$recruit_dist, v$Vulcap_bins, v$Vulharv_bins, v$trophyvul_bins, v$Fec_bins,
         v$Wt_bins, v$S_bins, Amax = sp$amax, Ymax = sp$ymax, Ro = 1000, rec_cv = 0,
         U = 0, DisMort = 0, nsim = 1, collect_full_output = TRUE)
  w <- o$all_Abundance[, 1] * v$stockvul_bins
  expect_equal(sum(w * v$M_bins) / sum(w), gp$nat_mort, tolerance = 2e-3)
  # maturity length does not move the calibration
  v2 <- make_vulnerability_curves(bins$bin_midpoints, sp$capsize, 0, 230,
                                  sp$memorable_size, sp$wl_a, sp$wl_b, gp$nat_mort, sp$fec_exp,
                                  stock_size = sp$stock_size, mort_method = "lorenzen",
                                  Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist)
  expect_equal(v2$M_bins, v$M_bins)
})

test_that("mat_sd gives a cumulative-normal ogive in length centred on mat_size", {
  b <- make_wc_grid()$bin_midpoints
  v <- make_vulnerability_curves(b, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27,
                                 mat_sd = 20)
  expect_equal(v$maturity_ogive_bins, pnorm((b - 180) / 20))
  expect_error(make_vulnerability_curves(b, 204, 254, 180, 305, 2.40991e-6, 3.38, 0.374,
                                         1.27, mat_sd = -1), "mat_sd")
})

# ── Density-dependent growth (experimental) ──────────────────────────────────
ddg_setup <- function() {
  sp <- get_species_preset("walleye"); g <- get_growth_preset("walleye", "moderate")
  b  <- make_length_bins(Linf = g$linf)
  gm <- make_growth_matrix(g$linf, g$vbk, g$t0, b$bin_midpoints, b$length_bins,
                           growth_cv = 0.15, Amax = sp$amax)
  vc <- make_vulnerability_curves(
    bin_midpoints = b$bin_midpoints, Capsize = sp$capsize, Harvlim = 457,
    mat_size = sp$mat_size, memorable_size = sp$memorable_size, stock_size = sp$stock_size,
    trophy_size = sp$trophy_size, wl_a = sp$wl_a, wl_b = sp$wl_b, nat_mort = g$nat_mort,
    fec_exp = sp$fec_exp, mat_sd = sp$mat_sd, mort_method = "lorenzen",
    Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist)
  function(U, rec_cv, ddg, tau = 1.11, full = FALSE, nsim = 1) {
    set.seed(7)
    run_population_simulation(
      b$bin_midpoints, b$length_bins, gm$Growth_matrix, gm$recruit_dist,
      vc$Vulcap_bins, vc$Vulharv_bins, vc$trophyvul_bins, vc$Fec_bins, vc$Wt_bins, vc$S_bins,
      Amax = sp$amax, Ymax = 60, Ro = 1000, rec_cv = rec_cv, U = U, DisMort = 0.1,
      nsim = nsim, stockvul_bins = vc$stockvul_bins, trophy_bins = vc$trophy_bins,
      enable_ddg = ddg, ddg_tau = tau, mean_length_at_age = gm$mean_length_at_age,
      vbk = g$vbk, collect_full_output = full)$sim_df[c("YPR", "SPR", "MPR", "TPR")]
  }
}

test_that("density-dependent growth with tau = 1 reproduces the base model", {
  run <- ddg_setup()
  expect_equal(run(0.3, 1.1, TRUE, tau = 1, nsim = 5),
               run(0.3, 1.1, FALSE, full = TRUE, nsim = 5), tolerance = 1e-10)
})

test_that("density-dependent growth is anchored at unfished density", {
  run <- ddg_setup()
  expect_equal(run(0, 0, TRUE), run(0, 0, FALSE), tolerance = 1e-10)
})

test_that("density-dependent growth compensates under fishing", {
  run <- ddg_setup()
  base <- run(0.3, 0, FALSE); dd <- run(0.3, 0, TRUE); dd15 <- run(0.3, 0, TRUE, tau = 1.5)
  expect_gt(dd$SPR, base$SPR); expect_gt(dd15$SPR, dd$SPR)
  expect_gt(dd$TPR, base$TPR)
})

test_that("density-dependent growth gives the same results on both loop paths", {
  run <- ddg_setup()
  expect_equal(run(0.3, 1.1, TRUE, nsim = 3), run(0.3, 1.1, TRUE, full = TRUE, nsim = 3),
               tolerance = 1e-10)
})

test_that("density-dependent growth checks its inputs", {
  run <- ddg_setup()
  expect_error(run(0.3, 0, TRUE, tau = 1.6), "ddg_tau")
})

test_that("density-dependent batches match the original replicate loop", {
  inp <- make_wc_inputs(nsim = 101)
  g <- make_wc_grid()
  gm <- make_growth_matrix(353, 0.374, 0.197, g$bin_midpoints, g$length_bins,
                           0.20, Amax = inp$Amax)
  inp$mean_length_at_age <- gm$mean_length_at_age
  inp$vbk <- 0.374
  for (settings in list(c(TRUE, FALSE), c(FALSE, TRUE), c(TRUE, TRUE))) {
    args <- c(inp, list(enable_ddg = settings[1], enable_ddr = settings[2],
                        enable_depensation = TRUE))
    set.seed(712)
    batched <- do.call(run_population_simulation, c(args, collect_full_output = FALSE))
    batch_seed <- .Random.seed
    set.seed(712)
    reference <- do.call(run_population_simulation, c(args, collect_full_output = TRUE))
    expect_equal(batched$sim_df, reference$sim_df, tolerance = 1e-10)
    expect_identical(batch_seed, .Random.seed)
  }
})

test_that("a slot's lower edge below the 50% capture length is the limit itself", {
  # Fish between the lower edge and the capture length are kept under a
  # harvest slot and protected under a protective slot, in proportion to
  # their capture vulnerability, as under a minimum length limit.
  g     <- make_wc_grid()
  L     <- g$bin_midpoints
  arg   <- list(L, 204, 150, 180, 305, 2.40991e-6, 3.38, 0.374, 1.27, cap_spread = 0.10)
  mll   <- do.call(make_vulnerability_curves, arg)
  hslot <- do.call(make_vulnerability_curves, c(arg, enable_slot = TRUE,
                                               slot_type = "harvest", slot_upper = 1e5))
  pslot <- do.call(make_vulnerability_curves, c(arg, enable_slot = TRUE,
                                               slot_type = "protective", slot_upper = 250))
  expect_equal(hslot$Vulharv_bins, mll$Vulharv_bins, tolerance = 1e-6)
  i <- which(L > 160 & L < 200)
  expect_true(all(hslot$Vulharv_bins[i] > 0.05))
  expect_true(all(pslot$Vulharv_bins[i] < 1e-4))
})
