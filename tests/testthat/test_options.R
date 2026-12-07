# Voluntary release, recruitment patterns and autocorrelation, Ricker
# stock-recruitment, B/B0, and regulation changes part way through a run.

opt_inputs <- function(nsim = 20, rec_cv = 0.8, U = 0.34) {
  length_bins   <- seq(0, ceiling(353 * 1.6), by = 10)
  bin_midpoints <- (length_bins[-1] + length_bins[-length(length_bins)]) / 2
  gm <- make_growth_matrix(353, 0.374, 0.197, bin_midpoints, length_bins, 0.20, Amax = 8L)
  vc <- make_vulnerability_curves(bin_midpoints, 204, 254, 180, 305, 2.40991e-6, 3.38,
                                  0.374, 1.27)
  list(bin_midpoints = bin_midpoints, length_bins = length_bins,
       Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist,
       Vulcap_bins = vc$Vulcap_bins, Vulharv_bins = vc$Vulharv_bins,
       trophyvul_bins = vc$trophyvul_bins, Fec_bins = vc$Fec_bins,
       Wt_bins = vc$Wt_bins, S_bins = vc$S_bins, Amax = 8L, Ymax = 128L,
       Ro = 1000, rec_cv = rec_cv, U = U, DisMort = 0.09, nsim = nsim)
}
run_opt <- function(inp, ..., seed = 11) {
  set.seed(seed)
  do.call(run_population_simulation, c(inp, list(...)))
}

# ---- Voluntary release --------------------------------------------------------

test_that("release_legal = 0 changes nothing and 1 stops all harvest", {
  inp <- opt_inputs(nsim = 1, rec_cv = 0)
  base <- run_opt(inp, collect_full_output = FALSE)$sim_df
  expect_identical(run_opt(inp, collect_full_output = FALSE, release_legal = 0)$sim_df, base)
  all_rel <- run_opt(inp, collect_full_output = FALSE, release_legal = 1)$sim_df
  expect_equal(all_rel$YPR, 0)
  expect_equal(all_rel$HPR, 0)
  expect_gt(all_rel$SPR, base$SPR)
  expect_gt(all_rel$DPR, base$DPR)
})

test_that("released legal fish die at the discard rate", {
  inp <- opt_inputs(nsim = 1, rec_cv = 0)
  # Releasing half the legal fish is the same as halving harvest vulnerability
  # and adding the released half to the discards, which is what a capture
  # curve with half the harvest curve does
  a <- run_opt(inp, collect_full_output = FALSE, release_legal = 0.5)$sim_df
  inp2 <- inp; inp2$Vulharv_bins <- inp$Vulharv_bins * 0.5
  b <- run_opt(inp2, collect_full_output = FALSE)$sim_df
  # (Ueff differs: its denominator is the legal fish before voluntary release)
  keep <- setdiff(names(a), "Ueff")
  expect_equal(a[keep], b[keep], tolerance = 1e-12)
  # More fish survive to be caught again when legal fish are released
  base <- run_opt(inp, collect_full_output = FALSE)$sim_df
  expect_gt(a$CPR, base$CPR)
  expect_error(run_opt(inp, release_legal = 1.5), "release_legal")
})

# ---- Recruitment autocorrelation and patterns ------------------------------------

test_that("rec_rho keeps the draws and the mean but correlates years", {
  inp <- opt_inputs(nsim = 1, rec_cv = 0.8)
  inp$Ymax <- 5000L
  set.seed(5); r0 <- run_opt(inp, rec_rho = 0, seed = 5)$all_Recruit[-(1:28), 1]
  s0 <- .Random.seed
  set.seed(5); r7 <- run_opt(inp, rec_rho = 0.7, seed = 5)$all_Recruit[-(1:28), 1]
  expect_identical(.Random.seed, s0)              # same number of draws
  ac <- function(x) cor(log(x[-1]), log(x[-length(x)]))
  expect_lt(abs(ac(r0)), 0.06)
  expect_equal(ac(r7), 0.7, tolerance = 0.06)
  expect_equal(mean(r7), 1000, tolerance = 0.1)     # mean still Ro
  expect_equal(sd(log(r7)), sd(log(r0)), tolerance = 0.1)
  expect_error(run_opt(inp, rec_rho = 1), "rec_rho")
})

test_that("autocorrelated recruitment gives the same results on every path", {
  inp <- opt_inputs(nsim = 101)
  full <- run_opt(inp, rec_rho = 0.6, collect_full_output = TRUE)$sim_df
  vec  <- run_opt(inp, rec_rho = 0.6, collect_full_output = FALSE)$sim_df
  expect_equal(vec, full, tolerance = 1e-8)
  for (dd in list(list(enable_ddr = TRUE), list(enable_ddr = TRUE, sr_model = "ricker"))) {
    f <- do.call(run_opt, c(list(inp), dd, rec_rho = 0.6, collect_full_output = TRUE))$sim_df
    b <- do.call(run_opt, c(list(inp), dd, rec_rho = 0.6, collect_full_output = FALSE))$sim_df
    expect_equal(b, f, tolerance = 1e-8)
  }
})

test_that("rec_pattern multiplies recruitment in the fished years", {
  inp <- opt_inputs(nsim = 1, rec_cv = 0)
  pat <- c(1, 1, 1, 1, 2) / 1.2
  o <- run_opt(inp, rec_pattern = pat, collect_full_output = TRUE)
  burn <- o$burnin_years
  expect_equal(o$all_Recruit[seq_len(burn), 1], rep(1000, burn))
  expect_equal(o$all_Recruit[burn + 1:10, 1], 1000 * rep(pat, 2))
  # Same answer on every path, with and without noise and DD recruitment
  for (args in list(list(rec_cv = 0), list(rec_cv = 0.8), list(rec_cv = 0.8, enable_ddr = TRUE),
                    list(rec_cv = 0.8, enable_ddg = FALSE, rec_rho = 0.5))) {
    i2 <- modifyList(opt_inputs(nsim = 30), args)
    f <- run_opt(i2, rec_pattern = pat, collect_full_output = TRUE)$sim_df
    b <- run_opt(i2, rec_pattern = pat, collect_full_output = FALSE)$sim_df
    expect_equal(b, f, tolerance = 1e-8)
  }
  expect_error(run_opt(inp, rec_pattern = c(1, -1)), "rec_pattern")
})

# ---- Ricker stock-recruitment -------------------------------------------------------

test_that("Ricker recruitment has the stated steepness and unfished level", {
  inp <- opt_inputs(nsim = 1, rec_cv = 0, U = 0)
  o <- run_opt(inp, enable_ddr = TRUE, sr_model = "ricker", steepness = 0.8,
               collect_full_output = TRUE)
  expect_equal(o$all_Recruit[128, 1], 1000, tolerance = 1e-6)
  expect_equal(o$sim_df$SPR, 1, tolerance = 1e-6)
  # Fished: Ricker recruitment at the equilibrium eggs follows the formula
  fished <- run_opt(modifyList(inp, list(U = 0.6)), enable_ddr = TRUE, sr_model = "ricker",
                    steepness = 0.8, collect_full_output = TRUE)
  E <- fished$all_EggProd[127, 1]; E0 <- o$all_EggProd[128, 1]
  b <- log(5 * 0.8) / 0.8
  expect_equal(fished$all_Recruit[128, 1], 1000 * (E / E0) * exp(b * (1 - E / E0)),
               tolerance = 1e-6)
  bh <- run_opt(modifyList(inp, list(U = 0.6)), enable_ddr = TRUE, steepness = 0.8,
                collect_full_output = TRUE)
  expect_false(isTRUE(all.equal(bh$sim_df$SPR, fished$sim_df$SPR)))
  # Batched path agrees
  i3 <- opt_inputs(nsim = 40)
  f <- run_opt(i3, enable_ddr = TRUE, sr_model = "ricker", collect_full_output = TRUE)$sim_df
  g <- run_opt(i3, enable_ddr = TRUE, sr_model = "ricker", collect_full_output = FALSE)$sim_df
  expect_equal(g, f, tolerance = 1e-8)
})

# ---- B/B0 --------------------------------------------------------------------------

test_that("B/B0 is 1 unfished, falls with fishing, and matches the yearly series", {
  unf <- run_opt(opt_inputs(nsim = 1, rec_cv = 0, U = 0), collect_full_output = FALSE)$sim_df
  expect_equal(unf$BB0, 1, tolerance = 1e-8)
  o <- run_opt(opt_inputs(nsim = 5), collect_full_output = TRUE)
  expect_true(all(o$sim_df$BB0 > 0 & o$sim_df$BB0 < 1.5))
  idx <- (128 - 49):128
  expect_equal(o$sim_df$BB0, colMeans(o$all_BB0[idx, , drop = FALSE]), tolerance = 1e-10)
  fished <- run_opt(opt_inputs(nsim = 1, rec_cv = 0, U = 0.6), collect_full_output = FALSE)$sim_df
  expect_lt(fished$BB0, 1)
})

# ---- Regulation change ------------------------------------------------------------

test_that("a regulation change to the same settings changes nothing", {
  inp <- opt_inputs(nsim = 10)
  base <- run_opt(inp, collect_full_output = TRUE)
  same <- run_opt(inp, change_year = 20, regulation2 = list(U = inp$U))
  expect_equal(same$sim_df, base$sim_df, tolerance = 1e-12)
  expect_equal(same$all_YPR, base$all_YPR, tolerance = 1e-12)
})

test_that("after a change the final years match a run under the new regulation", {
  inp <- opt_inputs(nsim = 1, rec_cv = 0)
  vc2 <- make_vulnerability_curves(inp$bin_midpoints, 204, 305, 180, 305, 2.40991e-6, 3.38,
                                   0.374, 1.27)
  new <- list(U = 0.5, Vulharv_bins = vc2$Vulharv_bins, DisMort = 0.2)
  ch <- run_opt(inp, change_year = 3, regulation2 = new)
  ref <- run_opt(modifyList(inp, new), collect_full_output = FALSE)
  expect_equal(ch$sim_df, ref$sim_df, tolerance = 1e-10)
  # Before the change the series follows the first regulation
  first <- run_opt(inp, collect_full_output = TRUE)
  yrs <- seq_len(ch$burnin_years + 2)
  expect_equal(ch$all_YPR[yrs, 1], first$all_YPR[yrs, 1])
  # Yield in the change year already uses the new harvest rate
  y <- ch$burnin_years + 3
  expect_false(isTRUE(all.equal(ch$all_YPR[y, 1], first$all_YPR[y, 1])))
  expect_error(run_opt(inp, change_year = 3, regulation2 = list(bag = 2)), "regulation2")
  expect_error(run_opt(inp, change_year = 0, regulation2 = new), "change_year")
})

test_that("release_length limits voluntary release to fish at or above it", {
  inp <- opt_inputs(nsim = 1, rec_cv = 0)
  all_rel <- run_opt(inp, collect_full_output = FALSE, release_legal = 0.6)$sim_df
  # A length below every fish is the same as releasing all legal fish
  expect_equal(run_opt(inp, collect_full_output = FALSE, release_legal = 0.6,
                       release_length = 0)$sim_df, all_rel, tolerance = 1e-12)
  # A length no fish reach is the same as no voluntary release
  none <- run_opt(inp, collect_full_output = FALSE)$sim_df
  expect_equal(run_opt(inp, collect_full_output = FALSE, release_legal = 0.6,
                       release_length = 5000)$sim_df, none, tolerance = 1e-12)
  # Releasing only memorable-size fish (305 mm) keeps more yield than releasing
  # every legal fish, and still adds memorable fish
  big <- run_opt(inp, collect_full_output = FALSE, release_legal = 0.6, release_length = 305)$sim_df
  expect_gt(big$YPR, all_rel$YPR)
  expect_lt(big$YPR, none$YPR)
  expect_gt(big$MPR, none$MPR)
  # The same on the full path, and through a regulation change
  expect_equal(run_opt(inp, collect_full_output = TRUE, release_legal = 0.6,
                       release_length = 305)$sim_df, big, tolerance = 1e-10)
  ch <- run_opt(inp, change_year = 1, regulation2 = list(release_legal = 0.6, release_length = 305))
  expect_equal(ch$sim_df$YPR, big$YPR, tolerance = 1e-10)
  expect_error(run_opt(inp, release_legal = 0.5, release_length = -1), "release_length")
})

test_that("Ueff is U x (1 - release) for fully vulnerable legal fish", {
  inp <- opt_inputs(nsim = 1, rec_cv = 0)
  # Knife-edge, fully vulnerable legal fish: every bin legal and catchable
  inp$Vulcap_bins[] <- 1; inp$Vulharv_bins[] <- 1
  for (r in c(0, 0.1, 0.55)) {
    inp$U <- 0.4
    o <- run_opt(inp, release_legal = r, collect_full_output = FALSE)$sim_df
    expect_equal(o$Ueff, 0.4 * (1 - r), tolerance = 1e-10, info = r)
    f <- run_opt(inp, release_legal = r, collect_full_output = TRUE)$sim_df
    expect_equal(f$Ueff, o$Ueff, tolerance = 1e-10)
  }
  # With partial vulnerability it is a weighted share, below U, and 0 at U = 0
  inp2 <- opt_inputs(nsim = 1, rec_cv = 0)
  o <- run_opt(inp2, release_legal = 0.1, collect_full_output = FALSE)$sim_df
  expect_true(o$Ueff > 0 && o$Ueff <= 0.34 * 0.9 + 1e-12)
  inp0 <- inp2; inp0$U <- 0
  expect_equal(run_opt(inp0, collect_full_output = FALSE)$sim_df$Ueff, 0)
  # Releasing only big fish: Ueff between no release and releasing every legal fish
  big <- run_opt(inp2, release_legal = 0.6, release_length = 305, collect_full_output = FALSE)$sim_df$Ueff
  expect_gt(big, run_opt(inp2, release_legal = 0.6, collect_full_output = FALSE)$sim_df$Ueff)
  expect_lt(big, run_opt(inp2, collect_full_output = FALSE)$sim_df$Ueff)
})
