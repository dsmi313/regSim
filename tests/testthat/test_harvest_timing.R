# Continuous (type 2) fishing: checks against hand calculations.
one_bin_run <- function(timing, U, M, spawn_time = 0) {
  run_population_simulation(
    bin_midpoints = 100, length_bins = c(95, 105),
    Growth_matrix = matrix(1, 1, 1), recruit_dist = 1,
    Vulcap_bins = 1, Vulharv_bins = 1, trophyvul_bins = 0,
    Fec_bins = 1, Wt_bins = 1, S_bins = exp(-M),
    Amax = 2, Ymax = 30, Ro = 100, rec_cv = 0, U = U, DisMort = 0, nsim = 1,
    collect_full_output = FALSE, harvest_timing = timing, spawn_time = spawn_time)
}

test_that("pulse is the default and continuous matches it with no fishing", {
  a <- one_bin_run("pulse", U = 0, M = 0.4)
  b <- one_bin_run("continuous", U = 0, M = 0.4)
  expect_equal(a$sim_df$YPR, b$sim_df$YPR)
  expect_equal(a$sim_df$SPR, b$sim_df$SPR)
})

test_that("continuous harvest follows the Baranov catch equation", {
  U <- 0.5; M <- 0.4
  F <- -log(1 - U); Z <- F + M
  p <- one_bin_run("pulse", U, M)
  k <- one_bin_run("continuous", U, M)
  # Two ages; age 1 is harvested in its year, age 2 meets the survivors.
  share_pulse <- U + (1 - U) * exp(-M) * U
  share_cont  <- F / Z * (1 - exp(-Z)) * (1 + exp(-Z))
  expect_equal(p$sim_df$YPR / share_pulse, k$sim_df$YPR / share_cont, tolerance = 1e-8)
  expect_lt(k$sim_df$YPR, p$sim_df$YPR)
})

test_that("continuous with no natural deaths harvests U", {
  k <- one_bin_run("continuous", U = 0.3, M = 0)
  p <- one_bin_run("pulse", U = 0.3, M = 0)
  expect_equal(k$sim_df$YPR, p$sim_df$YPR, tolerance = 1e-8)
})

test_that("spawn_time sets when eggs are counted", {
  k0 <- one_bin_run("continuous", U = 0.5, M = 0.4, spawn_time = 0)
  k1 <- one_bin_run("continuous", U = 0.5, M = 0.4, spawn_time = 1)
  expect_gt(k0$sim_df$SPR, k1$sim_df$SPR)
  expect_error(one_bin_run("continuous", U = 0.5, M = 0.4, spawn_time = 2), "spawn_time")
})

test_that("continuous matches pulse with no natural deaths, with discards", {
  run <- function(timing) run_population_simulation(
    bin_midpoints = c(100, 200), length_bins = c(50, 150, 250),
    Growth_matrix = matrix(c(0, 1, 0, 1), 2, 2), recruit_dist = c(1, 0),
    Vulcap_bins = c(0.6, 1), Vulharv_bins = c(0, 0.8), trophyvul_bins = c(0, 0),
    Fec_bins = c(0, 1), Wt_bins = c(0.1, 1), S_bins = c(1, 1),
    Amax = 3, Ymax = 30, Ro = 100, rec_cv = 0, U = 0.4, DisMort = 0.3, nsim = 1,
    release_legal = 0.25, collect_full_output = FALSE, harvest_timing = timing, spawn_time = 1)
  expect_equal(run("continuous")$sim_df$YPR, run("pulse")$sim_df$YPR, tolerance = 1e-8)
  expect_equal(run("continuous")$sim_df$SPR, run("pulse")$sim_df$SPR, tolerance = 1e-8)
})
