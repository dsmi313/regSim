# The vectorized full output (collect_full_output = TRUE) matches the replicate
# loop at the same seed, for every output.
test_that("vectorized full output equals the replicate loop", {
  base <- preset_inputs("white_crappie", Harvlim = 254)
  base <- modifyList(base, list(collect_full_output = TRUE, nsim = 5, rec_cv = 0.8, U = 0.3))
  change <- list(change_year = 12,
                 regulation2 = list(U = 0.5, Vulharv_bins = base$Vulharv_bins * 0.5))
  cases <- list(
    default = list(), no_harvest = list(U = 0), constant = list(rec_cv = 0),
    autocorrelated = list(rec_rho = 0.5), pattern = list(rec_pattern = c(1, 0, 3)),
    change = change, short = list(Ymax = base$Amax + 23),
    ddr = list(enable_ddr = TRUE),
    ddr_depensation = list(enable_ddr = TRUE, enable_depensation = TRUE, U = 0.8),
    ddr_change = c(change, list(enable_ddr = TRUE)),
    ddr_batches = list(enable_ddr = TRUE, nsim = 103),
    ddg = list(enable_ddg = TRUE), ddg_change = c(change, list(enable_ddg = TRUE)))
  for (nm in names(cases)) {
    a <- modifyList(base, cases[[nm]])
    set.seed(1)
    fast <- do.call(run_population_simulation, a)
    old <- options(regSim.replicate_loop = TRUE)
    set.seed(1)
    loop <- do.call(run_population_simulation, a)
    options(old)
    expect_equal(fast, loop, tolerance = 1e-8, info = nm)
  }
})
test_that("equilibrium_grid() equals one deterministic run per combination", {
  lens <- c(0, 254, 300)
  Us   <- c(0, 0.3, 1)
  for (sp in c("white_crappie", "walleye")) {
    base <- preset_inputs(sp, release_legal = 0.2, release_length = 300)
    vh   <- lapply(lens, function(L) preset_inputs(sp, Harvlim = L)$Vulharv_bins)
    for (extra in list(list(), list(enable_ddr = TRUE), list(Ymax = base$Amax + 60))) {
      a    <- modifyList(base, extra)
      grid <- equilibrium_grid(a, lens, vh, Us)
      one  <- do.call(rbind, lapply(seq_along(lens), function(i) do.call(rbind, lapply(Us, function(u) {
        b <- modifyList(a, list(U = u, Vulharv_bins = vh[[i]], rec_cv = 0, nsim = 1))
        cbind(min_length = lens[i], U = u,
              do.call(run_population_simulation, b)$sim_df[c("SPR", "YPR", "BB0", "MPR", "TPR", "PSD")])
      }))))
      expect_equal(grid, one, tolerance = 1e-10, ignore_attr = TRUE)
    }
  }
})