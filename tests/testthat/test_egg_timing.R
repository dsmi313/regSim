test_that("a fished year's eggs come from the fish that survive fishing", {
  # Fish spawn after the year's harvest and dead discards and before natural
  # deaths, so SPR is per-recruit eggs of the fishing survivors over unfished
  # per-recruit eggs
  U <- 0.5; D <- 0.3; rel <- 0.4
  a <- preset_inputs("white_crappie", "moderate", Harvlim = 254, U = U, DisMort = D,
                     release_legal = rel, Ro = 1000)
  sim <- do.call(run_population_simulation, a)$sim_df
  vh     <- a$Vulharv_bins * (1 - rel)
  fished <- vh * U + (a$Vulcap_bins - vh) * U * D
  N  <- per_recruit_profile(a)$by_length$N
  N0 <- per_recruit_profile(modifyList(a, list(U = 0)))$by_length$N
  expect_equal(sim$SPR, sum(N * (1 - fished) * a$Fec_bins) / sum(N0 * a$Fec_bins),
               tolerance = 1e-8)
  # The year-by-year path agrees with the vectorized one
  full <- do.call(run_population_simulation, modifyList(a, list(collect_full_output = TRUE)))
  expect_equal(full$sim_df$SPR, sim$SPR, tolerance = 1e-10)
  # Without fishing every fish spawns
  expect_equal(do.call(run_population_simulation, modifyList(a, list(U = 0)))$sim_df$SPR, 1,
               tolerance = 1e-10)
})

test_that("after a regulation change, eggs follow the new regulation", {
  # Closing the fishery in the first fished year: the population returns to
  # unfished and so do its eggs, which needs the egg count to use the new
  # regulation's fishing survival
  a <- preset_inputs("white_crappie", "moderate", Harvlim = 254, U = 0.5, DisMort = 0.3,
                     release_legal = 0.4, Ro = 1000)
  ch <- do.call(run_population_simulation,
                c(a[setdiff(names(a), "collect_full_output")],
                  list(collect_full_output = TRUE, change_year = 1, regulation2 = list(U = 0))))
  expect_equal(ch$sim_df$SPR, 1, tolerance = 1e-8)
})
