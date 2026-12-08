# preset_inputs(), per_recruit_profile(), length_reach(), length_limit_grid(),
# transition_years(), and the rFAMS and FSA helpers.

test_that("preset_inputs() runs and matches a hand-built run", {
  a <- preset_inputs("walleye", Harvlim = 457, U = 0.3, DisMort = 0.1)
  o <- do.call(run_population_simulation, a)$sim_df
  expect_equal(nrow(o), 1)
  expect_true(o$SPR > 0 && o$SPR < 1)
  expect_equal(attr(a, "parts")$sp$amax, a$Amax)
})

test_that("per-recruit profile sums to the deterministic simulation", {
  a <- preset_inputs("white_crappie", Harvlim = 254, U = 0.4, DisMort = 0.09)
  o <- do.call(run_population_simulation, a)$sim_df
  p <- per_recruit_profile(a)
  expect_equal(sum(p$by_age$yield), o$YPR, tolerance = 1e-10)
  expect_equal(sum(p$by_length$yield), o$YPR, tolerance = 1e-10)
  expect_equal(100 * sum(p$by_age$harvest), o$HPR, tolerance = 1e-10)
  expect_equal(100 * sum(p$by_age$dead_discards), o$DPR, tolerance = 1e-10)
  expect_equal(p$by_age$N[1], 1)
  # Released legal fish leave yield and add dead discards
  a$release_legal <- 0.5
  p2 <- per_recruit_profile(a)
  o2 <- do.call(run_population_simulation, a)$sim_df
  expect_equal(sum(p2$by_age$yield), o2$YPR, tolerance = 1e-10)
  expect_gt(sum(p2$by_age$dead_discards), sum(p$by_age$dead_discards))
  # Releasing only fish at or above memorable length, the same way
  a$release_length <- 300
  o3 <- do.call(run_population_simulation, a)$sim_df
  expect_equal(sum(per_recruit_profile(a)$by_age$yield), o3$YPR, tolerance = 1e-10)
})

test_that("length_reach() counts each fish once and falls with fishing", {
  a0 <- preset_inputs("walleye", Harvlim = 0, U = 0)
  r0 <- length_reach(a0, c(0, 300, 457, 630))
  expect_equal(r0$n_reach[1], 1)
  expect_true(all(diff(r0$n_reach) < 0))
  a1 <- a0; a1$U <- 0.5
  r1 <- length_reach(a1, c(0, 300, 457, 630))
  expect_true(all(r1$n_reach[-1] < r0$n_reach[-1]))
  # No fish reach twice L-infinity
  expect_lt(length_reach(a0, 2 * 694)$n_reach, 1e-6)
})

test_that("length_limit_grid() covers the grid and SPR falls with U", {
  g <- length_limit_grid("white_crappie", min_lengths = c(0, 254), U_values = c(0, 0.3, 0.6),
                         DisMort = 0.09)
  expect_equal(nrow(g), 6)
  expect_true(all(c("min_length", "U", "SPR", "YPR", "BB0", "P_SPR_below") %in% names(g)))
  for (m in c(0, 254)) expect_true(all(diff(g$SPR[g$min_length == m]) < 0))
  expect_true(all(g$SPR[g$min_length == 254 & g$U > 0] > g$SPR[g$min_length == 0 & g$U > 0]))
})

test_that("transition_years() finds when a series settles", {
  x <- c(rep(1, 10), 2 - 0.5 ^ (1:30))
  expect_equal(transition_years(x, from = 11, tol = 0.05), 3L)
  expect_equal(transition_years(rep(1, 20), from = 5), 0L)
})

test_that("fit_weight_length() recovers a and b", {
  set.seed(1)
  L <- runif(200, 100, 600)
  W <- 6.63e-6 * L ^ 3.1 * exp(rnorm(200, 0, 0.05))
  f <- fit_weight_length(L, W)
  expect_equal(f$wl_b, 3.1, tolerance = 0.02)
  expect_equal(log10(f$wl_a), log10(6.63e-6), tolerance = 0.02)
  expect_equal(f$LWalpha, log10(f$wl_a))
})

test_that("FSA helpers: growth fit and length categories", {
  set.seed(2)
  age <- rep(1:10, each = 30)
  mu  <- 694 * (1 - exp(-0.262 * (age + 0.33)))
  len <- rnorm(length(age), mu, 0.15 * mu)
  f <- fit_growth(age, len)
  expect_equal(f$Linf, 694, tolerance = 0.05)
  expect_equal(f$K, 0.262, tolerance = 0.15)
  expect_equal(f$growth_cv, 0.15, tolerance = 0.1)
  wae <- psd_lengths("Walleye")
  expect_equal(unname(wae), c(250, 380, 510, 630, 760))
  expect_true("Largemouth Bass" %in% psd_species())
})

test_that("rFAMS helpers: mortality conversions, M estimates and recruitment patterns", {
  m <- fams_mortality(U = c(0.2, 0.5), M = 0.4, type = 1)
  expect_equal(m$u, m$cf)
  expect_equal(m$U, m$cf)
  m2 <- fams_mortality(U = 0.5, M = 0.4, type = 2)
  expect_lt(m2$u, 0.5)
  ests <- natural_mortality_estimates(species = "walleye")
  expect_true(all(c("method", "M", "cm") %in% names(ests)))
  expect_equal(tail(ests$method, 1), "AVERAGE")
  p <- make_rec_pattern(20, "StrYC_Nth", nR = 100, nStr = 5, sizeStr = 2)
  expect_equal(mean(p), 1)
  expect_equal(p[5] / p[1], 2)
})

test_that("harvest_exposure() counts years open to harvest before a length", {
  a  <- preset_inputs("white_crappie", "moderate", Harvlim = 254, U = 0.4)
  L  <- c(300, 380)
  e  <- harvest_exposure(a, L)
  expect_equal(e$length, L)
  expect_true(all(e$years > 0))
  # Fish reaching the length with natural mortality only, as length_reach()
  a0 <- a; a0$U <- 0
  expect_equal(e$reach, length_reach(a0, L)$n_reach, tolerance = 1e-8)
  # The regulation sets the years, not the exploitation rate or voluntary release
  a2 <- a; a2$U <- 0.7; a2$release_legal <- 0.9
  expect_equal(harvest_exposure(a2, L), e)
  # No harvest below the length: next to no years open to harvest before
  # reaching it (the length bin that straddles the limit adds a trace)
  closed <- preset_inputs("white_crappie", "moderate", Harvlim = 400)
  expect_equal(harvest_exposure(closed, L)$years, c(0, 0), tolerance = 1e-3)
  # A harvest slot ending below trophy length leaves fewer years than the
  # minimum length limit at its lower bound
  slot <- preset_inputs("white_crappie", "moderate", Harvlim = 254, slot_type = "harvest",
                        slot_upper = 356)
  expect_lt(harvest_exposure(slot, 380)$years, e$years[2])
})
