# Synthetic sim_out fixture with known values so summary math can be checked
make_fake_sim_out <- function(Ymax = 5, nsim = 4, L_bins = 3, Amax = 2) {
  list(
    all_YPR          = matrix(seq_len(Ymax * nsim), Ymax, nsim),
    all_SPR          = matrix(seq_len(Ymax * nsim) / 100, Ymax, nsim),
    all_PSDM         = matrix(seq_len(Ymax * nsim) / (Ymax * nsim), Ymax, nsim),
    all_EggProd      = matrix(seq_len(Ymax * nsim) * 10, Ymax, nsim),
    all_Abundance    = matrix(seq_len(L_bins * nsim), L_bins, nsim),
    all_AgeAbundance = matrix(seq_len(Amax * nsim), Amax, nsim),
    burnin_years     = 3
  )
}

fake_vc <- function(L_bins = 3) {
  list(
    Wt_bins        = seq_len(L_bins) * 0.1,
    Vulcap_bins    = rep(0.5, L_bins),
    Vulharv_bins   = rep(0.4, L_bins),
    trophyvul_bins = rep(0.1, L_bins)
  )
}

# ---- summarize_timeseries ----------------------------------------------------

test_that("summarize_timeseries returns one row per year with expected columns", {
  s  <- make_fake_sim_out(Ymax = 5, nsim = 4)
  ts <- summarize_timeseries(s, Ymax = 5)
  expect_equal(nrow(ts), 5)
  expect_true(all(c("YPR_mean", "YPR_lower", "YPR_upper",
                    "SPR_mean", "SPR_lower", "PSDM_upper", "EggProd_lower",
                    "burnin_years") %in% names(ts)))
})

test_that("summarize_timeseries means match rowMeans of the input", {
  s  <- make_fake_sim_out(Ymax = 5, nsim = 4)
  ts <- summarize_timeseries(s, Ymax = 5)
  expect_equal(ts$YPR_mean, rowMeans(s$all_YPR))
  expect_equal(ts$EggProd_mean, rowMeans(s$all_EggProd))
})

test_that("summarize_timeseries adds MPR columns when all_MPR is present", {
  s  <- make_fake_sim_out(Ymax = 5, nsim = 4)
  expect_false("MPR_mean" %in% names(summarize_timeseries(s, Ymax = 5)))
  s$all_MPR <- matrix(seq_len(20) / 2, 5, 4)
  ts <- summarize_timeseries(s, Ymax = 5)
  expect_equal(ts$MPR_mean, rowMeans(s$all_MPR))
  expect_true(all(ts$MPR_lower >= 0))
  expect_true(all(ts$MPR_lower <= ts$MPR_mean & ts$MPR_mean <= ts$MPR_upper))
})

test_that("summarize_timeseries adds PSD columns when all_PSD is present", {
  s  <- make_fake_sim_out(Ymax = 5, nsim = 4)
  expect_false("PSD_mean" %in% names(summarize_timeseries(s, Ymax = 5)))
  s$all_PSD <- matrix(seq_len(20) / 25, 5, 4)
  ts <- summarize_timeseries(s, Ymax = 5)
  expect_equal(ts$PSD_mean, rowMeans(s$all_PSD))
  # A proportion: the band stays within 0 and 1
  expect_true(all(ts$PSD_lower >= 0 & ts$PSD_upper <= 1))
  expect_true(all(ts$PSD_lower <= ts$PSD_mean & ts$PSD_mean <= ts$PSD_upper))
})

test_that("summarize_timeseries adds QPR columns when all_QPR is present", {
  s  <- make_fake_sim_out(Ymax = 5, nsim = 4)
  expect_false("QPR_mean" %in% names(summarize_timeseries(s, Ymax = 5)))
  s$all_QPR <- matrix(seq_len(20), 5, 4)
  ts <- summarize_timeseries(s, Ymax = 5)
  expect_equal(ts$QPR_mean, rowMeans(s$all_QPR))
  expect_true(all(ts$QPR_lower >= 0))
  expect_true(all(ts$QPR_lower <= ts$QPR_mean & ts$QPR_mean <= ts$QPR_upper))
})

test_that("summarize_timeseries adds TPR columns when all_TPR is present", {
  s  <- make_fake_sim_out(Ymax = 5, nsim = 4)
  expect_false("TPR_mean" %in% names(summarize_timeseries(s, Ymax = 5)))
  s$all_TPR <- matrix(seq_len(20) / 10, 5, 4)
  ts <- summarize_timeseries(s, Ymax = 5)
  expect_equal(ts$TPR_mean, rowMeans(s$all_TPR))
  expect_true(all(ts$TPR_lower >= 0))
  expect_true(all(ts$TPR_lower <= ts$TPR_mean & ts$TPR_mean <= ts$TPR_upper))
})

test_that("summarize_timeseries lower bounds are clamped at 0 and PSDM_upper at 1", {
  s  <- make_fake_sim_out()
  ts <- summarize_timeseries(s, Ymax = 5)
  expect_true(all(ts$YPR_lower  >= 0))
  expect_true(all(ts$SPR_lower  >= 0))
  expect_true(all(ts$PSDM_lower >= 0))
  expect_true(all(ts$PSDM_upper <= 1))
})

test_that("summarize_timeseries carries burnin_years through", {
  s  <- make_fake_sim_out()
  ts <- summarize_timeseries(s, Ymax = 5)
  expect_true(all(ts$burnin_years == s$burnin_years))
})

# ---- summarize_length_data ---------------------------------------------------

test_that("summarize_length_data binds selectivity curves and abundance stats", {
  s  <- make_fake_sim_out(L_bins = 3, nsim = 4)
  vc <- fake_vc(3)
  ld <- summarize_length_data(s, bin_midpoints = c(50, 150, 250), vc = vc)
  expect_equal(nrow(ld), 3)
  expect_equal(ld$Length, c(50, 150, 250))
  expect_equal(ld$VulHarvest, vc$Vulharv_bins)
  expect_equal(ld$Abundance_mean, rowMeans(s$all_Abundance))
  expect_true(all(ld$Abundance_lower >= 0))
  expect_false("VulQuality" %in% names(ld))
  vc$quality_bins <- c(0, 0.5, 1)
  expect_equal(summarize_length_data(s, c(50, 150, 250), vc)$VulQuality, c(0, 0.5, 1))
})

# ---- summarize_age_data ------------------------------------------------------

test_that("summarize_age_data returns one row per age with clamped lower bound", {
  s  <- make_fake_sim_out(Amax = 2, nsim = 4)
  ad <- summarize_age_data(s, Amax = 2)
  expect_equal(nrow(ad), 2)
  expect_equal(ad$Age, 1:2)
  expect_equal(ad$Abundance_mean, rowMeans(s$all_AgeAbundance))
  expect_true(all(ad$Abundance_lower >= 0))
})

test_that("population structure intervals use empirical percentiles", {
  s <- make_fake_sim_out(L_bins = 1, Amax = 1, nsim = 4)
  s$all_Abundance <- matrix(c(0, 1, 2, 100), nrow = 1)
  s$all_AgeAbundance <- matrix(c(0, 1, 2, 100), nrow = 1)
  ld <- summarize_length_data(s, bin_midpoints = 50, vc = fake_vc(1))
  ad <- summarize_age_data(s, Amax = 1)
  for (result in list(ld, ad)) {
    expect_equal(result$Abundance_mean, 25.75)
    expect_equal(result$Abundance_lower, 0.075)
    expect_equal(result$Abundance_upper, 92.65)
  }
})
