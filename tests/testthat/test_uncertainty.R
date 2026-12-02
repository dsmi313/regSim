test_that("get_uncertainty_cv maps all levels correctly", {
  expect_equal(get_uncertainty_cv("Off"),    0.00)
  expect_equal(get_uncertainty_cv("Low"),    0.10)
  expect_equal(get_uncertainty_cv("Medium"), 0.20)
  expect_equal(get_uncertainty_cv("High"),   0.30)
})

test_that("get_uncertainty_cv throws an error for invalid level", {
  expect_error(get_uncertainty_cv("Bad"))
  expect_error(get_uncertainty_cv("MEDIUM"))
  expect_error(get_uncertainty_cv(""))
})

test_that("sample_mortality_parameters with cv=0 returns exact point estimates", {
  df <- sample_mortality_parameters(
    nat_mort = 0.35, U = 0.34, DisMort = 0.09, cv = 0, n = 200
  )
  expect_true(all(df$nat_mort == 0.35))
  expect_true(all(df$U        == 0.34))
  expect_true(all(df$DisMort  == 0.09))
})

test_that("sampled nat_mort values are always positive", {
  set.seed(42)
  df <- sample_mortality_parameters(
    nat_mort = 0.35, U = 0.34, DisMort = 0.09, cv = 0.30, n = 500
  )
  expect_true(all(df$nat_mort > 0))
})

test_that("sampled U values are bounded in [0, 1]", {
  set.seed(42)
  df <- sample_mortality_parameters(
    nat_mort = 0.35, U = 0.34, DisMort = 0.09, cv = 0.30, n = 500
  )
  expect_true(all(df$U >= 0))
  expect_true(all(df$U <= 1))
})

test_that("sampled DisMort values are bounded in [0, 1]", {
  set.seed(42)
  df <- sample_mortality_parameters(
    nat_mort = 0.35, U = 0.34, DisMort = 0.09, cv = 0.30, n = 500
  )
  expect_true(all(df$DisMort >= 0))
  expect_true(all(df$DisMort <= 1))
})

test_that("summarize_uncertainty_results returns required columns and row count", {
  set.seed(7)
  fake <- data.frame(
    YPR                 = runif(100, 0.01, 0.10),
    SPR                 = runif(100, 0.20, 0.80),
    PSDM                = runif(100, 0.00, 0.30),
    MeanLengthHarvested = runif(100, 200,  350)
  )
  summ <- summarize_uncertainty_results(fake)
  expect_true(all(c("metric", "median", "lower95", "upper95") %in% names(summ)))
  expect_equal(nrow(summ), 4)
  expect_true(all(summ$lower95 <= summ$median))
  expect_true(all(summ$median  <= summ$upper95))
})

test_that("summarize_uncertainty_timeseries pools draws into per-year bands", {
  set.seed(11)
  Ymax  <- 30
  ndraw <- 8
  ninner <- 5
  # One Ymax x ninner matrix per parameter draw, for each metric.
  mk <- function(scale) lapply(seq_len(ndraw), function(d)
    matrix(runif(Ymax * ninner, 0, scale), nrow = Ymax, ncol = ninner))
  ypr  <- mk(0.1); spr <- mk(1); psdm <- mk(0.3); egg <- mk(1e6)

  band <- summarize_uncertainty_timeseries(ypr, spr, psdm, egg, Ymax)

  expect_equal(nrow(band), Ymax)
  expect_true(all(c("Year",
                    "YPR_med", "YPR_lower", "YPR_upper",
                    "SPR_med", "SPR_lower", "SPR_upper",
                    "PSDM_med", "PSDM_lower", "PSDM_upper",
                    "EggProd_med", "EggProd_lower", "EggProd_upper") %in% names(band)))
  # Band must be ordered lower <= median <= upper in every year and metric.
  expect_true(all(band$YPR_lower  <= band$YPR_med  & band$YPR_med  <= band$YPR_upper))
  expect_true(all(band$SPR_lower  <= band$SPR_med  & band$SPR_med  <= band$SPR_upper))
  expect_true(all(band$PSDM_lower <= band$PSDM_med & band$PSDM_med <= band$PSDM_upper))
  expect_true(all(band$EggProd_lower <= band$EggProd_med &
                  band$EggProd_med   <= band$EggProd_upper))
  expect_false("MPR_med" %in% names(band))

  band_mpr <- summarize_uncertainty_timeseries(ypr, spr, psdm, egg, Ymax,
                                               mpr_list = mk(20))
  expect_true(all(c("MPR_med", "MPR_lower", "MPR_upper") %in% names(band_mpr)))
  expect_true(all(band_mpr$MPR_lower <= band_mpr$MPR_med &
                  band_mpr$MPR_med   <= band_mpr$MPR_upper))
  expect_false("TPR_med" %in% names(band_mpr))

  band_tpr <- summarize_uncertainty_timeseries(ypr, spr, psdm, egg, Ymax,
                                               tpr_list = mk(2))
  expect_true(all(c("TPR_med", "TPR_lower", "TPR_upper") %in% names(band_tpr)))
  expect_true(all(band_tpr$TPR_lower <= band_tpr$TPR_med &
                  band_tpr$TPR_med   <= band_tpr$TPR_upper))

  band_psd <- summarize_uncertainty_timeseries(ypr, spr, psdm, egg, Ymax,
                                               psd_list = mk(0.6))
  expect_true(all(c("PSD_med", "PSD_lower", "PSD_upper") %in% names(band_psd)))
  expect_true(all(band_psd$PSD_lower <= band_psd$PSD_med &
                  band_psd$PSD_med   <= band_psd$PSD_upper))
  expect_false("PSD_med" %in% names(band_tpr))

  band_qpr <- summarize_uncertainty_timeseries(ypr, spr, psdm, egg, Ymax,
                                               qpr_list = mk(30))
  expect_true(all(c("QPR_med", "QPR_lower", "QPR_upper") %in% names(band_qpr)))
  expect_true(all(band_qpr$QPR_lower <= band_qpr$QPR_med &
                  band_qpr$QPR_med   <= band_qpr$QPR_upper))
})

test_that("summarize_uncertainty_results includes MPR when present", {
  set.seed(8)
  fake <- data.frame(
    YPR                 = runif(100, 0.01, 0.10),
    SPR                 = runif(100, 0.20, 0.80),
    PSDM                = runif(100, 0.00, 0.30),
    MPR                 = runif(100, 1, 20),
    MeanLengthHarvested = runif(100, 200,  350)
  )
  summ <- summarize_uncertainty_results(fake)
  expect_equal(summ$metric, c("YPR", "SPR", "PSDM", "MPR", "MeanLengthHarvested"))
  # TPR is reported when present and left out when it is all NA
  fake$TPR <- runif(100, 0.1, 2)
  expect_equal(summarize_uncertainty_results(fake)$metric,
               c("YPR", "SPR", "PSDM", "MPR", "TPR", "MeanLengthHarvested"))
  fake$TPR <- NA_real_
  expect_equal(summarize_uncertainty_results(fake)$metric,
               c("YPR", "SPR", "PSDM", "MPR", "MeanLengthHarvested"))
  # PSD the same way
  fake$PSD <- runif(100, 0.2, 0.6)
  expect_equal(summarize_uncertainty_results(fake)$metric,
               c("YPR", "SPR", "PSD", "PSDM", "MPR", "MeanLengthHarvested"))
  fake$PSD <- NA_real_
  expect_equal(summarize_uncertainty_results(fake)$metric,
               c("YPR", "SPR", "PSDM", "MPR", "MeanLengthHarvested"))
  # QPR the same way
  fake$QPR <- runif(100, 20, 40)
  expect_equal(summarize_uncertainty_results(fake)$metric,
               c("YPR", "SPR", "PSDM", "QPR", "MPR", "MeanLengthHarvested"))
})
