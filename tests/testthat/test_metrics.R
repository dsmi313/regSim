# Outputs added for size structure, angler catch, length-based indicators of
# the harvest, and year-to-year CVs.

# ---- metric_info -------------------------------------------------------------

test_that("metric_info lists each output once, in known groups", {
  mi <- metric_info()
  expect_false(anyDuplicated(mi$metric) > 0)
  expect_true(all(mi$group %in% c("core", "size", "indicator", "catch", "cv")))
  expect_equal(mi$metric[mi$group == "core"], c("YPR", "SPR", "BB0", "PSD", "MPR", "TPR"))
  # Each CV row names an output that is also listed
  cv <- mi[mi$group == "cv", ]
  expect_true(all(cv$cv_of %in% mi$metric))
  expect_equal(cv$metric, paste0("CV_", cv$cv_of))
})

# ---- make_vulnerability_curves -------------------------------------------------

test_that("preferred and RSD lengths are cutoffs, and NULL unless given", {
  b  <- c(195, 205, 215)
  vc <- make_vulnerability_curves(b, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27,
                                  preferred_size = 200, rsd_size = 210)
  expect_equal(vc$preferred_bins, c(0, 1, 1))
  expect_equal(vc$rsd_bins, c(0, 0, 1))
  vc0 <- make_vulnerability_curves(b, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27)
  expect_null(vc0$preferred_bins)
  expect_null(vc0$rsd_bins)
})

test_that("length_ref holds maturity length, L-infinity and Lopt", {
  b  <- seq(5, 395, 10)
  vc <- make_vulnerability_curves(b, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27,
                                  linf = 353, vbk = 0.374)
  # M = K, so Lopt = 353 * 3 / 4
  expect_equal(vc$length_ref, list(Lmat = 180, Linf = 353, Lopt = 264.75))
  expect_null(make_vulnerability_curves(b, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27,
                                        linf = 353)$length_ref)
})

# ---- Length-based indicators of the harvest -----------------------------------

test_that("harvest indicators match hand calculations", {
  # Every harvested fish in the 20-30 mm bin; Lmat 15, Lopt 25, Linf 30
  ind <- harvest_indicators_one(c(0, 0, 100), mids = c(5, 15, 25),
                                edges = c(0, 10, 20, 30),
                                ref = list(Lmat = 15, Linf = 30, Lopt = 25))
  expect_equal(unname(ind["Pmat"]),  1)
  expect_equal(unname(ind["Popt"]),  0.5)    # 22.5-27.5 is half the bin
  expect_equal(unname(ind["Pmega"]), 0.25)   # above 27.5
  expect_equal(unname(ind["Pobj"]),  1.75)
  # Lc: half the modal frequency, interpolated between midpoints 15 and 25
  expect_equal(unname(ind["Lc_Lmat"]),    20 / 15)
  expect_equal(unname(ind["L25_Lmat"]),   22.5 / 15)
  expect_equal(unname(ind["Lmax5_Linf"]), 29.75 / 30)  # top 5%: 29.5-30 mm
  expect_equal(unname(ind["Lmean_Lopt"]), 25 / 25)
  expect_equal(unname(ind["Lmean_LFM"]),  25 / (0.75 * 20 + 0.25 * 30))
})

test_that("harvest indicators are NA with no harvest or no reference lengths", {
  ref <- list(Lmat = 15, Linf = 30, Lopt = 25)
  expect_true(all(is.na(harvest_indicators_one(c(0, 0, 0), c(5, 15, 25), c(0, 10, 20, 30), ref))))
  expect_true(all(is.na(harvest_indicators_one(c(0, 0, 9), c(5, 15, 25), c(0, 10, 20, 30), NULL))))
})

# ---- Hand-calculated run ---------------------------------------------------------

# Three bins; fish are in bin 1 at age 1, bin 2 at age 2 and bin 3 at age 3,
# with natural survival 0.5. Fish in bins 2 and 3 are caught at U = 0.5; only
# bin 3 may be kept, and released fish die at D = 0.2. Survival is 0.5 in bin
# 1, 0.5 * (1 - 0.5 * 0.2) = 0.45 in bin 2, so each recruit gives 1, 0.5 and
# 0.225 fish in bins 1 to 3 at the start of each year (1000, 500, 225 fish).
make_fished_inputs <- function() {
  list(
    bin_midpoints = c(5, 15, 25), length_bins = c(0, 10, 20, 30),
    Growth_matrix = matrix(c(0, 0, 0, 1, 0, 0, 0, 1, 1), 3, 3),
    recruit_dist = c(1, 0, 0),
    Vulcap_bins = c(0, 1, 1), Vulharv_bins = c(0, 0, 1),
    trophyvul_bins = c(0, 0, 1), trophy_bins = c(0, 0, 0.5),
    quality_bins = c(0, 1, 1), preferred_bins = c(0, 0.5, 1),
    rsd_bins = c(0, 1, 1), stockvul_bins = c(1, 1, 1),
    length_ref = list(Lmat = 15, Linf = 30, Lopt = 25),
    Fec_bins = c(0, 1, 1), Wt_bins = c(0, 0, 1), S_bins = c(0.5, 0.5, 0.5),
    Amax = 3L, Ymax = 100L, Ro = 1000, rec_cv = 0, U = 0.5, DisMort = 0.2, nsim = 1
  )
}

test_that("new outputs match hand calculations on the vectorized and full paths", {
  inp <- make_fished_inputs()
  for (full in c(FALSE, TRUE)) {
    df <- do.call(run_population_simulation, c(inp, collect_full_output = full))$sim_df
    stk <- 1725
    expect_equal(df$PSD,  725 / stk)
    expect_equal(df$PSDP, 475 / stk)
    expect_equal(df$PSDM, 225 / stk)
    expect_equal(df$PSDT, 112.5 / stk)
    expect_equal(df$RSDX, 725 / stk)
    expect_equal(df$PSD_SQ, 1000 / stk)
    expect_equal(df$PSD_QP, 250 / stk)
    expect_equal(df$PSD_PM, 250 / stk)
    expect_equal(df$PSD_MT, 112.5 / stk)
    expect_equal(df$PSD_SQ + df$PSD_QP + df$PSD_PM + df$PSD_MT + df$PSDT, 1)
    expect_equal(df$PPR, 47.5)
    # 112.5 harvested, 362.5 caught (250 released), 50 dead discards per 1000
    # Per unfished recruit: with density-dependent recruitment the fished
    # stock produces fewer recruits, so the counts scale by Recruit / Ro
    expect_equal(df$HPR, 11.25 * df$Recruit / df$Ro)
    expect_equal(df$CPR, 36.25 * df$Recruit / df$Ro)
    expect_equal(df$DPR, 5)
    expect_equal(df$MCPR, 11.25)
    expect_equal(df$TCPR, 5.625)
    # Harvest is all in bin 3: the same values as the hand-calculated
    # indicators above
    expect_equal(df$Popt, 0.5)
    expect_equal(df$Pobj, 1.75)
    expect_equal(df$Lmean_LFM, 25 / 22.5)
    # Nothing varies from year to year without recruitment variation
    expect_true(all(unlist(df[grep("^CV_", names(df))]) == 0))
  }
})

test_that("outputs that need a missing input are NA on every path", {
  inp <- make_fished_inputs()
  inp[c("quality_bins", "preferred_bins", "rsd_bins", "trophy_bins", "length_ref")] <- NULL
  na_cols <- c("PSD", "PSDP", "PSDT", "RSDX", "PSD_SQ", "PSD_QP", "PSD_PM", "PSD_MT",
               "PPR", "TCPR", "Pmat", "Popt", "Pmega", "Pobj", "Lc_Lmat", "L25_Lmat",
               "Lmax5_Linf", "Lmean_Lopt", "Lmean_LFM",
               "CV_PSD", "CV_PSDP", "CV_PSDT", "CV_RSDX", "CV_QPR", "CV_PPR", "CV_TPR")
  for (args in list(list(collect_full_output = FALSE), list(collect_full_output = TRUE),
                    list(collect_full_output = FALSE, enable_ddr = TRUE))) {
    df <- do.call(run_population_simulation, c(inp, args))$sim_df
    expect_true(all(is.na(unlist(df[na_cols]))))
    # Per unfished recruit: with density-dependent recruitment the fished
    # stock produces fewer recruits, so the counts scale by Recruit / Ro
    expect_equal(df$HPR, 11.25 * df$Recruit / df$Ro)
    expect_equal(df$CPR, 36.25 * df$Recruit / df$Ro)
  }
})

# ---- The three code paths agree -----------------------------------------------

make_all_inputs <- function(nsim) {
  bins <- make_length_bins(353)
  gm   <- make_growth_matrix(353, 0.374, 0.197, bins$bin_midpoints, bins$length_bins, 0.15, Amax = 8L)
  vc   <- make_vulnerability_curves(
    bins$bin_midpoints, 204, 254, 180, 300, 2.40991e-6, 3.38, 0.374, 1.27,
    stock_size = 130, quality_size = 200, preferred_size = 250, trophy_size = 380,
    rsd_size = 254, linf = 353, vbk = 0.374, cap_spread = 0.10)
  list(bin_midpoints = bins$bin_midpoints, length_bins = bins$length_bins,
       Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist,
       Vulcap_bins = vc$Vulcap_bins, Vulharv_bins = vc$Vulharv_bins,
       trophyvul_bins = vc$trophyvul_bins, Fec_bins = vc$Fec_bins,
       Wt_bins = vc$Wt_bins, S_bins = vc$S_bins,
       stockvul_bins = vc$stockvul_bins, trophy_bins = vc$trophy_bins,
       quality_bins = vc$quality_bins, preferred_bins = vc$preferred_bins,
       rsd_bins = vc$rsd_bins, length_ref = vc$length_ref,
       Amax = 8L, Ymax = 128L, Ro = 1000, rec_cv = 0.8, U = 0.5, DisMort = 0.09,
       nsim = nsim)
}

test_that("vectorized and full paths agree on every output", {
  inp <- make_all_inputs(30)
  set.seed(51)
  fast <- do.call(run_population_simulation, c(inp, collect_full_output = FALSE))$sim_df
  set.seed(51)
  full <- do.call(run_population_simulation, c(inp, collect_full_output = TRUE))$sim_df
  expect_equal(fast, full, tolerance = 1e-8)
  # A 254-mm minimum harvests only mature fish longer than 0.9 Lopt (238 mm),
  # so Pobj is about 2 (Cope and Punt 2009)
  expect_true(all(fast$CV_YPR > 0))
  expect_equal(fast$Pmat, rep(1, 30), tolerance = 1e-6)
  expect_equal(fast$Pobj, rep(2, 30), tolerance = 1e-3)
})

test_that("year-by-year loop and full paths agree on every output", {
  inp <- make_all_inputs(10)
  set.seed(52)
  loop <- do.call(run_population_simulation,
                  c(inp, collect_full_output = FALSE, enable_ddr = TRUE))$sim_df
  set.seed(52)
  full <- do.call(run_population_simulation,
                  c(inp, collect_full_output = TRUE, enable_ddr = TRUE))$sim_df
  expect_equal(loop, full, tolerance = 1e-8)
})

# ---- Yield curve and uncertainty carry them through ------------------------------

test_that("run_yield_curve and the uncertainty summaries include the new outputs", {
  inp <- make_all_inputs(5)
  inp$U <- NULL
  set.seed(53)
  yc <- do.call(run_yield_curve, c(inp[setdiff(names(inp), "nsim")],
                                   list(nsim = 5, U_values = c(0, 0.5))))
  expect_true(all(paste0(metric_info()$metric, "_mean") %in% names(yc)))
  # No harvest at U = 0: the harvest indicators have no value
  expect_equal(yc$Popt_n, c(0, 5))
  expect_true(yc$CPR_mean[2] > yc$HPR_mean[2])

  set.seed(54)
  un <- do.call(run_uncertainty_simulation, c(
    list(nat_mort = 0.374, U = 0.5, DisMort = 0.09, cv = 0.1, nsim = 4, nsim_inner = 2L,
         M_bins = make_vulnerability_curves(inp$bin_midpoints, 204, 254, 180, 300, 2.40991e-6,
                                            3.38, 0.374, 1.27)$M_bins),
    inp[setdiff(names(inp), c("nsim", "S_bins", "DisMort"))]))
  expect_true(all(metric_info()$metric %in% names(un)))
  summ <- summarize_uncertainty_results(un)
  expect_true(all(c("PSDP", "Popt", "CPR", "CV_YPR") %in% summ$metric))
  expect_equal(tail(summ$metric, 1), "MeanLengthHarvested")
})
