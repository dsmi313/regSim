#' Look up biological parameter presets for a species
#'
#' Returns the default biological and life-history parameters used to populate
#' the model inputs when a species is selected.
#'
#' @param species Species key, one of \code{"white_crappie"},
#'   \code{"black_crappie"}, \code{"walleye"}, \code{"lmb_north"},
#'   \code{"lmb_south"}, \code{"smb"},
#'   \code{"channel_catfish"}, or \code{"blue_catfish"}.
#'
#' Stock, quality, preferred, memorable and trophy lengths (\code{stock_size},
#' \code{quality_size}, \code{preferred_size}, \code{memorable_size},
#' \code{trophy_size}) are the Gabelhouse (1984a) metric lengths.
#'
#' Dome-shaped capture defaults (\code{dome_on}, \code{dome_start},
#' \code{dome_half}) are on for crappie (Miranda and Dorr 2000) and Walleye
#' (Serns and Kempinger 1981), which have size-specific angler return data. For
#' other species the dome is off; its placeholder lengths start the decline at
#' memorable length and reach 50\% at L-infinity (channel catfish, whose
#' memorable length exceeds L-infinity, use 1.2 times memorable length).
#'
#' @return A named list of preset values (weight-length coefficients, growth
#'   parameters, mortality, fecundity exponent, etc.) plus a human-readable
#'   \code{label}, or \code{NULL} for an unknown species (e.g. \code{"custom"}).
#' @export
get_species_preset <- function(species) {
  presets <- list(
    white_crappie = list(
      wl_a = 2.40991e-6, wl_b = 3.38, mat_size = 180, memorable_size = 300, stock_size = 130, quality_size = 200, preferred_size = 250, trophy_size = 380,
      # nat_mort = vbk (M = K) for crappie
      linf = 353, vbk = 0.374, t0 = 0.197, nat_mort = 0.374,
      rec_cv = 0.8, amax = 8, ymax = 128, capsize = 204,
      fec_exp = 1.27,
      # Dome-shaped capture from Miranda and Dorr (2000, NAJFM 20:706-710,
      # Table 2 logistic fits): relative return rate is 99% of peak at about
      # 298 (white) and 307 mm (black) and 50% at 347 and 369 mm.
      dome_on = TRUE, dome_start = 300, dome_half = 360,
      label = "Loaded White Crappie parameters (Smith et al. 2025)"
    ),
    black_crappie = list(
      wl_a = 1.10e-5, wl_b = 3.07, mat_size = 180, memorable_size = 300, stock_size = 130, quality_size = 200, preferred_size = 250, trophy_size = 380,
      # nat_mort = vbk (M = K) for crappie
      linf = 381, vbk = 0.19, t0 = 0.34, nat_mort = 0.19,
      rec_cv = 0.8, amax = 8, ymax = 128, capsize = 204,
      fec_exp = 1.27,
      # Dome-shaped capture from Miranda and Dorr (2000, NAJFM 20:706-710,
      # Table 2 logistic fits): relative return rate is 99% of peak at about
      # 298 (white) and 307 mm (black) and 50% at 347 and 369 mm.
      dome_on = TRUE, dome_start = 300, dome_half = 360,
      label = "Loaded Black Crappie parameters (FishBase median)"
    ),
    walleye = list(
      wl_a = 6.63e-6, wl_b = 3.10, mat_size = 356, memorable_size = 630, stock_size = 250, quality_size = 380, preferred_size = 510, trophy_size = 760,
      harvlim = 356,
      # nat_mort = vbk * 1.5 per Jensen (1996, CJFAS 53:820-822)
      linf = 683, vbk = 0.31, t0 = -0.52, nat_mort = 0.31 * 1.5,
      rec_cv = 1.1, amax = 15, ymax = 135, capsize = 300,
      fec_exp = 1.18,
      # Dome-shaped capture from Serns and Kempinger (1981, TAFS 110:216-220,
      # Table 3): exploitation peaked at 381-431 mm and fell to 81% of peak at
      # 432-507 mm and 65% at 508+ mm. The decline starts at the top of the
      # peak bin; the 50% length is extrapolated beyond the data.
      dome_on = TRUE, dome_start = 430, dome_half = 600,
      label = "Loaded Walleye parameters (FishBase median)"
    ),
    lmb_north = list(
      wl_a = 8.16e-6, wl_b = 3.10, mat_size = 203, memorable_size = 510, stock_size = 200, quality_size = 300, preferred_size = 380, trophy_size = 630,
      harvlim = 305,
      # Fixed M from Beamesderfer and North (1995, NAJFM 15:688-704, Table 2
      # mean; median 0.42), NOT the Jensen M = 1.5 K default. B&N found no
      # significant growth-mortality correlation for largemouth bass (N = 698)
      # and showed growth-based M regressions run 23-35% low for this species,
      # so Jensen's coefficient does not apply. Idaho catch-curve data (Frawley,
      # IDFG) imply M/K ratios of 4.3-7.2, far outside Jensen's range. M and K
      # remain independent, user-overridable inputs.
      # Growth = moderate preset in growth_presets.R (median of the northern pool)
      linf = 591, vbk = 0.185, t0 = 0.05, nat_mort = 0.46,
      rec_cv = 0.5, amax = 12, ymax = 132, capsize = 200,
      fec_exp = 1.18,
      # No dome: capture and fishing mortality rates from tag returns did not
      # differ between 350-500-mm and longer bass (Kerns et al. 2015), and
      # the largest bass can be exploited more (Allen et al. 2008, citing
      # Henry 2003). Placeholder if turned on: memorable length to L-infinity.
      dome_on = FALSE, dome_start = 510, dome_half = 591,
      label = "Loaded Largemouth Bass (North) parameters (northern growth pool median)"
    ),
    lmb_south = list(
      wl_a = 8.16e-6, wl_b = 3.10, mat_size = 203, memorable_size = 510, stock_size = 200, quality_size = 300, preferred_size = 380, trophy_size = 630,
      harvlim = 305,
      # Fixed M from Beamesderfer and North (1995, NAJFM 15:688-704, Table 2
      # mean; median 0.42), NOT the Jensen M = 1.5 K default. B&N found no
      # significant growth-mortality correlation for largemouth bass (N = 698)
      # and showed growth-based M regressions run 23-35% low for this species,
      # so Jensen's coefficient does not apply. Idaho catch-curve data (Frawley,
      # IDFG) imply M/K ratios of 4.3-7.2, far outside Jensen's range. M and K
      # remain independent, user-overridable inputs.
      # Growth = moderate preset in growth_presets.R (median of the southern pool)
      linf = 619, vbk = 0.254, t0 = -0.33, nat_mort = 0.46,
      rec_cv = 0.5, amax = 12, ymax = 132, capsize = 200,
      fec_exp = 1.18,
      # No dome: capture and fishing mortality rates from tag returns did not
      # differ between 350-500-mm and longer bass (Kerns et al. 2015), and
      # the largest bass can be exploited more (Allen et al. 2008, citing
      # Henry 2003). Placeholder if turned on: memorable length to L-infinity.
      dome_on = FALSE, dome_start = 510, dome_half = 619,
      label = "Loaded Largemouth Bass (South) parameters (southern growth pool median)"
    ),
    smb = list(
      wl_a = 1.09e-5, wl_b = 3.08, mat_size = 254, memorable_size = 430, stock_size = 180, quality_size = 280, preferred_size = 350, trophy_size = 510,
      harvlim = 305,
      # Fixed M from Beamesderfer and North (1995, NAJFM 15:688-704, Table 2
      # mean; median 0.39), NOT the Jensen M = 1.5 K default. B&N found no
      # significant growth-mortality correlation for smallmouth bass (N = 409)
      # and showed growth-based M regressions run 23-35% low for this species,
      # so Jensen's coefficient does not apply. Idaho catch-curve data (Frawley,
      # IDFG) imply M/K ratios of 4.3-7.2, far outside Jensen's range. M and K
      # remain independent, user-overridable inputs.
      linf = 525, vbk = 0.17, t0 = -0.33, nat_mort = 0.43,
      rec_cv = 0.7, amax = 12, ymax = 132, capsize = 200,
      fec_exp = 1.18,
      # Dome off; placeholder if turned on: memorable length to L-infinity.
      dome_on = FALSE, dome_start = 430, dome_half = 525,
      label = "Loaded Smallmouth Bass parameters (FishBase median)"
    ),
    channel_catfish = list(
      wl_a = 1.66e-6, wl_b = 3.30, mat_size = 356, memorable_size = 710, stock_size = 280, quality_size = 410, preferred_size = 610, trophy_size = 910,
      harvlim = 305,
      # nat_mort = vbk * 1.5 per Jensen (1996, CJFAS 53:820-822)
      linf = 592, vbk = 0.17, t0 = -0.62, nat_mort = 0.17 * 1.5,
      rec_cv = 0.4, amax = 24, ymax = 144, capsize = 300,
      fec_exp = 1.18,
      # Dome off; placeholder if turned on. Memorable length exceeds
      # L-infinity, so 50% is set at 1.2 times memorable length.
      dome_on = FALSE, dome_start = 710, dome_half = 852,
      label = "Loaded Channel Catfish parameters (FishBase median)"
    ),
    blue_catfish = list(
      wl_a = 7.74e-7, wl_b = 3.41, mat_size = 350, memorable_size = 890, stock_size = 300, quality_size = 510, preferred_size = 760, trophy_size = 1140,
      harvlim = 305,
      # nat_mort = vbk * 1.5 per Jensen (1996, CJFAS 53:820-822)
      linf = 1300, vbk = 0.079, t0 = -1.3, nat_mort = 0.079 * 1.5,
      rec_cv = 0.5, amax = 30, ymax = 150, capsize = 300,
      fec_exp = 1.18,
      # Dome off; placeholder if turned on: memorable length to L-infinity.
      dome_on = FALSE, dome_start = 890, dome_half = 1300,
      label = "Loaded Blue Catfish parameters (FishBase median)"
    )
  )
  presets[[species]]
}
