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
#' \code{trophy_size}) come from FSA's PSDlit table through
#' \code{\link{psd_lengths}} (\code{FSA::psdVal()}); for every preset species
#' PSDlit gives the Gabelhouse (1984) metric lengths.
#'
#' \code{release_legal} is the default share of legal fish caught that anglers
#' release voluntarily (0.10 crappie and Walleye, 0.25 Channel Catfish, 0.05
#' Blue Catfish, 0.55 black bass); with it, \code{U} is the share of
#' fully vulnerable fish caught and effective exploitation is about
#' \code{U * (1 - release_legal)}. \code{exploitation} is the default capture
#' rate U0 (the low scenario of the case-study scripts for crappie and Walleye,
#' and the Walleye scenario for catfish; 0.22 for black bass, after the 23\%
#' annual capture rate of Kerns et al. 2015) and \code{dismort} the default
#' discard mortality.
#'
#' Dome-shaped capture defaults (\code{dome_on}, \code{dome_start},
#' \code{dome_half}) are on for crappie (Miranda and Dorr 2000) and Walleye
#' (Serns and Kempinger 1981), which have size-specific angler return data. For
#' other species the dome is off; its placeholder lengths start the decline at
#' memorable length and reach 50\% at L-infinity (channel catfish, whose
#' memorable length exceeds L-infinity, use 1.2 times memorable length).
#'
#' Fecundity fields (\code{fec_exp}, \code{eggs_per_kg}, \code{female_frac})
#' and the maturity ogive (\code{mat_size} = female L50, \code{mat_sd}, mm) come from published
#' fecundity and maturity studies; sources are noted beside each species.
#'
#' @return A named list of preset values (weight-length coefficients, growth
#'   parameters, mortality, fecundity exponent, etc.) plus a human-readable
#'   \code{label}, or \code{NULL} for an unknown species (e.g. \code{"custom"}).
#' @export
get_species_preset <- function(species) {
  presets <- list(
    white_crappie = list(
      # Weight-length: b = 3.375 as in Allen and Miranda (1995) and Smith et
      # al. (2025, Table 1); a = 2.40991e-6 (Smith et al. give 2.410e-6). The
      # same a is the Black Crappie value in Dotson et al. (2009, Table 1).
      wl_a = 2.40991e-6, wl_b = 3.375, mat_size = 180,
      # Minimum length: 254 mm (10 in), the crappie limit at all nine TPWD creel
      # reservoirs (e.g., Driscoll and Ashe 2023, Table 3); Allen and Pine (2000).
      harvlim = 254,
      # nat_mort from growth: Then et al. (2015) PaulyLNoT in FSA::metaM(),
      # as in growth_presets.R
      linf = 353, vbk = 0.374, t0 = 0.197, nat_mort = 0.620,
      rec_cv = 0.8, amax = 8, ymax = 128, capsize = 204,
      # Fecundity = 0.048 L^4.30 (L in cm; Bunnell et al. 2005, TAFS
      # 134:607-619): 4.30 / 3.375 = 1.27, and the mean of 0.048 L^4.30 /
      # W^1.27 over 180-350 mm is 228,719 with this weight-length relationship
      # (analysis/fecundity-maturity/derive_presets.R).
      # Maturity: L50 180 mm. Bunnell et al. (2005) found every White Crappie
      # of 18 cm TL or longer sampled in spring mature; Meyer et al. (2021,
      # Northwest Science 95:210-224) used 179 mm as the crappie spawner cutoff;
      # Hammers and Miranda (1991, NAJFM 11:492-498) used 175 mm. SD 20 mm as
      # in Smith et al. (2025).
      fec_exp = 1.27, eggs_per_kg = 228700, female_frac = 0.5, mat_sd = 20,
      # Dome-shaped capture from Miranda and Dorr (2000, NAJFM 20:706-710,
      # Table 2 logistic fits): relative return rate is 99% of peak at about
      # 298 (white) and 307 mm (black) and 50% at 347 and 369 mm.
      dome_on = TRUE, dome_start = 300, dome_half = 360,
      label = "Loaded White Crappie parameters (Smith et al. 2025)"
    ),
    black_crappie = list(
      # Weight-length: Dotson et al. (2009, NAJFM 29:1454-1465, Table 1),
      # a = 2.40991e-6 and b = 3.345.
      wl_a = 2.40991e-6, wl_b = 3.345, mat_size = 180,
      # Minimum length: 254 mm (10 in), the crappie limit at all nine TPWD creel
      # reservoirs (e.g., Driscoll and Ashe 2023, Table 3); Allen and Pine (2000).
      harvlim = 254,
      # nat_mort from growth: Then et al. (2015) PaulyLNoT in FSA::metaM(),
      # as in growth_presets.R
      # Growth = moderate preset in growth_presets.R (median of the FishBase records)
      linf = 381, vbk = 0.243, t0 = 0.34, nat_mort = 0.441,
      rec_cv = 0.8, amax = 8, ymax = 128, capsize = 204,
      # Fecundity borrowed from White Crappie: Bunnell et al. (2005) F = 0.048
      # L^4.30 with the Black Crappie weight-length, 4.30 / 3.345 = 1.29, and
      # the mean of F / W^1.29 over 180-350 mm is 289,816. (Baker and
      # Heidinger 1994, 11 Black Crappie, fit 1.46 on weight; not used.)
      # Maturity: L50 and SD as for White Crappie (no better Black Crappie data).
      fec_exp = 1.29, eggs_per_kg = 289800, female_frac = 0.5, mat_sd = 20,
      # Dome-shaped capture from Miranda and Dorr (2000, NAJFM 20:706-710,
      # Table 2 logistic fits): relative return rate is 99% of peak at about
      # 298 (white) and 307 mm (black) and 50% at 347 and 369 mm.
      dome_on = TRUE, dome_start = 300, dome_half = 360,
      label = "Loaded Black Crappie parameters (FishBase median)"
    ),
    walleye = list(
      # Weight-length: Allen et al. (2013, Fish. Manage. Ecol. 20:247-257,
      # Table 1), a = 3.52e-9 with W in kg, so 3.52e-6 with W in g, b = 3.18.
      wl_a = 3.52e-6, wl_b = 3.18, mat_size = 451,
      # Minimum length 381 mm (15 in): Fayram (2003) lakes with a 15-in minimum;
      # Isermann (2007, Table 1) Lac Qui Parle 381 mm.
      harvlim = 381,
      # nat_mort from growth: Then et al. (2015) PaulyLNoT in FSA::metaM(),
      # as in growth_presets.R
      # Growth = moderate preset in growth_presets.R (median of 44 FishBase
      # records and the 74 Quist et al. 2003 Table A.1 populations)
      linf = 694, vbk = 0.262, t0 = -0.33, nat_mort = 0.382,
      # Maximum age 14: median maximum age (13.5) of the walleye populations in
      # Bozek et al. (2011, Fig. 7.8A; 132 of 135 drawn, range 4 to 31),
      # analysis/release-max-age/release_max_age.R.
      rec_cv = 1.1, amax = 14, ymax = 134, capsize = 300,
      # Fecundity is close to proportional to weight: median exponent 0.95
      # (0.947) over 9 study-years (Serns 1982, NAJFM 2:388-394; Reid 1985
      # thesis; Miller and Erb 2019, Red Lakes, the linear fits in their
      # Table 2; the same fish are in Glade et al. 2023). eggs_per_kg = median of 21
      # population values (57,560 eggs/kg), including Wolfert 1969 and others
      # via Colby et al. 1979 (analysis/fecundity-maturity/derive_presets.R).
      # Maturity: female L50 451 mm, the mean of the compilation in Bozek et al.
      # (2011, Fig. 7.6). SD 61 mm = 0.136 x L50, the median SD/L50 of the
      # species with published ogives (no Walleye slope found;
      # analysis/fecundity-maturity/derive_presets.R).
      fec_exp = 0.95, eggs_per_kg = 57600, female_frac = 0.5, mat_sd = 61,
      # Dome-shaped capture from Serns and Kempinger (1981, TAFS 110:216-220,
      # Table 3): exploitation peaked at 381-431 mm and fell to 81% of peak at
      # 432-507 mm and 65% at 508+ mm. The decline starts at the top of the
      # peak bin; the 50% length is extrapolated beyond the data.
      dome_on = TRUE, dome_start = 430, dome_half = 600,
      label = "Loaded Walleye parameters (FishBase and Quist et al. 2003 median)"
    ),
    lmb_north = list(
      # Weight-length: Beamesderfer and North (1995, Table 1) average
      # productivity, a = 2.75e-6 and b = 3.273 (relative weight 93); using it
      # for the northern preset is our choice.
      wl_a = 2.75e-6, wl_b = 3.273, mat_size = 230,
      harvlim = 356,
      # Fixed M from Beamesderfer and North (1995, NAJFM 15:688-704, Table 2
      # mean; median 0.42), NOT a growth-based M (PaulyLNoT, as for the other species). B&N could not
      # find a significant relationship between natural mortality and growth
      # rate (M estimates for 40 largemouth bass populations), and M from
      # Pauly's (1980) regression ran 23-35% below their averages, so Jensen's
      # coefficient does not apply. Idaho catch-curve data (Frawley, IDFG)
      # imply M/K ratios of 4.3-7.2, far above Jensen's 1.5. M and K
      # remain independent, user-overridable inputs.
      # Growth = moderate preset in growth_presets.R (median of the northern pool)
      linf = 591, vbk = 0.185, t0 = 0.05, nat_mort = 0.46,
      # Maximum age 15, as in Beamesderfer and North (1995, Table 1).
      rec_cv = 0.5, amax = 15, ymax = 135, capsize = 200,
      # Median exponent 0.97 across Kelley (1962, TAFS 91:23-28; 0.86),
      # Brown and Maceina (2002, JAPM 40:28-35; 1.01 and 0.93 from their
      # predicted eggs at 2 and 3 kg in the two arms) and Laarman and
      # Schneider (1985, MDNR FRR 1931; 1.06). eggs_per_kg = median of the
      # northern studies (Kelley 29,232; Laarman and Schneider 66,139).
      # Maturity: L50 230 mm (Feltz 2015 thesis, Alabama: 227 and 235 mm;
      # Laarman and Schneider 1985 Table 1: about 219 for age-2 females). SD 82 mm = mean of Feltz's
      # logistic slopes (h = 0.018 and 0.029; SD = 1.814 / h).
      fec_exp = 0.97, eggs_per_kg = 47700, female_frac = 0.5, mat_sd = 82,
      # No dome: capture and fishing mortality rates from tag returns did not
      # differ between 350-500-mm and longer bass (Kerns et al. 2015), and
      # the largest bass can be exploited more (Allen et al. 2008, citing
      # Henry 2003). Placeholder if turned on: memorable length to L-infinity.
      dome_on = FALSE, dome_start = 510, dome_half = 591,
      label = "Loaded Largemouth Bass (North) parameters (northern growth pool median)"
    ),
    lmb_south = list(
      # Weight-length: Beamesderfer and North (1995, Table 1) high
      # productivity, a = 2.96e-6 and b = 3.273 (relative weight 100); using it
      # for the southern preset is our choice.
      wl_a = 2.96e-6, wl_b = 3.273, mat_size = 230,
      harvlim = 356,
      # Fixed M from Beamesderfer and North (1995, NAJFM 15:688-704, Table 2
      # mean; median 0.42), NOT a growth-based M (PaulyLNoT, as for the other species). B&N could not
      # find a significant relationship between natural mortality and growth
      # rate (M estimates for 40 largemouth bass populations), and M from
      # Pauly's (1980) regression ran 23-35% below their averages, so Jensen's
      # coefficient does not apply. Idaho catch-curve data (Frawley, IDFG)
      # imply M/K ratios of 4.3-7.2, far above Jensen's 1.5. M and K
      # remain independent, user-overridable inputs.
      # Growth = moderate preset in growth_presets.R (median of the southern pool)
      linf = 619, vbk = 0.254, t0 = -0.33, nat_mort = 0.46,
      # Maximum age 12, shorter than the northern 15: we assumed a shorter
      # lifespan in warmer conditions.
      rec_cv = 0.5, amax = 12, ymax = 132, capsize = 200,
      # Exponent as for lmb_north. eggs_per_kg from the only southern wild
      # study: Brown and Maceina (2002), Lake Seminole river arms, 29,100 eggs
      # at 2 kg and 43,800 at 3 kg (about 14,600 per kg).
      # Maturity: as lmb_north (Feltz thesis, Alabama reservoirs).
      fec_exp = 0.97, eggs_per_kg = 14600, female_frac = 0.5, mat_sd = 82,
      # No dome: capture and fishing mortality rates from tag returns did not
      # differ between 350-500-mm and longer bass (Kerns et al. 2015), and
      # the largest bass can be exploited more (Allen et al. 2008, citing
      # Henry 2003). Placeholder if turned on: memorable length to L-infinity.
      dome_on = FALSE, dome_start = 510, dome_half = 619,
      label = "Loaded Largemouth Bass (South) parameters (southern growth pool median)"
    ),
    smb = list(
      # Weight-length: Beamesderfer and North (1995, Table 1) average
      # productivity, a = 4.36e-6 and b = 3.200 (relative weight 93).
      wl_a = 4.36e-6, wl_b = 3.200, mat_size = 306,
      harvlim = 356,
      # Fixed M from Beamesderfer and North (1995, NAJFM 15:688-704, Table 2
      # mean; median 0.39), NOT a growth-based M (PaulyLNoT, as for the other species). B&N could not
      # find a significant relationship between natural mortality and growth
      # rate (M estimates for 29 smallmouth bass populations), and M from
      # Pauly's (1980) regression ran 23-35% below their averages, so Jensen's
      # coefficient does not apply. Idaho catch-curve data (Frawley, IDFG)
      # imply M/K ratios of 4.3-7.2, far above Jensen's 1.5. M and K
      # remain independent, user-overridable inputs.
      linf = 525, vbk = 0.17, t0 = -0.33, nat_mort = 0.43,
      # Recruitment CV and maximum age as for lmb_north: Beamesderfer and North
      # (1995) ran recruitment with SD at 50% of the mean and simulated to age 15.
      rec_cv = 0.5, amax = 15, ymax = 135, capsize = 200,
      # Median of two exponents: Clady (1970) via Latta (1975, MDNR FRR 1834),
      # 2.5913 / 3.200 = 0.81 (Michigan), and a log-log refit of the 33 paired
      # egg counts and weights in Hubert (1976, J. Tenn. Acad. Sci. 51:142-144),
      # 1.105 (Alabama): 0.957. eggs_per_kg = median of Clady's equation at
      # 12 in (11,842 per kg with this weight-length relationship) and Hubert's
      # 9,394: 10,618 (analysis/fecundity-maturity/derive_presets.R).
      # Maturity: L50 306 mm, the median of Lake Nipissing 294 and Latta 1957
      # about 318 (St. Marys River 270 mm in FishBase is not used: the report
      # prints no 50% length). SD 20 mm from Lake Nipissing (Table 5):
      # 10% and 90% of females mature at 268 and 319 mm, (319 - 268) / 2.563.
      fec_exp = 0.96, eggs_per_kg = 10600, female_frac = 0.5, mat_sd = 20,
      # Dome off; placeholder if turned on: memorable length to L-infinity.
      dome_on = FALSE, dome_start = 430, dome_half = 525,
      label = "Loaded Smallmouth Bass parameters (FishBase median)"
    ),
    channel_catfish = list(
      # Weight-length: standard weight of Brown et al. (1995, J. Freshw. Ecol.
      # 10(3)): log10 Ws (g) = -5.800 + 3.294 log10 TL (mm).
      wl_a = 10^-5.800, wl_b = 3.294, mat_size = 288,
      harvlim = 330,
      # nat_mort from growth: Then et al. (2015) PaulyLNoT in FSA::metaM(),
      # as in growth_presets.R
      # Growth = moderate preset in growth_presets.R (median of the FishBase records)
      linf = 602, vbk = 0.167, t0 = -0.62, nat_mort = 0.288,
      # Assumptions with no source found: recruitment CV 0.4 (a value is
      # needed), maximum age 20 (source being sought), 50% capture length 300 mm.
      rec_cv = 0.4, amax = 20, ymax = 140, capsize = 300,
      # Helm (1975, Iowa Fish. Res. Tech. Ser. 75-1; 277 fish): ova = 5,238 +
      # 3,356 W (lb), a power exponent of 0.61 over 0.55-12.5 lb; FishBase
      # Monongahela River length exponent 2.2645 / 3.294 = 0.69; median 0.65.
      # eggs_per_kg: Helm's reported mean of 6,088 ova per lb (13,422 per kg).
      # Maturity (Perry and Carver 1972, SW Louisiana marshes): proportion
      # mature = -0.8463 + 0.1186 TL (in), 50% at 11.35 in (288 mm); 10% and
      # 90% at 203 and 374 mm give SD 67 mm.
      fec_exp = 0.65, eggs_per_kg = 13400, female_frac = 0.5, mat_sd = 67,
      # Dome off; placeholder if turned on. Memorable length exceeds
      # L-infinity, so 50% is set at 1.2 times memorable length.
      dome_on = FALSE, dome_start = 710, dome_half = 852,
      label = "Loaded Channel Catfish parameters (FishBase median)"
    ),
    blue_catfish = list(
      # Weight-length: standard weight of Muoneke and Pope (1999, NAJFM
      # 19:878-879): log10 Ws (g) = -6.067 + 3.400 log10 TL (mm).
      wl_a = 10^-6.067, wl_b = 3.400, mat_size = 575,
      harvlim = 330,
      # nat_mort from growth: Then et al. (2015) PaulyLNoT in FSA::metaM(),
      # as in growth_presets.R
      # Growth = moderate preset in growth_presets.R (median of the FishBase records)
      linf = 1300, vbk = 0.079, t0 = -1.32, nat_mort = 0.130,
      # Maximum age 25: the oldest of 9,650 otolith-aged Blue Catfish in
      # Virginia tidal rivers (Hilling et al. 2018, J. Southeast. Assoc. Fish
      # Wildl. Agencies 5:30-38). Assumptions with no source found: recruitment
      # CV 0.5 (a value is needed), 50% capture length 300 mm.
      rec_cv = 0.5, amax = 25, ymax = 145, capsize = 300,
      # No Blue Catfish fecundity-size exponent found: borrowed from Channel
      # Catfish (0.65). eggs_per_kg = mean relative fecundity of 299 Blue
      # Catfish females (8,863 eggs/kg; Nepal and Fabrizio 2021, NAJFM 41:S180-S194), applied at 1 kg.
      # Maturity: L50 575 mm, the median of Perry and Carver (1977, Proc.
      # SEAFWA 31:529-537; SW Louisiana, 1,255 females: 489 mm) and Hale and
      # Timmons (1988, Proc. SEAFWA 42:128-132; Kentucky Lake, 241 females:
      # 661 mm). SD 90 mm from Hale and Timmons: their polynomial puts 10% and
      # 90% mature at 501 and 731 mm.
      fec_exp = 0.65, eggs_per_kg = 8900, female_frac = 0.5, mat_sd = 90,
      # Dome off; placeholder if turned on: memorable length to L-infinity.
      dome_on = FALSE, dome_start = 890, dome_half = 1300,
      label = "Loaded Blue Catfish parameters (FishBase median)"
    )
  )
  p <- presets[[species]]
  if (is.null(p)) return(NULL)
  # Length categories from FSA's PSDlit table
  p[c("stock_size", "quality_size", "preferred_size", "memorable_size", "trophy_size")] <-
    as.list(psd_lengths(psd_name[[species]]))
  p$release_legal <- release_default[[species]]
  p$exploitation  <- u0_default[[species]]
  p$dismort       <- dismort_default[[species]]
  p
}

# Default share of legal fish caught that anglers release voluntarily.
# Largemouth Bass: Myers et al. (2008, NAJFM 28:428-433) creel release rates of
# legal fish since 1998 run 0.43-0.58 (Toledo Bend) to 0.77-0.81 (Sam Rayburn)
# and above 0.90 at slot-limit lakes; 0.55 is the default and 0.90 the high
# release scenario. Crappie and catfishes: "Percent legal released" in TPWD
# creel surveys (Fisheries Management Survey Reports for Sam Rayburn, Lake
# Fork, Tawakoni, Livingston, Whitney, Belton, Meredith, Possum Kingdom and
# Choke Canyon); each reservoir's value is the median of its creel periods and
# the default is the median across reservoirs, rounded to the app's 5% steps
# (analysis/release-max-age/release_max_age.R). Crappie: 9 reservoirs, median
# 8%, so 0.10. Channel Catfish: 9 reservoirs, median 24%, so 0.25. Blue
# Catfish: 7 reservoirs, median 6.3%, so 0.05. Tables for Blue and Channel
# Catfish combined count toward both. Walleye: no published legal release rate,
# so it borrows the conservative crappie value (0.10) from another
# harvest-oriented fishery; Walleye are kept as food fish (Fayram 2003, NAJFM
# 23:619-624; Gaeta et al. 2013, NAJFM 33:606-614). Smallmouth Bass uses the Largemouth Bass value.
release_default <- c(white_crappie = 0.10, black_crappie = 0.10, walleye = 0.10,
                     lmb_north = 0.55, lmb_south = 0.55, smb = 0.55,
                     channel_catfish = 0.25, blue_catfish = 0.05)

# Default capture rate U0. Crappie, Walleye and catfish: set so the
# exploitation rate U = U0 x (1 - release_legal) is the low scenario of the
# case-study scripts. Crappie: 0.34, the low exploitation scenario of Smith et
# al. (2025, Table 1). Walleye: U = 0.15 (scripts/walleye_sim.R), 0.15 / 0.90
# = 0.167. Catfishes use the Walleye low exploitation rate, U = 0.15: Channel
# Catfish 0.15 / 0.75 = 0.20, Blue Catfish 0.15 / 0.95 = 0.16. Largemouth
# Bass: 0.22, close to the annual capture rate of 23% (instantaneous 0.33)
# that Kerns et al. (2015, NAJFM 35:681-689, p. 687) estimated from tag
# returns in central Florida; with the 0.55 release default, U = 0.099. (The
# 0.10, 0.25 and 0.50 in scripts/lmb_sim.R are catch rates U0, not U.)
# Smallmouth Bass uses the Largemouth Bass value.
u0_default <- c(white_crappie = 0.34, black_crappie = 0.34, walleye = 0.167,
                lmb_north = 0.22, lmb_south = 0.22, smb = 0.22,
                channel_catfish = 0.20, blue_catfish = 0.16)

# Default discard mortality. Crappie: 4 of 43 White Crappie died within 72 h
# (9.3%; Muoneke 1992, Aquac. Fish. Manage. 23:87-93, Table 1). Walleye: 0.10,
# as in scripts/walleye_sim.R: Payer et al. (1989, NAJFM 9:188-192) found 5%
# overall (10% on leeches, 0% on lures) and Reeves and Bruesewitz (2007, NAJFM
# 27:443-452) 0% in May to 12.2% in July-August.
# Black bass: 0.05, the low end of the 5-10% catch-and-release mortality of
# non-tournament black bass (Muoneke and Childress 1994, as cited in Sylvia et
# al. 2021, CJFAS 78:1597-1610). Catfishes use the Walleye value.
dismort_default <- c(white_crappie = 0.09, black_crappie = 0.09, walleye = 0.10,
                     lmb_north = 0.05, lmb_south = 0.05, smb = 0.05,
                     channel_catfish = 0.10, blue_catfish = 0.10)

# Species name in FSA::PSDlit for each preset
psd_name <- c(white_crappie = "White Crappie", black_crappie = "Black Crappie",
              walleye = "Walleye", lmb_north = "Largemouth Bass", lmb_south = "Largemouth Bass",
              smb = "Smallmouth Bass", channel_catfish = "Channel Catfish",
              blue_catfish = "Blue Catfish")
