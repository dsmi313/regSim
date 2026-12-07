#' Look up growth parameter presets for a species and growth scenario
#'
#' Returns von Bertalanffy growth parameters and the matching natural-mortality
#' default for a given species under a slow, moderate, or fast growth scenario.
#'
#' Natural mortality defaults follow species-specific conventions:
#' \itemize{
#'   \item Crappie (white, black) and Walleye: Then et al.'s (2015, ICES J.
#'     Mar. Sci. 72:82-92) modified Pauly length equation without temperature,
#'     \eqn{M = 4.118 K^{0.73} L_\infty^{-0.33}} with \eqn{L_\infty} in cm
#'     (method \code{"PaulyLNoT"} in \code{FSA::metaM()}), rounded to 0.001,
#'     so M changes with growth. FSA's documentation gives it as Then et al.'s
#'     preferred method when maximum age is not known.
#'   \item Largemouth and smallmouth bass: fixed literature instantaneous M
#'     (0.46 and 0.43, respectively) from Beamesderfer and North (1995, N. Am.
#'     J. Fish. Manage. 15:688-704, Table 2). These are the Table 2 means; the
#'     medians are 0.42 and 0.39. The same M is used for northern and
#'     southern Largemouth Bass. A growth-based default is
#'     deliberately \emph{not} used for these two species (see the note at the
#'     \code{lmb_north}/\code{lmb_south}/\code{smb} entries below).
#'   \item Channel and Blue Catfish: \eqn{M = 1.5 K}, the M/K ratio Jensen
#'     (1996, Can. J. Fish. Aquat. Sci. 53:820-822, eq. 8) derived from the
#'     Beverton and Holt life history invariants.
#' }
#'
#' @param species Species key, one of \code{"white_crappie"},
#'   \code{"black_crappie"}, \code{"walleye"}, \code{"lmb_north"},
#'   \code{"lmb_south"}, \code{"smb"},
#'   \code{"channel_catfish"}, or \code{"blue_catfish"}.
#' @param preset Growth scenario, one of \code{"slow"}, \code{"moderate"}, or
#'   \code{"fast"}.
#'
#' @return A named list with \code{linf}, \code{vbk}, \code{t0}, and
#'   \code{nat_mort}, or \code{NULL} if the species/preset combination is not
#'   defined (e.g. \code{"custom"}).
#' @export
get_growth_preset <- function(species, preset) {
  # Every value below is built by inst/extdata/growth_defaults.R from the
  # records in inst/extdata/growth_records.csv and saved in
  # inst/extdata/growth_defaults.csv. Pooled species (all but White Crappie):
  # slow = 75th percentile Linf with 25th percentile K and t0; moderate =
  # medians; fast = 25th percentile Linf with 75th percentile K and t0. Linf
  # and K are negatively correlated among populations, so large Linf goes with
  # low K.
  presets <- list(
    # Crappie and Walleye: M from growth with Then et al.'s (2015) modified
    # Pauly length equation, FSA::metaM(method = "PaulyLNoT"):
    # M = 4.118 K^0.73 Linf^-0.33 with Linf in cm, rounded to 0.001
    # (inst/extdata/growth_defaults.R computes these with FSA).
    # White Crappie: slow and moderate are the Allen and Miranda (1995) curves
    # (mean minus 1 SD and mean of 65 lake-years); fast is the Texas curve from
    # Smith et al. (2025), because Texas crappie grow faster than 1 SD above
    # the mean.
    white_crappie = list(
      slow     = list(linf = 333, vbk = 0.325, t0 =  0.174, nat_mort = 0.570),
      moderate = list(linf = 353, vbk = 0.374, t0 =  0.197, nat_mort = 0.620),
      fast     = list(linf = 356, vbk = 0.691, t0 = -0.056, nat_mort = 0.967)
    ),
    # Black Crappie: quartiles of 9 FishBase records (t0 from the 1 record with t0)
    black_crappie = list(
      slow     = list(linf = 403, vbk = 0.184, t0 = 0.34, nat_mort = 0.353),
      moderate = list(linf = 381, vbk = 0.243, t0 = 0.34, nat_mort = 0.441),
      fast     = list(linf = 356, vbk = 0.447, t0 = 0.34, nat_mort = 0.704)
    ),
    walleye = list(
      # Quartiles of 118 records: 44 FishBase records plus the 74 populations
      # in Quist et al. (2003, NAJFM 23:677-692) Table A.1 (sexes combined).
      # Two FishBase records duplicate Quist populations (Glen Elder
      # Reservoir, Deep Creek Lake) and are left out. t0 from the 108 records
      # with t0. Spearman correlation of Linf and K = -0.58.
      slow     = list(linf = 779, vbk = 0.216, t0 = -0.62, nat_mort = 0.320),
      moderate = list(linf = 694, vbk = 0.262, t0 = -0.33, nat_mort = 0.382),
      fast     = list(linf = 603, vbk = 0.342, t0 =  0.00, nat_mort = 0.486)
    ),
    # Black bass (lmb_north, lmb_south, smb): fixed M from Beamesderfer and North
    # (1995, NAJFM 15:688-704, Table 2 means), NOT a growth-based M like the
    # Pauly equation used for crappie and Walleye or the Jensen M = 1.5 K used
    # for the catfishes. Jensen's 1.5 coefficient ties M to
    # growth, but B&N could not find a significant relationship between natural
    # mortality and growth rate (M estimates for 40 largemouth and 29
    # smallmouth bass populations), and M from Pauly's (1980) regression ran
    # 23-35% below their averages; they judged Pauly's regression not
    # appropriate for point estimates of M for these species. Idaho
    # catch-curve data (Frawley, IDFG) imply M/K ratios of 4.3-7.2 across three
    # populations, far above Jensen's 1.5. M is held constant across the slow/moderate/fast growth scenarios
    # precisely because it does not scale with K for these species; K and M
    # remain fully independent, user-overridable inputs.
    # Largemouth Bass has separate northern and southern presets
    # (inst/extdata/lmb_growth_presets.xlsx lists every record). Region: South =
    # 37 N or below, North = above 37 N (New Mexico kept North for its 1,396 m
    # elevation). Linf and K pools: Beamesderfer and North (1995, Table A.2)
    # state means (the same values FishBase lists), plus single-lake fits
    # (North: Lake Rebecca MN and a second Ontario FishBase record; South:
    # Pullen 2024, Lakes Rhodhiss and Glenville NC, and six Florida lakes refit
    # from Porak et al. 1986) and, in the South pool, the Beamesderfer and North
    # "high productivity" (75th percentile) curve used by Allen and Pine (2000,
    # p. 673), which is not a single-lake fit. North n = 26, South n = 21.
    # Slow = 75th pct Linf with 25th pct K; moderate = medians; fast = 25th pct
    # Linf with 75th pct K (inverse pairing). t0 uses the same ordering (slow =
    # 25th pct, fast = 75th pct) from records with an estimated t0 only; state
    # t0 values come from free-t0 refits of Beamesderfer and North Table A.1
    # mean lengths at age (North n = 25, South n = 22).
    lmb_north = list(
      slow     = list(linf = 687, vbk = 0.143, t0 = -0.15, nat_mort = 0.46),
      moderate = list(linf = 591, vbk = 0.185, t0 =  0.05, nat_mort = 0.46),
      fast     = list(linf = 556, vbk = 0.220, t0 =  0.18, nat_mort = 0.46)
    ),
    lmb_south = list(
      slow     = list(linf = 666, vbk = 0.160, t0 = -0.75, nat_mort = 0.46),
      moderate = list(linf = 619, vbk = 0.254, t0 = -0.33, nat_mort = 0.46),
      fast     = list(linf = 563, vbk = 0.280, t0 = -0.07, nat_mort = 0.46)
    ),
    # Smallmouth Bass: quartiles of 23 FishBase records (t0 from the 7 with t0)
    smb = list(
      slow     = list(linf = 606, vbk = 0.150, t0 = -0.49, nat_mort = 0.43),
      moderate = list(linf = 525, vbk = 0.170, t0 = -0.33, nat_mort = 0.43),
      fast     = list(linf = 507, vbk = 0.210, t0 =  0.03, nat_mort = 0.43)
    ),
    # Catfishes: M = 1.5 * K (Jensen 1996, CJFAS 53:820-822)
    # Channel Catfish: quartiles of 16 FishBase records (t0 from the 13 with t0)
    channel_catfish = list(
      slow     = list(linf = 888, vbk = 0.118, t0 = -0.89, nat_mort = 0.118 * 1.5),
      moderate = list(linf = 602, vbk = 0.167, t0 = -0.62, nat_mort = 0.167 * 1.5),
      fast     = list(linf = 500, vbk = 0.228, t0 = -0.50, nat_mort = 0.228 * 1.5)
    ),
    # Blue Catfish: quartiles of 9 FishBase records (t0 from the 8 with t0)
    blue_catfish = list(
      slow     = list(linf = 1396, vbk = 0.051, t0 = -1.83, nat_mort = 0.051 * 1.5),
      moderate = list(linf = 1300, vbk = 0.079, t0 = -1.32, nat_mort = 0.079 * 1.5),
      fast     = list(linf = 1234, vbk = 0.095, t0 = -0.72, nat_mort = 0.095 * 1.5)
    )
  )

  sp <- presets[[species]]
  if (is.null(sp)) return(NULL)
  sp[[preset]]
}
