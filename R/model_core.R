#' Build the age-specific growth transition matrices and recruit distribution
#'
#' Growth variability is a coefficient of variation in length at age: at every
#' age \eqn{a}, length is approximately Normal with mean
#' \eqn{\mu_a = L_\infty (1 - e^{-K (a - t_0)})} and standard deviation
#' \code{growth_cv} \eqn{\times \mu_a}. Fish keep their relative size from year
#' to year: a fish of length \eqn{L} at age \eqn{a} grows to
#' \eqn{L \mu_{a+1} / \mu_a}, which is equivalent to each fish carrying its own
#' asymptotic length. Absolute spread therefore grows with age and individual
#' fish can exceed the mean \eqn{L_\infty}. Within a length bin fish are treated
#' as uniformly distributed, and each bin's fish are spread over the
#' destination bins their scaled range overlaps (numbers are conserved; fish
#' beyond the last bin edge go to the last bin).
#'
#' @param Linf Asymptotic length (mm), von Bertalanffy \eqn{L_\infty}.
#' @param vbk Brody growth coefficient, von Bertalanffy \eqn{K}.
#' @param t0 Theoretical age at length zero, von Bertalanffy \eqn{t_0}.
#' @param bin_midpoints Numeric vector of length-bin midpoints (mm).
#' @param length_bins Numeric vector of length-bin edges (mm); one longer than
#'   \code{bin_midpoints}.
#' @param growth_cv Coefficient of variation in length at age (default 0.15).
#'   \code{0} gives deterministic growth (each bin maps to a single bin).
#' @param Amax Maximum age class (years). One transition matrix is built for
#'   each age 1 to \code{Amax - 1}.
#'
#' @return A list with \code{Growth_matrix}, an \code{L x L x (Amax - 1)} array
#'   whose slice \code{a} is the row-stochastic transition from age \code{a} to
#'   age \code{a + 1}; \code{recruit_dist}, the age-1 length distribution
#'   (sums to 1); and \code{mean_length_at_age} (\eqn{\mu_1, ..., \mu_{Amax}}).
#' @importFrom stats pnorm
#' @export
make_growth_matrix <- function(Linf, vbk, t0, bin_midpoints, length_bins,
                               growth_cv = 0.15, Amax) {
  if (missing(Amax) || is.null(Amax) || Amax < 2)
    stop("make_growth_matrix(): Amax (maximum age, >= 2) is required.")
  Amax   <- as.integer(Amax)
  L_bins <- length(bin_midpoints)
  lo     <- length_bins[-(L_bins + 1)]
  hi     <- length_bins[-1]

  # Mean length at age, floored at 1 mm so the growth ratios stay finite
  mu <- pmax(1, Linf * (1 - exp(-vbk * (seq_len(Amax) - t0))))

  Growth_matrix <- array(0, dim = c(L_bins, L_bins, Amax - 1L))
  for (a in seq_len(Amax - 1L)) {
    r <- mu[a + 1L] / mu[a]
    G <- matrix(0, L_bins, L_bins)
    for (i in seq_len(L_bins)) {
      if (growth_cv == 0) {
        G[i, which.min(abs(bin_midpoints - bin_midpoints[i] * r))] <- 1
        next
      }
      new_lo <- lo[i] * r
      new_hi <- hi[i] * r
      overlap <- pmax(0, pmin(hi, new_hi) - pmax(lo, new_lo))
      beyond  <- max(0, new_hi - max(hi[L_bins], new_lo))
      overlap[L_bins] <- overlap[L_bins] + beyond
      tot <- sum(overlap)
      if (tot > 0) G[i, ] <- overlap / tot else G[i, L_bins] <- 1
    }
    Growth_matrix[, , a] <- G
  }

  # Age-1 recruits: Normal(mu_1, growth_cv * mu_1), binned
  recruit_dist <- rep(0, L_bins)
  if (growth_cv == 0) {
    recruit_dist[which.min(abs(bin_midpoints - mu[1]))] <- 1.0
  } else {
    recruit_dist <- pmax(0, pnorm(hi, mu[1], growth_cv * mu[1]) -
                            pnorm(lo, mu[1], growth_cv * mu[1]))
    if (sum(recruit_dist) > 0) {
      recruit_dist <- recruit_dist / sum(recruit_dist)
    } else {
      recruit_dist[which.min(abs(bin_midpoints - mu[1]))] <- 1.0
    }
  }

  list(Growth_matrix = Growth_matrix, recruit_dist = recruit_dist,
       mean_length_at_age = mu)
}


#' Compute size-based selectivity, fecundity, and natural-mortality arrays
#'
#' Computes all per-length-bin quantities that do not depend on the exploitation
#' rate \code{U}: capture and harvest vulnerability, trophy vulnerability,
#' weight, fecundity, the maturity ogive, and stage-structured natural mortality
#' and survival. Supports minimum-length, harvest/protective slot, and
#' maximum-length regulations.
#'
#' @param bin_midpoints Numeric vector of length-bin midpoints (mm).
#' @param Capsize Length at 50\% capture vulnerability (mm).
#' @param Harvlim Minimum harvest length (mm).
#' @param mat_size Length at maturity (mm).
#' @param memorable_size Memorable length (mm). MPR and PSD-M count fish at or
#'   above this length (a length cutoff, not a logistic curve).
#' @param wl_a,wl_b Weight-length coefficients in \eqn{W = a L^b} (W in kg).
#' @param nat_mort Adult instantaneous natural mortality \eqn{M}.
#' @param fec_exp Fecundity-weight exponent.
#' @param mat_sd Standard deviation (mm) of length at maturity. When given,
#'   the ogive is a cumulative normal in length, \eqn{\Phi((L - L_{50}) /
#'   SD)} with \eqn{L_{50}} = \code{mat_size} (as in Smith et al. 2025), and
#'   \code{mat_spread} is ignored. \code{NULL} keeps the weight logistic.
#' @param mat_spread Legacy width of the maturity ogive: the logistic scale on weight
#'   as a fraction of the weight at \code{mat_size}. The default 0.1 puts 10\%
#'   and 90\% maturity at about 0.93 and 1.06 times \code{mat_size}.
#' @param eggs_per_kg Eggs produced by a 1-kg mature female. Fecundity is
#'   \code{female_frac * eggs_per_kg * W^fec_exp}, so egg outputs are in eggs.
#'   The default 1 keeps fecundity in relative units. SPR is unaffected.
#' @param female_frac Proportion of recruits that are female (default 1, the
#'   relative-units setting; species presets use 0.5).
#' @param mort_method How natural mortality varies with length.
#'   \code{"lorenzen"}: length-inverse M (Lorenzen 2022, Fish. Res.
#'   255:106454; Lorenzen 1996, J. Fish Biol. 49:627-647),
#'   \eqn{M_l = M (L_l / L_{ref})^{c}} with \eqn{c} = \code{mort_exponent},
#'   independent of maturity. \code{"step"}: the original placeholder, 2 x
#'   \code{nat_mort} below half \code{mat_size}, 1.5 x up to \code{mat_size},
#'   \code{nat_mort} above.
#' @param mort_ref_length Length (mm) where M equals \code{nat_mort} under
#'   \code{"lorenzen"}. If \code{NULL}, it is calibrated with
#'   \code{calibrate_mort_ref()} from \code{Growth_matrix} and
#'   \code{recruit_dist}, so unfished stock-size and larger fish average
#'   \code{nat_mort}.
#' @param mort_exponent Length exponent \eqn{c} of M (default -1, the
#'   within-population length-inverse scaling in Lorenzen 2022).
#' @param Growth_matrix,recruit_dist From \code{make_growth_matrix()}; needed
#'   only to calibrate \code{mort_ref_length}.
#' @param enable_slot Logical; apply a slot limit.
#' @param slot_type \code{"harvest"} (keep within slot) or
#'   \code{"protective"} (protect within slot).
#' @param slot_upper Upper edge of the slot (mm); required when
#'   \code{enable_slot = TRUE}.
#' @param enable_max_limit Logical; apply a maximum-length limit.
#' @param max_harvest_size Maximum harvest length (mm); required when
#'   \code{enable_max_limit = TRUE}.
#' @param stock_size Gabelhouse (1984) stock length (mm). PSD-M
#'   is fish at or above memorable length divided by fish at or above stock
#'   length; \code{NULL} divides by all fish instead.
#' @param quality_size Optional Gabelhouse (1984) quality length (mm). PSD is
#'   fish at or above quality length divided by fish at or above stock
#'   length, and QPR counts fish at or above quality length per 100 recruits.
#'   \code{NULL} (default) returns \code{quality_bins = NULL} and the
#'   simulation reports PSD and QPR as \code{NA}.
#' @param cap_spread Spread of the rising capture-vulnerability logistic, as a
#'   fraction of \code{Capsize}. The default 0.01 is close to knife-edge;
#'   Allen et al. (2013) used 0.10.
#' @param dome_start Optional length (mm) where capture vulnerability begins
#'   to decline for large fish (dome-shaped vulnerability). Vulnerability from
#'   the declining limb is 99\% at this length. \code{NULL} (default) keeps
#'   the curve flat at 1 for large fish.
#' @param dome_half Length (mm) where the declining limb reaches 50\%. Must
#'   exceed \code{dome_start}. Defaults to \code{1.2 * dome_start}.
#' @param trophy_size Optional trophy length (mm). TPR counts fish at or
#'   above this length. \code{NULL} (default) returns \code{trophy_bins = NULL}
#'   and the simulation reports TPR as \code{NA}.
#' @param preferred_size Optional Gabelhouse (1984) preferred length (mm) for
#'   PSD-P and preferred fish per 100 recruits (PPR). \code{NULL} (default)
#'   returns \code{preferred_bins = NULL} and the simulation reports them as
#'   \code{NA}.
#' @param rsd_size Optional length (mm) for RSD at a length of the user's
#'   choosing (RSD-X: fish at or above this length as a proportion of
#'   stock-size fish), such as a length limit. \code{NULL} (default) returns
#'   \code{rsd_bins = NULL} and the simulation reports RSD-X as \code{NA}.
#' @param linf,vbk Optional von Bertalanffy L-infinity (mm) and K. With both,
#'   the result includes \code{length_ref}, the lengths the length-based
#'   indicators of the harvest need: maturity length, L-infinity, and Lopt,
#'   the length where an unfished cohort's biomass peaks,
#'   \eqn{L_\infty \cdot 3 / (3 + M/K)} (Beverton 1992, as used by Froese 2004),
#'   with \code{nat_mort} as M. \code{NULL} (default) leaves them \code{NA}.
#'
#' @return A named list of per-bin numeric vectors: \code{Vulcap_bins},
#'   \code{Vulharv_bins}, \code{trophyvul_bins} (share of each bin at or above
#'   memorable length; the name predates the trophy length), \code{trophy_bins}
#'   (share at or above trophy length, or \code{NULL}), \code{quality_bins}
#'   (share at or above quality length, or \code{NULL}), \code{preferred_bins}
#'   (share at or above preferred length, or \code{NULL}), \code{rsd_bins}
#'   (share at or above \code{rsd_size}, or \code{NULL}), \code{stockvul_bins},
#'   \code{Fec_bins}, \code{Wt_bins}, \code{M_bins}, \code{S_bins},
#'   \code{maturity_ogive_bins}, and \code{length_ref} (a list with
#'   \code{Lmat}, \code{Linf}, \code{Lopt}, or \code{NULL}).
#' @export
make_vulnerability_curves <- function(bin_midpoints,
                                      Capsize, Harvlim,
                                      mat_size, memorable_size,
                                      wl_a, wl_b, nat_mort, fec_exp,
                                      enable_slot     = FALSE,
                                      slot_type       = "harvest",
                                      slot_upper      = NULL,
                                      enable_max_limit = FALSE,
                                      max_harvest_size = NULL,
                                      stock_size      = NULL,
                                      cap_spread      = 0.01,
                                      dome_start      = NULL,
                                      dome_half       = NULL,
                                      trophy_size     = NULL,
                                      quality_size    = NULL,
                                      preferred_size  = NULL,
                                      rsd_size        = NULL,
                                      linf            = NULL,
                                      vbk             = NULL,
                                      mat_sd          = NULL,
                                      mat_spread      = 0.1,
                                      eggs_per_kg     = 1,
                                      female_frac     = 1,
                                      mort_method     = c("step", "lorenzen"),
                                      mort_ref_length = NULL,
                                      mort_exponent   = -1,
                                      Growth_matrix   = NULL,
                                      recruit_dist    = NULL) {
  mort_method <- match.arg(mort_method)
  if (!is.numeric(mort_exponent) || length(mort_exponent) != 1 || mort_exponent >= 0)
    stop("mort_exponent must be a single negative number.")
  if (mort_method == "lorenzen" && is.null(mort_ref_length)) {
    if (is.null(Growth_matrix) || is.null(recruit_dist) || is.null(stock_size))
      stop("mort_method = \"lorenzen\" needs mort_ref_length, or Growth_matrix, ",
           "recruit_dist and stock_size to calibrate it.")
    mort_ref_length <- calibrate_mort_ref(bin_midpoints, Growth_matrix, recruit_dist,
                                          nat_mort, stock_size, mort_exponent)
  }
  if (mort_method == "lorenzen" &&
      (!is.numeric(mort_ref_length) || length(mort_ref_length) != 1 ||
       !is.finite(mort_ref_length) || mort_ref_length <= 0))
    stop("mort_ref_length must be a single positive length (mm).")
  if (!is.numeric(cap_spread) || length(cap_spread) != 1 || cap_spread <= 0)
    stop("cap_spread must be a single positive number (fraction of Capsize).")
  if (!is.numeric(mat_spread) || length(mat_spread) != 1 || mat_spread <= 0)
    stop("mat_spread must be a single positive number (fraction of weight at maturity).")
  if (!is.numeric(eggs_per_kg) || length(eggs_per_kg) != 1 || eggs_per_kg <= 0)
    stop("eggs_per_kg must be a single positive number.")
  if (!is.numeric(female_frac) || length(female_frac) != 1 ||
      female_frac <= 0 || female_frac > 1)
    stop("female_frac must be a single number in (0, 1].")
  CapsizeSD  <- Capsize * cap_spread
  HarvlimSD  <- Harvlim * 0.01

  Wt_bins            <- (wl_a * bin_midpoints ^ wl_b) / 1000
  Wmat               <- (wl_a * mat_size ^ wl_b) / 1000
  if (!is.null(mat_sd) && !(is.numeric(mat_sd) && length(mat_sd) == 1 && mat_sd > 0))
    stop("mat_sd must be NULL or a single positive length (mm).")
  maturity_ogive_bins <- if (!is.null(mat_sd)) pnorm((bin_midpoints - mat_size) / mat_sd) else
    1 / (1 + exp(-(Wt_bins - Wmat) / (Wmat * mat_spread)))
  Fec_bins           <- female_frac * eggs_per_kg * (Wt_bins ^ fec_exp) *
                        maturity_ogive_bins

  Vulcap_bins <- 1 / (1 + exp(-(bin_midpoints - Capsize) / CapsizeSD))

  # Optional dome: a declining logistic for large fish, scaled so it is 99%
  # at dome_start and 50% at dome_half (spread = (dome_half - dome_start) / ln 99).
  if (!is.null(dome_start) && !is.na(dome_start)) {
    if (is.null(dome_half) || is.na(dome_half)) dome_half <- 1.2 * dome_start
    if (dome_half <= dome_start)
      stop("dome_half must be greater than dome_start.")
    dome_sd     <- (dome_half - dome_start) / log(99)
    Vulcap_bins <- Vulcap_bins * (1 / (1 + exp((bin_midpoints - dome_half) / dome_sd)))
  }

  if (enable_slot) {
    # Both slot edges use SD = 1% of the edge length, like the capture and
    # minimum length curves, so regulations sharing a limit treat it alike.
    # The lower edge is the limit itself, even below the 50% capture length:
    # fish there are kept or protected in proportion to their capture
    # vulnerability, as under a minimum length limit.
    Vulharv_above_min    <- 1 / (1 + exp(-(bin_midpoints - Harvlim) / HarvlimSD))
    Vulharv_below_max    <- 1 / (1 + exp( (bin_midpoints - slot_upper)    / (slot_upper    * 0.01)))
    # "traditional" is accepted as the pre-0.2.0 name for a harvest slot.
    if (slot_type %in% c("harvest", "traditional")) {
      # Harvest requires capture, as in every other regulation branch.
      Vulharv_bins <- Vulharv_above_min * Vulharv_below_max * Vulcap_bins
    } else {
      Vulharv_bins <- (1 - (Vulharv_above_min * Vulharv_below_max)) * Vulcap_bins
    }
  } else if (enable_max_limit) {
    Vulharv_below_max <- 1 / (1 + exp((bin_midpoints - max_harvest_size) / (max_harvest_size * 0.01)))
    Vulharv_bins      <- Vulcap_bins * Vulharv_below_max
  } else {
    Vulharv_bins <- Vulcap_bins * (1 / (1 + exp(-(bin_midpoints - Harvlim) / HarvlimSD)))
  }

  # MPR, TPR, PSD and PSD-M use length cutoffs, as field PSD does (Gabelhouse
  # 1984): a fish counts as stock, quality, memorable or trophy size once it
  # reaches that length. A bin that straddles a cutoff counts for the share of the bin
  # at or above it.
  bin_width <- if (length(bin_midpoints) > 1) bin_midpoints[2] - bin_midpoints[1] else 1
  share_at_or_above <- function(cutoff)
    pmin(1, pmax(0, (bin_midpoints + bin_width / 2 - cutoff) / bin_width))
  # Memorable-size fish (MPR and the PSD-M numerator). The name predates the
  # trophy length.
  trophyvul_bins <- share_at_or_above(memorable_size)
  # Trophy-size fish (TPR). NULL when no trophy length is given.
  trophy_bins <- if (is.null(trophy_size) || is.na(trophy_size)) NULL else
    share_at_or_above(trophy_size)
  # Quality-size fish (QPR and the PSD numerator). NULL when no quality
  # length is given.
  quality_bins <- if (is.null(quality_size) || is.na(quality_size)) NULL else
    share_at_or_above(quality_size)
  # Preferred-size fish (PSD-P and PPR). NULL when no preferred length is given.
  preferred_bins <- if (is.null(preferred_size) || is.na(preferred_size)) NULL else
    share_at_or_above(preferred_size)
  # Fish at or above a length of the user's choosing (RSD-X).
  rsd_bins <- if (is.null(rsd_size) || is.na(rsd_size)) NULL else
    share_at_or_above(rsd_size)
  # Lengths for the length-based indicators of the harvest (Froese 2004; ICES
  # 2015). Lopt is where an unfished cohort's biomass peaks (Beverton 1992).
  length_ref <- if (is.null(linf) || is.null(vbk) || is.na(linf) || is.na(vbk)) NULL else
    list(Lmat = mat_size, Linf = linf, Lopt = linf * 3 / (3 + nat_mort / vbk))
  # Stock-size fish: denominator of PSD and PSD-M (PSD-M is an RSD-M-type
  # index, Gabelhouse 1984). NULL keeps every fish in the denominator.
  stockvul_bins <- if (is.null(stock_size)) rep(1, length(bin_midpoints)) else
    share_at_or_above(stock_size)

  M_adult <- nat_mort
  if (mort_method == "step") {
    M_bins  <- rep(M_adult, length(bin_midpoints))
    juv_threshold <- mat_size * 0.5
    M_bins[bin_midpoints <  juv_threshold]                              <- M_adult * 2.0
    M_bins[bin_midpoints >= juv_threshold & bin_midpoints < mat_size]   <- M_adult * 1.5
  } else {
    # Length-inverse M (Lorenzen 2022), equal to nat_mort at mort_ref_length
    M_bins <- M_adult * (bin_midpoints / mort_ref_length)^mort_exponent
  }
  S_bins <- exp(-M_bins)

  list(
    Vulcap_bins         = Vulcap_bins,
    Vulharv_bins        = Vulharv_bins,
    trophyvul_bins      = trophyvul_bins,
    trophy_bins         = trophy_bins,
    quality_bins        = quality_bins,
    preferred_bins      = preferred_bins,
    rsd_bins            = rsd_bins,
    stockvul_bins       = stockvul_bins,
    Fec_bins            = Fec_bins,
    Wt_bins             = Wt_bins,
    M_bins              = M_bins,
    S_bins              = S_bins,
    maturity_ogive_bins = maturity_ogive_bins,
    length_ref          = length_ref,
    mort_ref_length     = if (mort_method == "lorenzen") mort_ref_length else NA_real_
  )
}

#' Calibrate the reference length of length-inverse natural mortality
#'
#' Finds the length \eqn{L_{ref}} at which \eqn{M_l = M (L_l/L_{ref})^c}
#' makes the unfished, abundance-weighted mean M of stock-size and larger fish
#' equal \code{nat_mort}. Unfished numbers at length come from projecting one
#' age-1 recruit through \code{Growth_matrix} with natural mortality only, so
#' the reference depends on growth and \code{nat_mort} but never on fishing,
#' regulations or maturity.
#'
#' @param bin_midpoints Length-bin midpoints (mm).
#' @param Growth_matrix,recruit_dist From \code{make_growth_matrix()}.
#' @param nat_mort Adult natural mortality to match.
#' @param stock_size Stock length (mm) that defines adults.
#' @param mort_exponent Length exponent of M (default -1).
#' @return The reference length (mm).
#' @export
calibrate_mort_ref <- function(bin_midpoints, Growth_matrix, recruit_dist,
                               nat_mort, stock_size, mort_exponent = -1) {
  L     <- length(bin_midpoints)
  width <- if (L > 1) bin_midpoints[2] - bin_midpoints[1] else 1
  adult <- pmin(1, pmax(0, (bin_midpoints + width / 2 - stock_size) / width))
  ages  <- if (length(dim(Growth_matrix)) == 3L) dim(Growth_matrix)[3] + 1L else 50L
  G     <- function(a) if (length(dim(Growth_matrix)) == 3L) Growth_matrix[, , a] else Growth_matrix
  gap <- function(ref) {
    S <- exp(-nat_mort * (bin_midpoints / ref)^mort_exponent)
    n <- recruit_dist; tot <- n
    for (a in seq_len(ages - 1L)) { n <- as.vector((n * S) %*% G(a)); tot <- tot + n }
    w <- tot * adult
    sum(w * nat_mort * (bin_midpoints / ref)^mort_exponent) / sum(w) - nat_mort
  }
  uniroot(gap, range(bin_midpoints), tol = 0.01)$root
}


#' Age/length-structured stochastic population simulation
#'
#' Runs the core age- and length-structured forward simulation across
#' \code{nsim} stochastic replicates. All pre-computed bin arrays are passed in,
#' so the function is free of Shiny dependencies and fully unit-testable.
#'
#' @param bin_midpoints,length_bins Length-bin midpoints and edges (mm).
#' @param Growth_matrix,recruit_dist Outputs of \code{\link{make_growth_matrix}}.
#'   \code{Growth_matrix} is normally the \code{L x L x (Amax - 1)} age-specific
#'   array; a single \code{L x L} matrix applied to every age is also accepted.
#' @param Vulcap_bins,Vulharv_bins,trophyvul_bins,Fec_bins,Wt_bins,S_bins
#'   Per-bin arrays from \code{\link{make_vulnerability_curves}}.
#' @param Amax Maximum age class (years).
#' @param Ymax Number of years to simulate.
#' @param Ro Unfished recruitment (number of age-1 fish).
#' @param rec_cv Recruitment coefficient of variation. \code{0} is deterministic.
#' @param U Annual capture rate (U0 in the app and manuscript, after Allen et
#'   al. 2009): the share of fully vulnerable fish caught each year. Legal fish
#'   not released are harvested, so with voluntary release
#'   (\code{release_legal}) the exploitation rate is
#'   \code{U * (1 - release_legal)} (reported as \code{Ueff}; U in the app
#'   and manuscript).
#' @param DisMort Discard (release) mortality rate.
#' @param nsim Number of stochastic replicates.
#' @param enable_ddr Logical; use Beverton-Holt density-dependent recruitment.
#' @param steepness Beverton-Holt steepness \eqn{h} (used when
#'   \code{enable_ddr = TRUE}).
#' @param enable_depensation Logical; apply depensation below 20\% of unfished
#'   egg production.
#' @param enable_ddg Logical; experimental density-dependent growth. Each year
#'   the asymptotic length is multiplied by \eqn{m = \tau / (1 + \eta N)},
#'   where \eqn{N} is the total number of fish at the start of the year and
#'   \eqn{\eta = (\tau - 1) / N_0}, with \eqn{N_0} the unfished equilibrium
#'   number. At unfished density \eqn{m = 1} (the base growth curve) and as
#'   density falls toward zero \eqn{m} rises toward \eqn{\tau}. This is the
#'   hyperbolic form of Walters and Post (1993) as used by Ahrens et al.
#'   (2020, Fish Fish. 21:483-510), with total fish as the density measure
#'   and \eqn{K} unchanged. Growth follows the Ford-Walford relation
#'   \eqn{L_{a+1} = m \alpha + \rho L_a} with \eqn{\rho = e^{-K}}, so each
#'   year's growth moves fish toward that year's asymptote; lengths never
#'   shrink. Age-1 recruits are scaled by the same \eqn{m}, as size at age 1 is
#'   in Ahrens et al. Natural mortality follows through the length-based M in
#'   \code{S_bins}. Fish are spread uniformly within length bins, as
#'   \code{make_growth_matrix()} does with \code{growth_cv > 0}. Runs use the
#'   year-by-year loop, so they are slower.
#' @param ddg_tau Relative increase in asymptotic length as density falls
#'   toward zero, from 1 (no effect) to 1.5 (Ahrens et al. 2020 range). The
#'   default 1.11 is the 11\% decline in asymptotic length from low to
#'   unfished density that Ahrens et al. took from Lorenzen and Enberg (2002,
#'   Proc. R. Soc. B 269:49-54).
#' @param mean_length_at_age,vbk \code{mean_length_at_age} from
#'   \code{\link{make_growth_matrix}} and the growth coefficient \eqn{K} used
#'   to build it; needed only when \code{enable_ddg = TRUE}.
#' @param stockvul_bins Per-bin stock-size curve from
#'   \code{\link{make_vulnerability_curves}}; PSD-M is computed
#'   relative to these fish. \code{NULL} uses all fish.
#' @param trophy_bins Per-bin trophy-size share (\code{trophy_bins} from
#'   \code{\link{make_vulnerability_curves}}). \code{NULL} (default) reports
#'   \code{TPR} as \code{NA}.
#' @param quality_bins Per-bin quality-size share (\code{quality_bins} from
#'   \code{\link{make_vulnerability_curves}}). \code{NULL} (default) reports
#'   \code{PSD} and \code{QPR} as \code{NA}.
#' @param preferred_bins Per-bin preferred-size share (\code{preferred_bins}
#'   from \code{\link{make_vulnerability_curves}}). \code{NULL} (default)
#'   reports \code{PSDP} and \code{PPR} as \code{NA}.
#' @param rsd_bins Per-bin share at or above a length of the user's choosing
#'   (\code{rsd_bins} from \code{\link{make_vulnerability_curves}}).
#'   \code{NULL} (default) reports \code{RSDX} as \code{NA}.
#' @param length_ref Lengths for the length-based indicators of the harvest
#'   (\code{length_ref} from \code{\link{make_vulnerability_curves}}: a list
#'   with \code{Lmat}, \code{Linf}, \code{Lopt}). \code{NULL} (default)
#'   reports them as \code{NA}.
#' @param collect_full_output When \code{TRUE}, also return the per-year,
#'   per-replicate matrices needed for time-series and population-structure
#'   plots; set \code{FALSE} for faster yield-curve sweeps.
#' @param progress_fn Optional \code{function(k, nsim)} called once per replicate
#'   (e.g. to drive a Shiny progress bar).
#' @param release_legal Share of legal (harvestable) fish that anglers catch
#'   and release voluntarily, from 0 (default, every legal fish caught is
#'   kept) to 1. Released legal fish die at \code{DisMort}, like fish released
#'   because of a length limit, so catch is unchanged, harvest falls by this
#'   share and dead discards rise.
#' @param release_length Optional length (mm): voluntary release applies only
#'   to legal fish at or above it, for anglers who release big fish (for
#'   example memorable length). A length bin that straddles it counts for the
#'   share of the bin at or above it. \code{NULL} (default) applies
#'   \code{release_legal} to every legal fish.
#' @param sr_model Stock-recruitment curve used when \code{enable_ddr = TRUE}:
#'   \code{"bevholt"} (Beverton-Holt, default) or \code{"ricker"}. Both are
#'   written with steepness \eqn{h}, recruitment at 20\% of unfished spawning
#'   relative to unfished recruitment. The Ricker form is
#'   \eqn{R = R_0 (E / E_0) \exp[\ln(5h) (1 - E / E_0) / 0.8]}, where \eqn{E}
#'   is egg production and \eqn{E_0} its unfished level; unlike Beverton-Holt,
#'   recruitment falls again at high spawning and \eqn{h} can exceed 1.
#' @param rec_rho Lag-1 autocorrelation of the log recruitment deviations,
#'   from -1 to 1 (default 0, independent years). The deviations keep the
#'   same lognormal distribution and mean, so runs of good and poor years
#'   change only the timing. It uses the same random draws as \code{rec_rho
#'   = 0}.
#' @param rec_pattern Optional vector of recruitment multipliers for the
#'   fished years, recycled to their number (\code{Ymax} minus the burn-in).
#'   Each year's recruitment (unfished recruitment, or the stock-recruitment
#'   prediction with \code{enable_ddr = TRUE}) is multiplied by it before the
#'   lognormal deviation. Use it for strong year classes every few years or a
#'   recruitment series of your own; \code{\link{make_rec_pattern}} builds
#'   one with \code{rFAMS::genRecruits()}. A pattern averaging 1 keeps mean
#'   recruitment at \code{Ro}. \code{NULL} (default) is no pattern.
#' @param change_year,regulation2 Optional change of regulation part way
#'   through the run. \code{regulation2} is a list of the settings that
#'   change (any of \code{U}, \code{DisMort}, \code{Vulcap_bins},
#'   \code{Vulharv_bins}, \code{release_legal}, \code{release_length}; the
#'   others stay as they
#'   were), and \code{change_year} is the fished year, counted from the end
#'   of the burn-in (1 = first fished year), in which it takes effect. Runs
#'   with a change use the year-by-year loop with full output, so the time
#'   series show the transition. The summaries in \code{sim_df} cover the
#'   final 50 years as always: set \code{change_year} before them to
#'   summarise the new regulation.
#' @param harvest_timing When fishing happens within the year.
#'   \code{"pulse"} (default, type 1): all fishing at the start of the year,
#'   then spawning, then natural deaths. \code{"continuous"} (type 2):
#'   fishing and natural deaths act together through the year, as in FAMS and
#'   rFAMS. \code{U} then sets conditional fishing mortality: each bin's
#'   pulse share killed by fishing (harvest plus dead discards), \eqn{d},
#'   becomes the instantaneous rate \eqn{F = -\ln(1 - d)}; each bin dies at
#'   \eqn{Z = F + M}, and harvest, catch and dead discards follow the
#'   Baranov catch equation. With no natural deaths it matches the pulse.
#' @param spawn_time When fish spawn, so when eggs are counted. \code{NULL}
#'   (default): with pulse fishing, after the harvest and dead discards and
#'   before natural deaths (regSim as published); with continuous fishing,
#'   before any deaths. A number from 0 to 1 is the share of the year gone:
#'   0 is before any deaths (pulse: before the harvest), 1 after all of them,
#'   and with pulse fishing a value above 0 counts eggs after the harvest and
#'   that share of the year's natural deaths. Unfished (burn-in) eggs are
#'   counted at the same point, so SPR compares like with like.
#'
#' @return A list with \code{sim_df} (data.frame: \code{sim}, \code{YPR},
#'   \code{SPR}, \code{PSD}, \code{PSDM}, \code{QPR}, \code{MPR}, \code{TPR},
#'   \code{MeanLengthHarvested}, \code{Recruit}) and \code{burnin_years}. \code{SPR} is stock egg
#'   production relative to the unfished equilibrium; values above 1 occur in
#'   favourable recruitment years. Fish spawn after the year's harvest and
#'   dead discards and before natural deaths, so a fished year's eggs come
#'   from the fish that survive fishing that year (\code{all_EggProd} and the
#'   egg production behind density-dependent recruitment too). \code{MPR} is memorable-size fish in the
#'   population per 100 recruits: memorable-size fish summed over the final 50
#'   years, divided by recruits over the same years, times 100 (a ratio of
#'   sums, like \code{YPR}). \code{TPR} is the same for trophy-size fish
#'   (\code{NA} without \code{trophy_bins}), and \code{QPR} the same for
#'   quality-size fish (\code{NA} without \code{quality_bins}). \code{PSD} is
#'   quality-size fish
#'   as a proportion of stock-size fish, and \code{PSDM} memorable-size fish
#'   as a proportion of stock-size fish, each the mean of the yearly
#'   proportions over the final 50 years (\code{PSD} is \code{NA} without
#'   \code{quality_bins}). \code{sim_df} also has the outputs in
#'   \code{\link{metric_info}} that are not listed here, after
#'   \code{Recruit}: \code{PSDP} and \code{PSDT} (preferred- and trophy-size
#'   fish as a proportion of stock-size fish, like \code{PSD}), \code{RSDX}
#'   (fish at or above the \code{rsd_bins} length as a proportion of
#'   stock-size fish), the incremental indices \code{PSD_SQ}, \code{PSD_QP},
#'   \code{PSD_PM}, \code{PSD_MT} (stock to quality, quality to preferred,
#'   preferred to memorable, memorable to trophy), \code{BB0} (biomass of all
#'   fish relative to the unfished equilibrium, the mean of the yearly ratios
#'   over the final 50 years, like \code{SPR}), \code{PPR}
#'   (preferred fish per 100 recruits, like \code{MPR}), \code{Ueff}
#'   (effective exploitation: legal fish harvested over the legal fish
#'   anglers could catch, before voluntary release); angler catch per 100
#'   recruits (\code{HPR} harvested, \code{CPR} caught, \code{MCPR} and
#'   \code{TCPR} memorable and trophy fish caught, \code{DPR} dead discards);
#'   the length-based indicators of the harvest (\code{Pmat}, \code{Popt},
#'   \code{Pmega}, \code{Pobj}, \code{Lc_Lmat}, \code{L25_Lmat},
#'   \code{Lmax5_Linf}, \code{Lmean_Lopt}, \code{Lmean_LFM}), computed from
#'   all fish harvested over the final 50 years; and the year-to-year
#'   coefficients of variation \code{CV_<output>} (SD over mean of the yearly
#'   values over the final 50 years) for YPR, SPR, PSD, PSD-P, PSD-M, PSD-T,
#'   RSD-X, QPR, PPR, MPR, TPR, and fish harvested and caught (\code{HPR},
#'   \code{CPR}).
#'   Each is \code{NA} when the input it needs is missing. When
#'   \code{collect_full_output = TRUE}, also \code{all_YPR}, \code{all_SPR},
#'   \code{all_PSDM}, \code{all_MPR}, \code{all_EggProd}, \code{all_BB0}
#'   (yearly biomass relative to unfished), \code{all_Recruit} (recruits each
#'   year), \code{all_Abundance}, and \code{all_AgeAbundance}, plus \code{all_TPR}
#'   when \code{trophy_bins} is given and \code{all_PSD} and \code{all_QPR}
#'   when \code{quality_bins} is given.
#' @importFrom stats rlnorm
#' @export
run_population_simulation <- function(bin_midpoints, length_bins,
                                      Growth_matrix, recruit_dist,
                                      Vulcap_bins, Vulharv_bins, trophyvul_bins,
                                      Fec_bins, Wt_bins, S_bins,
                                      Amax, Ymax,
                                      Ro, rec_cv, U, DisMort, nsim,
                                      enable_ddr        = FALSE,
                                      steepness         = 0.7,
                                      enable_depensation = FALSE,
                                      enable_ddg        = FALSE,
                                      ddg_tau           = 1.11,
                                      mean_length_at_age = NULL,
                                      vbk               = NULL,
                                      collect_full_output = TRUE,
                                      progress_fn       = NULL,
                                      stockvul_bins     = NULL,
                                      trophy_bins       = NULL,
                                      quality_bins      = NULL,
                                      preferred_bins    = NULL,
                                      rsd_bins          = NULL,
                                      length_ref        = NULL,
                                      release_legal     = 0,
                                      release_length    = NULL,
                                      sr_model          = c("bevholt", "ricker"),
                                      rec_rho           = 0,
                                      rec_pattern       = NULL,
                                      change_year       = NULL,
                                      regulation2       = NULL,
                                      harvest_timing    = c("pulse", "continuous"),
                                      spawn_time        = NULL) {
  L_bins <- length(bin_midpoints)
  sr_model <- match.arg(sr_model)
  harvest_timing <- match.arg(harvest_timing)
  check_share <- function(x, nm)
    if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < 0 || x > 1)
      stop(nm, " must be a single number from 0 to 1.")
  check_share(release_legal, "release_legal")
  if (!is.null(spawn_time)) check_share(spawn_time, "spawn_time")
  if (!is.numeric(rec_rho) || length(rec_rho) != 1 || is.na(rec_rho) || abs(rec_rho) >= 1)
    stop("rec_rho must be a single number between -1 and 1.")
  has_pattern <- !is.null(rec_pattern)
  if (has_pattern && (!is.numeric(rec_pattern) || !length(rec_pattern) ||
                      any(!is.finite(rec_pattern)) || any(rec_pattern < 0)))
    stop("rec_pattern must be a vector of non-negative recruitment multipliers.")
  # Voluntary release: anglers keep only (1 - release_legal) of the legal fish
  # they catch (of those at or above release_length, when given). The rest
  # are released and die at DisMort, as the discard terms below already do
  # for every caught fish that is not harvested.
  Vulharv_in   <- Vulharv_bins
  Vulharv_legal <- Vulharv_in   # legal fish anglers could catch, before voluntary release
  Vulharv_bins <- Vulharv_bins * (1 - release_share(bin_midpoints, release_legal, release_length))
  # Regulation change part way through: the second regulation's settings,
  # with anything not given carried over from the first.
  has_change <- !is.null(change_year)
  if (has_change) {
    if (!is.list(regulation2) || !length(regulation2))
      stop("change_year needs regulation2, a list of the settings that change.")
    bad <- setdiff(names(regulation2),
                   c("U", "DisMort", "Vulcap_bins", "Vulharv_bins", "release_legal", "release_length"))
    if (length(bad) || is.null(names(regulation2)) || any(names(regulation2) == ""))
      stop("regulation2 can change U, DisMort, Vulcap_bins, Vulharv_bins, release_legal and release_length",
           if (length(bad)) paste0(", not ", paste(bad, collapse = ", ")), ".")
    if (!is.numeric(change_year) || length(change_year) != 1 || is.na(change_year) ||
        change_year < 1 || change_year != round(change_year))
      stop("change_year must be a whole number of fished years, 1 or more.")
    pick <- function(nm, old) if (is.null(regulation2[[nm]])) old else regulation2[[nm]]
    U2       <- pick("U", U)
    DisMort2 <- pick("DisMort", DisMort)
    rel2     <- pick("release_legal", release_legal)
    rlen2    <- pick("release_length", release_length)
    check_share(U2, "regulation2$U")
    check_share(DisMort2, "regulation2$DisMort")
    check_share(rel2, "regulation2$release_legal")
    Vulcap2  <- pick("Vulcap_bins", Vulcap_bins)
    Vulharv_legal2 <- pick("Vulharv_bins", Vulharv_in)
    Vulharv2 <- Vulharv_legal2 * (1 - release_share(bin_midpoints, rel2, rlen2))
    if (length(Vulcap2) != L_bins || length(Vulharv2) != L_bins)
      stop("regulation2 vulnerability curves must have one value per length bin.")
    # The change needs the year-by-year loop
    collect_full_output <- TRUE
  }
  if (is.null(stockvul_bins)) stockvul_bins <- rep(1, L_bins)
  # Without a trophy length, trophy fish are counted as zero and TPR is
  # reported as NA.
  has_tpr <- !is.null(trophy_bins)
  if (!has_tpr) trophy_bins <- rep(0, L_bins)
  # Without a quality length, PSD and QPR are reported as NA.
  has_qual <- !is.null(quality_bins)
  if (!has_qual) quality_bins <- rep(0, L_bins)
  # Without a preferred length, PSD-P and PPR are reported as NA.
  has_pref <- !is.null(preferred_bins)
  if (!has_pref) preferred_bins <- rep(0, L_bins)
  # Without a chosen length, RSD-X is reported as NA.
  has_rsd <- !is.null(rsd_bins)
  if (!has_rsd) rsd_bins <- rep(0, L_bins)
  # Incremental PSD (Gabelhouse and Willis 1986): differences of the
  # cumulative indices, each a mean of yearly proportions, so exact.
  # Outputs with a year-to-year CV (CV_<name>), and whether each has a value
  cv_keep <- c(YPR = TRUE, SPR = TRUE, PSD = has_qual, PSDP = has_pref,
               PSDM = TRUE, PSDT = has_tpr, RSDX = has_rsd, QPR = has_qual,
               PPR = has_pref, MPR = TRUE, TPR = has_tpr, HPR = TRUE, CPR = TRUE)
  add_incremental <- function(sim_df) {
    sim_df$PSD_SQ <- 1 - sim_df$PSD
    sim_df$PSD_QP <- sim_df$PSD  - sim_df$PSDP
    sim_df$PSD_PM <- sim_df$PSDP - sim_df$PSDM
    sim_df$PSD_MT <- sim_df$PSDM - sim_df$PSDT
    sim_df
  }
  # Outputs from fish summed over the final years (preferred fish per recruit,
  # angler catch, length-based indicators of the harvest), for the replicates
  # in `cols`.
  fill_pooled <- function(sim_df, cols, Npool, Rsum) {
    pm <- pooled_metrics(Npool, Rsum, bin_midpoints, length_bins,
                         Vulcap_bins, Vulharv_bins, U, DisMort,
                         trophyvul_bins, trophy_bins, has_tpr,
                         preferred_bins, has_pref, length_ref, Vulharv_legal,
                         shares = ft_out)
    sim_df[cols, names(pm)] <- pm
    # Ueff sits after BB0 on every code path
    nm <- setdiff(names(sim_df), "Ueff")
    sim_df[append(nm, "Ueff", after = match("BB0", nm))]
  }

  # --- Fishing mortality derived quantities -----------------------------------
  # A fish is caught at most once a year and is either harvested or released,
  # so the share killed by fishing is harvest plus dead discards (additive).
  # harvest_timing = "pulse" (type 1, the default): all fishing happens at the
  # start of the year, then fish spawn, then natural deaths.
  # harvest_timing = "continuous" (type 2): fishing and natural deaths act
  # together through the year. U keeps its meaning as the share fishing
  # would kill with no natural deaths (conditional fishing mortality, as in
  # FAMS and rFAMS): each bin's pulse share d = harvest + dead discards becomes
  # the instantaneous rate F = -log(1 - d), split between harvest and release
  # deaths in the same proportions. Each bin dies at Z = F + M, and harvest,
  # catch and dead discards follow the Baranov catch equation,
  # rate / Z * (1 - exp(-Z)). With M = 0 this equals the pulse.
  # Fish spawn at spawn_time, the share of the year gone (0 or NULL = before
  # any deaths, 1 = after all of them).
  # Returns per-bin shares of the bin's fish harvested (h), killed on release
  # (r) and caught (c), survival to next year, and eggs per fish.
  fishing_terms <- function(Vcap, Vharv, U, DisMort) {
    if (harvest_timing == "pulse") {
      h <- Vharv * U
      r <- (Vcap - Vharv) * U * DisMort
      fec <- if (is.null(spawn_time)) Fec_bins * (1 - h - r)          # after fishing, before natural deaths
             else if (spawn_time == 0) Fec_bins                        # before fishing
             else Fec_bins * (1 - h - r) * S_bins ^ spawn_time         # after fishing and that share of natural deaths
      list(h = h, r = r, c = Vcap * U, surv = S_bins * (1 - h - r), fec = fec)
    } else {
      # Conditional shares: what the pulse would take with no natural deaths
      h0 <- Vharv * U
      r0 <- pmax(0, Vcap - Vharv) * U * DisMort
      d0 <- pmin(h0 + r0, 1 - 1e-12)
      # Instantaneous fishing death rate per bin, split between harvest and
      # release deaths in the same proportions
      Ff <- -log1p(-d0)
      Fh <- ifelse(d0 > 0, Ff * h0 / d0, 0)
      Fr <- ifelse(d0 > 0, Ff * r0 / d0, 0)
      Fc <- -log1p(-pmin(Vcap * U, 1 - 1e-12))   # capture rate, for catch
      Z  <- Fh + Fr - log(S_bins)
      k  <- ifelse(Z > 0, -expm1(-Z) / Z, 1)
      list(h = Fh * k, r = Fr * k, c = Fc * k, surv = exp(-Z),
           fec = Fec_bins * exp(-(if (is.null(spawn_time)) 0 else spawn_time) * Z))
    }
  }
  ft1               <- fishing_terms(Vulcap_bins, Vulharv_bins, U, DisMort)
  ft_out            <- ft1    # shares behind the catch and discard outputs
  F_bins            <- ft1$h
  Release_mort_bins <- ft1$r
  Survival_bins     <- ft1$surv
  # Pulse fishing: fish spawn after the year's harvest and dead discards and
  # before natural deaths, so a fished year's eggs come from the fish that
  # survive fishing. Continuous fishing: see fishing_terms() above.
  # Burn-in years have no fishing. Their eggs are counted at the same point
  # in the year as fished years' (Fec_bins with the default spawning point).
  Fec_fished_bins   <- ft1$fec
  Fec_unfished_bins <- fishing_terms(Vulcap_bins, Vulharv_bins, 0, DisMort)$fec

  sigmaR       <- sqrt(log(rec_cv ^ 2 + 1))
  burnin_years <- min(Ymax, Amax + 20)

  # --- Recruitment pattern and autocorrelation --------------------------------
  # rec_mult: multiplier for each year (1 in the burn-in), from rec_pattern.
  fish_start <- min(burnin_years + 1L, Ymax)
  rec_mult   <- rep(1, Ymax)
  if (has_pattern)
    rec_mult[fish_start:Ymax] <- rep_len(rec_pattern, Ymax - fish_start + 1L)
  # Autocorrelated deviations from the same lognormal draws, in the same
  # order: z = log(draw) + sigma^2 / 2 is Normal(0, sigma^2), and
  # e_t = rho e_(t-1) + sqrt(1 - rho^2) z_t has the same distribution with
  # lag-1 correlation rho (e_1 = z_1).
  autocorr <- rec_rho != 0 && rec_cv > 0
  ar_a     <- sqrt(1 - rec_rho ^ 2)
  ar_rows  <- function(d) {        # d: lognormal draws, years in rows
    if (!autocorr) return(d)
    d <- as.matrix(d)
    z <- log(d) + 0.5 * sigmaR ^ 2
    if (nrow(z) > 1)
      for (t in 2:nrow(z)) z[t, ] <- rec_rho * z[t - 1L, ] + ar_a * z[t, ]
    exp(z - 0.5 * sigmaR ^ 2)
  }
  # One year at a time (year-by-year loops): e is the previous deviation, NA
  # in the first year.
  ar_next <- function(draw, e) {
    z <- log(draw) + 0.5 * sigmaR ^ 2
    if (!is.na(e)) z <- rec_rho * e + ar_a * z
    z
  }

  # --- Growth: age-specific matrices (array) or one matrix for all ages -------
  if (length(dim(Growth_matrix)) == 3L) {
    if (dim(Growth_matrix)[3] != Amax - 1L)
      stop("Growth_matrix has ", dim(Growth_matrix)[3], " age slices but Amax - 1 = ",
           Amax - 1L, "; build it with make_growth_matrix(..., Amax = Amax).")
    G_list <- lapply(seq_len(Amax - 1L), function(a) Growth_matrix[, , a])
  } else {
    G_list <- NULL
  }
  grow <- function(age_survive) {
    out <- matrix(0, Amax, L_bins)
    if (is.null(G_list)) {
      out[2:Amax, ] <- age_survive[1:(Amax - 1), , drop = FALSE] %*% Growth_matrix
    } else {
      for (a in seq_len(Amax - 1L)) out[a + 1L, ] <- age_survive[a, ] %*% G_list[[a]]
    }
    out
  }

  # --- Pre-compute constant arrays (invariant across all replicates) ----------
  Survival_mat        <- matrix(Survival_bins, nrow = Amax, ncol = L_bins, byrow = TRUE)
  harvest_weight_bins <- Wt_bins * ft1$h
  harvest_number_bins <- ft1$h
  catch_number_bins   <- ft1$c    # harvested or released

  # Arrays that change with the regulation; a change swaps the second set in
  # (list2env into this function's environment, where the loops and the
  # step_dd() closure find them).
  if (has_change) {
    sim_env <- environment()
    reg1 <- list(Survival_bins = Survival_bins, Survival_mat = Survival_mat,
                 harvest_weight_bins = harvest_weight_bins,
                 harvest_number_bins = harvest_number_bins,
                 catch_number_bins = catch_number_bins,
                 Fec_fished_bins = Fec_fished_bins)
    ft2 <- fishing_terms(Vulcap2, Vulharv2, U2, DisMort2)
    Surv2 <- ft2$surv
    reg2 <- list(Survival_bins = Surv2,
                 Survival_mat = matrix(Surv2, nrow = Amax, ncol = L_bins, byrow = TRUE),
                 harvest_weight_bins = Wt_bins * ft2$h,
                 harvest_number_bins = ft2$h,
                 catch_number_bins = ft2$c,
                 Fec_fished_bins = ft2$fec)
    change_at <- fish_start + as.integer(change_year) - 1L
    if (change_at > Ymax)
      warning("change_year is after the last simulated year; the regulation never changes.")
  }

  # --- Pre-compute deterministic burn-in (constant across ALL replicates) ------
  # Burn-in uses only S_bins, constant Ro * recruit_dist, and zero random draws,
  # so the result is identical for every k. Compute once and copy into each
  # replicate instead of re-running burnin_years of matrix algebra nsim times.
  # With constant recruitment and no fishing, the fish of age a are the same in
  # every year from year a on, so one cohort followed through its life gives
  # every burn-in year: year y holds ages 1 to min(y, Amax).
  burnin_age_len      <- matrix(0, Amax, L_bins)
  burnin_age_len[1, ] <- Ro * recruit_dist
  for (a in seq_len(min(Amax, burnin_years) - 1L))
    burnin_age_len[a + 1L, ] <- (burnin_age_len[a, ] * S_bins) %*%
      (if (is.null(G_list)) Growth_matrix else G_list[[a]])
  N_burnin <- matrix(0, burnin_years, L_bins)
  N_year   <- numeric(L_bins)
  for (init_year in seq_len(burnin_years)) {
    if (init_year <= Amax) N_year <- N_year + burnin_age_len[init_year, ]
    N_burnin[init_year, ] <- N_year
  }
  eggs_burnin_ref <- as.vector(N_burnin %*% Fec_unfished_bins)
  # Biomass of all fish (kg) in each burn-in year, for B/B0
  bio_burnin_ref <- as.vector(N_burnin %*% Wt_bins)
  # --- Density-dependent growth (experimental; see enable_ddg) ---------------
  dd_growth <- isTRUE(enable_ddg)
  if (dd_growth) {
    if (is.null(mean_length_at_age) || is.null(vbk))
      stop("enable_ddg = TRUE needs mean_length_at_age (from make_growth_matrix()) and vbk.")
    if (!is.numeric(ddg_tau) || length(ddg_tau) != 1 || is.na(ddg_tau) ||
        ddg_tau < 1 || ddg_tau > 1.5)
      stop("ddg_tau must be a single number from 1 to 1.5.")
    mu_a    <- mean_length_at_age[seq_len(Amax)]
    rho     <- exp(-vbk)
    ages    <- seq_len(Amax - 1L)
    alpha_a <- mu_a[-1] - rho * mu_a[-Amax]    # Walford intercept of the base curve
    ddg_eta <- (ddg_tau - 1) / sum(burnin_age_len)
    edge_w  <- diff(length_bins)
    # Moves the fish in each row of n (by length bin, uniform within a bin) to
    # their lengths times that row's ratio r, keeping numbers; fish past the
    # last edge go to the last bin, as in make_growth_matrix()
    scale_lengths <- function(n, r) {
      nr <- nrow(n)
      cum <- matrix(0, nr, L_bins + 1L)
      for (bin in seq_len(L_bins)) cum[, bin + 1L] <- cum[, bin] + n[, bin]
      q   <- outer(1 / r, length_bins)
      q[, L_bins + 1L] <- Inf
      j   <- findInterval(q, length_bins)
      a   <- rep.int(seq_len(nr), L_bins + 1L)
      Fq  <- numeric(length(q))
      inn <- j >= 1L & j <= L_bins
      Fq[inn] <- cum[a[inn] + (j[inn] - 1L) * nr] +
        (q[inn] - length_bins[j[inn]]) / edge_w[j[inn]] * n[a[inn] + (j[inn] - 1L) * nr]
      top <- j > L_bins
      Fq[top] <- cum[a[top] + L_bins * nr]
      Fq <- matrix(Fq, nrow(n))
      Fq[, -1, drop = FALSE] - Fq[, -(L_bins + 1L), drop = FALSE]
    }
    # d holds each age's mean length relative to the base curve, so growth
    # after a good or poor year returns toward the base curve as the
    # Ford-Walford relation does.
    # One year: survival, growth at this year's density, and Rnew recruits
    # (moved as one extra row, scaled by m)
    step_dd <- function(age_len, d, Rnew) {
      m  <- ddg_tau / (1 + ddg_eta * sum(age_len))
      r  <- pmax(1, (m * alpha_a + rho * d[ages] * mu_a[ages]) / (d[ages] * mu_a[ages]))
      sv <- age_len * Survival_mat
      moved <- scale_lengths(rbind(Rnew * recruit_dist, sv[ages, , drop = FALSE]), c(m, r))
      list(age_len = moved,
           d = c(m, r * d[ages] * mu_a[ages] / mu_a[ages + 1L]))
    }
  }

  burnin_start_ref <- max(1L, burnin_years - 9L)
  SPR_denom_ref    <- mean(eggs_burnin_ref[burnin_start_ref:burnin_years])
  SSB0_ref         <- SPR_denom_ref
  eggs_prev_ref    <- eggs_burnin_ref[burnin_years]
  B0_ref           <- mean(bio_burnin_ref[burnin_start_ref:burnin_years])

  # Stock-recruitment prediction from last year's eggs (vectorised), before
  # the floor of 1, depensation, the pattern and the lognormal deviation.
  # The Beverton-Holt line is the expression used before sr_model existed.
  sr_ricker_b <- if (sr_model == "ricker") log(5 * steepness) / 0.8 else NA_real_
  sr_fun <- if (sr_model == "ricker") {
    function(E) (Ro / SSB0_ref) * E * exp(sr_ricker_b * (1 - E / SSB0_ref))
  } else {
    function(E) (4 * steepness * Ro * E) /
      (SSB0_ref * (1 - steepness) + (5 * steepness - 1) * E)
  }

  # --- Per-simulation output storage -----------------------------------------
  sim_df <- data.frame(
    sim                = seq_len(nsim),
    YPR                = rep(NA_real_, nsim),
    SPR                = rep(NA_real_, nsim),
    PSD                = rep(NA_real_, nsim),
    PSDM               = rep(NA_real_, nsim),
    QPR                = rep(NA_real_, nsim),
    MPR                = rep(NA_real_, nsim),
    TPR                = rep(NA_real_, nsim),
    MeanLengthHarvested = rep(NA_real_, nsim),
    Recruit            = rep(NA_real_, nsim),
    # Per-recruit outputs (YPR, QPR, MPR, TPR and the pooled per-recruit
    # outputs) are per unfished recruit, Ro; recorded so saved results say so
    Ro                 = rep(Ro, nsim)
  )
  extra_cols <- c("PSDP", "PSDT", "RSDX", "PSD_SQ", "PSD_QP", "PSD_PM", "PSD_MT",
                  "BB0", "PPR", "HPR", "CPR", "MCPR", "TCPR", "DPR",
                  "Pmat", "Popt", "Pmega", "Pobj", "Lc_Lmat", "L25_Lmat",
                  "Lmax5_Linf", "Lmean_Lopt", "Lmean_LFM",
                  paste0("CV_", names(cv_keep)))
  sim_df[extra_cols] <- NA_real_

  if (collect_full_output) {
    all_YPR          <- matrix(NA_real_, Ymax, nsim)
    all_SPR          <- matrix(NA_real_, Ymax, nsim)
    all_PSD          <- matrix(NA_real_, Ymax, nsim)
    all_PSDM         <- matrix(NA_real_, Ymax, nsim)
    all_QPR          <- matrix(NA_real_, Ymax, nsim)
    all_MPR          <- matrix(NA_real_, Ymax, nsim)
    all_TPR          <- matrix(NA_real_, Ymax, nsim)
    all_EggProd      <- matrix(NA_real_, Ymax, nsim)
    all_BB0          <- matrix(NA_real_, Ymax, nsim)
    all_Recruit      <- matrix(NA_real_, Ymax, nsim)
    all_Abundance    <- matrix(NA_real_, L_bins, nsim)
    all_AgeAbundance <- matrix(NA_real_, Amax,   nsim)
  }

  # --- Vectorized fast path (collect_full_output = FALSE, no DDR) ------------
  # When recruitment does not depend on eggs, abundance in year i is the sum
  # over ages a of R[i - a + 1] * v_a, where v_a is the per-recruit length
  # distribution at age a under the fished survival. Every summary over the
  # final 50 years is then a weighted sum of recruitment draws, so all
  # replicates are computed at once instead of year by year. The draws come
  # from the same rlnorm() stream in the same order as the replicate loop
  # below (one block of Ymax per replicate), so results match it at the same
  # seed. It needs every cohort alive in the final 50 years to have been
  # recruited after burn-in, which holds for every species preset
  # (Ymax >= 2 * Amax + 69); otherwise the replicate loop runs.
  start_year_v    <- min(burnin_years + 1L, Ymax)
  last_50_start_v <- max(start_year_v, Ymax - 49L)
  if (!collect_full_output && !isTRUE(enable_ddr) && !dd_growth &&
      last_50_start_v - Amax + 1L >= start_year_v) {
    v      <- matrix(0, Amax, L_bins)
    v[1, ] <- recruit_dist
    for (a in seq_len(Amax - 1L)) {
      G_a         <- if (is.null(G_list)) Growth_matrix else G_list[[a]]
      v[a + 1L, ] <- (v[a, ] * Survival_bins) %*% G_a
    }
    kern <- v %*% cbind(eggs      = Fec_fished_bins,
                        yield     = harvest_weight_bins,
                        memorable = trophyvul_bins,
                        trophy    = trophy_bins,
                        quality   = quality_bins,
                        preferred = preferred_bins,
                        rsd       = rsd_bins,
                        stock     = stockvul_bins,
                        harv_n    = harvest_number_bins,
                        catch_n   = catch_number_bins,
                        harv_len  = harvest_number_bins * bin_midpoints,
                        biomass   = Wt_bins)
    R <- if (rec_cv == 0) matrix(Ro, Ymax, nsim) else if (!autocorr)
      matrix(Ro * rlnorm(Ymax * nsim, meanlog = -0.5 * sigmaR^2, sd = sigmaR),
             Ymax, nsim) else
      Ro * ar_rows(matrix(rlnorm(Ymax * nsim, meanlog = -0.5 * sigmaR^2, sd = sigmaR),
                          Ymax, nsim))
    if (has_pattern) R <- R * rec_mult
    yrs  <- last_50_start_v:Ymax
    wsum <- function(col) {
      out <- matrix(0, length(yrs), nsim)
      for (a in seq_len(Amax)) out <- out + kern[a, col] * R[yrs - a + 1L, , drop = FALSE]
      out
    }
    eggs <- wsum("eggs");  yld <- wsum("yield");  mem <- wsum("memorable")
    stk  <- wsum("stock"); hn  <- wsum("harv_n"); hl  <- wsum("harv_len")
    tro  <- wsum("trophy"); qual <- wsum("quality")
    R50  <- R[yrs, , drop = FALSE]
    n50  <- length(yrs)
    harv   <- hn > 0
    n_harv <- colSums(harv)

    sim_df$SPR     <- colSums(eggs / SPR_denom_ref) / n50
    # Ratio of sums, as in the replicate loop
    sim_df$YPR     <- colSums(yld) / (Ro * n50)
    sim_df$PSD     <- if (has_qual) colSums(qual / pmax(1, stk)) / n50 else NA_real_
    sim_df$PSDM    <- colSums(mem / pmax(1, stk)) / n50
    sim_df$QPR     <- if (has_qual) 100 * colSums(qual) / (Ro * n50) else NA_real_
    sim_df$MPR     <- 100 * colSums(mem) / (Ro * n50)
    sim_df$TPR     <- if (has_tpr) 100 * colSums(tro) / (Ro * n50) else NA_real_
    sim_df$Recruit <- colSums(R50) / n50
    sim_df$MeanLengthHarvested <- ifelse(
      n_harv > 0, colSums(ifelse(harv, hl / hn, 0)) / pmax(1L, n_harv), NA_real_)
    pref <- wsum("preferred")
    rsdw <- wsum("rsd")
    stk1 <- pmax(1, stk)
    sim_df$PSDP     <- if (has_pref) colSums(pref / stk1) / n50 else NA_real_
    sim_df$PSDT     <- if (has_tpr) colSums(tro / stk1) / n50 else NA_real_
    sim_df$RSDX     <- if (has_rsd) colSums(rsdw / stk1) / n50 else NA_real_
    sim_df$BB0      <- colSums(wsum("biomass")) / (B0_ref * n50)
    # Year-to-year CVs over the final years (yearly series in rows)
    series <- list(YPR = yld, SPR = eggs, PSD = qual / stk1, PSDP = pref / stk1,
                   PSDM = mem / stk1, PSDT = tro / stk1, RSDX = rsdw / stk1,
                   QPR = qual, PPR = pref, MPR = mem, TPR = tro, HPR = hn,
                   CPR = wsum("catch_n"))
    for (m in names(cv_keep))
      sim_df[[paste0("CV_", m)]] <- if (cv_keep[[m]]) cv_by_column(series[[m]]) else NA_real_
    # Fish summed over the final years: recruits of each age summed over those
    # years, times the per-recruit length distribution at that age.
    Rsum_age <- t(matrix(vapply(seq_len(Amax), function(a)
      colSums(R[yrs - a + 1L, , drop = FALSE]), numeric(nsim)), nrow = nsim))
    sim_df <- fill_pooled(sim_df, seq_len(nsim), t(v) %*% Rsum_age, rep(Ro * n50, nsim))
    sim_df <- add_incremental(sim_df)
    if (!is.null(progress_fn)) progress_fn(nsim, nsim)
    return(list(sim_df = sim_df, burnin_years = burnin_years))
  }

  # Fish summed over the final years and recruits over the same years, for
  # each replicate (filled in the loop, used once after it)
  Npool_all <- matrix(0, L_bins, nsim)
  Rsum_all  <- numeric(nsim)
  cv_all    <- matrix(NA_real_, nsim, length(cv_keep), dimnames = list(NULL, names(cv_keep)))

  # Process density-dependent summary simulations in bounded batches. Draws
  # are stored by replicate so their order matches the full-output loop.
  if (!collect_full_output && nsim > 0 && (isTRUE(enable_ddr) || dd_growth)) {
    start_year <- min(burnin_years + 1L, Ymax)
    last_start <- max(start_year, Ymax - 49L)
    years <- start_year:Ymax
    n50 <- Ymax - last_start + 1L
    dd_recruit <- isTRUE(enable_ddr)
    for (first in seq.int(1L, nsim, by = 100L)) {
      cols <- first:min(nsim, first + 99L)
      nc <- length(cols)
      nrng <- if (dd_recruit) length(years) else Ymax
      draws <- if (rec_cv == 0) matrix(1, nrng, nc) else
        matrix(rlnorm(nrng * nc, meanlog = -0.5 * sigmaR^2, sd = sigmaR), nrng, nc)
      draws <- ar_rows(draws)
      # Rows are replicates within age; columns are length bins.
      state <- matrix(rep(burnin_age_len, each = nc), nc * Amax, L_bins)
      d <- matrix(1, nc, Amax)
      eggs_prev <- rep(eggs_prev_ref, nc)
      accum <- matrix(0, nc, 12L)
      acc_bio <- numeric(nc)
      pool <- matrix(0, nc, L_bins)
      series <- array(NA_real_, c(n50, nc, length(cv_keep)))
      harv_n <- integer(nc)
      for (t in seq_along(years)) {
        i <- years[t]
        if (dd_recruit) {
          eggs_prev <- pmax(0, eggs_prev)
          Rnew <- pmax(1, sr_fun(eggs_prev))
          if (isTRUE(enable_depensation)) {
            low <- eggs_prev < 0.2 * SSB0_ref
            Rnew[low] <- Rnew[low] * (eggs_prev[low] / (0.2 * SSB0_ref)) ^ 2
          }
          if (has_pattern) Rnew <- Rnew * rec_mult[i]
          Rnew <- pmax(1, Rnew * draws[t, ])
        } else {
          Rnew <- Ro * draws[i, ]
          if (has_pattern) Rnew <- Rnew * rec_mult[i]
        }
        if (dd_growth) {
          totals <- rowSums(matrix(rowSums(state), nc, Amax))
          m <- ddg_tau / (1 + ddg_eta * totals)
          ratios <- matrix(0, nc, Amax - 1L)
          for (a in ages)
            ratios[, a] <- pmax(1, (m * alpha_a[a] + rho * d[, a] * mu_a[a]) /
                                    (d[, a] * mu_a[a]))
          survive <- state * rep(Survival_bins, each = nc * Amax)
          moved <- survive
          moved[seq_len(nc), ] <- Rnew * rep(recruit_dist, each = nc)
          moved[(nc + 1L):(nc * Amax), ] <- survive[seq_len(nc * (Amax - 1L)), ]
          state <- scale_lengths(moved, c(m, ratios))
          for (a in rev(ages)) d[, a + 1L] <- ratios[, a] * d[, a] * mu_a[a] / mu_a[a + 1L]
          d[, 1L] <- m
        } else {
          survive <- state * rep(Survival_bins, each = nc * Amax)
          next_state <- matrix(0, nc * Amax, L_bins)
          next_state[seq_len(nc), ] <- Rnew * rep(recruit_dist, each = nc)
          for (a in seq_len(Amax - 1L)) {
            from <- (a - 1L) * nc + seq_len(nc)
            to <- a * nc + seq_len(nc)
            G_a <- if (is.null(G_list)) Growth_matrix else G_list[[a]]
            next_state[to, ] <- survive[from, , drop = FALSE] %*% G_a
          }
          state <- next_state
        }
        N <- matrix(0, nc, L_bins)
        for (a in seq_len(Amax)) N <- N + state[(a - 1L) * nc + seq_len(nc), , drop = FALSE]
        eggs <- rowSums(N * rep(Fec_fished_bins, each = nc))
        if (i >= last_start) {
          wt <- function(x) rowSums(N * rep(x, each = nc))
          yld <- wt(harvest_weight_bins); mem <- wt(trophyvul_bins)
          stk <- pmax(1, wt(stockvul_bins)); qual <- wt(quality_bins)
          tro <- wt(trophy_bins); pref <- wt(preferred_bins); rsd <- wt(rsd_bins)
          hn <- wt(harvest_number_bins); cn <- wt(catch_number_bins)
          hl <- wt(harvest_number_bins * bin_midpoints)
          accum <- accum + cbind(eggs / SPR_denom_ref, yld, qual / stk, mem / stk,
                                  qual, mem, tro, Rnew, pref / stk, tro / stk,
                                  rsd / stk, ifelse(hn > 0, hl / pmax(hn, .Machine$double.xmin), 0))
          harv_n <- harv_n + (hn > 0)
          acc_bio <- acc_bio + wt(Wt_bins)
          pool <- pool + N
          series[i - last_start + 1L, , ] <- cbind(yld, eggs, qual / stk, pref / stk,
            mem / stk, tro / stk, rsd / stk, qual, pref, mem, tro, hn, cn)
        }
        eggs_prev <- eggs
      }
      sim_df$SPR[cols] <- accum[, 1] / n50
      sim_df$YPR[cols] <- accum[, 2] / (Ro * n50)
      if (has_qual) sim_df$PSD[cols] <- accum[, 3] / n50
      sim_df$PSDM[cols] <- accum[, 4] / n50
      if (has_qual) sim_df$QPR[cols] <- 100 * accum[, 5] / (Ro * n50)
      sim_df$MPR[cols] <- 100 * accum[, 6] / (Ro * n50)
      if (has_tpr) sim_df$TPR[cols] <- 100 * accum[, 7] / (Ro * n50)
      sim_df$Recruit[cols] <- accum[, 8] / n50
      sim_df$MeanLengthHarvested[cols] <- ifelse(harv_n > 0, accum[, 12] / pmax(1, harv_n), NA_real_)
      if (has_pref) sim_df$PSDP[cols] <- accum[, 9] / n50
      if (has_tpr) sim_df$PSDT[cols] <- accum[, 10] / n50
      if (has_rsd) sim_df$RSDX[cols] <- accum[, 11] / n50
      sim_df$BB0[cols] <- acc_bio / (B0_ref * n50)
      for (k in seq_len(nc)) {
        yr <- matrix(series[, k, ], nrow = n50, dimnames = list(NULL, names(cv_keep)))
        cv_all[cols[k], ] <- ifelse(cv_keep, cv_by_column(yr), NA_real_)
      }
      Npool_all[, cols] <- t(pool)
      Rsum_all[cols] <- Ro * n50
      if (!is.null(progress_fn)) progress_fn(max(cols), nsim)
    }
    sim_df <- fill_pooled(sim_df, seq_len(nsim), Npool_all, Rsum_all)
    sim_df <- add_incremental(sim_df)
    sim_df[paste0("CV_", names(cv_keep))] <- as.data.frame(cv_all)
    return(list(sim_df = sim_df, burnin_years = burnin_years))
  }

  # --- Vectorized full output (collect_full_output = TRUE) --------------------
  # All replicates at once, keeping every year for the time-series plots. The
  # draws come from the same rlnorm() stream in the same order as the replicate
  # loop below, so results match it at the same seed.
  # Without density dependence, abundance in year i is the sum over ages a of
  # R[i - a + 1] * V_i[a, ], where V_i is the per-recruit length distribution at
  # each age in year i. V_i is followed year by year, so the change from
  # unfished to fished survival and a regulation change are both exact. With
  # density-dependent recruitment or growth, replicates are stepped together
  # one year at a time, in batches. options(regSim.replicate_loop = TRUE) runs
  # the replicate loop instead (used to test that the two agree).
  loop_k <- seq_len(nsim)
  if (collect_full_output && nsim > 0 && Ymax > burnin_years && Ro > 0 &&
      !isTRUE(getOption("regSim.replicate_loop"))) {
    loop_k     <- integer(0)
    start_year <- burnin_years + 1L
    years      <- start_year:Ymax
    nyr        <- length(years)
    last_start <- max(start_year, Ymax - 49L)
    idx        <- last_start:Ymax
    late       <- idx - burnin_years          # rows of `years` in the final years
    n50        <- length(idx)
    dd_recruit <- isTRUE(enable_ddr)

    # Weights that turn numbers at length into each yearly total (columns)
    out_weights <- function()
      cbind(eggs = Fec_fished_bins, yield = harvest_weight_bins,
            memorable = trophyvul_bins, trophy = trophy_bins,
            quality = quality_bins, preferred = preferred_bins, rsd = rsd_bins,
            stock = stockvul_bins, harv_n = harvest_number_bins,
            catch_n = catch_number_bins,
            harv_len = harvest_number_bins * bin_midpoints, biomass = Wt_bins)
    W      <- out_weights()
    totals <- array(0, c(nyr, nsim, ncol(W)), dimnames = list(NULL, NULL, colnames(W)))

    if (!dd_recruit && !dd_growth) {
      R <- if (rec_cv == 0) matrix(Ro, Ymax, nsim) else
        Ro * ar_rows(matrix(rlnorm(Ymax * nsim, meanlog = -0.5 * sigmaR^2, sd = sigmaR),
                            Ymax, nsim))
      if (has_pattern) R <- R * rec_mult
      R[seq_len(burnin_years), ] <- Ro        # burn-in recruitment is constant
      V <- burnin_age_len / Ro
      for (t in seq_len(nyr)) {
        i      <- years[t]
        V      <- grow(V * Survival_mat)
        V[1, ] <- recruit_dist
        # Survival into this year was last year's regulation, as in the loop
        if (has_change && i == change_at) {
          list2env(reg2, envir = sim_env)
          W <- out_weights()
        }
        R_age <- R[i - seq_len(Amax) + 1L, , drop = FALSE]
        totals[t, , ] <- crossprod(R_age, V %*% W)
        if (i >= last_start) Npool_all <- Npool_all + crossprod(V, R_age)
      }
      all_Abundance[]    <- crossprod(V, R_age)
      all_AgeAbundance[] <- rowSums(V) * R_age
      R <- R[years, , drop = FALSE]
    } else {
      R <- matrix(NA_real_, nyr, nsim)
      for (first in seq.int(1L, nsim, by = 100L)) {
        cols <- first:min(nsim, first + 99L)
        nc   <- length(cols)
        if (has_change) {                     # each batch starts under the first
          list2env(reg1, envir = sim_env)
          W <- out_weights()
        }
        nrng  <- if (dd_recruit) nyr else Ymax
        draws <- if (rec_cv == 0) matrix(1, nrng, nc) else
          ar_rows(matrix(rlnorm(nrng * nc, meanlog = -0.5 * sigmaR^2, sd = sigmaR), nrng, nc))
        # Rows are replicates within age; columns are length bins
        state     <- matrix(rep(burnin_age_len, each = nc), nc * Amax, L_bins)
        d         <- matrix(1, nc, Amax)
        eggs_prev <- rep(eggs_prev_ref, nc)
        pool      <- matrix(0, nc, L_bins)
        for (t in seq_len(nyr)) {
          i <- years[t]
          if (dd_recruit) {
            eggs_prev <- pmax(0, eggs_prev)
            Rnew <- pmax(1, sr_fun(eggs_prev))
            if (isTRUE(enable_depensation)) {
              low <- eggs_prev < 0.2 * SSB0_ref
              Rnew[low] <- Rnew[low] * (eggs_prev[low] / (0.2 * SSB0_ref)) ^ 2
            }
            if (has_pattern) Rnew <- Rnew * rec_mult[i]
            Rnew <- pmax(1, Rnew * draws[t, ])
          } else {
            Rnew <- Ro * draws[i, ]
            if (has_pattern) Rnew <- Rnew * rec_mult[i]
          }
          survive <- state * rep(Survival_bins, each = nc * Amax)
          if (dd_growth) {
            m      <- ddg_tau / (1 + ddg_eta * rowSums(matrix(rowSums(state), nc, Amax)))
            ratios <- matrix(0, nc, Amax - 1L)
            for (a in ages)
              ratios[, a] <- pmax(1, (m * alpha_a[a] + rho * d[, a] * mu_a[a]) /
                                      (d[, a] * mu_a[a]))
            moved <- survive
            moved[seq_len(nc), ] <- Rnew * rep(recruit_dist, each = nc)
            moved[(nc + 1L):(nc * Amax), ] <- survive[seq_len(nc * (Amax - 1L)), ]
            state <- scale_lengths(moved, c(m, ratios))
            for (a in rev(ages)) d[, a + 1L] <- ratios[, a] * d[, a] * mu_a[a] / mu_a[a + 1L]
            d[, 1L] <- m
          } else {
            state <- matrix(0, nc * Amax, L_bins)
            state[seq_len(nc), ] <- Rnew * rep(recruit_dist, each = nc)
            for (a in seq_len(Amax - 1L))
              state[a * nc + seq_len(nc), ] <-
                survive[(a - 1L) * nc + seq_len(nc), , drop = FALSE] %*%
                  (if (is.null(G_list)) Growth_matrix else G_list[[a]])
          }
          if (has_change && i == change_at) {
            list2env(reg2, envir = sim_env)
            W <- out_weights()
          }
          N <- matrix(0, nc, L_bins)
          for (a in seq_len(Amax)) N <- N + state[(a - 1L) * nc + seq_len(nc), , drop = FALSE]
          tot <- N %*% W
          totals[t, cols, ] <- tot
          R[t, cols]        <- Rnew
          if (i >= last_start) pool <- pool + N
          eggs_prev <- tot[, "eggs"]
        }
        Npool_all[, cols]        <- t(pool)
        all_Abundance[, cols]    <- t(N)
        all_AgeAbundance[, cols] <- t(matrix(rowSums(state), nc, Amax))
        if (!is.null(progress_fn)) progress_fn(max(cols), nsim)
      }
    }

    # Yearly series (fished years in rows, replicates in columns), after the
    # burn-in years, which are the same for every replicate
    tot_of <- function(nm) matrix(totals[, , nm], nyr, nsim)
    burn   <- function(w) as.vector(N_burnin %*% w)
    pad    <- function(b, fished) rbind(matrix(b, burnin_years, nsim), fished)
    stk      <- pmax(1, tot_of("stock"))
    stk_burn <- pmax(1, burn(stockvul_bins))
    eggs <- tot_of("eggs");    yld <- tot_of("yield");  mem <- tot_of("memorable")
    qual <- tot_of("quality"); tro <- tot_of("trophy"); bio <- tot_of("biomass")
    per100 <- 100 / max(1, Ro)                # burn-in recruitment is Ro every year
    all_EggProd[] <- pad(eggs_burnin_ref, eggs)
    all_SPR[]     <- all_EggProd / SPR_denom_ref
    all_YPR[]     <- pad(0, yld / Ro)
    all_PSD[]     <- pad(burn(quality_bins) / stk_burn, qual / stk)
    all_PSDM[]    <- pad(burn(trophyvul_bins) / stk_burn, mem / stk)
    all_QPR[]     <- pad(per100 * burn(quality_bins), 100 * qual / Ro)
    all_MPR[]     <- pad(per100 * burn(trophyvul_bins), 100 * mem / Ro)
    all_TPR[]     <- pad(per100 * burn(trophy_bins), 100 * tro / Ro)
    all_BB0[]     <- pad(bio_burnin_ref, bio) / B0_ref
    all_Recruit[] <- pad(Ro, R)

    # Summaries of the final years, as in the replicate loop
    last <- function(x) x[late, , drop = FALSE]
    avg  <- function(x) colSums(last(x)) / n50
    pref <- tot_of("preferred"); rsdw <- tot_of("rsd")
    hn   <- last(tot_of("harv_n"))
    harv   <- hn > 0
    n_harv <- colSums(harv)
    sim_df$YPR     <- avg(yld) / Ro
    sim_df$SPR     <- avg(eggs) / SPR_denom_ref
    sim_df$PSDM    <- avg(mem / stk)
    sim_df$MPR     <- 100 * avg(mem) / Ro
    sim_df$BB0     <- avg(bio) / B0_ref
    sim_df$Recruit <- avg(R)
    sim_df$MeanLengthHarvested <- ifelse(
      n_harv > 0, colSums(ifelse(harv, last(tot_of("harv_len")) / hn, 0)) / pmax(1L, n_harv),
      NA_real_)
    if (has_qual) { sim_df$PSD <- avg(qual / stk); sim_df$QPR <- 100 * avg(qual) / Ro }
    if (has_tpr)  { sim_df$PSDT <- avg(tro / stk); sim_df$TPR <- 100 * avg(tro) / Ro }
    if (has_pref) sim_df$PSDP <- avg(pref / stk)
    if (has_rsd)  sim_df$RSDX <- avg(rsdw / stk)
    series <- list(YPR = yld, SPR = eggs, PSD = qual / stk, PSDP = pref / stk,
                   PSDM = mem / stk, PSDT = tro / stk, RSDX = rsdw / stk,
                   QPR = qual, PPR = pref, MPR = mem, TPR = tro,
                   HPR = tot_of("harv_n"), CPR = tot_of("catch_n"))
    for (m in names(cv_keep)) if (cv_keep[[m]]) cv_all[, m] <- cv_by_column(last(series[[m]]))
    Rsum_all[] <- Ro * n50
    if (!is.null(progress_fn) && !dd_recruit && !dd_growth) progress_fn(nsim, nsim)
  }
  for (k in loop_k) {
    if (!is.null(progress_fn)) progress_fn(k, nsim)

    # ── FAST PATH: collect_full_output = FALSE ─────────────────────────────
    # Avoids allocating N[Ymax, L_bins] and full year-vectors; uses only the
    # current age_len matrix plus scalar accumulators for the final-50-year
    # summary. RNG draw order matches the full path exactly (same seed → same
    # sim_df), so the equivalence test set.seed(x) full == set.seed(x) fast.
    if (!collect_full_output) {
      age_len   <- burnin_age_len   # copy of pre-computed end-of-burnin state
      d_len     <- rep(1, Amax)     # mean length at age relative to base growth
      SPR_denom <- SPR_denom_ref
      SSB0      <- SSB0_ref

      if (isTRUE(enable_ddr)) {
        Rcapacity <- rep(NA_real_, Ymax)
      } else if (rec_cv == 0) {
        Rcapacity <- rep(Ro, Ymax)
      } else {
        dev       <- rlnorm(Ymax, meanlog = -0.5 * sigmaR^2, sd = sigmaR)
        Rcapacity <- Ro * (if (autocorr) as.vector(ar_rows(dev)) else dev)
      }
      if (has_pattern && !isTRUE(enable_ddr)) Rcapacity <- Rcapacity * rec_mult
      ar_e <- NA_real_

      start_year    <- min(burnin_years + 1L, Ymax)
      last_50_start <- max(start_year, Ymax - 49L)
      n50           <- Ymax - last_50_start + 1L

      SPR_acc <- Yield_acc <- PSD_acc <- PSDM_acc <- Qual_acc <- Mem_acc <- Tro_acc <- Recruit_acc <- 0.0
      PSDP_acc <- PSDT_acc <- RSDX_acc <- Bio_acc <- 0.0
      harv_len_sum <- 0.0
      harv_len_n   <- 0L
      eggs_prev    <- eggs_prev_ref
      # Fish summed over the final years, and yearly values for the CVs
      Npool <- numeric(L_bins)
      yr    <- matrix(NA_real_, n50, length(cv_keep), dimnames = list(NULL, names(cv_keep)))
      j     <- 0L

      for (i in start_year:Ymax) {
        if (isTRUE(enable_ddr)) {
          eggs_prev <- max(0, eggs_prev)
          R_BH      <- max(1, sr_fun(eggs_prev))
          if (isTRUE(enable_depensation) && eggs_prev < 0.2 * SSB0)
            R_BH    <- R_BH * (eggs_prev / (0.2 * SSB0)) ^ 2
          if (has_pattern) R_BH <- R_BH * rec_mult[i]
          Rcapacity[i] <- if (rec_cv == 0) max(1, R_BH) else {
            dev <- rlnorm(1, meanlog = -0.5 * sigmaR^2, sd = sigmaR)
            if (autocorr) {
              ar_e <- ar_next(dev, ar_e)
              dev  <- exp(ar_e - 0.5 * sigmaR^2)
            }
            max(1, R_BH * dev)
          }
        }

        if (dd_growth) {
          g       <- step_dd(age_len, d_len, Rcapacity[i])
          age_len <- g$age_len
          d_len   <- g$d
        } else {
          age_survive       <- age_len * Survival_mat
          age_len           <- grow(age_survive)
          age_len[1, ]      <- Rcapacity[i] * recruit_dist
        }
        N_cur             <- colSums(age_len)
        eggs_cur          <- sum(N_cur * Fec_fished_bins)

        if (i >= last_50_start) {
          yld_i       <- sum(harvest_weight_bins * N_cur)
          SPR_acc     <- SPR_acc     + eggs_cur / SPR_denom
          Yield_acc   <- Yield_acc   + yld_i
          mem_i       <- sum(trophyvul_bins * N_cur)
          stk_i       <- max(1, sum(stockvul_bins * N_cur))
          qual_i      <- sum(quality_bins * N_cur)
          PSD_acc     <- PSD_acc     + qual_i / stk_i
          Qual_acc    <- Qual_acc    + qual_i
          PSDM_acc    <- PSDM_acc    + mem_i / stk_i
          Mem_acc     <- Mem_acc     + mem_i
          tro_i       <- sum(trophy_bins * N_cur)
          Tro_acc     <- Tro_acc     + tro_i
          pref_i      <- sum(preferred_bins * N_cur)
          rsd_i       <- sum(rsd_bins * N_cur)
          PSDP_acc    <- PSDP_acc    + pref_i / stk_i
          PSDT_acc    <- PSDT_acc    + tro_i / stk_i
          RSDX_acc    <- RSDX_acc    + rsd_i / stk_i
          Bio_acc     <- Bio_acc     + sum(Wt_bins * N_cur)
          Recruit_acc <- Recruit_acc + Rcapacity[i]
          Npool       <- Npool + N_cur
          hb_tot      <- sum(harvest_number_bins * N_cur)
          j           <- j + 1L
          yr[j, ]     <- c(yld_i, eggs_cur, qual_i / stk_i, pref_i / stk_i, mem_i / stk_i,
                           tro_i / stk_i, rsd_i / stk_i, qual_i, pref_i, mem_i, tro_i,
                           hb_tot, sum(catch_number_bins * N_cur))
          if (hb_tot > 0) {
            harv_len_sum <- harv_len_sum +
              sum(harvest_number_bins * N_cur * bin_midpoints) / hb_tot
            harv_len_n   <- harv_len_n + 1L
          }
        }
        eggs_prev <- eggs_cur
      }

      sim_df$SPR[k]               <- SPR_acc     / n50
      # Per unfished recruit (Ro): yield over the final years divided by Ro
      # times the number of years. Lost recruitment (density-dependent
      # recruitment) and recruitment variation therefore show up in YPR,
      # QPR, MPR and TPR; dividing by the recruits actually produced would
      # hide them.
      sim_df$YPR[k]               <- Yield_acc   / (Ro * n50)
      sim_df$PSD[k]               <- if (has_qual) PSD_acc / n50 else NA_real_
      sim_df$PSDM[k]              <- PSDM_acc    / n50
      # Quality fish per 100 recruits, a ratio of sums like YPR.
      sim_df$QPR[k]               <- if (has_qual) 100 * Qual_acc / (Ro * n50) else NA_real_
      # Memorable fish per 100 recruits, the same way.
      sim_df$MPR[k]               <- 100 * Mem_acc / (Ro * n50)
      # Trophy fish per 100 recruits, the same way.
      sim_df$TPR[k]               <- if (has_tpr) 100 * Tro_acc / (Ro * n50) else NA_real_
      sim_df$Recruit[k]           <- Recruit_acc / n50
      sim_df$MeanLengthHarvested[k] <-
        if (harv_len_n > 0) harv_len_sum / harv_len_n else NA_real_
      sim_df$PSDP[k]     <- if (has_pref) PSDP_acc / n50 else NA_real_
      sim_df$PSDT[k]     <- if (has_tpr) PSDT_acc / n50 else NA_real_
      sim_df$RSDX[k]     <- if (has_rsd) RSDX_acc / n50 else NA_real_
      sim_df$BB0[k]      <- Bio_acc / (B0_ref * n50)
      cv_all[k, ]    <- ifelse(cv_keep, cv_by_column(yr), NA_real_)
      Npool_all[, k] <- Npool
      Rsum_all[k]    <- Ro * n50
      next
    }

    # ── FULL PATH: collect_full_output = TRUE ──────────────────────────────

    # --- Per-replicate storage ------------------------------------------------
    N      <- matrix(0, Ymax, L_bins)
    age_len <- matrix(0, Amax, L_bins)
    Yield  <- rep(NA_real_, Ymax)
    SPRt   <- rep(NA_real_, Ymax)
    YPR    <- rep(NA_real_, Ymax)
    PSDq   <- rep(NA_real_, Ymax)   # PSD: quality-size / stock-size fish
    PSDM   <- rep(NA_real_, Ymax)
    Qual   <- rep(NA_real_, Ymax)   # quality-size fish in the population
    QPR    <- rep(NA_real_, Ymax)
    Mem    <- rep(NA_real_, Ymax)   # memorable-size fish in the population
    MPR    <- rep(NA_real_, Ymax)
    Tro    <- rep(NA_real_, Ymax)   # trophy-size fish in the population
    TPR    <- rep(NA_real_, Ymax)
    Pref   <- rep(NA_real_, Ymax)   # preferred-size fish in the population
    Rsdv   <- rep(NA_real_, Ymax)   # fish at or above the RSD-X length
    Stk    <- rep(NA_real_, Ymax)   # stock-size fish (at least 1)
    eggs_t <- rep(NA_real_, Ymax)

    # --- Restore cached burn-in state (computed once outside the k-loop) ------
    N[seq_len(burnin_years), ] <- N_burnin
    age_len                    <- burnin_age_len
    d_len                      <- rep(1, Amax)
    SPR_denom                  <- SPR_denom_ref
    SSB0                       <- SSB0_ref
    Bio                        <- rep(NA_real_, Ymax)
    if (has_change) list2env(reg1, envir = sim_env)   # each replicate starts under the first

    # --- Stochastic recruitment capacity for the fished period ---------------
    if (isTRUE(enable_ddr)) {
      Rcapacity <- rep(NA_real_, Ymax)
    } else if (rec_cv == 0) {
      Rcapacity <- rep(Ro, Ymax)
    } else {
      dev       <- rlnorm(Ymax, meanlog = -0.5 * sigmaR^2, sd = sigmaR)
      Rcapacity <- Ro * (if (autocorr) as.vector(ar_rows(dev)) else dev)
    }
    if (has_pattern && !isTRUE(enable_ddr)) Rcapacity <- Rcapacity * rec_mult
    ar_e <- NA_real_

    # --- Annotate burn-in years (U = 0, no harvest) -------------------------
    for (yr in seq_len(burnin_years)) {
      Yield[yr]  <- 0
      eggs_t[yr] <- sum(N[yr, ] * Fec_unfished_bins)
      SPRt[yr]   <- eggs_t[yr] / SPR_denom   # approaches 1.0 as burn-in converges
      YPR[yr]    <- 0
      Mem[yr]    <- sum(trophyvul_bins * N[yr, ])
      Qual[yr]   <- sum(quality_bins * N[yr, ])
      QPR[yr]    <- 100 * Qual[yr] / max(1, Ro)
      PSDq[yr]   <- Qual[yr] / max(1, sum(stockvul_bins * N[yr, ]))
      PSDM[yr]   <- Mem[yr] / max(1, sum(stockvul_bins * N[yr, ]))
      MPR[yr]    <- 100 * Mem[yr] / max(1, Ro)   # burn-in recruitment is Ro every year
      Tro[yr]    <- sum(trophy_bins * N[yr, ])
      TPR[yr]    <- 100 * Tro[yr] / max(1, Ro)
      Bio[yr]    <- sum(Wt_bins * N[yr, ])
    }

    # --- Fished simulation years ---------------------------------------------
    start_year <- min(burnin_years + 1L, Ymax)
    for (i in start_year:Ymax) {
      if (isTRUE(enable_ddr)) {
        # Last year's eggs: after its harvest in a fished year, unfished in
        # the last burn-in year
        eggs_prev <- max(0, eggs_t[i - 1])
        R_BH  <- max(1, sr_fun(eggs_prev))
        if (isTRUE(enable_depensation) && eggs_prev < 0.2 * SSB0) {
          R_BH <- R_BH * (eggs_prev / (0.2 * SSB0)) ^ 2
        }
        if (has_pattern) R_BH <- R_BH * rec_mult[i]
        Rcapacity[i] <- if (rec_cv == 0) max(1, R_BH) else {
          dev <- rlnorm(1, meanlog = -0.5 * sigmaR^2, sd = sigmaR)
          if (autocorr) {
            ar_e <- ar_next(dev, ar_e)
            dev  <- exp(ar_e - 0.5 * sigmaR^2)
          }
          max(1, R_BH * dev)
        }
      }

      if (dd_growth) {
        g       <- step_dd(age_len, d_len, Rcapacity[i])
        age_len <- g$age_len
        d_len   <- g$d
      } else {
        age_survive           <- age_len * Survival_mat
        new_age_len           <- grow(age_survive)
        new_age_len[1, ]      <- Rcapacity[i] * recruit_dist
        age_len               <- new_age_len
      }
      # The second regulation sets this year's harvest and, in the next
      # iteration, the survival from this year to the next. Survival into this
      # year (just applied) was last year's regulation.
      if (has_change && i == change_at) list2env(reg2, envir = sim_env)
      N[i, ]                <- colSums(age_len)
      Yield[i]              <- sum(harvest_weight_bins * N[i, ])
      eggs_t[i]        <- sum(N[i, ] * Fec_fished_bins)   # after this year's fishing

      # SPR = stock egg production (after this year's fishing) relative to the
      # unfished equilibrium. Values > 1 occur in favourable recruitment years
      # (biologically meaningful).
      SPRt[i]          <- eggs_t[i] / SPR_denom
      Mem[i]           <- sum(trophyvul_bins * N[i, ])
      Qual[i]          <- sum(quality_bins * N[i, ])
      PSDq[i]          <- Qual[i] / max(1, sum(stockvul_bins * N[i, ]))
      PSDM[i]          <- Mem[i] / max(1, sum(stockvul_bins * N[i, ]))
      Tro[i]           <- sum(trophy_bins * N[i, ])
      Pref[i]          <- sum(preferred_bins * N[i, ])
      Rsdv[i]          <- sum(rsd_bins * N[i, ])
      Stk[i]           <- max(1, sum(stockvul_bins * N[i, ]))
      Bio[i]           <- sum(Wt_bins * N[i, ])
    }

    # --- Summarise last 50 fished years into sim_df row ----------------------
    last_50_start <- max(start_year, Ymax - 49L)
    idx           <- last_50_start:Ymax
    sim_df$SPR[k]     <- mean(SPRt[idx], na.rm = TRUE)
    # Per unfished recruit over the final 50 years (see fast path comment).
    sim_df$YPR[k]     <- sum(Yield[idx]) / (Ro * length(idx))
    # Annual YPR for the time-series plots: yield_t per unfished recruit, so
    # its mean over the final 50 years equals sim_df$YPR[k].
    fished        <- start_year:Ymax
    YPR[fished]   <- Yield[fished] / Ro
    if (has_qual) sim_df$PSD[k] <- mean(PSDq[idx], na.rm = TRUE)
    sim_df$PSDM[k]    <- mean(PSDM[idx],     na.rm = TRUE)
    # Memorable fish per 100 unfished recruits over the final 50 years, like
    # YPR. The annual series uses the same denominator as annual YPR, so
    # its mean over those years equals sim_df$MPR[k].
    sim_df$MPR[k]     <- 100 * sum(Mem[idx]) / (Ro * length(idx))
    MPR[fished]       <- 100 * Mem[fished] / Ro
    # Quality and trophy fish per 100 recruits, the same way.
    if (has_qual) {
      sim_df$QPR[k]   <- 100 * sum(Qual[idx]) / (Ro * length(idx))
      QPR[fished]     <- 100 * Qual[fished] / Ro
    }
    if (has_tpr) {
      sim_df$TPR[k]   <- 100 * sum(Tro[idx]) / (Ro * length(idx))
      TPR[fished]     <- 100 * Tro[fished] / Ro
    }
    sim_df$Recruit[k] <- mean(Rcapacity[idx], na.rm = TRUE)

    harvest_lengths <- vapply(idx, function(yr) {
      hb <- N[yr, ] * harvest_number_bins
      th <- sum(hb)
      if (th > 0) sum(hb * bin_midpoints) / th else NA_real_
    }, numeric(1))
    harvest_mh <- mean(harvest_lengths, na.rm = TRUE)
    sim_df$MeanLengthHarvested[k] <- if (is.nan(harvest_mh)) NA_real_ else harvest_mh
    sim_df$PSDP[k]     <- if (has_pref) mean(Pref[idx] / Stk[idx]) else NA_real_
    sim_df$PSDT[k]     <- if (has_tpr) mean(Tro[idx] / Stk[idx]) else NA_real_
    sim_df$RSDX[k]     <- if (has_rsd) mean(Rsdv[idx] / Stk[idx]) else NA_real_
    sim_df$BB0[k]      <- mean(Bio[idx] / B0_ref)
    yr <- cbind(YPR = Yield[idx], SPR = eggs_t[idx], PSD = PSDq[idx],
                PSDP = Pref[idx] / Stk[idx], PSDM = PSDM[idx], PSDT = Tro[idx] / Stk[idx],
                RSDX = Rsdv[idx] / Stk[idx], QPR = Qual[idx], PPR = Pref[idx],
                MPR = Mem[idx], TPR = Tro[idx],
                HPR = as.vector(N[idx, , drop = FALSE] %*% harvest_number_bins),
                CPR = as.vector(N[idx, , drop = FALSE] %*% catch_number_bins))
    cv_all[k, ]    <- ifelse(cv_keep, cv_by_column(yr), NA_real_)
    Npool_all[, k] <- colSums(N[idx, , drop = FALSE])
    Rsum_all[k]    <- Ro * length(idx)

    if (collect_full_output) {
      all_YPR[, k]          <- YPR
      all_SPR[, k]          <- SPRt
      all_PSD[, k]          <- PSDq
      all_PSDM[, k]         <- PSDM
      all_QPR[, k]          <- QPR
      all_MPR[, k]          <- MPR
      all_TPR[, k]          <- TPR
      all_EggProd[, k]      <- eggs_t
      all_BB0[, k]          <- Bio / B0_ref
      all_Recruit[, k]      <- c(rep(Ro, start_year - 1L), Rcapacity[start_year:Ymax])
      all_Abundance[, k]    <- N[Ymax, ]
      all_AgeAbundance[, k] <- rowSums(age_len)
    }
  }

  # Catch and discard outputs of the final years use the regulation in force
  # at the end of the run
  if (has_change) {
    Vulcap_bins <- Vulcap2; Vulharv_bins <- Vulharv2; U <- U2; DisMort <- DisMort2
    Vulharv_legal <- Vulharv_legal2
    ft_out <- ft2
  }
  sim_df <- fill_pooled(sim_df, seq_len(nsim), Npool_all, Rsum_all)
  sim_df <- add_incremental(sim_df)
  sim_df[paste0("CV_", names(cv_keep))] <- as.data.frame(cv_all)
  out <- list(sim_df = sim_df, burnin_years = burnin_years)
  if (collect_full_output) {
    out$all_YPR          <- all_YPR
    out$all_SPR          <- all_SPR
    if (has_qual) {
      out$all_PSD <- all_PSD
      out$all_QPR <- all_QPR
    }
    out$all_PSDM         <- all_PSDM
    out$all_MPR          <- all_MPR
    if (has_tpr) out$all_TPR <- all_TPR
    out$all_EggProd      <- all_EggProd
    out$all_BB0          <- all_BB0
    out$all_Recruit      <- all_Recruit
    out$all_Abundance    <- all_Abundance
    out$all_AgeAbundance <- all_AgeAbundance
  }
  out
}

# Share of each length bin's legal catch released voluntarily: release_legal
# for every bin, or only for the share of each bin at or above release_length
# (bins are equal width, as make_length_bins() makes them).
release_share <- function(bin_midpoints, release_legal, release_length = NULL) {
  if (is.null(release_length)) return(release_legal)
  if (!is.numeric(release_length) || length(release_length) != 1 || is.na(release_length) ||
      release_length < 0)
    stop("release_length must be NULL or a single length (mm).")
  w <- if (length(bin_midpoints) > 1) bin_midpoints[2] - bin_midpoints[1] else 1
  release_legal * pmin(1, pmax(0, (bin_midpoints + w / 2 - release_length) / w))
}
