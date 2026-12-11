# Helpers that build on rFAMS (Doll and Ogle) and FSA (Ogle et al.) instead of
# re-implementing what they already do. Both are imported packages, installed
# with regSim.

#' Recruitment pattern from rFAMS
#'
#' Builds a vector of recruitment multipliers for the \code{rec_pattern}
#' argument of \code{\link{run_population_simulation}} with
#' \code{rFAMS::genRecruits()}, which generates numbers of recruits for the
#' rFAMS dynamic pool model: a fixed number, uniform or normal random numbers,
#' a strong year class every Nth year (\code{"StrYC_Nth"}), or strong year
#' classes at random intervals (\code{"StrYC_randInt"}).
#'
#' @param n_years Number of years (the fished years of the simulation; a
#'   shorter pattern is recycled).
#' @param method,... Passed to \code{rFAMS::genRecruits()} (for example
#'   \code{nR}, \code{nStr} and \code{sizeStr} for \code{"StrYC_Nth"}).
#' @param normalize Divide by the mean so the multipliers average 1 and mean
#'   recruitment stays at \code{Ro} (default \code{TRUE}).
#' @return A numeric vector of length \code{n_years}.
#' @examples
#' \dontrun{
#' # A strong year class twice the others every 5th year
#' make_rec_pattern(100, "StrYC_Nth", nR = 100, nStr = 5, sizeStr = 2)
#' }
#' @export
make_rec_pattern <- function(n_years, method = "StrYC_Nth", ..., normalize = TRUE) {
  rec <- as.numeric(unclass(rFAMS::genRecruits(simyears = n_years, method = method, ...)))
  if (normalize) {
    if (!(mean(rec) > 0)) stop("The recruitment series has a mean of zero.")
    rec <- rec / mean(rec)
  }
  rec
}

#' Mortality rates in FAMS terms
#'
#' regSim's exploitation rate \code{U} is FAMS conditional fishing mortality
#' (cf) in a type-1 fishery: each year fishing removes \code{U} of the
#' vulnerable fish at the start of the year and natural mortality acts on the
#' survivors, so annual survival is \eqn{e^{-M} (1 - U)}. rFAMS yield per
#' recruit uses the type-2 relation, in which fishing and natural mortality
#' overlap through the year and the share of fish harvested is
#' \eqn{u = A F / Z}. This calls \code{rFAMS::seeMorts()} with cf = \code{U}
#' and cm = \eqn{1 - e^{-M}} to give F, Z, A, u and v for either type.
#'
#' @param U Exploitation rates U, the share of legal fish harvested each year
#'   (FAMS cf; in the app U0 x (1 - release)), each below 1.
#' @param M Instantaneous natural mortality rates.
#' @param type 1 or 2, the fishery type for u and v (default 2, as in
#'   \code{rFAMS::seeMorts()}).
#' @return A data.frame from \code{rFAMS::seeMorts()} (cm, cf, M, F, Z, A, u,
#'   v) with \code{U} (= cf) added.
#' @export
fams_mortality <- function(U, M, type = 2) {
  if (any(U >= 1)) stop("U must be below 1 (U = 1 is infinite fishing mortality).")
  out <- as.data.frame(rFAMS::seeMorts(cf = unique(U), cm = unique(1 - exp(-M)),
                                       type = type, verbose = FALSE))
  class(out) <- "data.frame"
  out$U <- out$cf
  out
}

#' Natural mortality estimates from rFAMS and FSA
#'
#' Meta-analytic estimates of natural mortality from life history
#' parameters, from \code{rFAMS::est_natmort()}, which calls
#' \code{FSA::metaM()}. Give the parameters, or a species and growth preset
#' to take them from regSim's presets (L-infinity, K and t0 from
#' \code{\link{get_growth_preset}}, maximum age and the weight-length
#' exponent from \code{\link{get_species_preset}}).
#'
#' @param Linf,K,t0 Von Bertalanffy parameters (Linf in mm).
#' @param tmax Maximum age (years).
#' @param wl_b Weight-length exponent.
#' @param species,growth Optional species and growth preset names.
#' @param method Methods for \code{FSA::metaM()}; the default \code{"rFAMS"}
#'   is every method that uses these parameters.
#' @param incl.avg Add the mean across methods as a last row (default TRUE).
#' @param ... Other parameters some methods need, passed on.
#' @return A data.frame with \code{method}, \code{M}, \code{cm} and
#'   \code{givens}.
#' @export
natural_mortality_estimates <- function(Linf = NULL, K = NULL, t0 = NULL, tmax = NULL,
                                        wl_b = NULL, species = NULL, growth = "moderate",
                                        method = "rFAMS", incl.avg = TRUE, ...) {
  if (!is.null(species)) {
    sp <- get_species_preset(species)
    g  <- get_growth_preset(species, growth)
    if (is.null(sp) || is.null(g)) stop("No preset for species '", species, "'.")
    if (is.null(Linf)) Linf <- g$linf
    if (is.null(K))    K    <- g$vbk
    if (is.null(t0))   t0   <- g$t0
    if (is.null(tmax)) tmax <- sp$amax
    if (is.null(wl_b)) wl_b <- sp$wl_b
  }
  if (any(vapply(list(Linf, K, t0, tmax, wl_b), is.null, TRUE)))
    stop("Give Linf, K, t0, tmax and wl_b, or a species preset.")
  rFAMS::est_natmort(list(Linf = Linf, K = K, t0 = t0, tmax = tmax, LWbeta = wl_b),
                     method = method, incl.avg = incl.avg, ...)
}

#' Gabelhouse length categories from FSA
#'
#' Stock, quality, preferred, memorable and trophy lengths (mm) for a species
#' in \code{FSA::PSDlit}, from \code{FSA::psdVal()}, named as
#' \code{\link{make_vulnerability_curves}} expects them.
#'
#' @param species A species name as in \code{FSA::PSDlit}, for example
#'   \code{"Walleye"}, or a label from \code{psd_species()} such as
#'   \code{"Brown Trout (lotic)"} for species listed by group.
#' @param group Optional group (for example \code{"lotic"}); taken from the
#'   label when not given.
#' @return A named numeric vector: \code{stock_size}, \code{quality_size},
#'   \code{preferred_size}, \code{memorable_size}, \code{trophy_size}.
#' @export
psd_lengths <- function(species, group = NULL) {
  m <- regmatches(species, regexec("^(.*) \\(([^()]*)\\)$", species))[[1]]
  if (is.null(group) && length(m) == 3 &&
      any(FSA::PSDlit$species == m[2] & FSA::PSDlit$group %in% m[3])) {
    species <- m[2]; group <- m[3]
  }
  # psdVal() gained group = in FSA 0.10.0; say so plainly instead of
  # "unused argument (group = group)"
  if (utils::packageVersion("FSA") < "0.10.0")
    stop("regSim needs FSA 0.10.0 or later (installed: ",
         utils::packageVersion("FSA"), "). Run install.packages(\"FSA\"), ",
         "restart R, and try again.", call. = FALSE)
  v <- FSA::psdVal(species, group = group, units = "mm", incl.zero = FALSE)
  out <- v[c("stock", "quality", "preferred", "memorable", "trophy")]
  stats::setNames(as.numeric(out), paste0(names(out), "_size"))
}

#' @rdname psd_lengths
#' @return \code{psd_species()}: the species in \code{FSA::PSDlit}, with the
#'   group in parentheses for species listed by group.
#' @export
psd_species <- function() {
  d <- FSA::PSDlit
  lab <- ifelse(is.na(d$group), as.character(d$species),
                paste0(d$species, " (", d$group, ")"))
  sort(unique(lab))
}

#' Fit von Bertalanffy growth with FSA
#'
#' Fits the typical von Bertalanffy growth function to lengths and ages with
#' \code{stats::nls()}, using \code{FSA::findGrowthStarts()} for starting
#' values and \code{FSA::makeGrowthFun()} for the function, as in the rFAMS
#' growth article. It also estimates what regSim needs and rFAMS does not:
#' the coefficient of variation of length at age (\code{growth_cv} in
#' \code{\link{make_growth_matrix}}), the standard deviation of the
#' residuals relative to the fitted mean.
#'
#' @param age,length Ages (years) and lengths (mm) of individual fish.
#' @return A list: \code{Linf}, \code{K}, \code{t0}, \code{growth_cv},
#'   \code{cv_by_age} (by age, ages with at least 3 fish), \code{n}, and the
#'   \code{nls} fit.
#' @export
fit_growth <- function(age, length) {
  d <- data.frame(age = as.numeric(age), tl = as.numeric(length))
  d <- d[stats::complete.cases(d) & d$tl > 0, ]
  if (nrow(d) < 5 || length(unique(d$age)) < 3)
    stop("fit_growth() needs at least 5 fish and 3 ages.")
  st  <- FSA::findGrowthStarts(tl ~ age, data = d)
  vb  <- FSA::makeGrowthFun()
  fit <- stats::nls(tl ~ vb(age, Linf, K, t0), data = d, start = st)
  cf  <- stats::coef(fit)
  mu  <- vb(d$age, cf[["Linf"]], cf[["K"]], cf[["t0"]])
  rel <- (d$tl - mu) / mu
  n_age <- table(d$age)
  ok  <- names(n_age)[n_age >= 3]
  list(Linf = cf[["Linf"]], K = cf[["K"]], t0 = cf[["t0"]],
       growth_cv = stats::sd(rel),
       cv_by_age = tapply(rel, d$age, stats::sd)[ok],
       n = nrow(d), fit = fit)
}

#' Fit a weight-length relationship
#'
#' Linear regression of log10 weight on log10 length, the usual fit (as in
#' the rFAMS weight-length article). Returns the regSim inputs \code{wl_a}
#' and \code{wl_b} (weight in g = \code{wl_a} x length in mm ^ \code{wl_b})
#' and the rFAMS ones (\code{LWalpha} = log10 \code{wl_a}, \code{LWbeta}),
#' plus FSA's back-transformation correction factor (\code{FSA::logbtcf()}).
#'
#' @param length Lengths (mm).
#' @param weight Weights (g).
#' @return A list: \code{wl_a}, \code{wl_b}, \code{LWalpha}, \code{LWbeta},
#'   \code{r2}, \code{n}, \code{cf} (correction factor),
#'   and the \code{lm} fit.
#' @export
fit_weight_length <- function(length, weight) {
  d <- data.frame(L = as.numeric(length), W = as.numeric(weight))
  d <- d[stats::complete.cases(d) & d$L > 0 & d$W > 0, ]
  if (nrow(d) < 3) stop("fit_weight_length() needs at least 3 fish with length and weight.")
  fit <- stats::lm(log10(W) ~ log10(L), data = d)
  b <- unname(stats::coef(fit))
  list(wl_a = 10 ^ b[1], wl_b = b[2], LWalpha = b[1], LWbeta = b[2],
       r2 = summary(fit)$r.squared, n = nrow(d),
       cf = FSA::logbtcf(fit, 10),
       fit = fit)
}
