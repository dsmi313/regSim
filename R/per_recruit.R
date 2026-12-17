# Inputs from the presets, per-recruit profiles by age and length, fish
# reaching lengths of interest, length-limit grids, and years to a new level
# after a regulation change.

#' Simulation inputs from the species and growth presets
#'
#' Builds the length bins, growth matrices and vulnerability curves for a
#' species preset and returns the arguments of
#' \code{\link{run_population_simulation}} as a list, so a run is
#' \code{do.call(run_population_simulation, preset_inputs("walleye"))}.
#' Settings follow the manuscript scripts: growth CV 0.15, capture spread
#' 10\% of the 50\% capture length, Lorenzen natural mortality, and the
#' preset's dome.
#'
#' @param species,growth Species and growth preset names.
#' @param Harvlim Minimum length limit (mm); 0 for none.
#' @param slot_type,slot_upper Optional slot: \code{"harvest"} or
#'   \code{"protective"} and its upper edge (mm), with \code{Harvlim} as the
#'   lower edge.
#' @param max_size Optional maximum length limit (mm).
#' @param U,DisMort Exploitation rate and discard mortality.
#' @param growth_cv,cap_spread Growth CV and capture spread (fraction of the
#'   50\% capture length).
#' @param dome Use the preset's dome-shaped capture (\code{NULL}: the
#'   preset's default).
#' @param M_multiplier Multiplier on the preset natural mortality.
#' @param rsd_size Length for RSD-X (default: \code{Harvlim} if above 0).
#' @param Ro,rec_cv,nsim Unfished recruitment, recruitment CV (default 0,
#'   deterministic) and replicates.
#' @param ... Other arguments of \code{\link{run_population_simulation}}
#'   (for example \code{enable_ddr}, \code{release_legal}).
#' @return A list of arguments for \code{\link{run_population_simulation}},
#'   with attribute \code{"parts"} holding the bins (\code{b}), growth
#'   (\code{gm}), vulnerability curves (\code{vc}) and presets (\code{sp},
#'   \code{g}).
#' @export
preset_inputs <- function(species, growth = "moderate", Harvlim = 0,
                          slot_type = NULL, slot_upper = NULL, max_size = NULL,
                          U = 0.3, DisMort = 0.1, growth_cv = 0.15, cap_spread = 0.10,
                          dome = NULL, M_multiplier = 1, rsd_size = NULL,
                          Ro = 1000, rec_cv = 0, nsim = 1, ...) {
  sp <- get_species_preset(species)
  g  <- get_growth_preset(species, growth)
  if (is.null(sp) || is.null(g)) stop("No preset for species '", species, "'.")
  if (is.null(dome)) dome <- isTRUE(sp$dome_on)
  b  <- make_length_bins(Linf = g$linf)
  gm <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0,
                           bin_midpoints = b$bin_midpoints, length_bins = b$length_bins,
                           growth_cv = growth_cv, Amax = sp$amax)
  vc <- make_vulnerability_curves(
    bin_midpoints = b$bin_midpoints, Capsize = sp$capsize, cap_spread = cap_spread,
    dome_start = if (dome) sp$dome_start else NULL,
    dome_half  = if (dome) sp$dome_half else NULL,
    Harvlim = Harvlim, mat_size = sp$mat_size, memorable_size = sp$memorable_size,
    stock_size = sp$stock_size, trophy_size = sp$trophy_size,
    quality_size = sp$quality_size, preferred_size = sp$preferred_size,
    rsd_size = if (!is.null(rsd_size)) rsd_size else if (Harvlim > 0) Harvlim else NULL,
    linf = g$linf, vbk = g$vbk, wl_a = sp$wl_a, wl_b = sp$wl_b,
    nat_mort = g$nat_mort * M_multiplier, fec_exp = sp$fec_exp, mat_sd = sp$mat_sd,
    eggs_per_kg = sp$eggs_per_kg, female_frac = sp$female_frac,
    mort_method = "lorenzen", Growth_matrix = gm$Growth_matrix,
    recruit_dist = gm$recruit_dist,
    enable_slot = !is.null(slot_type), slot_type = if (is.null(slot_type)) "harvest" else slot_type,
    slot_upper = slot_upper,
    enable_max_limit = !is.null(max_size), max_harvest_size = max_size)
  args <- c(list(
    bin_midpoints = b$bin_midpoints, length_bins = b$length_bins,
    Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist,
    Vulcap_bins = vc$Vulcap_bins, Vulharv_bins = vc$Vulharv_bins,
    trophyvul_bins = vc$trophyvul_bins, stockvul_bins = vc$stockvul_bins,
    trophy_bins = vc$trophy_bins, quality_bins = vc$quality_bins,
    preferred_bins = vc$preferred_bins, rsd_bins = vc$rsd_bins, length_ref = vc$length_ref,
    Fec_bins = vc$Fec_bins, Wt_bins = vc$Wt_bins, S_bins = vc$S_bins,
    Amax = sp$amax, Ymax = sp$ymax, Ro = Ro, rec_cv = rec_cv, U = U, DisMort = DisMort,
    nsim = nsim, mean_length_at_age = gm$mean_length_at_age, vbk = g$vbk,
    collect_full_output = FALSE), list(...))
  attr(args, "parts") <- list(b = b, gm = gm, vc = vc, sp = sp, g = g)
  args
}

# Per-recruit numbers at the start of each age (rows) by length bin
# (columns), under constant fishing: the cohort that
# run_population_simulation() sums over ages at equilibrium.
cohort_matrix <- function(Growth_matrix, recruit_dist, survival, Amax) {
  L <- length(recruit_dist)
  v <- matrix(0, Amax, L)
  v[1, ] <- recruit_dist
  for (a in seq_len(Amax - 1L)) {
    G <- if (length(dim(Growth_matrix)) == 3L) Growth_matrix[, , a] else Growth_matrix
    v[a + 1L, ] <- (v[a, ] * survival) %*% G
  }
  v
}

#' Per-recruit numbers, biomass, harvest and yield by age and length
#'
#' At equilibrium under constant recruitment, the population per recruit is
#' one cohort followed through every age, which is what
#' \code{\link{run_population_simulation}} sums over ages. This returns that
#' cohort's numbers, biomass, harvest, yield and dead discards per recruit,
#' by age and by length bin, so they can be plotted the way rFAMS plots the
#' dynamic pool model by age. Without density dependence, the sums equal
#' the deterministic simulation's per-recruit outputs.
#'
#' @param args A list of \code{\link{run_population_simulation}} arguments
#'   (for example from \code{\link{preset_inputs}}); \code{U},
#'   \code{DisMort}, \code{release_legal} and \code{release_length} are
#'   taken from it.
#' @return A list of two data.frames, \code{by_age} (\code{age}) and
#'   \code{by_length} (\code{length}, the bin midpoint), each with
#'   \code{N} (fish at the start of the year), \code{biomass} (kg),
#'   \code{harvest} (fish harvested), \code{yield} (kg) and
#'   \code{dead_discards}, all per recruit.
#' @export
per_recruit_profile <- function(args) {
  rel  <- if (is.null(args$release_legal)) 0 else args$release_legal
  vh   <- args$Vulharv_bins * (1 - release_share(args$bin_midpoints, rel, args$release_length))
  vcap <- args$Vulcap_bins
  U <- args$U; D <- args$DisMort
  surv <- args$S_bins * (1 - vh * U - (vcap - vh) * U * D)   # harvest + dead discards
  v <- cohort_matrix(args$Growth_matrix, args$recruit_dist, surv, args$Amax)
  w <- cbind(N = 1, biomass = args$Wt_bins, harvest = vh * U,
             yield = args$Wt_bins * vh * U, dead_discards = (vcap - vh) * U * D)
  by_age <- data.frame(age = seq_len(args$Amax),
                       sapply(colnames(w), function(k) as.vector(v %*% w[, k])))
  by_len <- data.frame(length = args$bin_midpoints,
                       sapply(colnames(w), function(k) colSums(v) * w[, k]))
  list(by_age = by_age, by_length = by_len)
}

#' Fish per recruit that reach lengths of interest
#'
#' The expected number of fish per recruit that ever reach each length,
#' under the fishing in \code{args}: the cohort is followed through every
#' age, and fish are counted the first year they are at or above the length
#' (fish in a bin that straddles it count for the share of the bin above
#' it). This is the length-structured counterpart of the \code{nAt} outputs
#' of \code{rFAMS::yprBH_MinLL()}, with growth variation: some fish reach a
#' length their cohort's mean never does.
#'
#' @param args A list of \code{\link{run_population_simulation}} arguments.
#' @param lengths Lengths of interest (mm).
#' @return A data.frame with \code{length} and \code{n_reach} (per recruit).
#' @export
length_reach <- function(args, lengths) {
  rel  <- if (is.null(args$release_legal)) 0 else args$release_legal
  vh   <- args$Vulharv_bins * (1 - release_share(args$bin_midpoints, rel, args$release_length))
  vcap <- args$Vulcap_bins
  U <- args$U; D <- args$DisMort
  surv <- args$S_bins * (1 - vh * U - (vcap - vh) * U * D)   # harvest + dead discards
  mids <- args$bin_midpoints
  w    <- if (length(mids) > 1) mids[2] - mids[1] else 1
  G <- args$Growth_matrix
  n_reach <- vapply(lengths, function(L) {
    above <- pmin(1, pmax(0, (mids + w / 2 - L) / w))   # share of each bin at or above L
    u <- args$recruit_dist                              # fish not yet at L
    total <- 0
    for (a in seq_len(args$Amax)) {
      total <- total + sum(u * above)
      u <- u * (1 - above)
      if (a < args$Amax) {
        Ga <- if (length(dim(G)) == 3L) G[, , a] else G
        u <- as.vector((u * surv) %*% Ga)
      }
    }
    total
  }, numeric(1))
  data.frame(length = lengths, n_reach = n_reach)
}

#' Years open to harvest before fish reach lengths of interest
#'
#' The mean number of years a fish spends at harvestable lengths before it
#' first reaches each length, over all the fish that reach it. A recruit is
#' followed through the growth matrix with natural mortality only; each year
#' it adds its harvest vulnerability at its length (0 to 1, from the
#' regulation) to its count, and it leaves the count the year it first
#' reaches the length (fish in a bin that straddles the length count for the
#' share of the bin at or above it). The result depends on the regulation
#' and growth only, not on the exploitation rate, voluntary release or
#' discard mortality, so it measures how long a regulation leaves fish open
#' to harvest on their way to a length.
#'
#' @param args A list of \code{\link{run_population_simulation}} arguments
#'   (\code{bin_midpoints}, \code{Growth_matrix}, \code{recruit_dist},
#'   \code{Vulharv_bins} and \code{S_bins} are used).
#' @param lengths Lengths of interest (mm).
#' @return A data.frame with \code{length}, \code{years} (mean years open to
#'   harvest before reaching the length, \code{NA} if no fish reach it) and
#'   \code{reach} (share of recruits that reach the length with natural
#'   mortality only).
#' @export
harvest_exposure <- function(args, lengths) {
  G    <- args$Growth_matrix
  mids <- args$bin_midpoints
  w    <- if (length(mids) > 1) mids[2] - mids[1] else 1
  n_ages <- if (length(dim(G)) == 3L) dim(G)[3] else args$Amax
  out <- t(vapply(lengths, function(L) {
    f <- pmin(1, pmax(0, (mids + w / 2 - L) / w))   # share of each bin at or past L
    n <- args$recruit_dist; e <- rep(0, length(n))  # fish, and their years open to harvest
    reached <- sum(n * f); years <- 0; n <- n * (1 - f)
    for (a in seq_len(n_ages)) {
      Ga <- if (length(dim(G)) == 3L) G[, , a] else G
      e <- e + args$Vulharv_bins * n
      n <- n * args$S_bins; e <- e * args$S_bins
      n <- as.vector(n %*% Ga); e <- as.vector(e %*% Ga)
      reached <- reached + sum(n * f); years <- years + sum(e * f)
      n <- n * (1 - f); e <- e * (1 - f)
    }
    c(years = if (reached > 0) years / reached else NA_real_, reach = reached)
  }, numeric(2)))
  data.frame(length = lengths, years = out[, "years"], reach = out[, "reach"])
}

#' Outputs over a grid of minimum length limits and exploitation rates
#'
#' Runs \code{\link{run_population_simulation}} for every combination of
#' minimum length limit and exploitation rate for a species preset, the
#' regSim counterpart of the yield isopleths of \code{rFAMS::yprBH_MinLL()},
#' for every output regSim reports. With \code{rec_cv = 0} (default) the runs
#' are deterministic; with \code{rec_cv > 0} and \code{nsim > 1} the result
#' also has \code{P_SPR_below}, the share of replicates with SPR below
#' \code{spr_limit}.
#'
#' @param species,growth Species and growth preset.
#' @param min_lengths Minimum length limits (mm); 0 is no limit.
#' @param U_values Exploitation rates.
#' @param spr_limit SPR level for the risk output (default 0.3).
#' @param ... Passed to \code{\link{preset_inputs}} (for example
#'   \code{DisMort}, \code{rec_cv}, \code{nsim}, \code{enable_ddr}).
#' @param progress_fn Optional \code{function(i, n)} called after each limit.
#' @return A data.frame with \code{min_length}, \code{U}, and the mean of
#'   every \code{sim_df} output over replicates (plus \code{P_SPR_below}).
#' @export
length_limit_grid <- function(species, growth = "moderate", min_lengths,
                              U_values = seq(0, 0.9, by = 0.05), spr_limit = 0.3, ...,
                              progress_fn = NULL) {
  out <- vector("list", length(min_lengths))
  for (i in seq_along(min_lengths)) {
    args <- preset_inputs(species, growth, Harvlim = min_lengths[i], ...)
    rows <- lapply(U_values, function(u) {
      a <- args; a$U <- u
      df <- do.call(run_population_simulation, a)$sim_df
      num <- vapply(df, is.numeric, TRUE)
      m <- as.data.frame(lapply(df[num], function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)))
      m$P_SPR_below <- mean(df$SPR < spr_limit)
      cbind(data.frame(min_length = min_lengths[i], U = u), m[setdiff(names(m), "sim")])
    })
    out[[i]] <- do.call(rbind, rows)
    if (!is.null(progress_fn)) progress_fn(i, length(min_lengths))
  }
  do.call(rbind, out)
}

#' Equilibrium outputs for many length limits and exploitation rates at once
#'
#' SPR, YPR, B/B0, MPR, TPR and PSD for every combination of harvest curve
#' (one per length limit) and exploitation rate, with constant recruitment and
#' one set of growth, mortality and capture settings. Without density
#' dependence the population is one cohort summed over ages, so every
#' combination is followed through its ages together, and the outputs equal
#' those of \code{\link{run_population_simulation}} with \code{rec_cv = 0}.
#' With density-dependent recruitment or growth, or a \code{Ymax} too short to
#' reach equilibrium, each combination is run with that function instead.
#'
#' @param args A list of \code{\link{run_population_simulation}} arguments;
#'   \code{U} and \code{Vulharv_bins} are replaced by the grid's, and
#'   recruitment is constant.
#' @param min_lengths Length limits (mm), used to label the rows.
#' @param Vulharv A list with the harvest curve (\code{Vulharv_bins} from
#'   \code{\link{make_vulnerability_curves}}) for each length limit.
#' @param U_values Exploitation rates.
#' @param progress_fn Optional \code{function(i, n)} called after each limit
#'   when the combinations are run one at a time.
#' @return A data.frame with \code{min_length}, \code{U}, \code{SPR},
#'   \code{YPR}, \code{BB0}, \code{MPR}, \code{TPR} and \code{PSD}.
#' @export
equilibrium_grid <- function(args, min_lengths, Vulharv,
                             U_values = seq(0, 0.9, by = 0.05), progress_fn = NULL) {
  if (!is.list(Vulharv) || length(Vulharv) != length(min_lengths))
    stop("Vulharv must be a list with one harvest curve for each of min_lengths.")
  args$rec_cv <- 0
  args$nsim   <- 1
  args$collect_full_output <- FALSE
  args$rec_pattern <- args$change_year <- args$regulation2 <- NULL
  n_lim <- length(min_lengths)
  n_U   <- length(U_values)
  Amax  <- args$Amax
  Ymax  <- args$Ymax
  # Every fish alive in the final 50 years must have been recruited after the
  # unfished burn-in, as in run_population_simulation()
  burn  <- min(Ymax, Amax + 20)
  start <- min(burn + 1, Ymax)
  equilibrium <- !isTRUE(args$enable_ddr) && !isTRUE(args$enable_ddg) &&
    max(start, Ymax - 49) - Amax + 1 >= start
  if (!equilibrium) {
    rows <- vector("list", n_lim)
    for (i in seq_len(n_lim)) {
      args$Vulharv_bins <- Vulharv[[i]]
      rows[[i]] <- do.call(rbind, lapply(U_values, function(u) {
        args$U <- u
        df <- do.call(run_population_simulation, args)$sim_df
        cbind(min_length = min_lengths[i], U = u,
              df[c("SPR", "YPR", "BB0", "MPR", "TPR", "PSD")])
      }))
      if (!is.null(progress_fn)) progress_fn(i, n_lim)
    }
    return(do.call(rbind, rows))
  }
  # Rows are combinations (every U within each limit), columns length bins
  rel  <- if (is.null(args$release_legal)) 0 else args$release_legal
  keep <- 1 - release_share(args$bin_midpoints, rel, args$release_length)
  U    <- rep(U_values, times = n_lim)
  vh   <- do.call(rbind, lapply(Vulharv, function(v) v * keep))
  vh   <- vh[rep(seq_len(n_lim), each = n_U), , drop = FALSE]
  n    <- nrow(vh)
  by_bin    <- function(x) rep(x, each = n)
  harvested <- vh * U
  discards  <- (by_bin(args$Vulcap_bins) - vh) * U * args$DisMort
  fished    <- 1 - harvested - discards          # share left after fishing
  surv      <- by_bin(args$S_bins) * fished
  v <- N <- matrix(by_bin(args$recruit_dist), n)
  for (a in seq_len(Amax - 1L)) {
    G <- args$Growth_matrix
    if (length(dim(G)) == 3L) G <- G[, , a]
    v <- (v * surv) %*% G
    N <- N + v
  }
  Ro <- args$Ro
  N0 <- colSums(cohort_matrix(args$Growth_matrix, args$recruit_dist, args$S_bins, Amax))
  per_recruit <- function(w) if (is.null(w)) rep(NA_real_, n) else as.vector(N %*% w)
  stock <- if (is.null(args$stockvul_bins)) rep(1, ncol(N)) else args$stockvul_bins
  data.frame(
    min_length = rep(min_lengths, each = n_U), U = U,
    SPR = rowSums(N * fished * by_bin(args$Fec_bins)) / sum(N0 * args$Fec_bins),
    YPR = rowSums(N * harvested * by_bin(args$Wt_bins)),
    BB0 = per_recruit(args$Wt_bins) / sum(N0 * args$Wt_bins),
    MPR = 100 * per_recruit(args$trophyvul_bins),
    TPR = 100 * per_recruit(args$trophy_bins),
    PSD = Ro * per_recruit(args$quality_bins) / pmax(1, Ro * per_recruit(stock)))
}

#' Years to reach a new level after a change
#'
#' Years after a change until a yearly series stays within \code{tol} of its
#' new level (the mean of its last \code{n_last} years), as a measure of how
#' long a regulation change takes to show its full effect.
#'
#' @param x Yearly values (for example the mean across replicates of
#'   \code{all_YPR} from a run with \code{change_year}).
#' @param from Index of the first year under the new regulation.
#' @param tol Relative tolerance (default 0.05, within 5\%).
#' @param n_last Years at the end that define the new level (default 20).
#' @return The number of years from \code{from} until the series stays
#'   within \code{tol} of the new level (0 if it is there at once), or
#'   \code{NA} if it never settles.
#' @export
transition_years <- function(x, from, tol = 0.05, n_last = 20) {
  n <- length(x)
  if (from > n) return(NA_integer_)
  level <- mean(x[max(from, n - n_last + 1L):n])
  off <- abs(x[from:n] - level) > tol * abs(level)
  if (!any(off)) return(0L)
  last_off <- max(which(off))
  if (last_off >= length(off)) return(NA_integer_)
  as.integer(last_off)
}
