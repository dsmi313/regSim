#' Outputs reported by the simulation
#'
#' One row per output column of \code{sim_df} from
#' \code{\link{run_population_simulation}}, in display order: its label, the
#' group the app shows it in, what it measures, and any published reference
#' value.
#'
#' Groups: \code{"core"} (shown by default), \code{"size"} (more size
#' structure), \code{"indicator"} (length-based indicators from data-limited
#' marine assessment, computed on the harvest: Froese 2004; Cope and Punt
#' 2009; ICES 2015), \code{"catch"} (angler catch per recruit, after the
#' objectives in Ahrens et al. 2020), and \code{"cv"} (the year-to-year
#' coefficient of variation of an output over the final 50 years; column
#' \code{cv_of} names the output). Reference values are published rules of
#' thumb, mostly from marine stocks, and are shown for comparison only.
#'
#' @return A data.frame with columns \code{metric}, \code{label},
#'   \code{group}, \code{description}, \code{reference}, \code{source},
#'   \code{cv_of}.
#' @export
metric_info <- function() {
  m <- function(metric, label, group, description, reference = "", source = "")
    data.frame(metric, label, group, description, reference, source)
  out <- rbind(
    m("YPR",  "YPR (kg)", "core", "Harvest weight per unfished recruit (kg)"),
    m("SPR",  "SPR",      "core", "Egg production relative to the unfished level",
      "0.30 is a common warning level"),
    m("BB0",  "B/B0",     "core", "Biomass of all fish relative to the unfished level"),
    m("PSD",  "PSD",      "core", "Quality-size fish as a share of stock-size fish",
      source = "Gabelhouse (1984)"),
    m("PSDP", "PSD-P", "size", "Preferred-size fish as a share of stock-size fish",
      source = "Gabelhouse (1984)"),
    m("PSDM", "PSD-M", "size", "Memorable-size fish as a share of stock-size fish",
      source = "Gabelhouse (1984)"),
    m("PSDT", "PSD-T", "size", "Trophy-size fish as a share of stock-size fish",
      source = "Gabelhouse (1984)"),
    m("PSD_SQ", "PSD S-Q", "size", "Stock- to quality-size fish as a share of stock-size fish",
      source = "Gabelhouse and Willis (1986)"),
    m("PSD_QP", "PSD Q-P", "size", "Quality- to preferred-size fish as a share of stock-size fish",
      source = "Gabelhouse and Willis (1986)"),
    m("PSD_PM", "PSD P-M", "size", "Preferred- to memorable-size fish as a share of stock-size fish",
      source = "Gabelhouse and Willis (1986)"),
    m("PSD_MT", "PSD M-T", "size", "Memorable- to trophy-size fish as a share of stock-size fish",
      source = "Gabelhouse and Willis (1986)"),
    m("RSDX", "RSD at chosen length", "size",
      "Fish at or above a chosen length (such as a length limit) as a share of stock-size fish",
      source = "Isermann (2007)"),
    m("QPR",  "QPR",   "size", "Quality-size fish in the population per 100 recruits"),
    m("PPR",  "PPR",   "size", "Preferred-size fish in the population per 100 recruits"),
    m("MPR",  "MPR",      "core", "Memorable-size fish in the population per 100 recruits"),
    m("TPR",  "TPR",      "core", "Trophy-size fish in the population per 100 recruits"),
    m("MeanLengthHarvested", "Mean length harvested (mm)", "size",
      "Mean length of harvested fish (mm)"),
    m("Ueff", "Exploitation rate (U)", "catch",
      "Legal fish harvested as a share of the legal fish anglers could catch (before voluntary release): U0 x (1 - release) for fully vulnerable legal fish, U0 being the capture rate"),
    m("HPR",  "Harvested per 100 recruits", "catch", "Fish harvested per 100 recruits"),
    m("CPR",  "Caught per 100 recruits", "catch",
      "Fish caught, harvested or released, per 100 recruits", source = "Ahrens et al. (2020)"),
    m("MCPR", "Memorable caught per 100 recruits", "catch",
      "Memorable-size fish caught, harvested or released, per 100 recruits"),
    m("TCPR", "Trophy caught per 100 recruits", "catch",
      "Trophy-size fish caught, harvested or released, per 100 recruits",
      source = "Ahrens et al. (2020)"),
    m("DPR",  "Dead discards per 100 recruits", "catch",
      "Released fish that die per 100 recruits"),
    m("Pmat",  "Pmat",  "indicator", "Share of harvested fish at or above maturity length",
      "1 (target)", "Froese (2004)"),
    m("Popt",  "Popt",  "indicator", "Share of harvested fish within 10% of Lopt",
      "1 (target)", "Froese (2004)"),
    m("Pmega", "Pmega", "indicator", "Share of harvested fish longer than Lopt + 10%",
      "0 with an upper size limit; 0.3 to 0.4 without one, below 0.2 a concern",
      "Froese (2004)"),
    m("Pobj",  "Pobj",  "indicator", "Pmat + Popt + Pmega",
      "Above 1: harvest follows Froese's advice; 2: only optimal-size and larger fish",
      "Cope and Punt (2009)"),
    m("Lc_Lmat",    "Lc/Lmat",    "indicator",
      "Length at first capture (half the modal frequency of the harvest) over maturity length",
      "Above 1", "ICES (2015)"),
    m("L25_Lmat",   "L25%/Lmat",  "indicator",
      "25th percentile of harvested lengths over maturity length", "Above 1", "ICES (2015)"),
    m("Lmax5_Linf", "Lmax5%/Linf", "indicator",
      "Mean length of the longest 5% of harvested fish over L-infinity", "Above 0.8",
      "ICES (2015)"),
    m("Lmean_Lopt", "Lmean/Lopt", "indicator",
      "Mean length of harvested fish above Lc over Lopt", "About 1", "ICES (2015)"),
    m("Lmean_LFM",  "Lmean/LF=M", "indicator",
      "Mean length above Lc over 0.75 Lc + 0.25 Linf, the expected mean when fishing equals natural mortality",
      "At least 1", "ICES (2015)")
  )
  out$cv_of <- ""
  # Year-to-year CV (SD over mean of the yearly values, final 50 years) for
  # every output that has a yearly value. Isermann (2007) suggested CV in RSD
  # as a measure of size-structure stability.
  base <- out[match(cv_outputs, out$metric), ]
  cv <- data.frame(
    metric      = paste0("CV_", base$metric),
    label       = paste(sub(" \\(kg\\)", "", base$label), "year-to-year CV"),
    group       = "cv",
    description = paste0("Year-to-year coefficient of variation: ", base$description),
    reference   = "",
    source      = ifelse(base$metric %in% c("PSD", "PSDP", "PSDM", "PSDT", "RSDX"),
                         "Isermann (2007)", ""),
    cv_of       = base$metric)
  rbind(out, cv)
}

# Outputs with a year-to-year CV (CV_<name> columns of sim_df), in the order
# run_population_simulation() computes them.
cv_outputs <- c("YPR", "SPR", "PSD", "PSDP", "PSDM", "PSDT", "RSDX", "QPR",
                "PPR", "MPR", "TPR", "HPR", "CPR")

# Coefficient of variation of each column (years in rows). NA when a column's
# mean is not positive.
cv_by_column <- function(x) {
  x  <- as.matrix(x)
  n  <- nrow(x)
  mu <- colMeans(x)
  ok <- is.finite(mu) & mu > 0 & n > 1
  out <- sqrt(colSums((x - rep(mu, each = n)) ^ 2) / max(1, n - 1)) / mu
  out[!ok] <- NA_real_
  out
}

# Share of each length bin (edges in `edges`) that lies between lo and hi.
bin_share <- function(edges, lo, hi)
  pmax(0, pmin(edges[-1], hi) - pmax(edges[-length(edges)], lo)) / diff(edges)

# Length-based indicators of harvest length compositions, for every replicate
# at once. `H` is a length-bin by replicate matrix of fish harvested over the
# final years; `ref` holds Lmat, Lopt and Linf. Returns one row per replicate.
harvest_indicators <- function(H, mids, edges, ref) {
  H   <- as.matrix(H)
  out <- matrix(NA_real_, ncol(H), 9, dimnames = list(NULL, c(
    "Pmat", "Popt", "Pmega", "Pobj", "Lc_Lmat", "L25_Lmat", "Lmax5_Linf",
    "Lmean_Lopt", "Lmean_LFM")))
  tot <- colSums(H)
  ok  <- which(is.finite(tot) & tot > 0)
  if (is.null(ref) || !length(ok)) return(out)
  H   <- unname(H[, ok, drop = FALSE])
  tot <- tot[ok]
  L   <- nrow(H)
  n   <- ncol(H)
  k   <- seq_len(n)
  lower <- edges[-(L + 1L)]
  upper <- edges[-1]
  share <- function(lo, hi) colSums(H * bin_share(edges, lo, hi)) / tot
  # First bin in each column where `test` is TRUE
  first_bin <- function(test) max.col(t(test), ties.method = "first")
  # Length at cumulative share p, interpolating linearly within the bin where
  # the share is reached
  cs <- H
  for (b in seq_len(L)[-1]) cs[b, ] <- cs[b - 1L, ] + H[b, ]
  cs <- cs / rep(tot, each = L)
  length_at_share <- function(p) {
    i  <- first_bin(cs >= p - 1e-12)
    lo <- ifelse(i == 1L, 0, cs[cbind(pmax(1L, i - 1L), k)])
    edges[i] + (p - lo) / pmax(cs[cbind(i, k)] - lo, 1e-12) * (edges[i + 1L] - edges[i])
  }
  # Mean length of the fish longer than `lo` (one value per replicate),
  # assuming fish are spread evenly within a bin
  mean_above <- function(lo) {
    from <- pmax(lower, rep(lo, each = L))
    w    <- H * (pmax(0, upper - from) / diff(edges))
    colSums(w * ((from + upper) / 2)) / colSums(w)
  }
  # Froese (2004) and Cope and Punt (2009)
  Pmat  <- share(ref$Lmat, Inf)
  Popt  <- share(0.9 * ref$Lopt, 1.1 * ref$Lopt)
  Pmega <- share(1.1 * ref$Lopt, Inf)
  # ICES (2015) length-based indicators. Lc: length where the frequency first
  # reaches half its mode, interpolated between bin midpoints.
  half <- 0.5 * H[cbind(first_bin(H), k)]
  i    <- first_bin(H >= rep(half, each = L))
  prev <- pmax(1L, i - 1L)
  h0   <- H[cbind(prev, k)]
  Lc   <- ifelse(i == 1L, mids[1], mids[prev] + (half - h0) / (H[cbind(i, k)] - h0) *
                   (mids[i] - mids[prev]))
  Lmax5 <- mean_above(length_at_share(0.95))   # the longest 5%
  Lmean <- mean_above(Lc)                      # harvested fish at or above Lc
  out[ok, ] <- cbind(Pmat, Popt, Pmega, Pmat + Popt + Pmega, Lc / ref$Lmat,
                     length_at_share(0.25) / ref$Lmat, Lmax5 / ref$Linf,
                     Lmean / ref$Lopt, Lmean / (0.75 * Lc + 0.25 * ref$Linf))
  out
}

# The same indicators for one harvest length composition `h` (a named vector)
harvest_indicators_one <- function(h, mids, edges, ref)
  harvest_indicators(matrix(h, ncol = 1), mids, edges, ref)[1, ]

# Outputs computed from fish summed over the final years. `Npool` is a
# length-bin by replicate matrix of the population at the start of each year
# (as harvest is computed), summed over the final years; `Rsum` is unfished
# recruitment (Ro) times the number of those years, so the outputs are per
# unfished recruit. Returns one row per
# replicate: preferred fish per 100 recruits, effective exploitation (Ueff:
# fish harvested over the legal fish anglers could catch, `Vulharv_legal` being
# the harvest curve before voluntary release), angler catch per 100 recruits,
# and the length-based indicators of the harvest.
pooled_metrics <- function(Npool, Rsum, bin_midpoints, length_bins,
                           Vulcap_bins, Vulharv_bins, U, DisMort,
                           trophyvul_bins, trophy_bins, has_tpr,
                           preferred_bins, has_pref, length_ref,
                           Vulharv_legal = Vulharv_bins, shares = NULL) {
  Npool <- as.matrix(Npool)
  Rs    <- pmax(1, Rsum)
  per100 <- function(w) 100 * colSums(Npool * w) / Rs
  # shares: per-bin shares harvested (h), caught (c) and killed on release (r)
  # from run_population_simulation(); NULL uses the pulse-fishing shares.
  catch_w <- if (is.null(shares)) Vulcap_bins * U else shares$c
  harv_w  <- if (is.null(shares)) Vulharv_bins * U else shares$h
  legal <- colSums(Npool * Vulharv_legal)
  out <- data.frame(
    PPR  = if (has_pref) per100(preferred_bins) else NA_real_,
    Ueff = ifelse(legal > 0, colSums(Npool * harv_w) / legal, NA_real_),
    HPR  = per100(harv_w),
    CPR  = per100(catch_w),
    MCPR = per100(catch_w * trophyvul_bins),
    TCPR = if (has_tpr) per100(catch_w * trophy_bins) else NA_real_,
    DPR  = per100(if (is.null(shares)) pmax(0, Vulcap_bins - Vulharv_bins) * U * DisMort
                  else pmax(0, shares$r))
  )
  H   <- Npool * harv_w
  ind <- harvest_indicators(H, bin_midpoints, length_bins, length_ref)
  cbind(out, as.data.frame(ind))
}
