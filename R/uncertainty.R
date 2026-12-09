#' Map an uncertainty level label to a coefficient of variation
#'
#' @param level Character: one of \code{"Off"}, \code{"Low"},
#'   \code{"Medium"}, or \code{"High"}.
#' @return Numeric CV: 0 for Off, 0.10 for Low, 0.20 for Medium, 0.30 for High.
#' @export
get_uncertainty_cv <- function(level) {
  switch(level,
    "Off"    = 0,
    "Low"    = 0.10,
    "Medium" = 0.20,
    "High"   = 0.30,
    stop(paste("Unknown uncertainty level:", level), call. = FALSE)
  )
}


#' Sample mortality parameters with CV-based uncertainty
#'
#' Draws \code{n} parameter sets by adding CV-based noise around the
#' point estimates. \code{nat_mort} is sampled from a lognormal distribution
#' (ensuring positive values). \code{U} and \code{DisMort} are sampled from
#' a beta distribution (ensuring values stay in [0, 1]).
#'
#' @param nat_mort Natural mortality point estimate (positive numeric).
#' @param U Exploitation rate point estimate (in [0, 1]).
#' @param DisMort Discard mortality rate point estimate (in [0, 1]).
#' @param cv Coefficient of variation (non-negative numeric). When \code{0},
#'   all columns equal the point estimates exactly.
#' @param n Number of parameter sets to draw.
#'
#' @return A data.frame with \code{n} rows and columns
#'   \code{nat_mort}, \code{U}, \code{DisMort}.
#' @importFrom stats rlnorm rbeta rnorm
#' @export
sample_mortality_parameters <- function(nat_mort, U, DisMort, cv, n) {
  if (cv <= 0) {
    return(data.frame(
      nat_mort = rep(nat_mort, n),
      U        = rep(U,        n),
      DisMort  = rep(DisMort,  n)
    ))
  }

  sigma_m     <- sqrt(log(cv^2 + 1))
  nm_samples  <- rlnorm(n, meanlog = log(nat_mort) - sigma_m^2 / 2, sdlog = sigma_m)

  data.frame(
    nat_mort = nm_samples,
    U        = .sample_bounded(U,       cv, n),
    DisMort  = .sample_bounded(DisMort, cv, n)
  )
}

# Beta sampling for [0,1]-bounded parameters; clips to normal as fallback
# when the requested CV exceeds what the beta can represent at that mean.
.sample_bounded <- function(mu, cv, n) {
  if (mu <= 0) return(rep(0, n))
  if (mu >= 1) return(rep(1, n))
  phi <- (1 - mu) / (cv^2 * mu) - 1
  if (phi > 0) {
    return(rbeta(n, mu * phi, (1 - mu) * phi))
  }
  pmax(0, pmin(1, rnorm(n, mu, cv * mu)))
}


#' Run the population simulation across sampled parameter sets
#'
#' Draws \code{nsim} parameter sets via
#' \code{\link{sample_mortality_parameters}} and runs \code{nsim_inner}
#' recruitment replicates per set, returning the per-set mean of each metric.
#' Averaging over a few inner replicates stabilises each parameter set's
#' estimate so the spread across the returned rows reflects parameter
#' uncertainty rather than recruitment noise. The returned data.frame is
#' suitable for \code{\link{summarize_uncertainty_results}} and for plotting
#' the parameter-uncertainty distribution directly.
#'
#' @param nat_mort,U,DisMort Point estimates for natural mortality, exploitation
#'   rate, and discard mortality.
#' @param cv Coefficient of variation passed to
#'   \code{\link{sample_mortality_parameters}}.
#' @param nsim Number of parameter sets to draw.
#' @param bin_midpoints,length_bins Length-bin midpoints and edges (mm).
#' @param Growth_matrix,recruit_dist Outputs of
#'   \code{\link{make_growth_matrix}}.
#' @param Vulcap_bins,Vulharv_bins,trophyvul_bins,Fec_bins,Wt_bins
#'   Per-bin arrays from \code{\link{make_vulnerability_curves}}.
#' @param M_bins Per-bin instantaneous natural mortality array from
#'   \code{\link{make_vulnerability_curves}}. Used to rescale survival for
#'   each sampled \code{nat_mort} value.
#' @param Amax Maximum age class (years).
#' @param Ymax Years to simulate.
#' @param Ro,rec_cv Unfished recruitment and recruitment CV.
#' @param nsim_inner Number of recruitment replicates averaged per parameter
#'   set (default 5). Higher values give more stable per-set estimates at a
#'   proportional compute cost.
#' @param enable_ddr,steepness,enable_depensation Passed through to
#'   \code{\link{run_population_simulation}}.
#' @param enable_ddg,ddg_tau,mean_length_at_age,vbk Experimental
#'   density-dependent growth, passed through to
#'   \code{\link{run_population_simulation}}.
#' @param stockvul_bins Stock-size curve passed to
#'   \code{\link{run_population_simulation}} (denominator of proportion
#'   memorable).
#' @param trophy_bins Trophy-size share passed to
#'   \code{\link{run_population_simulation}}; \code{NULL} gives \code{NA} TPR.
#' @param quality_bins Quality-size share passed to
#'   \code{\link{run_population_simulation}}; \code{NULL} gives \code{NA} PSD
#'   and QPR.
#' @param preferred_bins,rsd_bins,length_ref Passed to
#'   \code{\link{run_population_simulation}}; \code{NULL} gives \code{NA} for
#'   the outputs that need them.
#' @param progress_fn Optional \code{function(k, n)} for progress reporting.
#'
#' @return A data.frame with \code{nsim} rows: one column per output in
#'   \code{\link{metric_info}} (the mean over the inner replicates, \code{NA}
#'   when it has no value), then \code{nat_mort}, \code{U}, \code{DisMort}.
#' @export
run_uncertainty_simulation <- function(nat_mort, U, DisMort, cv, nsim,
                                       bin_midpoints, length_bins,
                                       Growth_matrix, recruit_dist,
                                       Vulcap_bins, Vulharv_bins,
                                       trophyvul_bins, Fec_bins, Wt_bins,
                                       M_bins,
                                       Amax, Ymax, Ro, rec_cv,
                                       nsim_inner         = 5L,
                                       enable_ddr         = FALSE,
                                       steepness          = 0.7,
                                       enable_depensation = FALSE,
                                       enable_ddg         = FALSE,
                                       ddg_tau            = 1.11,
                                       mean_length_at_age = NULL,
                                       vbk                = NULL,
                                       progress_fn        = NULL,
                                       stockvul_bins      = NULL,
                                       trophy_bins        = NULL,
                                       quality_bins       = NULL,
                                       preferred_bins     = NULL,
                                       rsd_bins           = NULL,
                                       length_ref         = NULL) {
  params  <- sample_mortality_parameters(nat_mort, U, DisMort, cv, nsim)
  results <- vector("list", nsim)
  metrics <- metric_info()$metric

  for (k in seq_len(nsim)) {
    if (!is.null(progress_fn)) progress_fn(k, nsim)

    p        <- params[k, ]
    # M_bins = nat_mort * size-class multiplier; rescale proportionally
    S_bins_k <- exp(-M_bins * (p$nat_mort / nat_mort))

    sim_k <- run_population_simulation(
      bin_midpoints  = bin_midpoints,   length_bins   = length_bins,
      Growth_matrix  = Growth_matrix,   recruit_dist  = recruit_dist,
      Vulcap_bins    = Vulcap_bins,     Vulharv_bins  = Vulharv_bins,
      trophyvul_bins = trophyvul_bins,   stockvul_bins = stockvul_bins,  Fec_bins      = Fec_bins,
      trophy_bins    = trophy_bins,     quality_bins  = quality_bins,
      preferred_bins = preferred_bins,  rsd_bins      = rsd_bins,
      length_ref     = length_ref,
      Wt_bins        = Wt_bins,         S_bins        = S_bins_k,
      Amax           = Amax,            Ymax          = Ymax,
      Ro             = Ro,              rec_cv        = rec_cv,
      U              = p$U,             DisMort       = p$DisMort,
      nsim           = nsim_inner,
      enable_ddr         = enable_ddr,
      steepness          = steepness,
      enable_depensation = enable_depensation,
      enable_ddg         = enable_ddg,
      ddg_tau            = ddg_tau,
      mean_length_at_age = mean_length_at_age,
      vbk                = vbk,
      collect_full_output = FALSE
    )

    # Average the inner recruitment replicates into one stable per-set
    # estimate of every output (NA when no inner replicate has a value)
    df_k <- sim_k$sim_df
    vals <- lapply(stats::setNames(metrics, metrics), function(m) {
      x <- df_k[[m]]
      if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
    })
    results[[k]] <- data.frame(vals, nat_mort = p$nat_mort, U = p$U,
                               DisMort = p$DisMort, check.names = FALSE)
  }

  do.call(rbind, results)
}


#' Sample growth parameters with CV-based uncertainty
#'
#' Draws \code{n} parameter sets by adding CV-based lognormal noise around the
#' von Bertalanffy point estimates. Both \code{Linf} and \code{vbk} are sampled
#' from mean-preserving lognormal distributions (ensuring positive values).
#' \code{t0} is treated as fixed because it shifts the age-at-zero intercept
#' and has little effect on growth trajectory compared to Linf and K.
#'
#' @param Linf L-infinity point estimate (positive numeric, mm).
#' @param vbk von Bertalanffy K point estimate (positive numeric, yr\eqn{^{-1}}).
#' @param cv Coefficient of variation (non-negative numeric). When \code{0},
#'   all columns equal the point estimates exactly.
#' @param n Number of parameter sets to draw.
#'
#' @return A data.frame with \code{n} rows and columns \code{Linf}, \code{vbk}.
#' @importFrom stats rlnorm
#' @export
sample_growth_parameters <- function(Linf, vbk, cv, n) {
  if (cv <= 0) {
    return(data.frame(Linf = rep(Linf, n), vbk = rep(vbk, n)))
  }
  sigma <- sqrt(log(cv^2 + 1))
  # Single growth-vigor factor that keeps L∞ × K at its nominal value: L∞ and K
  # are negatively correlated among populations (Helser and Lai 2004).
  # phi > 1 → bigger/slower fish; phi < 1 → smaller/faster fish.
  phi <- rlnorm(n, meanlog = -sigma^2 / 2, sdlog = sigma)  # mean(phi) = 1
  data.frame(
    Linf = Linf * phi,
    vbk  = vbk  / phi
  )
}


#' Summarise parameter-uncertainty trajectories into per-year quantile bands
#'
#' Pools the full per-year time-series matrices from every parameter draw and
#' computes a per-year median and 95\% quantile band for each metric. Unlike
#' \code{\link{summarize_uncertainty_results}} (which collapses each draw to a
#' single equilibrium scalar), this retains the year dimension so the band can
#' be drawn as a ribbon that varies through burn-in and equilibrium.
#'
#' Each input list holds one \code{Ymax x nsim_inner} matrix per parameter draw
#' (the \code{all_*} output of \code{\link{run_population_simulation}} run with
#' \code{collect_full_output = TRUE}). All columns are pooled across parameter
#' draws \emph{and} recruitment replicates, so the resulting band reflects
#' combined parameter + recruitment uncertainty.
#'
#' @param ypr_list,spr_list,psdm_list,egg_list Lists of \code{Ymax x nsim_inner}
#'   matrices, one element per parameter draw.
#' @param Ymax Number of years simulated.
#' @param mpr_list Optional list of \code{all_MPR} matrices, one per parameter
#'   draw; when given, \code{MPR_*} columns are added.
#' @param tpr_list Optional list of \code{all_TPR} matrices, one per parameter
#'   draw; when given, \code{TPR_*} columns are added.
#' @param psd_list,qpr_list Optional lists of \code{all_PSD} and
#'   \code{all_QPR} matrices, one per parameter draw; when given,
#'   \code{PSD_*} and \code{QPR_*} columns are added.
#'
#' @return A data.frame with one row per year and \code{median}/\code{lower}/
#'   \code{upper} columns for each metric (\code{YPR_*}, \code{SPR_*},
#'   \code{PSDM_*}, \code{EggProd_*}, and \code{MPR_*}, \code{TPR_*},
#'   \code{PSD_*} and \code{QPR_*} when those lists are given).
#' @importFrom stats median quantile
#' @export
summarize_uncertainty_timeseries <- function(ypr_list, spr_list, psdm_list,
                                             egg_list, Ymax, mpr_list = NULL,
                                             tpr_list = NULL, psd_list = NULL,
                                             qpr_list = NULL) {
  band <- function(mat_list) {
    pooled <- do.call(cbind, mat_list)  # Ymax x (ndraws * nsim_inner)
    list(
      med   = apply(pooled, 1, median,   na.rm = TRUE),
      lower = apply(pooled, 1, quantile, probs = 0.025, na.rm = TRUE),
      upper = apply(pooled, 1, quantile, probs = 0.975, na.rm = TRUE)
    )
  }
  y <- band(ypr_list); s <- band(spr_list)
  p <- band(psdm_list); e <- band(egg_list)
  out <- data.frame(
    Year          = seq_len(Ymax),
    YPR_med       = y$med, YPR_lower     = y$lower, YPR_upper     = y$upper,
    SPR_med       = s$med, SPR_lower     = s$lower, SPR_upper     = s$upper,
    PSDM_med      = p$med, PSDM_lower    = p$lower, PSDM_upper    = p$upper,
    EggProd_med   = e$med, EggProd_lower = e$lower, EggProd_upper = e$upper,
    row.names     = NULL
  )
  if (!is.null(mpr_list)) {
    m <- band(mpr_list)
    out$MPR_med <- m$med; out$MPR_lower <- m$lower; out$MPR_upper <- m$upper
  }
  if (!is.null(tpr_list)) {
    t <- band(tpr_list)
    out$TPR_med <- t$med; out$TPR_lower <- t$lower; out$TPR_upper <- t$upper
  }
  if (!is.null(psd_list)) {
    q <- band(psd_list)
    out$PSD_med <- q$med; out$PSD_lower <- q$lower; out$PSD_upper <- q$upper
  }
  if (!is.null(qpr_list)) {
    r <- band(qpr_list)
    out$QPR_med <- r$med; out$QPR_lower <- r$lower; out$QPR_upper <- r$upper
  }
  out
}


#' Summarise uncertainty simulation results
#'
#' Computes the median, 2.5th, and 97.5th percentiles for each key metric
#' across the draws from \code{\link{run_uncertainty_simulation}}.
#'
#' @param results_df Data.frame returned by
#'   \code{\link{run_uncertainty_simulation}}.
#'
#' @return A data.frame with one row per metric and columns
#'   \code{metric}, \code{median}, \code{lower95}, \code{upper95}.
#' @importFrom stats median quantile
#' @export
summarize_uncertainty_results <- function(results_df) {
  # Outputs in display order; those that are all NA (for example TPR, PSD and
  # QPR when no trophy or quality length was given) are left out.
  metrics <- intersect(setdiff(metric_info()$metric, "MeanLengthHarvested"),
                       names(results_df))
  metrics <- metrics[vapply(metrics, function(m) any(!is.na(results_df[[m]])), logical(1))]
  rows <- lapply(metrics, function(m) {
    x <- results_df[[m]]
    data.frame(
      metric  = m,
      median  = median(x,          na.rm = TRUE),
      lower95 = quantile(x, 0.025, na.rm = TRUE),
      upper95 = quantile(x, 0.975, na.rm = TRUE),
      row.names = NULL
    )
  })
  # Restrict MeanLengthHarvested to draws where harvest actually occurred;
  # zero-YPR draws have undefined mean length (no fish were harvested).
  mln <- results_df$MeanLengthHarvested[results_df$YPR > 0]
  rows <- c(rows, list(data.frame(
    metric  = "MeanLengthHarvested",
    median  = median(mln,          na.rm = TRUE),
    lower95 = quantile(mln, 0.025, na.rm = TRUE),
    upper95 = quantile(mln, 0.975, na.rm = TRUE),
    row.names = NULL
  )))
  do.call(rbind, rows)
}
