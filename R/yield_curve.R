#' Generate an equilibrium yield curve across exploitation rates
#'
#' Sweeps a set of exploitation rates, running
#' \code{\link{run_population_simulation}} at each and aggregating the replicate
#' results into per-rate means and standard deviations for every output in
#' \code{\link{metric_info}}, plus equilibrium recruitment and total yield.
#'
#' @param bin_midpoints,length_bins Length-bin midpoints and edges (mm).
#' @param Growth_matrix,recruit_dist Outputs of \code{\link{make_growth_matrix}}.
#' @param Vulcap_bins,Vulharv_bins,trophyvul_bins,Fec_bins,Wt_bins,S_bins
#'   Per-bin arrays from \code{\link{make_vulnerability_curves}}.
#' @param Amax Maximum age class (years).
#' @param Ymax Number of years to simulate per rate.
#' @param Ro Unfished recruitment (number of age-1 fish).
#' @param rec_cv Recruitment coefficient of variation.
#' @param DisMort Discard (release) mortality rate.
#' @param nsim Number of stochastic replicates per rate.
#' @param U_values Numeric vector of exploitation rates to evaluate. Defaults to
#'   \code{seq(0, 1, by = 0.1)}.
#' @param enable_ddr,steepness,enable_depensation Recruitment options passed
#'   through to \code{\link{run_population_simulation}}.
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
#' @param progress_fn Optional \code{function(u_idx, n_points)} called once per
#'   exploitation rate (e.g. to drive a Shiny progress bar).
#' @param release_legal,release_length,sr_model,rec_rho,rec_pattern Voluntary release,
#'   stock-recruitment curve, recruitment autocorrelation and recruitment
#'   pattern, passed to \code{\link{run_population_simulation}}.
#'
#' @return A data.frame with one row per exploitation rate and columns
#'   \code{U}; \code{<metric>_mean}, \code{<metric>_sd} and \code{<metric>_n}
#'   (replicates with a value) for each output in \code{\link{metric_info}}
#'   (mean and sd are \code{NA} and n is 0 when no replicate has a value);
#'   and mean and sd of recruitment and total yield. Total yield is yearly
#'   harvest (kg): YPR, which is per unfished recruit, times \code{Ro}.
#' @importFrom stats sd
#' @export
run_yield_curve <- function(bin_midpoints, length_bins,
                            Growth_matrix, recruit_dist,
                            Vulcap_bins, Vulharv_bins, trophyvul_bins,
                            Fec_bins, Wt_bins, S_bins,
                            Amax, Ymax,
                            Ro, rec_cv, DisMort, nsim,
                            U_values          = seq(0, 1, by = 0.1),
                            enable_ddr        = FALSE,
                            steepness         = 0.7,
                            enable_depensation = FALSE,
                            enable_ddg         = FALSE,
                            ddg_tau            = 1.11,
                            mean_length_at_age = NULL,
                            vbk                = NULL,
                            progress_fn       = NULL,
                            stockvul_bins      = NULL,
                            trophy_bins        = NULL,
                            quality_bins       = NULL,
                            preferred_bins     = NULL,
                            rsd_bins           = NULL,
                            length_ref         = NULL,
                            release_legal      = 0,
                            release_length     = NULL,
                            sr_model           = "bevholt",
                            rec_rho            = 0,
                            rec_pattern        = NULL) {
  n_points <- length(U_values)
  metrics  <- metric_info()$metric
  rows     <- vector("list", n_points)

  for (u_idx in seq_len(n_points)) {
    if (!is.null(progress_fn)) progress_fn(u_idx, n_points)

    sim_out <- run_population_simulation(
      bin_midpoints  = bin_midpoints,    length_bins   = length_bins,
      Growth_matrix  = Growth_matrix,    recruit_dist  = recruit_dist,
      Vulcap_bins    = Vulcap_bins,      Vulharv_bins  = Vulharv_bins,
      trophyvul_bins = trophyvul_bins,   stockvul_bins = stockvul_bins,   Fec_bins      = Fec_bins,
      trophy_bins    = trophy_bins,      quality_bins  = quality_bins,
      preferred_bins = preferred_bins,   rsd_bins      = rsd_bins,
      length_ref     = length_ref,
      Wt_bins        = Wt_bins,          S_bins        = S_bins,
      Amax = Amax, Ymax = Ymax,
      Ro = Ro, rec_cv = rec_cv,
      U = U_values[u_idx], DisMort = DisMort,
      nsim = nsim,
      enable_ddr         = enable_ddr,
      steepness          = steepness,
      enable_depensation = enable_depensation,
      enable_ddg         = enable_ddg,
      ddg_tau            = ddg_tau,
      mean_length_at_age = mean_length_at_age,
      vbk                = vbk,
      collect_full_output = FALSE,
      release_legal      = release_legal,
      release_length     = release_length,
      sr_model           = sr_model,
      rec_rho            = rec_rho,
      rec_pattern        = rec_pattern
    )

    df  <- sim_out$sim_df
    row <- list(U = U_values[u_idx])
    for (m in metrics) {
      x  <- df[[m]]
      ok <- any(!is.na(x))
      row[[paste0(m, "_mean")]] <- if (ok) mean(x, na.rm = TRUE) else NA_real_
      row[[paste0(m, "_sd")]]   <- if (ok) sd(x,   na.rm = TRUE) else NA_real_
      row[[paste0(m, "_n")]]    <- sum(!is.na(x))
    }
    # YPR is per unfished recruit (regSim 0.3.0), so yearly harvest is YPR
    # times Ro; lost recruitment is already in YPR.
    total_yield_vals     <- df$YPR * df$Ro
    row$Recruit_mean     <- mean(df$Recruit, na.rm = TRUE)
    row$Recruit_sd       <- sd(df$Recruit,   na.rm = TRUE)
    row$TotalYield_mean  <- mean(total_yield_vals, na.rm = TRUE)
    row$TotalYield_sd    <- sd(total_yield_vals,   na.rm = TRUE)
    rows[[u_idx]] <- as.data.frame(row)
  }
  do.call(rbind, rows)
}


#' Locate maximum sustainable yield on a yield curve
#'
#' Finds the exploitation rate that maximises mean total yield on a curve
#' produced by \code{\link{run_yield_curve}}.
#'
#' @param curve_data A data.frame from \code{\link{run_yield_curve}} (must
#'   contain \code{U} and \code{TotalYield_mean}).
#'
#' @return A list with \code{idx} (row index of the maximum), \code{U} (the
#'   exploitation rate at MSY, as a proportion), and \code{total_yield} (the
#'   maximum mean total yield).
#' @export
compute_msy <- function(curve_data) {
  idx <- which.max(curve_data$TotalYield_mean)
  list(
    idx         = idx,
    U           = curve_data$U[idx],
    total_yield = curve_data$TotalYield_mean[idx]
  )
}
