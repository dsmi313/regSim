#' Sanity-check simulation results and parameter values
#'
#' Flags biologically implausible or numerically suspect outcomes: spawning
#' potential ratio below the 0.30 overfishing threshold or above 1.0,
#' exploitation rates above 0.80, and recruitment CV above 1.5. Recruitment
#' that varies from year to year can lift a lightly fished stock's SPR above
#' 1.0 by chance, so the SPR above 1.0 check applies only to runs with
#' constant recruitment.
#'
#' @param sim_df A data.frame with at least a numeric \code{SPR} column (the
#'   \code{sim_df} element returned by \code{\link{run_population_simulation}}).
#' @param params Optional named list of parameter values to check; recognised
#'   keys are \code{U} (the exploitation rate U, the share of legal fish
#'   harvested, not the capture rate U0), \code{rec_cv}, and
#'   \code{variable_recruitment} (\code{TRUE} for a recruitment pattern,
#'   such as strong year classes). A \code{rec_cv} above 0 or
#'   \code{variable_recruitment = TRUE} skips the SPR above 1.0 check.
#'
#' @return A list with \code{pass} (logical; \code{TRUE} when no warnings were
#'   raised) and \code{warnings} (a character vector of warning messages).
#' @export
run_model_checks <- function(sim_df, params = list()) {
  warnings <- character(0)

  mean_spr <- mean(sim_df$SPR, na.rm = TRUE)

  if (!is.na(mean_spr) && mean_spr < 0.3) {
    warnings <- c(warnings, sprintf(
      "SPR = %.2f is below the 0.30 overfishing threshold. Population may be experiencing recruitment overfishing. Consider reducing exploitation or implementing protective regulations.",
      mean_spr
    ))
  }

  variable_rec <- isTRUE(params$variable_recruitment) ||
    (!is.null(params$rec_cv) && !is.na(params$rec_cv) && params$rec_cv > 0)
  if (!variable_rec && !is.na(mean_spr) && mean_spr > 1 + 1e-8) {
    warnings <- c(warnings, sprintf(
      "SPR = %.2f exceeds 1.0, which likely indicates a model configuration error.",
      mean_spr
    ))
  }

  if (!is.null(params$U) && !is.na(params$U) && params$U > 0.8) {
    warnings <- c(warnings,
      "Exploitation rate (U) > 0.80 is unrealistically high for most managed fisheries.")
  }

  if (!is.null(params$rec_cv) && !is.na(params$rec_cv) && params$rec_cv > 1.5) {
    warnings <- c(warnings,
      "Recruitment CV > 1.5 may produce numerically unstable simulations.")
  }

  list(pass = length(warnings) == 0L, warnings = warnings)
}
