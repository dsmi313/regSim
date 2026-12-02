# scripts/manuscript_figures.R
#
# Builds the six manuscript figures and the CSV files from the .rds files
# written by the simulation scripts, at growth CV = main_cv.
# Figure functions are in scripts/figure_functions.R; the same figures for
# each sensitivity run come from scripts/supplementary_figures.R.
#
# Main results (figures):
#   White Crappie   scripts/crappie_sim_results_dome.rds  (crappie_sim_dome.R)
#   Walleye         scripts/walleye_sim_results_dome.rds  (walleye_sim_dome.R)
#   Largemouth Bass scripts/lmb_sim_results.rds           (lmb_sim.R)
# Sensitivity results (CSV only):
#   No dome         scripts/crappie_sim_results.rds, scripts/walleye_sim_results.rds
#   Growth CV 0.10 and 0.20 (from the main results files)
#   Other runs      scripts/sensitivity_results.rds        (sensitivity_runs.R)
#
# Size structure in the figures is PSD (quality-size fish as a proportion of
# stock-size fish), MPR and TPR (memorable-size and trophy-size fish in the
# population per 100 recruits), all over the final 50 years. The CSV files
# also report PSD-M (memorable-size fish as a proportion of stock-size fish)
# and QPR (quality-size fish per 100 recruits).
#
# Outputs:
#   figures/<species>_spr_ypr.png          SPR and YPR, and PSD, MPR and TPR
#   figures/<species>_psd_mpr_tpr.png      (MPR and TPR on log axes), by
#                                          regulation at three exploitation
#                                          rates, one row per growth rate;
#                                          species = crappie, walleye, lmb
#   all_results_summary.csv                every run, every combination: mean,
#                                          2.5% and 97.5% quantiles, SD, n
#   supplementary_table_sensitivity.csv    each sensitivity run next to the
#                                          main result for the same combination
#   supplementary_table_sensitivity_runs.csv  what each sensitivity run
#                                          changed and why

# Work from the regSim folder: stay there if R is already in it, otherwise go
# to Shiny/regSim in this computer's OneDrive folder. The OneDrive folder
# comes from the system, so this works under any Windows user name.
local({
  if (!file.exists("scripts/sim_setup.R")) {
    dir <- file.path(Sys.getenv("OneDrive", file.path(Sys.getenv("USERPROFILE"), "OneDrive")),
                     "Shiny", "regSim")
    if (!dir.exists(dir))
      stop("Can't find the regSim folder. Open R in it, or put it at ", dir)
    setwd(dir)
  }
})

source("scripts/figure_functions.R")

# Growth CV (length at age) shown in the figures and used as the main case.
main_cv <- 0.15

# Mean, 2.5% and 97.5% quantiles, and SD across replicates for each combination.
summarise_results <- function(df, analysis) {
  df |>
    mutate(analysis = analysis) |>
    group_by(species, analysis, scenario, growth_preset, growth_cv, U, DisMort) |>
    summarise(
      SPR_mean  = mean(SPR),  SPR_q025  = quantile(SPR,  0.025),
      SPR_q975  = quantile(SPR,  0.975),  SPR_sd  = sd(SPR),
      YPR_mean  = mean(YPR),  YPR_q025  = quantile(YPR,  0.025),
      YPR_q975  = quantile(YPR,  0.975),  YPR_sd  = sd(YPR),
      # PSD: proportion of stock-size fish that are quality size
      PSD_mean  = mean(PSD),  PSD_q025  = quantile(PSD,  0.025),
      PSD_q975  = quantile(PSD,  0.975),  PSD_sd  = sd(PSD),
      # PSD-M: proportion of stock-size fish that are memorable size
      PSDM_mean = mean(PSDM), PSDM_q025 = quantile(PSDM, 0.025),
      PSDM_q975 = quantile(PSDM, 0.975), PSDM_sd = sd(PSDM),
      # QPR: quality-size fish in the population per 100 recruits
      QPR_mean  = mean(QPR),  QPR_q025  = quantile(QPR,  0.025),
      QPR_q975  = quantile(QPR,  0.975),  QPR_sd  = sd(QPR),
      # MPR: memorable-size fish in the population per 100 recruits
      MPR_mean  = mean(MPR),  MPR_q025  = quantile(MPR,  0.025),
      MPR_q975  = quantile(MPR,  0.975),  MPR_sd  = sd(MPR),
      # TPR: trophy-size fish in the population per 100 recruits
      TPR_mean  = mean(TPR),  TPR_q025  = quantile(TPR,  0.025),
      TPR_q975  = quantile(TPR,  0.975),  TPR_sd  = sd(TPR),
      n = n(),
      .groups = "drop"
    )
}

# ── Main results ─────────────────────────────────────────────────────────────
crappie_all <- read_results("scripts/crappie_sim_results_dome.rds")
walleye_all <- read_results("scripts/walleye_sim_results_dome.rds")
lmb_all     <- read_results("scripts/lmb_sim_results.rds")

main_summary <- bind_rows(
  summarise_results(crappie_all, "Main"),
  summarise_results(walleye_all, "Main"),
  summarise_results(lmb_all,     "Main")
)

crappie <- crappie_all |> filter(growth_cv == main_cv) |> mutate(scenario = short_scenario(scenario))
walleye <- walleye_all |> filter(growth_cv == main_cv) |> mutate(scenario = short_scenario(scenario))
lmb     <- lmb_all     |> filter(growth_cv == main_cv) |> mutate(scenario = short_scenario(scenario))
rm(crappie_all, walleye_all, lmb_all)

dir.create("figures", showWarnings = FALSE)

# Two figures per species (SPR and YPR; PSD, MPR and TPR), each with one row
# per growth rate (Largemouth Bass: southern presets, see R/growth_presets.R).
# Regulations and exploitation rates for each species are in species_figs
# (scripts/figure_functions.R).
main <- list(white_crappie = crappie, walleye = walleye, lmb_south = lmb)
for (sp in names(main)) for (metrics in figure_sets) {
  size <- violin_size(3, length(metrics))
  ggsave(sprintf("figures/%s_%s.png", species_figs[[sp]]$tag,
                 tolower(paste(metrics, collapse = "_"))),
         make_violin_figure(main[[sp]], sp, metrics),
         width = size[1], height = size[2], dpi = 300)
}


# ── Sensitivity results ──────────────────────────────────────────────────────
nodome_summary <- bind_rows(
  summarise_results(read_results("scripts/crappie_sim_results.rds"), "No dome"),
  summarise_results(read_results("scripts/walleye_sim_results.rds"), "No dome")
)
sens_raw <- read_results("scripts/sensitivity_results.rds")
sens_summary <- bind_rows(lapply(split(sens_raw, sens_raw$sensitivity), function(d)
  summarise_results(d, unique(d$sensitivity))))
rm(sens_raw)

# Growth CV 0.10 and 0.20 come from the main results files.
all_summary <- bind_rows(main_summary, nodome_summary, sens_summary) |>
  mutate(analysis = ifelse(analysis == "Main" & growth_cv != main_cv,
                           paste("Growth CV", format(growth_cv, nsmall = 2)),
                           analysis),
         species  = species_name[species],
         scenario = short_scenario(scenario)) |>
  arrange(species, analysis, scenario, growth_preset, U)

all_summary |>
  mutate(across(where(is.numeric), \(x) round(x, 4))) |>
  write.csv("all_results_summary.csv", row.names = FALSE)

# ── Supplementary table: each sensitivity run vs the main result ─────────────
# SPR, PSD and PSD-M in percent, differences in percentage points; YPR in kg,
# and QPR, MPR and TPR in quality, memorable and trophy fish per 100 recruits,
# differences as percent change from the main result.
main_ref <- all_summary |>
  filter(analysis == "Main") |>
  select(species, scenario, growth_preset, U, DisMort,
         SPR_main = SPR_mean, YPR_main = YPR_mean, MPR_main = MPR_mean,
         TPR_main = TPR_mean, QPR_main = QPR_mean, PSD_main = PSD_mean,
         PSDM_main = PSDM_mean)

# The no-dome runs also include growth CV 0.10 and 0.20; only CV 0.15 is
# compared here so each row changes one assumption.
all_summary |>
  filter(analysis != "Main",
         growth_cv == main_cv | grepl("^Growth CV", analysis)) |>
  select(species, analysis, scenario, growth_preset, U, DisMort,
         SPR_sens = SPR_mean, YPR_sens = YPR_mean, MPR_sens = MPR_mean,
         TPR_sens = TPR_mean, QPR_sens = QPR_mean, PSD_sens = PSD_mean,
         PSDM_sens = PSDM_mean) |>
  left_join(main_ref, by = c("species", "scenario", "growth_preset", "U", "DisMort")) |>
  transmute(
    Species            = species,
    Sensitivity        = analysis,
    Scenario           = scenario,
    Growth             = growth_preset,
    U                  = U,
    D                  = DisMort,
    SPR_main_pct       = round(100 * SPR_main, 1),
    SPR_sens_pct       = round(100 * SPR_sens, 1),
    SPR_diff_points    = round(100 * (SPR_sens - SPR_main), 1),
    YPR_main_kg        = round(YPR_main, 3),
    YPR_sens_kg        = round(YPR_sens, 3),
    YPR_change_pct     = round(100 * (YPR_sens - YPR_main) / YPR_main, 1),
    PSD_main_pct       = round(100 * PSD_main, 1),
    PSD_sens_pct       = round(100 * PSD_sens, 1),
    PSD_diff_points    = round(100 * (PSD_sens - PSD_main), 1),
    PSDM_main_pct      = round(100 * PSDM_main, 1),
    PSDM_sens_pct      = round(100 * PSDM_sens, 1),
    PSDM_diff_points   = round(100 * (PSDM_sens - PSDM_main), 1),
    QPR_main_per100    = round(QPR_main, 2),
    QPR_sens_per100    = round(QPR_sens, 2),
    QPR_change_pct     = ifelse(QPR_main > 0,
                                round(100 * (QPR_sens - QPR_main) / QPR_main, 1),
                                NA_real_),
    MPR_main_per100    = round(MPR_main, 2),
    MPR_sens_per100    = round(MPR_sens, 2),
    MPR_change_pct     = ifelse(MPR_main > 0,
                                round(100 * (MPR_sens - MPR_main) / MPR_main, 1),
                                NA_real_),
    TPR_main_per100    = round(TPR_main, 3),
    TPR_sens_per100    = round(TPR_sens, 3),
    TPR_change_pct     = ifelse(TPR_main > 0,
                                round(100 * (TPR_sens - TPR_main) / TPR_main, 1),
                                NA_real_)
  ) |>
  arrange(Species, Sensitivity, Scenario, Growth, U) |>
  write.csv("supplementary_table_sensitivity.csv", row.names = FALSE)

# ── Supplementary table: sensitivity run design ──────────────────────────────
# One row per sensitivity run: what changed from the main settings and why.
# Each run changes one setting; everything else matches the main runs.
data.frame(
  `Sensitivity run` = c("No dome", "Fixed M", "Fecundity exp 1.0",
                        "Walleye dome 560-620 mm", "LMB dome 510-619 mm",
                        "Growth CV 0.10", "Growth CV 0.20"),
  Species = c("White Crappie, Walleye", "White Crappie, Walleye",
              "White Crappie, Walleye, Largemouth Bass", "Walleye", "Largemouth Bass",
              "White Crappie, Walleye, Largemouth Bass",
              "White Crappie, Walleye, Largemouth Bass"),
  `Growth scenarios` = c("Slow, moderate, fast", "Slow, fast",
                         "Slow, moderate, fast", "Slow, moderate, fast",
                         "Slow, moderate, fast", "Slow, moderate, fast",
                         "Slow, moderate, fast"),
  `Change from main settings` = c(
    "Sigmoid capture vulnerability (no decline for the largest fish) instead of dome-shaped",
    "Natural mortality held at the moderate-growth value (White Crappie 0.374, Walleye 0.465) instead of varying with growth (slow 0.325 and fast 0.691 for White Crappie; slow 0.375 and fast 0.585 for Walleye)",
    "Fecundity proportional to weight (exponent 1.0) instead of 1.27 (White Crappie) or 1.18 (Walleye, Largemouth Bass)",
    "Dome with 99% capture vulnerability at 560 mm and 50% at 620 mm instead of 430 and 600 mm",
    "Dome with 99% capture vulnerability at 510 mm (memorable length) and 50% at 619 mm (L-infinity) instead of sigmoid capture",
    "Coefficient of variation of length at age 0.10 instead of 0.15",
    "Coefficient of variation of length at age 0.20 instead of 0.15"),
  Purpose = c(
    "Effect of the dome-shaped capture vulnerability from Miranda and Dorr (2000) and Serns and Kempinger (1981)",
    "Separates growth from natural mortality, which is tied to growth (White Crappie M = K; Walleye M = 1.5K); moderate growth is unchanged so is not rerun",
    "Whether results depend on larger fish producing disproportionately more eggs",
    "Dome lengths from Newby et al. (2000) catchability at ages 3-5 versus 6-8, converted to lengths with moderate growth",
    "What a dome would do for Largemouth Bass; placeholder lengths with no supporting data",
    "Individual variation in growth",
    "Individual variation in growth"),
  check.names = FALSE
) |>
  write.csv("supplementary_table_sensitivity_runs.csv", row.names = FALSE)

cat("Saved figures/*.png, all_results_summary.csv, supplementary_table_sensitivity.csv,",
    "supplementary_table_sensitivity_runs.csv\n")
