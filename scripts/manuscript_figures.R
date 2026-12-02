# scripts/manuscript_figures.R
#
# Builds manuscript Figures 1-6 (violin and line figures for White Crappie,
# Walleye and Largemouth Bass, at growth CV = main_cv) and two CSV files from
# the .rds files written by the simulation scripts. Run from the repo root.
# Figure functions are in scripts/figure_functions.R; the matching
# supplementary figures come from scripts/supplementary_figures.R.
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
# Size structure is reported as MPR and TPR: memorable-size and trophy-size
# fish in the population per 100 recruits (final 50 years). PSD-M stays in
# all_results_summary.csv for reference only.
#
# Outputs:
#   figures/*.png                          Figures 1-6 (main results)
#   all_results_summary.csv                every run, every combination: mean,
#                                          2.5% and 97.5% quantiles, SD, n
#   supplementary_table_sensitivity.csv    each sensitivity run next to the
#                                          main result for the same combination
#   supplementary_table_sensitivity_runs.csv  what each sensitivity run
#                                          changed and why

source("scripts/figure_functions.R")

# Growth CV (length at age) shown in Figures 1-6 and used as the main case.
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
      # MPR: memorable-size fish in the population per 100 recruits
      MPR_mean  = mean(MPR),  MPR_q025  = quantile(MPR,  0.025),
      MPR_q975  = quantile(MPR,  0.975),  MPR_sd  = sd(MPR),
      # TPR: trophy-size fish in the population per 100 recruits
      TPR_mean  = mean(TPR),  TPR_q025  = quantile(TPR,  0.025),
      TPR_q975  = quantile(TPR,  0.975),  TPR_sd  = sd(TPR),
      # PSD-M: proportion of stock-size fish that are memorable size (kept
      # for reference; the figures and Table S1 use MPR and TPR)
      PSDM_mean = mean(PSDM), PSDM_q025 = quantile(PSDM, 0.025),
      PSDM_q975 = quantile(PSDM, 0.975), PSDM_sd = sd(PSDM),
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

line_crappie <- make_line_figure(crappie,
                                 c("No regulation", "Min. 254 mm", "Max. 305 mm", "Slot 254-356 mm"))
line_walleye <- make_line_figure(walleye,
                                 c("Min. 356 mm", "Min. 457 mm", "Slot 356-457 mm"))
line_lmb <- make_line_figure(lmb,
                             c("Min. 305 mm, low D", "Min. 305 mm, high D",
                               "Slot 305-508 mm, low D", "Slot 305-508 mm, high D"))

violin_crappie <- make_violin_figure(crappie,
                                     c("No regulation", "Min. 254 mm", "Max. 305 mm", "Slot 254-356 mm"),
                                     target_U = c(0.30, 0.50, 0.70))
violin_walleye <- make_violin_figure(walleye,
                                     c("Min. 356 mm", "Min. 457 mm", "Slot 356-457 mm"),
                                     target_U = c(0.15, 0.30, 0.50),
                                     ypr_from_zero = TRUE, dot_size = 0.18)
violin_lmb <- make_violin_figure(lmb,
                                 c("Min. 305 mm, low D", "Min. 305 mm, high D",
                                   "Slot 305-508 mm, low D", "Slot 305-508 mm, high D"),
                                 target_U = c(0.10, 0.25, 0.50),
                                 # Southern moderate growth (lmb_south presets;
                                 # see R/growth_presets.R)
                                 growth = "moderate")

ggsave("figures/line_crappie.png",   line_crappie,   width = 10, height = 7, dpi = 300)
ggsave("figures/line_walleye.png",   line_walleye,   width = 9,  height = 7, dpi = 300)
ggsave("figures/line_lmb.png",       line_lmb,       width = 12, height = 7, dpi = 300)
ggsave("figures/violin_crappie.png", violin_crappie, width = 10, height = 9, dpi = 300)
ggsave("figures/violin_walleye.png", violin_walleye, width = 10, height = 7, dpi = 300)
ggsave("figures/violin_lmb.png",     violin_lmb,     width = 14, height = 9, dpi = 300)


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
# SPR in percent, difference in percentage points; YPR in kg, MPR in memorable
# fish per 100 recruits and TPR in trophy fish per 100 recruits, differences
# as percent change from the main result.
main_ref <- all_summary |>
  filter(analysis == "Main") |>
  select(species, scenario, growth_preset, U, DisMort,
         SPR_main = SPR_mean, YPR_main = YPR_mean, MPR_main = MPR_mean,
         TPR_main = TPR_mean)

# The no-dome runs also include growth CV 0.10 and 0.20; only CV 0.15 is
# compared here so each row changes one assumption.
all_summary |>
  filter(analysis != "Main",
         growth_cv == main_cv | grepl("^Growth CV", analysis)) |>
  select(species, analysis, scenario, growth_preset, U, DisMort,
         SPR_sens = SPR_mean, YPR_sens = YPR_mean, MPR_sens = MPR_mean,
         TPR_sens = TPR_mean) |>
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
