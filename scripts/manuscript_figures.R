# scripts/manuscript_figures.R
#
# Builds the manuscript figures and the CSV files: the line figures from the
# deterministic runs (scripts/deterministic_grid.R) and the violin figures
# and summary tables from the stochastic runs written by the simulation
# scripts, at growth CV = main_cv. Figure functions are in
# scripts/figure_functions.R and captions in scripts/figure_captions.md; the
# violin figures for each sensitivity run come from
# scripts/supplementary_figures.R.
#
# Inputs:
#   Deterministic   scripts/deterministic_grid.rds          (deterministic_grid.R)
#   White Crappie   scripts/crappie_sim_results_dome.rds    (crappie_sim_dome.R)
#   Walleye         scripts/walleye_sim_results_dome.rds    (walleye_sim_dome.R)
#   Largemouth Bass scripts/lmb_sim_results.rds             (lmb_sim.R)
# Sensitivity results (CSV only):
#   No dome         scripts/crappie_sim_results.rds, scripts/walleye_sim_results.rds
#   Growth CV 0.10 and 0.20 (from the main results files)
#   Other runs      scripts/sensitivity_results.rds          (sensitivity_runs.R)
#
# Size structure in the violin figures is PSD (quality-size fish as a
# proportion of stock-size fish), MPR and TPR (memorable-size and trophy-size
# fish in the population per 100 recruits), all over the final 50 years. The
# CSV files also report PSD-M (memorable-size fish as a proportion of
# stock-size fish) and QPR (quality-size fish per 100 recruits).
#
# Outputs (folder "figures"):
#   fig1_inputs.png                 maturity, eggs per female and natural
#                                   mortality by length
#   fig2_spr_ypr_tradeoff.png       SPR against yield per recruit, U 0 to 100%
#   fig3_walleye_eggs.png           Walleye eggs by length and mega-spawners
#   fig4_change_from_reference.png  change from each species' reference
#                                   regulation
#   fig5_lmb_discard_mortality.png  Largemouth Bass gains over no regulation
#   fig6_crappie_exposure.png       White Crappie memorable and trophy fish
#                                   against years open to harvest
#   figS1_memorable_exposure.png    memorable fish against years open to
#                                   harvest, every species and growth rate
#   figS2_trophy_exposure.png       the same for trophy fish
#   fig_spr_risk.png                probability SPR < 30% (stochastic runs)
#   <species>_spr_ypr.png           violin figures: SPR and YPR, and PSD, MPR
#   <species>_psd_mpr_tpr.png       and TPR (MPR and TPR on log axes), by
#                                   regulation at three exploitation rates,
#                                   one row per growth rate; species =
#                                   crappie, walleye, lmb
# and in the regSim folder:
#   deterministic_results.csv       every deterministic run (U 0 to 100%)
#   exposure_years.csv              years open to harvest before memorable and
#                                   trophy length, by regulation and growth
#   all_results_summary.csv         every stochastic run, every combination:
#                                   mean, 2.5% and 97.5% quantiles, SD, n
#   supplementary_table_sensitivity.csv    each sensitivity run next to the
#                                   main result for the same combination
#   supplementary_table_sensitivity_runs.csv  what each sensitivity run
#                                   changed and why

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

source("scripts/figure_functions.R", local = TRUE)

# Growth CV (length at age) shown in the figures and used as the main case.
main_cv <- 0.15

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
save_fig <- function(p, file, width, height)
  ggsave(file.path(figure_dir, file), p, width = width, height = height, dpi = 300, bg = "white")

# ── Line figures (deterministic runs) ────────────────────────────────────────
grid <- readRDS("scripts/deterministic_grid.rds")
grid$results <- drop_retired_walleye(grid$results)
grid$exposure <- drop_retired_walleye(grid$exposure)
grid$walleye <- drop_retired_walleye(grid$walleye, "walleye")
grid$profile <- drop_retired_walleye(grid$profile, "walleye")
res  <- to_per_R0(grid$results, Ro = 1000)
save_fig(fig_inputs(),                                   "fig1_inputs.png",                11, 8)
save_fig(fig_tradeoff(res),                              "fig2_spr_ypr_tradeoff.png",      9, 12)
save_fig(fig_walleye_eggs(grid),                         "fig3_walleye_eggs.png",          9, 9)
save_fig(fig_change(res),                                "fig4_change_from_reference.png", 9, 6.6)
save_fig(fig_lmb_discard(res),                           "fig5_lmb_discard_mortality.png", 9, 7.6)
save_fig(fig_exposure(res, grid$exposure),               "fig6_crappie_exposure.png",      9, 6.9)
save_fig(fig_exposure_supp(res, grid$exposure, "MPR"),   "figS1_memorable_exposure.png",   9, 10.5)
save_fig(fig_exposure_supp(res, grid$exposure, "TPR"),   "figS2_trophy_exposure.png",      9, 10.5)

res |>
  mutate(species = species_name[species]) |>
  select(species, scenario, growth_preset, DisMort, U, SPR, YPR, MPR, TPR, QPR, PSD, PSDM,
         HPR, DPR, Pmat, Popt, Pmega) |>
  mutate(across(where(is.numeric), \(x) round(x, 5))) |>
  write.csv(file.path(figure_dir, "deterministic_results.csv"), row.names = FALSE)
grid$exposure |>
  mutate(species = species_name[species], across(where(is.numeric), \(x) round(x, 4))) |>
  write.csv(file.path(figure_dir, "exposure_years.csv"), row.names = FALSE)

# Mean, 2.5% and 97.5% quantiles, and SD across replicates for each
# combination, for every output regSim reports (regSim::metric_info()).
summarise_results <- function(df, analysis) {
  metrics <- intersect(regSim::metric_info()$metric, names(df))
  na_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  na_q    <- function(x, p) if (all(is.na(x))) NA_real_ else
    unname(quantile(x, p, na.rm = TRUE))
  df |>
    mutate(analysis = analysis) |>
    group_by(species, analysis, scenario, growth_preset, growth_cv, U, release_legal, DisMort) |>
    summarise(
      across(all_of(metrics),
             list(mean = na_mean,
                  q025 = \(x) na_q(x, 0.025),
                  q975 = \(x) na_q(x, 0.975),
                  sd   = \(x) sd(x, na.rm = TRUE)),
             .names = "{.col}_{.fn}"),
      n = n(),
      .groups = "drop"
    )
}

# ── Main results (stochastic runs) ───────────────────────────────────────────
crappie_all <- read_results("scripts/crappie_sim_results_dome.rds")
walleye_all <- read_results("scripts/walleye_sim_results_dome.rds")
lmb_all     <- read_results("scripts/lmb_sim_results.rds")

main_summary <- bind_rows(
  summarise_results(crappie_all, "Main"),
  summarise_results(walleye_all, "Main"),
  summarise_results(lmb_all,     "Main")
)

crappie <- crappie_all |> dplyr::filter(growth_cv == main_cv) |> mutate(scenario = short_scenario(scenario))
walleye <- walleye_all |> dplyr::filter(growth_cv == main_cv) |> mutate(scenario = short_scenario(scenario))
lmb     <- lmb_all     |> dplyr::filter(growth_cv == main_cv) |> mutate(scenario = short_scenario(scenario))
rm(crappie_all, walleye_all, lmb_all)

# Two violin figures per species (SPR and YPR; PSD, MPR and TPR), each with one
# row per growth rate (Largemouth Bass: southern presets, see R/growth_presets.R).
# Regulations and exploitation rates for each species are in species_figs
# (scripts/figure_functions.R).
main <- list(white_crappie = crappie, walleye = walleye, lmb_south = lmb)
for (sp in names(main)) for (metrics in figure_sets) {
  size <- violin_size(3, length(metrics))
  save_fig(make_violin_figure(main[[sp]], sp, metrics),
           sprintf("%s_%s.png", species_figs[[sp]]$tag, tolower(paste(metrics, collapse = "_"))),
           size[1], size[2])
}

# Probability that SPR falls below 30%, every species and growth rate
risk_sims <- bind_rows(lmb, walleye, crappie)
save_fig(fig_spr_risk(risk_sims), "fig_spr_risk.png", 9, spr_risk_height(risk_sims))
rm(risk_sims)


# ── Sensitivity results ──────────────────────────────────────────────────────
# The main results and deterministic grid are not used below. Drop them before
# reading the sensitivity runs, which take several GB of memory.
rm(main, crappie, walleye, lmb, grid, res)
invisible(gc())

nodome_summary <- bind_rows(
  summarise_results(read_results("scripts/crappie_sim_results.rds"), "No dome"),
  summarise_results(read_results("scripts/walleye_sim_results.rds"), "No dome")
)
sens_file <- "scripts/sensitivity_results.rds"
sens_raw  <- read_results(sens_file)
cat(sprintf("Read %d sensitivity runs from %s (saved %s)\n",
            length(unique(sens_raw$sensitivity)), normalizePath(sens_file),
            format(file.mtime(sens_file), "%Y-%m-%d %H:%M")))
# One grouped pass, with each row labeled by its run. Splitting the runs first
# makes a second full copy of them, which can run R out of memory.
sens_summary <- summarise_results(sens_raw, sens_raw$sensitivity)
rm(sens_raw)
invisible(gc())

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
  write.csv(file.path(figure_dir, "all_results_summary.csv"), row.names = FALSE)

# ── Supplementary table: each sensitivity run vs the main result ─────────────
# SPR, PSD and PSD-M in percent, differences in percentage points; YPR in kg,
# and QPR, MPR and TPR in quality, memorable and trophy fish per 100 recruits,
# differences as percent change from the main result.
main_ref <- all_summary |>
  dplyr::filter(analysis == "Main") |>
  select(species, scenario, growth_preset, U, release_legal, DisMort,
         SPR_main = SPR_mean, YPR_main = YPR_mean, MPR_main = MPR_mean,
         TPR_main = TPR_mean, QPR_main = QPR_mean, PSD_main = PSD_mean,
         PSDM_main = PSDM_mean)

# The no-dome runs also include growth CV 0.10 and 0.20; only CV 0.15 is
# compared here so each row changes one assumption.
all_summary |>
  dplyr::filter(analysis != "Main",
         growth_cv == main_cv | grepl("^Growth CV", analysis)) |>
  select(species, analysis, scenario, growth_preset, U, release_legal, DisMort,
         SPR_sens = SPR_mean, YPR_sens = YPR_mean, MPR_sens = MPR_mean,
         TPR_sens = TPR_mean, QPR_sens = QPR_mean, PSD_sens = PSD_mean,
         PSDM_sens = PSDM_mean) |>
  left_join(main_ref, by = c("species", "scenario", "growth_preset", "U", "release_legal", "DisMort")) |>
  transmute(
    Species            = species,
    Sensitivity        = analysis,
    Scenario           = scenario,
    Growth             = growth_preset,
    U                  = U,
    release_legal      = release_legal,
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
  write.csv(file.path(figure_dir, "supplementary_table_sensitivity.csv"), row.names = FALSE)

# ── Supplementary table: sensitivity run design ──────────────────────────────
# One row per sensitivity run: what changed from the main settings and why.
# Each run changes one setting; everything else matches the main runs. Preset
# values come from regSim, so the table stays in step with the presets.
fec <- function(k) format(get_species_preset(k)$fec_exp)
M   <- function(k, g) format(get_growth_preset(k, g)$nat_mort)
design <- data.frame(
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
    sprintf(paste("Natural mortality held at the moderate-growth value (White Crappie %s, Walleye %s)",
                  "instead of varying with growth (slow %s and fast %s for White Crappie;",
                  "slow %s and fast %s for Walleye)"),
            M("white_crappie", "moderate"), M("walleye", "moderate"),
            M("white_crappie", "slow"), M("white_crappie", "fast"),
            M("walleye", "slow"), M("walleye", "fast")),
    sprintf(paste("Fecundity proportional to weight (exponent 1.0) instead of %s (White Crappie),",
                  "%s (Walleye) or %s (Largemouth Bass)"),
            fec("white_crappie"), fec("walleye"), fec("lmb_south")),
    "Dome with 99% capture vulnerability at 560 mm and 50% at 620 mm instead of 430 and 600 mm",
    "Dome with 99% capture vulnerability at 510 mm (memorable length) and 50% at 619 mm (L-infinity) instead of sigmoid capture",
    "Coefficient of variation of length at age 0.10 instead of 0.15",
    "Coefficient of variation of length at age 0.20 instead of 0.15"),
  Purpose = c(
    "Effect of the dome-shaped capture vulnerability from Miranda and Dorr (2000) and Serns and Kempinger (1981)",
    "Separates growth from natural mortality, which is tied to growth (White Crappie and Walleye M come from growth with the PaulyLNoT equation); moderate growth is unchanged so is not rerun",
    "Whether results depend on how egg production scales with female weight",
    "Dome lengths from Newby et al. (2000) catchability at ages 3-5 versus 6-8, converted to lengths with moderate growth",
    "What a dome would do for Largemouth Bass; placeholder lengths with no supporting data",
    "Individual variation in growth",
    "Individual variation in growth"),
  check.names = FALSE
)
extra_design <- tibble::tribble(
  ~`Sensitivity run`, ~`Change from main settings`, ~Purpose,
  "M_multiplier 0.75", "Multiply the growth-specific natural mortality input by 0.75.", "Sensitivity to the natural mortality assumption",
  "maturity_multiplier 0.75", "Multiply the length at maturity and the maturity ogive spread by 0.75.", "Sensitivity to the size at which fish mature",
  "capture_multiplier 0.75", "Multiply the capture length parameter (Capsize) by 0.75.", "Sensitivity to size at capture",
  "M_multiplier 1.25", "Multiply the growth-specific natural mortality input by 1.25.", "Sensitivity to the natural mortality assumption",
  "maturity_multiplier 1.25", "Multiply the length at maturity and the maturity ogive spread by 1.25.", "Sensitivity to the size at which fish mature",
  "capture_multiplier 1.25", "Multiply the capture length parameter (Capsize) by 1.25.", "Sensitivity to size at capture",
  "DD recruitment steepness 0.5", "Enable Beverton-Holt recruitment with steepness 0.5.", "Sensitivity to recruitment steepness",
  "DD recruitment steepness 0.9", "Enable Beverton-Holt recruitment with steepness 0.9.", "Sensitivity to recruitment steepness",
  "DD recruitment", "Enable Beverton-Holt recruitment with steepness 0.7.", "Effect of recruitment responding to egg production",
  "DD growth", "Enable density-dependent growth with tau = 1.11.", "Effect of growth responding to abundance",
  "DD recruitment and growth", "Enable Beverton-Holt recruitment (steepness 0.7) and density-dependent growth (tau = 1.11).", "Joint effects of density dependence in recruitment and growth",
  "DD growth tau 1.25", "Enable density-dependent growth with tau = 1.25.", "Sensitivity to the strength of density-dependent growth",
  "DD recruitment and growth tau 1.25", "Enable Beverton-Holt recruitment (steepness 0.7) and density-dependent growth (tau = 1.25).", "Sensitivity to growth compensation when recruitment is density dependent"
) |>
  mutate(Species = "White Crappie, Walleye, Largemouth Bass",
         `Growth scenarios` = "Slow, moderate, fast")
bind_rows(design, extra_design) |>
  write.csv(file.path(figure_dir, "supplementary_table_sensitivity_runs.csv"), row.names = FALSE)

cat("Saved figures/*.png, deterministic_results.csv, exposure_years.csv,",
    "all_results_summary.csv, supplementary_table_sensitivity.csv,",
    "supplementary_table_sensitivity_runs.csv\n")
