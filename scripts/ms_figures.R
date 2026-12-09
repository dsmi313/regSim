# scripts/ms_figures.R
#
# Every figure in the manuscript and its supplement, numbered as cited, and
# the result tables the manuscript cites, all saved to one folder,
# figures/manuscript. Largemouth Bass at 55% and 90% voluntary release are
# blocks within each figure, not separate figure sets. Figure functions are
# in scripts/figure_functions.R; captions are in scripts/figure_captions.md.
#
# Stages (options(regsim.figure_stage = ...)); run on its own it does "all":
#   "main"         Figures 1 to 7, the six main-result violin figures (S1 to
#                  S6) and the deterministic tables. Needs only
#                  deterministic_grid.rds and the three main results files,
#                  so sim_everything.R runs it before the sensitivity runs.
#   "sensitivity"  Figures S7 on, sensitivity_overview.png and the result
#                  tables that need the sensitivity runs.
#   "all"          both.
#
# Yield and the per-recruit counts (YPR, QPR, MPR, TPR and the other
# per-recruit outputs) are per unfished recruit (Ro), as regSim 0.3.0 reports
# them. Results saved by earlier versions are converted as they are read
# (to_per_R0() in figure_functions.R); without density-dependent recruitment
# and with constant recruitment nothing changes.
#
# Inputs:
#   scripts/deterministic_grid.rds          (deterministic_grid.R)
#   scripts/deterministic_sensitivity.rds   (deterministic_sensitivity.R)
#   scripts/lmb_sim_results.rds             (lmb_sim.R)
#   scripts/walleye_sim_results_dome.rds    (walleye_sim_dome.R)
#   scripts/crappie_sim_results_dome.rds    (crappie_sim_dome.R)
#   scripts/crappie_sim_results.rds, scripts/walleye_sim_results.rds
#                                           (crappie_sim.R, walleye_sim.R; no dome)
#   scripts/sensitivity_results.rds         (sensitivity_runs.R)
#
# Main text:
#   Fig1.png    maturity, eggs per female and natural mortality by length,
#               and the lengths each regulation leaves open to harvest
#   Fig2.png    SPR against yield per recruit
#   Fig3.png    Walleye eggs by length and mega-spawners
#   Fig4.png    change from no regulation
#   Fig5.png    Largemouth Bass gains over no regulation, 55% and 90% release
#   Fig6.png    White Crappie memorable and trophy fish against years open to
#               harvest
#   Fig7.png    probability SPR < 30% (stochastic runs)
# Supplement (stochastic runs at growth CV 0.15, then deterministic
# sensitivity runs):
#   FigS1.png   Largemouth Bass SPR and YPR violins, 55% and 90% release
#               side by side
#   FigS2.png   Largemouth Bass PSD, MPR and TPR violins, the same
#   FigS3.png   Walleye SPR and YPR violins
#   FigS4.png   Walleye PSD, MPR and TPR violins
#   FigS5.png   White Crappie SPR and YPR violins
#   FigS6.png   White Crappie PSD, MPR and TPR violins
#   FigS7_<block>.png  SPR against yield per recruit, main settings, M x 0.75
#               and x 1.25, growth CV 0.10 and 0.20, moderate growth; one
#               page per block (lmb55, lmb90, walleye, crappie)
#   FigS8_<block>.png  the same, main settings, capture length x 0.75 and
#               x 1.25, no dome, DD recruitment (h = 0.7) and DD growth
#               (tau = 1.11)
#   FigS9.png   change from no regulation, M x 0.75
#   FigS10.png  change from no regulation, M x 1.25
#   FigS11.png  change from no regulation, growth CV 0.10
#   FigS12.png  change from no regulation, growth CV 0.20
#   FigS13.png  change from no regulation, capture length x 0.75
#   FigS14.png  change from no regulation, capture length x 1.25
#   FigS15.png  change from no regulation, no dome (White Crappie and Walleye)
#   FigS16.png  change from no regulation, DD recruitment (h = 0.7)
#   FigS17.png  change from no regulation, DD growth (tau = 1.11)
#   FigS18.png  probability SPR < 30% under the main settings and each
#               sensitivity setting, slow growth (stochastic runs)
#   FigS19.png  the same, moderate growth
#   FigS20.png  the same, fast growth
#   FigS21.png  memorable and trophy fish left against years open to harvest,
#               every block at its middle exploitation rate (stochastic runs)
#   sensitivity_overview.png  change from the main settings in each
#               regulation's % gain over no regulation
# Tables (same folder):
#   deterministic_results.csv                 every deterministic run (catch
#                                             rate U and Ueff 0 to 100%)
#   exposure_years.csv                        years open to harvest before
#                                             memorable and trophy length
#   all_results_summary.csv                   every stochastic run, every
#                                             combination: mean, 2.5% and
#                                             97.5% quantiles, SD, n
#   supplementary_table_sensitivity.csv       each sensitivity run next to the
#                                             main result for the same
#                                             combination
#   supplementary_table_sensitivity_runs.csv  what each sensitivity run
#                                             changed and why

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

# Growth CV (length at age) of the main runs
main_cv <- 0.15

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

stage     <- getOption("regsim.figure_stage", "all")
make_main <- stage %in% c("main", "all")
make_sens <- stage %in% c("sensitivity", "all")
if (!make_main && !make_sens)
  stop('regsim.figure_stage must be "main", "sensitivity" or "all".')

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
saved <- character()
save_fig <- function(p, file, width, height) {
  ggsave(file.path(figure_dir, file), p, width = width, height = height, dpi = 300,
         bg = "white", limitsize = FALSE)
  saved <<- c(saved, file)
  cat("  saved", file.path(figure_dir, file), "\n")
}

# ── Main text, Figures 1 to 6 (deterministic runs) ──────────────────────────
if (make_main) {
  grid <- readRDS("scripts/deterministic_grid.rds")
  grid$results  <- drop_retired_walleye(grid$results)
  grid$exposure <- drop_retired_walleye(grid$exposure)
  grid$walleye  <- drop_retired_walleye(grid$walleye, "walleye")
  grid$profile  <- drop_retired_walleye(grid$profile, "walleye")
  res <- to_per_R0(grid$results, Ro = 1000)   # Ro of deterministic_grid.R
  save_fig(fig_inputs(),                     "Fig1.png", 11, 10.2)
  save_fig(fig_tradeoff(res),                "Fig2.png",  7, 8.2)
  save_fig(fig_walleye_eggs(grid),           "Fig3.png",  9, 10)
  save_fig(fig_change(res),                  "Fig4.png",  9, 11)
  save_fig(fig_lmb_discard(res),             "Fig5.png",  9, 13.5)
  save_fig(fig_exposure(res, grid$exposure), "Fig6.png",  9, 6.9)
  # Kept for Figure S21 (made with the stochastic runs below): the numbers
  # with no fishing and the years open to harvest
  s21_ref <- list(res = res[res$U == 0, , drop = FALSE], exposure = grid$exposure)

  # Every deterministic run (catch rate U and its Ueff) and the years open to
  # harvest before memorable and trophy length
  res |>
    mutate(species = species_name[species]) |>
    select(any_of(c("species", "scenario", "growth_preset", "release_legal", "DisMort", "U",
                    "Ueff", "SPR", "YPR", "MPR", "TPR", "QPR", "PSD", "PSDM", "HPR", "DPR",
                    "Pmat", "Popt", "Pmega"))) |>
    mutate(across(where(is.numeric), \(x) round(x, 5))) |>
    write.csv(file.path(figure_dir, "deterministic_results.csv"), row.names = FALSE)
  grid$exposure |>
    mutate(species = species_name[species], across(where(is.numeric), \(x) round(x, 4))) |>
    write.csv(file.path(figure_dir, "exposure_years.csv"), row.names = FALSE)
  rm(grid, res)
}

# ── Supplement, Figures S1 to S6 (violins), and Figure 7 ────────────────────
# One results file in memory at a time. Each species gets its two violin
# figures (SPR and YPR; PSD, MPR and TPR); the columns Figure 7 needs are kept,
# and for Figure S21 the memorable and trophy fish at each block's middle
# exploitation rate.
main_files <- c(lmb_south     = "scripts/lmb_sim_results.rds",
                walleye       = "scripts/walleye_sim_results_dome.rds",
                white_crappie = "scripts/crappie_sim_results_dome.rds")
risk_cols <- c("species", "scenario", "growth_preset", "U", "Ueff", "release_legal", "SPR")
risk_sims <- list()
risk_cv   <- list()
s21_sims  <- list()
main_summary <- list()
s_num <- 0
for (sp in fig_species) {
  d <- read_results(main_files[[sp]])
  main_summary[[sp]] <- summarise_results(d, "Main")   # every growth CV, for the tables
  # Growth CV 0.10 and 0.20 rows, kept only for the risk figures (S18 to S20)
  risk_cv[[sp]] <- d[d$growth_cv != main_cv, c(risk_cols, "growth_cv")]
  d <- d |> dplyr::filter(growth_cv == main_cv) |>
    mutate(scenario = short_scenario(scenario))
  # Largemouth Bass: 55% and 90% release side by side in one figure
  n_sets <- nrow(blocks_in(d))
  for (metrics in figure_sets) {
    s_num <- s_num + 1
    size  <- violin_size(3, length(metrics), n_sets)
    if (make_main)
      save_fig(make_violin_figure(d, sp, metrics), sprintf("FigS%d.png", s_num), size[1], size[2])
  }
  risk_sims[[sp]] <- d[risk_cols]
  mids <- vapply(blocks_in(d)$release[blocks_in(d)$species == sp],
                 function(r) block_targets(sp, r)[2], 0)
  s21_sims[[sp]] <- d[vapply(d$Ueff, function(u) any(abs(u - mids) < 1e-6), TRUE),
                      c(risk_cols[risk_cols != "SPR"], "growth_cv", "MPR", "TPR")]
  rm(d)
  invisible(gc())
}
risk_sims <- bind_rows(risk_sims)
if (make_main) save_fig(fig_spr_risk(risk_sims), "Fig7.png", 9, spr_risk_height(risk_sims))
# Memorable and trophy fish left against years open to harvest, every block
if (make_main) save_fig(fig_exposure_stoch(bind_rows(s21_sims), s21_ref$res, s21_ref$exposure),
                        "FigS21.png", 8, 10)
rm(s21_sims)
risk_prob <- list(mutate(spr_risk_prob(risk_sims), setting = "Main"),
                  bind_rows(risk_cv) |>
                    mutate(setting = paste("Growth CV", format(growth_cv, nsmall = 2))) |>
                    group_by(setting) |> group_modify(\(d, k) spr_risk_prob(d)) |> ungroup())
rm(risk_sims, risk_cv)

if (make_sens) {
# ── Supplement, Figures S7 to S17 (deterministic sensitivity runs) ─────────
# The curves are split in two: biological inputs (M, growth CV), then capture
# and density dependence. Width follows the number of columns.
det_sens <- to_per_R0(readRDS("scripts/deterministic_sensitivity.rds"), Ro = 1000)
curve_sets <- list(c("M_multiplier 0.75", "M_multiplier 1.25", "Growth CV 0.10", "Growth CV 0.20"),
                   c("capture_multiplier 0.75", "capture_multiplier 1.25", "No dome",
                     "DD recruitment", "DD growth"))
sens_blocks <- blocks_in(det_sens)
for (cs in curve_sets) {
  s_num <- s_num + 1
  for (i in seq_len(nrow(sens_blocks))) {
    b <- sens_blocks[i, ]
    save_fig(fig_sensitivity_curves(det_sens, cs, species = b$species, release = b$release),
             sprintf("FigS%d_%s.png", s_num, b$tag), 11, 6)
  }
}
save_fig(fig_sensitivity_overview(det_sens), "sensitivity_overview.png", 12, 12)

for (st in setdiff(names(sens_setting_labels), "Main")) {
  s_num  <- s_num + 1
  n_blk  <- nrow(blocks_in(det_sens[det_sens$setting == st, ]))
  save_fig(fig_sensitivity_change(det_sens, st), sprintf("FigS%d.png", s_num),
           9, 1.4 + 2.2 * n_blk)
}

# ── Supplement, Figures S18 to S20 (probability SPR < 30% by setting) ───────
# Stochastic runs: growth CV from the main results files (above), no dome
# from the no-dome results files, the other settings
# from scripts/sensitivity_results.rds (several GB; read once, summarised for
# the tables, then only the SPR column of the needed runs is kept)
nodome_summary <- list()
for (f in c("scripts/crappie_sim_results.rds", "scripts/walleye_sim_results.rds")) {
  d <- read_results(f)
  nodome_summary[[f]] <- summarise_results(d, "No dome")   # for the tables
  d <- dplyr::filter(d, growth_cv == main_cv)
  risk_prob[[f]] <- mutate(spr_risk_prob(d[risk_cols]), setting = "No dome")
  rm(d)
}
sens <- read_results("scripts/sensitivity_results.rds")
cat(sprintf("Read %d sensitivity runs from %s (saved %s)\n",
            length(unique(sens$sensitivity)), normalizePath("scripts/sensitivity_results.rds"),
            format(file.mtime("scripts/sensitivity_results.rds"), "%Y-%m-%d %H:%M")))
# Every run, for the tables, in one grouped pass
sens_summary <- summarise_results(sens, sens$sensitivity)
sens <- sens[sens$sensitivity %in% names(sens_setting_labels), c(risk_cols, "sensitivity")]
risk_prob[["sens"]] <- sens |> group_by(setting = sensitivity) |>
  group_modify(\(d, k) spr_risk_prob(d)) |> ungroup()
rm(sens)
invisible(gc())
risk_prob <- bind_rows(risk_prob) |> mutate(scenario = short_scenario(scenario))
for (g in growth_levels) {
  s_num <- s_num + 1
  save_fig(fig_spr_risk_settings(risk_prob, g), sprintf("FigS%d.png", s_num), 11, 8.5)
}

# ── Result tables (stochastic runs) ──────────────────────────────────────────
main_summary   <- bind_rows(main_summary)
nodome_summary <- bind_rows(nodome_summary)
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

cat("Saved all_results_summary.csv, supplementary_table_sensitivity.csv and",
    "supplementary_table_sensitivity_runs.csv to", figure_dir, "\n")

# ── Check the sensitivity table ──────────────────────────────────────────────
tab <- read.csv(file.path(figure_dir, "supplementary_table_sensitivity.csv"), check.names = FALSE)
cat(sprintf("\nsupplementary_table_sensitivity.csv: %d sensitivity runs (20 expected)\n",
            length(unique(tab$Sensitivity))))
cat("Median YPR change from the main result (%), by run:\n")
print(sort(tapply(tab$YPR_change_pct, tab$Sensitivity, median, na.rm = TRUE), na.last = TRUE))


}

cat("\nSaved", length(saved), "figures to", normalizePath(figure_dir), "\n")
