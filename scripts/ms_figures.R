# scripts/ms_figures.R
#
# Every figure in the manuscript and its supplement, numbered as cited, saved
# to the "figures" folder. Figures only: the CSV tables come from
# scripts/manuscript_figures.R. Figure functions are in
# scripts/figure_functions.R; captions are in the manuscript.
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
#   Fig1.png    maturity, eggs per female and natural mortality by length
#   Fig2.png    SPR against yield per recruit, U 0 to 100%
#   Fig3.png    Walleye eggs by length and mega-spawners
#   Fig4.png    change from each species' reference regulation
#   Fig5.png    Largemouth Bass gains over no regulation
#   Fig6.png    White Crappie memorable and trophy fish against years open to
#               harvest
#   Fig7.png    probability SPR < 30% (stochastic runs)
# Supplement (stochastic runs at growth CV 0.15, then deterministic
# sensitivity runs):
#   FigS1.png   Largemouth Bass SPR and YPR violins
#   FigS2.png   Largemouth Bass PSD, MPR and TPR violins
#   FigS3.png   Walleye SPR and YPR violins
#   FigS4.png   Walleye PSD, MPR and TPR violins
#   FigS5.png   White Crappie SPR and YPR violins
#   FigS6.png   White Crappie PSD, MPR and TPR violins
#   FigS7.png   SPR against yield per recruit, main settings, M x 0.75 and
#               x 1.25, growth CV 0.10 and 0.20, moderate growth
#   FigS8.png   the same, main settings, capture length x 0.75 and x 1.25, no
#               dome, DD recruitment (h = 0.7) and DD growth (tau = 1.11)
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

# Growth CV (length at age) of the main runs
main_cv <- 0.15

dir.create("figures", showWarnings = FALSE)
saved <- character()
save_fig <- function(p, file, width, height) {
  ggsave(file.path("figures", file), p, width = width, height = height, dpi = 300, bg = "white")
  saved <<- c(saved, file)
  cat("  saved", file, "\n")
}

# ── Main text, Figures 1 to 6 (deterministic runs) ──────────────────────────
grid <- readRDS("scripts/deterministic_grid.rds")
grid$results  <- drop_retired_walleye(grid$results)
grid$exposure <- drop_retired_walleye(grid$exposure)
grid$walleye  <- drop_retired_walleye(grid$walleye, "walleye")
grid$profile  <- drop_retired_walleye(grid$profile, "walleye")
res <- grid$results
save_fig(fig_inputs(),                     "Fig1.png", 11, 8)
save_fig(fig_tradeoff(res),                "Fig2.png",  9, 12)
save_fig(fig_walleye_eggs(grid),           "Fig3.png",  9, 9)
save_fig(fig_change(res),                  "Fig4.png",  9, 6.6)
save_fig(fig_lmb_discard(res),             "Fig5.png",  9, 7.6)
save_fig(fig_exposure(res, grid$exposure), "Fig6.png",  9, 6.9)
rm(grid, res)

# ── Supplement, Figures S1 to S6 (violins), and Figure 7 ────────────────────
# One results file in memory at a time. Each species gets its two violin
# figures (SPR and YPR; PSD, MPR and TPR); the columns Figure 7 needs are kept.
main_files <- c(lmb_south     = "scripts/lmb_sim_results.rds",
                walleye       = "scripts/walleye_sim_results_dome.rds",
                white_crappie = "scripts/crappie_sim_results_dome.rds")
risk_cols <- c("species", "scenario", "growth_preset", "U", "SPR")
risk_sims <- list()
risk_cv   <- list()
s_num <- 0
for (sp in fig_species) {
  d <- read_results(main_files[[sp]])
  # Growth CV 0.10 and 0.20 rows, kept only for the risk figures (S18 to S20)
  risk_cv[[sp]] <- d[d$growth_cv != main_cv, c(risk_cols, "growth_cv")]
  d <- d |> dplyr::filter(growth_cv == main_cv) |>
    mutate(scenario = short_scenario(scenario))
  for (metrics in figure_sets) {
    s_num <- s_num + 1
    size  <- violin_size(3, length(metrics))
    save_fig(make_violin_figure(d, sp, metrics), sprintf("FigS%d.png", s_num), size[1], size[2])
  }
  risk_sims[[sp]] <- d[risk_cols]
  rm(d)
  invisible(gc())
}
risk_sims <- bind_rows(risk_sims)
save_fig(fig_spr_risk(risk_sims), "Fig7.png", 9, spr_risk_height(risk_sims))
risk_prob <- list(mutate(spr_risk_prob(risk_sims), setting = "Main"),
                  bind_rows(risk_cv) |>
                    mutate(setting = paste("Growth CV", format(growth_cv, nsmall = 2))) |>
                    group_by(setting) |> group_modify(\(d, k) spr_risk_prob(d)) |> ungroup())
rm(risk_sims, risk_cv)

# ── Supplement, Figures S7 to S17 (deterministic sensitivity runs) ─────────
# The curves are split in two: biological inputs (M, growth CV), then capture
# and density dependence. Width follows the number of columns.
det_sens <- readRDS("scripts/deterministic_sensitivity.rds")
curve_sets <- list(c("M_multiplier 0.75", "M_multiplier 1.25", "Growth CV 0.10", "Growth CV 0.20"),
                   c("capture_multiplier 0.75", "capture_multiplier 1.25", "No dome",
                     "DD recruitment", "DD growth"))
for (cs in curve_sets) {
  s_num <- s_num + 1
  save_fig(fig_sensitivity_curves(det_sens, cs), sprintf("FigS%d.png", s_num),
           1.6 + 1.05 * (length(cs) + 1), 6)
}
for (st in setdiff(names(sens_setting_labels), "Main")) {
  s_num  <- s_num + 1
  n_spp  <- length(unique(det_sens$species[det_sens$setting == st]))
  save_fig(fig_sensitivity_change(det_sens, st), sprintf("FigS%d.png", s_num),
           9, if (n_spp == 3) 6.6 else 4.6)
}

# ── Supplement, Figures S18 to S20 (probability SPR < 30% by setting) ───────
# Stochastic runs: growth CV from the main results files (above), no dome
# from the no-dome results files, the other settings
# from scripts/sensitivity_results.rds (several GB; only the SPR column of the
# needed runs is kept)
for (f in c("scripts/crappie_sim_results.rds", "scripts/walleye_sim_results.rds")) {
  d <- read_results(f) |> dplyr::filter(growth_cv == main_cv)
  risk_prob[[f]] <- mutate(spr_risk_prob(d[risk_cols]), setting = "No dome")
  rm(d)
}
sens <- read_results("scripts/sensitivity_results.rds")
sens <- sens[sens$sensitivity %in% names(sens_setting_labels), c(risk_cols, "sensitivity")]
risk_prob[["sens"]] <- sens |> group_by(setting = sensitivity) |>
  group_modify(\(d, k) spr_risk_prob(d)) |> ungroup()
rm(sens)
invisible(gc())
risk_prob <- bind_rows(risk_prob) |> mutate(scenario = short_scenario(scenario))
for (g in growth_levels) {
  s_num <- s_num + 1
  save_fig(fig_spr_risk_settings(risk_prob, g), sprintf("FigS%d.png", s_num), 11, 6.5)
}

cat("\nSaved", length(saved), "figures to 'figures':", paste(saved, collapse = ", "), "\n")
