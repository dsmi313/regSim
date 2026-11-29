# scripts/manuscript_figures.R
#
# Builds manuscript Figures 1-6 (violin and line figures for White Crappie,
# Walleye and Largemouth Bass, at growth CV = main_cv) and two CSV files from
# the .rds files written by the simulation scripts. Run from the repo root.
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
# Outputs:
#   figures/*.png                          Figures 1-6 (main results)
#   all_results_summary.csv                every run, every combination: mean,
#                                          2.5% and 97.5% quantiles, SD, n
#   supplementary_table_sensitivity.csv    each sensitivity run next to the
#                                          main result for the same combination

library(dplyr)
library(ggplot2)
library(cowplot)

# Growth CV (length at age) shown in Figures 1-6 and used as the main case.
main_cv <- 0.15

# Results saved before the PSD-M rename have a "Prop" column; read either.
read_results <- function(path) {
  df <- readRDS(path)
  if ("Prop" %in% names(df) && !"PSDM" %in% names(df)) df <- dplyr::rename(df, PSDM = Prop)
  df
}

# Short scenario labels used on the figures and in the CSV files.
short_scenario <- function(x) {
  dplyr::recode(x,
    "No regulation"                              = "No regulation",
    "Min. length 254 mm (10 in.)"                = "Min. 254 mm",
    "Max. length 305 mm (12 in.)"                = "Max. 305 mm",
    "Slot 254-356 mm (10-14 in.)"                = "Slot 254-356 mm",
    "Min. length 356 mm (14 in.)"                = "Min. 356 mm",
    "Min. length 457 mm (18 in.)"                = "Min. 457 mm",
    "Harvest slot 356-457 mm"                    = "Slot 356-457 mm",
    "Min. length 305 mm, low mortality"          = "Min. 305 mm, low D",
    "Min. length 305 mm, high mortality"         = "Min. 305 mm, high D",
    "Protective slot 305-508 mm, low mortality"  = "Slot 305-508 mm, low D",
    "Protective slot 305-508 mm, high mortality" = "Slot 305-508 mm, high D"
  )
}
species_name <- c(white_crappie = "White Crappie", walleye = "Walleye",
                  lmb_south = "Largemouth Bass")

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
      # PSD-M: proportion of stock-size fish that are memorable size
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

growth_colors <- c(slow = "#4575b4", moderate = "#d73027", fast = "#1a9641")
growth_types  <- c(slow = "dotted",  moderate = "solid",   fast = "dashed")
growth_levels <- c("slow", "moderate", "fast")

dir.create("figures", showWarnings = FALSE)

make_line_figure <- function(df, scen_levels) {
  
  summary_df <- df |>
    mutate(
      growth_preset = factor(growth_preset, levels = growth_levels),
      scenario      = factor(scenario, levels = scen_levels)
    ) |>
    group_by(scenario, growth_preset, U) |>
    summarise(
      SPR_mean  = mean(SPR),  SPR_lo  = quantile(SPR,  0.025), SPR_hi  = quantile(SPR,  0.975),
      YPR_mean  = mean(YPR),  YPR_lo  = quantile(YPR,  0.025), YPR_hi  = quantile(YPR,  0.975),
      PSDM_mean = mean(PSDM), PSDM_lo = quantile(PSDM, 0.025), PSDM_hi = quantile(PSDM, 0.975),
      .groups = "drop"
    )
  
  base_theme <- theme_bw(base_size = 14) +
    theme(
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold"),
      legend.position  = "none",
      panel.grid.minor = element_blank(),
      axis.title.x     = element_blank(),
      axis.text.x      = element_blank(),
      axis.ticks.x     = element_blank()
    )
  
  p_spr <- ggplot(summary_df, aes(x = U, colour = growth_preset,
                                  linetype = growth_preset, fill = growth_preset)) +
    geom_ribbon(aes(ymin = SPR_lo, ymax = SPR_hi), alpha = 0.12, colour = NA) +
    geom_line(aes(y = SPR_mean), linewidth = 0.8) +
    geom_hline(yintercept = 0.30, linetype = "dashed", colour = "grey40", linewidth = 0.5) +
    facet_wrap(~ scenario, nrow = 1) +
    scale_colour_manual(values = growth_colors) +
    scale_fill_manual(values = growth_colors) +
    scale_linetype_manual(values = growth_types) +
    scale_x_continuous(labels = scales::percent_format()) +
    scale_y_continuous(labels = scales::percent_format(), limits = c(0, NA)) +
    labs(y = "SPR") +
    base_theme
  
  p_ypr <- ggplot(summary_df, aes(x = U, colour = growth_preset,
                                  linetype = growth_preset, fill = growth_preset)) +
    geom_ribbon(aes(ymin = YPR_lo, ymax = YPR_hi), alpha = 0.12, colour = NA) +
    geom_line(aes(y = YPR_mean), linewidth = 0.8) +
    facet_wrap(~ scenario, nrow = 1) +
    scale_colour_manual(values = growth_colors) +
    scale_fill_manual(values = growth_colors) +
    scale_linetype_manual(values = growth_types) +
    scale_x_continuous(labels = scales::percent_format()) +
    scale_y_continuous(limits = c(0, NA)) +
    labs(y = "YPR (kg)") +
    base_theme +
    theme(strip.text = element_blank())
  
  p_psdm <- ggplot(summary_df, aes(x = U, colour = growth_preset,
                                   linetype = growth_preset, fill = growth_preset)) +
    geom_ribbon(aes(ymin = PSDM_lo, ymax = PSDM_hi), alpha = 0.12, colour = NA) +
    geom_line(aes(y = PSDM_mean), linewidth = 0.8) +
    facet_wrap(~ scenario, nrow = 1) +
    scale_colour_manual(values = growth_colors, name = "Growth",
                        labels = c("Slow", "Moderate", "Fast")) +
    scale_fill_manual(values = growth_colors, name = "Growth",
                      labels = c("Slow", "Moderate", "Fast")) +
    scale_linetype_manual(values = growth_types, name = "Growth",
                          labels = c("Slow", "Moderate", "Fast")) +
    scale_x_continuous(labels = scales::percent_format()) +
    scale_y_continuous(labels = scales::percent_format(), limits = c(0, NA)) +
    labs(y = "PSD-M", x = "Exploitation rate (U)") +
    base_theme +
    theme(
      legend.position = "bottom",
      axis.title.x    = element_text(margin = margin(t = 10)),
      axis.text.x     = element_text(angle = 45, hjust = 1, margin = margin(t = 4)),
      axis.ticks.x    = element_line(),
      strip.text      = element_blank(),
      plot.margin     = margin(0, 5, 10, 5)
    )
  
  # Species names go in the manuscript figure captions, not on the figure.
  plot_grid(p_spr, p_ypr, p_psdm, ncol = 1,
            rel_heights = c(1, 1, 1.6),
            align = "v", axis = "lr")
}

make_violin_figure <- function(df, scen_levels, target_U,
                               ypr_from_zero = FALSE, dot_size = 0.3,
                               growth = "moderate") {
  
  violin_df <- df |>
    dplyr::filter(growth_preset == growth, U %in% target_U) |>
    dplyr::mutate(
      scenario = factor(scenario, levels = scen_levels),
      U_label  = factor(paste0("U = ", scales::percent(U)),
                        levels = paste0("U = ", scales::percent(sort(target_U))))
    )
  
  base_theme <- theme_bw(base_size = 14) +
    theme(
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold"),
      legend.position  = "none",
      panel.grid.minor = element_blank(),
      axis.text.y      = element_blank(),
      axis.ticks.y     = element_blank(),
      axis.title.y     = element_blank()
    )
  
  scen_colors <- setNames(
    colorRampPalette(c("#1b7837", "#762a83", "#d6604d", "#4393c3"))(length(scen_levels)),
    scen_levels
  )
  
  # from_zero = TRUE anchors the axis at 0 (SPR, so the 0.30 threshold reads in
  # context). Otherwise the axis fits the data, still shared across the U rows.
  make_vp <- function(metric, xlab, hline = NULL, pct = FALSE, from_zero = FALSE) {
    p <- ggplot(violin_df, aes(y = scenario, x = .data[[metric]], fill = scenario)) +
      geom_violin(alpha = 0.6, colour = "grey50", linewidth = 0.3, trim = TRUE) +
      # Points are means (matching the Results text and Table S1); bars are
      # the 2.5% and 97.5% quantiles.
      stat_summary(fun = mean,
                   fun.min = function(x) quantile(x, 0.025),
                   fun.max = function(x) quantile(x, 0.975),
                   geom = "pointrange", colour = "black",
                   size = dot_size, linewidth = 0.5) +
      facet_wrap(~ U_label, ncol = 1, scales = "fixed") +
      scale_fill_manual(values = scen_colors) +
      labs(x = xlab) +
      base_theme
    if (!is.null(hline))
      p <- p + geom_vline(xintercept = hline, linetype = "dashed",
                          colour = "grey40", linewidth = 0.5)
    lims <- if (from_zero) c(0, NA) else NULL
    if (pct)
      p <- p + scale_x_continuous(labels = scales::percent_format(), limits = lims)
    else
      p <- p + scale_x_continuous(limits = lims)
    p
  }
  
  p_spr  <- make_vp("SPR",  "SPR",            hline = 0.30, pct = TRUE, from_zero = TRUE) +
    theme(axis.text.y = element_text(),
          plot.margin = margin(5.5, 5.5, 5.5, 20))
  p_ypr  <- make_vp("YPR",  "YPR (kg)", from_zero = ypr_from_zero)
  p_psdm <- make_vp("PSDM", "PSD-M", pct = TRUE)
  
  # Species names go in the manuscript figure captions, not on the figure.
  plot_grid(p_spr, p_ypr, p_psdm, ncol = 3,
            rel_widths = c(1.4, 1, 1),
            align = "h", axis = "tb")
}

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
# SPR and PSD-M in percent, differences in percentage points; YPR in kg,
# difference as percent change from the main result.
main_ref <- all_summary |>
  filter(analysis == "Main") |>
  select(species, scenario, growth_preset, U, DisMort,
         SPR_main = SPR_mean, YPR_main = YPR_mean, PSDM_main = PSDM_mean)

# The no-dome runs also include growth CV 0.10 and 0.20; only CV 0.15 is
# compared here so each row changes one assumption.
all_summary |>
  filter(analysis != "Main",
         growth_cv == main_cv | grepl("^Growth CV", analysis)) |>
  select(species, analysis, scenario, growth_preset, U, DisMort,
         SPR_sens = SPR_mean, YPR_sens = YPR_mean, PSDM_sens = PSDM_mean) |>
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
    PSDM_main_pct      = round(100 * PSDM_main, 1),
    PSDM_sens_pct      = round(100 * PSDM_sens, 1),
    PSDM_diff_points   = round(100 * (PSDM_sens - PSDM_main), 1)
  ) |>
  arrange(Species, Sensitivity, Scenario, Growth, U) |>
  write.csv("supplementary_table_sensitivity.csv", row.names = FALSE)

cat("Saved figures/*.png, all_results_summary.csv, supplementary_table_sensitivity.csv\n")
