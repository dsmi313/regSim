# scripts/figure_functions.R
#
# Shared helpers for scripts/manuscript_figures.R and
# scripts/supplementary_figures.R: reading results, short scenario labels, and
# the figure functions (violin figures for one species with growth rates in
# rows and outputs in columns, and the line figures of all four outputs by
# growth). Sourced by both scripts; nothing here runs on its own.

library(dplyr)
library(ggplot2)
library(cowplot)

# Results saved before the PSD-M rename have a "Prop" column; read either.
# Results saved before regSim reported MPR and TPR (memorable and trophy fish
# per 100 recruits) cannot make the figures and tables, so stop with a message.
read_results <- function(path) {
  df <- readRDS(path)
  if ("Prop" %in% names(df) && !"PSDM" %in% names(df)) df <- dplyr::rename(df, PSDM = Prop)
  if (!all(c("MPR", "TPR") %in% names(df)) || all(is.na(df$TPR)))
    stop(path, " has no MPR or TPR values. Reinstall regSim from this repo and ",
         "rerun the simulations (scripts/sim_everything.R).")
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

# Scenario order, exploitation rates in the violin figures, YPR axis from
# zero or fitted to the data, and line figure size (width and height in
# inches) for each species.
species_figs <- list(
  white_crappie = list(
    tag = "crappie",
    scen_levels = c("No regulation", "Min. 254 mm", "Max. 305 mm", "Slot 254-356 mm"),
    target_U = c(0.30, 0.50, 0.70), ypr_from_zero = FALSE,
    line_size = c(10, 9)),
  walleye = list(
    tag = "walleye",
    scen_levels = c("Min. 356 mm", "Min. 457 mm", "Slot 356-457 mm"),
    target_U = c(0.15, 0.30, 0.50), ypr_from_zero = TRUE,
    line_size = c(9, 9)),
  lmb_south = list(
    tag = "lmb",
    scen_levels = c("Min. 305 mm, low D", "Min. 305 mm, high D",
                    "Slot 305-508 mm, low D", "Slot 305-508 mm, high D"),
    target_U = c(0.10, 0.25, 0.50), ypr_from_zero = FALSE,
    line_size = c(12, 9))
)

# Figure text with the variables D and U in italics: plotmath labels for
# strips, axis text and legends ("Slot 305-508 mm, high D", "U = 10%").
# bold = TRUE keeps bold text (the strips are bold).
italicize_DU <- function(x, bold = FALSE) {
  ital <- if (bold) "bolditalic" else "italic"
  txt <- vapply(as.character(x), function(s) {
    parts  <- regmatches(s, gregexpr("\\b[DU]\\b", s), invert = NA)[[1]]
    parts  <- parts[nzchar(parts)]
    pieces <- ifelse(parts %in% c("D", "U"), sprintf('%s("%s")', ital, parts),
                     encodeString(parts, quote = '"'))
    sprintf(if (bold) "bold(paste(%s))" else "paste(%s)", paste(pieces, collapse = ", "))
  }, character(1), USE.NAMES = FALSE)
  parse(text = txt)
}
# Facet labeller version (like label_parsed), bold to match the strip theme
label_DU <- function(labels)
  lapply(unname(label_value(labels)), lapply, italicize_DU, bold = TRUE)
u_axis_title <- expression(paste("Exploitation rate (", italic(U), ")"))

# One color per regulation, so a regulation keeps its color across figures.
scenario_colors <- function(scen_levels)
  setNames(colorRampPalette(c("#1b7837", "#762a83", "#d6604d", "#4393c3"))(length(scen_levels)),
           scen_levels)

# Legend of a plot as a grob (works with ggplot2 before and after 3.5.0).
legend_of <- function(p) {
  g <- ggplotGrob(p)$grobs
  g[vapply(g, function(x) grepl("^guide-box", x$name) && !inherits(x, "zeroGrob"),
           logical(1))][[1]]
}

growth_colors <- c(slow = "#4575b4", moderate = "#d73027", fast = "#1a9641")
growth_types  <- c(slow = "dotted",  moderate = "solid",   fast = "dashed")
growth_levels <- c("slow", "moderate", "fast")
growth_labels <- c(slow = "Slow", moderate = "Moderate", fast = "Fast")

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
      MPR_mean  = mean(MPR),  MPR_lo  = quantile(MPR,  0.025), MPR_hi  = quantile(MPR,  0.975),
      TPR_mean  = mean(TPR),  TPR_lo  = quantile(TPR,  0.025), TPR_hi  = quantile(TPR,  0.975),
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
    facet_wrap(~ scenario, nrow = 1, labeller = label_DU) +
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
    facet_wrap(~ scenario, nrow = 1, labeller = label_DU) +
    scale_colour_manual(values = growth_colors) +
    scale_fill_manual(values = growth_colors) +
    scale_linetype_manual(values = growth_types) +
    scale_x_continuous(labels = scales::percent_format()) +
    scale_y_continuous(limits = c(0, NA)) +
    labs(y = "YPR (kg)") +
    base_theme +
    theme(strip.text = element_blank())
  
  # Memorable fish in the population per 100 recruits
  p_mpr <- ggplot(summary_df, aes(x = U, colour = growth_preset,
                                  linetype = growth_preset, fill = growth_preset)) +
    geom_ribbon(aes(ymin = MPR_lo, ymax = MPR_hi), alpha = 0.12, colour = NA) +
    geom_line(aes(y = MPR_mean), linewidth = 0.8) +
    facet_wrap(~ scenario, nrow = 1, labeller = label_DU) +
    scale_colour_manual(values = growth_colors) +
    scale_fill_manual(values = growth_colors) +
    scale_linetype_manual(values = growth_types) +
    scale_x_continuous(labels = scales::percent_format()) +
    scale_y_continuous(limits = c(0, NA)) +
    labs(y = "MPR") +
    base_theme +
    theme(strip.text = element_blank())

  # Trophy fish in the population per 100 recruits
  p_tpr <- ggplot(summary_df, aes(x = U, colour = growth_preset,
                                  linetype = growth_preset, fill = growth_preset)) +
    geom_ribbon(aes(ymin = TPR_lo, ymax = TPR_hi), alpha = 0.12, colour = NA) +
    geom_line(aes(y = TPR_mean), linewidth = 0.8) +
    facet_wrap(~ scenario, nrow = 1, labeller = label_DU) +
    scale_colour_manual(values = growth_colors, name = "Growth",
                        labels = growth_labels) +
    scale_fill_manual(values = growth_colors, name = "Growth",
                      labels = growth_labels) +
    scale_linetype_manual(values = growth_types, name = "Growth",
                          labels = growth_labels) +
    scale_x_continuous(labels = scales::percent_format()) +
    scale_y_continuous(limits = c(0, NA)) +
    labs(y = "TPR", x = u_axis_title) +
    base_theme +
    theme(
      legend.position = "bottom",
      axis.title.x    = element_text(margin = margin(t = 10)),
      axis.text.x     = element_text(angle = 45, hjust = 1, margin = margin(t = 4)),
      axis.ticks.x    = element_line(),
      strip.text      = element_blank(),
      plot.margin     = margin(0, 5, 10, 5)
    )
  
  # Species names go in the figure captions, not on the figure.
  plot_grid(p_spr, p_ypr, p_mpr, p_tpr, ncol = 1,
            rel_heights = c(1, 1, 1, 1.6),
            align = "v", axis = "lr")
}

# Log10 y-axis for MPR and TPR, from the lowest to the highest value shown
# (lo, hi). Each end of the axis is stretched to the next tick mark when that
# tick is close (within 0.1 log units, about 26%), so panels get a labelled
# tick at or near both ends without a band of empty space. Ticks are denser
# when the panel spans less of a decade. A log axis cannot reach zero.
log_y_axis <- function(lo, hi) {
  span  <- log10(hi / lo)
  steps <- if (span < 0.8) c(1, 1.5, 2, 3, 4, 5, 7)
           else if (span < 1.3) c(1, 1.5, 2, 3, 5, 7)
           else c(1, 2, 3, 5)
  ticks <- sort(as.vector(outer(steps, 10^(-3:3))))
  # 10% tolerance: values just past a tick do not add a whole extra tick
  t_lo <- max(ticks[ticks <= lo * 1.1])
  t_hi <- min(ticks[ticks >= hi / 1.1])
  # A tick far past the data would leave empty space: stop at the data
  if (log10(lo / t_lo) > 0.1) t_lo <- min(ticks[ticks >= lo])
  if (log10(t_hi / hi) > 0.1) t_hi <- max(ticks[ticks <= hi])
  scale_y_log10(limits = c(min(t_lo, lo), max(t_hi, hi)),
                breaks = ticks[ticks >= t_lo & ticks <= t_hi],
                labels = scales::label_number(drop0trailing = TRUE))
}

# Axis title and y-axis for each output, from all the values a figure shows
# so the growth rows share one scale. SPR runs from 0 (with the 30%
# reference line); YPR from 0 or fitted to the data (species_figs); MPR and
# TPR on log10 axes so the regulations stay readable at high U, where every
# value is small (equal vertical gaps are equal ratios).
metric_title <- c(SPR = "SPR", YPR = "YPR (kg)", MPR = "MPR", TPR = "TPR")
metric_y_axis <- function(metric, values, ypr_from_zero = FALSE) {
  switch(metric,
    SPR = scale_y_continuous(labels = scales::percent_format(),
                             limits = c(0, max(values))),
    YPR = scale_y_continuous(limits = c(if (ypr_from_zero) 0 else min(values),
                                        max(values))),
    {
      if (any(values <= 0))
        warning(metric, " has values of 0, which the log axis cannot show.")
      v <- values[values > 0]
      log_y_axis(min(v), max(v))
    })
}

# Violin figure for one species: one row per growth rate (slow, moderate,
# fast; those present in `df`) and one column per output in `metrics` (e.g.
# c("SPR", "YPR") or c("MPR", "TPR")), with violins for each regulation side
# by side at each exploitation rate in species_figs. Each column has one
# y-axis scale for all growth rows, so growth rates compare directly. `df` is
# that species' per-replicate results with short scenario labels. Black
# points are means and bars the 2.5% and 97.5% quantiles. Species names go in
# the figure captions, not on the figure.
make_violin_figure <- function(df, species_key, metrics,
                               growths = c("slow", "moderate", "fast")) {
  cfg <- species_figs[[species_key]]
  d   <- df |>
    filter(U %in% cfg$target_U) |>
    mutate(scenario = factor(scenario, levels = cfg$scen_levels),
           # U as evenly spaced groups, regulations side by side
           U_label  = factor(scales::percent(U, accuracy = 1),
                             levels = scales::percent(sort(cfg$target_U), accuracy = 1)))
  growths <- intersect(growths, unique(d$growth_preset))
  axes    <- lapply(setNames(metrics, metrics), function(m)
    metric_y_axis(m, d[[m]], ypr_from_zero = cfg$ypr_from_zero))
  dodge   <- position_dodge(width = 0.85)

  panels <- list()
  for (g in growths) for (m in metrics) {
    p <- ggplot(filter(d, growth_preset == g), aes(x = U_label, y = .data[[m]], fill = scenario))
    if (m == "SPR")
      p <- p + geom_hline(yintercept = 0.30, linetype = "dashed",
                          colour = "grey40", linewidth = 0.5)
    p <- p +
      geom_violin(position = dodge, width = 0.8, scale = "width", alpha = 0.6,
                  colour = "grey50", linewidth = 0.3, trim = TRUE) +
      stat_summary(aes(group = scenario), fun = mean,
                   fun.min = \(x) quantile(x, 0.025),
                   fun.max = \(x) quantile(x, 0.975),
                   geom = "pointrange", position = dodge, colour = "black",
                   size = 0.12, linewidth = 0.4, show.legend = FALSE) +
      scale_fill_manual(values = scenario_colors(cfg$scen_levels), drop = FALSE,
                        labels = italicize_DU, name = NULL) +
      axes[[m]] +
      labs(x = NULL, y = metric_title[[m]]) +
      theme_bw(base_size = 12) +
      theme(legend.position    = "none",
            panel.grid.minor   = element_blank(),
            panel.grid.major.x = element_blank())
    panels[[length(panels) + 1]] <- p
  }
  # One legend for the figure; plotmath labels are right-aligned unless told
  # otherwise
  legend <- legend_of(p + theme(legend.position = "right",
                                legend.text = element_text(hjust = 0)))

  k    <- length(metrics)
  al   <- align_plots(plotlist = panels, align = "hv", axis = "tblr")
  rows <- lapply(seq_along(growths), function(i) {
    title <- ggdraw() + draw_label(paste(growth_labels[[growths[i]]], "growth"),
                                   fontface = "bold", size = 13, x = 0.01, hjust = 0)
    body  <- plot_grid(plotlist = al[(i - 1) * k + seq_len(k)], nrow = 1)
    plot_grid(title, body, ncol = 1, rel_heights = c(0.1, 1))
  })
  # One x-axis title, under the panels
  xlab  <- ggdraw() + draw_label(u_axis_title, size = 12)
  grid  <- plot_grid(plotlist = c(rows, list(xlab)), ncol = 1,
                     rel_heights = c(rep(1, length(rows)), 0.08))
  # White background: the titles and legend have none of their own, and a
  # transparent PNG shows seams between the pieces
  plot_grid(grid, legend, nrow = 1, rel_widths = c(k, 0.62)) +
    theme(plot.background = element_rect(fill = "white", colour = NA))
}

# Size (width, height in inches) of a violin figure with n growth rows.
violin_size <- function(n) c(9, 2.9 * n + 0.3)
