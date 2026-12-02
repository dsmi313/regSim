# scripts/figure_functions.R
#
# Shared helpers for scripts/manuscript_figures.R and
# scripts/supplementary_figures.R: reading results, short scenario labels, and
# the figure functions (violin figures of SPR and YPR, the MPR and TPR figure,
# and the line figures of all four outputs by growth). Sourced by both
# scripts; nothing here runs on its own.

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

# Scenario order, exploitation rates shown, and figure settings for each
# species. Sizes are width and height in inches.
species_figs <- list(
  white_crappie = list(
    tag = "crappie",
    scen_levels = c("No regulation", "Min. 254 mm", "Max. 305 mm", "Slot 254-356 mm"),
    target_U = c(0.30, 0.50, 0.70), ypr_from_zero = FALSE, dot_size = 0.3,
    line_size = c(10, 9), violin_size = c(7, 9)),
  walleye = list(
    tag = "walleye",
    scen_levels = c("Min. 356 mm", "Min. 457 mm", "Slot 356-457 mm"),
    target_U = c(0.15, 0.30, 0.50), ypr_from_zero = TRUE, dot_size = 0.18,
    line_size = c(9, 9), violin_size = c(7, 7)),
  lmb_south = list(
    tag = "lmb",
    scen_levels = c("Min. 305 mm, low D", "Min. 305 mm, high D",
                    "Slot 305-508 mm, low D", "Slot 305-508 mm, high D"),
    target_U = c(0.10, 0.25, 0.50), ypr_from_zero = FALSE, dot_size = 0.3,
    line_size = c(12, 9), violin_size = c(10, 9))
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

# One color per regulation, shared by the violin figures and the MPR and TPR
# figure so a regulation keeps its color across figures.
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
  
  scen_colors <- scenario_colors(scen_levels)
  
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
      facet_wrap(~ U_label, ncol = 1, scales = "fixed", labeller = label_DU) +
      scale_y_discrete(labels = italicize_DU) +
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

  # Species names go in the manuscript figure captions, not on the figure.
  # MPR and TPR are in the MPR and TPR figure (make_mpr_tpr_figure).
  plot_grid(p_spr, p_ypr, ncol = 2,
            rel_widths = c(1.4, 1),
            align = "h", axis = "tb")
}

# Log10 y-axis for the MPR and TPR figure, from the lowest to the highest
# value shown (lo, hi). The axis runs from the tick at or below the lowest
# value to the tick at or above the highest, so every panel has a labelled
# tick at both ends. Ticks are denser when the panel spans less of a decade.
# A log axis cannot reach zero.
log_y_axis <- function(lo, hi) {
  span  <- log10(hi / lo)
  steps <- if (span < 0.8) c(1, 1.5, 2, 3, 4, 5, 7)
           else if (span < 1.3) c(1, 1.5, 2, 3, 5, 7)
           else c(1, 2, 3, 5)
  ticks <- sort(as.vector(outer(steps, 10^(-3:3))))
  # 5% tolerance: a bar just past a tick does not add a whole extra tick
  t_lo <- max(ticks[ticks <= lo * 1.05])
  t_hi <- min(ticks[ticks >= hi / 1.05])
  scale_y_log10(limits = c(min(t_lo, lo), max(t_hi, hi)),
                breaks = ticks[ticks >= t_lo & ticks <= t_hi],
                labels = scales::label_number(drop0trailing = TRUE))
}

# MPR and TPR (memorable and trophy fish per 100 recruits) for every
# regulation at the exploitation rates in the violin figures, at one growth
# rate. `results` is a named list of per-replicate results with short scenario
# labels, named by species key (see species_figs); one row per species, in
# list order. Points are means and bars the 2.5% and 97.5% quantiles across
# replicates, as in the violin figures. The y-axis is log10 so that the
# regulations stay readable at high U, where all values are small; equal
# vertical gaps are equal ratios.
make_mpr_tpr_figure <- function(results, growth = "moderate") {
  panels <- list(); legends <- list()
  for (sp in names(results)) {
    cfg  <- species_figs[[sp]]
    summ <- results[[sp]] |>
      filter(growth_preset == growth, U %in% cfg$target_U) |>
      group_by(scenario, U) |>
      summarise(across(c(MPR, TPR), list(mean = mean,
                                         lo   = \(x) quantile(x, 0.025),
                                         hi   = \(x) quantile(x, 0.975))),
                .groups = "drop") |>
      mutate(scenario = factor(scenario, levels = cfg$scen_levels),
             # U as evenly spaced groups, regulations side by side
             U_label  = factor(scales::percent(U, accuracy = 1),
                               levels = scales::percent(sort(cfg$target_U), accuracy = 1)))
    dodge <- position_dodge(width = 0.6)
    if (any(summ$MPR_lo <= 0 | summ$TPR_lo <= 0))
      warning(species_name[[sp]], ": a 2.5% quantile of MPR or TPR is 0, which ",
              "the log axis cannot show; that bar is dropped.")
    for (m in c("MPR", "TPR")) {
      shown <- unlist(summ[c(paste0(m, "_lo"), paste0(m, "_hi"))])
      shown <- shown[shown > 0]
      p <- ggplot(summ, aes(x = U_label, y = .data[[paste0(m, "_mean")]],
                            colour = scenario)) +
        geom_errorbar(aes(ymin = .data[[paste0(m, "_lo")]], ymax = .data[[paste0(m, "_hi")]]),
                      width = 0, linewidth = 0.5, position = dodge, show.legend = FALSE) +
        geom_point(size = 0.8, position = dodge) +
        scale_colour_manual(values = scenario_colors(cfg$scen_levels),
                            labels = italicize_DU, name = NULL) +
        guides(colour = guide_legend(override.aes = list(size = 2.5))) +
        log_y_axis(min(shown), max(shown)) +
        labs(x = NULL, y = m) +
        theme_bw(base_size = 12) +
        theme(legend.position    = "none",
              panel.grid.minor   = element_blank(),
              panel.grid.major.x = element_blank())
      panels[[length(panels) + 1]] <- p
    }
    # Plotmath legend labels are right-aligned unless told otherwise
    legends[[sp]] <- legend_of(p + theme(legend.position = "right",
                                         legend.text = element_text(hjust = 0)))
  }

  widths <- c(1, 1, 0.62)   # MPR panel, TPR panel, legend
  al     <- align_plots(plotlist = panels, align = "hv", axis = "tblr")
  rows   <- lapply(seq_along(results), function(i) {
    title <- ggdraw() + draw_label(species_name[[names(results)[i]]], fontface = "bold",
                                   size = 13, x = 0.01, hjust = 0)
    body  <- plot_grid(al[[2 * i - 1]], al[[2 * i]], legends[[i]], nrow = 1,
                       rel_widths = widths)
    plot_grid(title, body, ncol = 1, rel_heights = c(0.1, 1))
  })
  # One x-axis title, centred under the two panel columns
  xlab <- ggdraw() + draw_label(u_axis_title, size = 12, x = 1 / sum(widths))
  # White background: the titles and legends have none of their own, and a
  # transparent PNG shows seams between the pieces
  plot_grid(plotlist = c(rows, list(xlab)), ncol = 1,
            rel_heights = c(rep(1, length(rows)), 0.08)) +
    theme(plot.background = element_rect(fill = "white", colour = NA))
}
