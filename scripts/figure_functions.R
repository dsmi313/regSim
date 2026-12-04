# scripts/figure_functions.R
#
# Shared helpers for scripts/manuscript_figures.R and
# scripts/supplementary_figures.R: reading results, short scenario labels, and
# the violin figure function (one species, growth rates in rows, outputs in
# columns). Sourced by both scripts; nothing here runs on its own.

library(dplyr)
library(ggplot2)
library(cowplot)

# Results saved before the PSD-M rename have a "Prop" column; read either.
# Results saved before regSim reported MPR, TPR, QPR and PSD (memorable,
# trophy and quality fish per 100 recruits, and quality-size fish as a
# proportion of stock-size fish) cannot make the figures and tables, so stop
# with a message. [[ ]] matches names exactly ($ would match PSD to PSDM).
read_results <- function(path) {
  df <- readRDS(path)
  if ("Prop" %in% names(df) && !"PSDM" %in% names(df)) df <- dplyr::rename(df, PSDM = Prop)
  need <- c("MPR", "TPR", "QPR", "PSD")
  missing <- need[!need %in% names(df) | vapply(need, \(m) all(is.na(df[[m]])), logical(1))]
  if (length(missing))
    stop(path, " has no ", paste(missing, collapse = ", "), " values. Reinstall regSim ",
         "from this repo and rerun the simulations (scripts/sim_everything.R).")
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

# Scenario order, exploitation rates in the violin figures, and whether YPR
# is on a log10 axis (otherwise fitted to the data), for each species.
species_figs <- list(
  white_crappie = list(
    tag = "crappie",
    scen_levels = c("No regulation", "Min. 254 mm", "Max. 305 mm", "Slot 254-356 mm"),
    target_U = c(0.30, 0.50, 0.70), ypr_log = FALSE),
  walleye = list(
    tag = "walleye",
    scen_levels = c("Min. 356 mm", "Min. 457 mm", "Slot 356-457 mm"),
    target_U = c(0.15, 0.30, 0.50), ypr_log = TRUE),
  lmb_south = list(
    tag = "lmb",
    scen_levels = c("Min. 305 mm, low D", "Min. 305 mm, high D",
                    "Slot 305-508 mm, low D", "Slot 305-508 mm, high D"),
    target_U = c(0.10, 0.25, 0.50), ypr_log = TRUE)
)

# Figure text with the variables D and U in italics: plotmath labels for
# legends ("Slot 305-508 mm, high D") and the exploitation-rate axis title.
italicize_DU <- function(x) {
  txt <- vapply(as.character(x), function(s) {
    parts  <- regmatches(s, gregexpr("\\b[DU]\\b", s), invert = NA)[[1]]
    parts  <- parts[nzchar(parts)]
    pieces <- ifelse(parts %in% c("D", "U"), sprintf('italic("%s")', parts),
                     encodeString(parts, quote = '"'))
    sprintf("paste(%s)", paste(pieces, collapse = ", "))
  }, character(1), USE.NAMES = FALSE)
  parse(text = txt)
}
u_axis_title <- expression(paste("Exploitation rate (", italic(U), ")"))

# One color per regulation, so a regulation keeps its color across figures.
scenario_colors <- function(scen_levels)
  setNames(colorRampPalette(c("#1b7837", "#762a83", "#d6604d", "#4393c3"))(length(scen_levels)),
           scen_levels)

# One filled point shape per regulation for the means (circle, triangle,
# square, diamond, inverted triangle), so regulations are told apart where
# violins are too narrow to show their color, and in black and white.
scenario_shapes <- function(scen_levels)
  setNames(c(21, 24, 22, 23, 25)[seq_along(scen_levels)], scen_levels)

# Legend of a plot as a grob (works with ggplot2 before and after 3.5.0).
legend_of <- function(p) {
  g <- ggplotGrob(p)$grobs
  g[vapply(g, function(x) grepl("^guide-box", x$name) && !inherits(x, "zeroGrob"),
           logical(1))][[1]]
}

growth_levels <- c("slow", "moderate", "fast")
growth_labels <- c(slow = "Slow", moderate = "Moderate", fast = "Fast")

# Log10 y-axis for QPR, MPR, TPR and YPR (species_figs), from the lowest to the highest value shown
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
# reference line) and PSD is fitted to the data and labeled 0 to 100. QPR,
# MPR and TPR, and YPR where species_figs says so, use log10
# axes so the regulations stay readable where values are small (equal
# vertical gaps are equal ratios); other YPR axes are fitted to the data.
metric_title <- c(SPR = "SPR", YPR = "YPR (kg)", PSD = "PSD", QPR = "QPR", MPR = "MPR", TPR = "TPR")
metric_y_axis <- function(metric, values, ypr_log = FALSE) {
  if (metric == "SPR")
    return(scale_y_continuous(labels = scales::percent_format(),
                              limits = c(0, max(values))))
  if (metric == "YPR" && !ypr_log)
    return(scale_y_continuous(limits = range(values)))
  # PSD is a proportion; label it 0 to 100 as field PSD is reported
  if (metric == "PSD")
    return(scale_y_continuous(limits = range(values), labels = \(x) round(100 * x)))
  if (any(values <= 0))
    warning(metric, " has values of 0, which the log axis cannot show.")
  v <- values[values > 0]
  log_y_axis(min(v), max(v))
}

# Violin figure for one species: one row per growth rate (slow, moderate,
# fast; those present in `df`) and one column per output in `metrics` (e.g.
# c("SPR", "YPR") or c("PSD", "MPR", "TPR")), with violins for each regulation side
# by side at each exploitation rate in species_figs. Each column has one
# y-axis scale for all growth rows, so growth rates compare directly. `df` is
# that species' per-replicate results with short scenario labels. Points are
# means, with one shape per regulation, and bars the 2.5% and 97.5%
# quantiles. Species names go in the figure captions, not on the figure.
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
    metric_y_axis(m, d[[m]], ypr_log = cfg$ypr_log))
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
      stat_summary(aes(group = scenario),
                   fun.min = \(x) quantile(x, 0.025),
                   fun.max = \(x) quantile(x, 0.975),
                   geom = "linerange", position = dodge, colour = "black",
                   linewidth = 0.4, show.legend = FALSE) +
      stat_summary(aes(group = scenario, shape = scenario), fun = mean,
                   geom = "point", position = dodge, colour = "black",
                   size = 1.8, stroke = 0.4) +
      scale_fill_manual(values = scenario_colors(cfg$scen_levels), drop = FALSE,
                        labels = italicize_DU, name = NULL) +
      scale_shape_manual(values = scenario_shapes(cfg$scen_levels), drop = FALSE,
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

# Size (width, height in inches) of a violin figure with n growth rows and
# k output columns.
violin_size <- function(n, k = 2) c(4 * k + 1, 2.9 * n + 0.3)

# The two figures for each species: SPR and YPR, then size structure (PSD,
# and memorable and trophy fish per 100 recruits). QPR and PSD-M are in the
# CSV files.
figure_sets <- list(c("SPR", "YPR"), c("PSD", "MPR", "TPR"))
