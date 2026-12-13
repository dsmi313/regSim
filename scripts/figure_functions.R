# scripts/figure_functions.R
#
# Figure functions for scripts/ms_figures.R and scripts/supplementary_figures.R:
# one function per figure, plus the shared helpers (reading results,
# regulation order, colors and shapes). Sourced by both scripts; nothing here
# runs on its own. Figures carry no title text; their captions are in
# scripts/figure_captions.md.
#
# Largemouth Bass were simulated with 55% and with 90% of legal fish released
# by choice; Walleye and White Crappie with 10%. Figures that show several
# species have one block per row of fig_blocks: Largemouth Bass at 55%
# release, Largemouth Bass at 90% release, Walleye, then White Crappie. Each
# block compares its regulations with no regulation at the same release share
# and catch rate, so the two bass blocks are matched by catch rate and each is
# labeled with its own exploitation rate. Notation follows Allen et al. (2009):
# U0 is the capture rate (share of fully vulnerable fish caught each year) and
# U the exploitation rate (fish harvested over the legal fish anglers could
# catch), U = U0 x (1 - release share). The figures label U. In the result
# tables the capture rate is the column U and the exploitation rate Ueff.
#
#   fig_inputs()           Figure 1  maturity, eggs per female, natural
#                                    mortality and the unfished length
#                                    distribution by length, and the lengths
#                                    each regulation leaves open to harvest
#   fig_tradeoff()         Figure 2  SPR against yield per recruit
#   fig_change()           Figure 4  change from no regulation
#   fig_lmb_levers()       Figure 5  Largemouth Bass: what each regulation adds
#                                    and what release deaths cost, SPR and
#                                    memorable fish (stochastic means)
#   fig_exposure()         Figure 6  White Crappie memorable and trophy fish
#                                    against years open to harvest
#   fig_walleye_safe()     Figure 3  Walleye regulations clear of recruitment
#                                    overfishing at U = 30%: SPR, YPR, MPR, TPR
#   fig_exposure_stoch()   Figure S21 the same for every block at its middle
#                                    U (stochastic runs)
#   fig_spr_risk()         Figure 7  probability SPR < 30% (stochastic runs)
#   make_violin_figure()   Figures S1 to S6, violins from the stochastic runs
#   fig_sensitivity_curves(), fig_sensitivity_change(),
#   fig_spr_risk_settings(), fig_sensitivity_overview()
#                          sensitivity figures (supplement)

# Stop with the install command if a package the figures use is missing
local({
  need <- c("ggplot2", "cowplot", "dplyr", "tidyr", "scales", "ggrepel", "ggh4x")
  miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss))
    stop("The figures need ", paste(miss, collapse = ", "), ". Install with install.packages(c(",
         paste0('"', miss, '"', collapse = ", "), ")).")
})
library(regSim)
library(dplyr)
library(ggplot2)
library(cowplot)

# cowplot measures text with its own "null" graphics device when it lines
# panels up. Measure with the device ggsave() writes PNG files with (ragg
# when installed), so labels are not cut off when the fonts differ.
cowplot::set_null_device(if (requireNamespace("ragg", quietly = TRUE)) "agg" else "png")

# Every figure and table goes to one folder
figure_dir <- getOption("regsim.figure_dir", file.path("figures", "manuscript"))

# Stochastic results. Results without MPR, TPR, QPR and PSD, or without the effective
# exploitation rate (Ueff), cannot make the figures and tables, so stop with
# a message. [[ ]] matches names exactly ($ would match PSD to PSDM).
read_results <- function(path) {
  df <- readRDS(path)
  if (!"Ueff" %in% names(df)) stop(path, " lacks Ueff; rerun simulations.")
  need <- c("MPR", "TPR", "QPR", "PSD")
  missing <- need[!need %in% names(df) | vapply(need, \(m) all(is.na(df[[m]])), logical(1))]
  if (length(missing))
    stop(path, " has no ", paste(missing, collapse = ", "), " values. Reinstall regSim ",
         "from this repo and rerun the simulations (scripts/sim_everything.R).")
  df
}

species_name <- c(white_crappie = "White Crappie", walleye = "Walleye",
                  lmb_south = "Largemouth Bass")

# Regulations in figure order, the catch rates (U, share of fully vulnerable
# fish caught each year) of the stochastic runs, whether YPR in the violin
# figures is on a log10 axis (otherwise fitted to the data), and the
# regulation each species is compared with in Figure 4. Walleye and White
# Crappie catch rates are set so that, with 10% of legal fish released, the
# effective rates are 15, 30 and 50% and 30, 50 and 70%.
# Regulations run from least to most restrictive, no regulation first: ranked
# by SPR at the middle exploitation rate, averaged over the three growth
# rates, in the deterministic runs (Largemouth Bass: each regulation at
# discard mortality 0.05, then 0.30).
species_figs <- list(
  white_crappie = list(
    tag = "crappie",
    scen_levels = c("No regulation", "Min. 254 mm", "Harvest slot 254-356 mm",
                    "Min. 279 mm", "Min. 305 mm"),
    catch_U = c(0.30, 0.50, 0.70) / 0.9, ypr_log = FALSE, reference = "No regulation"),
  walleye = list(
    tag = "walleye",
    scen_levels = c("No regulation", "Harvest slot 406-559 mm", "Min. 457 mm",
                    "Min. 508 mm", "Harvest slot 356-457 mm"),
    catch_U = c(0.15, 0.30, 0.50) / 0.9, ypr_log = TRUE, reference = "No regulation"),
  lmb_south = list(
    tag = "lmb",
    scen_levels = c("No regulation", "No regulation, D = 0.30",
                    "Min. 305 mm, D = 0.05", "Min. 305 mm, D = 0.30",
                    "Protected slot 305-508 mm, D = 0.05",
                    "Protected slot 305-508 mm, D = 0.30"),
    catch_U = c(0.10, 0.25, 0.50), ypr_log = TRUE, reference = "No regulation")
)
# The no-regulation runs. Largemouth Bass regulations at discard mortality
# 0.30 are compared with no regulation at 0.30 (anglers release 55% or 90% of
# legal fish even with no regulation, and those fish die at the discard rate),
# so each comparison holds discard mortality fixed.
no_reg_levels <- c("No regulation", "No regulation, D = 0.30")
reference_of  <- function(scenario)
  ifelse(grepl("D = 0.30", scenario, fixed = TRUE), "No regulation, D = 0.30", "No regulation")

# Species order in the multispecies figures (the manuscript's questions 1 to 3)
fig_species <- c("lmb_south", "walleye", "white_crappie")

# Blocks of the multispecies figures, in figure order. `release` is the share
# of legal fish released by choice in the simulations.
fig_blocks <- data.frame(
  species = c("lmb_south", "lmb_south", "walleye", "white_crappie"),
  release = c(0.55, 0.90, 0.10, 0.10),
  title   = c("Largemouth Bass, 55% release", "Largemouth Bass, 90% release",
              "Walleye", "White Crappie"),
  strip   = c("Largemouth Bass\n55% release", "Largemouth Bass\n90% release",
              "Walleye", "White Crappie"),
  tag     = c("lmb55", "lmb90", "walleye", "crappie"),
  stringsAsFactors = FALSE)

# Exploitation rates as percentages with one decimal (11.25% shows as 11.3%)
u_percent <- function(x) paste0(formatC(100 * x + 1e-9, format = "f", digits = 1), "%")

# Effective exploitation rates marked in the figures: the species' catch
# rates times the share of legal fish kept
block_targets <- function(species_key, release)
  round(species_figs[[species_key]]$catch_U * (1 - release), 10)

# One block's rows: that species and, where the results have it, that release
# share. The column U becomes the exploitation rate (Ueff in the results, U in
# the figures) for plotting; the capture rate (U0) is kept as U_catch.
block_rows <- function(df, species_key, release) {
  d <- df[df$species == species_key, , drop = FALSE]
  if ("release_legal" %in% names(d)) {
    d <- d[abs(d$release_legal - release) < 1e-9, , drop = FALSE]
  } else if (species_key == "lmb_south") {
    stop("Largemouth Bass results lack release_legal; rerun the simulations.")
  }
  if ("U" %in% names(d)) {
    if (!"Ueff" %in% names(d)) stop("Results lack Ueff; rerun the simulations.")
    d$U_catch <- d$U
    d$U <- round(d$Ueff, 10)
  }
  d
}

# The blocks that have results in `df`, in figure order
blocks_in <- function(df) {
  has <- vapply(seq_len(nrow(fig_blocks)), function(i) {
    s <- df$species == fig_blocks$species[i]
    if (!any(s)) return(FALSE)
    if (!"release_legal" %in% names(df)) return(TRUE)
    any(abs(df$release_legal[s] - fig_blocks$release[i]) < 1e-9)
  }, logical(1))
  fig_blocks[has, , drop = FALSE]
}

# Bold block title, left-aligned
block_title <- function(text, size = 11)
  ggdraw() + draw_label(text, fontface = "bold", size = size, x = 0.01, hjust = 0)

# Each regulation keeps one color in every figure (Okabe-Ito colors); no
# regulation is gray. A Largemouth Bass regulation has the same color at both
# discard mortalities: dashed lines at D = 0.30 in the line figures and a
# lighter fill in the violin figures.
reg_colors <- c(
  "No regulation"                       = "#4D4D4D",
  "No regulation, D = 0.30"             = "#4D4D4D",
  "Min. 305 mm"                         = "#D55E00",   # White Crappie
  "Harvest slot 254-356 mm"             = "#E69F00",
  "Min. 254 mm"                         = "#0072B2",
  "Min. 279 mm"                         = "#009E73",
  "Harvest slot 356-457 mm"             = "#D55E00",
  "Harvest slot 406-559 mm"             = "#E69F00",
  "Min. 508 mm"                         = "#CC79A7",
  "Min. 457 mm"                         = "#009E73",
  "Min. 305 mm, D = 0.05"               = "#009E73",
  "Min. 305 mm, D = 0.30"               = "#009E73",
  "Protected slot 305-508 mm, D = 0.05" = "#0072B2",
  "Protected slot 305-508 mm, D = 0.30" = "#0072B2"
)
reg_linetypes <- function(scen_levels)
  setNames(ifelse(grepl("D = 0.30", scen_levels), "22", "solid"), scen_levels)
lighten <- function(col, amount = 0.5) {
  m <- grDevices::col2rgb(col) / 255
  grDevices::rgb(t(m + (1 - m) * amount))
}
# Violin fill colors; regulations without a fixed color (older results) get
# colors from a ramp
scenario_colors <- function(scen_levels) {
  cols <- unname(reg_colors[scen_levels])
  d30  <- grepl("D = 0.30", scen_levels) & !is.na(cols)
  cols[d30] <- lighten(cols[d30])
  if (anyNA(cols))
    cols[is.na(cols)] <- colorRampPalette(c("#1b7837", "#762a83", "#d6604d", "#4393c3"))(sum(is.na(cols)))
  setNames(cols, scen_levels)
}

# One point shape per regulation for the means (circle, triangle, square,
# diamond, inverted triangle), so regulations are told apart where violins are
# too narrow to show their color, and in black and white. A Largemouth Bass
# regulation keeps its shape at both discard mortalities: filled at D = 0.05
# and open at D = 0.30.
scenario_shapes <- function(scen_levels) {
  base <- sub(", D = 0[.][0-9]+$", "", scen_levels)
  shp  <- c(21, 24, 22, 23, 25)[match(base, unique(base))]
  open <- c(`21` = 1, `24` = 2, `22` = 0, `23` = 5, `25` = 6)
  d30  <- grepl("D = 0.30", scen_levels, fixed = TRUE)
  shp[d30] <- open[as.character(shp[d30])]
  setNames(shp, scen_levels)
}

# Lengths each regulation leaves open to harvest (mm; Inf: no upper limit),
# for the bars in Figure 1, first regulation at the top.
# Largemouth Bass regulations are the same at both discard mortalities.
# Colors follow reg_colors.
harvest_ranges <- list(
  lmb_south = data.frame(
    label    = c("Min. 305", "Protected 305-508", "Protected 305-508"),
    scenario = c("Min. 305 mm, D = 0.05", rep("Protected slot 305-508 mm, D = 0.05", 2)),
    lo = c(305, 0, 508), hi = c(Inf, 305, Inf)),
  walleye = data.frame(
    label    = c("Min. 457", "Min. 508", "Harvest 356-457", "Harvest 406-559"),
    scenario = c("Min. 457 mm", "Min. 508 mm", "Harvest slot 356-457 mm",
                 "Harvest slot 406-559 mm"),
    lo = c(457, 508, 356, 406), hi = c(Inf, Inf, 457, 559)),
  white_crappie = data.frame(
    label    = c("Min. 254", "Harvest 254-356", "Min. 279", "Min. 305"),
    scenario = c("Min. 254 mm", "Harvest slot 254-356 mm", "Min. 279 mm", "Min. 305 mm"),
    lo = c(254, 254, 279, 305), hi = c(Inf, 356, Inf, Inf)))
harvest_rows <- max(vapply(harvest_ranges, function(r) length(unique(r$label)), integer(1)))

# Bars over the lengths open to harvest, one row per regulation stacked from
# the top. Every species uses the same row spacing (harvest_rows rows), so a
# species with fewer regulations leaves the bottom rows empty. `xmax` caps
# the open-ended limits; `growth_f` repeats the bars in each growth panel.
harvest_bars <- function(species_key, xmax, growth_f = NULL) {
  r <- harvest_ranges[[species_key]]
  r$hi <- pmin(r$hi, xmax)
  labs <- unique(r$label)
  r$y  <- harvest_rows + 1 - match(r$label, labs)
  if (!is.null(growth_f)) r <- merge(r, data.frame(growth_f = growth_f))
  ggplot(r) +
    geom_segment(aes(x = lo, xend = hi, y = y, yend = y, colour = scenario),
                 linewidth = 2.3) +
    scale_colour_manual(values = reg_colors, guide = "none") +
    scale_y_continuous(breaks = harvest_rows + 1 - seq_along(labs), labels = labs,
                       limits = c(0.5, harvest_rows + 0.5), expand = expansion(add = 0))
}

# Figure text with the model's parameters in italics, as plotmath: D, U, M, K,
# r and h, U0 (U with subscript 0), L50, Lopt and Linf (L with a subscript),
# and tau (the Greek letter, which needs a UTF-8 R session; other sessions
# get plotmath's upright tau). Other text stays upright. An "x" between
# spaces prints as a times sign, and each "\n" starts a new line, centered on
# the others. param_pm() gives plotmath strings, for facet labels
# (label_parsed) and geom_text(parse = TRUE); param_text() gives expressions,
# for axis titles and legend labels; labels without a parameter stay plain
# text. face = "bolditalic" for bold text, such as plot titles.
param_utf8 <- isTRUE(l10n_info()[["UTF-8"]])
param_pattern <- "\\b(U0|L50|Lopt|Linf|tau|[DUMKrh])\\b|(?<!\\S)x(?= )"
has_param <- function(x) grepl(param_pattern, x, perl = TRUE)
param_pm <- function(x, face = "italic") {
  tok <- function(t) switch(t,
    U0   = sprintf("%s(U)[0]", face),
    L50  = sprintf("%s(L)[50]", face),
    Lopt = sprintf("%s(L)[opt]", face),
    Linf = sprintf("%s(L)[infinity]", face),
    tau  = if (param_utf8) sprintf('%s("\u03c4")', face) else "tau",
    x    = if (param_utf8) '"\u00d7"' else '"x"',
    sprintf('%s("%s")', face, t))
  one_line <- function(l) {
    parts  <- regmatches(l, gregexpr(param_pattern, l, perl = TRUE), invert = NA)[[1]]
    is_tok <- seq_along(parts) %% 2 == 0          # matches sit between the other text
    pieces <- character(length(parts))
    pieces[is_tok]  <- vapply(parts[is_tok], tok, "", USE.NAMES = FALSE)
    pieces[!is_tok] <- encodeString(parts[!is_tok], quote = '"')
    pieces <- pieces[pieces != '""']
    # plotmath draws plain text upright and regular whatever the theme says
    if (face == "bolditalic") pieces[!grepl("^bolditalic", pieces)] <-
      sprintf("bold(%s)", pieces[!grepl("^bolditalic", pieces)])
    if (!length(pieces)) '""' else if (length(pieces) == 1) pieces
    else sprintf("paste(%s)", paste(pieces, collapse = ", "))
  }
  vapply(as.character(x), function(s) {
    l <- vapply(strsplit(s, "\n", fixed = TRUE)[[1]], one_line, "", USE.NAMES = FALSE)
    if (length(l) < 2) return(if (length(l)) l else '""')
    # Lines stacked with atop() in text style, so every line keeps its size
    # and the gaps between lines are equal
    l <- sprintf("textstyle(%s)", l)
    out <- l[length(l)]
    for (i in rev(seq_len(length(l) - 1))) out <- sprintf("textstyle(atop(%s, %s))", l[i], out)
    out
  }, "", USE.NAMES = FALSE)
}
param_text <- function(x, face = "italic") {
  if (!any(has_param(x))) return(as.character(x))
  parse(text = param_pm(x, face), keep.source = FALSE)
}
# Facet labels with parameters in italics; `f` reworks the labels first
param_labeller <- function(f = identity) as_labeller(function(x) param_pm(f(x)), default = label_parsed)
u_axis_title <- param_text("Exploitation rate (U)")

# Legend labels that are plotmath expressions sit flush left, like plain
# labels (ggplot2 can right-align them; before ggplot2 3.5.0 only
# legend.text.align moves them)
legend_left <- if (utils::packageVersion("ggplot2") >= "3.5.0") {
  theme(legend.text = element_text(hjust = 0))
} else theme(legend.text.align = 0)

# Legend of a plot as a grob (works with ggplot2 before and after 3.5.0).
legend_of <- function(p) {
  g <- ggplotGrob(p)$grobs
  g[vapply(g, function(x) grepl("^guide-box", x$name) && !inherits(x, "zeroGrob"),
           logical(1))][[1]]
}

# Legend of line keys drawn with grid, for Figure 2: one entry per label, the
# key a line in the regulation's color and line type as geom_path() draws it,
# and every line of a wrapped label flush left with parameters in italics
# (ggplot2 centers the lines of a wrapped plotmath label). Sizes are in
# points: text `size`, label lines `line` apart, keys `key_w` wide and entries
# at least `key_h` tall. The legend sits `pad` from the left of its cell,
# centered vertically.
line_legend <- function(labels, colours, linetypes, size = 7, linewidth = 0.5, line = 8,
                        key_w = 20, key_h = 16.5, gap = 6, pad = 8) {
  rows <- strsplit(as.character(labels), "\n", fixed = TRUE)
  hts  <- pmax(lengths(rows) * line, key_h)
  top  <- cumsum(c(0, head(hts, -1)))            # from the top of the legend
  H    <- sum(hts)
  keys <- texts <- list()
  for (i in seq_along(rows)) {
    mid <- H - top[i] - hts[i] / 2
    keys[[i]] <- grid::segmentsGrob(unit(pad, "pt"), unit(mid, "pt"), unit(pad + key_w, "pt"),
                                    unit(mid, "pt"),
                                    gp = grid::gpar(col = colours[[i]], lty = linetypes[[i]],
                                                    lwd = linewidth * .pt, lineend = "butt"))
    k <- length(rows[[i]])
    for (j in seq_len(k))
      texts[[length(texts) + 1]] <- grid::textGrob(
        param_text(rows[[i]][j]), x = unit(pad + key_w + gap, "pt"),
        y = unit(mid + ((k + 1) / 2 - j) * line, "pt"), hjust = 0, vjust = 0.5,
        gp = grid::gpar(fontsize = size))
  }
  W <- unit(pad + key_w + gap, "pt") + max(do.call(grid::unit.c, lapply(texts, grid::grobWidth)))
  grid::gTree(children = do.call(grid::gList, c(keys, texts)),
              vp = grid::viewport(x = 0, width = W, height = unit(H, "pt"), just = "left"))
}

# Limits for a log axis with fixed ticks: from the tick at or below the
# lowest value to the tick at or above the highest, so every value sits
# between two labelled ticks
bracket_ticks <- function(ticks) function(l)
  c(max(ticks[ticks <= l[1] * (1 + 1e-9)]), min(ticks[ticks >= l[2] * (1 - 1e-9)]))
m_ticks <- c(0.1, 0.25, 0.5, 1, 2, 4, 8, 16)                         # Figure 1 mortality
e_ticks <- c(0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1)      # Figure 6

growth_levels <- c("slow", "moderate", "fast")
growth_labels <- c(slow = "Slow", moderate = "Moderate", fast = "Fast")
growth_factor <- function(x)
  factor(x, growth_levels, paste(growth_labels[growth_levels], "growth"))

# Axis breaks from 0 whose last labeled tick sits at the end of the data: of
# the pretty() sets with at most 5 breaks whose top is no more than 8% below
# `hi`, the one with its top closest to `hi` (fewer breaks on a tie).
# end_axis() makes a per-panel x axis that runs to that tick (or to the data,
# if the tick is just inside it), so every panel's axis ends on a label.
nice_set <- function(hi) {
  sets <- unlist(lapply(c(hi, 0.92 * hi), function(h) lapply(2:5, function(n) pretty(c(0, h), n))),
                 recursive = FALSE)
  sets <- Filter(function(b) length(b) <= 5 && max(b) >= 0.92 * hi * (1 - 1e-9), sets)
  sets[[order(abs(vapply(sets, max, 0) - hi), lengths(sets))[1]]]
}
end_axis <- function(mult = 0.05)
  scale_x_continuous(limits = function(l) c(0, max(l[2], nice_set(l[2]))),
                     breaks = function(l) nice_set(l[2] / (1 + mult)),
                     expand = expansion(mult = c(0.03, mult)))

# Exploitation-rate colors in the line figures: light to dark with Ueff, one
# purple ramp that no regulation uses (all pass 3:1 contrast on white)
u_colors <- function(targets)
  setNames(c("#8073AC", "#542788", "#2D004B"), paste0("U = ", u_percent(targets)))

# Regulation names without "mm", discard mortality or "Harvest"/"Protected",
# for labels inside panels
short_label <- function(x) {
  x <- sub(", D = [0-9.]+$", "", x)
  x <- sub(" mm$", "", x)
  sub("^(Harvest|Protected) slot ", "Slot ", x)
}

# theme_bw with white facet labels and black label text, legend labels flush
# left
theme_fig <- function(base_size = 10)
  theme_bw(base_size = base_size) +
  theme(strip.background = element_rect(fill = "white", colour = "grey20"),
        strip.text = element_text(colour = "black")) +
  legend_left

theme_line <- function()
  theme_fig(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        panel.spacing.x = unit(1, "lines"))


# ── Figure 1: inputs by length ───────────────────────────────────────────────
# Maturity, eggs per female and Lorenzen natural mortality by length for each
# species at one growth rate (moderate by default; mortality on a log axis),
# and the unfished length distribution (percent of fish in each 10-mm class)
# at all three growth rates. Every panel in a row shares one length axis
# running just past trophy length, so the marked lengths line up. Below, the
# lengths each regulation leaves open to harvest, one panel per species.
growth_colors <- c(Slow = "#d4a106", Moderate = "#5e9fcf", Fast = "#2c4f8f")

# Unfished numbers at length per 1,000 recruits: recruits followed through the
# growth matrix with natural survival only (Lorenzen M), summed over ages, at
# the growth CV of the main runs.
unfished_lengths <- function(species_key, growth, growth_cv = 0.15) {
  p  <- get_species_preset(species_key); g <- get_growth_preset(species_key, growth)
  b  <- make_length_bins(Linf = g$linf)
  gm <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0,
                           bin_midpoints = b$bin_midpoints, length_bins = b$length_bins,
                           growth_cv = growth_cv, Amax = p$amax)
  vc <- make_vulnerability_curves(
    bin_midpoints = b$bin_midpoints, Capsize = p$capsize, cap_spread = 0.10, Harvlim = 0,
    mat_size = p$mat_size, memorable_size = p$memorable_size, stock_size = p$stock_size,
    trophy_size = p$trophy_size, quality_size = p$quality_size,
    preferred_size = p$preferred_size, linf = g$linf, vbk = g$vbk, wl_a = p$wl_a,
    wl_b = p$wl_b, nat_mort = g$nat_mort, fec_exp = p$fec_exp, mat_sd = p$mat_sd,
    eggs_per_kg = p$eggs_per_kg, female_frac = p$female_frac, mort_method = "lorenzen",
    Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist)
  n <- gm$recruit_dist; N <- n
  for (a in seq_len(p$amax - 1)) {
    n <- as.vector((n * vc$S_bins) %*% gm$Growth_matrix[, , a]); N <- N + n
  }
  data.frame(L = b$bin_midpoints, N = 1000 * N)
}

fig_inputs <- function(growth = "moderate", species = fig_species) {
  th <- theme_fig(base_size = 10) + theme(panel.grid.minor = element_blank())
  xmax <- c(lmb_south = 700, walleye = 1000, white_crappie = 450)
  row_plots <- function(k) {
    p  <- get_species_preset(k); g <- get_growth_preset(k, growth)
    b  <- make_length_bins(Linf = g$linf)
    gm <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0,
                             bin_midpoints = b$bin_midpoints, length_bins = b$length_bins,
                             growth_cv = 0.15, Amax = p$amax)
    ref <- calibrate_mort_ref(b$bin_midpoints, gm$Growth_matrix, gm$recruit_dist,
                              g$nat_mort, p$stock_size)
    xlim <- coord_cartesian(xlim = c(50, xmax[[k]]))
    L <- seq(50, xmax[[k]], 2); W <- p$wl_a * L^p$wl_b / 1000
    d <- data.frame(L, mat = pnorm((L - p$mat_size) / p$mat_sd),
                    eggs = p$eggs_per_kg * W^p$fec_exp / 1000, M = g$nat_mort * (L / ref)^-1)
    a <- ggplot(d, aes(L, mat)) +
      geom_vline(xintercept = p$mat_size, linetype = 3, colour = "grey45") +
      geom_line(linewidth = 0.8, colour = "#1b7837") +
      scale_y_continuous(labels = scales::percent) + xlim +
      labs(x = NULL, y = "Females mature") + th
    bb <- ggplot(d, aes(L, eggs)) + geom_line(linewidth = 0.8, colour = "#762a83") + xlim +
      labs(x = NULL, y = "Eggs per female\n(thousands)") + th
    cc <- ggplot(d, aes(L, M)) +
      geom_vline(xintercept = ref, linetype = 3, colour = "grey45") +
      geom_hline(yintercept = g$nat_mort, linetype = 3, colour = "grey45") +
      geom_line(linewidth = 0.8, colour = "#d6604d") +
      scale_y_log10(breaks = m_ticks, labels = as.character, limits = bracket_ticks(m_ticks)) +
      xlim +
      labs(x = NULL, y = param_text("Natural mortality M (log scale)")) + th
    ld <- bind_rows(lapply(growth_levels, function(gr)
      cbind(unfished_lengths(k, gr), growth = growth_labels[[gr]]))) |>
      group_by(growth) |> mutate(N = 100 * N / sum(N)) |> ungroup() |>   # percent of fish
      dplyr::filter(L <= xmax[[k]] + 20) |>
      mutate(growth = factor(growth, names(growth_colors)), spn = species_name[[k]])
    marks <- data.frame(x = c(p$mat_size, p$memorable_size, p$trophy_size),
                        label = param_pm(c("L50", "Memorable", "Trophy")))
    dd <- ggplot(ld, aes(L, N, colour = growth)) +
      geom_vline(xintercept = p$mat_size, linetype = 3, colour = "grey45") +
      geom_vline(xintercept = c(p$memorable_size, p$trophy_size), linetype = 2, colour = "grey60") +
      geom_text(data = marks, aes(x = x, y = Inf, label = label), inherit.aes = FALSE, angle = 90,
                hjust = 1.1, vjust = -0.4, size = 2.3, colour = "grey35", parse = TRUE) +
      geom_line(linewidth = 0.7) + facet_grid(spn ~ .) +
      scale_colour_manual(values = growth_colors, name = NULL) +
      scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) + xlim +
      labs(x = NULL, y = "Percent of fish\nper 10-mm class") + th +
      theme(legend.position = "none")
    # Lengths open to harvest under each regulation, right under the length
    # distribution and on its length axis: one row per regulation, the same
    # row spacing for every species (fewer regulations leave the lower rows
    # empty)
    bars <- harvest_bars(k, 2000) + xlim +
      labs(x = NULL, y = NULL) + th +
      theme(panel.border = element_blank(), panel.grid = element_blank(),
            axis.text.x = element_blank(), axis.ticks = element_blank(),
            axis.text.y = element_text(size = 6.5, colour = "black"),
            plot.margin = margin(0, 5.5, 2, 5.5))
    # Panel tops and bottoms line up across the row; the bars line up with
    # the length distribution's panel; the other columns leave that space empty
    row <- align_plots(a, bb, cc, dd, align = "h", axis = "tb")
    col4 <- align_plots(row[[4]], bars, align = "v", axis = "lr")
    stack <- function(top, bottom = NULL) plot_grid(top, bottom, ncol = 1, rel_heights = c(1, 0.3))
    plot_grid(stack(row[[1]]), stack(row[[2]]), stack(row[[3]]), stack(col4[[1]], col4[[2]]),
              nrow = 1, rel_widths = c(1, 1, 1, 1.3))
  }
  key <- legend_of(
    ggplot(data.frame(g = factor(rep(names(growth_colors), each = 2), names(growth_colors)),
                      x = rep(0:1, 3), y = 0),
           aes(x, y, colour = g)) + geom_line(linewidth = 0.7) +
      scale_colour_manual(values = growth_colors, name = "Unfished length distribution:") +
      th + theme(legend.position = "bottom"))
  p <- plot_grid(plotlist = lapply(species, row_plots), ncol = 1)
  plot_grid(p, ggdraw() + draw_label("Total length (mm)", size = 10), key,
            ncol = 1, rel_heights = c(1, 0.035, 0.04))
}


# Curves running side by side on the page are nudged apart (used by Figure 2
# and the sensitivity curve figures). `d` has columns panel, scen, U, YPR and
# SPR; W and H are the panel width and height in inches and yspan the SPR
# axis span. Returns `d` with YPR and SPR moved and the move in `shift`.
# Where curves run on top of each other, nudge them apart on the page, like
# parallel lines on a transit map. Along the line at right angles to a curve
# through each of its points, curves closer than `gap` inches are spread to
# that gap by the smallest moves that do it (least squares, so a bundle stays
# centered on its true position), and curves already `gap` or more apart are
# not moved. Only curves running side by side are spread: a curve that meets
# another at more than 30 degrees (one hooking back across the others) is
# left out, and between 10 and 30 degrees it counts in part, so it crosses
# cleanly instead of shoving the others aside. Curves keep their order at
# 50% SPR, so a curve that hooks back ends up on the inside and does not
# have to cross the others, and curves that run together do not braid. A
# curve that truly crosses its neighbor by more than a gap swaps order, and
# the two orders are blended near the swap so the curves cross smoothly. The
# gap opens over the first `fan` inches of each curve, so every curve still
# starts at SPR 100% and the bundle fans out from there, and closes over the
# last `fan` inches, so every curve also ends at its true value; a neighbor
# counts less as it nears its end, so curves ease back where one stops. The nudge is full
# where SPR is 50% or more and fades to nothing at 30% SPR, so curves sit at
# their true values where they cross 30% SPR and below.
nudge_curves <- function(d, W, H, yspan, gap = 0.06, fan = 1, spr_full = 0.5, spr_zero = 0.3,
                         side_by_side = 10, crossing = 30) {
  # Signed distance from each point (X, Y) along its normal (nx, ny) to the
  # nearest crossing of curve (bx, by) (row 1), the cosine of the angle
  # between the two curves there (row 2), and the segment of (bx, by) it
  # crosses (row 3); NA where the line misses that curve
  offsets <- function(X, Y, nx, ny, bx, by) {
    x1 <- head(bx, -1); y1 <- head(by, -1); dx <- diff(bx); dy <- diff(by)
    vapply(seq_along(X), function(p) {
      det <- ny[p] * dx - nx[p] * dy
      rx <- x1 - X[p]; ry <- y1 - Y[p]
      lam <- (ry * dx - rx * dy) / det
      mu  <- (nx[p] * ry - ny[p] * rx) / det
      j <- which(is.finite(lam) & mu >= 0 & mu <= 1 & abs(lam) < 1)
      if (!length(j)) return(c(NA_real_, NA_real_, NA_real_))
      j <- j[which.min(abs(lam[j]))]
      c(lam[j], abs(det[j]) / sqrt(dx[j]^2 + dy[j]^2), j)
    }, numeric(3))
  }
  c_in <- cos(side_by_side * pi / 180); c_out <- cos(crossing * pi / 180)
  # Running mean over 9 points; the window narrows near the ends so the first
  # point (U = 0) keeps no shift
  smooth9 <- function(x) {
    n <- length(x)
    vapply(seq_len(n), function(i) { h <- min(4, i - 1, n - i); mean(x[(i - h):(i + h)]) }, 0)
  }
  # Positions moved to at least `gp` apart with the least total squared move,
  # keeping the curves in order `o`
  spread_in <- function(pos, o, gp) {
    s <- gp * (seq_along(o) - 1)
    q <- numeric(length(o)); q[o] <- (if (length(o) > 1) isoreg(pos[o] - s)$yf else pos[o]) + s
    q
  }
  # Shift of the first curve among curves at offsets `pos` with ranks `k`.
  # Curves keep their rank order until one has crossed a gap past its
  # neighbor; near that point the two orders are blended, so the curves
  # cross smoothly instead of jumping
  shift1 <- function(pos, k, gp) {
    key <- pos + gap * k; o <- order(key); q0 <- spread_in(pos, o, gp)[1]; q <- q0
    dk  <- diff(key[o])
    for (m in which(dk < 0.5 * gap)) {
      om <- o; om[m:(m + 1)] <- o[(m + 1):m]
      w  <- 1 - dk[m] / (0.5 * gap); w <- 0.5 * w^2 * (3 - 2 * w)
      q  <- q + w * (spread_in(pos, om, gp)[1] - q0)
    }
    q
  }
  d <- d |> group_by(panel) |> mutate(xspan = 1.06 * max(YPR)) |> ungroup() |>
    mutate(X = YPR / xspan * W, Y = SPR / yspan * H)
  sc <- d |> group_by(panel, scen) |>
    summarise(score = approx(SPR, YPR, xout = spr_full, rule = 2, ties = mean)$y,
              .groups = "drop") |>
    group_by(panel) |> mutate(k = rank(score, ties.method = "first") - (n() + 1) / 2) |>
    ungroup()
  d <- left_join(d, select(sc, panel, scen, k), by = c("panel", "scen")) |>
    group_by(panel, scen) |> arrange(U, .by_group = TRUE) |>
    mutate(tx = lead(X, default = last(X)) - lag(X, default = first(X)),
           ty = lead(Y, default = last(Y)) - lag(Y, default = first(Y)),
           nx = -ty / sqrt(tx^2 + ty^2), ny = tx / sqrt(tx^2 + ty^2),
           s = c(0, cumsum(sqrt(diff(X)^2 + diff(Y)^2))),
           r = pmin(1, s / fan), r = r * (2 - r),
           re = pmin(1, (max(s) - s) / fan), re = re * (2 - re)) |>
    ungroup()
  d$q <- 0
  for (gr in unique(d$panel)) {
    i  <- which(d$panel == gr)
    cv <- split(i, droplevels(d$scen[i]))
    kk <- vapply(cv, function(j) d$k[j[1]], 0)
    for (a in seq_along(cv)) {
      ia  <- cv[[a]]
      o   <- lapply(cv[-a], function(ib) offsets(d$X[ia], d$Y[ia], d$nx[ia], d$ny[ia],
                                                 d$X[ib], d$Y[ib]))
      lam <- vapply(o, function(m) m[1, ], numeric(length(ia)))
      wt  <- pmin(pmax((vapply(o, function(m) m[2, ], numeric(length(ia))) - c_out) /
                         (c_in - c_out), 0), 1)   # matrix first, so it keeps its dims
      wt  <- wt^2 * (3 - 2 * wt)
      # A neighbor counts less as it nears its own end, so a curve that ends
      # early lets the others ease back instead of jumping
      jm  <- vapply(o, function(m) m[3, ], numeric(length(ia)))
      nb  <- cv[-a]
      wt  <- wt * vapply(seq_along(nb), function(b) {
        e <- rep(NA_real_, length(ia)); ok <- !is.na(jm[, b])
        e[ok] <- d$re[nb[[b]]][jm[ok, b]]
        e
      }, numeric(length(ia)))
      ko  <- kk[-a]
      d$q[ia] <- vapply(seq_along(ia), function(p) {
        gp   <- gap * d$r[ia[p]] * d$re[ia[p]]
        ok   <- !is.na(lam[p, ]) & wt[p, ] > 0
        full <- ok & wt[p, ] >= 1
        q0   <- shift1(c(0, lam[p, full]), c(kk[a], ko[full]), gp)
        q    <- q0
        for (j in which(ok & !full)) {   # curves partly side by side count in part
          inc <- full | seq_along(ko) == j
          q <- q + wt[p, j] * (shift1(c(0, lam[p, inc]), c(kk[a], ko[inc]), gp) - q0)
        }
        q
      }, 0)
    }
  }
  d |> group_by(panel, scen) |>
    mutate(q = smooth9(q),
           g = pmin(1, pmax(0, (SPR - spr_zero) / (spr_full - spr_zero))),
           shift = q * g^2 * (3 - 2 * g),
           YPR = (X + shift * nx) * xspan / W, SPR = (Y + shift * ny) * yspan / H) |>
    ungroup() |> select(-X, -Y, -tx, -ty, -nx, -ny, -s, -r, -re, -q, -g)
}

# ── Figure 2: SPR against yield per recruit ──────────────────────────────────
# One row of panels per row of fig_blocks and one column per growth rate; each
# curve runs from Ueff = 0 (SPR 100%, no yield) to the largest effective rate
# (all fully vulnerable fish caught). A filled circle on each curve marks the
# middle effective rate of the stochastic runs, as in the sensitivity curve
# figures. Regulation legends sit to the right, one for both Largemouth Bass
# blocks. The dashed line is 30% SPR (labeled on the SPR axis). Curves and circles are at their model values; nudge = TRUE spreads
# curves that run on top of each other (nudge_curves()), which moves them off
# their values by up to about 5 SPR points. `res` is the results table from
# scripts/deterministic_grid.rds. Made for a 7 x 8.2 in. page.
fig_tradeoff <- function(res, blocks = blocks_in(res), nudge = FALSE) {
  W <- 1.55; H <- 1.6; yspan <- 1.02 * 1.1   # panel size on the page (in.) and SPR axis span
  n <- nrow(blocks)
  plots <- lapply(seq_len(n), function(i) {
    b <- blocks[i, ]; sp <- b$species; lv <- species_figs[[sp]]$scen_levels
    midU <- block_targets(sp, b$release)[2]
    d <- block_rows(res, sp, b$release) |> arrange(U) |>
      transmute(scen = factor(scenario, lv), growth_f = growth_factor(growth_preset), U, YPR, SPR,
                panel = growth_f)
    if (nudge) {
      d <- nudge_curves(d, W, H, yspan)
      message(sprintf("Figure 2, %s: curves nudged by at most %.2f SPR percentage points",
                      b$title, 100 * max(abs(d$shift)) / H * yspan))
    }
    d <- mutate(d, spn = b$strip)
    pts  <- dplyr::filter(d, U == midU)
    note <- data.frame(growth_f = factor(levels(droplevels(d$growth_f))[1], levels(d$growth_f)),
                       spn = b$strip, text = param_pm(paste0("Circles: U = ", sub("\\.0%$", "%", u_percent(midU)))))
    top <- i == 1; bottom <- i == n
    ggplot(d, aes(YPR, SPR)) +
      geom_hline(yintercept = 0.3, linetype = 2, colour = "grey60") +
      geom_path(aes(colour = scen, linetype = scen), linewidth = 0.5) +
      geom_point(data = pts, aes(fill = scen), shape = 21, size = 1.7, colour = "black",
                 stroke = 0.3, show.legend = FALSE) +
      geom_text(data = note, aes(x = -Inf, y = -Inf, label = text), hjust = -0.05, vjust = -0.7,
                size = 2.2, colour = "grey25", parse = TRUE) +
      facet_grid(spn ~ growth_f, scales = "free_x") +
      scale_colour_manual(values = reg_colors[lv], guide = "none") +
      scale_fill_manual(values = reg_colors[lv], guide = "none") +
      scale_linetype_manual(values = reg_linetypes(lv), guide = "none") +
      end_axis() +
      scale_y_continuous(labels = scales::percent, breaks = c(0, 0.3, 0.5, 1)) +
      coord_cartesian(ylim = c(0, 1.02)) +
      labs(x = if (bottom) "Yield per recruit (kg)" else NULL, y = "SPR") +
      theme_fig(base_size = 9) +
      theme(panel.grid.minor = element_blank(), legend.position = "none",
            strip.text.x = if (top) element_text(size = 8) else element_blank(),
            strip.text.y = element_text(size = 7.5),
            axis.text = element_text(size = 7), panel.spacing.x = unit(1.1, "lines"),
            plot.margin = margin(if (top) 3 else 5, 3, 2, 3))
  })
  # One legend per species, beside its blocks (both Largemouth Bass blocks
  # share one). Where regulations were run at two discard mortalities, each
  # regulation gets one solid entry and D gets its own two gray entries
  # (solid 0.05, dashed 0.30), so every label fits on one line.
  heights <- ifelse(seq_len(n) == 1, 1.1, 1) + ifelse(seq_len(n) == n, 0.12, 0)
  groups  <- split(seq_len(n), factor(blocks$species, unique(blocks$species)))
  legends <- lapply(groups, function(ix) {
    lv <- species_figs[[blocks$species[ix[1]]]]$scen_levels
    if (any(grepl("D = 0.30", lv))) {
      base <- unique(sub(", D = .*$", "", lv))
      cols <- unname(reg_colors[lv[match(base, sub(", D = .*$", "", lv))]])
      lab  <- c(base, "D = 0.05", "D = 0.30")
      lgd  <- line_legend(lab, c(cols, "grey65", "grey65"),
                          c(rep("solid", length(base)), "solid", "22"))
    } else lgd <- line_legend(lv, reg_colors[lv], reg_linetypes(lv))
    ggdraw() + draw_grob(lgd)
  })
  al   <- align_plots(plotlist = plots, align = "v", axis = "lr")
  left <- plot_grid(plotlist = al, ncol = 1, rel_heights = heights)
  right <- plot_grid(plotlist = legends, ncol = 1,
                     rel_heights = vapply(groups, function(ix) sum(heights[ix]), 0))
  plot_grid(left, right, nrow = 1, rel_widths = c(4.95, 2.05))
}


# Ratio axes (log2) labelled as percent change. Each panel's axis runs from a
# labelled tick at or below its lowest value to a labelled tick at or above
# its highest, always including 0% (ratio 1), so every point sits between
# two labelled ticks. Ticks in between are added in order of preference when
# at least a third of the axis width from every tick already chosen, so
# labels never collide.
pct_lab <- function(b) ifelse(abs(b - 1) < 1e-9, "0%", sprintf("%+.0f%%", 100 * (b - 1)))
nice_ratios <- c(0.05, 0.1, 0.125, 0.2, 0.25, 0.4, 0.5, 0.6, 0.75, 0.8, 0.9, 1, 1.1, 1.25, 1.5,
                 1.75, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 16, 20, 32)
ratio_limits <- function(lims) {
  lo <- min(lims, 1, na.rm = TRUE); hi <- max(lims, 1, na.rm = TRUE)
  if (hi / lo < 1.1) { lo <- lo / 1.05; hi <- hi * 1.05 }   # all values near 0%
  c(max(nice_ratios[nice_ratios <= lo * (1 + 1e-9)]),
    min(nice_ratios[nice_ratios >= hi * (1 - 1e-9)]))
}
# `lims` here are the axis limits after ggplot's small padding, so the end
# ticks are the nice ratios just inside them (the ratio_limits() values)
ratio_breaks <- function(lims) {
  ends <- c(min(nice_ratios[nice_ratios >= lims[1] * (1 - 1e-9)]),
            max(nice_ratios[nice_ratios <= lims[2] * (1 + 1e-9)]))
  r <- log2(ends); w <- diff(r); out <- ends
  # 0% gets a label unless it sits right next to an end tick
  if (all(abs(r) >= w / 8)) out <- c(out, 1)
  for (b in c(2, 0.5, 4, 0.25, 1.5, 0.75, 3, 8, 1.25, 2.5, 6, 1.75, 0.6, 0.4, 0.8, 1.1, 0.9,
              0.125, 10, 5, 16))
    if (log2(b) > r[1] && log2(b) < r[2] && all(abs(log2(b) - log2(out)) >= w / 3))
      out <- c(out, b)
  sort(unique(out))
}

# SPR, YPR, MPR and TPR of each regulation relative to no regulation at the
# middle exploitation rate, for one block (Figure 4 and the sensitivity
# figures). `d` is block_rows() output, so U is the effective rate; `extra`
# names columns (such as setting) that keep their own no-regulation value.
# A Largemouth Bass regulation at D = 0.30 is compared with no regulation at
# D = 0.30 (reference_of()).
change_rows <- function(d, species_key, release, extra = character()) {
  midU <- block_targets(species_key, release)[2]
  d |> dplyr::filter(abs(U - midU) < 1e-8) |>
    dplyr::select(all_of(c(extra, "scenario", "growth_preset", "SPR", "YPR", "MPR", "TPR"))) |>
    tidyr::pivot_longer(c(SPR, YPR, MPR, TPR), names_to = "metric") |>
    group_by(across(all_of(c(extra, "growth_preset", "metric")))) |>
    mutate(ratio = value / value[match(reference_of(scenario), scenario)]) |> ungroup() |>
    dplyr::filter(!scenario %in% no_reg_levels)
}

# ── Figure 4: change from no regulation ──────────────────────────────────────
# SPR, YPR, memorable fish (MPR) and trophy fish (TPR) per recruit under each
# regulation relative to no regulation at the same release share and catch
# rate, at the middle exploitation rate, on a log axis so a halving and a
# doubling are the same distance from 0%. One block per row of fig_blocks;
# each output's axis is the same in every block. Points are growth rates.
fig_change <- function(res, blocks = blocks_in(res)) {
  ch <- bind_rows(lapply(seq_len(nrow(blocks)), function(i) {
    b <- blocks[i, ]
    change_rows(block_rows(res, b$species, b$release), b$species, b$release) |>
      mutate(block = i)
  })) |>
    mutate(metric = factor(metric, c("SPR", "YPR", "MPR", "TPR")),
           growth_f = growth_factor(growth_preset))
  # The smallest and largest change of each output over all blocks, drawn
  # invisibly in every block so the axes match
  ext <- ch |> group_by(metric) |>
    reframe(ratio = c(min(ratio, na.rm = TRUE), max(ratio, na.rm = TRUE)))
  plots <- lapply(seq_len(nrow(blocks)), function(i) {
    b <- blocks[i, ]; lv <- species_figs[[b$species]]$scen_levels
    regs <- rev(setdiff(lv, no_reg_levels))
    d <- dplyr::filter(ch, block == i) |>
      mutate(scen = factor(scenario, regs), spn = species_name[[b$species]])
    d$y <- as.numeric(d$scen) + c(0.22, 0, -0.22)[as.integer(d$growth_f)]
    ggplot(d, aes(ratio, y)) + geom_vline(xintercept = 1, colour = "grey50") +
      geom_blank(data = ext, aes(x = ratio, y = 1), inherit.aes = FALSE) +
      geom_segment(aes(x = 1, xend = ratio, yend = y), colour = "grey75", linewidth = 0.3) +
      geom_point(aes(shape = growth_f, fill = growth_f), size = 2.1) +
      scale_y_continuous(breaks = seq_along(regs), labels = param_text(regs),
                         limits = c(0.6, length(regs) + 0.4), expand = expansion(add = 0)) +
      scale_x_continuous(trans = "log2", limits = ratio_limits, breaks = ratio_breaks,
                         labels = pct_lab) +
      scale_shape_manual(values = c(21, 24, 22), name = NULL, drop = FALSE) +
      scale_fill_manual(values = c("#fee090", "#91bfdb", "#4575b4"), name = NULL, drop = FALSE) +
      facet_grid(spn ~ metric, scales = "free_x") +
      labs(x = if (i == nrow(blocks)) "Change from no regulation (log scale)" else NULL, y = NULL) +
      theme_line() + theme(panel.grid.major.y = element_blank(), legend.position = "none",
                           panel.spacing.x = unit(1.8, "lines"))
  })
  key <- legend_of(plots[[1]] + theme(legend.position = "bottom"))
  al <- align_plots(plotlist = plots, align = "v", axis = "lr")
  parts <- unlist(lapply(seq_along(al), function(i)
    list(block_title(blocks$title[i]), ggdraw(al[[i]]))), recursive = FALSE)
  heights <- unlist(lapply(seq_along(al), function(i) c(0.13, if (i == length(al)) 1.12 else 1)))
  plot_grid(plotlist = c(parts, list(key)), ncol = 1, rel_heights = c(heights, 0.12))
}


# ── Figure 5: Largemouth Bass, what a regulation adds and what release deaths cost ──
# From the stochastic runs (means of the replicates) at one capture rate (U0,
# default 25%). Rows: growth scenario, each with what the 305-mm minimum and
# the 305-508 mm protected slot add over no regulation at the same discard
# mortality (dark bars D = 0.05, light bars D = 0.30) above what raising D from
# 0.05 to 0.30 costs under each regulation (gray). Columns: SPR (percentage
# points) and memorable fish per 100 recruits, each at 55% and 90% release;
# both release columns of a metric share one scale. Differences of means, so
# no intervals. `summ` is summarise_results() of the Largemouth Bass runs at
# the main growth CV, with short scenario names. Made for a 7 x 6.35 in. page.
fig_lmb_levers <- function(summ, U0 = 0.25) {
  growth_lab <- c(slow = "Slow growth", moderate = "Moderate growth", fast = "Fast growth")
  short_rule <- c("No regulation" = "No regulation", "Min. 305 mm" = "Min. 305 mm",
                  "Protected slot 305-508 mm" = "Slot 305\u2013508 mm")
  long_col <- c("No regulation" = "No regulation", "Min. 305 mm" = "Min. 305 mm, D = 0.05",
                "Protected slot 305-508 mm" = "Protected slot 305-508 mm, D = 0.05")
  blk <- c(adds = "Regulation adds", costs = "Release deaths cost")
  mlabs <- c(SPR = "Change in SPR (percentage points)",
             MPR = "Change in memorable fish per 100 recruits")
  minus <- function(x) gsub("-", "\u2212", x)
  d <- summ |>
    dplyr::filter(abs(U - U0) < 1e-9) |>
    mutate(rule = sub(", D = .*$", "", scenario),
           D = ifelse(DisMort > 0.2, "D30", "D05"),
           release = sprintf("%d%% released\n(U = %s)", round(100 * release_legal),
                             u_percent(Ueff_mean)))
  one <- function(metric, scale) {
    w <- d |> transmute(growth_preset, release, rule, D, value = scale * .data[[paste0(metric, "_mean")]]) |>
      tidyr::pivot_wider(names_from = D, values_from = value)
    nr <- w |> dplyr::filter(rule == "No regulation") |>
      select(growth_preset, release, nr05 = D05, nr30 = D30)
    gain <- w |> dplyr::filter(rule != "No regulation") |>
      left_join(nr, by = c("growth_preset", "release")) |>
      transmute(growth_preset, release, rule, D05 = D05 - nr05, D30 = D30 - nr30) |>
      tidyr::pivot_longer(c(D05, D30), names_to = "kind", values_to = "value") |>
      mutate(block = "adds")
    cost <- w |> transmute(growth_preset, release, rule, kind = "cost", value = D30 - D05, block = "costs")
    bind_rows(gain, cost) |> mutate(metric = mlabs[[metric]])
  }
  ld <- bind_rows(one("SPR", 100), one("MPR", 1)) |>
    mutate(lab = minus(sprintf("%+.1f", value)),
           metric = factor(metric, mlabs),
           release = factor(release),
           growth = factor(growth_lab[growth_preset], growth_lab),
           block = factor(blk[block], blk),
           base = unname(reg_colors[long_col[rule]]),
           fill = case_when(kind == "cost" ~ "#7A7A7A",
                            kind == "D30" ~ vapply(base, lighten, "", amount = 0.55),
                            TRUE ~ base),
           rule = factor(short_rule[rule], rev(short_rule)),
           kind = factor(kind, c("D30", "D05", "cost")))
  # One x range per metric, padded for the labels, shared by both release columns
  rng <- ld |> group_by(metric) |> summarise(lo = min(0, value), hi = max(0, value)) |>
    mutate(pad = 0.24 * (hi - lo), lo = lo - pad, hi = hi + pad)
  blank <- ld |> distinct(metric, release, growth, block, rule) |> left_join(rng, by = "metric") |>
    tidyr::pivot_longer(c(lo, hi), values_to = "value")
  ggplot(ld, aes(value, rule, group = kind)) +
    geom_col(aes(fill = fill), position = position_dodge(width = 0.82), width = 0.78) +
    geom_blank(data = blank, aes(value, rule), inherit.aes = FALSE) +
    geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.35) +
    geom_text(aes(label = lab, hjust = ifelse(value < 0, 1.12, -0.12)),
              position = position_dodge(width = 0.82), size = 1.95) +
    ggh4x::facet_nested(growth + block ~ metric + release, scales = "free", space = "free_y",
                        switch = "y", nest_line = element_line(colour = "grey40", linewidth = 0.3)) +
    scale_fill_identity() +
    scale_x_continuous(labels = function(x) minus(as.character(x)), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_fig(base_size = 7.5) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "grey93"),
          strip.placement = "outside", strip.background = element_blank(),
          strip.text.y.left = element_text(angle = 90, size = 6.5, margin = margin(0, 2, 0, 2)),
          strip.text.x = element_text(size = 6.8, margin = margin(2, 0, 2, 0)),
          axis.text.y = element_text(size = 6.3), axis.text.x = element_text(size = 6),
          axis.ticks.y = element_blank(),
          panel.spacing.x = unit(0.35, "lines"), panel.spacing.y = unit(0.25, "lines"),
          plot.margin = margin(4, 6, 4, 4))
}


# ── Figure 6: White Crappie exposure to harvest before memorable size ────────
# Memorable and trophy fish left, as a percentage of the number with no
# fishing, against the years a fish is open to harvest before it reaches that
# length, for every regulation (color) and growth rate (shape). Log y axis, so
# the exponential fit is a straight line, drawn over the range of the points;
# r is the correlation on that log scale. Largemouth Bass runs differ in
# discard mortality (D), which kills released fish whatever their exposure to
# harvest, so each D gets its own fit and r.
exposure_data <- function(res, exposure, species_key, release, targets) {
  sp <- get_species_preset(species_key); cfg <- species_figs[[species_key]]
  lab_m <- sprintf("Memorable fish (%d mm)", sp$memorable_size)
  lab_t <- sprintf("Trophy fish (%d mm)", sp$trophy_size)
  ex <- block_rows(exposure, species_key, release)
  d <- block_rows(res, species_key, release) |> group_by(scenario, growth_preset) |>
    mutate(MPR = MPR / MPR[U == 0], TPR = TPR / TPR[U == 0]) |> ungroup() |>
    dplyr::filter(U %in% targets) |>
    left_join(select(ex, scenario, growth_preset, memorable_years, trophy_years),
              by = c("scenario", "growth_preset"))
  d$Dgrp <- if ("DisMort" %in% names(d) && length(unique(d$DisMort)) > 1)
    ifelse(d$DisMort > 0.1, "D = 0.30", "D = 0.05") else "D = 0.05"
  long <- bind_rows(
    transmute(d, scenario, growth_preset, U, Dgrp, years = memorable_years, value = MPR, metric = lab_m),
    transmute(d, scenario, growth_preset, U, Dgrp, years = trophy_years, value = TPR, metric = lab_t)) |>
    mutate(metric = factor(metric, c(lab_m, lab_t)), reg = factor(scenario, cfg$scen_levels),
           growth_f = growth_factor(growth_preset),
           Ulab = factor(paste0("U = ", u_percent(U)), paste0("U = ", u_percent(targets))))
  fits <- long |> group_by(metric, Ulab, Dgrp) |>
    group_modify(~ {
      m  <- lm(log(value) ~ years, data = .x)
      xs <- seq(min(.x$years), max(.x$years), length.out = 50)
      data.frame(years = xs, value = exp(predict(m, data.frame(years = xs))),
                 r = cor(.x$years, log(.x$value)))
    }) |> ungroup()
  two <- length(unique(long$Dgrp)) > 1
  rlab <- fits |> group_by(metric, Ulab, Dgrp) |> summarise(r = first(r), .groups = "drop") |>
    group_by(metric, Ulab) |>
    summarise(text = paste(if (two) sprintf("%s: r = %.3f", Dgrp, r) else sprintf("r = %.3f", r),
                           collapse = "\n"), .groups = "drop")
  list(long = long, fits = fits, rlab = rlab, cfg = cfg)
}

# Nudge points that sit (almost) on top of each other sideways, so each
# shows. Points are placed in regulation then growth order; a point within
# `gap` years (about half a point's width) and `dy` log10 units of one already
# placed moves by the smallest multiple of `step` years (right, then left;
# never below 0) that clears it, so overlapping points still overlap by about
# half. The fits and r use the unshifted years.
nudge_overlaps <- function(x, y, step = 0.01, gap = 0.035, dy = 0.02) {
  ly <- log10(y); out <- x; placed <- integer()
  steps <- c(0, rbind(seq_len(12), -seq_len(12))) * step
  for (i in seq_along(x)) {
    for (s in steps) {
      if (x[i] + s < 0) next
      clash <- abs(out[placed] - (x[i] + s)) < gap - 1e-9 & abs(ly[placed] - ly[i]) < dy
      if (!any(clash)) { out[i] <- x[i] + s; break }
    }
    placed <- c(placed, i)
  }
  out
}

exposure_fit_lty <- c("D = 0.05" = "solid", "D = 0.30" = "22")
# Fit-line legend labels for the breaks present (plotmath, D in italics)
fit_labels <- function(lab) function(b) param_text(lab[b])
exposure_fit_labels <- fit_labels(c("D = 0.05" = "Fit (Largemouth Bass: D = 0.05)",
                                    "D = 0.30" = "Fit, Largemouth Bass D = 0.30"))
exposure_y_title <- "Fish left, % of the number with no fishing (log scale)"
exposure_x_title <- "Years vulnerable to harvest before reaching the size (mean over fish that reach it)"

exposure_layers <- function(e, y_lim, x_max = NA) list(
  geom_line(data = e$fits, aes(linetype = Dgrp), colour = "grey55"),
  # See-through fills so stacked points show through; xp nudges exact overlaps
  geom_point(aes(x = xp, fill = reg, shape = growth_f), size = 2.6, stroke = 0.35, colour = "grey15",
             alpha = 0.75),
  geom_text(data = e$rlab, aes(x = -Inf, y = y_lim[1] * 1.05, label = param_pm(text)), hjust = -0.08,
            vjust = 0, size = 2.4, colour = "grey35", parse = TRUE),
  scale_fill_manual(values = scenario_colors(e$cfg$scen_levels), labels = param_text, name = NULL),
  scale_shape_manual(values = c(21, 24, 22), name = NULL),
  scale_linetype_manual(values = exposure_fit_lty, name = NULL, labels = exposure_fit_labels),
  scale_y_log10(labels = scales::percent, breaks = e_ticks, limits = y_lim),
  scale_x_continuous(limits = c(0, x_max), expand = expansion(mult = c(0.02, 0.05))))

fig_exposure <- function(res, exposure, species_key = "white_crappie", release = NULL) {
  rel <- if (is.null(release)) fig_blocks$release[fig_blocks$species == species_key][1] else release
  e <- exposure_data(res, exposure, species_key, rel, block_targets(species_key, rel))
  e$long <- e$long |> arrange(metric, Ulab, reg, growth_f) |> group_by(metric, Ulab) |>
    mutate(xp = nudge_overlaps(years, value)) |> ungroup()
  y_lim <- bracket_ticks(e_ticks)(c(min(e$long$value, 0.04), 1))
  ggplot(e$long, aes(years, value)) + exposure_layers(e, y_lim) +
    facet_grid(metric ~ Ulab, switch = "y", labeller = labeller(Ulab = param_labeller())) +
    guides(fill = guide_legend(override.aes = list(shape = 21, size = 3, alpha = 1), nrow = 2, byrow = TRUE,
                               order = 1),
           shape = guide_legend(order = 2), linetype = "none") +
    labs(x = exposure_x_title, y = exposure_y_title) +
    theme_fig(base_size = 10) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom", legend.box = "vertical",
          legend.spacing.y = unit(0, "lines"), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90))
}

# ── Figure S21: exposure to harvest, every block (stochastic runs) ──────────
# Figure 6 for every species and Largemouth Bass release share, at the middle
# effective exploitation rate of each, from the stochastic runs at the main
# growth CV: for each regulation and growth rate, the mean memorable and
# trophy fish left over the replicates (point), as a percentage of the number
# with no fishing, with the 2.5 to 97.5 percentiles of the replicates
# (vertical bar), against the years open to harvest before the length. The
# fit and r use the means. The numbers with no fishing and the years come
# from the deterministic runs (scripts/deterministic_grid.rds), which have the
# same settings. `stoch` holds the stochastic replicates of every species
# (read_results()); `res` and `exposure` are the deterministic results (at
# least their U = 0 rows) and exposure years, as for fig_exposure().
exposure_stoch_data <- function(stoch, res, exposure, species_key, release, target,
                                main_cv = 0.15) {
  sp <- get_species_preset(species_key); cfg <- species_figs[[species_key]]
  ref <- block_rows(res, species_key, release) |> dplyr::filter(U == 0) |>
    transmute(short = scenario, growth_preset, D_reg = DisMort,
              MPR0 = MPR, TPR0 = TPR)
  yrs <- block_rows(exposure, species_key, release) |>
    transmute(short = scenario, growth_preset,
              mem_years = memorable_years, tro_years = trophy_years)
  d <- block_rows(stoch, species_key, release)
  if ("growth_cv" %in% names(d)) d <- d[abs(d$growth_cv - main_cv) < 1e-9, , drop = FALSE]
  s <- d[abs(d$U - target) < 1e-6, c("scenario", "growth_preset", "MPR", "TPR")] |>
    mutate(short = scenario) |>
    inner_join(ref, by = c("short", "growth_preset")) |>
    inner_join(yrs, by = c("short", "growth_preset")) |>
    mutate(m = MPR / MPR0, t = TPR / TPR0) |>
    group_by(short, growth_preset, mem_years, tro_years, DisMort = D_reg) |>
    summarise(m_mean = mean(m), m_lo = quantile(m, 0.025), m_hi = quantile(m, 0.975),
              t_mean = mean(t), t_lo = quantile(t, 0.025), t_hi = quantile(t, 0.975),
              .groups = "drop")
  lab_m <- sprintf("(%d mm)", sp$memorable_size); lab_t <- sprintf("(%d mm)", sp$trophy_size)
  main <- bind_rows(
    transmute(s, short, growth_preset, DisMort, years = mem_years, value = m_mean,
              lo = m_lo, hi = m_hi, metric_col = "Memorable fish", size = lab_m),
    transmute(s, short, growth_preset, DisMort, years = tro_years, value = t_mean,
              lo = t_lo, hi = t_hi, metric_col = "Trophy fish", size = lab_t)) |>
    mutate(reg = factor(short, cfg$scen_levels), growth_f = growth_factor(growth_preset),
           Dgrp = if (length(unique(DisMort)) > 1) ifelse(DisMort > 0.1, "D = 0.30", "D = 0.05")
                  else "D = 0.05")
  fits <- main |> group_by(metric_col, Dgrp) |>
    group_modify(~ {
      m  <- lm(log(value) ~ years, data = .x)
      xs <- seq(min(.x$years), max(.x$years), length.out = 50)
      data.frame(years = xs, value = exp(predict(m, data.frame(years = xs))),
                 r = cor(.x$years, log(.x$value)))
    }) |> ungroup()
  two <- length(unique(main$Dgrp)) > 1
  rlab <- fits |> group_by(metric_col, Dgrp) |> summarise(r = first(r), .groups = "drop") |>
    group_by(metric_col) |>
    summarise(text = paste(if (two) sprintf("%s: r = %.3f", Dgrp, r) else sprintf("r = %.3f", r),
                           collapse = "\n"), .groups = "drop")
  list(main = main, fits = fits, rlab = rlab, cfg = cfg,
       sizes = distinct(main, metric_col, size))
}

fig_exposure_stoch <- function(stoch, res, exposure, blocks = blocks_in(stoch)) {
  es <- lapply(seq_len(nrow(blocks)), function(i) {
    b <- blocks[i, ]; u <- block_targets(b$species, b$release)[2]
    e <- exposure_stoch_data(stoch, res, exposure, b$species, b$release, u)
    sp_name <- sub("\n.*", "", b$strip)
    rel_txt <- if (grepl("\n", b$strip)) paste0(sub(".*\n", "", b$strip), ", ") else ""
    e$row <- sprintf("%s\n%sU = %s", sp_name, rel_txt, u_percent(u))
    for (k in c("main", "fits", "rlab", "sizes")) e[[k]]$row <- e$row
    e
  })
  y_lim <- bracket_ticks(e_ticks)(c(min(unlist(lapply(es, \(e) e$main$lo))), 1))
  x_max <- max(unlist(lapply(es, \(e) e$main$years)))
  rows <- lapply(seq_along(es), function(i) {
    e <- es[[i]]
    ggplot(e$main, aes(years, value)) +
      geom_line(data = e$fits, aes(linetype = Dgrp), colour = "grey55") +
      geom_errorbar(aes(ymin = lo, ymax = hi, colour = reg), width = 0, linewidth = 0.35,
                    alpha = 0.8, show.legend = FALSE) +
      geom_point(aes(fill = reg, shape = growth_f), size = 2.4, stroke = 0.35, colour = "grey15") +
      geom_text(data = e$rlab, aes(x = -Inf, y = y_lim[1] * 1.05, label = param_pm(text)),
                hjust = -0.08, vjust = 0, size = 2.4, colour = "grey35", parse = TRUE) +
      geom_text(data = e$sizes, aes(x = Inf, y = Inf, label = size), hjust = 1.08, vjust = 1.5,
                size = 2.6, colour = "grey35") +
      facet_grid(row ~ metric_col, switch = "y", labeller = labeller(row = param_labeller())) +
      scale_fill_manual(values = scenario_colors(e$cfg$scen_levels), labels = param_text, name = NULL) +
      scale_colour_manual(values = scenario_colors(e$cfg$scen_levels), guide = "none") +
      scale_shape_manual(values = c(21, 24, 22), name = NULL) +
      scale_linetype_manual(values = exposure_fit_lty, guide = "none") +
      scale_y_log10(labels = scales::percent, breaks = e_ticks, limits = y_lim) +
      scale_x_continuous(limits = c(0, x_max), expand = expansion(mult = c(0.02, 0.05))) +
      guides(fill = guide_legend(override.aes = list(shape = 21, size = 3), ncol = 1),
             shape = "none") +
      labs(x = if (i == length(es)) exposure_x_title else NULL, y = NULL) +
      theme_fig(base_size = 10) +
      theme(panel.grid.minor = element_blank(), legend.position = "right",
            legend.justification = "left", legend.key.height = unit(0.9, "lines"),
            legend.text = element_text(size = 8), strip.placement = "outside",
            panel.spacing.x = unit(1.2, "lines"),
            strip.text.y.left = element_text(angle = 90),
            strip.text.x = if (i == 1) element_text() else element_blank(),
            strip.background.x = if (i == 1) element_rect() else element_blank())
  })
  key_plot <- ggplot(bind_rows(lapply(es, \(e) e$main)), aes(years, value)) +
    geom_point(aes(shape = growth_f), size = 2.6) +
    geom_line(aes(linetype = Dgrp), colour = "grey55") +
    scale_shape_manual(values = c(21, 24, 22), name = NULL) +
    scale_linetype_manual(values = exposure_fit_lty, name = NULL,
                          labels = fit_labels(c("D = 0.05" = "Fit to means (bass: D = 0.05)",
                                                "D = 0.30" = "Fit to means, bass D = 0.30"))) +
    theme_fig(base_size = 10) + theme(legend.position = "bottom")
  key <- suppressWarnings(cowplot::get_legend(key_plot))
  body <- patchwork::wrap_plots(rows, ncol = 1)
  plot_grid(ggdraw() + draw_label(exposure_y_title, angle = 90, size = 10),
            plot_grid(body, key, ncol = 1, rel_heights = c(1, 0.05)),
            nrow = 1, rel_widths = c(0.03, 1))
}

# ── Violin figures (stochastic runs) ─────────────────────────────────────────
# Log10 y-axis for QPR, MPR, TPR and YPR (species_figs), from the lowest to
# the highest value shown (lo, hi), stretched to the labelled ticks on either
# side. Ticks are denser when the panel spans less of a decade. A log axis
# cannot reach zero.
log_y_axis <- function(lo, hi) {
  span  <- log10(hi / lo)
  steps <- if (span < 0.8) c(1, 1.5, 2, 3, 4, 5, 7)
           else if (span < 1.3) c(1, 1.5, 2, 3, 5, 7)
           else c(1, 2, 3, 5)
  ticks <- sort(as.vector(outer(steps, 10^(-5:3))))
  # The axis runs from the tick at or below the lowest value to the tick at
  # or above the highest, so every value sits between two labelled ticks
  t_lo <- max(ticks[ticks <= lo * (1 + 1e-9)])
  t_hi <- min(ticks[ticks >= hi * (1 - 1e-9)])
  scale_y_log10(limits = c(t_lo, t_hi),
                breaks = ticks[ticks >= t_lo & ticks <= t_hi],
                labels = scales::label_number(drop0trailing = TRUE))
}

# Axis title and y-axis for each output, from all the values a figure shows
# so the growth rows (and both Largemouth Bass release shares) share one
# scale. SPR runs from 0 (with the 30% reference line) and PSD is fitted to
# the data and labeled 0 to 100. QPR, MPR and TPR, and YPR where species_figs
# says so, use log10 axes so the regulations stay readable where values are
# small (equal vertical gaps are equal ratios); other YPR axes are fitted to
# the data.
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
# c("SPR", "YPR") or c("PSD", "MPR", "TPR")), with violins for each
# regulation side by side at each effective exploitation rate. Largemouth Bass
# results with both release shares give two sets of panels side by side, 55%
# release on the left, on the same y-axes, with one legend under both. Each
# column has one y-axis scale for all growth rows, so growth rates compare
# directly. `df` is that species' per-replicate results with short scenario
# labels. Points are means, with one shape per regulation, and bars the 2.5%
# and 97.5% quantiles. Species names go in the figure captions, not on the
# figure.
make_violin_figure <- function(df, species_key, metrics,
                               growths = c("slow", "moderate", "fast")) {
  cfg  <- species_figs[[species_key]]
  rels <- blocks_in(df)
  rels <- rels$release[rels$species == species_key]
  sets <- lapply(rels, function(r) {
    targets <- block_targets(species_key, r)
    d <- block_rows(df, species_key, r) |>
      dplyr::filter(U %in% targets) |>
      mutate(scenario = factor(scenario, levels = cfg$scen_levels),
             U_label  = factor(u_percent(U), levels = u_percent(sort(targets))))
    if (anyNA(d$scenario))
      stop("Regulations not in species_figs$", species_key, "$scen_levels: ",
           paste(unique(df$scenario[!df$scenario %in% cfg$scen_levels]), collapse = ", "))
    d
  })
  growths <- intersect(growths, unique(unlist(lapply(sets, `[[`, "growth_preset"))))
  axes    <- lapply(setNames(metrics, metrics), function(m)
    metric_y_axis(m, unlist(lapply(sets, `[[`, m)), ypr_log = cfg$ypr_log))
  dodge   <- position_dodge(width = 0.85)
  k       <- length(metrics)
  wide    <- length(sets) > 1

  panel <- function(d, g, m) {
    p <- ggplot(dplyr::filter(d, growth_preset == g),
                aes(x = U_label, y = .data[[m]], fill = scenario))
    if (m == "SPR")
      p <- p + geom_hline(yintercept = 0.30, linetype = "dashed",
                          colour = "grey40", linewidth = 0.5)
    p +
      geom_violin(position = dodge, width = 0.8, scale = "width", alpha = 0.6,
                  colour = "grey50", linewidth = 0.3, trim = TRUE) +
      stat_summary(aes(group = scenario),
                   fun.min = \(x) quantile(x, 0.025),
                   fun.max = \(x) quantile(x, 0.975),
                   geom = "linerange", position = dodge, colour = "black",
                   linewidth = 0.4, show.legend = FALSE) +
      stat_summary(aes(group = scenario, shape = scenario), fun = mean,
                   geom = "point", position = dodge, colour = "black",
                   size = 1.26, stroke = 0.28, show.legend = TRUE) +
      scale_fill_manual(values = scenario_colors(cfg$scen_levels), guide = "none") +
      scale_shape_manual(values = scenario_shapes(cfg$scen_levels), limits = cfg$scen_levels,
                         labels = param_text, name = NULL,
                         guide = guide_legend(nrow = if (wide) 1 else NULL, override.aes = list(
                           fill = unname(scenario_colors(cfg$scen_levels)), size = 3))) +
      axes[[m]] +
      labs(x = NULL, y = metric_title[[m]]) +
      theme_fig(base_size = 12) +
      theme(legend.position    = "none",
            panel.grid.minor   = element_blank(),
            panel.grid.major.x = element_blank())
  }
  # Growth rows of panels with one x-axis title under them, for one release
  # share
  grid_of <- function(d) {
    panels <- list()
    for (g in growths) for (m in metrics) panels[[length(panels) + 1]] <- panel(d, g, m)
    al   <- align_plots(plotlist = panels, align = "hv", axis = "tblr")
    rows <- lapply(seq_along(growths), function(i) {
      label <- ggdraw() + draw_label(paste(growth_labels[[growths[i]]], "growth"),
                                     fontface = "bold", size = 13, x = 0.01, hjust = 0)
      body  <- plot_grid(plotlist = al[(i - 1) * k + seq_len(k)], nrow = 1)
      plot_grid(label, body, ncol = 1, rel_heights = c(0.1, 1))
    })
    xlab <- ggdraw() + draw_label(u_axis_title, size = 12)
    plot_grid(plotlist = c(rows, list(xlab)), ncol = 1,
              rel_heights = c(rep(1, length(rows)), 0.08))
  }
  grids <- lapply(sets, grid_of)
  # One legend for the figure; plotmath labels are right-aligned unless told
  # otherwise. White background: the labels and legend have none of their
  # own, and a transparent PNG shows seams between the pieces.
  white <- theme(plot.background = element_rect(fill = "white", colour = NA))
  if (!wide) {
    legend <- legend_of(panel(sets[[1]], growths[1], metrics[1]) +
                          theme(legend.position = "right", legend.text = element_text(hjust = 0)))
    # The legend column widens for long regulation names
    return(plot_grid(grids[[1]], legend, nrow = 1,
                     rel_widths = c(k, 0.62 * max(1, max(nchar(cfg$scen_levels)) / 23))) + white)
  }
  legend <- legend_of(panel(sets[[1]], growths[1], metrics[1]) +
                        theme(legend.position = "bottom", legend.text = element_text(hjust = 0, size = 12)))
  halves <- lapply(seq_along(sets), function(i)
    plot_grid(ggdraw() + draw_label(paste0(round(100 * rels[i]), "% voluntary release"),
                                    fontface = "bold", size = 14),
              grids[[i]], ncol = 1, rel_heights = c(0.05, 1)))
  plot_grid(plot_grid(plotlist = halves, nrow = 1), legend, ncol = 1,
            rel_heights = c(1, 0.06)) + white
}

# Size (width, height in inches) of a violin figure with n growth rows, k
# output columns and `sets` release shares side by side (one legend under
# them, or beside a single set).
violin_size <- function(n, k = 2, sets = 1)
  if (sets > 1) c(4 * k * sets + 0.6, 2.9 * n + 1.3) else c(4 * k + 1, 2.9 * n + 0.3)

# The two violin figures for each species: SPR and YPR, then size structure
# (PSD, and memorable and trophy fish per 100 recruits). QPR and PSD-M are in
# the CSV files.
figure_sets <- list(c("SPR", "YPR"), c("PSD", "MPR", "TPR"))


# ── Figure 7: probability that SPR falls below 30% (stochastic runs) ─────────
# One block per row of fig_blocks with results in `sims`, one column of
# panels per growth rate. Each cell is the share of replicates whose SPR (the
# mean over the final 50 years of the run) is below 30%, at the effective
# exploitation rates marked in Figure 2. `sims` has one row per replicate
# with species, scenario (short labels), growth_preset, U, Ueff,
# release_legal and SPR; any subset of species and growth rates works
# (sensitivity runs). Each regulation's line color and type from Figure 2 sit
# left of the first column.
spr_risk_prob <- function(sims)
  sims |> group_by(species, scenario, growth_preset, U, release_legal) |>
    summarise(Ueff = mean(Ueff), p = mean(SPR < 0.30), .groups = "drop")

spr_risk_height <- function(sims) 0.9 + 2.45 * nrow(blocks_in(sims))

fig_spr_risk <- function(sims) {
  prob <- spr_risk_prob(sims)
  blocks <- blocks_in(prob)
  fmt_p <- function(p) ifelse(p == 0, "0", ifelse(p == 1, "1", ifelse(p < 0.01, "<0.01",
                       ifelse(p > 0.99, ">0.99", sprintf("%.2f", p)))))
  ramp <- c("#FFFFFF", "#D9D9D9", "#969696", "#525252", "#000000")
  rows <- lapply(seq_len(nrow(blocks)), function(i) {
    b <- blocks[i, ]; sp <- b$species; lv <- species_figs[[sp]]$scen_levels
    d <- block_rows(prob, sp, b$release) |>
      mutate(scen = factor(scenario, rev(lv)), growth_f = growth_factor(growth_preset),
             Uf = factor(u_percent(U), u_percent(sort(unique(U)))),
             spn = species_name[[sp]])
    first_g <- levels(droplevels(d$growth_f))[1]
    key <- data.frame(scen = factor(lv, rev(lv)), col = unname(reg_colors[lv]),
                      lt = unname(reg_linetypes(lv)), spn = species_name[[sp]],
                      growth_f = factor(first_g, levels(d$growth_f)))
    p <- ggplot(d, aes(Uf, scen)) +
      geom_tile(aes(fill = p), colour = "white", linewidth = 0.8) +
      geom_text(aes(label = fmt_p(p), colour = p > 0.55), size = 2.9) +
      geom_segment(data = key, aes(x = -0.32, xend = 0.22, y = scen, yend = scen),
                   colour = key$col, linetype = key$lt, linewidth = 0.8, inherit.aes = FALSE) +
      facet_grid(spn ~ growth_f, drop = TRUE) +
      scale_fill_gradientn(colours = ramp, limits = c(0, 1)) +
      scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
      scale_x_discrete(position = "top", expand = expansion(add = 0.05)) +
      scale_y_discrete(labels = param_text) +
      coord_cartesian(clip = "off") +
      labs(x = NULL, y = NULL) +
      theme_fig(base_size = 10) +
      theme(panel.grid = element_blank(), panel.border = element_blank(),
            axis.ticks = element_blank(), legend.position = "none",
            axis.text.y = element_text(colour = "black", size = 9, margin = margin(r = 26)),
            axis.text.x.top = element_text(colour = "black", size = 8.5),
            strip.placement = "outside", panel.spacing.x = unit(0.8, "lines"),
            plot.margin = margin(4, 4, 6, 40))
    list(title = block_title(b$title), plot = p)
  })
  key <- legend_of(ggplot(data.frame(x = 1, y = 1, p = c(0, 1)), aes(x, y, fill = p)) + geom_tile() +
    scale_fill_gradientn(colours = ramp, limits = c(0, 1), name = "Probability SPR < 30%",
                         breaks = seq(0, 1, 0.25)) +
    theme_fig(base_size = 10) +
    theme(legend.position = "bottom", legend.key.width = unit(3, "lines"),
          legend.key.height = unit(0.7, "lines"), legend.title = element_text(vjust = 0.8)))
  al <- align_plots(plotlist = lapply(rows, `[[`, "plot"), align = "v", axis = "lr")
  parts <- unlist(lapply(seq_along(rows), function(i)
    list(rows[[i]]$title, ggdraw(al[[i]]))), recursive = FALSE)
  top <- ggdraw() + draw_label(u_axis_title, size = 10, x = 0.62)
  plot_grid(plotlist = c(list(top), parts, list(key)), ncol = 1,
            rel_heights = c(0.25, rep(c(0.3, 2.15), length(rows)), 0.35))
}


# ── Sensitivity figures (supplement) ─────────────────────────────────────────
# Both use scripts/deterministic_sensitivity.rds (deterministic runs under the
# main settings and seven sensitivity settings). Labels for its `setting`
# column, in figure order:
sens_setting_labels <- c(
  "Main"                    = "Main settings",
  "M_multiplier 0.75"       = "M x 0.75",
  "M_multiplier 1.25"       = "M x 1.25",
  "Growth CV 0.10"          = "Growth CV 0.10",
  "Growth CV 0.20"          = "Growth CV 0.20",
  "capture_multiplier 0.75" = "Capture length x 0.75",
  "capture_multiplier 1.25" = "Capture length x 1.25",
  "No dome"                 = "No dome",
  "DD recruitment"          = "DD recruitment (h = 0.7)",
  "DD growth"               = "DD growth (tau = 1.11)")
sens_label <- function(x) unname(ifelse(x %in% names(sens_setting_labels), sens_setting_labels[x], x))

# SPR against yield per recruit at moderate growth, Ueff 0 to its largest
# value, for one block (species and release share), one panel per setting in
# `settings` (main settings first). Grey curves in every panel are the main
# settings; points mark the middle exploitation rate. Curves are at their
# model values. Largemouth Bass have no "No dome" curves of their own
# (sigmoid capture is already their main setting), so that panel shows only
# the grey main curves.
fig_sensitivity_curves <- function(det, settings = names(sens_setting_labels),
                                   growth = "moderate", nudge_gap = 0, species = "white_crappie",
                                   release = fig_blocks$release[fig_blocks$species == species][1]) {
  settings <- union("Main", settings)
  lv_set <- sens_setting_labels[intersect(names(sens_setting_labels), settings)]
  lv  <- species_figs[[species]]$scen_levels
  ttl <- fig_blocks$title[fig_blocks$species == species & abs(fig_blocks$release - release) < 1e-9]
  # Two-line strip titles and legend labels so the panels fit on a page.
  # Legend labels with a parameter (Largemouth Bass: D) stay on one line,
  # since plotmath centers the lines of a wrapped label.
  strip_lab <- function(x) sub("^(Main|M|Growth CV|Capture length|No|DD recruitment|DD growth) ", "\\1\n", x)
  wrap_lab  <- function(x) if (any(has_param(x))) param_text(x) else
    sub("(mm), ", "\\1,\n", sub("^(Protected slot|Harvest slot) ", "\\1\n", x))
  # Curves at their model values; nudge_gap > 0 spreads curves that run on
  # top of each other as nudge_curves() does (panels about 2.1 x 2.2 in.)
  d <- block_rows(det, species, release) |>
    dplyr::filter(growth_preset == growth, setting %in% settings) |> arrange(U) |>
    transmute(scenario = factor(scenario, lv), setting = factor(sens_label(setting), lv_set),
              U, YPR, SPR, panel = setting, scen = scenario)
  if (nudge_gap > 0) d <- nudge_curves(d, W = 2.1, H = 2.2, yspan = 1.02 * 1.1, gap = nudge_gap)
  main <- dplyr::filter(d, setting == sens_setting_labels[["Main"]]) |> dplyr::select(-setting)
  pts  <- dplyr::filter(d, abs(U - block_targets(species, release)[2]) < 1e-9)
  ggplot(d, aes(YPR, SPR, group = scenario)) +
    geom_hline(yintercept = 0.3, colour = "grey60", linetype = "dotted", linewidth = 0.3) +
    geom_path(data = main, colour = "grey85", linewidth = 0.4) +
    geom_path(aes(colour = scenario, linetype = scenario), linewidth = 0.45) +
    geom_point(data = pts, aes(fill = scenario), shape = 21, size = 1.1, colour = "black",
               stroke = 0.2) +
    scale_colour_manual(values = reg_colors[lv], labels = wrap_lab, name = ttl, drop = FALSE) +
    scale_fill_manual(values = reg_colors[lv], labels = wrap_lab, name = ttl, drop = FALSE) +
    scale_linetype_manual(values = reg_linetypes(lv), labels = wrap_lab, name = ttl, drop = FALSE) +
    end_axis() +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1.02), breaks = c(0, 0.3, 0.5, 1)) +
    facet_wrap(~setting, ncol = 4, drop = FALSE, labeller = param_labeller(strip_lab)) +
    labs(x = "Yield per recruit (kg)", y = "SPR") +
    theme_line() +
    theme(text = element_text(size = 8), axis.text = element_text(size = 6.5),
          strip.text = element_text(size = 7.5),
          legend.title = element_text(size = 7.5, face = "bold"),
          legend.text = element_text(size = 6.5), legend.key.width = unit(1.1, "lines"),
          legend.key.height = unit(0.9, "lines"), legend.position = "right",
          panel.spacing.x = unit(0.4, "lines"), plot.margin = margin(4, 4, 4, 4))
}

# Figure 4 layout for one sensitivity setting: each regulation's SPR, YPR, MPR
# and TPR relative to no regulation at the middle exploitation rate, under
# the main settings (open symbols) and under `setting` (filled), each
# compared with no regulation under the same settings, release share and
# catch rate. Only blocks run under that setting are shown.
fig_sensitivity_change <- function(det, setting) {
  blocks <- blocks_in(det[det$setting == setting, , drop = FALSE])
  ch <- bind_rows(lapply(seq_len(nrow(blocks)), function(i) {
    b <- blocks[i, ]
    block_rows(det, b$species, b$release) |>
      dplyr::filter(.data$setting %in% c("Main", !!setting)) |>
      change_rows(b$species, b$release, extra = "setting") |>
      mutate(block = b$strip, bi = i,
             ord = match(scenario, species_figs[[b$species]]$scen_levels))
  }))
  ch$scen <- factor(ch$scenario, rev(unique(ch$scenario[order(ch$bi, ch$ord)])))
  ch$block    <- factor(ch$block, blocks$strip)
  ch$metric   <- factor(ch$metric, c("SPR", "YPR", "MPR", "TPR"))
  ch$growth_f <- growth_factor(ch$growth_preset)
  ch$y <- as.numeric(ch$scen) + c(0.22, 0, -0.22)[as.integer(ch$growth_f)]
  pairs <- tidyr::pivot_wider(ch, id_cols = c(block, scen, growth_f, metric, y),
                              names_from = setting, values_from = ratio)
  names(pairs)[names(pairs) == setting] <- "sens"
  regs <- levels(ch$scen)
  ggplot(ch, aes(ratio, y)) + geom_vline(xintercept = 1, colour = "grey50") +
    geom_segment(data = pairs, aes(x = Main, xend = sens, y = y, yend = y),
                 colour = "grey45", linewidth = 0.35) +
    geom_point(data = dplyr::filter(ch, setting == "Main"), aes(shape = growth_f),
               fill = "white", size = 2.1) +
    geom_point(data = dplyr::filter(ch, setting != "Main"), aes(shape = growth_f, fill = growth_f),
               size = 2.1) +
    scale_y_continuous(breaks = seq_along(regs), labels = param_text(regs), expand = expansion(add = 0.4)) +
    scale_x_continuous(trans = "log2", limits = ratio_limits, breaks = ratio_breaks,
                       labels = pct_lab) +
    scale_shape_manual(values = c(21, 24, 22), name = NULL) +
    scale_fill_manual(values = c("#fee090", "#91bfdb", "#4575b4"), name = NULL) +
    facet_grid(block ~ metric, scales = "free", space = "free_y") +
    labs(x = "Change from no regulation (log scale)", y = NULL,
         title = param_text(sens_label(setting), face = "bolditalic"),
         subtitle = "Open symbols: main settings; filled symbols: altered assumption") +
    theme_line() + theme(panel.grid.major.y = element_blank(),
                         panel.spacing.x = unit(1.8, "lines"),
                         plot.title = element_text(face = "bold"))
}

# Probability SPR < 30% under the main settings and each sensitivity setting,
# from the stochastic runs, at one growth rate (moderate by default): one row
# of panels per block, one column of panels per setting, effective
# exploitation rates within each. `prob` is spr_risk_prob() output with a
# `setting` column (names as in sens_setting_labels). Largemouth Bass have no
# "No dome" run.
fig_spr_risk_settings <- function(prob, growth = "moderate") {
  fmt_p <- function(p) ifelse(p == 0, "0", ifelse(p == 1, "1", ifelse(p < 0.01, "<.01",
                       ifelse(p > 0.99, ">.99", sub("^0", "", sprintf("%.2f", p))))))
  ramp <- c("#FFFFFF", "#D9D9D9", "#969696", "#525252", "#000000")
  prob <- dplyr::filter(prob, growth_preset == growth)
  blocks <- blocks_in(prob)
  strip_lab <- function(x) sub("^(Main|M|Growth CV|Capture length|No|DD recruitment|DD growth) ", "\\1\n", x)
  rows <- lapply(seq_len(nrow(blocks)), function(i) {
    b <- blocks[i, ]; lv <- species_figs[[b$species]]$scen_levels
    d <- block_rows(prob, b$species, b$release) |>
      mutate(scen = factor(scenario, rev(lv)),
             setting = factor(sens_label(setting), sens_setting_labels),
             Uf = factor(u_percent(U), u_percent(sort(unique(U)))),
             spn = b$strip)
    ggplot(d, aes(Uf, scen)) +
      geom_tile(aes(fill = p), colour = "white", linewidth = 0.6) +
      geom_text(aes(label = fmt_p(p), colour = p > 0.55), size = 2.1) +
      facet_grid(spn ~ setting, drop = FALSE, labeller = labeller(setting = param_labeller(strip_lab))) +
      scale_fill_gradientn(colours = ramp, limits = c(0, 1)) +
      scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
      scale_x_discrete(position = "top", expand = expansion(add = 0.05)) +
      scale_y_discrete(labels = param_text) +
      labs(x = NULL, y = NULL) +
      theme_fig(base_size = 8) +
      theme(panel.grid = element_blank(), panel.border = element_blank(),
            axis.ticks = element_blank(), legend.position = "none",
            axis.text.y = element_text(colour = "black", size = 7),
            axis.text.x.top = element_text(colour = "black", size = 6),
            strip.text.x = if (i == 1) element_text(size = 7) else element_blank(),
            strip.placement = "outside", panel.spacing.x = unit(0.35, "lines"),
            plot.margin = margin(2, 2, 4, 12))
  })
  key <- legend_of(ggplot(data.frame(x = 1, y = 1, p = c(0, 1)), aes(x, y, fill = p)) + geom_tile() +
    scale_fill_gradientn(colours = ramp, limits = c(0, 1), name = "Probability SPR < 30%",
                         breaks = seq(0, 1, 0.25)) +
    theme_fig(base_size = 8) +
    theme(legend.position = "bottom", legend.key.width = unit(3, "lines"),
          legend.key.height = unit(0.6, "lines"), legend.title = element_text(vjust = 0.8)))
  top <- ggdraw() + draw_label(u_axis_title, size = 8, x = 0.6)
  plot_grid(top, plot_grid(plotlist = rows, ncol = 1, align = "v", axis = "lr",
                           rel_heights = c(1.25, rep(1, length(rows) - 1))), key,
            ncol = 1, rel_heights = c(0.25, 1.5 * length(rows), 0.45))
}

# Change in each regulation's benefit under each sensitivity setting, from
# its benefit under the main settings, at the middle exploitation rate. For
# each output, benefit is 100 x (regulated / no regulation - 1) with no
# regulation under the same settings, release share and catch rate; the
# change is in percentage points. One row of panels per block.
fig_sensitivity_overview <- function(det) {
  blocks <- blocks_in(det)
  d <- bind_rows(lapply(seq_len(nrow(blocks)), function(i) {
    b <- blocks[i, ]
    block_rows(det, b$species, b$release) |>
      change_rows(b$species, b$release, extra = "setting") |>
      mutate(benefit = 100 * (ratio - 1), block = b$strip)
  }))
  base <- d |> dplyr::filter(setting == "Main") |>
    select(block, growth_preset, metric, scenario, main_benefit = benefit)
  d <- d |> dplyr::filter(setting != "Main") |>
    left_join(base, by = c("block", "growth_preset", "metric", "scenario")) |>
    mutate(change = benefit - main_benefit,
           block = factor(block, blocks$strip),
           metric = factor(metric, c("SPR", "YPR", "MPR", "TPR")),
           setting = factor(sens_label(setting), unique(c(sens_setting_labels, sens_label(setting)))),
           growth_f = growth_factor(growth_preset))
  regs <- unique(unlist(lapply(unique(blocks$species), function(s) species_figs[[s]]$scen_levels)))
  regs <- setdiff(regs, no_reg_levels)
  ggplot(d, aes(change, setting, colour = scenario, shape = growth_f)) +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_point(position = position_dodge(width = 0.65), size = 1.7) +
    facet_grid(block ~ metric, scales = "free_x") +
    scale_colour_manual(values = scenario_colors(regs), breaks = regs, labels = param_text) +
    scale_y_discrete(limits = rev, labels = param_text) +
    guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
    labs(x = "Change from main settings in % gain over no regulation (percentage points)",
         y = NULL, colour = "Regulation", shape = NULL) +
    theme_line() + theme(legend.box = "vertical")
}


# ── Figure 3: Walleye regulations clear of recruitment overfishing ───────────
# The regulations whose 2.5% SPR quantile is at least 30% at U = 30% under
# every growth scenario (no regulation is left out), compared on SPR, YPR (g),
# memorable and trophy fish per 100 recruits: violins of the replicates, the
# mean, and the 2.5% and 97.5% quantiles, on log scales. Regulations ordered by
# yield under moderate growth. `d` is the Walleye replicates at the main growth
# CV with short scenario names. Made for a 6 x 6.2 in. page.
fig_walleye_safe <- function(d, u = 0.30) {
  growth_lab <- c(slow = "Slow growth", moderate = "Moderate growth", fast = "Fast growth")
  metrics <- data.frame(m = c("SPR", "YPR", "MPR", "TPR"), scale = c(100, 1000, 1, 1),
                        lab = c("SPR (%)", "YPR (g)", "Memorable fish\nper 100 recruits",
                                "Trophy fish\nper 100 recruits"))
  d <- dplyr::filter(d, abs(Ueff - u) < 1e-6)
  keep <- d |> group_by(scenario, growth_preset) |>
    summarise(q = quantile(SPR, 0.025), .groups = "drop") |>
    group_by(scenario) |> summarise(ok = all(q >= 0.30)) |> dplyr::filter(ok) |> pull(scenario)
  ord <- d |> dplyr::filter(scenario %in% keep, growth_preset == "moderate") |>
    group_by(scenario) |> summarise(y = mean(YPR)) |> arrange(desc(y)) |> pull(scenario)
  wv <- bind_rows(lapply(seq_len(nrow(metrics)), function(i)
    d |> dplyr::filter(scenario %in% keep) |>
      transmute(growth = factor(growth_lab[growth_preset], growth_lab),
                scenario = factor(scenario, ord), metric = factor(metrics$lab[i], metrics$lab),
                value = metrics$scale[i] * .data[[metrics$m[i]]])))
  st <- wv |> group_by(growth, scenario, metric) |>
    summarise(mean = mean(value), lo = quantile(value, 0.025), hi = quantile(value, 0.975),
              .groups = "drop")
  log_lab <- function(x) sub("\\.0+$", "", formatC(x, format = "fg", digits = 2))
  dash <- function(x) gsub("-", "\u2013", x)
  ggplot(st, aes(scenario, mean, colour = scenario)) +
    geom_hline(data = data.frame(metric = factor(metrics$lab[1], metrics$lab), y = 30),
               aes(yintercept = y), linetype = "22", colour = "grey45", linewidth = 0.35) +
    geom_violin(data = wv, aes(scenario, value, fill = scenario), colour = NA, alpha = 0.3,
                scale = "width", width = 0.8, inherit.aes = FALSE) +
    geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.3, linewidth = 0.5) +
    facet_grid(metric ~ growth, scales = "free_y", switch = "y") +
    scale_colour_manual(values = reg_colors, name = NULL, labels = dash) +
    scale_fill_manual(values = reg_colors, name = NULL, labels = dash) +
    scale_y_log10(labels = log_lab, expand = expansion(mult = c(0.05, 0.08))) +
    labs(x = NULL, y = NULL) +
    theme_fig(base_size = 7.5) +
    theme(panel.grid.minor = element_blank(), axis.text.x = element_blank(),
          axis.ticks.x = element_blank(), panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(colour = "grey93"),
          strip.placement = "outside", strip.background = element_blank(),
          strip.text.x = element_text(size = 6.8, margin = margin(2, 0, 2, 0)),
          strip.text.y.left = element_text(angle = 90, size = 6.8, margin = margin(0, 2, 0, 2)),
          axis.text.y = element_text(size = 6.3),
          panel.spacing.x = unit(0.35, "lines"), panel.spacing.y = unit(0.35, "lines"),
          legend.position = "bottom", legend.text = element_text(size = 6.8),
          legend.margin = margin(0, 0, 0, 0), plot.margin = margin(4, 6, 2, 4))
}
