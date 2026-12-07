# scripts/figure_functions.R
#
# Figure functions for scripts/manuscript_figures.R and
# scripts/supplementary_figures.R: one function per figure, plus the shared
# helpers (reading results, regulation order, colors and shapes). Sourced by
# both scripts; nothing here runs on its own. Figures carry no title text;
# their captions are in scripts/figure_captions.md.
#
#   fig_inputs()          Figure 1  maturity, eggs per female, natural
#                                   mortality and the unfished length
#                                   distribution by length
#   fig_tradeoff()        Figure 2  SPR against yield per recruit, U 0 to 100%
#   fig_walleye_eggs()    Figure 3  Walleye eggs by length and mega-spawners
#   fig_change()          Figure 4  change from each species' reference
#                                   regulation
#   fig_lmb_discard()     Figure 5  Largemouth Bass gains over no regulation
#                                   at discard mortality 0.05 and 0.30
#   fig_exposure()        Figure 6  White Crappie memorable and trophy fish
#                                   against years open to harvest
#   fig_exposure_supp()   Figures S1 and S2  the same for every species and
#                                   growth rate
#   make_violin_figure()  violin figures from the stochastic runs (main text
#                         and every sensitivity run)

library(regSim)
library(dplyr)
library(ggplot2)
library(cowplot)
local({
  need <- c("ggrepel", "tidyr", "scales")
  miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss))
    stop("The figures need ", paste(miss, collapse = ", "), ". Install with install.packages(c(",
         paste0('"', miss, '"', collapse = ", "), ")).")
})

# Older result files include a Walleye minimum length removed from the study.
# Match the two saved labels exactly so the 356-457 mm harvest slot is retained.
drop_retired_walleye <- function(df, species = df$species) {
  retired <- species %in% "walleye" &
    df$scenario %in% c("Min. 356 mm", "Min. length 356 mm (14 in.)")
  if (any(retired)) df <- df[!retired, , drop = FALSE]
  df
}

# Stochastic results (Ro = 10000 in every simulation script), per unfished
# recruit. Results saved before the PSD-M rename have a "Prop" column; read either.
# Results saved before regSim reported MPR, TPR, QPR and PSD (memorable,
# trophy and quality fish per 100 recruits, and quality-size fish as a
# proportion of stock-size fish) cannot make the figures and tables, so stop
# with a message. [[ ]] matches names exactly ($ would match PSD to PSDM).
# Per-recruit outputs per unfished recruit. regSim 0.3.0 divides yield and the
# per-recruit counts by unfished recruitment (Ro); results saved by earlier
# versions divided by the recruits each replicate produced and have no Ro
# column. Those are converted exactly: multiply by mean recruits (Recruit,
# over the same years) over Ro. Without density-dependent recruitment and
# with constant recruitment the factor is 1.
per_R0_cols <- c("YPR", "QPR", "MPR", "TPR", "PPR", "HPR", "CPR", "MCPR", "TCPR", "DPR")
to_per_R0 <- function(df, Ro) {
  if ("Ro" %in% names(df)) return(df)
  f <- df$Recruit / Ro
  for (m in intersect(per_R0_cols, names(df))) df[[m]] <- df[[m]] * f
  df$Ro <- Ro
  df
}

read_results <- function(path, Ro = 10000) {
  df <- to_per_R0(drop_retired_walleye(readRDS(path)), Ro)
  if ("Prop" %in% names(df) && !"PSDM" %in% names(df)) df <- dplyr::rename(df, PSDM = Prop)
  need <- c("MPR", "TPR", "QPR", "PSD")
  missing <- need[!need %in% names(df) | vapply(need, \(m) all(is.na(df[[m]])), logical(1))]
  if (length(missing))
    stop(path, " has no ", paste(missing, collapse = ", "), " values. Reinstall regSim ",
         "from this repo and rerun the simulations (scripts/sim_everything.R).")
  df
}

# Short scenario labels for results saved with the earlier, longer scenario
# names; the current scripts already use these labels, which pass through.
short_scenario <- function(x) {
  dplyr::recode(x,
    "Min. length 254 mm (10 in.)"                = "Min. 254 mm",
    "Max. length 305 mm (12 in.)"                = "Max. 305 mm",
    "Slot 254-356 mm (10-14 in.)"                = "Harvest slot 254-356 mm",
    "Min. length 356 mm (14 in.)"                = "Min. 356 mm",
    "Min. length 457 mm (18 in.)"                = "Min. 457 mm",
    "Min. length 305 mm, low mortality"          = "Min. 305 mm, D = 0.05",
    "Protective slot 305-508 mm, low mortality"  = "Protected slot 305-508 mm, D = 0.05"
  )
}
species_name <- c(white_crappie = "White Crappie", walleye = "Walleye",
                  lmb_south = "Largemouth Bass")

# Regulations in figure order, the exploitation rates marked in the line
# figures and used in the stochastic runs, whether YPR in the violin figures
# is on a log10 axis (otherwise fitted to the data), and the regulation each
# species is compared with in Figure 4.
# Regulations run from least to most restrictive, no regulation first: ranked
# by SPR at the middle exploitation rate, averaged over the three growth
# rates, in the deterministic runs (Largemouth Bass: each regulation at
# discard mortality 0.05, then 0.30).
species_figs <- list(
  white_crappie = list(
    tag = "crappie",
    scen_levels = c("No regulation", "Max. 305 mm", "Min. 254 mm",
                    "Harvest slot 254-356 mm", "Min. 279 mm"),
    target_U = c(0.30, 0.50, 0.70), ypr_log = FALSE, reference = "No regulation"),
  walleye = list(
    tag = "walleye",
    scen_levels = c("No regulation", "Harvest slot 406-559 mm", "Min. 457 mm",
                    "Min. 508 mm", "Harvest slot 356-457 mm"),
    target_U = c(0.15, 0.30, 0.50), ypr_log = TRUE, reference = "No regulation"),
  lmb_south = list(
    tag = "lmb",
    scen_levels = c("No regulation", "Min. 305 mm, D = 0.05", "Min. 305 mm, D = 0.30",
                    "Protected slot 305-508 mm, D = 0.05",
                    "Protected slot 305-508 mm, D = 0.30"),
    target_U = c(0.10, 0.25, 0.50), ypr_log = TRUE, reference = "No regulation")
)
# Row order in the multispecies figures (the manuscript's questions 1 to 3)
fig_species <- c("lmb_south", "walleye", "white_crappie")

# Each regulation keeps one color in every figure (Okabe-Ito colors); no
# regulation is gray. A Largemouth Bass regulation has the same color at both
# discard mortalities: dashed lines at D = 0.30 in the line figures and a
# lighter fill in the violin figures.
reg_colors <- c(
  "No regulation"                       = "#4D4D4D",
  "Max. 305 mm"                         = "#D55E00",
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

# One filled point shape per regulation for the means (circle, triangle,
# square, diamond, inverted triangle), so regulations are told apart where
# violins are too narrow to show their color, and in black and white.
scenario_shapes <- function(scen_levels)
  setNames(c(21, 24, 22, 23, 25)[seq_along(scen_levels)], scen_levels)

# Figure text with the variables D and U in italics: plotmath labels for
# legends ("Min. 305 mm, D = 0.30") and the exploitation-rate axis title.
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

# Legend of a plot as a grob (works with ggplot2 before and after 3.5.0).
legend_of <- function(p) {
  g <- ggplotGrob(p)$grobs
  g[vapply(g, function(x) grepl("^guide-box", x$name) && !inherits(x, "zeroGrob"),
           logical(1))][[1]]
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

# Exploitation-rate colors in the line figures: light to dark with U, one
# purple ramp that no regulation uses (all pass 3:1 contrast on white)
u_colors <- function(species_key)
  setNames(c("#8073AC", "#542788", "#2D004B"),
           paste0("U = ", round(100 * species_figs[[species_key]]$target_U), "%"))

# Regulation names without "mm", discard mortality or "Harvest"/"Protected",
# for labels inside panels
short_label <- function(x) {
  x <- sub(", D = [0-9.]+$", "", x)
  x <- sub(" mm$", "", x)
  sub("^(Harvest|Protected) slot ", "Slot ", x)
}

# theme_bw with white facet labels and black label text
theme_fig <- function(base_size = 10)
  theme_bw(base_size = base_size) +
  theme(strip.background = element_rect(fill = "white", colour = "grey20"),
        strip.text = element_text(colour = "black"))

theme_line <- function()
  theme_fig(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        panel.spacing.x = unit(1, "lines"))


# ── Figure 1: inputs by length ───────────────────────────────────────────────
# Maturity, eggs per female and Lorenzen natural mortality by length for each
# species at one growth rate (moderate by default; mortality on a log axis),
# and the unfished length distribution (percent of fish in each 10-mm class)
# at all three growth rates. Every panel
# in a row shares one length axis running just past trophy length (Walleye to
# 800 mm), so the marked lengths line up.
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
      labs(x = NULL, y = "Natural mortality M (log scale)") + th
    ld <- bind_rows(lapply(growth_levels, function(gr)
      cbind(unfished_lengths(k, gr), growth = growth_labels[[gr]]))) |>
      group_by(growth) |> mutate(N = 100 * N / sum(N)) |> ungroup() |>   # percent of fish
      dplyr::filter(L <= xmax[[k]] + 20) |>
      mutate(growth = factor(growth, names(growth_colors)), spn = species_name[[k]])
    marks <- data.frame(x = c(p$mat_size, p$memorable_size, p$trophy_size),
                        label = c("L50", "Memorable", "Trophy"))
    dd <- ggplot(ld, aes(L, N, colour = growth)) +
      geom_vline(xintercept = p$mat_size, linetype = 3, colour = "grey45") +
      geom_vline(xintercept = c(p$memorable_size, p$trophy_size), linetype = 2, colour = "grey60") +
      geom_text(data = marks, aes(x = x, y = Inf, label = label), inherit.aes = FALSE, angle = 90,
                hjust = 1.1, vjust = -0.4, size = 2.3, colour = "grey35") +
      geom_line(linewidth = 0.7) + facet_grid(spn ~ .) +
      scale_colour_manual(values = growth_colors, name = NULL) +
      scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) + xlim +
      labs(x = NULL, y = "Percent of fish\nper 10-mm class") + th +
      theme(legend.position = "none")
    plot_grid(a, bb, cc, dd, nrow = 1, align = "h", axis = "tb", rel_widths = c(1, 1, 1, 1.12))
  }
  key <- legend_of(
    ggplot(data.frame(g = factor(rep(names(growth_colors), each = 2), names(growth_colors)),
                      x = rep(0:1, 3), y = 0),
           aes(x, y, colour = g)) + geom_line(linewidth = 0.7) +
      scale_colour_manual(values = growth_colors, name = "Unfished length distribution:") +
      th + theme(legend.position = "bottom"))
  p <- plot_grid(plotlist = lapply(species, row_plots), ncol = 1)
  plot_grid(p, ggdraw() + draw_label("Total length (mm)", size = 10), key, ncol = 1,
            rel_heights = c(1, 0.035, 0.04))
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
# starts at SPR 100% and the bundle fans out from there. The nudge is full
# where SPR is 50% or more and fades to nothing at 30% SPR, so curves sit at
# their true values where they cross 30% SPR and below.
nudge_curves <- function(d, W, H, yspan, gap = 0.06, fan = 1, spr_full = 0.5, spr_zero = 0.3,
                         side_by_side = 10, crossing = 30) {
  # Signed distance from each point (X, Y) along its normal (nx, ny) to the
  # nearest crossing of curve (bx, by) (row 1), and the cosine of the angle
  # between the two curves there (row 2); NA where the line misses that curve
  offsets <- function(X, Y, nx, ny, bx, by) {
    x1 <- head(bx, -1); y1 <- head(by, -1); dx <- diff(bx); dy <- diff(by)
    vapply(seq_along(X), function(p) {
      det <- ny[p] * dx - nx[p] * dy
      rx <- x1 - X[p]; ry <- y1 - Y[p]
      lam <- (ry * dx - rx * dy) / det
      mu  <- (nx[p] * ry - ny[p] * rx) / det
      j <- which(is.finite(lam) & mu >= 0 & mu <= 1 & abs(lam) < 1)
      if (!length(j)) return(c(NA_real_, NA_real_))
      j <- j[which.min(abs(lam[j]))]
      c(lam[j], abs(det[j]) / sqrt(dx[j]^2 + dy[j]^2))
    }, numeric(2))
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
           r = pmin(1, c(0, cumsum(sqrt(diff(X)^2 + diff(Y)^2))) / fan), r = r * (2 - r)) |>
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
      ko  <- kk[-a]
      d$q[ia] <- vapply(seq_along(ia), function(p) {
        gp   <- gap * d$r[ia[p]]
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
    ungroup() |> select(-X, -Y, -tx, -ty, -nx, -ny, -r, -q, -g)
}

# ── Figure 2: SPR against yield per recruit ──────────────────────────────────
# One row per species and one column per growth rate; each curve runs from
# U = 0 (SPR 100%, no yield) to U = 100%. Tick marks cross every curve at the
# exploitation rates used in the stochastic runs. `res` is the results table
# from scripts/deterministic_grid.rds. Made for a 9 x 12 in. page.
fig_tradeoff <- function(res) {
  W <- 2.6; H <- 2.0; yspan <- 1.02 * 1.1   # panel size on the page (in.) and SPR axis span
  th <- theme_line()
  rows <- lapply(fig_species, function(sp) {
    cfg <- species_figs[[sp]]; lv <- cfg$scen_levels; tc <- u_colors(sp)
    d <- res |> dplyr::filter(species == sp) |> arrange(U) |>
      transmute(scen = factor(scenario, lv), growth_f = growth_factor(growth_preset), U, YPR, SPR,
                panel = growth_f) |>
      nudge_curves(W, H, yspan) |> mutate(spn = species_name[[sp]])
    message(sprintf("Figure 2, %s: curves nudged by at most %.2f SPR percentage points",
                    species_name[[sp]], 100 * max(abs(d$shift)) / H * yspan))
    # Tick marks perpendicular to each curve on the page
    half  <- 0.045
    xspan <- distinct(d, growth_f, xspan)
    tk <- d |> group_by(growth_f, scen) |>
      mutate(tx = (lead(YPR) - lag(YPR)) / xspan * W, ty = (lead(SPR) - lag(SPR)) / yspan * H) |>
      ungroup() |> dplyr::filter(round(U, 2) %in% round(cfg$target_U, 2)) |>
      mutate(nx = -ty / sqrt(tx^2 + ty^2), ny = tx / sqrt(tx^2 + ty^2),
             x = YPR - half * nx / W * xspan, xend = YPR + half * nx / W * xspan,
             y = SPR - half * ny / H * yspan, yend = SPR + half * ny / H * yspan,
             lev = paste0("U = ", round(100 * U), "%"))
    # One label per rate, started left of the innermost curve in the open
    # space under the curves; ggrepel moves it clear of the curves and the
    # 30% label
    lab <- tk |> group_by(growth_f, U) |> slice_min(YPR, n = 1, with_ties = FALSE) |> ungroup() |>
      transmute(growth_f, x = YPR - 0.03 * xspan, y = SPR,
                text = paste0("U = ", scales::percent(U, 1)))
    lab <- bind_rows(lab, transmute(d, growth_f, x = YPR, y = SPR, text = ""),
                     xspan |> group_by(growth_f) |>
                       reframe(x = xspan * c(0.01, 0.05, 0.09, 0.13), y = 0.33, text = ""))
    p <- ggplot(d, aes(YPR, SPR)) +
      geom_hline(yintercept = 0.3, linetype = 2, colour = "grey60") +
      annotate("text", x = -Inf, y = 0.3, label = "30% SPR", hjust = -0.15, vjust = -0.5,
               size = 2.5, colour = "grey40") +
      geom_path(aes(colour = scen, linetype = scen), linewidth = 0.55) +
      geom_segment(data = tk, aes(x = x, y = y, xend = xend, yend = yend, colour = lev),
                   linewidth = 0.75, show.legend = FALSE) +
      ggrepel::geom_label_repel(data = lab, aes(x, y, label = text), size = 2.4, colour = "grey20",
        fill = "white", label.size = 0, label.padding = unit(0.08, "lines"), box.padding = 0.12,
        point.size = 0.6, point.padding = 0, min.segment.length = Inf, max.overlaps = Inf,
        seed = 1, force = 0.6) +
      facet_grid(spn ~ growth_f, scales = "free_x") +
      scale_colour_manual(values = c(reg_colors[lv], tc), breaks = lv, name = NULL) +
      scale_linetype_manual(values = reg_linetypes(lv), name = NULL) +
      scale_x_continuous(n.breaks = 4, expand = expansion(mult = c(0.02, 0.04))) +
      scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25)) +
      coord_cartesian(ylim = c(0, 1.02)) +
      guides(colour = guide_legend(nrow = 2, byrow = TRUE),
             linetype = guide_legend(nrow = 2, byrow = TRUE)) +
      labs(x = "Yield per recruit (kg)", y = "SPR") + th +
      theme(legend.key.width = unit(2.2, "lines"), legend.text = element_text(margin = margin(r = 10)))
    key <- legend_of(
      ggplot(data.frame(lev = factor(names(tc), names(tc)), x = 0, y = 0), aes(x, y, colour = lev)) +
        geom_segment(aes(xend = 1, yend = 0), linewidth = 1.2) +
        scale_colour_manual(values = tc, name = "Tick marks") + th +
        theme(legend.key.width = unit(1.2, "lines")))
    plot_grid(p, key, ncol = 1, rel_heights = c(1, 0.06))
  })
  plot_grid(plotlist = rows, ncol = 1)
}


# ── Figure 3: Walleye eggs and mega-spawners ─────────────────────────────────
# (A) Eggs per recruit by 10-mm length class unfished (gray) and at U = 30%
# for each regulation, with L50 and the mega-spawner lengths (at least 1.1
# times Lopt, Froese 2004) marked. (B) Mega-spawner eggs as a share of
# unfished, and (C) mega-spawners as a share of stock-length fish, against U.
# `grid` is the list in scripts/deterministic_grid.rds.
fig_walleye_eggs <- function(grid) {
  cfg <- species_figs$walleye; wl <- cfg$scen_levels; wU <- cfg$target_U
  L50 <- get_species_preset("walleye")$mat_size
  th  <- theme_line() + theme(legend.position = "none")
  ws <- grid$walleye |>
    mutate(reg = factor(scenario, wl), growth_f = growth_factor(growth_preset)) |>
    group_by(growth_f, reg) |> mutate(mega_kept = mega_eggs / mega_eggs[U == 0]) |> ungroup()
  pr  <- grid$profile |> mutate(reg = factor(scenario, wl), growth_f = growth_factor(growth_preset))
  unf <- dplyr::filter(pr, U == 0, reg == wl[1]); fis <- dplyr::filter(pr, round(U, 2) == 0.3)
  band <- distinct(unf, growth_f, Lopt)
  pa <- ggplot() +
    geom_rect(data = band, aes(xmin = 1.1 * Lopt, xmax = Inf, ymin = -Inf, ymax = Inf), fill = "#f1eaf4") +
    geom_text(data = band, aes(x = 1.1 * Lopt, y = Inf, label = "Mega-spawners"), hjust = -0.08,
              vjust = 1.6, size = 2.5, colour = "grey30") +
    geom_vline(xintercept = L50, linetype = 3, colour = "grey45") +
    geom_text(data = data.frame(x = L50), aes(x, Inf, label = paste("L50", L50, "mm")), angle = 90,
              hjust = 1.1, vjust = -0.5, size = 2.4, colour = "grey35") +
    geom_area(data = unf, aes(L, eggs / 1000, fill = "Unfished"), colour = NA) +
    geom_line(data = fis, aes(L, eggs / 1000, colour = reg), linewidth = 0.7) +
    facet_wrap(~growth_f, nrow = 1) +
    scale_colour_manual(values = reg_colors[wl], name = NULL) +
    scale_fill_manual(values = c(Unfished = "grey82"), name = NULL) +
    scale_y_continuous(limits = c(0, 3.25), breaks = 0:3, expand = expansion(mult = c(0.02, 0))) +
    coord_cartesian(xlim = c(200, 800)) +
    labs(x = "Total length (mm)", y = "Eggs per recruit by 10-mm\nlength class (thousands)") + th
  uline <- function(y, ylab, xlab = NULL, extra = NULL, ylim = c(0, 1)) {
    ggplot(ws, aes(U, .data[[y]], colour = reg)) + extra + geom_line(linewidth = 0.75) +
      facet_wrap(~growth_f, nrow = 1) +
      scale_colour_manual(values = reg_colors[wl]) +
      scale_x_continuous(breaks = c(0, wU, 1), labels = scales::percent) +
      scale_y_continuous(labels = scales::percent, limits = ylim) +
      labs(x = xlab, y = ylab) + th +
      theme(strip.text = element_blank(), strip.background = element_blank(),
            panel.grid.major.x = element_line(colour = "grey70", linewidth = 0.4))
  }
  froese <- list(annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.3, ymax = 0.4, fill = "grey90"),
                 geom_hline(yintercept = 0.2, linetype = 2, colour = "grey55"),
                 annotate("text", x = 1, y = 0.35, label = "Froese (2004): 30-40% healthy", hjust = 1,
                          size = 2.3, colour = "grey35"),
                 annotate("text", x = 0.01, y = 0.2, label = "below 20%: concern", hjust = 0,
                          vjust = 1.5, size = 2.3, colour = "grey35"))
  pb <- uline("mega_kept", "Mega-spawner eggs\n(% of unfished)")
  pc <- uline("pop_mega", "Mega-spawners in the\npopulation (% of stock-\nlength fish)",
              xlab = "Exploitation rate (U)", extra = froese,
              ylim = c(0, max(0.45, max(ws$pop_mega))))
  leg <- legend_of(pa + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2)))
  plot_grid(plot_grid(pa, pb, pc, ncol = 1, align = "v", axis = "lr", rel_heights = c(1.15, 1, 1),
                      labels = c("A", "B", "C"), label_size = 11),
            leg, ncol = 1, rel_heights = c(1, 0.07))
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

# ── Figure 4: change from each species' reference regulation ─────────────────
# SPR, YPR, memorable fish (MPR) and trophy fish (TPR) per recruit under each
# regulation relative to the species' reference regulation (species_figs), at
# the middle exploitation rate, on a log axis so a halving and a doubling are
# the same distance from 0%. Points are growth rates.
fig_change <- function(res) {
  ref  <- vapply(fig_species, function(s) species_figs[[s]]$reference, character(1))
  midU <- vapply(fig_species, function(s) species_figs[[s]]$target_U[2], numeric(1))
  ch <- res |> dplyr::filter(species %in% fig_species, round(U, 2) == round(midU[species], 2)) |>
    select(species, scenario, growth_preset, SPR, YPR, MPR, TPR) |>
    tidyr::pivot_longer(c(SPR, YPR, MPR, TPR), names_to = "metric") |>
    group_by(species, growth_preset, metric) |>
    mutate(ratio = value / value[scenario == ref[first(species)]]) |> ungroup() |>
    dplyr::filter(scenario != ref[species])
  ch$ord <- mapply(function(s, g) match(g, species_figs[[s]]$scen_levels), ch$species, ch$scenario)
  ch$scen <- factor(ch$scenario,
                    rev(unique(ch$scenario[order(match(ch$species, fig_species), ch$ord)])))
  # Every species compared with no regulation: species names on the strips and
  # the reference in the axis title; otherwise each strip names its reference
  same_ref <- all(ref == "No regulation")
  vs <- ifelse(ref == "No regulation", "no regulation", ref)
  ch$species  <- factor(ch$species, fig_species,
                        if (same_ref) species_name[fig_species]
                        else paste0(species_name[fig_species], "\nvs. ", vs))
  ch$metric   <- factor(ch$metric, c("SPR", "YPR", "MPR", "TPR"))
  ch$growth_f <- growth_factor(ch$growth_preset)
  ch$y <- as.numeric(ch$scen) + c(0.22, 0, -0.22)[as.integer(ch$growth_f)]
  regs <- levels(ch$scen)
  ggplot(ch, aes(ratio, y)) + geom_vline(xintercept = 1, colour = "grey50") +
    geom_segment(aes(x = 1, xend = ratio, yend = y), colour = "grey75", linewidth = 0.3) +
    geom_point(aes(shape = growth_f, fill = growth_f), size = 2.1) +
    scale_y_continuous(breaks = seq_along(regs), labels = regs, expand = expansion(add = 0.4)) +
    scale_x_continuous(trans = "log2", limits = ratio_limits, breaks = ratio_breaks,
                       labels = pct_lab) +
    scale_shape_manual(values = c(21, 24, 22), name = NULL) +
    scale_fill_manual(values = c("#fee090", "#91bfdb", "#4575b4"), name = NULL) +
    facet_grid(species ~ metric, scales = "free", space = "free_y") +
    labs(x = if (same_ref) "Change from no regulation (log scale)"
             else "Change from the reference regulation (log scale)", y = NULL) +
    theme_line() + theme(panel.grid.major.y = element_blank(),
                         panel.spacing.x = unit(1.8, "lines"))
}


# ── Figure 5: Largemouth Bass gains over no regulation ───────────────────────
# Memorable fish per 100 recruits, SPR (percentage points) and yield per
# recruit (kg) gained over no regulation by the 305-mm minimum and the
# 305-508 mm protected slot, at discard mortality 0.05 (solid) and 0.30
# (dashed), against U. A gain below 0 is a loss.
fig_lmb_discard <- function(res) {
  cfg <- species_figs$lmb_south; lv <- cfg$scen_levels
  rows <- c(dMPR = "Memorable fish gained over\nno regulation (per 100 recruits)",
            dSPR = "SPR gain over\nno regulation (points)",
            dYPR = "YPR gain over\nno regulation (kg)")
  d   <- dplyr::filter(res, species == "lmb_south")
  nr  <- d |> dplyr::filter(scenario == "No regulation") |>
    select(growth_preset, U, SPR0 = SPR, MPR0 = MPR, YPR0 = YPR)
  dd  <- d |> dplyr::filter(scenario != "No regulation", U > 0) |>
    left_join(nr, by = c("growth_preset", "U")) |>
    transmute(scen = factor(scenario, lv), growth_f = growth_factor(growth_preset), U,
              dMPR = MPR - MPR0, dSPR = 100 * (SPR - SPR0), dYPR = YPR - YPR0) |>
    tidyr::pivot_longer(c(dMPR, dSPR, dYPR), names_to = "metric") |>
    mutate(metric = factor(rows[metric], rows))
  ggplot(dd, aes(U, value, colour = scen, linetype = scen)) +
    geom_hline(yintercept = 0, colour = "grey50") + geom_line(linewidth = 0.75) +
    facet_grid(metric ~ growth_f, scales = "free_y", switch = "y") +
    scale_colour_manual(values = reg_colors[lv], name = NULL) +
    scale_linetype_manual(values = reg_linetypes(lv), name = NULL) +
    scale_x_continuous(breaks = c(0, cfg$target_U, 1), labels = scales::percent) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE),
           linetype = guide_legend(nrow = 2, byrow = TRUE)) +
    labs(x = "Exploitation rate (U)", y = NULL) +
    theme_line() +
    theme(strip.placement = "outside", strip.background.y = element_blank(),
          legend.key.width = unit(2.2, "lines"), legend.text = element_text(margin = margin(r = 10)),
          panel.grid.major.x = element_line(colour = "grey70", linewidth = 0.4))
}


# ── Figure 6: White Crappie exposure to harvest before memorable size ────────
# Memorable (top) and trophy (bottom) fish as a share of unfished against the
# years a fish is open to harvest before it reaches that length, at the three
# exploitation rates of the stochastic runs, for every regulation (color) and
# growth rate (shape). Log y axis, so the dashed exponential fit through all
# points is a straight line; r is the correlation on that log scale.
fig_exposure <- function(res, exposure, species_key = "white_crappie") {
  cfg <- species_figs[[species_key]]; sp <- get_species_preset(species_key)
  lab_m <- sprintf("Memorable fish (%d mm)", sp$memorable_size)
  lab_t <- sprintf("Trophy fish (%d mm)", sp$trophy_size)
  ulab  <- paste0("U = ", round(100 * cfg$target_U), "%")
  d <- res |> dplyr::filter(species == species_key) |> group_by(scenario, growth_preset) |>
    mutate(MPR = MPR / MPR[U == 0], TPR = TPR / TPR[U == 0]) |> ungroup() |>
    dplyr::filter(round(100 * U) %in% round(100 * cfg$target_U)) |>
    left_join(dplyr::filter(exposure, species == species_key) |>
                select(scenario, growth_preset, memorable_years, trophy_years),
              by = c("scenario", "growth_preset"))
  long <- bind_rows(
    transmute(d, scenario, growth_preset, U, years = memorable_years, value = MPR, metric = lab_m),
    transmute(d, scenario, growth_preset, U, years = trophy_years, value = TPR, metric = lab_t)) |>
    mutate(metric = factor(metric, c(lab_m, lab_t)), reg = factor(scenario, cfg$scen_levels),
           growth_f = growth_factor(growth_preset),
           Ulab = factor(paste0("U = ", round(100 * U), "%"), ulab))
  fits <- long |> group_by(metric, Ulab) |>
    group_modify(~ {
      m  <- lm(log(value) ~ years, data = .x)
      xs <- seq(0, max(long$years[long$metric == .y$metric]) * 1.05, length.out = 100)
      data.frame(years = xs, value = exp(predict(m, data.frame(years = xs))),
                 r = cor(.x$years, log(.x$value)))
    }) |> ungroup()
  rlab <- fits |> group_by(metric, Ulab) |> summarise(r = first(r), .groups = "drop") |>
    mutate(text = sprintf("r = %.3f", r))
  ggplot(long, aes(years, value)) +
    geom_line(data = fits, linetype = 2, colour = "grey55") +
    geom_point(aes(fill = reg, shape = growth_f), size = 2.6, stroke = 0.35, colour = "grey15") +
    geom_text(data = rlab, aes(x = Inf, y = Inf, label = text), hjust = 1.05, vjust = 1.6, size = 2.4,
              colour = "grey35") +
    facet_grid(metric ~ Ulab, switch = "y") +
    scale_fill_manual(values = reg_colors[cfg$scen_levels], name = NULL) +
    scale_shape_manual(values = c(21, 24, 22), name = NULL) +
    scale_y_log10(labels = scales::percent, breaks = e_ticks,
                  limits = function(l) bracket_ticks(e_ticks)(c(min(l[1], 0.04), 1))) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.05))) +
    guides(fill = guide_legend(override.aes = list(shape = 21, size = 3), nrow = 2, byrow = TRUE,
                               order = 1),
           shape = guide_legend(order = 2)) +
    labs(x = "Years vulnerable to harvest before reaching the size (mean over fish that reach it)",
         y = "Share of unfished fish left (log scale)") +
    theme_fig(base_size = 10) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom", legend.box = "vertical",
          legend.spacing.y = unit(0, "lines"), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90))
}


# ── Figures S1 and S2: exposure for every species and growth rate ────────────
# Memorable (metric = "MPR", Figure S1) or trophy (metric = "TPR", Figure S2)
# fish per 100 recruits against years open to harvest before that length, one
# row per species and one column per growth rate. Each regulation is a column
# of three points, the exploitation rates of the stochastic runs; Largemouth
# Bass at discard mortality 0.05. Log y axis.
fig_exposure_supp <- function(res, exposure, metric = c("MPR", "TPR")) {
  metric <- match.arg(metric)
  yrs <- if (metric == "MPR") "memorable_years" else "trophy_years"
  th  <- theme_fig(base_size = 10) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom",
          panel.spacing.x = unit(1, "lines"))
  row_plot <- function(sp) {
    cfg  <- species_figs[[sp]]
    size <- unique(exposure[[if (metric == "MPR") "memorable_size" else "trophy_size"]][exposure$species == sp])
    e <- exposure |> dplyr::filter(species == sp, !grepl("D = 0.30", scenario)) |>
      transmute(scenario, growth_preset, years = .data[[yrs]])
    # Within a panel, regulations within 3% of the axis of each other are
    # moved sideways so both show
    e <- e |> group_by(growth_preset) |> mutate(tol = 0.03 * max(years)) |>
      arrange(growth_preset, years) |>
      mutate(grp = cumsum(c(TRUE, diff(years) > first(tol)))) |> group_by(growth_preset, grp) |>
      mutate(years = mean(years) + (rank(years, ties.method = "first") - (n() + 1) / 2) * 4 / 3 * tol) |>
      ungroup() |> select(scenario, growth_preset, years)
    d <- res |> dplyr::filter(species == sp, !grepl("D = 0.30", scenario),
                       round(U, 2) %in% round(cfg$target_U, 2)) |>
      transmute(scenario, growth_preset, U, value = .data[[metric]]) |>
      left_join(e, by = c("scenario", "growth_preset")) |>
      mutate(lev = factor(paste0("U = ", round(100 * U), "%"), names(u_colors(sp))),
             growth_f = growth_factor(growth_preset), spn = species_name[[sp]])
    lab <- bind_rows(d |> group_by(growth_preset, scenario) |>
                       slice_max(value, n = 1, with_ties = FALSE) |> ungroup() |>
                       mutate(text = short_label(scenario)),
                     mutate(d, text = ""))
    ggplot(d, aes(years, value)) +
      geom_line(aes(group = scenario), colour = "grey70", linewidth = 0.5) +
      geom_point(aes(fill = lev), shape = 21, size = 2.5, stroke = 0.3, colour = "grey20") +
      ggrepel::geom_text_repel(data = lab, aes(label = text), size = 2.3, colour = "grey20",
        nudge_y = 0.12, min.segment.length = Inf, box.padding = 0.15, max.overlaps = Inf,
        seed = 1) +
      facet_grid(spn ~ growth_f, scales = "free_x") +
      scale_fill_manual(values = u_colors(sp), name = NULL) +
      scale_y_log10(breaks = c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30),
                    labels = function(b) format(b, drop0trailing = TRUE),
                    expand = expansion(mult = c(0.05, 0.15))) +
      scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.03, 0.12))) +
      labs(x = sprintf("Years vulnerable to harvest before %d mm", size),
           y = sprintf("%s fish per 100 recruits (log scale)",
                       if (metric == "MPR") "Memorable" else "Trophy")) + th
  }
  plot_grid(plotlist = lapply(fig_species, row_plot), ncol = 1)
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
  ticks <- sort(as.vector(outer(steps, 10^(-3:3))))
  # The axis runs from the tick at or below the lowest value to the tick at
  # or above the highest, so every value sits between two labelled ticks
  t_lo <- max(ticks[ticks <= lo * (1 + 1e-9)])
  t_hi <- min(ticks[ticks >= hi * (1 - 1e-9)])
  scale_y_log10(limits = c(t_lo, t_hi),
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
    dplyr::filter(U %in% cfg$target_U) |>
    mutate(scenario = factor(scenario, levels = cfg$scen_levels),
           # U as evenly spaced groups, regulations side by side
           U_label  = factor(scales::percent(U, accuracy = 1),
                             levels = scales::percent(sort(cfg$target_U), accuracy = 1)))
  if (anyNA(d$scenario))
    stop("Regulations not in species_figs$", species_key, "$scen_levels: ",
         paste(unique(df$scenario[!df$scenario %in% cfg$scen_levels]), collapse = ", "))
  growths <- intersect(growths, unique(d$growth_preset))
  axes    <- lapply(setNames(metrics, metrics), function(m)
    metric_y_axis(m, d[[m]], ypr_log = cfg$ypr_log))
  dodge   <- position_dodge(width = 0.85)

  panels <- list()
  for (g in growths) for (m in metrics) {
    p <- ggplot(dplyr::filter(d, growth_preset == g), aes(x = U_label, y = .data[[m]], fill = scenario))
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
                   size = 1.26, stroke = 0.28, show.legend = TRUE) +
      scale_fill_manual(values = scenario_colors(cfg$scen_levels), guide = "none") +
      scale_shape_manual(values = scenario_shapes(cfg$scen_levels), limits = cfg$scen_levels,
                         labels = italicize_DU, name = NULL,
                         guide = guide_legend(override.aes = list(
                           fill = unname(scenario_colors(cfg$scen_levels)), size = 3))) +
      axes[[m]] +
      labs(x = NULL, y = metric_title[[m]]) +
      theme_fig(base_size = 12) +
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
    label <- ggdraw() + draw_label(paste(growth_labels[[growths[i]]], "growth"),
                                   fontface = "bold", size = 13, x = 0.01, hjust = 0)
    body  <- plot_grid(plotlist = al[(i - 1) * k + seq_len(k)], nrow = 1)
    plot_grid(label, body, ncol = 1, rel_heights = c(0.1, 1))
  })
  # One x-axis title, under the panels
  xlab  <- ggdraw() + draw_label(u_axis_title, size = 12)
  grid  <- plot_grid(plotlist = c(rows, list(xlab)), ncol = 1,
                     rel_heights = c(rep(1, length(rows)), 0.08))
  # White background: the labels and legend have none of their own, and a
  # transparent PNG shows seams between the pieces
  # (the legend column widens for long regulation names)
  plot_grid(grid, legend, nrow = 1,
            rel_widths = c(k, 0.62 * max(1, max(nchar(cfg$scen_levels)) / 23))) +
    theme(plot.background = element_rect(fill = "white", colour = NA))
}

# Size (width, height in inches) of a violin figure with n growth rows and
# k output columns.
violin_size <- function(n, k = 2) c(4 * k + 1, 2.9 * n + 0.3)

# The two violin figures for each species: SPR and YPR, then size structure
# (PSD, and memorable and trophy fish per 100 recruits). QPR and PSD-M are in
# the CSV files.
figure_sets <- list(c("SPR", "YPR"), c("PSD", "MPR", "TPR"))


# ── Probability that SPR falls below 30% (stochastic runs) ───────────────────
# One row per species and one column per growth rate, as in Figure 2. Each
# cell is the share of replicates whose SPR (the mean over the final 50 years
# of the run) is below 30%, at the exploitation rates marked in Figure 2.
# `sims` has one row per replicate with species, scenario (short labels),
# growth_preset, U and SPR; any subset of species and growth rates works
# (sensitivity runs). Each regulation's line color and type from Figure 2 sit
# left of the first column.
spr_risk_prob <- function(sims)
  sims |> group_by(species, scenario, growth_preset, U) |>
    summarise(p = mean(SPR < 0.30), .groups = "drop")

spr_risk_height <- function(sims) 0.9 + 2.15 * length(intersect(fig_species, unique(sims$species)))

fig_spr_risk <- function(sims) {
  prob <- spr_risk_prob(sims)
  fmt_p <- function(p) ifelse(p == 0, "0", ifelse(p == 1, "1", ifelse(p < 0.01, "<0.01",
                       ifelse(p > 0.99, ">0.99", sprintf("%.2f", p)))))
  ramp <- c("#FFFFFF", "#D9D9D9", "#969696", "#525252", "#000000")
  sps  <- intersect(fig_species, unique(prob$species))
  rows <- lapply(sps, function(sp) {
    cfg <- species_figs[[sp]]; lv <- cfg$scen_levels
    d <- prob |> dplyr::filter(species == sp) |>
      mutate(scen = factor(scenario, rev(lv)), growth_f = growth_factor(growth_preset),
             Uf = factor(scales::percent(U, 1), scales::percent(cfg$target_U, 1)),
             spn = species_name[[sp]])
    first_g <- levels(droplevels(d$growth_f))[1]
    key <- data.frame(scen = factor(lv, rev(lv)), col = unname(reg_colors[lv]),
                      lt = unname(reg_linetypes(lv)), spn = species_name[[sp]],
                      growth_f = factor(first_g, levels(d$growth_f)))
    ggplot(d, aes(Uf, scen)) +
      geom_tile(aes(fill = p), colour = "white", linewidth = 0.8) +
      geom_text(aes(label = fmt_p(p), colour = p > 0.55), size = 2.9) +
      geom_segment(data = key, aes(x = -0.32, xend = 0.22, y = scen, yend = scen),
                   colour = key$col, linetype = key$lt, linewidth = 0.8, inherit.aes = FALSE) +
      facet_grid(spn ~ growth_f, drop = TRUE) +
      scale_fill_gradientn(colours = ramp, limits = c(0, 1)) +
      scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
      scale_x_discrete(position = "top", expand = expansion(add = 0.05)) +
      scale_y_discrete(labels = italicize_DU) +
      coord_cartesian(clip = "off") +
      labs(x = NULL, y = NULL) +
      theme_fig(base_size = 10) +
      theme(panel.grid = element_blank(), panel.border = element_blank(),
            axis.ticks = element_blank(), legend.position = "none",
            axis.text.y = element_text(colour = "black", size = 9, margin = margin(r = 26)),
            axis.text.x.top = element_text(colour = "black", size = 8.5),
            strip.placement = "outside", panel.spacing.x = unit(0.8, "lines"),
            plot.margin = margin(4, 4, 6, 40))
  })
  key <- legend_of(ggplot(data.frame(x = 1, y = 1, p = c(0, 1)), aes(x, y, fill = p)) + geom_tile() +
    scale_fill_gradientn(colours = ramp, limits = c(0, 1), name = "Probability SPR < 30%",
                         breaks = seq(0, 1, 0.25)) +
    theme_fig(base_size = 10) +
    theme(legend.position = "bottom", legend.key.width = unit(3, "lines"),
          legend.key.height = unit(0.7, "lines"), legend.title = element_text(vjust = 0.8)))
  h <- spr_risk_height(prob)
  top <- ggdraw() + draw_label(u_axis_title, size = 10, x = 0.62)
  plot_grid(top, plot_grid(plotlist = rows, ncol = 1, align = "v", axis = "lr"), key,
            ncol = 1, rel_heights = c(0.25, h - 0.6, 0.35))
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

# SPR against yield per recruit at moderate growth, U 0 to 100%, one row per
# species and one column per setting in `settings` (main settings first). Grey curves in every panel are the main
# settings; points mark the middle exploitation rate (species_figs$target_U).
# Curves running side by side are nudged apart as in Figure 2 (gap in
# inches; 0 turns the nudge off).
# Largemouth Bass have no "No dome" panel curves of their own (sigmoid
# capture is already their main setting), so that panel shows only the grey
# main curves.
fig_sensitivity_curves <- function(det, settings = names(sens_setting_labels),
                                   growth = "moderate", nudge_gap = 0.03) {
  settings <- union("Main", settings)
  det <- dplyr::filter(det, growth_preset == growth, setting %in% settings)
  lv  <- sens_setting_labels[intersect(names(sens_setting_labels), settings)]
  det$setting <- factor(sens_setting_labels[det$setting], lv)
  # Two-line strip titles and legend labels so eight columns fit on a page
  strip_lab <- function(x) sub("^(Main|M|Growth CV|Capture length|No|DD recruitment|DD growth) ", "\\1\n", x)
  wrap_lab  <- function(x) sub("(mm), ", "\\1,\n", sub("^(Protected slot|Harvest slot) ", "\\1\n", x))
  x_breaks  <- list(lmb_south = c(0, 0.08, 0.16), walleye = c(0, 0.1, 0.2),
                    white_crappie = c(0, 0.03, 0.06))
  rows <- lapply(fig_species, function(sk) {
    lv   <- species_figs[[sk]]$scen_levels
    # Curves nudged apart as in Figure 2 (panels about 1.1 x 1.45 in. on the page)
    # Curves running side by side are nudged apart as in Figure 2, with a
    # smaller gap for these small panels.
    d    <- dplyr::filter(det, species == sk) |> arrange(U) |>
      transmute(scenario = factor(scenario, lv), setting, U, YPR, SPR,
                panel = setting, scen = scenario) |>
      nudge_curves(W = 1.1, H = 1.45, yspan = 1.02 * 1.1, gap = nudge_gap)
    main <- dplyr::filter(d, setting == sens_setting_labels[["Main"]]) |> dplyr::select(-setting)
    pts  <- dplyr::filter(d, abs(U - species_figs[[sk]]$target_U[2]) < 1e-9)
    ggplot(d, aes(YPR, SPR, group = scenario)) +
      geom_hline(yintercept = 0.3, colour = "grey60", linetype = "dotted", linewidth = 0.3) +
      geom_path(data = main, colour = "grey85", linewidth = 0.4) +
      geom_path(aes(colour = scenario, linetype = scenario), linewidth = 0.45) +
      geom_point(data = pts, aes(fill = scenario), shape = 21, size = 1.1, colour = "black",
                 stroke = 0.2) +
      scale_colour_manual(values = reg_colors[lv], labels = wrap_lab, name = species_name[[sk]],
                          drop = FALSE) +
      scale_fill_manual(values = reg_colors[lv], labels = wrap_lab, name = species_name[[sk]],
                        drop = FALSE) +
      scale_linetype_manual(values = reg_linetypes(lv), labels = wrap_lab,
                            name = species_name[[sk]], drop = FALSE) +
      scale_x_continuous(breaks = x_breaks[[sk]]) +
      scale_y_continuous(labels = scales::percent, limits = c(0, 1.02), breaks = c(0, 0.3, 0.5, 1)) +
      facet_wrap(~setting, nrow = 1, drop = FALSE, labeller = as_labeller(strip_lab)) +
      labs(x = if (sk == tail(fig_species, 1)) "Yield per recruit (kg)" else NULL,
           y = paste0(species_name[[sk]], "\nSPR")) +
      theme_line() +
      theme(text = element_text(size = 8), axis.text = element_text(size = 6.5),
            strip.text = if (sk == fig_species[1]) element_text(size = 7.5) else element_blank(),
            legend.title = element_text(size = 7.5, face = "bold"),
            legend.text = element_text(size = 6.5), legend.key.width = unit(1.1, "lines"),
            legend.key.height = unit(0.9, "lines"), legend.position = "right",
            panel.spacing.x = unit(0.25, "lines"), plot.margin = margin(2, 2, 2, 2))
  })
  plot_grid(plotlist = rows, ncol = 1, align = "v", axis = "lr", rel_heights = c(1.12, 1, 1.08))
}

# Figure 4 layout for one sensitivity setting: each regulation's SPR, YPR, MPR
# and TPR relative to no regulation at the middle exploitation rate, under
# the main settings (open symbols) and under `setting` (filled), each
# compared with no regulation under the same settings. Only species run under
# that setting are shown.
fig_sensitivity_change <- function(det, setting) {
  sp_in <- intersect(fig_species, unique(det$species[det$setting == setting]))
  midU  <- vapply(fig_species, function(s) species_figs[[s]]$target_U[2], numeric(1))
  ch <- det |>
    dplyr::filter(.data$setting %in% c("Main", !!setting), species %in% sp_in,
                  round(U, 2) == round(midU[species], 2)) |>
    dplyr::select(setting, species, scenario, growth_preset, SPR, YPR, MPR, TPR) |>
    tidyr::pivot_longer(c(SPR, YPR, MPR, TPR), names_to = "metric") |>
    group_by(setting, species, growth_preset, metric) |>
    mutate(ratio = value / value[scenario == "No regulation"]) |> ungroup() |>
    dplyr::filter(scenario != "No regulation")
  ch$ord  <- mapply(function(s, g) match(g, species_figs[[s]]$scen_levels), ch$species, ch$scenario)
  ch$scen <- factor(ch$scenario,
                    rev(unique(ch$scenario[order(match(ch$species, fig_species), ch$ord)])))
  ch$species  <- factor(ch$species, sp_in, species_name[sp_in])
  ch$metric   <- factor(ch$metric, c("SPR", "YPR", "MPR", "TPR"))
  ch$growth_f <- growth_factor(ch$growth_preset)
  ch$y <- as.numeric(ch$scen) + c(0.22, 0, -0.22)[as.integer(ch$growth_f)]
  pairs <- tidyr::pivot_wider(ch, id_cols = c(species, scen, growth_f, metric, y),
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
    scale_y_continuous(breaks = seq_along(regs), labels = regs, expand = expansion(add = 0.4)) +
    scale_x_continuous(trans = "log2", limits = ratio_limits, breaks = ratio_breaks,
                       labels = pct_lab) +
    scale_shape_manual(values = c(21, 24, 22), name = NULL) +
    scale_fill_manual(values = c("#fee090", "#91bfdb", "#4575b4"), name = NULL) +
    facet_grid(species ~ metric, scales = "free", space = "free_y") +
    labs(x = "Change from no regulation (log scale)", y = NULL) +
    theme_line() + theme(panel.grid.major.y = element_blank(),
                         panel.spacing.x = unit(1.8, "lines"))
}

# Probability SPR < 30% under the main settings and each sensitivity setting,
# from the stochastic runs, at one growth rate (moderate by default): one row
# of panels per species, one column of panels per setting, exploitation rates
# within each. `prob` is spr_risk_prob() output with a `setting` column
# (labels as in sens_setting_labels). Largemouth Bass have no "No dome" run.
fig_spr_risk_settings <- function(prob, growth = "moderate") {
  fmt_p <- function(p) ifelse(p == 0, "0", ifelse(p == 1, "1", ifelse(p < 0.01, "<.01",
                       ifelse(p > 0.99, ">.99", sub("^0", "", sprintf("%.2f", p))))))
  ramp <- c("#FFFFFF", "#D9D9D9", "#969696", "#525252", "#000000")
  prob <- dplyr::filter(prob, growth_preset == growth)
  strip_lab <- function(x) sub("^(Main|M|Growth CV|Capture length|No|DD recruitment|DD growth) ", "\\1\n", x)
  rows <- lapply(fig_species, function(sp) {
    cfg <- species_figs[[sp]]; lv <- cfg$scen_levels
    d <- prob |> dplyr::filter(species == sp) |>
      mutate(scen = factor(scenario, rev(lv)),
             setting = factor(sens_setting_labels[setting], sens_setting_labels),
             Uf = factor(scales::percent(U, 1), scales::percent(cfg$target_U, 1)),
             spn = species_name[[sp]])
    ggplot(d, aes(Uf, scen)) +
      geom_tile(aes(fill = p), colour = "white", linewidth = 0.6) +
      geom_text(aes(label = fmt_p(p), colour = p > 0.55), size = 2.1) +
      facet_grid(spn ~ setting, drop = FALSE, labeller = labeller(setting = strip_lab)) +
      scale_fill_gradientn(colours = ramp, limits = c(0, 1)) +
      scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
      scale_x_discrete(position = "top", expand = expansion(add = 0.05)) +
      scale_y_discrete(labels = italicize_DU) +
      labs(x = NULL, y = NULL) +
      theme_fig(base_size = 8) +
      theme(panel.grid = element_blank(), panel.border = element_blank(),
            axis.ticks = element_blank(), legend.position = "none",
            axis.text.y = element_text(colour = "black", size = 7),
            axis.text.x.top = element_text(colour = "black", size = 6),
            strip.text.x = if (sp == fig_species[1]) element_text(size = 7) else element_blank(),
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
                           rel_heights = c(1.25, 1, 1)), key,
            ncol = 1, rel_heights = c(0.25, 6, 0.45))
}
