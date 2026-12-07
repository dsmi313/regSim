# scripts/complement_functions.R
#
# Figure functions for scripts/rfams_complements.R: one regSim figure for each
# figure in the rFAMS articles (https://fishr-core-team.github.io/rFAMS/), plus
# figures for the options added alongside them. Sourced by that script after
# scripts/figure_functions.R; nothing here runs on its own. The rFAMS article
# each figure answers is named above its function.
#
# Every run uses the manuscript settings through regSim::preset_inputs():
# moderate growth unless stated, growth CV 0.15, capture spread 10%, Lorenzen
# natural mortality, the preset dome (White Crappie and Walleye), and the
# discard mortality of the main runs. Runs are deterministic (constant
# recruitment, one replicate) unless the figure is about recruitment
# variation.

# Discard mortality and the main minimum length limit of each species, as in
# the main simulation scripts
cmp_D     <- c(white_crappie = 0.09, walleye = 0.10, lmb_south = 0.05)
cmp_limit <- c(white_crappie = 254, walleye = 457, lmb_south = 305)
# Minimum length limits for the curve figures (0 = no limit)
cmp_limits <- list(white_crappie = c(0, 203, 229, 254, 279, 305),
                   walleye       = c(0, 356, 406, 457, 508, 559),
                   lmb_south     = c(0, 254, 305, 356, 406, 457))
# Slots studied in the main runs
cmp_slots <- list(white_crappie = list(type = "harvest", lo = 254, hi = 356),
                  walleye       = list(type = "harvest", lo = 406, hi = 559),
                  lmb_south     = list(type = "protective", lo = 305, hi = 508))
cmp_U <- seq(0, 1, by = 0.02)

cmp_inputs <- function(k, ..., DisMort = cmp_D[[k]]) preset_inputs(k, DisMort = DisMort, ...)
cmp_spn <- function(k) factor(species_name[k], species_name[fig_species])
limit_label <- function(x) ifelse(x == 0, "No limit", paste(x, "mm"))
limit_colors <- function(n) c("grey45", scales::viridis_pal(begin = 0.15, end = 0.85, option = "D")(n - 1))

# Yearly mean and the 2.5th and 97.5th percentiles across replicates of the
# full-output matrices of a run (all_<name>, years in rows)
ts_bands <- function(o, names) {
  do.call(rbind, lapply(names, function(nm) {
    x <- o[[paste0("all_", nm)]]
    q <- apply(x, 1, stats::quantile, probs = c(0.025, 0.975), na.rm = TRUE)
    data.frame(Year = seq_len(nrow(x)), name = nm, mean = rowMeans(x, na.rm = TRUE),
               lo = q[1, ], hi = q[2, ], one = x[, 1])
  }))
}

# One deterministic run per U for a list of arguments, as a data.frame
sweep_U <- function(args, U = cmp_U) {
  do.call(rbind, lapply(U, function(u) {
    a <- args; a$U <- u
    cbind(U = u, do.call(run_population_simulation, a)$sim_df)
  }))
}

th_cmp <- function(base_size = 9)
  theme_fig(base_size) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        legend.key.width = unit(1.4, "lines"), panel.spacing = unit(0.8, "lines"),
        legend.text = element_text(margin = margin(r = 10)))

# Panels in rows (row_var) and columns (metric), each column with its own y
# axis shared down the column (facet_grid frees y only along rows). `build`
# draws one column's data without facets; the legend is taken from the full
# data.
column_panels <- function(long, row_var, build, x_title, caption = NULL) {
  cols <- levels(long$metric)
  ps <- lapply(seq_along(cols), function(i) {
    last <- i == length(cols)
    build(long[long$metric == cols[i], ]) +
      facet_grid(rows = vars(.data[[row_var]])) +
      labs(title = cols[i], x = NULL, y = NULL) +
      theme(legend.position = "none", plot.title = element_text(size = 8.5, hjust = 0.5),
            axis.title = element_blank(),
            strip.text.y = if (last) element_text() else element_blank(),
            strip.background.y = if (last) element_rect(fill = "white", colour = "grey20") else element_blank())
  })
  parts <- list(plot_grid(plotlist = ps, nrow = 1, align = "h", axis = "tb"),
                ggdraw() + draw_label(x_title, size = 9),
                legend_of(build(long) + theme(legend.position = "bottom")))
  heights <- c(1, 0.045, 0.07)
  if (!is.null(caption)) {
    parts <- c(parts, list(ggdraw() + draw_label(caption, x = 0.01, hjust = 0, size = 7.5)))
    heights <- c(heights, 0.05)
  }
  plot_grid(plotlist = parts, ncol = 1, rel_heights = heights)
}
pct_U <- scale_x_continuous("Exploitation rate, U (%)", breaks = seq(0, 1, 0.25),
                            labels = c("0", "25", "50", "75", "100"), expand = c(0.01, 0.01))


# rFAMS "Growth" (MANUAL_Growth): von Bertalanffy curve fitted with FSA to
# Lake Erie Walleye. regSim adds the spread of length at age it simulates
# (growth CV) and the slow, moderate and fast presets of each species. The
# Walleye panel shows the same Lake Erie fish (FSAdata::WalleyeErie2, location
# 3, 2010, as in the rFAMS article) with the FSA fit from regSim::fit_growth(),
# which also estimates the growth CV.
fig_c_growth <- function(erie = NULL) {
  rows <- lapply(fig_species, function(k) {
    sp <- get_species_preset(k)
    do.call(rbind, lapply(growth_levels, function(gr) {
      g <- get_growth_preset(k, gr); a <- seq(0, sp$amax, 0.1)
      mu <- pmax(0, g$linf * (1 - exp(-g$vbk * (a - g$t0))))
      data.frame(species = k, growth = growth_labels[[gr]], age = a, mu = mu,
                 lo = pmax(0, mu * (1 - 1.96 * 0.15)), hi = mu * (1 + 1.96 * 0.15))
    }))
  })
  d <- do.call(rbind, rows)
  d$spn <- cmp_spn(d$species); d$growth <- factor(d$growth, names(growth_colors))
  p <- ggplot(d, aes(age, mu, colour = growth, fill = growth)) +
    geom_ribbon(data = subset(d, growth == "Moderate"), aes(ymin = lo, ymax = hi),
                colour = NA, alpha = 0.18) +
    geom_line(linewidth = 0.8)
  sub <- NULL
  if (!is.null(erie)) {
    fit <- fit_growth(erie$age, erie$tl)
    ef <- data.frame(age = seq(0, max(erie$age), 0.1))
    ef$mu <- fit$Linf * (1 - exp(-fit$K * (ef$age - fit$t0)))
    ef$spn <- cmp_spn("walleye")
    pts <- data.frame(age = erie$age, tl = erie$tl, spn = cmp_spn("walleye"))
    p <- p + geom_jitter(data = pts, aes(age, tl), inherit.aes = FALSE, width = 0.12, height = 0,
                         size = 0.9, alpha = 0.35, colour = "black") +
      geom_line(data = ef, aes(age, mu), inherit.aes = FALSE, colour = "black",
                linewidth = 0.7, linetype = "22")
    sub <- sprintf(paste0("Black points: Lake Erie Walleye (FSAdata WalleyeErie2, location 3, 2010; n = %d). ",
                          "Dashed: FSA fit, Linf %.0f mm, K %.3f, t0 %.2f, growth CV %.2f."),
                   fit$n, fit$Linf, fit$K, fit$t0, fit$growth_cv)
  }
  sub <- paste(c("Band: 95% of lengths at age with moderate growth (growth CV 0.15, as in the main runs).", sub),
               collapse = "\n")
  p + facet_wrap(~ spn, scales = "free", nrow = 1) +
    scale_colour_manual(values = growth_colors, name = "regSim growth preset:") +
    scale_fill_manual(values = growth_colors, guide = "none") +
    scale_y_continuous("Total length (mm)", limits = c(0, NA), expand = expansion(mult = c(0, 0.04))) +
    scale_x_continuous("Age (years)", expand = c(0.01, 0.01)) +
    labs(caption = sub) + th_cmp() +
    theme(plot.caption = element_text(hjust = 0, size = 7.5))
}


# rFAMS "Mortality" (MANUAL_Mortality): constant conditional natural mortality,
# total mortality and exploitation, and natural mortality estimators.
# regSim: (a) natural mortality by length (Lorenzen), which rFAMS keeps
# constant; (b) rFAMS exploitation u in a type-2 fishery against regSim's U,
# which is FAMS cf in a type-1 fishery, from rFAMS::seeMorts() through
# regSim::fams_mortality(); (c) the rFAMS and FSA natural mortality estimates
# for each species' moderate growth, with regSim's preset M.
fig_c_mortality <- function() {
  # (a) M by length
  ma <- do.call(rbind, lapply(fig_species, function(k) {
    a <- cmp_inputs(k); vc <- attr(a, "parts")$vc; sp <- attr(a, "parts")$sp
    keep <- a$bin_midpoints >= 50 & a$bin_midpoints <= 1.2 * attr(a, "parts")$g$linf
    data.frame(species = k, L = a$bin_midpoints[keep], M = vc$M_bins[keep],
               Mp = attr(a, "parts")$g$nat_mort, stock = sp$stock_size)
  }))
  ma$spn <- cmp_spn(ma$species)
  pa <- ggplot(ma, aes(L, M, colour = spn)) +
    geom_hline(aes(yintercept = Mp, colour = spn), linetype = 3) +
    geom_line(linewidth = 0.8) +
    scale_y_log10(breaks = m_ticks, labels = as.character, limits = bracket_ticks(m_ticks)) +
    scale_colour_manual(values = sp_colors, name = NULL) +
    labs(x = "Total length (mm)", y = "Natural mortality M (log scale)",
         title = "(a) Natural mortality by length") +
    th_cmp() + theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1),
                     legend.background = element_blank())
  # (b) exploitation in a type-2 fishery against regSim's U (type 1)
  Us <- seq(0, 0.98, by = 0.02)
  mb <- do.call(rbind, lapply(fig_species, function(k) {
    M <- get_growth_preset(k, "moderate")$nat_mort
    f <- fams_mortality(U = Us, M = M, type = 2)
    data.frame(species = k, U = f$U, u = f$u)
  }))
  mb$spn <- cmp_spn(mb$species)
  pb <- ggplot(mb, aes(U, u, colour = spn)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = 2) +
    annotate("text", x = 0.03, y = 0.97, hjust = 0, vjust = 1, size = 2.6, colour = "grey35",
             label = "Dashed: type 1 (regSim), u = U\nSolid: rFAMS type 2, u = A F / Z") +
    geom_line(linewidth = 0.8) +
    pct_U + scale_y_continuous("Annual exploitation, u (%)", breaks = seq(0, 1, 0.25),
                               labels = c("0", "25", "50", "75", "100"), limits = c(0, 1)) +
    scale_colour_manual(values = sp_colors, guide = "none") +
    labs(title = "(b) Exploitation at the same F and M") + th_cmp()
  # (c) natural mortality estimates
  mc <- do.call(rbind, lapply(fig_species, function(k) {
    e <- natural_mortality_estimates(species = k, growth = "moderate")
    data.frame(species = k, method = e$method, M = e$M,
               Mp = get_growth_preset(k, "moderate")$nat_mort)
  }))
  mc$spn <- cmp_spn(mc$species)
  lev <- rev(c(unique(mc$method[mc$method != "AVERAGE"]), "AVERAGE"))
  mc$y <- match(mc$method, lev) + c(0.22, 0, -0.22)[match(mc$species, fig_species)]
  pc <- ggplot(mc, aes(M, y, colour = spn, shape = method == "AVERAGE")) +
    geom_vline(data = unique(mc[c("spn", "Mp")]), aes(xintercept = Mp, colour = spn),
               linetype = 3) +
    geom_point(size = 1.8) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +
    scale_colour_manual(values = sp_colors, guide = "none") +
    scale_x_continuous("Natural mortality M", limits = c(0, NA)) +
    scale_y_continuous(NULL, breaks = seq_along(lev), labels = lev, expand = c(0.02, 0.02)) +
    labs(title = "(c) rFAMS and FSA estimates (moderate growth)",
         caption = "Dotted: regSim preset M. Estimates use the preset Linf, K, t0,\nmaximum age and weight-length exponent.") +
    th_cmp() + theme(panel.grid.minor = element_blank(), plot.caption = element_text(hjust = 0, size = 7))
  plot_grid(pa, pb, pc, nrow = 1, rel_widths = c(1, 0.9, 1.15), align = "h", axis = "tb")
}
sp_colors <- setNames(c("#1b9e77", "#d95f02", "#7570b3"), species_name[fig_species])


# rFAMS "Weight-Length" (MANUAL_WeightLength): log-log weight-length fits.
# regSim: each species' preset weight-length curve, and the Lake Erie Walleye
# weights (FSAdata::WalleyeErie2) fitted with regSim::fit_weight_length()
# against the Walleye preset.
fig_c_weight <- function(erie = NULL) {
  d <- do.call(rbind, lapply(fig_species, function(k) {
    sp <- get_species_preset(k); L <- seq(80, 1.2 * get_growth_preset(k, "moderate")$linf, 5)
    data.frame(species = k, L = L, W = sp$wl_a * L ^ sp$wl_b)
  }))
  d$spn <- cmp_spn(d$species)
  lx <- c(50, 100, 200, 300, 500, 1000); ly <- c(3, 10, 30, 100, 300, 1000, 3000, 10000)
  pa <- ggplot(d, aes(L, W, colour = spn)) + geom_line(linewidth = 0.8) +
    scale_x_log10("Total length (mm, log scale)", breaks = lx, limits = bracket_ticks(lx)) +
    scale_y_log10("Weight (g, log scale)", breaks = ly, labels = scales::comma,
                  limits = bracket_ticks(ly)) +
    scale_colour_manual(values = sp_colors, name = NULL) +
    labs(title = "(a) regSim presets") +
    th_cmp() + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
                     legend.background = element_blank())
  if (is.null(erie)) return(pa)
  e <- erie[!is.na(erie$w) & erie$w > 0, ]
  f <- fit_weight_length(e$tl, e$w)
  sp <- get_species_preset("walleye")
  L <- seq(min(e$tl), max(e$tl), length.out = 100)
  lines <- rbind(data.frame(L = L, W = f$wl_a * L ^ f$wl_b, what = "Fit to these fish"),
                 data.frame(L = L, W = sp$wl_a * L ^ sp$wl_b, what = "regSim Walleye preset"))
  pb <- ggplot(e, aes(tl, w)) + geom_point(size = 0.8, alpha = 0.3) +
    geom_line(data = lines, aes(L, W, linetype = what, colour = what), linewidth = 0.8) +
    scale_colour_manual(values = c("black", sp_colors[["Walleye"]]), name = NULL) +
    scale_linetype_manual(values = c(1, 2), name = NULL) +
    scale_x_log10("Total length (mm, log scale)", breaks = c(300, 400, 500, 600, 700, 800),
                  limits = bracket_ticks(c(300, 400, 500, 600, 700, 800))) +
    scale_y_log10("Weight (g, log scale)", labels = scales::comma,
                  breaks = c(300, 500, 1000, 2000, 3000, 5000),
                  limits = bracket_ticks(c(300, 500, 1000, 2000, 3000, 5000))) +
    labs(title = "(b) Lake Erie Walleye (FSAdata WalleyeErie2)",
         caption = sprintf("Fit: W = %.3g L^%.3f (log10 a = %.3f), r2 = %.3f, n = %d.\nPreset: W = %.3g L^%.2f.",
                           f$wl_a, f$wl_b, f$LWalpha, f$r2, f$n, sp$wl_a, sp$wl_b)) +
    th_cmp() + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
                     legend.background = element_blank(),
                     plot.caption = element_text(hjust = 0, size = 7.5))
  plot_grid(pa, pb, nrow = 1)
}


# rFAMS "Estimate yield based on one or more minimum length limits"
# (YPR_MinLL), first figure: yield against exploitation for several minimum
# lengths. regSim: yield per recruit and the outputs rFAMS does not have
# (SPR, memorable fish per 100 recruits, biomass relative to unfished).
fig_c_minll_curves <- function() {
  out <- c(YPR = "YPR (kg per recruit)", SPR = "SPR", MPR = "Memorable fish per 100 recruits",
           BB0 = "Biomass relative to unfished, B/B0")
  rows <- lapply(fig_species, function(k) {
    d <- do.call(rbind, lapply(cmp_limits[[k]], function(L)
      cbind(limit = L, sweep_U(cmp_inputs(k, Harvlim = L)))))
    long <- do.call(rbind, lapply(names(out), function(m)
      data.frame(limit = d$limit, U = d$U, metric = factor(out[[m]], out), value = d[[m]])))
    long$lim <- factor(limit_label(long$limit), limit_label(cmp_limits[[k]]))
    ref <- data.frame(metric = factor(out[c("SPR", "BB0")], out), y = 0.3)
    ggplot(long, aes(U, value, colour = lim)) +
      geom_hline(data = ref, aes(yintercept = y), linetype = 2, colour = "grey60") +
      geom_line(linewidth = 0.6) +
      facet_wrap(~ metric, nrow = 1, scales = "free_y") +
      scale_colour_manual(values = limit_colors(length(cmp_limits[[k]])),
                          name = paste0(species_name[[k]], "\nminimum length")) +
      pct_U + scale_y_continuous(NULL, limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
      th_cmp() + theme(legend.position = "right", legend.key.width = unit(1, "lines"),
                       strip.text = if (k == fig_species[1]) element_text() else element_blank(),
                       strip.background = if (k == fig_species[1]) element_rect(fill = "white", colour = "grey20") else element_blank(),
                       axis.title.x = if (k == fig_species[3]) element_text() else element_blank())
  })
  plot_grid(plotlist = rows, ncol = 1, align = "v", axis = "lr", rel_heights = c(1.1, 1, 1.1))
}


# rFAMS YPR_MinLL, second and fourth figures: fish reaching a length of
# interest (nAt) against exploitation, by minimum length and by length of
# interest. regSim::length_reach() counts fish per 100 recruits that reach a
# length, with growth variation, so some fish reach lengths their cohort's
# mean never does.
fig_c_reach <- function() {
  top <- do.call(rbind, lapply(fig_species, function(k) {
    sp <- get_species_preset(k)
    do.call(rbind, lapply(cmp_limits[[k]], function(L) {
      a <- cmp_inputs(k, Harvlim = L)
      do.call(rbind, lapply(cmp_U, function(u) {
        a$U <- u
        data.frame(species = k, limit = L, U = u,
                   n = 100 * length_reach(a, sp$memorable_size)$n_reach)
      }))
    }))
  }))
  pa_list <- lapply(fig_species, function(k) {
    x <- top[top$species == k, ]
    x$lim <- factor(limit_label(x$limit), limit_label(cmp_limits[[k]]))
    ggplot(x, aes(U, n, colour = lim)) + geom_line(linewidth = 0.6) +
      scale_colour_manual(values = limit_colors(length(cmp_limits[[k]])), name = NULL) +
      pct_U + scale_y_continuous(if (k == fig_species[1]) "Reaching memorable length\nper 100 recruits" else NULL,
                                 limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
      labs(title = species_name[[k]]) +
      guides(colour = guide_legend(ncol = 2)) +
      th_cmp() + theme(plot.title = element_text(size = 9, hjust = 0.5),
                       legend.text = element_text(size = 7), legend.key.width = unit(0.9, "lines"))
  })
  pa <- plot_grid(ggdraw() + draw_label("(a) By minimum length limit", x = 0.01, hjust = 0, size = 10),
                  plot_grid(plotlist = pa_list, nrow = 1, align = "h", axis = "tb"),
                  ncol = 1, rel_heights = c(0.08, 1))
  cats <- c(stock = "Stock", quality = "Quality", preferred = "Preferred",
            memorable = "Memorable", trophy = "Trophy")
  bot <- do.call(rbind, lapply(fig_species, function(k) {
    sp <- get_species_preset(k)
    lens <- unlist(sp[paste0(names(cats), "_size")])
    a <- cmp_inputs(k, Harvlim = cmp_limit[[k]])
    do.call(rbind, lapply(cmp_U, function(u) {
      a$U <- u
      r <- length_reach(a, lens)
      data.frame(species = k, U = u, cat = factor(cats, cats), n = 100 * r$n_reach)
    }))
  }))
  bot$spn <- cmp_spn(bot$species)
  bot <- bot[bot$n >= 0.001, ]      # below 1 in 100,000 recruits left off the log axis
  ticks <- c(0.001, 0.01, 0.1, 1, 10, 100)
  pb <- ggplot(bot, aes(U, n, colour = cat)) + geom_line(linewidth = 0.6) +
    facet_wrap(~ spn, nrow = 1) +
    scale_colour_manual(values = c("#9ecae1", "#6baed6", "#3182bd", "#08519c", "#08306b"),
                        name = "Length category:") +
    pct_U + scale_y_log10("Reaching the length per 100 recruits\n(log scale)", breaks = ticks,
                          labels = c("0.001", "0.01", "0.1", "1", "10", "100"),
                          limits = bracket_ticks(ticks)) +
    labs(title = sprintf("(b) By length category, at each species' main minimum length (%s)",
                         paste(sprintf("%s %d mm", species_name[fig_species], cmp_limit[fig_species]),
                               collapse = ", "))) +
    th_cmp()
  plot_grid(pa, pb, ncol = 1, rel_heights = c(1, 1.15))
}


# rFAMS YPR_MinLL, third figure: yield isopleths over minimum length and
# exploitation. regSim: the same for SPR, yield, memorable fish and the
# probability that SPR falls below 30% with recruitment variation.
iso_grids <- function(nsim_risk = 300) {
  lims <- lapply(setNames(fig_species, fig_species), function(k) {
    sp <- get_species_preset(k); g <- get_growth_preset(k, "moderate")
    c(lo = 10 * floor(0.7 * sp$capsize / 10), hi = 10 * floor(0.9 * g$linf / 10))
  })
  det <- do.call(rbind, lapply(fig_species, function(k)
    cbind(species = k, length_limit_grid(k, min_lengths = seq(lims[[k]]["lo"], lims[[k]]["hi"], 10),
                                         U_values = seq(0, 1, 0.02), DisMort = cmp_D[[k]]))))
  risk <- do.call(rbind, lapply(fig_species, function(k) {
    set.seed(2026)
    cbind(species = k, length_limit_grid(k, min_lengths = seq(lims[[k]]["lo"], lims[[k]]["hi"], 25),
                                         U_values = seq(0, 1, 0.05), DisMort = cmp_D[[k]],
                                         rec_cv = get_species_preset(k)$rec_cv, nsim = nsim_risk))
  }))
  list(det = det, risk = risk)
}
fig_c_isopleths <- function(grids) {
  studied <- data.frame(species = c("lmb_south", "walleye", "walleye", "white_crappie", "white_crappie"),
                        min_length = c(305, 457, 508, 254, 279))
  det <- grids$det; risk <- grids$risk
  det <- do.call(rbind, lapply(split(det, det$species), function(x) {
    x$YPRrel <- 100 * x$YPR / max(x$YPR); x$MPRrel <- 100 * x$MPR / max(x$MPR); x }))
  for (nm in c("det", "risk", "studied")) assign(nm, transform(get(nm), spn = cmp_spn(species)))
  maxes <- do.call(rbind, lapply(split(det, det$spn), function(x)
    data.frame(spn = x$spn[1], YPR = max(x$YPR), MPR = max(x$MPR))))
  eum <- do.call(rbind, lapply(split(det[det$U > 0, ], list(det$spn[det$U > 0], det$U[det$U > 0]), drop = TRUE),
                               function(x) x[which.max(x$YPR), ]))
  eum <- eum[order(eum$spn, eum$U), ]
  panel <- function(d, z, breaks, pal, title, extra = NULL, first = FALSE, last = FALSE,
                    lab = waiver()) {
    ggplot(d, aes(U, min_length)) +
      geom_contour_filled(aes(z = .data[[z]], fill = after_stat(level_mid)), breaks = breaks) +
      scale_fill_stepsn(colours = pal, breaks = breaks, limits = range(breaks), labels = lab,
                        name = title, guide = guide_coloursteps(title.position = "top", even.steps = TRUE)) +
      geom_hline(data = studied, aes(yintercept = min_length), linetype = "22", colour = "grey15",
                 linewidth = 0.35) +
      extra + facet_grid(spn ~ ., scales = "free_y") +
      scale_x_continuous(labels = c("0", "25", "50", "75", "100"), breaks = seq(0, 1, 0.25),
                         expand = c(0, 0)) +
      scale_y_continuous(expand = c(0, 0)) +
      labs(x = "Exploitation rate, U (%)", y = if (first) "Minimum length limit (mm)" else NULL) +
      theme_fig(base_size = 9) +
      theme(legend.position = "bottom", legend.key.height = unit(0.5, "lines"),
            legend.key.width = unit(2.6, "lines"), plot.margin = margin(4, 14, 4, 4),
            legend.text = element_text(size = 7), legend.title = element_text(size = 8),
            panel.grid = element_blank(), panel.spacing.y = unit(0.6, "lines"),
            strip.text.y = if (last) element_text(size = 8) else element_blank(),
            strip.background.y = if (last) element_rect(fill = "white", colour = "grey20") else element_blank())
  }
  seq_pal <- function(name, n) colorRampPalette(RColorBrewer::brewer.pal(9, name)[2:9])(n)
  b10 <- seq(0, 1, 0.1); b100 <- seq(0, 100, 10)
  p_spr <- panel(det, "SPR", b10, seq_pal("Blues", 10), "SPR",
                 list(geom_contour(aes(z = SPR), breaks = 0.3, colour = "black", linewidth = 0.8),
                      geom_contour(aes(z = SPR), breaks = 0.4, colour = "black", linewidth = 0.4,
                                   linetype = "42")), first = TRUE)
  p_ypr <- panel(det, "YPRrel", b100, seq_pal("Greens", 10), "YPR (% of species maximum)",
                 list(geom_path(data = eum, aes(U, min_length), colour = "black", linewidth = 0.6),
                      geom_label(data = maxes, aes(x = 0.03, y = Inf, label = sprintf("max %.3f kg", YPR)),
                                 hjust = 0, vjust = 1.2, size = 2.3, fill = "white", label.size = 0,
                                 label.padding = unit(0.1, "lines"), inherit.aes = FALSE)))
  p_mpr <- panel(det, "MPRrel", b100, seq_pal("Purples", 10), "MPR (% of species maximum)",
                 list(geom_label(data = maxes, aes(x = 0.03, y = Inf,
                                                   label = sprintf("max %.1f per 100 recruits", MPR)),
                                 hjust = 0, vjust = 1.2, size = 2.3, fill = "white", label.size = 0,
                                 label.padding = unit(0.1, "lines"), inherit.aes = FALSE)))
  rb <- c(0, 0.05, 0.25, 0.5, 0.75, 0.95, 1.0001)
  rlab <- function(b) ifelse(b > 1, "1", sprintf("%g", b))
  p_risk <- panel(risk, "P_SPR_below", rb,
                  c("#FFFFFF", "#D9D9D9", "#A6A6A6", "#737373", "#404040", "#000000"),
                  "Probability SPR < 30%", lab = rlab,
                  list(geom_contour(aes(z = P_SPR_below), breaks = 0.5, colour = "#D55E00",
                                    linewidth = 0.7)), last = TRUE)
  plot_grid(p_spr, p_ypr, p_mpr, p_risk, nrow = 1, align = "h", axis = "tb",
            rel_widths = c(1.08, 1, 1, 1.1))
}


# rFAMS "Estimate yield based on a slot limit" (YPR_SlotLL): yield under
# slot limits, and fish reaching a length of interest, against conditional
# natural mortality cm. regSim: the studied slot of each species beside its
# main minimum length and no limit, at U = 30%, against cm (regSim's adult M
# is -log(1 - cm)).
fig_c_slot <- function(U = 0.3, cm = seq(0.1, 0.7, by = 0.02)) {
  regs <- c("Studied slot", "Main minimum length", "No limit")
  d <- do.call(rbind, lapply(fig_species, function(k) {
    s <- cmp_slots[[k]]; g <- get_growth_preset(k, "moderate"); sp <- get_species_preset(k)
    lab <- sprintf("%s: %s slot %d-%d mm", species_name[[k]],
                   ifelse(s$type == "harvest", "harvest", "protected"), s$lo, s$hi)
    do.call(rbind, lapply(cm, function(c1) {
      mult <- -log(1 - c1) / g$nat_mort
      args <- list(cmp_inputs(k, Harvlim = s$lo, slot_type = s$type, slot_upper = s$hi, U = U,
                              M_multiplier = mult),
                   cmp_inputs(k, Harvlim = cmp_limit[[k]], U = U, M_multiplier = mult),
                   cmp_inputs(k, U = U, M_multiplier = mult))
      data.frame(species = k, panel = lab, cm = c1, reg = factor(regs, regs),
                 yield = vapply(args, function(a) 100 * sum(per_recruit_profile(a)$by_age$yield), 0),
                 reach = vapply(args, function(a) 100 * length_reach(a, sp$memorable_size)$n_reach, 0))
    }))
  }))
  d$panel <- factor(d$panel, unique(d$panel))
  base <- function(y) ggplot(d, aes(cm, .data[[y]], colour = reg, linetype = reg)) +
    geom_line(linewidth = 0.7) +
    scale_colour_manual(values = c("#1f78b4", "#e08214", "grey45"), name = NULL) +
    scale_linetype_manual(values = c(1, 2, 3), name = NULL) +
    scale_x_continuous("Conditional natural mortality, cm") +
    th_cmp() + theme(legend.text = element_text(margin = margin(r = 12)))
  pa <- base("yield") + facet_wrap(~ panel, scales = "free_y", nrow = 1) +
    scale_y_continuous("Yield (kg per 100 recruits)", limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(title = sprintf("(a) Yield at U = %d%%", round(100 * U))) +
    theme(legend.position = "none")
  ticks <- c(0.001, 0.01, 0.1, 1, 10, 100)
  pb <- base("reach") + facet_wrap(~ panel, nrow = 1) +
    scale_y_log10("Reaching memorable length\nper 100 recruits (log scale)", breaks = ticks,
                  labels = c("0.001", "0.01", "0.1", "1", "10", "100"), limits = bracket_ticks(ticks)) +
    labs(title = sprintf("(b) Fish reaching memorable length at U = %d%%", round(100 * U)),
         caption = sprintf("Main minimum lengths: %s. Moderate growth, deterministic.",
                           paste(sprintf("%s %d mm", species_name[fig_species], cmp_limit[fig_species]),
                                 collapse = ", "))) +
    theme(plot.caption = element_text(hjust = 0, size = 7.5))
  plot_grid(pa, pb, ncol = 1, rel_heights = c(0.85, 1))
}


# rFAMS "Simulate a population using the dynamic pool model" (dpmBHricker,
# dpmBHvector): yield, number harvested and biomass by age. regSim: per
# recruit numbers, biomass, harvest and yield by age at U = 30%, with no
# limit and the main minimum length, from regSim::per_recruit_profile().
fig_c_by_age <- function(U = 0.3) {
  d <- do.call(rbind, lapply(fig_species, function(k)
    do.call(rbind, lapply(c(0, cmp_limit[[k]]), function(L) {
      p <- per_recruit_profile(cmp_inputs(k, Harvlim = L, U = U))$by_age
      data.frame(species = k, reg = limit_label(L), main = L > 0, p)
    }))))
  d$spn <- cmp_spn(d$species)
  out <- c(N = "Fish", biomass = "Biomass (kg)", harvest = "Fish harvested", yield = "Yield (kg)")
  long <- do.call(rbind, lapply(names(out), function(m)
    data.frame(d[c("spn", "species", "age", "main")], metric = factor(out[[m]], out), value = 100 * d[[m]])))
  long$reg <- factor(ifelse(long$main, "Main minimum length", "No limit"),
                     c("No limit", "Main minimum length"))
  rows <- lapply(fig_species, function(k) {
    x <- long[long$species == k, ]
    ggplot(x, aes(age, value, fill = reg)) +
      geom_col(position = position_dodge(width = 0.85), width = 0.8) +
      facet_wrap(~ metric, nrow = 1, scales = "free_y") +
      scale_fill_manual(values = c("grey65", "#2166ac"), name = NULL,
                        labels = c("No limit", sprintf("%d mm minimum length", cmp_limit[[k]]))) +
      scale_x_continuous(if (k == fig_species[3]) "Age (years)" else NULL,
                         breaks = function(l) seq(1, floor(l[2]), by = 2)) +
      scale_y_continuous(paste0(species_name[[k]], "\nper 100 recruits"),
                         expand = expansion(mult = c(0, 0.05))) +
      th_cmp() + theme(legend.position = "right", legend.key.width = unit(0.8, "lines"),
                       strip.text = if (k == fig_species[1]) element_text() else element_blank(),
                       strip.background = if (k == fig_species[1]) element_rect(fill = "white", colour = "grey20") else element_blank())
  })
  plot_grid(plotlist = c(rows, list(ggdraw() + draw_label(
    sprintf("U = %d%%. Fish and biomass at the start of each year of age; harvest and yield in that year.", round(100 * U)),
    x = 0.01, hjust = 0, size = 8))), ncol = 1, align = "v", axis = "lr", rel_heights = c(1.1, 1, 1.1, 0.12))
}


# rFAMS dynamic pool model, year-by-year figures (dpmBHricker, dpmBHvector):
# yield, PSD and spawning by year under a recruitment vector or a Ricker
# stock-recruitment curve. regSim: Walleye at its main minimum length and
# U = 30%, 500 replicates, under three recruitment patterns: independent
# lognormal deviations (the preset CV), autocorrelated deviations (rec_rho
# 0.6), and a strong year class every fifth year from rFAMS::genRecruits()
# (through regSim::make_rec_pattern()) with the same deviations.
recruitment_runs <- function(k = "walleye", U = 0.3, nsim = 500, rho = 0.6, n_str = 5, size_str = 3) {
  a <- cmp_inputs(k, Harvlim = cmp_limit[[k]], U = U, rec_cv = get_species_preset(k)$rec_cv,
                  nsim = nsim)
  a$collect_full_output <- TRUE
  n_fished <- a$Ymax - min(a$Ymax, a$Amax + 20)
  pat <- make_rec_pattern(n_fished, "StrYC_Nth", nR = 100, nStr = n_str, sizeStr = size_str)
  runs <- list("Independent" = list(),
               "Autocorrelated (rho 0.6)" = list(rec_rho = rho),
               "Strong year class every 5th year" = list(rec_pattern = pat))
  lapply(runs, function(extra) {
    set.seed(31)
    o <- do.call(run_population_simulation, c(a, extra))
    list(bands = ts_bands(o, c("Recruit", "YPR", "SPR", "PSD", "BB0")), burnin = o$burnin_years)
  })
}
fig_c_recruitment <- function(runs, last_years = 60) {
  lab <- c(Recruit = "Recruits (thousands)", YPR = "YPR (kg)", SPR = "SPR", PSD = "PSD", BB0 = "B/B0")
  ts <- do.call(rbind, lapply(names(runs), function(nm) {
    b <- runs[[nm]]$bands
    b <- b[b$Year > max(b$Year) - last_years, ]
    k <- b$name == "Recruit"
    b[k, c("mean", "lo", "hi", "one")] <- b[k, c("mean", "lo", "hi", "one")] / 1000
    b$one[!k] <- NA
    data.frame(pattern = nm, year = b$Year - runs[[nm]]$burnin, metric = lab[b$name], b[c("mean", "lo", "hi", "one")])
  }))
  ts$pattern <- factor(ts$pattern, names(runs))
  ts$metric <- factor(ts$metric, lab)
  ggplot(ts, aes(year, mean)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#9ecae1", alpha = 0.6) +
    geom_line(aes(y = one), colour = "grey40", linewidth = 0.3, na.rm = TRUE) +
    geom_line(colour = "#08519c", linewidth = 0.6) +
    facet_grid(metric ~ pattern, scales = "free_y", switch = "y") +
    scale_x_continuous("Fished year") + scale_y_continuous(NULL, limits = c(0, NA)) +
    labs(caption = paste("Walleye, 457 mm minimum length, U = 30%, 500 replicates. Blue line: mean;",
                         "band: middle 95% of replicates; grey line (recruits): one replicate.")) +
    th_cmp() + theme(strip.placement = "outside", plot.caption = element_text(hjust = 0, size = 7.5))
}


# rFAMS "Quick Introduction to ggplot2 for rFAMS" (ggplot_for_rFAMS): number
# harvested and number dying naturally against cf for several cm, faceted by
# minimum length. regSim: fish harvested (HPR) and released fish that die
# (DPR) per 100 recruits against U, for natural mortality 0.75, 1 and 1.25
# times the preset, for each studied regulation.
fig_c_catch <- function() {
  regs <- list(
    white_crappie = list("No limit" = list(), "Min. 254 mm" = list(Harvlim = 254),
                         "Min. 279 mm" = list(Harvlim = 279),
                         "Slot 254-356 mm" = list(Harvlim = 254, slot_type = "harvest", slot_upper = 356),
                         "Max. 305 mm" = list(max_size = 305)),
    walleye = list("No limit" = list(), "Min. 457 mm" = list(Harvlim = 457),
                   "Min. 508 mm" = list(Harvlim = 508),
                   "Slot 356-457 mm" = list(Harvlim = 356, slot_type = "harvest", slot_upper = 457),
                   "Slot 406-559 mm" = list(Harvlim = 406, slot_type = "harvest", slot_upper = 559)),
    lmb_south = list("No limit" = list(), "Min. 305 mm" = list(Harvlim = 305),
                     "Min. 305 mm, D 0.30" = list(Harvlim = 305, DisMort = 0.30),
                     "Protected 305-508 mm" = list(Harvlim = 305, slot_type = "protective", slot_upper = 508),
                     "Protected 305-508 mm, D 0.30" = list(Harvlim = 305, slot_type = "protective",
                                                           slot_upper = 508, DisMort = 0.30)))
  Us <- seq(0, 1, 0.04)
  d <- do.call(rbind, lapply(fig_species, function(k) do.call(rbind, lapply(names(regs[[k]]), function(r)
    do.call(rbind, lapply(c(0.75, 1, 1.25), function(m) {
      args <- c(list(k, M_multiplier = m), regs[[k]][[r]])
      if (is.null(args$DisMort)) args$DisMort <- cmp_D[[k]]
      s <- sweep_U(do.call(preset_inputs, args), Us)
      rbind(data.frame(species = k, reg = r, Mm = m, U = s$U, what = "Harvested", n = s$HPR),
            data.frame(species = k, reg = r, Mm = m, U = s$U, what = "Dead discards", n = s$DPR))
    }))))))
  d$spn <- cmp_spn(d$species)
  d$Mm <- factor(paste0("M x ", d$Mm), paste0("M x ", c(0.75, 1, 1.25)))
  d$what <- factor(d$what, c("Harvested", "Dead discards"))
  d$col <- ave(seq_along(d$reg), d$species, FUN = function(i) match(d$reg[i], unique(d$reg[i])))
  plots <- lapply(fig_species, function(k) {
    x <- d[d$species == k, ]; x$reg <- factor(x$reg, names(regs[[k]]))
    ggplot(x, aes(U, n, colour = Mm, linetype = what)) + geom_line(linewidth = 0.55) +
      facet_wrap(~ reg, nrow = 1) +
      scale_colour_manual(values = c("#fdae6b", "#e6550d", "#7f2704"), name = NULL) +
      scale_linetype_manual(values = c(1, 2), name = NULL) +
      pct_U + scale_y_continuous(paste0(species_name[[k]], "\nper 100 recruits"), limits = c(0, NA),
                                 expand = expansion(mult = c(0, 0.05))) +
      th_cmp() + theme(legend.position = if (k == fig_species[3]) "bottom" else "none")
  })
  plot_grid(plotlist = plots, ncol = 1, rel_heights = c(1, 1, 1.2))
}


# rFAMS "Comparing FAMS and Ricker YPR Equations" (YPR_FAMSvRICKER): percent
# difference between two yield equations. regSim: yield per recruit from
# regSim set up as close to rFAMS's assumptions as it can be (constant M,
# knife-edge capture and harvest at the minimum length, growth CV 0.01, no
# dome) against rFAMS::yprBH_MinLL() at the same instantaneous fishing and
# natural mortality, per age-1 recruit. See scripts/benchmark_rfams.R.
fig_c_benchmark <- function(bench) {
  bench$spn <- cmp_spn(bench$species)
  bench$lim <- paste(bench$minLL, "mm")
  bench$rank <- factor(ave(bench$minLL, bench$species, FUN = function(x) match(x, sort(unique(x)))))
  pa <- ggplot(bench, aes(U, colour = spn)) +
    geom_line(aes(y = ypr_rfams, linetype = "rFAMS yprBH_MinLL (type 2)"), linewidth = 0.6) +
    geom_line(aes(y = ypr_regsim, linetype = "regSim (type 1)"), linewidth = 0.6) +
    facet_wrap(~ spn + lim, scales = "free_y", nrow = 1,
               labeller = function(l) list(paste0(l$spn, ", ", l$lim))) +
    scale_colour_manual(values = sp_colors, guide = "none") +
    scale_linetype_manual(values = c(2, 1), name = NULL) +
    pct_U + scale_y_continuous("Yield per age-1 recruit (kg)", limits = c(0, NA)) +
    labs(title = "(a) Yield per recruit") + th_cmp()
  ends <- bench[bench$U == max(bench$U), ]
  pb <- ggplot(bench, aes(U, pct_diff, colour = spn, linetype = rank)) +
    geom_hline(yintercept = 0, colour = "grey50") + geom_line(linewidth = 0.6) +
    ggrepel::geom_text_repel(data = ends, aes(label = lim), direction = "y", hjust = 0, nudge_x = 0.03,
                             xlim = c(0.97, NA), size = 2.4, min.segment.length = Inf,
                             show.legend = FALSE) +
    facet_wrap(~ spn, nrow = 1) +
    scale_colour_manual(values = sp_colors, guide = "none") +
    scale_linetype_manual(values = c(1, 2), guide = "none") +
    pct_U + scale_y_continuous("regSim minus rFAMS (% of rFAMS)", breaks = seq(-20, 40, 5)) +
    coord_cartesian(clip = "off") +
    labs(title = "(b) Difference") + th_cmp() + theme(plot.margin = margin(5, 30, 5, 5),
                                                      panel.spacing = unit(2.2, "lines"))
  plot_grid(pa, pb, ncol = 1, rel_heights = c(1, 1))
}


# Added option: a regulation change part way through a run. Each species
# fished at U = 40% with no limit, then its main minimum length from fished
# year 30, 500 replicates with the preset recruitment CV. The vertical line
# marks the change; numbers give the years until the same run without
# recruitment variation stays within 5% of its new level
# (regSim::transition_years()); the mean of the stochastic runs wobbles too
# much for that.
regulation_change_runs <- function(U = 0.4, change = 30, nsim = 500) {
  lapply(setNames(fig_species, fig_species), function(k) {
    a <- cmp_inputs(k, Harvlim = 0, U = U, rec_cv = get_species_preset(k)$rec_cv, nsim = nsim)
    a2 <- cmp_inputs(k, Harvlim = cmp_limit[[k]], U = U)
    reg2 <- list(change_year = change, regulation2 = list(Vulharv_bins = a2$Vulharv_bins))
    set.seed(41)
    o <- do.call(run_population_simulation, c(a, reg2))
    # The same without recruitment variation, for the years to the new level
    det <- do.call(run_population_simulation, c(modifyList(a, list(rec_cv = 0, nsim = 1)), reg2))
    list(bands = ts_bands(o, c("YPR", "SPR", "MPR", "BB0")),
         det = ts_bands(det, c("YPR", "SPR", "MPR", "BB0")), burnin = o$burnin_years, change = change)
  })
}
fig_c_regulation_change <- function(runs) {
  out <- c(YPR = "YPR (kg)", SPR = "SPR", MPR = "Memorable fish\nper 100 recruits", BB0 = "B/B0")
  d <- do.call(rbind, lapply(names(runs), function(k) {
    r <- runs[[k]]; b <- r$bands
    b$year <- b$Year - r$burnin - r$change      # 0 = first year of the new limit
    b <- b[b$year >= -10, ]
    data.frame(species = k, year = b$year, metric = out[b$name], b[c("mean", "lo", "hi")])
  }))
  d$spn <- cmp_spn(d$species); d$metric <- factor(d$metric, out)
  ty <- do.call(rbind, lapply(names(runs), function(k) {
    r <- runs[[k]]; from <- r$burnin + r$change
    do.call(rbind, lapply(names(out), function(m) {
      x <- r$det$mean[r$det$name == m]
      data.frame(spn = cmp_spn(k), metric = factor(out[[m]], out), n = transition_years(x, from = from))
    }))
  }))
  ty$label <- ifelse(is.na(ty$n), "not settled", paste(ty$n, "yr"))
  rows <- lapply(fig_species, function(k) {
    x <- d[d$species == k, ]; tk <- ty[ty$spn == species_name[[k]], ]
    ggplot(x, aes(year, mean)) +
      geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#c7e9c0", alpha = 0.8) +
      geom_vline(xintercept = -0.5, linetype = 2, colour = "grey40") +
      geom_line(colour = "#238b45", linewidth = 0.6) +
      geom_text(data = tk, aes(x = Inf, y = Inf, label = label), hjust = 1.1, vjust = 1.4, size = 2.4) +
      facet_wrap(~ metric, nrow = 1, scales = "free_y") +
      scale_x_continuous(if (k == fig_species[3]) "Years since the minimum length took effect" else NULL) +
      scale_y_continuous(sprintf("%s\n(%d mm from year 0)", species_name[[k]], cmp_limit[[k]]),
                         limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
      th_cmp() +
      theme(strip.text = if (k == fig_species[1]) element_text() else element_blank(),
            strip.background = if (k == fig_species[1]) element_rect(fill = "white", colour = "grey20") else element_blank())
  })
  cap <- paste("U = 40% throughout, with no limit until year 0. Line: mean of 500 replicates; band: middle 95%.",
               "Numbers: years until the same run without recruitment variation stays within 5% of its new level.")
  plot_grid(plotlist = c(rows, list(ggdraw() + draw_label(cap, x = 0.01, hjust = 0, size = 7.5))),
            ncol = 1, align = "v", axis = "lr", rel_heights = c(1.1, 1, 1.1, 0.1))
}


# Added option: Ricker stock-recruitment beside Beverton-Holt. (a) Recruits
# against eggs, both relative to unfished, at steepness 0.5, 0.7 and 0.9.
# (b) Walleye at its main minimum length, deterministic, with density-
# dependent recruitment at steepness 0.7: SPR and yield per recruit against U.
fig_c_sr <- function(k = "walleye") {
  E <- seq(0, 2, by = 0.01)
  sr <- do.call(rbind, lapply(c(0.5, 0.7, 0.9), function(h) rbind(
    data.frame(h = h, model = "Beverton-Holt", E = E, R = 4 * h * E / ((1 - h) + (5 * h - 1) * E)),
    data.frame(h = h, model = "Ricker", E = E, R = E * exp(log(5 * h) / 0.8 * (1 - E))))))
  sr$h <- factor(paste("h =", sr$h))
  pa <- ggplot(sr, aes(E, R, colour = h, linetype = model)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey80") +
    geom_vline(xintercept = c(0.2, 1), colour = "grey85") +
    geom_line(linewidth = 0.7) +
    scale_colour_manual(values = c("#c6dbef", "#6baed6", "#08519c"), name = NULL) +
    scale_linetype_manual(values = c(1, 2), name = NULL) +
    scale_x_continuous("Eggs relative to unfished") +
    scale_y_continuous("Recruits relative to unfished", limits = c(0, NA)) +
    labs(title = "(a) Stock-recruitment curves") + th_cmp() +
    theme(legend.box = "vertical", legend.spacing.y = unit(0, "lines"))
  base <- cmp_inputs(k, Harvlim = cmp_limit[[k]])
  runs <- list("No density dependence" = list(),
               "Beverton-Holt, h 0.7" = list(enable_ddr = TRUE, steepness = 0.7),
               "Ricker, h 0.7" = list(enable_ddr = TRUE, steepness = 0.7, sr_model = "ricker"))
  d <- do.call(rbind, lapply(names(runs), function(nm) {
    s <- sweep_U(c(base[setdiff(names(base), names(runs[[nm]]))], runs[[nm]]))
    rbind(data.frame(model = nm, U = s$U, metric = "SPR", value = s$SPR),
          data.frame(model = nm, U = s$U, metric = "YPR (kg per unfished recruit)", value = s$YPR),
          data.frame(model = nm, U = s$U, metric = "Recruits relative to unfished", value = s$Recruit / s$Ro))
  }))
  d$model <- factor(d$model, names(runs))
  d$metric <- factor(d$metric, c("SPR", "YPR (kg per unfished recruit)", "Recruits relative to unfished"))
  pb <- ggplot(d, aes(U, value, colour = model, linetype = model)) + geom_line(linewidth = 0.7) +
    facet_wrap(~ metric, scales = "free_y", nrow = 1) +
    scale_colour_manual(values = c("grey45", "#08519c", "#d94801"), name = NULL) +
    scale_linetype_manual(values = c(3, 1, 2), name = NULL) +
    pct_U + scale_y_continuous(NULL, limits = c(0, NA)) +
    labs(title = sprintf("(b) %s, %d mm minimum length, deterministic", species_name[[k]], cmp_limit[[k]])) +
    th_cmp()
  plot_grid(pa, pb, nrow = 1, rel_widths = c(0.8, 2))
}


# Voluntary release runs across U at the species' minimum length: one row of
# panels per case (a named list of extra arguments), one line per share
# released. Released fish die at the discard mortality rate.
release_figure <- function(k, shares, cases, legend_title, caption) {
  d <- do.call(rbind, lapply(names(cases), function(nm) do.call(rbind, lapply(shares, function(r) {
    s <- sweep_U(do.call(cmp_inputs, c(list(k, Harvlim = cmp_limit[[k]], release_legal = r), cases[[nm]])))
    data.frame(D = nm, share = r, U = s$U, YPR = s$YPR, SPR = s$SPR,
               MPR = s$MPR, DPR = s$DPR, HPR = s$HPR)
  }))))
  d$D <- factor(d$D, names(cases))
  out <- c(YPR = "YPR (kg)", HPR = "Harvested per 100 recruits", DPR = "Dead discards per 100 recruits",
           SPR = "SPR", MPR = "Memorable fish per 100 recruits")
  long <- do.call(rbind, lapply(names(out), function(m)
    data.frame(d[c("D", "share", "U")], metric = factor(out[[m]], out), value = d[[m]])))
  long$share <- factor(paste0(100 * long$share, "%"), paste0(100 * shares, "%"))
  build <- function(x)
    ggplot(x, aes(U, value, colour = share)) + geom_line(linewidth = 0.6) +
    scale_colour_manual(values = colorRampPalette(c("#fdd0a2", "#7f2704"))(length(shares)),
                        name = legend_title, drop = FALSE) +
    pct_U + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    th_cmp()
  column_panels(long, "D", build, "Exploitation rate, U (%)", caption)
}

# Added option: voluntary release of legal fish. Largemouth Bass at the 305 mm
# minimum length, discard mortality 0.05 and 0.30.
fig_c_release <- function(k = "lmb_south", shares = c(0, 0.25, 0.5, 0.75, 0.9)) {
  cases <- lapply(c(0.05, 0.30), function(D) list(DisMort = D))
  names(cases) <- sprintf("Discard mortality %.2f", c(0.05, 0.30))
  release_figure(k, shares, cases, "Legal fish released:",
                 sprintf("%s, %d mm minimum length, moderate growth, deterministic. Released legal fish die at the discard mortality rate.",
                         species_name[[k]], cmp_limit[[k]]))
}

# Added option: release of big fish only. Many anglers keep legal fish but
# release the big ones. Rows: release of any legal fish against release of
# memorable-size fish and larger only (release_length), at the species'
# discard mortality.
fig_c_release_big <- function(k = "lmb_south", shares = c(0, 0.25, 0.5, 0.75, 0.9)) {
  mem <- get_species_preset(k)$memorable_size
  cases <- list(list(), list(release_length = mem))
  names(cases) <- c("Any legal fish", sprintf("Memorable size\n(%g mm) and larger", mem))
  release_figure(k, shares, cases, "Share released:",
                 sprintf("%s, %d mm minimum length, moderate growth, discard mortality %.2f, deterministic. Released fish die at the discard mortality rate.",
                         species_name[[k]], cmp_limit[[k]], cmp_D[[k]]))
}
