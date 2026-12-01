# scripts/lopt_regulation_test.R
#
# Which does more for PSD-M and yield: protecting fish up to optimum length
# (L_opt), or protecting the stretch from L_opt to memorable length?
#
# Follow-up to scripts/lopt_gap_test.R. L_opt = Linf * 3 / (3 + M/K) (Froese
# 2004, citing Beverton 1992) from the moderate growth preset, rounded to the
# nearest mm: Largemouth Bass 386 mm, Walleye 455 mm, White Crappie 265 mm.
# Each species gets four regulations, all regSim regulation types:
#   No regulation
#   Standard minimum: the case-study minimum (Largemouth Bass 305 mm,
#     Walleye 356 mm, White Crappie 254 mm)
#   Minimum at L_opt: protects every fish below L_opt
#   Protective slot from L_opt to memorable length: harvest below L_opt and
#     above memorable length
#
# Settings follow the case-study scripts: moderate growth, growth CV 0.15,
# capture spread 0.10, dome-shaped capture where the species preset turns it on
# (Walleye and White Crappie, as in the main results), and discard mortality
# 0.05 (Largemouth Bass, low D), 0.10 (Walleye), and 0.09 (White Crappie).
# Exploitation runs from U = 0.10 to 0.70 for every species so the curves can
# be compared. This is an exploratory test, so it uses 2,000 replicates per
# combination (the manuscript runs use 10,000).
#
# regSim's PSD-M gives fish partial memorable credit on a logistic curve
# (scale 10% of memorable length), so fish just below memorable length count
# in part. Each combination is run a second time with the same recruitment
# draws to count fish at or above memorable length per 1,000 recruits.
#
# Run from the repo root.
#
# Outputs:
#   lopt_regulation_test.csv              mean and 2.5%/97.5% quantiles by
#                                         species, regulation, and U
#   figures/lopt_regulation_windows.png   harvest windows for each regulation
#   figures/lopt_regulation_test.png      PSD-M, memorable fish per 1,000
#                                         recruits, YPR, and SPR against U

library(regSim)
library(future.apply)
library(progressr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)

options(width = 140)

if (parallelly::supportsMulticore()) {
  plan(multicore,    workers = parallelly::availableCores())
} else {
  plan(multisession, workers = parallelly::availableCores())
}
handlers(handler_progress(
  format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || ETA: :eta]",
  clear  = FALSE,
  width  = 100
))

# ── Simulation settings ──────────────────────────────────────────────────────
Ro         <- 10000L
nsim       <- 2000L
growth_cv  <- 0.15
cap_spread <- 0.10
U_grid     <- seq(0.10, 0.70, by = 0.10)
set.seed(2026)

species_setup <- data.frame(
  key     = c("lmb_south", "walleye", "white_crappie"),
  species = c("Largemouth Bass", "Walleye", "White Crappie"),
  std_min = c(305, 356, 254),
  DisMort = c(0.05, 0.10, 0.09),
  stringsAsFactors = FALSE
)

reg_levels <- c("No regulation", "Standard minimum", "Minimum at Lopt",
                "Protective slot, Lopt to memorable")

# ── Inputs that depend only on species (moderate growth) ─────────────────────
inputs <- lapply(setNames(species_setup$key, species_setup$key), function(key) {
  sp   <- get_species_preset(key)
  g    <- get_growth_preset(key, "moderate")
  bins <- make_length_bins(Linf = g$linf)
  gmat <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0,
                             bin_midpoints = bins$bin_midpoints,
                             length_bins   = bins$length_bins,
                             growth_cv     = growth_cv, Amax = sp$amax)
  list(sp = sp, g = g, bins = bins, gmat = gmat,
       lopt = round(g$linf * 3 / (3 + g$nat_mort / g$vbk)))
})

# ── Regulations ──────────────────────────────────────────────────────────────
regs <- do.call(rbind, lapply(seq_len(nrow(species_setup)), function(i) {
  s <- species_setup[i, ]
  x <- inputs[[s$key]]
  data.frame(key = s$key, species = s$species, regulation = reg_levels,
             Harvlim     = c(0, s$std_min, x$lopt, x$lopt),
             enable_slot = c(FALSE, FALSE, FALSE, TRUE),
             slot_upper  = c(NA, NA, NA, x$sp$memorable_size),
             DisMort     = s$DisMort, stringsAsFactors = FALSE)
}))

cat("Regulations (moderate growth)\n")
print(transmute(regs, species, regulation, Harvlim, slot_upper), row.names = FALSE)

vuln <- lapply(seq_len(nrow(regs)), function(i) {
  r <- regs[i, ]
  x <- inputs[[r$key]]
  make_vulnerability_curves(
    bin_midpoints  = x$bins$bin_midpoints,
    Capsize        = x$sp$capsize,
    cap_spread     = cap_spread,
    dome_start     = if (isTRUE(x$sp$dome_on)) x$sp$dome_start else NULL,
    dome_half      = if (isTRUE(x$sp$dome_on)) x$sp$dome_half  else NULL,
    Harvlim        = r$Harvlim,
    mat_size       = x$sp$mat_size,
    memorable_size = x$sp$memorable_size,
    stock_size     = x$sp$stock_size,
    wl_a           = x$sp$wl_a,
    wl_b           = x$sp$wl_b,
    nat_mort       = x$g$nat_mort,
    fec_exp        = x$sp$fec_exp,
    enable_slot    = r$enable_slot,
    slot_type      = "protective",
    slot_upper     = if (r$enable_slot) r$slot_upper else NULL
  )
})
names(vuln) <- paste(regs$key, regs$regulation)

combos <- merge(regs, data.frame(U = U_grid), by = NULL)
# One seed per combination, so both passes below use the same recruitment draws
combos$seed <- sample.int(.Machine$integer.max, nrow(combos))
cat("\nL_opt regulation test:", nrow(combos), "combinations x", nsim, "replicates\n")

# ── Simulations ──────────────────────────────────────────────────────────────
summ <- function(v) c(mean = mean(v), q025 = unname(quantile(v, 0.025)),
                      q975 = unname(quantile(v, 0.975)))

results <- with_progress({
  prog <- progressr::progressor(steps = nrow(combos))
  future_lapply(seq_len(nrow(combos)), function(i) {
    cmb <- combos[i, ]
    x   <- inputs[[cmb$key]]
    vc  <- vuln[[paste(cmb$key, cmb$regulation)]]
    sim <- function(trophyvul, stockvul) run_population_simulation(
      bin_midpoints       = x$bins$bin_midpoints,
      length_bins         = x$bins$length_bins,
      Growth_matrix       = x$gmat$Growth_matrix,
      recruit_dist        = x$gmat$recruit_dist,
      Vulcap_bins         = vc$Vulcap_bins,
      Vulharv_bins        = vc$Vulharv_bins,
      trophyvul_bins      = trophyvul,
      stockvul_bins       = stockvul,
      Fec_bins            = vc$Fec_bins,
      Wt_bins             = vc$Wt_bins,
      S_bins              = vc$S_bins,
      Amax                = x$sp$amax,
      Ymax                = x$sp$ymax,
      Ro                  = Ro,
      rec_cv              = x$sp$rec_cv,
      U                   = cmb$U,
      DisMort             = cmb$DisMort,
      nsim                = nsim,
      collect_full_output = FALSE
    )$sim_df

    # Second pass with the same recruitment draws counts memorable fish: a 0/1
    # curve at memorable length, and a stock curve of zeros so the PSD-M
    # denominator is max(1, 0) = 1 and PSDM becomes the mean annual number of
    # fish at or above memorable length.
    set.seed(cmb$seed)
    d     <- sim(vc$trophyvul_bins, vc$stockvul_bins)
    set.seed(cmb$seed)
    n_mem <- sim(as.numeric(x$bins$bin_midpoints >= x$sp$memorable_size),
                 rep(0, length(x$bins$bin_midpoints)))
    if (!isTRUE(all.equal(d$YPR, n_mem$YPR)))
      warning("Memorable-count pass did not reuse the same recruitment draws")
    prog()
    s <- c(SPR = summ(d$SPR), YPR = summ(d$YPR), PSDM = summ(d$PSDM),
           Memorable = summ(1000 * n_mem$PSDM / n_mem$Recruit))
    data.frame(species = cmb$species, regulation = cmb$regulation, U = cmb$U,
               t(setNames(s, sub("\\.", "_", names(s)))))
  }, future.seed = TRUE)
})

res <- bind_rows(results) |>
  mutate(species    = factor(species, species_setup$species),
         regulation = factor(regulation, reg_levels)) |>
  arrange(species, regulation, U)

res |>
  mutate(across(where(is.numeric), \(x) round(x, 5))) |>
  write.csv("lopt_regulation_test.csv", row.names = FALSE)

for (m in c("PSDM", "Memorable", "YPR", "SPR")) {
  pct <- m %in% c("PSDM", "SPR")
  cat("\nMean", m, switch(m, YPR = "(kg)", Memorable = "(fish per 1,000 recruits)", "(%)"),
      "by U\n")
  res |>
    transmute(species, U, regulation,
              value = round(.data[[paste0(m, "_mean")]] * if (pct) 100 else 1,
                            if (m == "YPR") 4 else 2)) |>
    pivot_wider(names_from = regulation, values_from = value) |>
    as.data.frame() |>
    print(row.names = FALSE)
}

# ── Figure: harvest windows ──────────────────────────────────────────────────
reg_colors <- c("No regulation" = "grey45", "Standard minimum" = "#0072B2",
                "Minimum at Lopt" = "#D55E00",
                "Protective slot, Lopt to memorable" = "#009E73")
reg_lines  <- c("No regulation" = "22", "Standard minimum" = "solid",
                "Minimum at Lopt" = "solid",
                "Protective slot, Lopt to memorable" = "solid")

lengths_df <- do.call(rbind, lapply(species_setup$key, function(key) {
  x <- inputs[[key]]
  data.frame(species = species_setup$species[species_setup$key == key],
             marker  = c("Maturity", "Lopt", "Memorable"),
             x       = c(x$sp$mat_size, x$lopt, x$sp$memorable_size),
             xmin    = 0.5 * x$sp$mat_size, xmax = 1.05 * x$g$linf)
})) |>
  mutate(species = factor(species, species_setup$species),
         label   = paste0(marker, "\n", x, " mm"))

windows <- do.call(rbind, lapply(seq_len(nrow(regs)), function(i) {
  r <- regs[i, ]
  open <- if (r$enable_slot) rbind(c(0, r$Harvlim), c(r$slot_upper, Inf)) else
    rbind(c(r$Harvlim, Inf))
  data.frame(species = r$species, regulation = r$regulation,
             lo = open[, 1], hi = open[, 2])
})) |>
  left_join(distinct(lengths_df, species, xmin, xmax) |>
              mutate(species = as.character(species)), by = "species") |>
  mutate(lo = pmax(lo, xmin), hi = pmin(hi, xmax),
         species    = factor(species, species_setup$species),
         regulation = factor(regulation, rev(reg_levels)))

p_windows <- ggplot(windows) +
  geom_vline(data = lengths_df, aes(xintercept = x), linewidth = 0.4,
             linetype = "dashed", color = "grey40") +
  geom_label(data = lengths_df, aes(x = x, y = Inf, label = label),
             vjust = 1.1, size = 2.8, color = "grey25", fill = "white",
             label.size = 0, lineheight = 0.9) +
  geom_segment(aes(x = lo, xend = hi, y = regulation, yend = regulation,
                   color = regulation), linewidth = 4) +
  scale_color_manual(values = reg_colors, guide = "none") +
  scale_y_discrete(expand = expansion(add = c(0.6, 2.2))) +
  facet_wrap(~ species, ncol = 1, scales = "free_x") +
  labs(x = "Total length (mm)", y = NULL,
       subtitle = "Bars: lengths open to harvest (moderate growth)") +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0),
        panel.grid.minor = element_blank(),
        plot.title.position = "plot")

# ── Figure: PSD-M, YPR, and SPR against U ────────────────────────────────────
metric_rows <- list(
  PSDM      = list(label = "PSD-M (regSim)", scale = 100),
  Memorable = list(label = "Memorable fish per\n1,000 recruits", scale = 1),
  YPR       = list(label = "YPR (kg)", scale = 1),
  SPR       = list(label = "SPR", scale = 100)
)

row_plot <- function(m, first, last) {
  info <- metric_rows[[m]]
  df <- res |>
    transmute(species, regulation, U,
              mean = .data[[paste0(m, "_mean")]],
              lo   = .data[[paste0(m, "_q025")]],
              hi   = .data[[paste0(m, "_q975")]])
  p <- ggplot(df, aes(x = U, color = regulation, fill = regulation,
                      linetype = regulation)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.08, color = NA) +
    geom_line(aes(y = mean), linewidth = 0.8) +
    geom_point(aes(y = mean), size = 1.5) +
    facet_wrap(~ species, nrow = 1, scales = "free_y") +
    scale_color_manual(values = reg_colors, name = NULL, drop = FALSE) +
    scale_fill_manual(values = reg_colors, name = NULL, drop = FALSE) +
    scale_linetype_manual(values = reg_lines, name = NULL, drop = FALSE) +
    scale_x_continuous(labels = scales::percent_format(),
                       breaks = seq(0.1, 0.7, by = 0.2)) +
    scale_y_continuous(labels = if (info$scale == 100) scales::percent_format() else waiver(),
                       limits = c(0, NA)) +
    labs(x = if (last) "Exploitation rate (U)" else NULL, y = info$label) +
    theme_bw(base_size = 12) +
    theme(strip.background = element_blank(),
          strip.text = if (first) element_text(face = "bold", hjust = 0) else element_blank(),
          panel.grid.minor = element_blank(),
          legend.position = if (first) "top" else "none")
  if (first) p <- p + guides(color = guide_legend(nrow = 2), fill = guide_legend(nrow = 2),
                             linetype = guide_legend(nrow = 2))
  p
}

p_results <- plot_grid(row_plot("PSDM", TRUE, FALSE), row_plot("Memorable", FALSE, FALSE),
                       row_plot("YPR", FALSE, FALSE),
                       row_plot("SPR", FALSE, TRUE) +
                         labs(caption = paste(
                           "PSD-M (regSim) gives fish partial memorable credit on a logistic curve",
                           "(scale 10% of memorable length).\nMemorable fish counts only fish at or",
                           "above memorable length. Lines are means; bands are 2.5% and 97.5% quantiles.")) +
                         theme(plot.caption = element_text(hjust = 0, size = 9)),
                       ncol = 1, rel_heights = c(1.35, 1, 1, 1.3), align = "v", axis = "lr")

dir.create("figures", showWarnings = FALSE)
ggsave("figures/lopt_regulation_windows.png", p_windows, width = 8, height = 7.5, dpi = 300)
ggsave("figures/lopt_regulation_test.png", p_results, width = 9, height = 12, dpi = 300,
       bg = "white")
cat("\nSaved lopt_regulation_test.csv, figures/lopt_regulation_windows.png, and",
    "figures/lopt_regulation_test.png\n")
