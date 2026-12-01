# scripts/lopt_gap_test.R
#
# Does the distance from optimum length (L_opt) to memorable length predict what
# a size-quality regulation costs in yield and gains in PSD-M?
#
# L_opt is the length at which an unfished cohort's biomass peaks, where growth
# and natural mortality balance (Prince and Hordyk 2019). Froese (2004, Fish and
# Fisheries 5:86-91) gives
#   L_opt = Linf * 3 / (3 + M/K)
# citing Beverton (1992). Past L_opt a cohort loses more biomass to natural
# death than it gains by growing, so protecting fish until memorable length
# should cost yield. The idea tested here: the larger the gap from L_opt to
# memorable length, the larger the yield cost and the PSD-M gain.
#
# Growth parameters and M come from get_growth_preset(); maturity, memorable
# length, and the weight-length exponent come from get_species_preset(). The gap
# is measured two ways: years on the mean von Bertalanffy curve, and the ratio
# memorable / L_opt. Each species' size-quality regulation is compared with its
# standard regulation in the main runs (growth CV 0.15) at U = 0.50, the one
# exploitation rate run for all three species:
#   White Crappie    Slot 254-356 mm               vs  Min. 254 mm
#   Walleye          Slot 356-457 mm               vs  Min. 356 mm
#   Largemouth Bass  Protective slot 305-508 mm    vs  Min. 305 mm (low and high D)
# Spearman rank correlations use the nine species x growth combinations
# (Largemouth Bass at low D), then only Walleye and Largemouth Bass, whose slots
# close the L_opt-to-memorable range to harvest. With nine points this is a
# pattern check, not a formal test.
#
# Run from the repo root after scripts/manuscript_figures.R has written
# all_results_summary.csv.
#
# Outputs:
#   lopt_gap_test.csv              gap, zone protection, and regulation effects
#   figures/lopt_gap_lengths.png   maturity, L_opt, memorable length, L-infinity,
#                                  and harvest windows on one length axis
#   figures/lopt_gap_test.png      YPR cost and proportional PSD-M change against
#                                  the gap

library(regSim)
library(dplyr)
library(tidyr)
library(ggplot2)

main_U        <- 0.50
species_key   <- c(lmb_south = "Largemouth Bass", walleye = "Walleye",
                   white_crappie = "White Crappie")
growth_levels <- c("slow", "moderate", "fast")
growth_labels <- c(slow = "Slow", moderate = "Moderate", fast = "Fast")
species_colors <- c("Largemouth Bass" = "#009E73", "Walleye" = "#D55E00",
                    "White Crappie" = "#0072B2")

# ── Optimum length and the gap to memorable length ───────────────────────────
# Age at length on the mean von Bertalanffy curve; Inf when the length is at or
# above L-infinity (fast Walleye: L-infinity 622 mm, memorable length 630 mm).
age_at_length <- function(L, linf, k, t0) {
  out <- rep(Inf, length(L))
  ok  <- L < linf
  out[ok] <- t0[ok] - log(1 - L[ok] / linf[ok]) / k[ok]
  out
}

life <- do.call(rbind, lapply(names(species_key), function(key) {
  s <- get_species_preset(key)
  do.call(rbind, lapply(growth_levels, function(gp) {
    g <- get_growth_preset(key, gp)
    data.frame(species = species_key[[key]], growth_preset = gp,
               linf = g$linf, k = g$vbk, t0 = g$t0, M = g$nat_mort,
               wl_b = s$wl_b, mat_size = s$mat_size, memorable = s$memorable_size)
  }))
})) |>
  mutate(
    M_over_K  = M / k,
    lopt      = linf * 3 / (3 + M_over_K),
    # Same derivation with the species' weight-length exponent in place of 3:
    # relative weight growth, b * K * (Linf - L) / L, equals M at the peak.
    lopt_b    = linf * wl_b / (wl_b + M_over_K),
    gap_ratio = memorable / lopt,
    gap_years = age_at_length(memorable, linf, k, t0) -
                age_at_length(lopt, linf, k, t0)
  )

# regSim applies 1.5M and 2M below maturity, so the constant-M formula matches
# the model only when L_opt is above maturity.
if (any(life$lopt <= life$mat_size)) warning("L_opt is at or below maturity for some presets")

# ── Share of the L_opt-to-memorable range closed to harvest ──────────────────
# Knife-edge harvest windows (open length intervals, mm) for each regulation.
harvest_open <- list(
  "Min. 254 mm"     = list(c(254, Inf)),
  "Slot 254-356 mm" = list(c(254, 356)),
  "Min. 356 mm"     = list(c(356, Inf)),
  "Slot 356-457 mm" = list(c(356, 457)),
  "Min. 305 mm"     = list(c(305, Inf)),
  "Slot 305-508 mm" = list(c(0, 305), c(508, Inf))
)
closed_share <- function(lo, hi, reg) {
  open <- sum(vapply(harvest_open[[reg]],
                     \(w) max(0, min(hi, w[2]) - max(lo, w[1])), numeric(1)))
  1 - open / (hi - lo)
}
reg_name <- function(scenario) sub(",.*", "", scenario)

# ── Regulation effects at U = 0.50 ───────────────────────────────────────────
pairs <- data.frame(
  species  = c("White Crappie", "Walleye", "Largemouth Bass", "Largemouth Bass"),
  D        = c("0.09", "0.10", "low (0.05)", "high (0.20)"),
  standard = c("Min. 254 mm", "Min. 356 mm", "Min. 305 mm, low D", "Min. 305 mm, high D"),
  quality  = c("Slot 254-356 mm", "Slot 356-457 mm", "Slot 305-508 mm, low D",
               "Slot 305-508 mm, high D")
)

res <- read.csv("all_results_summary.csv") |>
  filter(analysis == "Main", abs(U - main_U) < 1e-9) |>
  select(species, scenario, growth_preset, SPR_mean, YPR_mean, PSDM_mean)

effects <- pairs |>
  inner_join(res, by = c("species", "standard" = "scenario")) |>
  rename(SPR_std = SPR_mean, YPR_std = YPR_mean, PSDM_std = PSDM_mean) |>
  inner_join(res, by = c("species", "growth_preset", "quality" = "scenario")) |>
  rename(SPR_q = SPR_mean, YPR_q = YPR_mean, PSDM_q = PSDM_mean) |>
  mutate(
    ypr_cost_pct  = 100 * (YPR_std - YPR_q) / YPR_std,
    psdm_gain_pts = 100 * (PSDM_q - PSDM_std),
    # PSD-M change as a percentage of the standard regulation's PSD-M
    psdm_change_pct = 100 * (PSDM_q - PSDM_std) / PSDM_std,
    spr_gain_pts  = 100 * (SPR_q - SPR_std)
  )
if (nrow(effects) != 12) stop("Expected 12 regulation comparisons, found ", nrow(effects))

test <- effects |>
  left_join(life, by = c("species", "growth_preset")) |>
  mutate(
    zone_closed_std     = mapply(closed_share, lopt, memorable, reg_name(standard)),
    zone_closed_quality = mapply(closed_share, lopt, memorable, reg_name(quality)),
    species       = factor(species, levels = species_key),
    growth_preset = factor(growth_preset, levels = growth_levels)
  ) |>
  arrange(species, grepl("high", D), growth_preset)

test |>
  mutate(across(where(is.numeric), \(x) round(x, 4))) |>
  write.csv("lopt_gap_test.csv", row.names = FALSE)

cat("\nL_opt, gap to memorable length, and slot effects at U =", main_U, "\n")
test |>
  transmute(species, growth = growth_preset, D,
            mat = mat_size, lopt = round(lopt), lopt_b = round(lopt_b), memorable,
            linf, gap_yr = round(gap_years, 2), gap_ratio = round(gap_ratio, 2),
            closed_std = round(zone_closed_std, 2),
            closed_slot = round(zone_closed_quality, 2),
            ypr_cost_pct = round(ypr_cost_pct, 1),
            psdm_gain_pts = round(psdm_gain_pts, 2),
            psdm_change_pct = round(psdm_change_pct, 1),
            spr_gain_pts = round(spr_gain_pts, 1)) |>
  as.data.frame() |>
  print(row.names = FALSE)

# ── Rank correlations ────────────────────────────────────────────────────────
# Fast Walleye (gap Inf) ranks as the largest gap in years.
spearman <- function(x, y) {
  ct <- suppressWarnings(cor.test(rank(x), rank(y), method = "spearman", exact = TRUE))
  c(rho = round(unname(ct$estimate), 2), p = round(ct$p.value, 3))
}
rank_table <- function(df, label) {
  grid <- expand.grid(gap = c("gap_years", "gap_ratio"),
                      response = c("ypr_cost_pct", "psdm_gain_pts", "psdm_change_pct"),
                      stringsAsFactors = FALSE)
  out <- t(mapply(\(g, r) spearman(df[[g]], df[[r]]), grid$gap, grid$response))
  cbind(set = label, n = nrow(df), grid, out)
}
nine <- filter(test, !grepl("high", D))
zone <- filter(nine, species != "White Crappie")  # slots that close the zone

cat("\nSpearman rank correlations, gap vs slot effect\n")
print(rbind(rank_table(nine, "all nine"),
            rank_table(zone, "Walleye and LMB only")), row.names = FALSE)

# ── Figure: theory values on one length axis ─────────────────────────────────
x_lim <- life |>
  group_by(species) |>
  summarise(xmin = 0.8 * min(mat_size), xmax = 1.06 * max(linf, memorable))

reg_rows <- pairs |>
  filter(!grepl("high", D)) |>
  pivot_longer(c(standard, quality), names_to = "role", values_to = "scenario") |>
  mutate(reg = reg_name(scenario), row = paste("Harvest open:", reg))
windows <- do.call(rbind, lapply(seq_len(nrow(reg_rows)), function(i) {
  w <- do.call(rbind, harvest_open[[reg_rows$reg[i]]])
  data.frame(species = reg_rows$species[i], row = reg_rows$row[i], lo = w[, 1], hi = w[, 2])
})) |>
  left_join(x_lim, by = "species") |>
  mutate(lo = pmax(lo, xmin), hi = pmin(hi, xmax)) |>
  filter(hi > lo)

life_rows <- life |>
  mutate(row = paste(growth_labels[growth_preset], "growth")) |>
  left_join(x_lim, by = "species")

row_levels <- c(rev(unique(reg_rows$row)), "Fast growth", "Moderate growth", "Slow growth")
markers <- life_rows |>
  select(species, row, mat_size, lopt, memorable, linf) |>
  pivot_longer(c(mat_size, lopt, memorable, linf), names_to = "marker", values_to = "x") |>
  mutate(marker = factor(marker, c("mat_size", "lopt", "memorable", "linf"),
                         c("Maturity", "Lopt", "Memorable", "L-infinity")))

gap_labels <- life_rows |>
  mutate(label = ifelse(is.finite(gap_years), sprintf("%.2f yr", gap_years),
                        "memorable length above L-infinity"))

p_lengths <- ggplot() +
  geom_segment(data = windows,
               aes(x = lo, xend = hi, y = factor(row, row_levels),
                   yend = factor(row, row_levels)),
               linewidth = 3, color = "grey55") +
  geom_segment(data = life_rows,
               aes(x = lopt, xend = memorable, y = factor(row, row_levels),
                   yend = factor(row, row_levels), color = species),
               linewidth = 5, alpha = 0.35) +
  geom_point(data = markers,
             aes(x = x, y = factor(row, row_levels), shape = marker),
             size = 2.6, fill = "white") +
  geom_text(data = gap_labels,
            aes(x = (lopt + memorable) / 2, y = factor(row, row_levels), label = label),
            vjust = -1.1, size = 3) +
  scale_shape_manual(values = c(Maturity = 24, Lopt = 16, Memorable = 23,
                                `L-infinity` = 124), name = NULL) +
  scale_color_manual(values = species_colors, guide = "none") +
  facet_wrap(~ factor(species, species_key), ncol = 1, scales = "free") +
  labs(x = "Total length (mm)", y = NULL,
       subtitle = "Shaded band: Lopt to memorable length, with the years between them") +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0),
        panel.grid.minor = element_blank(),
        plot.title.position = "plot",
        legend.position = "top")

# ── Figure: slot effects against the gap ─────────────────────────────────────
# Fast Walleye never reach memorable length on the mean curve (gap Inf), so the
# years panels plot them at a "never" position past the largest finite gap.
never_x <- ceiling(max(nine$gap_years[is.finite(nine$gap_years)])) + 1
gap_breaks <- function(lims) {
  if (lims[2] < never_x) return(scales::breaks_extended()(lims))
  c(scales::breaks_extended()(c(lims[1], never_x - 1)), never_x)
}
gap_break_labels <- function(b) ifelse(b == never_x, "never", as.character(b))

plot_df <- nine |>
  mutate(gap_years = ifelse(is.finite(gap_years), gap_years, never_x)) |>
  select(species, growth_preset, gap_years, gap_ratio, ypr_cost_pct, psdm_change_pct) |>
  pivot_longer(c(gap_years, gap_ratio), names_to = "gap_measure", values_to = "gap") |>
  pivot_longer(c(ypr_cost_pct, psdm_change_pct), names_to = "response", values_to = "value") |>
  mutate(
    gap_measure = factor(gap_measure, c("gap_years", "gap_ratio"),
                         c("Years from Lopt to memorable length",
                           "Memorable length / Lopt")),
    response = factor(response, c("ypr_cost_pct", "psdm_change_pct"),
                      c("YPR cost of the slot (%)",
                        "PSD-M change from the slot (%)"))
  )

never_line <- data.frame(gap_measure = factor(levels(plot_df$gap_measure)[1],
                                              levels(plot_df$gap_measure)))

p_test <- ggplot(plot_df, aes(x = gap, y = value)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey60") +
  geom_vline(data = never_line, aes(xintercept = never_x - 0.5),
             linetype = "dashed", linewidth = 0.3, color = "grey60") +
  geom_point(aes(fill = species, shape = growth_preset),
             size = 3.2, color = "white", stroke = 0.6) +
  scale_x_continuous(breaks = gap_breaks, labels = gap_break_labels,
                     expand = expansion(mult = 0.06)) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.10))) +
  scale_fill_manual(values = species_colors, name = NULL) +
  scale_shape_manual(values = c(slow = 25, moderate = 21, fast = 24),
                     labels = growth_labels, name = "Growth") +
  guides(fill  = guide_legend(order = 1, override.aes = list(shape = 21, size = 3.5)),
         shape = guide_legend(order = 2, override.aes = list(fill = "grey40", size = 3))) +
  facet_grid(response ~ gap_measure, scales = "free", switch = "both") +
  labs(x = NULL, y = NULL,
       subtitle = sprintf("Size-quality slot vs standard regulation, U = %.2f, Largemouth Bass at low D",
                          main_U),
       caption = paste("White Crappie: the slot leaves the Lopt-to-memorable range open to harvest.",
                       "Fast Walleye (\"never\" in the left panels): memorable length is above L-infinity.",
                       sep = "\n")) +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.placement = "outside",
        panel.grid.minor = element_blank(),
        panel.spacing.x = unit(1.5, "lines"),
        plot.caption = element_text(hjust = 0, size = 9.5),
        legend.position = "top")

dir.create("figures", showWarnings = FALSE)
ggsave("figures/lopt_gap_lengths.png", p_lengths, width = 8, height = 8.5, dpi = 300)
ggsave("figures/lopt_gap_test.png",    p_test,    width = 8, height = 7,   dpi = 300)
cat("\nSaved lopt_gap_test.csv, figures/lopt_gap_lengths.png, and figures/lopt_gap_test.png\n")
