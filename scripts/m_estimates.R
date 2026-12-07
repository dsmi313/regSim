# scripts/m_estimates.R
#
# Natural mortality estimates from FSA::metaM() for every species preset and
# growth rate, beside the preset M regSim uses. Every metaM() method that the
# preset parameters support is included:
#   maximum age only    HoenigNLS, HoenigO, HoenigOF, HoenigO2, HoenigO2F,
#                       HoenigLM, HewittHoenig, tmax1, HamelCope
#   growth (K, Linf)    PaulyLNoT, K1, K2, JensenK1, JensenK2
#   age at maturity     RikhterEfanov1 (t50 only), RikhterEfanov2 (t50, K, t0, b)
#   maximum age and K   AlversonCarney, ChenWatanabe
# FSA's documentation calls HoenigNLS the preferred method of Then et al.
# (2015) and PaulyLNoT their preferred method when maximum age is not known.
# Left out: the mollusc and cetacean Hoenig fits; PaulyL and PaulyW (need
# water temperature); Gislason and Charnov (M at a given length);
# ZhangMegrey (demersal or pelagic marine fits); QuinnDeriso (needs the share
# surviving to maximum age); PetersonWroblewski (weight units).
#
# Inputs from the presets: L-infinity (cm for metaM), K and t0 from each
# growth preset; maximum age = the preset's Amax, which is a model setting,
# not an observed maximum age; weight-length exponent b; age at 50% maturity
# from the maturity length and the growth curve,
# t50 = t0 - log(1 - mat_size / Linf) / K.
#
# Output: scripts/m_estimates.csv (every species, growth rate and method) and
# figures/rfams/C16_m_estimates.png (the three manuscript species).

local({
  if (!file.exists("scripts/sim_setup.R")) {
    dir <- file.path(Sys.getenv("OneDrive", file.path(Sys.getenv("USERPROFILE"), "OneDrive")),
                     "Shiny", "regSim")
    if (!dir.exists(dir))
      stop("Can't find the regSim folder. Open R in it, or put it at ", dir)
    setwd(dir)
  }
})
library(regSim)
library(ggplot2)

m_groups <- list(
  "Maximum age" = c("HoenigNLS", "HoenigO", "HoenigOF", "HoenigO2", "HoenigO2F", "HoenigLM",
                    "HewittHoenig", "tmax1", "HamelCope"),
  "Growth" = c("PaulyLNoT", "K1", "K2", "JensenK1", "JensenK2"),
  "Age at maturity" = c("RikhterEfanov1", "RikhterEfanov2"),
  "Maximum age and growth" = c("AlversonCarney", "ChenWatanabe"))
species_keys <- c("white_crappie", "black_crappie", "walleye", "lmb_north", "lmb_south", "smb",
                  "channel_catfish", "blue_catfish")
growths <- c("slow", "moderate", "fast")

m_table <- do.call(rbind, lapply(species_keys, function(k) do.call(rbind, lapply(growths, function(gr) {
  sp <- get_species_preset(k); g <- get_growth_preset(k, gr)
  t50 <- g$t0 - log(1 - sp$mat_size / g$linf) / g$vbk
  est <- FSA::metaM(unlist(m_groups), tmax = sp$amax, K = g$vbk, Linf = g$linf / 10, t0 = g$t0,
                    b = sp$wl_b, t50 = t50, verbose = FALSE)
  data.frame(species = k, growth = gr, method = est$method,
             group = rep(names(m_groups), lengths(m_groups))[match(est$method, unlist(m_groups))],
             M = est$M, preset_M = g$nat_mort, tmax = sp$amax, Linf = g$linf, K = g$vbk,
             t0 = g$t0, t50 = t50)
}))))
write.csv(m_table, "scripts/m_estimates.csv", row.names = FALSE)

# Summary: preset M, Then et al.'s two preferred methods, and the spread
for (k in species_keys) for (gr in growths) {
  x <- m_table[m_table$species == k & m_table$growth == gr, ]
  cat(sprintf("%-15s %-8s preset %.3f | HoenigNLS %.3f | PaulyLNoT %.3f | median %.3f, range %.3f to %.3f\n",
              k, gr, x$preset_M[1], x$M[x$method == "HoenigNLS"], x$M[x$method == "PaulyLNoT"],
              stats::median(x$M), min(x$M), max(x$M)))
}

# Figure: the three manuscript species
fig <- m_table[m_table$species %in% c("lmb_south", "walleye", "white_crappie"), ]
fig$spn <- factor(c(lmb_south = "Largemouth Bass (South)", walleye = "Walleye",
                    white_crappie = "White Crappie")[fig$species],
                  c("Largemouth Bass (South)", "Walleye", "White Crappie"))
fig$gr <- factor(paste(tools::toTitleCase(fig$growth), "growth"),
                 paste(c("Slow", "Moderate", "Fast"), "growth"))
fig$method <- factor(fig$method, rev(unlist(m_groups)))
fig$group <- factor(fig$group, names(m_groups))
fig$preferred <- fig$method %in% c("HoenigNLS", "PaulyLNoT")
p <- ggplot(fig, aes(M, method, colour = group)) +
  geom_vline(aes(xintercept = preset_M), linetype = 2, colour = "grey30") +
  geom_point(aes(size = preferred, shape = preferred)) +
  facet_grid(spn ~ gr) +
  scale_size_manual(values = c(`FALSE` = 1.6, `TRUE` = 3), guide = "none") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +
  scale_colour_manual(values = c("#7570b3", "#1b9e77", "#d95f02", "#e7298a"), name = "Inputs:") +
  scale_x_continuous("Natural mortality M (per year)", limits = c(0, NA)) +
  labs(y = NULL, caption = paste("Dashed line: regSim preset M. Diamonds: HoenigNLS, the method FSA's documentation",
                                 "says Then et al. (2015) preferred, and PaulyLNoT, their choice when maximum age is unknown.",
                                 "\nMaximum age is each preset's Amax (a model setting, not an observed maximum age),",
                                 "so the maximum-age methods give one M per species.")) +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "white", colour = "grey20"),
        plot.caption = element_text(hjust = 0, size = 7.5))
dir.create("figures/rfams", recursive = TRUE, showWarnings = FALSE)
ggsave("figures/rfams/C16_m_estimates.png", p, width = 10, height = 9, dpi = 300, bg = "white")
cat("Saved scripts/m_estimates.csv and figures/rfams/C16_m_estimates.png\n")
