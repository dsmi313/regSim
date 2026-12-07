# Build the slow, moderate and fast growth presets for every species from
# growth_records.csv (inst/extdata in the regSim repository), write them to
# growth_defaults.csv, and compare them with get_growth_preset() when regSim
# is installed.
#
# Records:
#   Walleye: FishBase growth records plus Quist et al. (2003, North American
#     Journal of Fisheries Management 23:677-692) Table A.1, sexes combined
#     (74 populations). Two FishBase records duplicate Quist populations
#     (Glen Elder Reservoir and Deep Creek Lake) and are not used.
#   Black Crappie, Smallmouth Bass, Channel Catfish, Blue Catfish: FishBase
#     growth records.
#   Largemouth Bass, north and south: the growth pools in
#     lmb_growth_presets.xlsx (Records sheet), which lists every source.
#   White Crappie: slow and moderate are the Allen and Miranda (1995) curves
#     (mean minus 1 SD and mean of 65 lake-years); fast is the Texas curve in
#     Smith et al. (2025).
#
# Rule for pooled species: quartiles (R's default quantile, the same as
# Excel's QUARTILE.INC) of every record marked for use. Slow pairs the 75th
# percentile of Linf with the 25th percentile of K and t0; moderate uses the
# medians; fast pairs the 25th percentile of Linf with the 75th percentile of
# K and t0. Linf and K are negatively correlated among populations, so large
# Linf goes with low K. Linf is rounded to 1 mm, K to 0.001 and t0 to 0.01
# (halves round up, as in Excel).
#
# Natural mortality: for crappies and Walleye, Then et al.'s (2015) modified
# Pauly length equation from FSA::metaM(method = "PaulyLNoT"),
# M = 4.118 K^0.73 Linf^-0.33 with Linf in cm, rounded to 0.001; M = 1.5 K
# for the catfishes (Jensen 1996); and the Beamesderfer and North (1995)
# Table 2 means for black bass (0.46 Largemouth Bass, 0.43 Smallmouth Bass).

# Works when run from this folder or from the regSim repository root.
rec_path <- "growth_records.csv"
if (!file.exists(rec_path)) rec_path <- file.path("inst", "extdata", "growth_records.csv")
out_path <- file.path(dirname(rec_path), "growth_defaults.csv")

rec <- read.csv(rec_path, stringsAsFactors = FALSE)
round_half_up <- function(x, digits = 0) sign(x) * floor(abs(x) * 10^digits + 0.5) / 10^digits

m_rule <- function(species, K, linf) {
  switch(species,
         white_crappie = , black_crappie = , walleye =
           round_half_up(FSA::metaM("PaulyLNoT", K = K, Linf = linf / 10, verbose = FALSE)$M, 3),
         channel_catfish = , blue_catfish = 1.5 * K,
         lmb_north = , lmb_south = 0.46,
         smb = 0.43)
}

pooled <- function(sp) {
  d  <- rec[rec$species == sp, ]
  lk <- d[d$use_linf_K, ]
  tt <- d[d$use_t0 & !is.na(d$t0), ]
  qL <- quantile(lk$linf_mm, c(0.25, 0.50, 0.75))
  qK <- quantile(lk$K,       c(0.25, 0.50, 0.75))
  qT <- quantile(tt$t0,      c(0.25, 0.50, 0.75))
  K  <- round_half_up(c(qK[1], qK[2], qK[3]), 3)
  L  <- round_half_up(c(qL[3], qL[2], qL[1]), 0)
  data.frame(species = sp, scenario = c("slow", "moderate", "fast"),
             linf = L, vbk = K,
             t0 = round_half_up(c(qT[1], qT[2], qT[3]), 2),
             nat_mort = mapply(function(k, l) m_rule(sp, k, l), K, L),
             n_linf_K = nrow(lk), n_t0 = nrow(tt),
             rho_linf_K = round(cor(lk$linf_mm, lk$K, method = "spearman"), 2),
             method = "Quartiles of growth_records.csv; inverse Linf and K pairing",
             stringsAsFactors = FALSE)
}

direct <- function(sp) {
  d <- rec[rec$species == sp & rec$curve_role != "", ]
  d <- d[match(c("slow", "moderate", "fast"), d$curve_role), ]
  data.frame(species = sp, scenario = d$curve_role, linf = d$linf_mm, vbk = d$K, t0 = d$t0,
             nat_mort = mapply(function(k, l) m_rule(sp, k, l), d$K, d$linf_mm),
             n_linf_K = 1, n_t0 = 1, rho_linf_K = NA,
             method = paste("Published curve:", d$source), stringsAsFactors = FALSE)
}

defaults <- rbind(direct("white_crappie"),
                  do.call(rbind, lapply(c("black_crappie", "walleye", "lmb_north", "lmb_south",
                                          "smb", "channel_catfish", "blue_catfish"), pooled)))
rownames(defaults) <- NULL
write.csv(defaults, out_path, row.names = FALSE)
print(defaults[, c("species", "scenario", "linf", "vbk", "t0", "nat_mort", "n_linf_K", "n_t0", "rho_linf_K")],
      row.names = FALSE)
cat("\nWrote", out_path, "\n")

# Compare with the presets the package uses
if (requireNamespace("regSim", quietly = TRUE)) {
  pk <- t(mapply(function(sp, sc) unlist(regSim::get_growth_preset(sp, sc)[c("linf", "vbk", "t0", "nat_mort")]),
                 defaults$species, defaults$scenario))
  diff <- abs(pk - as.matrix(defaults[, c("linf", "vbk", "t0", "nat_mort")])) > 1e-9
  bad <- rowSums(diff) > 0
  if (any(bad)) {
    cat("\nPresets in R/growth_presets.R that differ from growth_defaults.csv:\n")
    print(cbind(defaults[bad, c("species", "scenario")], package = pk[bad, , drop = FALSE]), row.names = FALSE)
  } else {
    cat("\nR/growth_presets.R matches growth_defaults.csv for every species and scenario.\n")
  }
}
