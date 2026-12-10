# How the fecundity and maturity inputs in the regSim species presets were
# derived from published studies.
#
# Inputs (data/): values transcribed from each source as reported.
#   fecundity_studies.csv  fecundity relationships and relative fecundity
#   kelley_1962_table3.csv fish-level weights and egg counts (Kelley 1962)
#   maturity_studies.csv   length at 50% maturity and ogive slopes or spreads
# Output: regSim_fecundity_maturity_sources.xlsx, one sheet per step below,
# plus a Presets sheet that lists every value used in regSim and its source.
#
# Run from the repository root with the regSim version this script ships with:
#   Rscript analysis/fecundity-maturity/derive_presets.R

suppressPackageStartupMessages({ library(regSim); library(openxlsx) })
dir_in  <- "analysis/fecundity-maturity/data"
out_xls <- "analysis/fecundity-maturity/regSim_fecundity_maturity_sources.xlsx"

LB_PER_KG <- 2.20462
key <- c("Walleye" = "walleye", "Largemouth Bass" = "lmb_south",
         "Smallmouth Bass" = "smb", "White Crappie" = "white_crappie",
         "Black Crappie" = "black_crappie", "Channel Catfish" = "channel_catfish",
         "Blue Catfish" = "blue_catfish")
wl_b <- function(sp) get_species_preset(key[[sp]])$wl_b
wt_kg <- function(sp, L_mm) { p <- get_species_preset(key[[sp]]); p$wl_a * L_mm^p$wl_b / 1000 }

# ---------------------------------------------------------------------------
# 1. Fecundity: eggs per kg and the fecundity-weight exponent for each study
# ---------------------------------------------------------------------------
# Fecundity in regSim is eggs = a * W^b (W in kg), so a is the egg count of a
# 1-kg female and b is the weight exponent. Each study's relationship is
# converted to those two quantities as its form allows:
#   linear in weight (F = a + bW): eggs at 1 kg, and the local exponent at
#     1 kg, d ln F / d ln W = bW / (a + bW)
#   log-log in weight: the slope is b directly
#   power or log-log in length (F = a L^c): b = c / (weight-length exponent)
#   two predicted points (2 and 3 kg): b = ln(F3 / F2) / ln(1.5)
fec <- read.csv(file.path(dir_in, "fecundity_studies.csv"), stringsAsFactors = FALSE)
kel <- read.csv(file.path(dir_in, "kelley_1962_table3.csv"))
kel$kg <- kel$weight_oz * 0.0283495

fec$eggs_per_kg_reported <- suppressWarnings(with(fec, ifelse(value_unit == "eggs_per_lb", as.numeric(value) * LB_PER_KG,
                                    ifelse(value_unit == "eggs_per_kg", as.numeric(value),
                                    ifelse(value_unit == "eggs_per_g", as.numeric(value) * 1000, NA)))))
fec$eggs_at_1kg <- NA_real_; fec$weight_exponent <- NA_real_
for (i in seq_len(nrow(fec))) {
  r <- fec[i, ]; a <- r$a; b <- r$b; sp <- r$species
  res <- switch(r$relation,
    linear_lb = { F1 <- a + b * LB_PER_KG; c(F1, b * LB_PER_KG / F1) },
    linear_g  = { F1 <- a + b * 1000;      c(F1, b * 1000 / F1) },
    loglog10_g = c(10^(a + b * 3), b),
    two_points_kg = c(NA, log(b / a) / log(1.5)),
    kelley_table3 = { m <- lm(log(eggs) ~ log(kg), data = kel); c(exp(coef(m)[[1]]), coef(m)[[2]]) },
    loglog10_Lcm = c(NA, b / wl_b(sp)),
    loglog10_Lin = c(NA, b / wl_b(sp)),
    power_L      = c(NA, b / wl_b(sp)),
    power_Lcm    = c(NA, b / wl_b(sp)),
    linear_lb_range = {
      # Power fit to the published linear relation over the sampled weights
      W <- exp(seq(log(0.55), log(12.5), length.out = 50))
      c(a + b * LB_PER_KG, coef(lm(log(a + b * W) ~ log(W)))[[2]]) },
    given = c(NA, b),
    c(NA, NA))
  fec$eggs_at_1kg[i] <- res[1]; fec$weight_exponent[i] <- res[2]
}
# Study-specific relative fecundity where it has to be worked out
is <- function(s) fec$study == s
fec$eggs_per_kg_reported[is("Kelley 1962")] <- mean(kel$eggs / kel$kg)
for (s in c("Brown and Maceina 2002 (river arms)", "Brown and Maceina 2002 (Spring Creek)"))
  fec$eggs_per_kg_reported[is(s)] <- mean(c(fec$a[is(s)] / 2, fec$b[is(s)] / 3))
F12 <- with(fec[is("Clady 1970 via Latta 1975"), ], 10^(a + b * log10(12)))
fec$eggs_per_kg_reported[is("Clady 1970 via Latta 1975")] <- F12 / wt_kg("Smallmouth Bass", 12 * 25.4)
# Bunnell et al. (2005): F = 0.048 L^4.30 (L in cm). With the White Crappie
# weight-length relationship F / W^1.27 is nearly constant; its mean over
# 180-350 mm is the eggs-at-1-kg multiplier used with exponent 1.27.
# Black Crappie uses the same Bunnell relationship with its own weight-length
# exponent (no Black Crappie fecundity-length relationship is used).
L <- seq(180, 350, by = 10)
bunnell <- function(sp) {
  e <- round(4.30 / wl_b(sp), 2)
  c(exponent = e, eggs_at_1kg = mean(0.048 * (L / 10)^4.30 / wt_kg(sp, L)^e))
}
bunnell_wc <- bunnell("White Crappie"); bunnell_bc <- bunnell("Black Crappie")
bunnell_c <- bunnell_wc[["eggs_at_1kg"]]
fec$eggs_at_1kg[is("Bunnell et al. 2005")] <- bunnell_c
cat(sprintf("Bunnell: White Crappie exponent %.2f, eggs at 1 kg %.0f; Black Crappie exponent %.2f, eggs at 1 kg %.0f\n",
            bunnell_wc[[1]], bunnell_wc[[2]], bunnell_bc[[1]], bunnell_bc[[2]]))
fec$eggs_per_kg_reported[is("Bunnell et al. 2005")] <- 0.048 * 25^4.30 / wt_kg("White Crappie", 250)
# Baker and Heidinger (1994): eggs at the mean fish weight (350 g) under the
# exponent kept for crappie (1.27)
bh <- fec[is("Baker and Heidinger 1994"), ]
bh_c <- 10^(bh$a + bh$b * log10(350)) / 0.350^1.27

# One eggs-per-kg value per study: the reported relative fecundity, or eggs
# predicted for a 1-kg female where only a relationship was published
fec$eggs_per_kg_used <- ifelse(is.na(fec$eggs_per_kg_reported), fec$eggs_at_1kg,
                               fec$eggs_per_kg_reported)
fec_out <- fec[, c("species", "study", "location", "fish", "n", "eggs_per_kg_reported",
                   "eggs_at_1kg", "eggs_per_kg_used", "weight_exponent", "exponent_note", "relation", "a", "b",
                   "value", "value_unit", "checked_from", "notes", "citation")]

# Species summaries (hatchery and farm fish excluded)
wild <- fec_out[fec_out$fish != "Hatchery", ]
fec_sum <- do.call(rbind, lapply(split(wild, wild$species), function(d) data.frame(
  species = d$species[1],
  n_exponents = sum(!is.na(d$weight_exponent)),
  median_exponent = median(d$weight_exponent, na.rm = TRUE),
  n_eggs_per_kg = sum(!is.na(d$eggs_per_kg_used)),
  median_eggs_per_kg = median(d$eggs_per_kg_used, na.rm = TRUE))))

# ---------------------------------------------------------------------------
# 2. Maturity: length at 50% maturity and the SD of length at maturity
# ---------------------------------------------------------------------------
# regSim's ogive is a cumulative normal in length, Phi((L - L50) / SD).
# A logistic slope h (per mm) converts to SD = pi / (sqrt(3) * h).
# Lengths at 10% and 90% maturity convert to SD = (L90 - L10) / (2 * 1.2816).
# Smallmouth Bass at the St. Marys River (270 mm in FishBase, from Chong et al.
# 2015) is not used: the report itself prints no 50% length.
mat <- read.csv(file.path(dir_in, "maturity_studies.csv"), stringsAsFactors = FALSE)
mat$SD_mm <- with(mat, ifelse(!is.na(logistic_h), pi / (sqrt(3) * logistic_h),
                       ifelse(!is.na(L10_mm), (L90_mm - L10_mm) / (2 * qnorm(0.9)), NA)))
mat$SD_mm[mat$study == "Smith et al. 2025"] <- 20          # published SDmat
sd_by_sp <- tapply(mat$SD_mm, mat$species, mean, na.rm = TRUE)
L50_with_sd <- tapply(ifelse(is.na(mat$SD_mm), NA, mat$L50_mm), mat$species, mean, na.rm = TRUE)
ratio <- (sd_by_sp / L50_with_sd)[!is.na(sd_by_sp)]
sd_ratio <- median(ratio)   # used where no slope has been published
mat_sum <- data.frame(
  species = names(sd_by_sp),
  n_L50 = as.vector(tapply(!is.na(mat$L50_mm), mat$species, sum)),
  median_L50_mm = as.vector(tapply(mat$L50_mm, mat$species, median, na.rm = TRUE)),
  mean_SD_mm = as.vector(sd_by_sp),
  SD_over_L50 = as.vector(sd_by_sp / L50_with_sd))
mat_sum$note <- ""
mat_sum$note[mat_sum$species %in% c("Walleye")] <-
  sprintf("No published slope; SD = %.2f x L50 (median SD/L50 of the other species)", sd_ratio)

# ---------------------------------------------------------------------------
# 3. Values used in the regSim presets, with their basis
# ---------------------------------------------------------------------------
basis <- list(
  white_crappie = c("Bunnell et al. 2005: 4.30 / 3.375", "Bunnell et al. 2005, mean F / W^1.27 over 180-350 mm",
                    "Bunnell et al. 2005 (all >= 18 cm mature); Meyer et al. 2021 (179 mm); Hammers and Miranda 1991 (175 mm)",
                    "Smith et al. 2025"),
  black_crappie = c("Bunnell et al. 2005 (White Crappie): 4.30 / 3.345",
                    "Bunnell et al. 2005 (White Crappie), mean F / W^1.29 over 180-350 mm with the Black Crappie weight-length",
                    "As White Crappie", "As White Crappie"),
  walleye = c("Median of study exponents", "Median of study eggs/kg", "Bozek et al. 2011 mean",
              "SD/L50 ratio x L50"),
  lmb_north = c("Median of Kelley 1962, Brown and Maceina 2002, Laarman and Schneider 1985",
                "Median of the northern studies (Kelley 1962; Laarman and Schneider 1985)",
                "Feltz thesis (227, 235) with Laarman and Schneider (219)", "Feltz logistic slopes"),
  lmb_south = c("As lmb_north", "Brown and Maceina 2002, river arms", "As lmb_north", "As lmb_north"),
  smb = c("Median of Clady 1970 (via Latta 1975) and Hubert 1976", "Median of Clady 1970 at 12 in and Hubert 1976",
          "Median of Lake Nipissing and Latta 1957", "Lake Nipissing, 10% and 90% mature"),
  channel_catfish = c("Median of Helm 1975 and the Monongahela River record", "Helm 1975 reported mean (6,088 ova per lb)",
                      "Perry and Carver 1972 (50% at 11.35 in)", "Perry and Carver, 10% and 90% mature"),
  blue_catfish = c("Borrowed from Channel Catfish (no Blue Catfish exponent found)",
                   "Nepal and Fabrizio 2021 grand mean", "Median of Perry and Carver 1977 (489) and Hale and Timmons 1988 (661)",
                   "Hale and Timmons 1988, 10% and 90% mature"))
presets <- do.call(rbind, lapply(names(basis), function(k) {
  p <- get_species_preset(k)
  data.frame(preset = k, fec_exp = p$fec_exp, eggs_per_kg = p$eggs_per_kg,
             female_frac = p$female_frac, mat_size_L50 = p$mat_size, mat_sd = p$mat_sd,
             exponent_basis = basis[[k]][1], eggs_basis = basis[[k]][2],
             L50_basis = basis[[k]][3], SD_basis = basis[[k]][4])
}))

# ---------------------------------------------------------------------------
# 4. Natural mortality reference lengths (length-inverse Lorenzen M)
# ---------------------------------------------------------------------------
# M = nat_mort * (L / L_ref)^-1, with L_ref set so unfished stock-size and
# larger fish average nat_mort (calibrate_mort_ref()).
lor <- do.call(rbind, lapply(names(basis), function(k) {
  sp <- get_species_preset(k)
  do.call(rbind, lapply(c("slow", "moderate", "fast"), function(gp) {
    g <- get_growth_preset(k, gp); if (is.null(g)) return(NULL)
    b <- make_length_bins(Linf = g$linf)
    gm <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0, bin_midpoints = b$bin_midpoints,
                             length_bins = b$length_bins, growth_cv = 0.15, Amax = sp$amax)
    ref <- calibrate_mort_ref(b$bin_midpoints, gm$Growth_matrix, gm$recruit_dist,
                              g$nat_mort, sp$stock_size)
    data.frame(preset = k, growth = gp, nat_mort = g$nat_mort, stock_size = sp$stock_size,
               L_ref_mm = round(ref, 1),
               M_at_stock = g$nat_mort * ref / sp$stock_size,
               M_at_L50 = g$nat_mort * ref / sp$mat_size)
  }))
}))

# ---------------------------------------------------------------------------
# 5. Workbook
# ---------------------------------------------------------------------------
readme <- data.frame(Sheet = c("Presets", "Fecundity_studies", "Fecundity_summary",
                               "Kelley_1962_Table3", "Maturity_studies", "Maturity_summary",
                               "Lorenzen_reference"),
  Contents = c("Fecundity and maturity values in each regSim species preset, and where each came from",
               "Each fecundity study as reported, converted to eggs per kg, eggs at 1 kg and a weight exponent",
               "Species medians of the study values (hatchery fish excluded)",
               "Fish-level data used for the Kelley (1962) exponent",
               "Length at 50% maturity and the SD of length at maturity from each study",
               sprintf("Species summaries; SD/L50 ratio used where no slope was published = %.2f", sd_ratio),
               "Reference length of the length-inverse natural mortality curve for each preset and growth rate"))
wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold")
for (nm in readme$Sheet) NULL
sheets <- list(README = readme, Presets = presets, Fecundity_studies = fec_out,
               Fecundity_summary = fec_sum, Kelley_1962_Table3 = kel,
               Maturity_studies = mat, Maturity_summary = mat_sum, Lorenzen_reference = lor)
for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheets[[nm]], headerStyle = hs)
  freezePane(wb, nm, firstRow = TRUE)
  setColWidths(wb, nm, cols = seq_along(sheets[[nm]]), widths = "auto")
}
saveWorkbook(wb, out_xls, overwrite = TRUE)

# ---------------------------------------------------------------------------
# 6. Printed check: presets against the derived values
# ---------------------------------------------------------------------------
cat(sprintf("Bunnell eggs-at-1-kg multiplier: %.0f\n", bunnell_c))
cat(sprintf("Baker and Heidinger multiplier at 350 g: %.0f\n", bh_c))
cat(sprintf("SD/L50 ratio for species without a slope: %.2f\n", sd_ratio))
print(fec_sum, digits = 4, row.names = FALSE)
print(mat_sum[, 1:5], digits = 3, row.names = FALSE)
print(presets[, 1:6], row.names = FALSE)
cat("Wrote", out_xls, "\n")
