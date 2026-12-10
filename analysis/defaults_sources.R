# Where every species default in the regSim app comes from.
#
# Values are read from get_species_preset() and the app's starting inputs, so
# the table always matches the code. Sources, basis, and checks are written
# out below, one row per parameter. Writes analysis/defaults_sources.csv.
#
# Basis:
#   Reported   = the number as printed in the source
#   Derived    = calculated from published numbers (the calculation is named)
#   Borrowed   = taken from another species or study area
#   Assumption = a model setting with no source behind the number
# Checked: "Yes" = the number was compared with the source's text or table;
#   "No" = not yet compared; "n/a" = an assumption or unpublished data.
# Link: a Google Scholar search for each paper, book, or chapter, and the PDF
#   for each thesis and agency report (analysis/source_links.csv). Release rows
#   also link the TPWD creel reports in analysis/release-max-age.

devtools::load_all(quiet = TRUE)

links <- read.csv("analysis/source_links.csv", stringsAsFactors = FALSE)
links$link <- ifelse(nzchar(links$url), links$url,
                     paste0("https://scholar.google.com/scholar?q=",
                            vapply(links$scholar_query, URLencode, "", reserved = TRUE)))
link_for <- function(src) {
  pos <- vapply(links$key, function(k) regexpr(k, src, fixed = TRUE)[1], 1)
  hit <- links[pos > 0, ][order(pos[pos > 0]), ]
  if (!nrow(hit)) return("")
  paste(sprintf("%s: %s", hit$label, hit$link), collapse = "; ")
}

# TPWD creel surveys (release defaults) and Bozek et al. 2011 Figure 7.8A
# (Walleye maximum age), computed by analysis/release-max-age/release_max_age.R
rm_env <- new.env()
invisible(capture.output(source("analysis/release-max-age/release_max_age.R", local = rm_env)))
tpwd_group <- c(white_crappie = "crappie", black_crappie = "crappie", walleye = "walleye",
                smb = "smallmouth_bass", channel_catfish = "channel_catfish",
                blue_catfish = "blue_catfish")
tpwd_links <- function(k) {
  res <- rm_env$by_res$reservoir[rm_env$by_res$species == tpwd_group[[k]]]
  d <- unique(rm_env$rel[rm_env$rel$reservoir %in% res, c("reservoir", "report", "url")])
  paste(sprintf("%s (%s): %s", sub(",.*", "", d$report), d$reservoir, d$url), collapse = "; ")
}
tpwd <- function(k) rm_env$release[rm_env$release$species == tpwd_group[[k]], ]
bz <- rm_env$bz

species <- c(white_crappie = "White Crappie", black_crappie = "Black Crappie",
             walleye = "Walleye", lmb_north = "Largemouth Bass (North)",
             lmb_south = "Largemouth Bass (South)", smb = "Smallmouth Bass",
             channel_catfish = "Channel Catfish", blue_catfish = "Blue Catfish")

# App starting values that do not change with species (inst/shiny/app.R)
app_start <- list(harvlim = 254, R0 = 10000, growth_cv = 0.15)

row <- function(key, parameter, value, units, basis, source, notes = "", checked = "No") {
  data.frame(Species = species[[key]], Parameter = parameter, Default = format(value, scientific = abs(value) < 1e-3 & value != 0),
             Units = units, Basis = basis, Source = source, Notes = notes,
             Checked = checked, Link = link_for(source), stringsAsFactors = FALSE)
}

then_m <- "Then et al. 2015 modified Pauly length equation without temperature, FSA::metaM(method = \"PaulyLNoT\"), from the moderate growth curve"

out <- list()
for (k in names(species)) {
  p <- get_species_preset(k)
  r <- list()

  # Weight-length
  wl_src <- switch(k,
    white_crappie = c("Reported", "Smith et al. 2025, Table 1; Allen and Miranda 1995",
                      "Smith et al. give a = 2.410e-6 and b = 3.375. The full-precision a (2.40991e-6 = 10^-5.618) is the Black Crappie value in Dotson et al. 2009, Table 1.", "Yes"),
    black_crappie = c("Reported", "Dotson et al. 2009, Table 1", "", "Yes"),
    walleye = c("Reported", "Allen et al. 2013, Table 1", "a = 3.52e-9 with W in kg, so 3.52e-6 with W in g.", "Yes"),
    lmb_north = c("Borrowed", "Beamesderfer and North 1995, Table 1 (average productivity)", "A benchmark (relative weight 93); using it for the northern preset is our choice.", "Yes"),
    lmb_south = c("Borrowed", "Beamesderfer and North 1995, Table 1 (high productivity)", "A benchmark (relative weight 100); using it for the southern preset is our choice.", "Yes"),
    smb = c("Borrowed", "Beamesderfer and North 1995, Table 1 (average productivity)", "A benchmark (relative weight 93).", "Yes"),
    channel_catfish = c("Reported", "Brown et al. 1995", "Standard-weight equation, log10 Ws (g) = -5.800 + 3.294 log10 TL (mm); a benchmark, not a population mean.", "Yes"),
    blue_catfish = c("Reported", "Muoneke and Pope 1999", "Standard-weight equation, log10 Ws (g) = -6.067 + 3.400 log10 TL (mm); a benchmark, not a population mean.", "Yes"))
  r[[1]] <- row(k, "Weight-length a", p$wl_a, "W in g, L in mm", wl_src[1], wl_src[2], wl_src[3], wl_src[4])
  r[[2]] <- row(k, "Weight-length b", p$wl_b, "none", wl_src[1], wl_src[2], wl_src[3], wl_src[4])

  # Growth (moderate preset)
  g_src <- switch(k,
    white_crappie = c("Reported", "Allen and Miranda 1995", "Mean curve of 65 lake-years (moderate); slow is mean minus 1 SD; fast is the Texas curve in Smith et al. 2025.", "Yes"),
    black_crappie = c("Derived", "FishBase (Froese and Pauly 2024), 9 records", "Medians; t0 from the 1 record with t0. Records match FishBase_Raw.xlsx.", "Yes"),
    walleye = c("Derived", "Quist et al. 2003, Table A.1 (74 populations), and 44 FishBase records", "Medians of 118 records; t0 from 108 records with t0. The 46 FishBase records match FishBase_Raw.xlsx; 2 duplicate Quist populations and are left out.", "Yes"),
    lmb_north = c("Derived", "Beamesderfer and North 1995, Table A.2 state means, plus 3 FishBase records (inst/extdata/growth_records.csv)", "Median of 26 northern records (above 37 N); t0 from free-t0 refits of Table A.1 (25 records).", "Yes"),
    lmb_south = c("Derived", "Beamesderfer and North 1995, Table A.2; Porak et al. 1986 (six Florida lakes, refit); Pullen 2024; Rash 2007 (NCWRC, Lake Rhodhiss); Loftis et al. 2005 (NCWRC, Glenville Reservoir); Allen and Pine 2000 high-productivity curve", "Median of 21 southern records (37 N or below); t0 from 22 records.", "Yes"),
    smb = c("Derived", "FishBase (Froese and Pauly 2024), 23 records", "Medians; t0 from the 7 records with t0. Records match FishBase_Raw.xlsx.", "Yes"),
    channel_catfish = c("Derived", "FishBase (Froese and Pauly 2024), 16 records", "Medians; t0 from the 13 records with t0. Records match FishBase_Raw.xlsx.", "Yes"),
    blue_catfish = c("Derived", "FishBase (Froese and Pauly 2024), 9 records", "Medians; t0 from the 8 records with t0. Records match FishBase_Raw.xlsx.", "Yes"))
  r[[3]] <- row(k, "L-infinity", p$linf, "mm", g_src[1], g_src[2], g_src[3], g_src[4])
  r[[4]] <- row(k, "K", p$vbk, "per year", g_src[1], g_src[2], g_src[3], g_src[4])
  r[[5]] <- row(k, "t0", p$t0, "years", g_src[1], g_src[2], g_src[3], g_src[4])

  # Natural mortality
  m_src <- if (k %in% c("lmb_north", "lmb_south", "smb")) {
    c("Reported", "Beamesderfer and North 1995, Table 2",
      if (k == "smb") "Mean of 29 Smallmouth Bass populations (median 0.39). Fixed, not tied to growth: B&N found no relationship between M and growth, and Pauly's (1980) M ran 23-35% below their averages." else
        "Mean of 40 Largemouth Bass populations (median 0.42). Fixed, not tied to growth: B&N found no relationship between M and growth, and Pauly's (1980) M ran 23-35% below their averages.", "Yes")
  } else c("Derived", then_m, "Changes with the growth scenario.", "Yes")
  r[[6]] <- row(k, "Natural mortality M", p$nat_mort, "per year (instantaneous)", m_src[1], m_src[2], m_src[3], m_src[4])

  # Recruitment CV
  cv_src <- switch(k,
    white_crappie = c("Derived", "Allen and Pine 2000", "Mean recruitment CV of 82% across 14 White Crappie populations, rounded to 0.8 (also used by Smith et al. 2025).", "Yes"),
    black_crappie = c("Borrowed", "Allen and Pine 2000 (White Crappie)", "White Crappie value applied to Black Crappie.", "Yes"),
    walleye = c("Derived", "Isermann 2007, Table 2", "Recruitment CV averaged 112% across 20 Walleye populations, rounded to 1.1.", "Yes"),
    lmb_north = , lmb_south = , smb = c("Reported", "Beamesderfer and North 1995", "Recruitment SD of 50% of the mean in their variable-recruitment runs. Allen and Pine 2000 report a mean of 66% for 13 Largemouth Bass populations.", "Yes"),
    c("Assumption", "None", "No source found for this species; variable recruitment needs a value.", "n/a"))
  r[[7]] <- row(k, "Recruitment CV", p$rec_cv, "CV", cv_src[1], cv_src[2], cv_src[3], cv_src[4])

  # Maximum age
  amax_src <- switch(k,
    white_crappie = c("Reported", "Smith et al. 2025, Table 1", "Ages 1 to 8 modeled.", "Yes"),
    black_crappie = c("Borrowed", "Smith et al. 2025, Table 1 (White Crappie)", "", "Yes"),
    walleye = c("Derived", "Bozek et al. 2011, Figure 7.8A",
                sprintf("Median maximum age of the %d populations drawn in the figure (%d in the caption) is %.1f years (range %d to %d), rounded to %d. Ages were read from the figure's vector drawing (analysis/release-max-age).",
                        nrow(bz), 135, median(bz$max_age_yr), min(bz$max_age_yr), max(bz$max_age_yr), p$amax), "Yes"),
    lmb_north = , smb = c("Reported", "Beamesderfer and North 1995, Table 1", "Their simulations ran to age 15.", "Yes"),
    lmb_south = c("Assumption", "None", "Shorter than the northern 15: we assumed a shorter lifespan in warmer conditions.", "n/a"),
    blue_catfish = c("Reported", "Hilling et al. 2018", "Oldest of 9,650 otolith-aged fish in Virginia tidal rivers.", "Yes"),
    channel_catfish = c("Assumption", "None", "Placeholder until a source is found.", "n/a"),
    c("Assumption", "None", "No source found.", "n/a"))
  r[[8]] <- row(k, "Maximum age", p$amax, "years", amax_src[1], amax_src[2], amax_src[3], amax_src[4])

  # Capture
  cap_src <- switch(k,
    white_crappie = c("Reported", "Smith et al. 2025, Table 1", "", "Yes"),
    black_crappie = c("Borrowed", "Smith et al. 2025, Table 1 (White Crappie)", "", "Yes"),
    walleye = c("Reported", "Allen et al. 2013, Table 1", "", "Yes"),
    lmb_north = , lmb_south = c("Reported", "Allen et al. 2008", "200-mm capture length in their model.", "Yes"),
    smb = c("Borrowed", "Allen et al. 2008 (Largemouth Bass)", "", "Yes"),
    c("Assumption", "None", "No source found.", "n/a"))
  r[[9]] <- row(k, "50% capture length", p$capsize, "mm", cap_src[1], cap_src[2], cap_src[3], cap_src[4])
  r[[10]] <- row(k, "Capture spread", 10, "% of 50% capture length",
                 if (k == "walleye") "Reported" else "Borrowed", "Allen et al. 2013, Table 1",
                 "r = 10% of the 50% capture length (17.5 at 175 mm and 30 at 300 mm in their table).", "Yes")

  # Dome
  dome_src <- switch(k,
    white_crappie = , black_crappie = c("Derived", "Miranda and Dorr 2000, Table 2 logistic fits",
      "Return rate is 99% of peak at about 298 (White) and 307 mm (Black) and 50% at 347 and 369 mm; one rounded shape for both crappies.", "Yes"),
    walleye = c("Derived", "Serns and Kempinger 1981, Table 3",
      "Exploitation peaked at 381-431 mm, then 81% of peak at 432-507 mm and 65% at 508+ mm; the 50% length is extrapolated beyond the data.", "Yes"),
    lmb_north = , lmb_south = c("Assumption", "Kerns et al. 2015 (no dome); Allen et al. 2008 citing Henry 2003",
      "Dome off: capture did not differ between 350-500-mm and longer bass. Lengths are a placeholder (memorable length to L-infinity) if turned on.", "Yes"),
    channel_catfish = c("Assumption", "None", "Dome off; placeholder. Memorable length exceeds L-infinity, so 50% is 1.2 times memorable length.", "n/a"),
    c("Assumption", "None", "Dome off; placeholder (memorable length to L-infinity).", "n/a"))
  r[[11]] <- row(k, "Dome on", as.integer(isTRUE(p$dome_on)), "1 = on", dome_src[1], dome_src[2], dome_src[3], dome_src[4])
  r[[12]] <- row(k, "Dome decline begins", p$dome_start, "mm", dome_src[1], dome_src[2], dome_src[3], dome_src[4])
  r[[13]] <- row(k, "Dome 50% length", p$dome_half, "mm", dome_src[1], dome_src[2], dome_src[3], dome_src[4])

  # Fecundity
  fec <- switch(k,
    white_crappie = list(c("Derived", "Bunnell et al. 2005", "F = 0.048 L^4.30 (L in cm); 4.30 / 3.375 = 1.27.", "Yes"),
                         c("Derived", "Bunnell et al. 2005", "Mean of 0.048 L^4.30 / W^1.27 over 180-350 mm (228,719).", "Yes")),
    black_crappie = list(c("Borrowed", "Bunnell et al. 2005 (White Crappie)", "4.30 / 3.345 = 1.29 with the Black Crappie weight-length.", "Yes"),
                         c("Borrowed", "Bunnell et al. 2005 (White Crappie)", "Mean of 0.048 L^4.30 / W^1.29 over 180-350 mm (289,816).", "Yes")),
    walleye = list(c("Derived", "Serns 1982, Table 4; Reid 1985; Miller and Erb 2019, Table 2", "Median of 9 study-year exponents (0.947); linear fits converted to local slopes at 1 kg.", "Yes"),
                   c("Derived", "Colby et al. 1979 compilation, Wolfert 1969, Serns 1982, and others (analysis/fecundity-maturity)", "Median of 21 population values (57,560 eggs/kg). Mixes mean eggs/kg with eggs at 1 kg. Serns 1982 values and the Colby et al. 1979 Table III values checked.", "Yes")),
    lmb_north = list(c("Derived", "Kelley 1962; Brown and Maceina 2002; Laarman and Schneider 1985", "Median of 0.86, 1.01, 0.93, and 1.06; Brown and Maceina values from their predicted eggs at 2 and 3 kg.", "Yes"),
                     c("Derived", "Kelley 1962; Laarman and Schneider 1985", "Median of 29,232 and 66,139 eggs/kg.", "Yes")),
    lmb_south = list(c("Derived", "Kelley 1962; Brown and Maceina 2002; Laarman and Schneider 1985", "Same exponent as the northern preset.", "Yes"),
                     c("Derived", "Brown and Maceina 2002", "29,100 eggs at 2 kg and 43,800 at 3 kg, about 14,600 per kg.", "Yes")),
    smb = list(c("Derived", "Latta 1975 (Clady 1970 egg counts); Hubert 1976, Table 1", "Median of 0.81 (2.5913 / 3.200) and 1.105 (log-log refit of Hubert's 33 fish).", "Yes"),
               c("Derived", "Latta 1975; Hubert 1976", "Median of Clady's equation at 12 in (11,842 per kg) and Hubert's 9,394.", "Yes")),
    channel_catfish = list(c("Derived", "Helm 1975", "Ova = 5,238 + 3,356 W (lb), 277 fish: power exponent 0.61 over 0.55-12.5 lb; FishBase Monongahela River length exponent gives 0.69; median 0.65.", "Yes"),
                           c("Reported", "Helm 1975", "Reported mean of 6,088 ova per lb (13,422 per kg).", "Yes")),
    blue_catfish = list(c("Borrowed", "Helm 1975 (Channel Catfish)", "No Blue Catfish fecundity-size exponent found.", "Yes"),
                        c("Reported", "Nepal and Fabrizio 2021", "Mean relative fecundity 8,863 eggs/kg (299 females), applied at 1 kg.", "Yes")))
  r[[14]] <- row(k, "Fecundity exponent", p$fec_exp, "on weight", fec[[1]][1], fec[[1]][2], fec[[1]][3], fec[[1]][4])
  r[[15]] <- row(k, "Eggs per kg", p$eggs_per_kg, "eggs at 1 kg", fec[[2]][1], fec[[2]][2], fec[[2]][3], fec[[2]][4])
  r[[16]] <- row(k, "Female fraction", p$female_frac, "proportion", "Assumption", "None", "1:1 sex ratio.", "n/a")

  # Maturity
  mat <- switch(k,
    white_crappie = list(c("Derived", "Bunnell et al. 2005; Meyer et al. 2021; Hammers and Miranda 1991", "All spring fish 18 cm or longer mature (Bunnell); 179-mm spawner cutoff (Meyer); 175 mm (Hammers and Miranda).", "Yes"),
                         c("Reported", "Smith et al. 2025, Table 1", "", "Yes")),
    black_crappie = list(c("Borrowed", "Bunnell et al. 2005; Meyer et al. 2021; Hammers and Miranda 1991 (White Crappie)", "No better Black Crappie data.", "Yes"),
                         c("Borrowed", "Smith et al. 2025, Table 1 (White Crappie)", "", "Yes")),
    walleye = list(c("Reported", "Bozek et al. 2011, Figure 7.6", "Mean female L50 of the compiled populations.", "Yes"),
                   c("Derived", "Cross-species ratio", "0.136 x L50, the median SD/L50 of species with published ogives; no Walleye slope found.", "n/a")),
    lmb_north = , lmb_south = list(c("Derived", "Feltz 2015; Laarman and Schneider 1985, Table 1", "Feltz 227 and 235 mm (Alabama); Laarman and Schneider about 219 mm for age-2 females.", "Yes"),
                                   c("Derived", "Feltz 2015, Figure 14", "Mean of logistic slopes h = 0.018 and 0.029; SD = 1.814 / h.", "Yes")),
    smb = list(c("Derived", "Lake Nipissing 2020 report (Morgan), Table 5; Latta 1957", "Median of Lake Nipissing 294 and Latta 1957 about 318 mm. Not used: St. Marys River 270 mm in FishBase, because the report (Chong et al. 2015) prints no 50% length; it says the size at 50% maturity was difficult to determine (Table 11).", "Yes"),
               c("Derived", "Lake Nipissing 2020 report, Table 5", "10% and 90% of females mature at 268 and 319 mm.", "Yes")),
    channel_catfish = list(c("Reported", "Perry and Carver 1972", "50% mature at 11.35 in from proportion mature = -0.8463 + 0.1186 TL (in).", "Yes"),
                           c("Derived", "Perry and Carver 1972", "10% and 90% mature at 203 and 374 mm.", "Yes")),
    blue_catfish = list(c("Derived", "Perry and Carver 1977; Hale and Timmons 1988", "Median of 489 mm (Louisiana, 1,255 females) and 661 mm (Kentucky Lake, 241 females).", "Yes"),
                        c("Derived", "Hale and Timmons 1988", "Their polynomial puts 10% and 90% mature at 501 and 731 mm.", "Yes")))
  r[[17]] <- row(k, "Maturity L50", p$mat_size, "mm", mat[[1]][1], mat[[1]][2], mat[[1]][3], mat[[1]][4])
  r[[18]] <- row(k, "Maturity SD", p$mat_sd, "mm", mat[[2]][1], mat[[2]][2], mat[[2]][3], mat[[2]][4])

  # Voluntary release of legal fish
  tp <- if (k %in% names(tpwd_group)) tpwd(k)
  tp_txt <- if (!is.null(tp)) sprintf("%d TPWD creel surveys from %d reservoirs (analysis/release-max-age)", tp$n_creels, tp$n_reservoirs)
  tp_med <- if (!is.null(tp)) sprintf("Each reservoir's median percent of legal fish released, then the median across reservoirs: %.1f%%, rounded to the app's 5%% steps.", tp$median_pct)
  rel <- switch(k,
    white_crappie = , black_crappie = c("Derived", tp_txt, tp_med, "Yes"),
    walleye = c("Borrowed", "Crappie value (TPWD creel surveys); Fayram 2003; Gaeta et al. 2013",
                sprintf("No published legal release rate found, so Walleye borrows the conservative crappie value from another harvest-oriented fishery; Walleye are kept as food fish (Fayram; Gaeta et al.). Not used: the one Texas reservoir with Walleye creel tables found (Lake Meredith, median %.0f%% over %d surveys) does not reflect Walleye across their range.", tp$median_pct, tp$n_creels), "Yes"),
    lmb_north = , lmb_south = c("Derived", "Myers et al. 2008", "Legal release since 1998: 0.43-0.58 (Toledo Bend) and 0.77-0.81 (Sam Rayburn); above 0.90 at slot-limit lakes. 0.90 is the high-release scenario.", "Yes"),
    smb = c("Borrowed", "Myers et al. 2008 (Largemouth Bass)",
            sprintf("Largemouth Bass value. Not used: the one Texas Smallmouth Bass creel table found (Belton, %d survey) had %.0f%% released.", tp$n_creels, tp$median_pct), "Yes"),
    channel_catfish = , blue_catfish = c("Derived", tp_txt, paste(tp_med, "Tables for all catfishes count for both species."), "Yes"))
  r[[19]] <- row(k, "Voluntary release (legal fish)", p$release_legal, "proportion", rel[1], rel[2], rel[3], rel[4])
  if (!is.null(tp)) r[[19]]$Link <- paste(c(if (nzchar(r[[19]]$Link)) r[[19]]$Link, tpwd_links(k)), collapse = "; ")

  u0 <- switch(k,
    white_crappie = , black_crappie = c("Reported", "Smith et al. 2025, Table 1", "Low exploitation scenario (34%).", "Yes"),
    walleye = c("Derived", "scripts/walleye_sim.R low scenario", "Exploitation U = 0.15; U0 = U / (1 - release) = 0.15 / (1 - 0.10) = 0.167.", "n/a"),
    lmb_north = , lmb_south = c("Derived", "scripts/lmb_sim.R low scenario", "Exploitation U = 0.10; U0 = 0.10 / (1 - 0.55) = 0.222.", "n/a"),
    smb = c("Borrowed", "Largemouth Bass value", "", "n/a"),
    c("Borrowed", "Walleye low scenario (exploitation U = 0.15)",
      sprintf("U0 = 0.15 / (1 - %.2f) = %.3f, rounded to %.2f.", p$release_legal, 0.15 / (1 - p$release_legal), p$exploitation), "n/a"))
  r[[22]] <- row(k, "Capture rate U0", p$exploitation, "proportion", u0[1], u0[2], u0[3], u0[4])
  dm <- switch(k,
    white_crappie = , black_crappie = c("Reported", "Muoneke 1992, Table 1", "4 of 43 White Crappie died within 72 h (9.3%).", "Yes"),
    walleye = c("Assumption", "Payer et al. 1989; Reeves and Bruesewitz 2007", "Within their 0 to 16% (Payer: 5% overall, 10% leeches, 0% lures; Reeves and Bruesewitz: 0% May to 12.2% July-August).", "Yes"),
    lmb_north = , lmb_south = , smb = c("Reported", "Muoneke and Childress 1994, as cited in Sylvia et al. 2021", "Low end of 5-10% for non-tournament black bass.", "Yes"),
    c("Borrowed", "Walleye value (Payer et al. 1989; Reeves and Bruesewitz 2007)", "", "n/a"))
  r[[23]] <- row(k, "Discard mortality", p$dismort, "proportion of released fish", dm[1], dm[2], dm[3], dm[4])

  # Minimum length (set by species where the preset has one)
  mll <- switch(k,
    white_crappie = , black_crappie = c("Reported", "Driscoll and Ashe 2023, Table 3; Allen and Pine 2000",
      "10-inch minimum for White and Black Crappie at all nine TPWD creel reservoirs; Allen and Pine modeled 254 mm for White Crappie.", "Yes"),
    walleye = c("Reported", "Fayram 2003; Isermann 2007, Table 1",
      "15 in (381 mm): Fayram's northern Wisconsin lakes with a 15-in minimum; Isermann's Lac Qui Parle limit.", "Yes"),
    lmb_north = , lmb_south = c("Reported", "Allen and Pine 2000; Driscoll and Ashe 2023, Table 3",
      "14 in (356 mm): one of the limits Allen and Pine modeled; the Largemouth Bass limit at 8 of 9 TPWD creel reservoirs.", "Yes"),
    smb = c("Reported", "Tibbs and Baird 2023, Table 2",
      "14-inch minimum for Largemouth and Smallmouth Bass (Belton; also Possum Kingdom, Whitney, and Meredith).", "Yes"),
    channel_catfish = c("Reported", "Helm 1975", "13-inch (330 mm) legal size limit for upper Mississippi River Channel Catfish. Most TPWD creel reservoirs have no catfish minimum.", "Yes"),
    blue_catfish = c("Borrowed", "Helm 1975 (Channel Catfish)", "Channel Catfish value; no Blue Catfish minimum found.", "n/a"))
  r[[20]] <- row(k, "Minimum harvest length", p$harvlim, "mm", mll[1], mll[2], mll[3], mll[4])
  # Length categories
  r[[21]] <- row(k, "Stock, quality, preferred, memorable, trophy",
                 0, "mm", "Reported", "Gabelhouse 1984, through FSA::psdVal()", "", "Yes")
  r[[21]]$Default <- paste(unlist(p[c("stock_size", "quality_size", "preferred_size", "memorable_size", "trophy_size")]), collapse = ", ")
  out[[k]] <- do.call(rbind, r)
}

shared <- data.frame(
  Species = "All species (app starting values, not reset by species)",
  Parameter = c("Minimum harvest length", "Unfished recruitment R0", "Growth CV"),
  Default = c(app_start$harvlim, app_start$R0, app_start$growth_cv),
  Units = c("mm", "age-1 fish", "CV of length at age"),
  Basis = c("Reported", "Reported", "Derived"),
  Source = c("Smith et al. 2025, Table 1", "Smith et al. 2025, Table 1", "Texas crappie length-at-age data (D. Smith, unpublished)"),
  Notes = c("254 mm (10 in), the Texas statewide crappie limit modeled by Smith et al. 2025; each species preset loads its own.",
            "Population scale only.", "Unpublished, so not checked here."),
  Checked = c("Yes", "Yes", "n/a"), stringsAsFactors = FALSE)
shared$Link <- vapply(shared$Source, link_for, "")

tab <- rbind(shared, do.call(rbind, out))
rownames(tab) <- NULL
write.csv(tab, "analysis/defaults_sources.csv", row.names = FALSE)
cat(nrow(tab), "rows written to analysis/defaults_sources.csv\n")
print(table(tab$Basis))
print(table(tab$Checked))
nolink <- unique(tab$Source[!nzchar(tab$Link) & tab$Source != "None"])
if (length(nolink)) cat("Sources with no link:\n", paste0("  ", nolink, "\n"), sep = "")
