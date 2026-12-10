test_that("get_species_preset returns NULL for custom / unknown species", {
  expect_null(get_species_preset("custom"))
  expect_null(get_species_preset("nonexistent_species"))
})

test_that("white crappie preset has correct biological parameters", {
  p <- get_species_preset("white_crappie")
  expect_equal(p$linf,     353)
  expect_equal(p$vbk,      0.374)
  expect_equal(p$t0,       0.197)
  expect_equal(p$nat_mort, 0.620)   # PaulyLNoT (FSA::metaM) from Linf and K
  expect_equal(p$amax,     8)
  expect_equal(p$rec_cv,   0.8)
  expect_equal(p$fec_exp,  1.27)
})

test_that("black bass use fixed species-median M (Beamesderfer & North 1995)", {
  # Not the growth-based PaulyLNoT M of the other species; M is independent of K here.
  expect_equal(get_species_preset("lmb_north")$nat_mort, 0.46)
  expect_equal(get_species_preset("lmb_south")$nat_mort, 0.46)
  expect_equal(get_species_preset("smb")$nat_mort, 0.43)
})

test_that("fecundity exponents and egg multipliers are the data-based values", {
  fec <- c(white_crappie = 1.27, black_crappie = 1.29, walleye = 0.95,
           lmb_north = 0.97, lmb_south = 0.97, smb = 0.96,
           channel_catfish = 0.65, blue_catfish = 0.65)
  eggs <- c(white_crappie = 228700, black_crappie = 289800, walleye = 57600,
            lmb_north = 47700, lmb_south = 14600, smb = 10600,
            channel_catfish = 13400, blue_catfish = 8900)
  msd <- c(white_crappie = 20, black_crappie = 20, walleye = 61,
           lmb_north = 82, lmb_south = 82, smb = 20,
           channel_catfish = 67, blue_catfish = 90)
  # L50: Smallmouth Bass is the median of Lake Nipissing (294) and Latta 1957 (318)
  l50 <- c(white_crappie = 180, black_crappie = 180, walleye = 451,
           lmb_north = 230, lmb_south = 230, smb = 306,
           channel_catfish = 288, blue_catfish = 575)
  # Minimum length limits from the literature (analysis/defaults_sources.R)
  mll <- c(white_crappie = 254, black_crappie = 254, walleye = 381,
           lmb_north = 356, lmb_south = 356, smb = 356,
           channel_catfish = 330, blue_catfish = 330)
  for (sp in names(fec)) {
    p <- get_species_preset(sp)
    expect_equal(p$fec_exp, fec[[sp]], info = sp)
    expect_equal(p$eggs_per_kg, eggs[[sp]], info = sp)
    expect_equal(p$female_frac, 0.5, info = sp)
    expect_equal(p$mat_sd, msd[[sp]], info = sp)
    expect_equal(p$mat_size, l50[[sp]], info = sp)
    expect_equal(p$harvlim, mll[[sp]], info = sp)
  }
})

test_that("ymax equals amax + 120 for all species", {
  species <- c("white_crappie", "black_crappie", "walleye",
               "lmb_north", "lmb_south", "smb", "channel_catfish", "blue_catfish")
  for (sp in species) {
    p <- get_species_preset(sp)
    expect_equal(p$ymax, p$amax + 120, info = sp)
  }
})

test_that("all species presets contain required fields", {
  required <- c("wl_a", "wl_b", "mat_size", "memorable_size", "stock_size",
                "quality_size", "preferred_size", "trophy_size", "linf", "vbk", "t0", "nat_mort",
                "rec_cv", "amax", "ymax", "capsize",
                "fec_exp", "eggs_per_kg", "female_frac", "mat_sd", "release_legal", "label")
  species <- c("white_crappie", "black_crappie", "walleye",
               "lmb_north", "lmb_south", "smb", "channel_catfish", "blue_catfish")
  for (sp in species) {
    p <- get_species_preset(sp)
    for (f in required) {
      expect_true(f %in% names(p), info = paste(sp, "missing:", f))
    }
  }
})

test_that("all numeric preset values are positive", {
  species <- c("white_crappie", "black_crappie", "walleye",
               "lmb_north", "lmb_south", "smb", "channel_catfish", "blue_catfish")
  skip_fields <- c("t0", "label", "release_legal")   # t0 can be negative; release can be 0
  for (sp in species) {
    p <- get_species_preset(sp)
    for (f in setdiff(names(p), skip_fields)) {
      if (is.numeric(p[[f]])) {
        expect_true(p[[f]] > 0, info = paste(sp, f, "should be positive"))
      }
    }
  }
})

test_that("stock, quality, preferred, memorable and trophy sizes are Gabelhouse (1984) metric lengths", {
  stock <- c(white_crappie = 130, black_crappie = 130, walleye = 250, lmb_north = 200, lmb_south = 200,
             smb = 180, channel_catfish = 280, blue_catfish = 300)
  quality <- c(white_crappie = 200, black_crappie = 200, walleye = 380, lmb_north = 300, lmb_south = 300,
               smb = 280, channel_catfish = 410, blue_catfish = 510)
  preferred <- c(white_crappie = 250, black_crappie = 250, walleye = 510, lmb_north = 380, lmb_south = 380,
                 smb = 350, channel_catfish = 610, blue_catfish = 760)
  memorable <- c(white_crappie = 300, black_crappie = 300, walleye = 630, lmb_north = 510, lmb_south = 510,
                 smb = 430, channel_catfish = 710, blue_catfish = 890)
  trophy <- c(white_crappie = 380, black_crappie = 380, walleye = 760, lmb_north = 630, lmb_south = 630,
              smb = 510, channel_catfish = 910, blue_catfish = 1140)
  for (sp in names(stock)) {
    p <- get_species_preset(sp)
    expect_equal(p$stock_size, stock[[sp]])
    expect_equal(p$quality_size, quality[[sp]])
    expect_equal(p$preferred_size, preferred[[sp]])
    expect_equal(p$memorable_size, memorable[[sp]])
    expect_equal(p$trophy_size, trophy[[sp]])
    expect_lt(p$stock_size, p$quality_size)
    expect_lt(p$quality_size, p$preferred_size)
    expect_lt(p$preferred_size, p$memorable_size)
    expect_lt(p$memorable_size, p$trophy_size)
  }
})

test_that("dome defaults are on for crappie and Walleye only and are ordered", {
  species <- c("white_crappie", "black_crappie", "walleye",
               "lmb_north", "lmb_south", "smb", "channel_catfish", "blue_catfish")
  on <- c("white_crappie", "black_crappie", "walleye")
  for (sp in species) {
    p <- get_species_preset(sp)
    expect_identical(p$dome_on, sp %in% on, info = sp)
    expect_gt(p$dome_half, p$dome_start)
  }
  expect_equal(get_species_preset("white_crappie")[c("dome_start", "dome_half")],
               list(dome_start = 300, dome_half = 360))
  expect_equal(get_species_preset("walleye")[c("dome_start", "dome_half")],
               list(dome_start = 430, dome_half = 600))
})

test_that("preset length categories come from FSA's PSDlit", {
  names_psd <- c(white_crappie = "White Crappie", black_crappie = "Black Crappie",
                 walleye = "Walleye", lmb_north = "Largemouth Bass", lmb_south = "Largemouth Bass",
                 smb = "Smallmouth Bass", channel_catfish = "Channel Catfish",
                 blue_catfish = "Blue Catfish")
  for (k in names(names_psd)) {
    v <- FSA::psdVal(names_psd[[k]], units = "mm", incl.zero = FALSE)
    p <- get_species_preset(k)
    expect_equal(unname(unlist(p[c("stock_size", "quality_size", "preferred_size",
                                   "memorable_size", "trophy_size")])),
                 unname(v[c("stock", "quality", "preferred", "memorable", "trophy")]), info = k)
  }
})

test_that("release defaults: crappie and Walleye 0.10, black bass 0.55, catfish from TPWD creels", {
  rel <- c(white_crappie = 0.10, black_crappie = 0.10, walleye = 0.10, lmb_north = 0.55,
           lmb_south = 0.55, smb = 0.55, channel_catfish = 0.25, blue_catfish = 0.05)
  for (sp in names(rel)) expect_equal(get_species_preset(sp)$release_legal, rel[[sp]], info = sp)
})

test_that("default U0 gives the low exploitation rate, and black bass use Kerns et al. (2015)", {
  U <- c(walleye = 0.15, channel_catfish = 0.15, blue_catfish = 0.15)
  for (sp in names(U)) {
    p <- get_species_preset(sp)
    expect_lt(abs(p$exploitation * (1 - p$release_legal) - U[[sp]]), 0.003, label = sp)
  }
  expect_equal(get_species_preset("white_crappie")$exploitation, 0.34)
  # Black bass: a capture rate near the 23% a year in central Florida (Kerns
  # et al. 2015, p. 687), not derived from the lmb_sim.R catch rates
  for (sp in c("lmb_north", "lmb_south", "smb"))
    expect_equal(get_species_preset(sp)$exploitation, 0.22, info = sp)
})

test_that("discard mortality defaults", {
  dm <- c(white_crappie = 0.09, black_crappie = 0.09, walleye = 0.10, lmb_north = 0.05,
          lmb_south = 0.05, smb = 0.05, channel_catfish = 0.10, blue_catfish = 0.10)
  for (sp in names(dm)) expect_equal(get_species_preset(sp)$dismort, dm[[sp]], info = sp)
})
