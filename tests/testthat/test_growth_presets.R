test_that("get_growth_preset returns NULL for unknown species or preset", {
  expect_null(get_growth_preset("custom", "moderate"))
  expect_null(get_growth_preset("nonexistent", "slow"))
  expect_null(get_growth_preset("white_crappie", "turbo"))
})

test_that("white crappie moderate matches the species default", {
  gp <- get_growth_preset("white_crappie", "moderate")
  expect_equal(gp$linf,     353)
  expect_equal(gp$vbk,      0.374)
  expect_equal(gp$t0,       0.197)
  expect_equal(gp$nat_mort, 0.620)
})

test_that("crappie, Walleye and catfish presets take M from FSA's PaulyLNoT", {
  # Then et al. (2015) modified Pauly length equation, Linf in cm, rounded to 0.001
  skip_if_not_installed("FSA")
  for (sp in c("white_crappie", "black_crappie", "walleye", "channel_catfish", "blue_catfish")) {
    for (pr in c("slow", "moderate", "fast")) {
      gp <- get_growth_preset(sp, pr)
      m <- FSA::metaM("PaulyLNoT", K = gp$vbk, Linf = gp$linf / 10, verbose = FALSE)$M
      expect_equal(gp$nat_mort, round(m, 3), info = paste(sp, pr))
      expect_equal(m, 4.118 * gp$vbk^0.73 * (gp$linf / 10)^-0.33, info = paste(sp, pr))
    }
  }
})

test_that("black bass presets use fixed species-median M (Beamesderfer & North 1995)", {
  # M is constant across growth scenarios and independent of K.
  fixed_m <- c(lmb_north = 0.46, lmb_south = 0.46, smb = 0.43)
  for (sp in names(fixed_m)) {
    for (pr in c("slow", "moderate", "fast")) {
      gp <- get_growth_preset(sp, pr)
      expect_equal(gp$nat_mort, unname(fixed_m[[sp]]), info = paste(sp, pr))
    }
  }
})

test_that("all presets return the four expected fields", {
  species <- c("white_crappie", "black_crappie", "walleye",
               "lmb_north", "lmb_south", "smb", "channel_catfish", "blue_catfish")
  for (sp in species) {
    for (pr in c("slow", "moderate", "fast")) {
      gp <- get_growth_preset(sp, pr)
      expect_named(gp, c("linf", "vbk", "t0", "nat_mort"), info = paste(sp, pr))
    }
  }
})

test_that("growth rate K increases from slow to fast within a species", {
  species <- c("white_crappie", "walleye", "lmb_north", "lmb_south", "smb",
               "channel_catfish", "blue_catfish")
  for (sp in species) {
    k_slow <- get_growth_preset(sp, "slow")$vbk
    k_fast <- get_growth_preset(sp, "fast")$vbk
    expect_gt(k_fast, k_slow)
  }
})

test_that("Largemouth Bass North and South presets match the growth pools", {
  # Values from inst/extdata/lmb_growth_presets.xlsx (Presets sheet)
  north <- list(slow = c(687, 0.143, -0.15), moderate = c(591, 0.185, 0.05),
                fast = c(556, 0.220, 0.18))
  south <- list(slow = c(666, 0.160, -0.75), moderate = c(619, 0.254, -0.33),
                fast = c(563, 0.280, -0.07))
  for (pr in names(north)) {
    gn <- get_growth_preset("lmb_north", pr)
    gs <- get_growth_preset("lmb_south", pr)
    expect_equal(c(gn$linf, gn$vbk, gn$t0), north[[pr]], info = paste("north", pr))
    expect_equal(c(gs$linf, gs$vbk, gs$t0), south[[pr]], info = paste("south", pr))
  }
  # Inverse pairing: Linf falls as K rises
  for (sp in c("lmb_north", "lmb_south")) {
    expect_gt(get_growth_preset(sp, "slow")$linf, get_growth_preset(sp, "fast")$linf)
  }
  # Southern fish grow faster than northern fish at every level
  for (pr in names(north)) {
    expect_gt(get_growth_preset("lmb_south", pr)$vbk, get_growth_preset("lmb_north", pr)$vbk)
  }
})

test_that("species-level Largemouth Bass growth equals the moderate preset", {
  for (sp in c("lmb_north", "lmb_south")) {
    p  <- get_species_preset(sp)
    gp <- get_growth_preset(sp, "moderate")
    expect_equal(c(p$linf, p$vbk, p$t0, p$nat_mort),
                 c(gp$linf, gp$vbk, gp$t0, gp$nat_mort), info = sp)
  }
  expect_null(get_species_preset("lmb"))
})

test_that("presets match inst/extdata/growth_defaults.csv", {
  # growth_defaults.csv is written by inst/extdata/growth_defaults.R from
  # growth_records.csv, so the presets stay traceable to the records.
  f <- system.file("extdata", "growth_defaults.csv", package = "regSim")
  skip_if(f == "", "growth_defaults.csv is not installed")
  d <- read.csv(f, stringsAsFactors = FALSE)
  expect_setequal(unique(d$species), c("white_crappie", "black_crappie", "walleye", "lmb_north",
                                       "lmb_south", "smb", "channel_catfish", "blue_catfish"))
  for (i in seq_len(nrow(d))) {
    gp <- get_growth_preset(d$species[i], d$scenario[i])
    expect_equal(c(gp$linf, gp$vbk, gp$t0, gp$nat_mort),
                 c(d$linf[i], d$vbk[i], d$t0[i], d$nat_mort[i]),
                 tolerance = 1e-9, info = paste(d$species[i], d$scenario[i]))
  }
})

test_that("species-level growth equals the moderate preset for every species", {
  for (sp in c("white_crappie", "black_crappie", "walleye", "lmb_north", "lmb_south",
               "smb", "channel_catfish", "blue_catfish")) {
    p  <- get_species_preset(sp)
    gp <- get_growth_preset(sp, "moderate")
    expect_equal(c(p$linf, p$vbk, p$t0, p$nat_mort),
                 c(gp$linf, gp$vbk, gp$t0, gp$nat_mort), info = sp)
  }
})

test_that("every species preset carries its moderate growth preset", {
  # The app sets the growth preset menu to Moderate when the species changes
  for (sp in c("white_crappie", "black_crappie", "walleye", "lmb_north", "lmb_south",
               "smb", "channel_catfish", "blue_catfish")) {
    p  <- get_species_preset(sp)
    gp <- get_growth_preset(sp, "moderate")
    for (nm in names(gp)) expect_equal(p[[nm]], gp[[nm]], info = paste(sp, nm))
  }
})
