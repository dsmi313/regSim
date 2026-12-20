# analysis/rfams-smith-comparison/smith_comparison.R
#
# Why Smith et al. (2025) found the 254-mm White Crappie minimum safe at high
# exploitation and the regSim manuscript does not (mean SPR 25.5% at U = 70%,
# moderate growth). Three parts, each printed and saved:
#
#   1. smith_ladder.csv: Smith et al.'s published model (Rcode in
#      github.com/dsmi313/Age-Structured-Models-LIS-Paper, re-coded here line
#      for line) with one change at a time toward regSim. 2,000 replicates each.
#   2. regsim_ladder.csv: regSim (deterministic, recruitment fixed at its mean)
#      from the manuscript's setup, one change at a time toward Smith et al.
#   3. reconcile.csv: both models with every input matched; they agree once
#      Smith et al.'s model counts eggs after the year's harvest, as regSim does.
#
# Runs top to bottom in about a minute.

# Work from the regSim folder: stay there if R is already in it, otherwise go
# to Shiny/regSim in this computer's OneDrive folder (same rule as scripts/).
local({
  if (!file.exists("scripts/sim_setup.R")) {
    dir <- file.path(Sys.getenv("OneDrive", file.path(Sys.getenv("USERPROFILE"), "OneDrive")),
                     "Shiny", "regSim")
    if (!dir.exists(dir))
      stop("Can't find the regSim folder. Open R in it, or put it at ", dir)
    setwd(dir)
  }
})
out <- "analysis/rfams-smith-comparison/output"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

suppressMessages(library(regSim))
set.seed(2025)

# Part 1: Smith et al.'s model
# Same equations as Smith et al.'s Rcode: ages 1-8, M = K, capture at 204 mm and
# harvest at the limit with logistic SD 1% of the length, capture = U + 0.1,
# discard mortality 9%, eggs proxied by weight above the weight at a maturity
# length drawn from Normal(200, 20) once per run, recruitment Ro x lognormal
# (meanlog 0, sdlog 0.8), SPR averaged over years 50-100.
nsim <- 2000; Ymax <- 100; Amax <- 8
alfa <- 2.40991e-6; bet <- 3.38; Ro <- 10000
grow <- list(slow = c(Linf = 333, t0 = 0.174, K = 0.325),
             moderate = c(Linf = 353, t0 = 0.197, K = 0.374),
             fast = c(Linf = 356, t0 = -0.056, K = 0.691))
regsim_M <- c(slow = 0.570, moderate = 0.620, fast = 0.967)        # manuscript line 57
# regSim's crappie dome (R/species_presets.R): 99% of peak capture at 300 mm, 50% at 360 mm
regsim_dome <- function(L) 1 / (1 + exp((L - 360) / ((360 - 300) / log(99))))

smith_model <- function(U, growth = "moderate", M = NULL, rec_mean1 = FALSE,
                        fec = "smith", dome = FALSE, spawn_after = FALSE, limit = 254) {
  g <- grow[[growth]]; Age <- 1:Amax
  if (is.null(M)) M <- g[["K"]]
  TL <- g[["Linf"]] * (1 - exp(-g[["K"]] * (Age - g[["t0"]])))
  Wt <- alfa * TL^bet / 1000
  Vulcap <- 1 / (1 + exp(-(TL - 204) / (204 * 0.01)))
  if (dome) Vulcap <- Vulcap * regsim_dome(TL)
  Vulharv <- 1 / (1 + exp(-(TL - limit) / (limit * 0.01)))
  So <- exp(-M); D <- 0.09
  sf <- (1 - (Vulcap * (U + 0.1) - Vulharv * U) * D) * (1 - Vulharv * U)   # survival from fishing
  N1 <- Ro * So^(Age - 1)
  spr <- numeric(nsim)
  for (k in 1:nsim) {
    Fec <- if (fec == "smith") pmax(Wt - alfa * rnorm(1, 200, 20)^bet / 1000, 0) else pnorm((TL - 180) / 20) * Wt^1.27
    eps <- rlnorm(Ymax, if (rec_mean1) -0.8^2 / 2 else 0, 0.8)
    N <- matrix(NA, Ymax, Amax); N[1, ] <- N1; SPRt <- rep(NA, Ymax)
    for (i in 2:Ymax) {
      N[i, 1] <- Ro * eps[i - 1]
      N[i, 2:Amax] <- N[i - 1, 1:(Amax - 1)] * So * sf[1:(Amax - 1)]
      SPRt[i] <- sum(N[i, ] * (if (spawn_after) sf else 1) * Fec) / sum(N1 * Fec)
    }
    spr[k] <- mean(SPRt[50:Ymax])
  }
  c(mean_SPR = round(100 * mean(spr), 1), pct_runs_below_30 = round(100 * mean(spr < 0.30), 1))
}

smith_steps <- list(
  "S0. Smith et al. code as published"                          = list(),
  "S1. + recruitment that averages 1 (the code's averages 1.38)" = list(rec_mean1 = TRUE),
  "S2. + eggs counted after the year's harvest, as in regSim"    = list(rec_mean1 = TRUE, spawn_after = TRUE),
  "S3. + regSim natural mortality (constant)"                    = list(rec_mean1 = TRUE, spawn_after = TRUE, M = "regsim"),
  "S4. + regSim maturity and fecundity"                          = list(rec_mean1 = TRUE, spawn_after = TRUE, M = "regsim", fec = "regsim"),
  "S5. + regSim dome on capture"                                 = list(rec_mean1 = TRUE, spawn_after = TRUE, M = "regsim", fec = "regsim", dome = TRUE),
  "Only the dome added (S1 + dome)"                              = list(rec_mean1 = TRUE, dome = TRUE))
part1 <- list()
for (gr in names(grow)) for (U in c(0.70, 0.79)) for (s in names(smith_steps)) {
  a <- smith_steps[[s]]; if (identical(a$M, "regsim")) a$M <- regsim_M[[gr]]
  r <- do.call(smith_model, c(list(U = U, growth = gr), a))
  part1[[length(part1) + 1]] <- data.frame(growth = gr, U = U, step = s, t(r))
}
part1 <- do.call(rbind, part1)
write.csv(part1, file.path(out, "smith_ladder.csv"), row.names = FALSE)
options(width = 170)
cat("\nPart 1. Smith et al.'s model, one change at a time toward regSim (254-mm minimum)\n")
print(part1, row.names = FALSE)

# Part 2: regSim
sp <- get_species_preset("white_crappie")
regsim_spr <- function(growth = "moderate", Ueff = 0.70, release = 0.10, D = 0.09, M = NULL,
                       mort = "lorenzen", dome = TRUE, cap_spread = 0.10, cv = 0.15, bw = 10,
                       eggs = "regsim", limit = 254) {
  g <- get_growth_preset("white_crappie", growth); if (!is.null(M)) g$nat_mort <- M
  b <- make_length_bins(Linf = g$linf, bin_width = bw)
  gm <- make_growth_matrix(Linf = g$linf, vbk = g$vbk, t0 = g$t0, bin_midpoints = b$bin_midpoints,
                           length_bins = b$length_bins, growth_cv = cv, Amax = sp$amax)
  vc <- make_vulnerability_curves(bin_midpoints = b$bin_midpoints, Capsize = sp$capsize, cap_spread = cap_spread,
    dome_start = if (dome) sp$dome_start else NULL, dome_half = if (dome) sp$dome_half else NULL,
    Harvlim = limit, mat_size = sp$mat_size, memorable_size = sp$memorable_size, stock_size = sp$stock_size,
    trophy_size = sp$trophy_size, quality_size = sp$quality_size, preferred_size = sp$preferred_size,
    linf = g$linf, vbk = g$vbk, wl_a = sp$wl_a, wl_b = sp$wl_b, nat_mort = g$nat_mort, fec_exp = sp$fec_exp,
    mat_sd = sp$mat_sd, eggs_per_kg = sp$eggs_per_kg, female_frac = sp$female_frac, mort_method = mort,
    Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist)
  fec <- vc$Fec_bins
  if (eggs == "smith") fec <- pmax(vc$Wt_bins - sp$wl_a * 200^sp$wl_b / 1000, 0)   # weight above 200-mm weight
  out <- run_population_simulation(bin_midpoints = b$bin_midpoints, length_bins = b$length_bins,
    Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist, Vulcap_bins = vc$Vulcap_bins,
    Vulharv_bins = vc$Vulharv_bins, trophyvul_bins = vc$trophyvul_bins, Fec_bins = fec, Wt_bins = vc$Wt_bins,
    S_bins = vc$S_bins, Amax = sp$amax, Ymax = sp$ymax, Ro = 10000, rec_cv = 0, U = Ueff / (1 - release),
    DisMort = D, nsim = 1, release_legal = release, collect_full_output = FALSE)
  round(100 * out$sim_df$SPR, 1)
}
smithM <- c(slow = 0.325, moderate = 0.374, fast = 0.691)        # Smith et al.: M = K
regsim_steps <- list(
  "R0. Manuscript setup (Lorenzen M, dome, growth CV 0.15)"  = list(),
  "R1. + constant M (manuscript value)"                      = list(mort = "step"),
  "R2. + Smith et al.'s M (= K)"                             = list(mort = "step", M = "smith"),
  "R3. + no dome"                                            = list(mort = "step", M = "smith", dome = FALSE),
  "R4. + capture edge SD 1% (Smith et al.) instead of 10%"   = list(mort = "step", M = "smith", dome = FALSE, cap_spread = 0.01),
  "R5. + Smith et al.'s egg proxy"                           = list(mort = "step", M = "smith", dome = FALSE, cap_spread = 0.01, eggs = "smith"),
  "R6. + nearly no length spread (CV 0.01, 1-mm bins)"       = list(mort = "step", M = "smith", dome = FALSE, cap_spread = 0.01, eggs = "smith", cv = 0.01, bw = 1),
  "Only the dome removed"                                    = list(dome = FALSE))
part2 <- list()
for (gr in names(grow)) for (U in c(0.50, 0.70, 0.79)) for (s in names(regsim_steps)) {
  a <- regsim_steps[[s]]; if (identical(a$M, "smith")) a$M <- smithM[[gr]]
  part2[[length(part2) + 1]] <- data.frame(growth = gr, U = U, step = s,
                                           SPR = do.call(regsim_spr, c(list(growth = gr, Ueff = U), a)))
}
part2 <- do.call(rbind, part2)
write.csv(part2, file.path(out, "regsim_ladder.csv"), row.names = FALSE)
cat("\nPart 2. regSim (deterministic SPR, %), one change at a time toward Smith et al. (254-mm minimum)\n")
print(part2, row.names = FALSE)

# Part 3: reconcile
# Smith et al.'s model without recruitment noise, maturity fixed at 200 mm,
# against regSim's R6 row. Eggs counted before or after the year's harvest.
smith_det <- function(U, growth, spawn_after) {
  g <- grow[[growth]]; M <- g[["K"]]; Age <- 1:Amax
  TL <- g[["Linf"]] * (1 - exp(-g[["K"]] * (Age - g[["t0"]]))); Wt <- alfa * TL^bet / 1000
  Fec <- pmax(Wt - alfa * 200^bet / 1000, 0)
  Vc <- 1 / (1 + exp(-(TL - 204) / 2.04)); Vh <- 1 / (1 + exp(-(TL - 254) / 2.54))
  sf <- (1 - (Vc * (U + 0.1) - Vh * U) * 0.09) * (1 - Vh * U)
  N <- numeric(Amax); N[1] <- 1; N0 <- exp(-M * (Age - 1))
  for (j in 2:Amax) N[j] <- N[j - 1] * exp(-M) * sf[j - 1]
  round(100 * sum(N * (if (spawn_after) sf else 1) * Fec) / sum(N0 * Fec), 1)
}
part3 <- do.call(rbind, lapply(names(grow), function(gr) do.call(rbind, lapply(c(0.50, 0.70, 0.79), function(U)
  data.frame(growth = gr, U = U,
             smith_eggs_before_harvest = smith_det(U, gr, FALSE),
             smith_eggs_after_harvest  = smith_det(U, gr, TRUE),
             regsim_R6 = part2$SPR[part2$growth == gr & part2$U == U & startsWith(part2$step, "R6")])))))
write.csv(part3, file.path(out, "reconcile.csv"), row.names = FALSE)
cat("\nPart 3. Matched inputs: Smith et al.'s model vs regSim (SPR, %)\n")
print(part3, row.names = FALSE)
