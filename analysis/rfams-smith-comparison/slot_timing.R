# analysis/rfams-smith-comparison/slot_timing.R
#
# Why regSim and rFAMS differ most for slots. rFAMS lets a fish into and out of
# a slot the moment it reaches each limit. regSim checks length once a year, at
# the birthday, so a fish counts as in the slot for whole years. When the number
# of birthdays inside a slot is larger than the time rFAMS gives (in years),
# regSim yields more; when smaller, less. For the bass protected slot it also
# splits yield into fish below and above the slot.
# Runs top to bottom in a few seconds; writes output/slot_timing.csv.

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
summ <- if (file.exists(file.path(out, "rfams_full_summary.csv"))) read.csv(file.path(out, "rfams_full_summary.csv")) else NULL
slots <- list(walleye = list(hslot356_457 = c(356, 457), hslot406_559 = c(406, 559)),
              lmb_south = list(pslot305_508 = c(305, 508)))
rows <- list()
for (k in names(slots)) {
  sp <- get_species_preset(k)
  for (gr in c("slow", "moderate", "fast")) {
    g <- get_growth_preset(k, gr)
    age_at <- function(L) if (L >= g$linf) Inf else g$t0 - log(1 - L / g$linf) / g$vbk
    La <- g$linf * (1 - exp(-g$vbk * ((1:sp$amax) - g$t0)))
    for (nm in names(slots[[k]])) {
      sl <- slots[[k]][[nm]]
      t_in <- max(1, age_at(sl[1])); t_out <- min(sp$amax + 1, age_at(sl[2]))
      gap <- if (is.null(summ)) c(NA, NA) else unlist(summ[summ$species == k & summ$growth == gr & summ$regulation == nm, c("min_pct_1mm", "max_pct_1mm")])
      rows[[length(rows) + 1]] <- data.frame(species = k, growth = gr, slot = nm,
        years_in_slot_rFAMS = round(t_out - t_in, 2), birthdays_in_slot_regSim = sum(La >= sl[1] & La < sl[2]),
        regsim_vs_rfams_min_pct = round(gap[1], 1), regsim_vs_rfams_max_pct = round(gap[2], 1))
    }
  }
}
res <- do.call(rbind, rows)
write.csv(res, file.path(out, "slot_timing.csv"), row.names = FALSE)
options(width = 160)
cat("\nTime in slot: rFAMS (years) vs regSim (birthdays). Last two columns: regSim minus rFAMS yield, % (1-mm bins, from rfams_full_check.R)\n")
print(res, row.names = FALSE)

# Bass protected slot (305-508 mm), U = 0.5: yield from fish below and above the slot
sp <- get_species_preset("lmb_south"); U <- 0.5; F <- -log(1 - U)
zones <- do.call(rbind, lapply(c("slow", "moderate", "fast"), function(gr) {
  g <- get_growth_preset("lmb_south", gr); M <- g$nat_mort
  Lt <- function(t) g$linf * (1 - exp(-g$vbk * (t - g$t0))); Wf <- function(t) sp$wl_a * Lt(t)^sp$wl_b / 1000
  open <- function(L) L < 305 | L >= 508
  N <- 1; rb <- 0; ra <- 0                                  # regSim rules: birthday harvest and weight
  for (a in 1:sp$amax) { L <- Lt(a); y <- N * open(L) * U * Wf(a)
    if (L < 305) rb <- rb + y else ra <- ra + y; N <- N * (1 - open(L) * U) * exp(-M) }
  N <- 1; fb <- 0; fa <- 0; dt <- 0.001                     # rFAMS rules: all year, exact entry, growing weight
  for (t in seq(1, sp$amax + 1 - dt / 2, by = dt)) { tm <- t + dt / 2; L <- Lt(tm); Z <- M + F * open(L)
    y <- N * F * open(L) / Z * (1 - exp(-Z * dt)) * Wf(tm); if (L < 305) fb <- fb + y else fa <- fa + y; N <- N * exp(-Z * dt) }
  data.frame(growth = gr, below_regsim_rules = round(rb, 4), below_rfams_rules = round(fb, 4),
             above_regsim_rules = round(ra, 4), above_rfams_rules = round(fa, 4),
             length_age_1_2_3 = paste(round(Lt(1:3)), collapse = " "))
}))
write.csv(zones, file.path(out, "bass_protected_slot_zones.csv"), row.names = FALSE)
cat("\nBass protected slot, U = 0.5: yield per recruit (kg) from fish below and above the slot\n")
print(zones, row.names = FALSE)
