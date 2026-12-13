# scripts/check_figure_pipeline.R
#
# Quick check of the figure code and of the order in sim_everything.R, with
# small synthetic results (made-up numbers, not model output; nothing here is
# saved as a result). It renders the multispecies, violin and sensitivity
# figures to a temporary folder, checks that each bass release share is its
# own block, and checks that sim_everything.R makes the main figures right
# after the main simulations and before the sensitivity runs. Run from the
# regSim folder after installing regSim.

source("scripts/figure_functions.R")
set.seed(1)
out <- file.path(tempdir(), "figure-check")
dir.create(out, showWarnings = FALSE)

# Deterministic-style table: every block, regulation, growth rate and catch
# rate, with Ueff = U x (1 - release share)
syn <- bind_rows(lapply(seq_len(nrow(fig_blocks)), function(i) {
  b <- fig_blocks[i, ]; cfg <- species_figs[[b$species]]
  d <- expand.grid(scenario = cfg$scen_levels, growth_preset = growth_levels,
                   U = sort(unique(c(seq(0, 1, 0.05), cfg$catch_U))), stringsAsFactors = FALSE)
  k <- match(d$scenario, cfg$scen_levels)
  d$species <- b$species; d$release_legal <- b$release; d$Ueff <- d$U * (1 - b$release)
  d$SPR <- exp(-2.5 * d$Ueff * (1.2 - 0.1 * k)); d$YPR <- 0.1 * d$Ueff * exp(-d$Ueff) * (1 + 0.05 * k)
  d$MPR <- 10 * exp(-3 * d$Ueff / k); d$TPR <- 2 * exp(-4 * d$Ueff / k)
  d$PSD <- 0.5 - 0.2 * d$Ueff; d$DisMort <- 0.05
  d
}))
# Replicates at the catch rates of the stochastic runs
reps <- bind_rows(lapply(1:25, function(r)
  syn |> dplyr::filter(round(U, 10) %in% round(unlist(lapply(species_figs, `[[`, "catch_U")), 10)) |>
    mutate(SPR = SPR * exp(rnorm(n(), 0, 0.15)), YPR = YPR * exp(rnorm(n(), 0, 0.1)),
           MPR = MPR * exp(rnorm(n(), 0, 0.1)), TPR = TPR * exp(rnorm(n(), 0, 0.1)),
           PSD = PSD + rnorm(n(), 0, 0.02))))
stopifnot(nrow(blocks_in(syn)) == 4,
          all(block_rows(syn, "lmb_south", 0.90)$release_legal == 0.90),
          u_percent(0.1125) == "11.3%")

sens <- bind_rows(lapply(c("Main", "M_multiplier 0.75", "DD recruitment"), function(st)
  mutate(syn, setting = st, SPR = SPR * if (st == "Main") 1 else 0.9)))
probs <- bind_rows(lapply(c("Main", "M_multiplier 0.75"), function(st)
  mutate(spr_risk_prob(reps), setting = st)))
figs <- list(
  Fig1 = list(fig_inputs(), 11, 10.2),
  Fig2 = list(fig_tradeoff(syn), 7, 8.2),
  Fig4 = list(fig_change(syn), 9, 11),
  Fig7 = list(fig_spr_risk(reps), 9, spr_risk_height(reps)),
  FigS1 = c(list(make_violin_figure(dplyr::filter(reps, species == "lmb_south"), "lmb_south",
                                    c("SPR", "YPR"))), as.list(violin_size(3, 2, 2))),
  FigS3 = c(list(make_violin_figure(dplyr::filter(reps, species == "walleye"), "walleye",
                                    c("SPR", "YPR"))), as.list(violin_size(3, 2))),
  curves = list(fig_sensitivity_curves(sens, species = "lmb_south", release = 0.90), 11, 6),
  change = list(fig_sensitivity_change(sens, "M_multiplier 0.75"), 9, 10),
  risk   = list(fig_spr_risk_settings(probs), 11, 8.5),
  overview = list(fig_sensitivity_overview(sens), 12, 12))
for (f in names(figs))
  ggsave(file.path(out, paste0(f, ".png")), figs[[f]][[1]], width = figs[[f]][[2]],
         height = figs[[f]][[3]], dpi = 72, bg = "white", limitsize = FALSE)
cat("Rendered", length(figs), "figures to", out, "\n")

# Order in sim_everything.R, without running anything: the main figures come
# right after lmb_sim.R and before the sensitivity simulations, and the
# sensitivity figures come last, then the per-run supplementary figures. sim_everything.R skips scripts its log shows
# finished, so it reads an empty log here; otherwise a finished project would
# trace no simulations at all.
e <- new.env(parent = globalenv()); calls <- character()
old_log <- options(regsim.log = tempfile(fileext = ".log"))
e$source <- function(file, local = FALSE) {
  if (file == "scripts/sim_setup.R") {
    e$log_line <- function(...) invisible(NULL)
  } else calls <<- c(calls, paste(file, getOption("regsim.figure_stage", "simulation")))
}
invisible(capture.output(sys.source("scripts/sim_everything.R", envir = e)))
options(old_log)
main_pos <- which(calls == "scripts/ms_figures.R main")
stopifnot(length(main_pos) == 1L,
          main_pos == which(calls == "scripts/lmb_sim.R simulation") + 1L,
          main_pos < which(calls == "scripts/deterministic_sensitivity.R simulation"),
          length(which(calls == "scripts/lmb_sim.R simulation")) == 1L,
          identical(tail(calls, 2), c("scripts/ms_figures.R sensitivity",
                                      "scripts/supplementary_figures.R simulation")))
cat("sim_everything.R makes the main figures before the sensitivity runs.\n")
