# scripts/supplementary_figures.R
#
# Supplementary figures: line figures (SPR, YPR, MPR and TPR against U by
# growth) for the main results and every sensitivity run, and the two
# manuscript violin figures (scripts/manuscript_figures.R) for every
# sensitivity run, with one row for each species in that run. Run from the
# repo root after the simulation scripts and scripts/sensitivity_runs.R.
#
# Inputs:
#   scripts/crappie_sim_results_dome.rds, scripts/walleye_sim_results_dome.rds,
#   scripts/lmb_sim_results.rds      main results (growth CV 0.10 and 0.20 rows)
#   scripts/crappie_sim_results.rds, scripts/walleye_sim_results.rds
#                                    no-dome runs
#   scripts/sensitivity_results.rds  fixed M, fecundity exponent 1.0, Walleye
#                                    dome 560-620 mm, largemouth bass dome
#
# Outputs (folder "supp figures"):
#   main_line_<species>.png             main results (growth CV 0.15): SPR,
#                                       YPR, MPR and TPR against U by growth
#   <sensitivity>_line_<species>.png    the same for each sensitivity run
#   <sensitivity>_spr_ypr.png           SPR and YPR violins at moderate growth,
#   <sensitivity>_mpr_tpr.png           and MPR and TPR, one row per species
#                                       (Fixed M: slow and fast growth, with
#                                       _slow or _fast added, since moderate
#                                       growth is the main run)
#   figure_index.csv                    one row per figure, for captions

source("scripts/figure_functions.R")

supp_dir <- "supp figures"
dir.create(supp_dir, showWarnings = FALSE)

# File-name slug for each sensitivity run.
slug <- function(x) gsub("[^a-z0-9]+", "_", tolower(x))

index <- list()

# Line figure for one species in one run, recorded in the index.
save_line <- function(df, species_key, sensitivity) {
  cfg <- species_figs[[species_key]]
  df  <- mutate(df, scenario = short_scenario(scenario))
  f   <- sprintf("%s_line_%s.png", slug(sensitivity), cfg$tag)
  ggsave(file.path(supp_dir, f), make_line_figure(df, cfg$scen_levels),
         width = cfg$line_size[1], height = cfg$line_size[2], dpi = 300)
  index[[length(index) + 1]] <<- data.frame(
    file = f, species = species_name[[species_key]], sensitivity = sensitivity,
    figure = "line", growth = paste(sort(unique(df$growth_preset)), collapse = ", "))
  cat(sprintf("  %-24s %-16s line\n", sensitivity, species_name[[species_key]]))
}

# The two violin figures for one run (SPR and YPR; MPR and TPR) at each
# growth rate in `growths`, one row per species in `results` (a named list of
# per-replicate results by species key), recorded in the index.
save_violins <- function(results, sensitivity, growths = "moderate") {
  results <- lapply(results, \(d) mutate(d, scenario = short_scenario(scenario)))
  # Species in manuscript order
  results <- results[intersect(c("lmb_south", "walleye", "white_crappie"), names(results))]
  for (g in growths) for (metrics in list(c("SPR", "YPR"), c("MPR", "TPR"))) {
    f <- sprintf("%s_%s%s.png", slug(sensitivity), tolower(paste(metrics, collapse = "_")),
                 if (length(growths) > 1) paste0("_", g) else "")
    ggsave(file.path(supp_dir, f), make_violin_figure(results, metrics, growth = g),
           width = 10, height = violin_height(length(results)), dpi = 300)
    index[[length(index) + 1]] <<- data.frame(
      file = f, species = paste(species_name[names(results)], collapse = ", "),
      sensitivity = sensitivity,
      figure = paste("violin", paste(metrics, collapse = " and ")), growth = g)
  }
  cat(sprintf("  %-24s %-16s violins\n", sensitivity,
              paste(species_name[names(results)], collapse = ", ")))
}

# ── Main results: line figures (growth CV 0.15), then growth CV 0.10 and
#    0.20. The main violin figures are manuscript Figures 1 and 2. ─────────
main_files <- c(lmb_south     = "scripts/lmb_sim_results.rds",
                walleye       = "scripts/walleye_sim_results_dome.rds",
                white_crappie = "scripts/crappie_sim_results_dome.rds")
main <- lapply(main_files, read_results)
for (sp in names(main)) save_line(filter(main[[sp]], growth_cv == 0.15), sp, "Main")
for (cv in c(0.10, 0.20)) {
  run <- sprintf("Growth CV %.2f", cv)
  by_cv <- lapply(main, \(d) filter(d, growth_cv == cv))
  for (sp in names(by_cv)) save_line(by_cv[[sp]], sp, run)
  save_violins(by_cv, run)
}
rm(main, by_cv)

# ── No dome (crappie and Walleye, growth CV 0.15) ───────────────────────────
nodome <- list(
  white_crappie = filter(read_results("scripts/crappie_sim_results.rds"), growth_cv == 0.15),
  walleye       = filter(read_results("scripts/walleye_sim_results.rds"), growth_cv == 0.15))
for (sp in names(nodome)) save_line(nodome[[sp]], sp, "No dome")
save_violins(nodome, "No dome")
rm(nodome)

# ── Runs from sensitivity_runs.R ─────────────────────────────────────────────
sens <- read_results("scripts/sensitivity_results.rds")
for (s in unique(sens$sensitivity)) {
  run <- split(filter(sens, sensitivity == s), ~ species)
  run <- run[unique(sens$species[sens$sensitivity == s])]
  for (sp in names(run)) save_line(run[[sp]], sp, s)
  # Fixed M leaves moderate growth unchanged, so its violins are slow and fast
  save_violins(run, s, growths = if (s == "Fixed M") c("slow", "fast") else "moderate")
}

write.csv(bind_rows(index), file.path(supp_dir, "figure_index.csv"), row.names = FALSE)
cat(sprintf("Saved %d figures and figure_index.csv to '%s'\n", length(index), supp_dir))
