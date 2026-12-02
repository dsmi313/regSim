# scripts/supplementary_figures.R
#
# Supplementary figures: line figures (SPR, YPR, MPR and TPR against U by
# growth) for the main results and every sensitivity run, and the same violin
# figures as the manuscript (scripts/manuscript_figures.R) for every
# sensitivity run. Run from the repo root after the simulation scripts and
# scripts/sensitivity_runs.R.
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
#   <sensitivity>_violin_<species>.png  SPR and YPR distributions at moderate
#                                       growth
#                                       (Fixed M: slow and fast growth, since
#                                       moderate growth is the main run)
#   figure_index.csv                    one row per figure, for captions

source("scripts/figure_functions.R")

supp_dir <- "supp figures"
dir.create(supp_dir, showWarnings = FALSE)

# File-name slug for each sensitivity run.
slug <- function(x) gsub("[^a-z0-9]+", "_", tolower(x))

index <- list()

# Makes the line figure and violin figure(s) for one species in one run and
# records them in the index. violin_growth = character(0) makes the line
# figure only.
save_supp <- function(df, species_key, sensitivity, violin_growth = "moderate") {
  cfg <- species_figs[[species_key]]
  df  <- mutate(df, scenario = short_scenario(scenario))

  f_line <- sprintf("%s_line_%s.png", slug(sensitivity), cfg$tag)
  ggsave(file.path(supp_dir, f_line),
         make_line_figure(df, cfg$scen_levels),
         width = cfg$line_size[1], height = cfg$line_size[2], dpi = 300)
  index[[length(index) + 1]] <<- data.frame(
    file = f_line, species = species_name[[species_key]], sensitivity = sensitivity,
    figure = "line", growth = paste(sort(unique(df$growth_preset)), collapse = ", "))

  for (g in violin_growth) {
    f_vio <- if (length(violin_growth) > 1)
      sprintf("%s_violin_%s_%s.png", slug(sensitivity), cfg$tag, g)
    else
      sprintf("%s_violin_%s.png", slug(sensitivity), cfg$tag)
    ggsave(file.path(supp_dir, f_vio),
           make_violin_figure(df, cfg$scen_levels, target_U = cfg$target_U,
                              ypr_from_zero = cfg$ypr_from_zero,
                              dot_size = cfg$dot_size, growth = g),
           width = cfg$violin_size[1], height = cfg$violin_size[2], dpi = 300)
    index[[length(index) + 1]] <<- data.frame(
      file = f_vio, species = species_name[[species_key]], sensitivity = sensitivity,
      figure = "violin", growth = g)
  }
  cat(sprintf("  %-24s %-16s done\n", sensitivity, species_name[[species_key]]))
}

# ── Main results: line figures (growth CV 0.15), then growth CV 0.10 and
#    0.20. The main violin figures are manuscript Figures 1-3. ──────────────
main_files <- c(lmb_south     = "scripts/lmb_sim_results.rds",
                walleye       = "scripts/walleye_sim_results_dome.rds",
                white_crappie = "scripts/crappie_sim_results_dome.rds")
for (sp in names(main_files)) {
  d <- read_results(main_files[[sp]])
  save_supp(filter(d, growth_cv == 0.15), sp, "Main", violin_growth = character(0))
  for (cv in c(0.10, 0.20))
    save_supp(filter(d, growth_cv == cv), sp, sprintf("Growth CV %.2f", cv))
}
rm(d)

# ── No dome (crappie and Walleye, growth CV 0.15) ───────────────────────────
save_supp(filter(read_results("scripts/crappie_sim_results.rds"), growth_cv == 0.15),
          "white_crappie", "No dome")
save_supp(filter(read_results("scripts/walleye_sim_results.rds"), growth_cv == 0.15),
          "walleye", "No dome")

# ── Runs from sensitivity_runs.R ─────────────────────────────────────────────
sens <- read_results("scripts/sensitivity_results.rds")
for (s in unique(sens$sensitivity)) {
  for (sp in unique(sens$species[sens$sensitivity == s])) {
    d <- filter(sens, sensitivity == s, species == sp)
    vg <- if (s == "Fixed M") c("slow", "fast") else "moderate"
    save_supp(d, sp, s, violin_growth = vg)
  }
}

write.csv(bind_rows(index), file.path(supp_dir, "figure_index.csv"), row.names = FALSE)
cat(sprintf("Saved %d figures and figure_index.csv to '%s'\n", length(index), supp_dir))
