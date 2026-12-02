# scripts/supplementary_figures.R
#
# Supplementary figures: line figures (SPR, YPR, MPR and TPR against U by
# growth) for the main results and every sensitivity run, and the manuscript
# violin figures (scripts/manuscript_figures.R) for every sensitivity run.
# Run after the simulation scripts and scripts/sensitivity_runs.R.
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
#   <sensitivity>_<species>_spr_ypr.png SPR and YPR, and MPR and TPR,
#   <sensitivity>_<species>_mpr_tpr.png violins with one row per growth rate
#                                       (Fixed M: slow and fast only, since
#                                       moderate growth is the main run)
#   figure_index.csv                    one row per figure, for captions

# Work from the regSim folder: stay there if R is already in it, otherwise go
# to Shiny/regSim in this computer's OneDrive folder. The OneDrive folder
# comes from the system, so this works under any Windows user name.
local({
  if (!file.exists("scripts/sim_setup.R")) {
    dir <- file.path(Sys.getenv("OneDrive", file.path(Sys.getenv("USERPROFILE"), "OneDrive")),
                     "Shiny", "regSim")
    if (!dir.exists(dir))
      stop("Can't find the regSim folder. Open R in it, or put it at ", dir)
    setwd(dir)
  }
})

source("scripts/figure_functions.R")

supp_dir <- "supp figures"
dir.create(supp_dir, showWarnings = FALSE)

# File-name slug for each sensitivity run.
slug <- function(x) gsub("[^a-z0-9]+", "_", tolower(x))

index <- list()

# Line figure and (violins = TRUE) the two violin figures for one species in
# one run, recorded in the index.
save_supp <- function(df, species_key, sensitivity, violins = TRUE) {
  cfg <- species_figs[[species_key]]
  df  <- mutate(df, scenario = short_scenario(scenario))
  growths <- paste(intersect(growth_levels, unique(df$growth_preset)), collapse = ", ")
  add <- function(f, figure) index[[length(index) + 1]] <<- data.frame(
    file = f, species = species_name[[species_key]], sensitivity = sensitivity,
    figure = figure, growth = growths)

  f <- sprintf("%s_line_%s.png", slug(sensitivity), cfg$tag)
  ggsave(file.path(supp_dir, f), make_line_figure(df, cfg$scen_levels),
         width = cfg$line_size[1], height = cfg$line_size[2], dpi = 300)
  add(f, "line")

  if (violins) for (metrics in list(c("SPR", "YPR"), c("MPR", "TPR"))) {
    f <- sprintf("%s_%s_%s.png", slug(sensitivity), cfg$tag,
                 tolower(paste(metrics, collapse = "_")))
    size <- violin_size(length(unique(df$growth_preset)))
    ggsave(file.path(supp_dir, f), make_violin_figure(df, species_key, metrics),
           width = size[1], height = size[2], dpi = 300)
    add(f, paste("violin", paste(metrics, collapse = " and ")))
  }
  cat(sprintf("  %-24s %-16s done\n", sensitivity, species_name[[species_key]]))
}

# ── Main results: line figures (growth CV 0.15), then growth CV 0.10 and
#    0.20. The main violin figures are the manuscript figures. ─────────────
main_files <- c(lmb_south     = "scripts/lmb_sim_results.rds",
                walleye       = "scripts/walleye_sim_results_dome.rds",
                white_crappie = "scripts/crappie_sim_results_dome.rds")
for (sp in names(main_files)) {
  d <- read_results(main_files[[sp]])
  save_supp(filter(d, growth_cv == 0.15), sp, "Main", violins = FALSE)
  for (cv in c(0.10, 0.20))
    save_supp(filter(d, growth_cv == cv), sp, sprintf("Growth CV %.2f", cv))
}
rm(d)

# ── No dome (crappie and Walleye, growth CV 0.15) ───────────────────────────
save_supp(filter(read_results("scripts/crappie_sim_results.rds"), growth_cv == 0.15),
          "white_crappie", "No dome")
save_supp(filter(read_results("scripts/walleye_sim_results.rds"), growth_cv == 0.15),
          "walleye", "No dome")

# ── Runs from sensitivity_runs.R (Fixed M has slow and fast growth only) ────
sens <- read_results("scripts/sensitivity_results.rds")
for (s in unique(sens$sensitivity))
  for (sp in unique(sens$species[sens$sensitivity == s]))
    save_supp(filter(sens, sensitivity == s, species == sp), sp, s)

write.csv(bind_rows(index), file.path(supp_dir, "figure_index.csv"), row.names = FALSE)
cat(sprintf("Saved %d figures and figure_index.csv to '%s'\n", length(index), supp_dir))
