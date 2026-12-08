# scripts/supplementary_figures.R
#
# Supplementary figures: the violin figures (Figures S1 to S6 in
# scripts/ms_figures.R) for every species in every sensitivity run, with one
# row per growth rate, and the probability SPR < 30% grid for each run.
# Largemouth Bass figures have 55% and 90% release side by side. Run after
# the simulation scripts and scripts/sensitivity_runs.R.
#
# Inputs:
#   scripts/crappie_sim_results_dome.rds, scripts/walleye_sim_results_dome.rds,
#   scripts/lmb_sim_results.rds      main results (growth CV 0.10 and 0.20 rows)
#   scripts/crappie_sim_results.rds, scripts/walleye_sim_results.rds
#                                    no-dome runs
#   scripts/sensitivity_results.rds  fixed M, fecundity exponent 1.0, Walleye
#                                    dome 560-620 mm, largemouth bass dome
#
# Outputs (folder figures/manuscript/supplementary):
#   <sensitivity>_<species>_spr_ypr.png     SPR and YPR, and PSD, MPR and
#   <sensitivity>_<species>_psd_mpr_tpr.png TPR, violins with one row per
#                                           growth rate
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

source("scripts/figure_functions.R", local = TRUE)

supp_dir <- file.path(figure_dir, "supplementary")
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

# File-name slug for each sensitivity run.
slug <- function(x) gsub("[^a-z0-9]+", "_", tolower(x))

index <- list()

# The two violin figures (SPR and YPR; PSD, MPR and TPR) for one species in one
# sensitivity run, recorded in the index.
save_supp <- function(df, species_key, sensitivity) {
  cfg     <- species_figs[[species_key]]
  df      <- mutate(df, scenario = short_scenario(scenario))
  growths <- intersect(growth_levels, unique(df$growth_preset))
  n_sets  <- nrow(blocks_in(df))
  for (metrics in figure_sets) {
    size <- violin_size(length(growths), length(metrics), n_sets)
    f <- sprintf("%s_%s_%s.png", slug(sensitivity), cfg$tag,
                 tolower(paste(metrics, collapse = "_")))
    ggsave(file.path(supp_dir, f), make_violin_figure(df, species_key, metrics),
           width = size[1], height = size[2], dpi = 300, bg = "white", limitsize = FALSE)
    index[[length(index) + 1]] <<- data.frame(
      file = f, species = species_name[[species_key]], sensitivity = sensitivity,
      figure = sub(",([^,]*)$", " and\\1", paste(metrics, collapse = ", ")),
      growth = paste(growths, collapse = ", "))
  }
  cat(sprintf("  %-24s %-16s done\n", sensitivity, species_name[[species_key]]))
}

# Probability SPR < 30% grid for one sensitivity run, every species in it
risk_cols <- c("species", "scenario", "growth_preset", "U", "Ueff", "release_legal", "SPR")
save_risk <- function(df, sensitivity) {
  df <- mutate(df, scenario = short_scenario(scenario))
  f  <- sprintf("%s_spr_risk.png", slug(sensitivity))
  ggsave(file.path(supp_dir, f), fig_spr_risk(df), width = 9,
         height = spr_risk_height(df), dpi = 300, bg = "white")
  index[[length(index) + 1]] <<- data.frame(
    file = f, species = paste(species_name[intersect(fig_species, unique(df$species))],
                              collapse = ", "),
    sensitivity = sensitivity, figure = "Probability SPR < 30%",
    growth = paste(intersect(growth_levels, unique(df$growth_preset)), collapse = ", "))
  cat(sprintf("  %-24s risk grid done\n", sensitivity))
}

# ── Growth CV 0.10 and 0.20 (from the main results files) ───────────────────
main_files <- c(lmb_south     = "scripts/lmb_sim_results.rds",
                walleye       = "scripts/walleye_sim_results_dome.rds",
                white_crappie = "scripts/crappie_sim_results_dome.rds")
cv_risk <- list()
for (sp in names(main_files)) {
  d <- read_results(main_files[[sp]])
  for (cv in c(0.10, 0.20)) {
    save_supp(dplyr::filter(d, growth_cv == cv), sp, sprintf("Growth CV %.2f", cv))
    cv_risk[[length(cv_risk) + 1]] <- dplyr::filter(d, growth_cv == cv)[c(risk_cols, "growth_cv")]
  }
}
rm(d)
cv_risk <- bind_rows(cv_risk)
for (cv in c(0.10, 0.20))
  save_risk(dplyr::filter(cv_risk, growth_cv == cv), sprintf("Growth CV %.2f", cv))
rm(cv_risk)

# ── No dome (crappie and Walleye, growth CV 0.15) ───────────────────────────
nodome <- list(
  white_crappie = dplyr::filter(read_results("scripts/crappie_sim_results.rds"), growth_cv == 0.15),
  walleye       = dplyr::filter(read_results("scripts/walleye_sim_results.rds"), growth_cv == 0.15))
for (sp in names(nodome)) save_supp(nodome[[sp]], sp, "No dome")
save_risk(bind_rows(lapply(nodome, function(d) d[risk_cols])), "No dome")
rm(nodome)

# ── Runs from sensitivity_runs.R (Fixed M has slow and fast growth only) ────
sens <- read_results("scripts/sensitivity_results.rds")
for (s in unique(sens$sensitivity)) {
  for (sp in unique(sens$species[sens$sensitivity == s]))
    save_supp(dplyr::filter(sens, sensitivity == s, species == sp), sp, s)
  save_risk(dplyr::filter(sens, sensitivity == s), s)
}

write.csv(bind_rows(index), file.path(supp_dir, "figure_index.csv"), row.names = FALSE)
cat(sprintf("Saved %d figures and figure_index.csv to '%s'\n", length(index), supp_dir))
