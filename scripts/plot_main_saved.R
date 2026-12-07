# Regenerate manuscript figures using saved results; never reruns simulations.
collector <- new.env(parent = emptyenv())
old <- options(regsim.figure_stage = "main", regsim.figure_collector = collector)
for (release in c(0.55, 0.90)) {
  options(regsim.figure_release = release)
  source("scripts/ms_figures.R", local = new.env())
}
source("scripts/combine_main_figures.R", local = new.env())
options(old)
