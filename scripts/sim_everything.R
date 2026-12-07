# scripts/sim_everything.R
#
# Reruns every simulation the manuscript uses, one script after another, on
# four workers, then rebuilds the manuscript and supplementary figures. Each
# simulation script still runs on its own.
#
# Progress goes to worker.log in the repo root: a line when each script starts
# and finishes, and one line per finished combination with how long it took.
# Follow it with `tail -f worker.log` in a terminal, or open it in RStudio.
#
# Runs from the regSim folder; if R is somewhere else, the script moves to
# Shiny/regSim in this computer's OneDrive folder.
#
# Outputs: the .rds files written by each simulation script, then the tables
# and figures written by scripts/manuscript_figures.R and
# scripts/supplementary_figures.R.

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

options(regsim.workers = getOption("regsim.workers", 4L),
        regsim.log = getOption("regsim.log", "worker.log"),
        regsim.nsim = getOption("regsim.nsim", 10000L))

sim_scripts <- c(
  "scripts/deterministic_grid.R", # line figures (U 0 to 100%, constant recruitment)
  "scripts/crappie_sim_dome.R",   # main results
  "scripts/walleye_sim_dome.R",
  "scripts/lmb_sim.R",
  "scripts/deterministic_sensitivity.R", # after main manuscript figures
  "scripts/crappie_sim.R",        # no-dome sensitivity runs
  "scripts/walleye_sim.R",
  "scripts/sensitivity_runs.R"    # fixed M, fecundity, domes, density dependence
)
figure_scripts <- c("scripts/manuscript_figures.R",
                    "scripts/supplementary_figures.R",
                    "scripts/ms_figures.R")

source("scripts/sim_setup.R")   # log_line()
started <- Sys.time()


# Resume only scripts confirmed complete in the latest logged run, with output present.
log_path <- getOption("regsim.log")
lines <- if (file.exists(log_path)) readLines(log_path, warn = FALSE) else character()
starts <- grep("sim_everything.R started:", lines, fixed = TRUE)
previous <- if (length(starts)) lines[seq.int(tail(starts, 1L), length(lines))] else character()
run_start <- if (length(previous)) as.POSIXct(substr(previous[1], 1, 19),
                                               format = "%Y-%m-%d %H:%M:%S") else as.POSIXct(NA)
origin_line <- grep("Resume origin: ", previous, fixed = TRUE, value = TRUE)
if (length(origin_line)) run_start <- as.POSIXct(sub(".*Resume origin: ", "", tail(origin_line, 1L)), format = "%Y-%m-%d %H:%M:%S")
replicate_marker <- paste0("Replicates per combination: ", getOption("regsim.nsim"))
same_replicates <- any(endsWith(previous, replicate_marker))
outputs <- c("scripts/deterministic_grid.rds",
             "scripts/crappie_sim_results_dome.rds",
             "scripts/walleye_sim_results_dome.rds", "scripts/lmb_sim_results.rds",
             "scripts/deterministic_sensitivity.rds",
             "scripts/crappie_sim_results.rds", "scripts/walleye_sim_results.rds",
             "scripts/sensitivity_results.rds")
log_line("sim_everything.R started: ", length(sim_scripts), " simulation scripts on ",
         getOption("regsim.workers"), " workers")
if (is.na(run_start)) run_start <- Sys.time()
log_line(replicate_marker)
log_line("Resume origin: ", format(run_start, "%Y-%m-%d %H:%M:%S"))
run_figures <- function(stage) {
  old <- options(regsim.figure_stage = stage,
                 regsim.figure_release = getOption("regsim.figure_release", 0.55))
  on.exit(options(old))
  scripts <- if (stage == "main") "scripts/ms_figures.R" else figure_scripts
  collector <- new.env(parent = emptyenv())
  options(regsim.figure_collector = collector)
  for (release in c(0.55, 0.90)) {
    options(regsim.figure_release = release)
    for (s in scripts) {
      log_line("Started ", basename(s), " [", stage, "; bass release ", release, "]")
      source(s, local = new.env())
      log_line("Finished ", basename(s), " [", stage, "; bass release ", release, "]")
    }
  }
  source("scripts/combine_main_figures.R", local = new.env())
}
for (i in seq_along(sim_scripts)) {
  marker <- paste0("Finished ", basename(sim_scripts[i]), " -> ", outputs[i])
  dependencies <- c(sim_scripts[i], "scripts/sim_setup.R", list.files("R", pattern = "[.]R$", full.names = TRUE))
  newest_dependency <- max(file.info(dependencies)$mtime, na.rm = TRUE)
  output_is_current <- file.exists(outputs[i]) && !is.na(run_start) &&
    file.info(outputs[i])$mtime >= run_start && file.info(outputs[i])$mtime >= newest_dependency
  if (same_replicates && output_is_current && any(grepl(marker, previous, fixed = TRUE))) {
    cat("Resuming: skipping completed", sim_scripts[i], "\n")
    log_line(marker)
  } else {
    source(sim_scripts[i], local = new.env())
  }
  if (sim_scripts[i] == "scripts/lmb_sim.R") run_figures("main")
}


run_figures("all")

log_line("sim_everything.R finished in ",
         round(as.numeric(difftime(Sys.time(), started, units = "hours")), 2), " h")
