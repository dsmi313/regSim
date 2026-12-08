# scripts/sim_everything.R
#
# Reruns every simulation the manuscript uses, one script after another, on
# four workers. As soon as the main simulations finish it makes the main-text
# figures (Figures 1 to 7) and the six main-result violin figures, before the
# long sensitivity runs; the sensitivity figures and tables come at the end.
# Every figure and table goes to one folder, figures/manuscript, with both
# Largemouth Bass release shares (55% and 90%) in the same figures. Each
# simulation script still runs on its own.
#
# Progress goes to worker.log in the repo root: a line when each script starts
# and finishes, and one line per finished combination with how long it took.
# Follow it with `tail -f worker.log` in a terminal, or open it in RStudio.
#
# Runs from the regSim folder; if R is somewhere else, the script moves to
# Shiny/regSim in this computer's OneDrive folder.
#
# Resuming: rerun the script after an interruption and it skips every
# simulation the log shows finished (output saved, nothing it depends on
# changed since, same replicate count) and skips the main figures when they
# are already made from the current results and figure code.
#
# Outputs: the .rds files written by each simulation script, then the
# figures and tables written by scripts/ms_figures.R and
# scripts/supplementary_figures.R in figures/manuscript.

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
figure_dir  <- getOption("regsim.figure_dir", file.path("figures", "manuscript"))
figure_code <- c("scripts/ms_figures.R", "scripts/figure_functions.R")
main_figures <- file.path(figure_dir, c(paste0("Fig", 1:7, ".png"), paste0("FigS", 1:6, ".png")))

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
# One pass of scripts/ms_figures.R: "main" (Figures 1 to 7 and S1 to S6) or
# "sensitivity" (Figures S7 on and the result tables)
run_figures <- function(stage) {
  old <- options(regsim.figure_stage = stage)
  on.exit(options(old))
  log_line("Started ms_figures.R [", stage, "]")
  source("scripts/ms_figures.R", local = new.env())
  log_line("Finished ms_figures.R [", stage, "]")
}
# The main figures are up to date when the last run finished them, all 13
# are there, and they are newer than the main results and the figure code
main_figures_current <- function() {
  inputs <- c(outputs[1:4], figure_code)
  any(grepl("Finished ms_figures.R [main]", previous, fixed = TRUE)) &&
    all(file.exists(main_figures)) && all(file.exists(inputs)) &&
    min(file.info(main_figures)$mtime) >= max(file.info(inputs)$mtime)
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
  # Main figures as soon as the main simulations are done
  if (sim_scripts[i] == "scripts/lmb_sim.R") {
    if (main_figures_current()) {
      cat("Resuming: main figures in", figure_dir, "are up to date\n")
      log_line("Finished ms_figures.R [main]")
    } else {
      run_figures("main")
    }
  }
}

# Sensitivity figures and tables, then the violin figures for each
# sensitivity run (figures/manuscript/supplementary)
run_figures("sensitivity")
log_line("Started supplementary_figures.R")
source("scripts/supplementary_figures.R", local = new.env())
log_line("Finished supplementary_figures.R")

log_line("sim_everything.R finished in ",
         round(as.numeric(difftime(Sys.time(), started, units = "hours")), 2), " h")
