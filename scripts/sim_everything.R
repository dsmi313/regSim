# scripts/sim_everything.R
#
# Reruns every simulation the manuscript uses, one script after another, on
# four workers. As soon as the main simulations finish it makes the main-text
# figures (Figures 1 to 7) and supplementary Figures S1 to S6, before the long
# sensitivity runs; the sensitivity figures and tables come at the end,
# followed by the per-run violin figures (scripts/supplementary_figures.R).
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
# Resuming: the script reads the whole of worker.log and skips every
# simulation the log shows finished, with its output saved during that run
# and, for the stochastic runs, the same number of replicates as now; it says
# which it skips and which it runs before starting. Runs made one script at a
# time or in earlier sessions count too, so after the main simulations it
# goes straight to the sensitivity runs. sensitivity_runs.R also keeps each
# finished run in scripts/.sensitivity_checkpoints, so an interrupted
# sensitivity run picks up at the run it was on. To rerun a script anyway,
# delete its .rds file. The main figures are skipped when they are newer than
# the main results and the figure code. A figure step that fails is logged and
# the simulations go on.
#
# Outputs: the .rds files written by each simulation script, then the
# figures and tables written by scripts/ms_figures.R in figures/manuscript and
# the per-run figures in figures/manuscript/supplementary.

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
main_figures <- file.path(figure_dir, c(paste0("Fig", 1:7, ".png"), paste0("FigS", c(1:6, 21), ".png")))

source("scripts/sim_setup.R")   # log_line()
started <- Sys.time()


outputs <- c("scripts/deterministic_grid.rds",
             "scripts/crappie_sim_results_dome.rds",
             "scripts/walleye_sim_results_dome.rds", "scripts/lmb_sim_results.rds",
             "scripts/deterministic_sensitivity.rds",
             "scripts/crappie_sim_results.rds", "scripts/walleye_sim_results.rds",
             "scripts/sensitivity_results.rds")
nsim_now <- as.integer(getOption("regsim.nsim"))

# ── Where the last runs left off, from the whole log ─────────────────────────
log_path  <- getOption("regsim.log")
log_lines <- if (file.exists(log_path)) readLines(log_path, warn = FALSE) else character()
log_time  <- function(x) as.POSIXct(substr(x, 1, 19), format = "%Y-%m-%d %H:%M:%S")
# The last time the log shows `script` finished and saved `output`: the start
# and finish times and the replicates it ran (NA for deterministic runs).
# NULL if the log never shows it finished or the output is gone.
last_finish <- function(script, output) {
  s   <- basename(script)
  fin <- grep(paste0("  Finished ", s, " -> ", output), log_lines, fixed = TRUE)
  if (!length(fin) || !file.exists(output)) return(NULL)
  f  <- max(fin)
  st <- grep(if (s == "sensitivity_runs.R") "  Started sensitivity run " else paste0("  Started ", s, ":"),
             log_lines[seq_len(f)], fixed = TRUE)
  if (!length(st)) return(NULL)
  st   <- max(st)
  reps <- regmatches(log_lines[st], regexpr("x [0-9]+ replicates", log_lines[st]))
  list(started = log_time(log_lines[st]), finished = log_time(log_lines[f]),
       reps = if (length(reps)) as.integer(gsub("[^0-9]", "", reps)) else NA_integer_)
}
# Skip a script when the log shows it finished, its output was saved during
# that run (not left from an earlier one), and it ran the replicates asked
# for now
plan <- lapply(seq_along(sim_scripts), function(i) {
  lf <- last_finish(sim_scripts[i], outputs[i])
  if (is.null(lf)) return(list(skip = FALSE, why = "not finished in worker.log"))
  if (!is.na(lf$reps) && lf$reps != nsim_now)
    return(list(skip = FALSE, why = sprintf("ran %d replicates, %d asked for", lf$reps, nsim_now)))
  if (file.info(outputs[i])$mtime < lf$started - 60)
    return(list(skip = FALSE, why = "output is older than its logged run"))
  # Code changed since? Say so, but trust the log (delete the .rds to rerun)
  code  <- c(sim_scripts[i], "scripts/sim_setup.R", list.files("R", pattern = "[.]R$", full.names = TRUE))
  newer <- code[file.info(code)$mtime > file.info(outputs[i])$mtime]
  list(skip = TRUE, why = paste0("finished ", format(lf$finished, "%Y-%m-%d %H:%M"),
                                 if (!is.na(lf$reps)) sprintf(", %d replicates", lf$reps),
                                 if (length(newer)) paste0("; note: changed since: ",
                                                           paste(basename(newer), collapse = ", "))))
})
cat("\nsim_everything.R plan (from ", log_path, "):\n", sep = "")
for (i in seq_along(sim_scripts))
  cat(sprintf("  %-38s %s (%s)\n", sim_scripts[i], if (plan[[i]]$skip) "skip" else "RUN ",
              plan[[i]]$why))
cat("\n")

log_line("sim_everything.R started: ", sum(!vapply(plan, `[[`, TRUE, "skip")), " of ",
         length(sim_scripts), " simulation scripts to run on ", getOption("regsim.workers"), " workers")
log_line("Replicates per combination: ", nsim_now)

# One pass of scripts/ms_figures.R: "main" (Figures 1 to 7 and S1 to S6) or
# "sensitivity" (Figures S7 on and the result tables). A failure is logged and
# the run goes on, so a figure problem never stops the simulations.
run_figures <- function(stage) {
  old <- options(regsim.figure_stage = stage)
  on.exit(options(old))
  log_line("Started ms_figures.R [", stage, "]")
  ok <- tryCatch({ source("scripts/ms_figures.R", local = new.env()); TRUE },
                 error = function(e) {
                   log_line("ms_figures.R [", stage, "] failed: ", conditionMessage(e))
                   message("\nThe ", stage, " figures failed: ", conditionMessage(e),
                           "\nThe simulations go on; remake the figures later from the saved results.\n")
                   FALSE
                 })
  if (ok) log_line("Finished ms_figures.R [", stage, "]")
}
# The main figures are up to date when the log shows them made and all 13 are
# newer than the main results and the figure code
main_figures_current <- function() {
  inputs <- c(outputs[1:4], figure_code)
  made <- grep("  Finished ms_figures.R [main]",
               if (file.exists(log_path)) readLines(log_path, warn = FALSE) else character(),
               fixed = TRUE)
  length(made) > 0 && all(file.exists(main_figures)) && all(file.exists(inputs)) &&
    min(file.info(main_figures)$mtime) >= max(file.info(inputs)$mtime)
}
for (i in seq_along(sim_scripts)) {
  if (plan[[i]]$skip) {
    cat("Resuming: skipping", sim_scripts[i], "\n")
    log_line("Skipped ", basename(sim_scripts[i]), " (", plan[[i]]$why, ")")
  } else {
    source(sim_scripts[i], local = new.env())
  }
  # Main figures as soon as the main simulations are done
  if (sim_scripts[i] == "scripts/lmb_sim.R") {
    if (main_figures_current()) {
      cat("Resuming: main figures in", figure_dir, "are up to date\n")
    } else {
      run_figures("main")
    }
  }
}

# Sensitivity figures and tables (Figures S7 on), then the per-run violin
# figures in figures/manuscript/supplementary
run_figures("sensitivity")
log_line("Started supplementary_figures.R")
tryCatch({ source("scripts/supplementary_figures.R", local = new.env())
           log_line("Finished supplementary_figures.R") },
         error = function(e) log_line("supplementary_figures.R failed: ", conditionMessage(e)))

log_line("sim_everything.R finished in ",
         round(as.numeric(difftime(Sys.time(), started, units = "hours")), 2), " h")
