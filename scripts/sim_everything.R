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
# Run from the repo root.
#
# Outputs: the .rds files written by each simulation script, then the tables
# and figures written by scripts/manuscript_figures.R and
# scripts/supplementary_figures.R.

options(regsim.workers = 4, regsim.log = "worker.log")

sim_scripts <- c(
  "scripts/crappie_sim_dome.R",   # main results
  "scripts/walleye_sim_dome.R",
  "scripts/lmb_sim.R",
  "scripts/crappie_sim.R",        # no-dome sensitivity runs
  "scripts/walleye_sim.R",
  "scripts/sensitivity_runs.R"    # fixed M, fecundity exponent, Walleye dome
)
figure_scripts <- c("scripts/manuscript_figures.R",
                    "scripts/supplementary_figures.R")

source("scripts/sim_setup.R")   # log_line()
started <- Sys.time()
log_line("sim_everything.R started: ", length(sim_scripts), " simulation scripts on ",
         getOption("regsim.workers"), " workers")

# Each script runs in its own environment, so nothing carries over between them.
for (s in sim_scripts) source(s, local = new.env())

for (s in figure_scripts) {
  log_line("Started ", basename(s))
  source(s, local = new.env())
  log_line("Finished ", basename(s))
}

log_line("sim_everything.R finished in ",
         round(as.numeric(difftime(Sys.time(), started, units = "hours")), 2), " h")
