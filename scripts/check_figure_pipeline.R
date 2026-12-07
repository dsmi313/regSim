# Small synthetic fixtures test plotting and orchestration, not biological results.
# Run from the repository root after installing regSim (or pkgload::load_all()).
if (!"regSim" %in% loadedNamespaces()) library(regSim)
pdf(file.path(tempdir(), "figure-pipeline-check.pdf"))
for (release in c(.55,.9)) {
 options(regsim.figure_release=release)
 source('scripts/figure_functions.R')
 all <- list()
 for(sp in fig_species) for(rel in if(sp=='lmb_south') c(.55,.9) else .1) {
   catch <- if(sp=='lmb_south') c(.1,.25,.5) else species_figs[[sp]]$target_U/.9
   d <- expand.grid(species=sp,scenario=species_figs[[sp]]$scen_levels,
                    growth_preset=growth_levels,U=sort(unique(c(0,seq(.1,1,.1),catch))),
                    release_legal=rel,stringsAsFactors=FALSE)
   d$Ueff <- d$U*(1-rel); d$SPR <- exp(-d$U*2)
   d$YPR <- d$U*.1; d$MPR <- 20*exp(-d$U); d$TPR <- 5*exp(-d$U)
   d$PSD <- 50; d$QPR <- 30; d$DisMort <- .05
   all[[length(all)+1]] <- d
 }
 d<-bind_rows(all)
 d$Ro <- 1000; d$growth_cv <- .15; d$Recruit <- 1000
 # Replicates with slightly different SPR support actual violin densities.
 d <- bind_rows(d, mutate(d, SPR = SPR * .99), mutate(d, SPR = SPR * .98))
 det <- d[seq_len(nrow(d)/3), ]
 stopifnot(length(unique(plot_effective_U(d)$release_legal[plot_effective_U(d)$species=='lmb_south']))==1)
 sens<-bind_rows(lapply(names(sens_setting_labels),function(st) mutate(det,setting=st)))
 probs<-bind_rows(lapply(names(sens_setting_labels),function(st) mutate(spr_risk_prob(d),setting=st)))
 plots<-list(fig_tradeoff(det),fig_change(det),fig_lmb_discard(det),
             make_violin_figure(d[d$species=='lmb_south' & d$U %in% c(.1,.25,.5),], 'lmb_south',c('SPR','YPR')),
             fig_spr_risk(d), fig_sensitivity_curves(sens,species='lmb_south'),
             fig_sensitivity_change(sens,'M_multiplier 0.75'),
             fig_spr_risk_settings(probs),fig_sensitivity_overview(sens))
 for(i in seq_along(plots)) ggsave(file.path(tempdir(),paste0('check',i,'.pdf')),plots[[i]],width=12,height=12)
 cat('Rendered nine figure types for release',release,'\n')
}
dev.off()

# The main-only driver must not request sensitivity or no-dome files.
e <- new.env(parent = globalenv())
reads <- character(); produced <- character()
e$readRDS <- function(path) {
  reads <<- c(reads, path)
  if (grepl("sensitivity|results[.]rds", path) && !grepl("lmb", path))
    stop("Early manuscript stage read a sensitivity file: ", path)
  if (grepl("deterministic_grid", path))
    return(list(results = det, exposure = det, walleye = det, profile = det))
  sp <- if (grepl("lmb", path)) "lmb_south" else if (grepl("walleye", path)) "walleye" else "white_crappie"
  d[d$species == sp, ]
}
e$source <- function(file, local = TRUE) {
  base::source(file, local = e)
  for (n in c("fig_inputs", "fig_tradeoff", "fig_walleye_eggs", "fig_change",
              "fig_lmb_discard", "fig_exposure", "make_violin_figure", "fig_spr_risk"))
    assign(n, function(...) ggplot(), envir = e)
}
e$ggsave <- function(filename, ...) produced <<- c(produced, basename(filename))
e$dir.create <- function(...) invisible(TRUE)
e$write.csv <- function(...) stop("Main-only stage tried to write sensitivity tables")
options(regsim.figure_stage = "main")
sys.source("scripts/ms_figures.R", envir = e)
stopifnot(all(paste0("Fig", 1:7, ".png") %in% produced),
          !any(grepl("sensitivity", reads)))
options(regsim.figure_stage = NULL)
cat("Main-only driver builds Figures 1-7 without sensitivity inputs.\n")

# Test pipeline order without executing simulation scripts.
e <- new.env(parent = globalenv()); calls <- character()
e$source <- function(file, local = FALSE) {
  if (file == "scripts/sim_setup.R") {
    e$log_line <- function(...) invisible(NULL)
  } else calls <<- c(calls, paste(file, getOption("regsim.figure_stage", "simulation")))
}
e$file.exists <- function(path) ifelse(path == "scripts/sim_setup.R", TRUE, FALSE)
sys.source("scripts/sim_everything.R", envir = e)
main_pos <- which(calls == "scripts/ms_figures.R main")
sens_pos <- which(calls == "scripts/deterministic_sensitivity.R simulation")
stopifnot(length(main_pos) == 2L, all(main_pos < sens_pos),
          which(calls == "scripts/lmb_sim.R simulation") < min(main_pos))
cat("Both release figure passes precede deterministic and stochastic sensitivity.\n")
