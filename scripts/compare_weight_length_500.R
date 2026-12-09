# Paired old-vs-new preset comparison. Does not overwrite manuscript RDS files.
# From repository root: Rscript scripts/compare_weight_length_500.R
# Install this version of regSim first, or use devtools::load_all().
suppressPackageStartupMessages(library(regSim))
nsim <- as.integer(Sys.getenv("REGSIM_COMPARE_NSIM", "500"))
outdir <- Sys.getenv("REGSIM_COMPARE_DIR", "weight_length_comparison")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
old <- data.frame(species=c("white_crappie","black_crappie","walleye","lmb_north","lmb_south","smb","channel_catfish","blue_catfish"),
 a=c(2.40991e-6,1.10e-5,6.63e-6,8.16e-6,8.16e-6,1.09e-5,1.66e-6,7.74e-7),
 b=c(3.38,3.07,3.10,3.10,3.10,3.08,3.30,3.41),
 fec=c(1.27,1.27,.95,.97,.97,.97,.65,.65),
 eggs=c(220000,545800,57600,47700,14600,9400,12600,8900))
# A limited comparison, not the full manuscript scenario grid: moderate growth,
# 500 replicates, no size limit vs one minimum-size limit for each species.
# Same random seeds pair recruitment draws for before and after in each scenario.
limits <- c(white_crappie=254,black_crappie=254,walleye=457,lmb_north=305,lmb_south=305,smb=305,channel_catfish=305,blue_catfish=305)
metrics <- c("SPR","YPR","PSD","MPR","TPR","BB0")
res <- list(); details <- list(); k <- 0L
for (i in seq_len(nrow(old))) {
 sp <- old$species[i]; p <- get_species_preset(sp)
 for (regulated in c(FALSE, TRUE)) {
  k <- k + 1L; limit <- if (regulated) unname(limits[sp]) else 0
  # Species-specific recruitment variability, 10% discard mortality, capture
  # rate 0.30, and each preset's voluntary release fraction.
  args <- preset_inputs(sp, growth="moderate", Harvlim=limit, U=.30,
    DisMort=.10, nsim=nsim, rec_cv=p$rec_cv, release_legal=p$release_legal)
  oldargs <- args
  oldargs$Wt_bins <- old$a[i] * args$bin_midpoints^old$b[i] / 1000
  oldargs$Fec_bins <- p$female_frac * old$eggs[i] * oldargs$Wt_bins^old$fec[i] *
    pnorm((args$bin_midpoints - p$mat_size) / p$mat_sd)
  set.seed(20261209L + k)
  previous <- do.call(run_population_simulation, oldargs)$sim_df
  set.seed(20261209L + k)
  updated <- do.call(run_population_simulation, args)$sim_df
  stopifnot(nrow(previous)==nsim,nrow(updated)==nsim)
  for (metric in metrics) {
   before <- previous[[metric]]; after <- updated[[metric]]; delta <- after-before
   out <- data.frame(species=sp, scenario=if(regulated) paste0("Min ",limit," mm") else "No size limit",
      growth="moderate", capture_rate=.30, release=p$release_legal, discard_mortality=.10,
      rec_cv=p$rec_cv, replicates=nsim, metric=metric,
      old_mean=mean(before,na.rm=TRUE), new_mean=mean(after,na.rm=TRUE),
      mean_difference=mean(delta,na.rm=TRUE),
      percent_change=if(abs(mean(before,na.rm=TRUE))>1e-12) 100*mean(delta,na.rm=TRUE)/mean(before,na.rm=TRUE) else NA_real_,
      paired_difference_q025=unname(quantile(delta,.025,na.rm=TRUE)),
      paired_difference_q975=unname(quantile(delta,.975,na.rm=TRUE)))
   res[[length(res)+1L]] <- out
  }
  details[[length(details)+1L]] <- data.frame(species=sp,scenario=if(regulated) paste0("Min ",limit," mm") else "No size limit",
    replicate=seq_len(nsim), previous[,metrics,drop=FALSE],setNames(updated[,metrics,drop=FALSE],paste0("new_",metrics)))
  cat(sprintf("Completed %s / %s\n",sp,if(regulated) "minimum" else "no size limit"))
 }
}
write.csv(do.call(rbind,res),file.path(outdir,"summary.csv"),row.names=FALSE)
write.csv(do.call(rbind,details),file.path(outdir,"paired_replicates.csv"),row.names=FALSE)
cat("Saved paired comparison in",outdir,"\n")
