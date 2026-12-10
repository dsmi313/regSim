# Voluntary release of legal fish from TPWD creel surveys, and Walleye maximum
# age from Bozek et al. (2011).
#
# Inputs (data/):
#   tpwd_legal_release.csv           "Percent legal released" from the creel
#                                    tables of TPWD Fisheries Management Survey
#                                    Reports, one row per creel period
#   bozek_2011_fig7_8a_max_age.csv   maximum ages of the walleye populations in
#                                    Bozek et al. (2011, Figure 7.8A)
#
# Run from the repository root:
#   Rscript analysis/release-max-age/release_max_age.R

dir_in <- "analysis/release-max-age/data"

# ---------------------------------------------------------------------------
# 1. Legal release from TPWD creel surveys
# ---------------------------------------------------------------------------
# Each reservoir counts once: its value is the median of its creel periods.
# The species default is the median across reservoirs, rounded to the app's
# 5% release steps. Tables for "catfishes" (Blue and Channel Catfish together)
# count toward both catfish species. A Sam Rayburn crappie value printed as <1
# is entered as 0.5.
rel <- read.csv(file.path(dir_in, "tpwd_legal_release.csv"), stringsAsFactors = FALSE)
groups <- list(crappie         = "crappie",
               channel_catfish = c("channel_catfish", "catfishes"),
               blue_catfish    = c("blue_catfish", "catfishes"),
               walleye         = "walleye",
               smallmouth_bass = "smallmouth_bass")
by_res <- do.call(rbind, lapply(names(groups), function(g) {
  d <- rel[rel$group %in% groups[[g]], ]
  m <- tapply(d$pct_legal_released, d$reservoir, median)
  data.frame(species = g, reservoir = names(m), n_creels = as.vector(table(d$reservoir)[names(m)]),
             median_pct = as.vector(m))
}))
release <- do.call(rbind, lapply(split(by_res, by_res$species), function(d) data.frame(
  species = d$species[1], n_reservoirs = nrow(d), n_creels = sum(d$n_creels),
  median_pct = median(d$median_pct), default = round(median(d$median_pct) / 5) * 5 / 100)))
release <- release[match(names(groups), release$species), ]
print(by_res, row.names = FALSE)
print(release, row.names = FALSE)

# ---------------------------------------------------------------------------
# 2. Walleye maximum age (Bozek et al. 2011, Figure 7.8A)
# ---------------------------------------------------------------------------
# Bozek et al. give the range (4 to 32 years) but no median. The figure is
# vector graphics: each marker's position was read from the PDF drawing and
# converted to axis units (plot frame = 0 to 35 years and 0 to 4,000 growing
# degree days). Ages are whole years. 132 of the 135 populations in the caption
# are drawn inside the plot.
bz <- read.csv(file.path(dir_in, "bozek_2011_fig7_8a_max_age.csv"))
cat(sprintf("\nBozek et al. 2011 Fig. 7.8A: %d populations, maximum age %d to %d, median %.1f, mean %.1f\n",
            nrow(bz), min(bz$max_age_yr), max(bz$max_age_yr), median(bz$max_age_yr), mean(bz$max_age_yr)))
