# scripts/erie_walleye_example.R
#
# Writes walleye_lake_erie_2010.csv, an example file for the app's growth CSV
# upload: Lake Erie Walleye from location 3 (Fairport Harbor to Conneaut) in
# 2010, the fish the rFAMS growth article uses, with columns age (years),
# length (total length, mm) and weight (g). The app's "Example file" link
# builds the same file.
#
# The data come from FSAdata::WalleyeErie2 when this runs and are not stored
# in this repository. FSAdata's documentation gives the source as unpublished
# Ohio Department of Natural Resources, Division of Wildlife data and says
# not to use them for other than educational purposes without permission
# from the source. The CSV is listed in .gitignore.

local({
  if (!file.exists("scripts/sim_setup.R")) {
    dir <- file.path(Sys.getenv("OneDrive", file.path(Sys.getenv("USERPROFILE"), "OneDrive")),
                     "Shiny", "regSim")
    if (!dir.exists(dir))
      stop("Can't find the regSim folder. Open R in it, or put it at ", dir)
    setwd(dir)
  }
})
if (!requireNamespace("FSAdata", quietly = TRUE))
  stop('This needs the FSAdata package: install.packages("FSAdata")')
library(regSim)

data("WalleyeErie2", package = "FSAdata")
erie <- WalleyeErie2[WalleyeErie2$loc == 3 & WalleyeErie2$year == 2010, ]
erie_csv <- data.frame(age = erie$age, length = erie$tl, weight = erie$w)
write.csv(erie_csv, "walleye_lake_erie_2010.csv", row.names = FALSE)
cat(sprintf("Wrote walleye_lake_erie_2010.csv: %d fish, ages %d to %d, %d without a weight.\n",
            nrow(erie_csv), min(erie_csv$age), max(erie_csv$age), sum(is.na(erie_csv$weight))))

# The fits the app reports when this file is uploaded
g <- fit_growth(erie_csv$age, erie_csv$length)
w <- fit_weight_length(erie_csv$length, erie_csv$weight)
cat(sprintf("Von Bertalanffy fit: L-infinity %.0f mm, K %.3f, t0 %.2f, growth CV %.2f\n",
            g$Linf, g$K, g$t0, g$growth_cv))
cat(sprintf("Weight-length fit: a = %.4g, b = %.3f (r2 %.3f)\n", w$wl_a, w$wl_b, w$r2))
