# Install or update regSim. Run in a fresh R session, then restart R.
# The first line refreshes the tidyverse packages the app prints with; an
# out-of-date mix of these stops regSim::run_app() with
# "argument 1 (type 'list') cannot be handled by 'cat'".
install.packages(c("pillar", "tibble", "cli", "vctrs", "dplyr", "tidyr"))
install.packages("remotes")
remotes::install_github("dsmi313/regSim@maturity-mortality", upgrade = "never")
