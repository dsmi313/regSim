# regSim

An interactive Shiny app for fisheries regulation analysis: yield per recruit,
spawning potential ratio, size structure, and MSY-type yield curves.

Version 0.2.0. See `NEWS.md` for changes.

## Why this matters

Managers often need to evaluate how changes in length limits, slot limits,
exploitation, discard mortality, and growth affect yield and spawning potential
before implementing a regulation. Field data can't answer those questions
quickly: the lag between a regulation change and a measurable population
response can be years or decades. regSim gives a transparent simulation
interface for exploring those tradeoffs without writing code.

**Regulation scenarios you can test**

- **Minimum-length limit:** set the size at which fish become harvestable
- **Protective slot limit:** protect fish within a size range (e.g. 12 to 16
  in), harvest allowed above and below
- **Harvest slot limit:** harvest restricted to fish *within* the slot,
  protecting large broodstock
- **Maximum-length limit:** cap harvest size to protect large, highly fecund
  fish

**Exploitation and mortality controls**

- **Capture rate (U0) and exploitation rate (U):** U0 is the share of fully
  vulnerable fish caught each year; with a share of legal fish released by
  choice, the exploitation rate is U = U0 x (1 - release) (notation of Allen
  et al. 2009)
- **Discard mortality:** mortality of released fish; important for
  catch-and-release fisheries and regulations that require release of certain
  size classes

**Growth and biology**

- **Species presets** (White Crappie, Black Crappie, Walleye, Largemouth Bass
  north and south, Smallmouth Bass, Channel Catfish, Blue Catfish) with slow,
  moderate, and fast growth scenarios. Every growth record behind the presets
  is in `inst/extdata/growth_records.csv`; `inst/extdata/growth_defaults.R`
  builds the presets from it and writes `inst/extdata/growth_defaults.csv`.
  The Largemouth Bass pools and their sources are also in
  `inst/extdata/lmb_growth_presets.xlsx`
- **Growth CV:** coefficient of variation in length at age (default 0.15),
  held constant across ages. Fish keep their relative size as they age, so
  the spread of lengths grows with age and some fish grow past L∞ (the length
  grid runs to 1.6 × L∞). Higher values produce less modal length-frequency
  distributions

**Outputs and metrics**

- **YPR (yield per recruit):** total harvest weight (kg) over the final 50
  years of each replicate divided by unfished recruitment (Ro) over those
  years. Dividing by Ro rather than the recruits actually produced means lost
  recruitment (density-dependent recruitment) and recruitment variation show
  up in YPR; without them the two are the same
- **SPR (spawning potential ratio):** egg production under fishing as a
  fraction of unfished equilibrium egg production. Values below 0.30 are often
  used as a warning threshold, though appropriate reference points are
  species- and system-specific. Single replicates can exceed 1 during runs of
  strong recruitment.
- **PSD and PSD-M:** proportional size distribution: the proportion of
  stock-size fish that are quality size (PSD) or memorable size (PSD-M),
  averaged over the final 50 years (Gabelhouse 1984 length categories, from
  FSA's PSDlit table; terminology from Neumann et al. 2012)
- **MPR (memorable fish per 100 recruits):** memorable-size fish in the
  population summed over the final 50 years, divided by unfished recruitment
  (Ro) over the same years, times 100. A per-recruit count like YPR, so unlike PSD-M it does
  not change with the number of smaller fish. **QPR (quality fish per 100
  recruits)** and **TPR (trophy fish per 100 recruits)** are the same count
  for quality-size and trophy-size fish (Gabelhouse 1984 lengths in the
  species presets). A fish counts in every year it is at or above the cutoff
  length, so QPR can exceed 100 when quality-size fish survive several years
- **MSY-type yield curve:** exploitation sweep that identifies the U
  maximising total yield and the corresponding SPR

## Parameter uncertainty

Every run is stochastic in recruitment: annual recruits vary lognormally
around unfished recruitment (set by **Recruitment CV**), and results are
summarized across Monte Carlo replicates. Parameter uncertainty is off by
default and has two separate controls, each with Off, Low, Medium, or High
(CV of 10 / 20 / 30 %):

- **Mortality uncertainty** samples natural mortality (M), exploitation rate
  (U), and discard mortality around their input values.
- **Growth uncertainty** samples a single growth-vigor factor that scales L∞
  up and K down together (or the reverse), keeping L∞ × K constant.

Each simulation draw uses its own sampled parameter set, so the violin plots
and summary statistics reflect the spread of outcomes across those samples.
This is a sensitivity and robustness layer, not a formal Bayesian stock
assessment.

**Growth CV is different.** The *Growth CV* input sets individual variation in
length at age within the population, that is, how spread out the
length-frequency distribution is. Growth uncertainty instead reflects
uncertainty in the population's mean growth curve (L∞ and K).

The underlying model is a stochastic, age- and length-structured simulation
with von Bertalanffy mean growth, age-specific growth transition matrices
across 10-mm length bins, and lognormal recruitment that is independent of
stock size by default. Beverton-Holt density-dependent recruitment and
depensation (Allee effects) are optional. Vulnerability curves for capture,
harvest, stock-size, quality-size, memorable-size, and trophy-size fish are
built from the regulation inputs. Harvest edges are near knife-edge; the
spread of the capture curve is adjustable (`cap_spread`, as a fraction of the 50% capture
length; the app and case-study scripts use 0.10 following Allen et al. 2013,
and the function default is 0.01), and an optional dome (`dome_start`,
`dome_half`) lowers capture vulnerability for the largest fish. The dome is on
by default for crappie (Miranda and Dorr 2000) and Walleye (Serns and
Kempinger 1981), which have size-specific angler return data, and off for
other species (Largemouth Bass capture and fishing mortality rates did not
differ between 350 to 500 mm and longer fish; Kerns et al. 2015); dome lengths
should be informed by local data when available. All model functions are
exported from the package, so batch runs and custom analyses can be scripted
directly with `run_population_simulation()`, `run_yield_curve()`, and
friends.

## Install and run (recommended)

Install directly from GitHub as an R package and launch the app:

```r
install.packages(c("pillar", "tibble", "cli", "vctrs", "dplyr", "tidyr"))
install.packages("remotes")
remotes::install_github("dsmi313/regSim", upgrade=F)
regSim::run_app()
```

The first line updates the tidyverse packages the app depends on; an
out-of-date mix of them stops `run_app()` with "argument 1 (type 'list')
cannot be handled by 'cat'". `scripts/install_regsim.R` runs the same steps.

That's it: no need to clone the repository or source any files manually. The
Shiny app and all modeling functions ship inside the package. Dependencies
(`shiny`, `dplyr`, `tidyr`, `ggplot2`, `plotly`, `FSA`, `rFAMS`) are installed
automatically.

## Scripted use

regSim is a real R package, not just a Shiny app: every modeling function is
exported, so you can build inputs and run the model directly from scripts:

```r
library(regSim)

# Length-bin grid spanning 0 to 1.6 * Linf in 10 mm steps
bins <- make_length_bins(Linf = 450, bin_width = 10)

# Age-specific growth transition matrices + age-1 length distribution
growth <- make_growth_matrix(
  Linf          = 450,
  vbk           = 0.30,
  t0            = -0.5,
  bin_midpoints = bins$bin_midpoints,
  length_bins   = bins$length_bins,
  growth_cv     = 0.15,
  Amax          = 10
)

str(growth)
# $Growth_matrix: L x L x (Amax - 1) array; slice a moves fish from age a to a + 1
# $recruit_dist: age-1 length distribution (sums to 1)
# $mean_length_at_age: von Bertalanffy mean length at ages 1 to Amax
```

From there, `make_vulnerability_curves()` turns regulation settings into
selectivity ogives, `run_population_simulation()` runs the stochastic
age-structured simulation, and `run_yield_curve()` sweeps exploitation to
locate the MSY-type peak, all without launching the app.

## Building on rFAMS and FSA

Where rFAMS (Doll and Ogle; it replicates the yield-per-recruit and dynamic
pool models of the Fisheries Analysis and Modeling Simulator, FAMS, in R) or
FSA (Ogle et al.) already does a job, regSim calls it rather than doing it
again:

| regSim function | Calls | What it gives |
|---|---|---|
| `natural_mortality_estimates()` | `rFAMS::est_natmort()`, `FSA::metaM()` | Meta-analytic M estimates from a preset or your parameters |
| `fams_mortality()` | `rFAMS::seeMorts()` | regSim's `U` (FAMS cf, type-1 fishery) in FAMS terms, including type-2 exploitation |
| `make_rec_pattern()` | `rFAMS::genRecruits()` | Strong year classes for `run_population_simulation(rec_pattern = )` |
| `fit_growth()` | `FSA::findGrowthStarts()`, `FSA::makeGrowthFun()` | Von Bertalanffy fit plus the growth CV regSim needs |
| `fit_weight_length()` | `FSA::logbtcf()` | Weight-length fit in regSim and rFAMS units |
| `psd_lengths()`, `psd_species()` | `FSA::psdVal()`, `FSA::PSDlit` | Gabelhouse length categories for any listed species |

The species presets also come from FSA: their length categories from
`FSA::PSDlit`, and the crappie, Walleye and catfish natural mortality from
`FSA::metaM()` (Then et al.'s 2015 modified Pauly length equation,
`PaulyLNoT`), so M changes with growth. Black bass keep the Beamesderfer and
North (1995) M.

`scripts/rfams_complements.R` draws a regSim figure for each figure in the
rFAMS articles, plus figures for the options below (`figures/rfams/`), and
`scripts/benchmark_rfams.R` compares regSim yield per recruit with
`rFAMS::yprBH_MinLL()`. They need the `FSAdata` package for the Lake Erie
Walleye data the rFAMS articles use. `scripts/m_estimates.R` compares every
`FSA::metaM()` natural mortality method with the preset M for each species
and growth rate. `scripts/erie_walleye_example.R` writes the Lake Erie
Walleye file for the app's growth upload; it is built from FSAdata when the
script runs and not stored here, because FSAdata gives the data's source as
unpublished Ohio Department of Natural Resources data for educational use
only without permission.

The annual input `U` is the share of fully vulnerable fish caught, before voluntary release.
`Ueff` is the harvested share of fish legal to keep; for uniform voluntary release,
`Ueff = U * (1 - release_legal)`. Fish can be caught at most once per model year,
so repeat captures and their associated release mortality are not represented.

`run_population_simulation()` also takes voluntary release of legal fish
(`release_legal`), optionally of only fish at or above a length such as
memorable size (`release_length`), a Ricker stock-recruitment curve (`sr_model = "ricker"`),
autocorrelated recruitment (`rec_rho`), recruitment patterns
(`rec_pattern`), and a regulation change part way through a run
(`change_year`, `regulation2`), and reports biomass relative to unfished
(`BB0`). `preset_inputs()`, `per_recruit_profile()`, `length_reach()`,
`length_limit_grid()` and `transition_years()` build runs from the presets
and summarize them by age, by length, over length limits, and over time.

## Case-study simulations and figures

The `scripts/` folder holds the White Crappie, Walleye, and Largemouth Bass
case studies used in the regSim methods manuscript. Running

```r
source("scripts/sim_everything.R")
```

reruns every simulation (10,000 replicates per combination, four parallel
workers, progress in `worker.log`) and then builds the figures and tables. It
starts with `scripts/deterministic_grid.R`, which runs every regulation with
constant recruitment across exploitation rates from 0 to 100% (about a minute)
for the line figures.

Everything goes to `figures/manuscript/` (`scripts/ms_figures.R`), numbered
as the manuscript cites it:

- `Fig1.png` to `Fig7.png`: the main-text figures
- `FigS1.png` to `FigS21.png`: the supplementary figures. `FigS1.png` to
  `FigS6.png` are the violin figures, two per species, and Figures S7 and S8
  have one page per block (`FigS7_<block>.png` and `FigS8_<block>.png`)
- `sensitivity_overview.png`: the change from the main settings in each
  regulation's percent gain over no regulation
- `deterministic_results.csv`, `exposure_years.csv`,
  `all_results_summary.csv`, `supplementary_table_sensitivity.csv`, and
  `supplementary_table_sensitivity_runs.csv`: the result tables

`scripts/supplementary_figures.R`, which `sim_everything.R` does not run,
draws the violin figures for every species in every sensitivity run, plus
`figure_index.csv`, in `figures/manuscript/supplementary/`.

The figures carry no title text; their captions are in
`scripts/figure_captions.md`. The figure scripts need the `cowplot`,
`ggrepel`, `scales`, and `tidyr` packages.

Each script also runs on its own. The scripts work from the regSim folder; if
R is somewhere else, they move to `Shiny/regSim` in the computer's OneDrive
folder.

## Development

Contributors working from a local clone can run the app straight from the root
`app.R` script (kept as a development backup):

```r
shiny::runApp("app.R")
```

To install missing R packages for the script-based workflow:

```bash
Rscript install_packages.R
```

Or use the helper script from the repository root:

```bash
chmod +x run.sh
./run.sh
```

## Package layout

| Path | Contents |
|---|---|
| `inst/shiny/app.R` | Packaged Shiny app, launched by `regSim::run_app()` |
| `app.R` | Root development copy, run with `shiny::runApp("app.R")` |
| `R/` | Exported modeling functions for growth, vulnerability, simulation, summaries, yield curves, and the rFAMS and FSA helpers |
| `man/`, `_pkgdown.yml`, `vignettes/articles/` | Help pages (generated from the roxygen comments with `roxygen2::roxygenise(roclets = "rd")`, which leaves the hand-kept `NAMESPACE` alone) and the pkgdown site configuration and article |
| `inst/CITATION` | How to cite regSim (`citation("regSim")`) |
| `inst/extdata/` | Largemouth Bass growth records and the script that refits them |
| `scripts/` | Case-study simulations, the manuscript and supplementary figures, and the rFAMS complements and benchmark |
| `tests/` | `testthat` unit tests, run by GitHub Actions |

For dependency metadata, see `DESCRIPTION`.

## Status

This package is under active development. Model outputs are intended for
scenario exploration and teaching, not as a substitute for stock-specific
assessment or formal management advice.
