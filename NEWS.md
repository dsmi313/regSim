# regSim 0.2.0

* Faster simulations, with results that match the previous code to machine
  precision at the same seed:
    * `run_population_simulation()` computes all replicates together when
      `collect_full_output = TRUE` too, which is what the app uses, including
      regulation changes and density-dependent recruitment and growth. A
      1,000-replicate walleye run takes under half a second instead of 23
      (about 9 instead of 22 with density-dependent recruitment).
    * The unfished burn-in follows one cohort instead of stepping every year,
      and the harvest indicators and year-to-year CVs are computed for all
      replicates at once. `run_yield_curve()` is 3 to 4 times faster.
    * New `equilibrium_grid()` solves every length limit and exploitation rate
      together. The app's Length Limits tab uses it.

* White Crappie: a 305-mm (12-in.) minimum length limit replaces the 305-mm
  maximum length limit in every case-study script. No agency has used a
  maximum length limit for crappie; Mississippi uses a 12-in. minimum on its
  flood-control reservoirs.

* Manuscript figures: Figure 3 is now the Walleye regulations that keep SPR
  above 30% at U = 30% (violins with means and 2.5 to 97.5 percentiles, log
  YPR axis), and Figure 5 is the Largemouth Bass "levers" figure: what each
  regulation adds over no regulation at each discard mortality, and what
  raising D from 0.05 to 0.30 costs, in SPR and memorable fish. Figure 6
  draws see-through points, nudged slightly where they would cover each
  other. `scripts/sim_everything.R` now also makes the per-run supplementary
  figures.

* Cleanup: removed `scripts/plot_simulations.R` and `scripts/run_scenarios.R`,
  which nothing used, and the figure code that converted results saved by
  earlier versions (`to_per_R0()`, `short_scenario()`, the `Prop` column).
  Every regulation is in the main scripts, so `sim_everything.R` makes every
  result, figure, and table.

* Largemouth Bass no regulation at discard mortality 0.30 is in every run:
  `scripts/sensitivity_runs.R` now has it too (#115 added it to `lmb_sim.R`
  and the deterministic scripts), and the figures compare each regulation at
  D = 0.30 with no regulation at D = 0.30 (Figures 4 and 5 and the
  sensitivity overview), draw it gray and dashed, and give each bass
  regulation one point shape, filled at D = 0.05 and open at D = 0.30.

* The simulation scripts (`scripts/sim_setup.R`) and `install_packages.R`
  update FSA when the installed copy is older than 0.10.0, which regSim
  needs (`FSA::psdVal()` gained `group =` in 0.10.0). Installing regSim with
  `remotes::install_github(upgrade = FALSE)` does not update FSA, and an old
  copy stopped the runs with "unused argument (group = group)".
  `psd_lengths()` now says which FSA version is needed instead.

* Eggs are counted after the year's harvest and dead discards: fish spawn
  after fishing and before natural deaths, so SPR, egg production
  (`all_EggProd`), and the egg production behind density-dependent
  recruitment count only the fish that survive fishing that year. Eggs came
  from the population before the year's harvest. SPR is lower in every fished
  run: at the case-study main settings by a median of 0.13 for White
  Crappie, 0.04 for Walleye, and 0.05 for Largemouth Bass, and 21 of 180 runs
  at or above 30% SPR fall below it (`analysis/spawn-timing/`).
  `scripts/deterministic_grid.R` counts the Walleye eggs for Figure 3 the
  same way.
* The black bass default capture rate U₀ is 0.22, close to the annual
  capture rate of 23% that Kerns et al. (2015) estimated in central Florida.
  It had been derived by reading the 0.10 catch rate in `scripts/lmb_sim.R`
  as an exploitation rate; 0.10, 0.25, and 0.50 there are catch rates (U₀).
* A slot's lower edge is the limit itself, even below the 50% capture
  length. It was moved up to the capture length (`max(Harvlim, Capsize)`),
  so a protective slot starting below that length let anglers keep fish it
  should protect, and a harvest slot kept none of them. The case-study slots
  start above their capture lengths; the capture length x 1.25 sensitivity
  runs change for the Walleye 356 to 457 mm slot (its edge was 375 mm) and,
  by 1 mm, the crappie 254 to 356 mm slot.
* App fixes from a code review: the Results Summary, plots, and saved
  scenarios describe the settings the run used, not the sidebar as it is
  when they are shown or saved; the summary labels maximum length limits,
  and Regulation Change hides the new minimum length under a maximum limit,
  which has no minimum; the growth preset menu returns to Moderate when the
  species changes, matching the values it loads; uncertainty runs keep the
  regulation change (growth uncertainty dropped it), and the new U₀ gets
  the same relative draw as U₀; and the Length Limits tab checks its range
  before running instead of closing the session.
* `run_model_checks()` checks the exploitation rate U (the app passed U₀)
  and skips the SPR above 1.0 check when recruitment varies, since SPR can
  then top 1.0 by chance. The recruitment help says egg production, which
  the stock-recruitment curves use, not spawning stock biomass.
* Years to Simulate works: it sets the total years, the unfished burn-in of
  maximum age + 20 years plus the fished years (the app had ignored it and
  always ran maximum age + 120).
* The app fills in outputs it left blank: a Preferred Size input (set by
  the species presets and the FSA length lookup) gives PSD-P, PPR, and the
  incremental PSDs, and L-infinity and K give the length-based indicators
  of the harvest. RSD-X, which needs a length the app doesn't ask for, is
  left out of the downloaded results.
* The app sets parameter symbols in italics (U₀, U, M, K, L∞, t₀, R₀, h, τ,
  and the FAMS rates), including in the Results Summary.
* `install_packages.R --dev` installs FSA and rFAMS, which the app needs;
  the test setup finds the package from `tests/testthat`; and the README
  lists the current figure files.
* Fishing deaths are additive: each year the share of fish killed by fishing
  is harvest plus dead discards, U x Vharv + (U₀ x Vcap - U x Vharv) x D,
  since a fish is caught at most once a year and is either kept or released.
  The survival terms were multiplied before (the form of Allen et al. 2009,
  Eq. 6), which undercounted fishing deaths by harvest x dead discards and
  disagreed with the dead discards output (DPR). Results change slightly:
  little at the default settings, most with high capture rates, voluntary
  release and discard mortality together.
* Compare Scenarios labels a maximum length limit as a maximum (12" max); it
  showed the minimum length.
* The app writes the capture rate as U₀ (U with subscript 0) in every
  label, help text, table, and plot.
* App text corrections from a citation review: weight-length coefficients
  give weight in grams (the app said kg; the model converts to kg); the
  growth uncertainty option keeps L-infinity x K at its nominal value, which
  the app had called a Beverton-Holt relationship (it now cites the negative
  correlation of L-infinity and K, Helser and Lai 2004); the steepness help
  cites Myers et al. (1999) instead of an unsourced "typical" range; and the
  density-dependent growth help no longer points to a table in Ahrens et al.
  (2020). REFERENCES.md adds the sources behind the default discard
  mortality, recruitment CVs, and voluntary release; the White Crappie
  fecundity study (Bunnell et al. 2005) had 76 fish, not 65.
* Capture and exploitation rates follow Allen et al. (2009): the input the
  app used to call the exploitation rate U is the capture rate U0 (the share
  of fully vulnerable fish caught each year), and the exploitation rate is
  U = U0 x (1 - release), the share of legal fish harvested. The sidebar now
  shows U for the chosen U0 and release as they change, the Results Summary
  and Compare Scenarios table report U0, release and the run's U, and the
  `Ueff` output is labeled "Exploitation rate (U)", and the Per Recruit
  comparison with FAMS uses U as conditional fishing mortality (cf). Column
  names in the results (`U`, `Ueff`) are unchanged.
* New `harvest_exposure()`: the mean years a fish spends at lengths the
  regulation lets anglers keep before it first reaches a length, over the
  fish that reach it (natural mortality only). The app reports it for
  memorable and trophy length in the Per Recruit tab and the Compare
  Scenarios table, and `deterministic_grid.R` uses it for the exposure
  figures (Figure 6 and Figure S21, every species at its middle Ueff).
* Manuscript figures and tables all go to one folder, `figures/manuscript`.
  Largemouth Bass at 55% and 90% voluntary release are blocks within each
  figure (Figures 2, 4, 5 and 7, and side by side in the bass violin
  figures), so Walleye and White Crappie appear once. Every block compares
  regulations with no regulation at the same release share and catch rate,
  and effective exploitation (Ueff) is labeled with one decimal. Figure 1
  shows the lengths each regulation leaves open to harvest; Figure 3 has
  them under panel A. `sim_everything.R` builds Figures 1 to 7 and the
  main-result violins before the sensitivity runs and skips them on resume
  when they are current; `scripts/plot_main_saved.R` remakes them from saved
  results without simulating. On resume `sim_everything.R` reads the whole of
  `worker.log`, prints which simulations it skips and which it runs, and
  skips any the log shows finished with the same replicate count (delete an
  `.rds` file to rerun that script); a failed figure step is logged and the
  simulations go on. Plots preserve model curve coordinates and
  include an overview of sensitivity in regulation benefits. Resume checks
  and sensitivity checkpoints distinguish replicate counts.

* The app initializes voluntary release from each species preset and reports
  effective exploitation (`Ueff`). `U` is the annual catch probability for
  fully vulnerable fish; `Ueff` is harvest relative to legal fish available
  to catch. A fish can be caught at most once per model year.

* Builds on rFAMS and FSA, now imported (FSAdata suggested):
  `natural_mortality_estimates()` (`rFAMS::est_natmort()`, `FSA::metaM()`),
  `fams_mortality()` (`rFAMS::seeMorts()`), `make_rec_pattern()`
  (`rFAMS::genRecruits()`), `fit_growth()` (`FSA::findGrowthStarts()`,
  `FSA::makeGrowthFun()`, plus the growth CV), `fit_weight_length()`, and
  `psd_lengths()` and `psd_species()` (`FSA::psdVal()`, `FSA::PSDlit`).
* `run_population_simulation()` options, all off by default with results and
  random draws unchanged: `release_legal` (share of legal fish released by
  choice; they die at `DisMort`), `release_length` (release only fish at or
  above a length, such as memorable size), `sr_model = "ricker"` (Ricker
  stock-recruitment in steepness form), `rec_rho` (autocorrelated log
  recruitment deviations from the same draws), `rec_pattern` (recruitment
  multipliers for the fished years), and `change_year` with `regulation2`
  (a new U, discard mortality, vulnerability or release share part way
  through a run). `sim_df` gains `BB0`, biomass of all fish relative to
  unfished; full output gains `all_BB0` and `all_Recruit`.
* New helpers: `preset_inputs()` (run arguments from the presets),
  `per_recruit_profile()` (per-recruit numbers, biomass, harvest and yield by
  age and length), `length_reach()` (fish per recruit reaching lengths of
  interest), `length_limit_grid()` (outputs over minimum length and U), and
  `transition_years()` (years to a new level after a change).
* Natural mortality presets for crappie, Walleye, and catfish now come from growth with
  Then et al.'s (2015) modified Pauly length equation without temperature
  (`FSA::metaM()` method `"PaulyLNoT"`: M = 4.118 K^0.73 Linf^-0.33, Linf in
  cm), rounded to 0.001. FSA's documentation gives it as their preferred
  method when maximum age is not known. Slow, moderate, and fast M: White
  Crappie 0.570, 0.620, 0.967 (was M = K: 0.325, 0.374, 0.691); Black Crappie
  0.353, 0.441, 0.704 (was 0.184, 0.243, 0.447); Walleye 0.320, 0.382, 0.486
  (was 1.5K: 0.324, 0.393, 0.513); Channel Catfish 0.197, 0.288, 0.385 (was
  1.5K: 0.177, 0.251, 0.342); Blue Catfish 0.092, 0.130, 0.151 (was 1.5K:
  0.077, 0.119, 0.143). Black bass M (Beamesderfer and North 1995) is
  unchanged. Crappie, Walleye, and catfish results change.
* Species presets take their stock, quality, preferred, memorable and trophy
  lengths from FSA's PSDlit table (`psd_lengths()`), which gives Gabelhouse
  (1984) as the source for every preset species. The lengths are the same as
  before, so no results change. The Guy et al. (2007) citation is removed;
  PSD terminology is credited to Neumann et al. (2012).
* Fix: `run_yield_curve()` total yield is YPR x Ro. YPR is now per
  unfished recruit, so YPR x Recruit counted lost recruitment twice in the
  MSY plot.
* App (both copies): length categories from FSA's PSDlit, natural mortality
  estimates from rFAMS and FSA, growth and weight-length fits from an
  uploaded CSV (with a Lake Erie Walleye example file built from FSAdata),
  recruitment patterns, Ricker stock-recruitment, voluntary release of any
  legal fish or only memorable- or trophy-size fish, a regulation change with years to the new level, B/B0 and
  recruits on the Results and Time Series tabs, and two new tabs: Per
  Recruit (profiles by age and length, fish reaching lengths of interest,
  FAMS mortality conversions) and Length Limits (a grid over minimum length
  and U).
* `scripts/rfams_complements.R` draws a regSim figure for each figure in the
  rFAMS articles plus the new options, including release of memorable-size
  fish only (C15); `scripts/benchmark_rfams.R` compares regSim yield per
  recruit with `rFAMS::yprBH_MinLL()`; `scripts/m_estimates.R` compares every
  `FSA::metaM()` natural mortality method with the preset M for each species
  and growth rate (C16); `scripts/erie_walleye_example.R`
  writes the Lake Erie Walleye example file without storing the data.
* Help pages (`man/`), a pkgdown configuration with an article on building on
  rFAMS and FSA, and `inst/CITATION`.

* Per-recruit outputs are now per unfished recruit: YPR, QPR, MPR, TPR and the
  pooled per-recruit outputs (PPR, HPR, CPR and others) divide by unfished
  recruitment (Ro) times the number of summary years, not by the recruits the
  replicate actually produced. Without density-dependent recruitment and with
  constant recruitment the two are identical. With density-dependent
  recruitment, yield now falls as recruitment falls (it used to stay at the
  per-recruit value however few recruits there were); with variable
  recruitment, means are about the same and replicate spread now includes
  recruitment variation. `sim_df` gains an `Ro` column so saved results show
  which definition they use; the `Recruit` column is still the mean recruits
  produced. Results saved before this change can be converted with
  YPR x Recruit / Ro (the same for QPR, MPR, and TPR).

* Citation check (no model values changed). Crappie M = K is now credited to
  Smith et al. (2025), where the mean of several M estimators was roughly K
  (Supplement 1), not Pauly (1980); M = 1.5K is described as
  Jensen's (1996) theoretical ratio, not a median for freshwater fishes; the
  Beamesderfer and North (1995) notes now give the 40 and 29 populations with
  M estimates and say the 23-35% shortfall is for Pauly's regression; the
  Allen and Pine (2000) Largemouth Bass record is described as the
  Beamesderfer and North 75th-percentile curve, not a single-lake fit; the
  Walleye fecundity exponent note gives 9 study-years, as
  `derive_presets.R` computes; the White Crappie maturity note cites
  Bunnell et al. (2005), Meyer et al. (2021) and Hammers and Miranda (1991).
  In the app, Smith et al. (2025) is cited as Fisheries 50:151-162, the tau
  help text matches Ahrens et al. (2020, Table 2), the maturity ogive is
  called cumulative normal, the 40% and 30% SPR reference lines cite Harford
  et al. (2019) and Prince and Hordyk (2019) for 40% and Dotson et al. (2009)
  and Smith et al. (2025) for 30%, PSD and PSD-M also cite Neumann et al.
  (2012), and the About tab lists a full reference for every work the app
  cites.
* Experimental density-dependent growth (`enable_ddg`, `ddg_tau` in
  `run_population_simulation()`, `run_yield_curve()`,
  `run_uncertainty_simulation()`, and the app under Growth Dynamics). Each
  year L-infinity is multiplied by tau / (1 + eta N), N = total fish, eta =
  (tau - 1) / unfished N (Walters and Post 1993 form as used by Ahrens et al.
  2020); K is unchanged, growth follows Ford-Walford toward that year's
  L-infinity, and M follows through length-based M. tau runs 1 to 1.5,
  default 1.11 (Lorenzen and Enberg 2002 via Ahrens et al.). Off by default,
  so no results change; with tau = 1 or at unfished density it reproduces the
  base model exactly.
* Growth presets for every species are now built from the records in
  `inst/extdata/growth_records.csv` by `inst/extdata/growth_defaults.R`,
  which writes `inst/extdata/growth_defaults.csv`; a test checks that
  `get_growth_preset()` matches that file. Rule for pooled species: slow =
  75th percentile Linf with 25th percentile K and t0, moderate = medians,
  fast = 25th percentile Linf with 75th percentile K and t0 (R's default
  quantile, the same as Excel's QUARTILE.INC).
* Walleye growth now pools 44 FishBase records with the 74 populations in
  Quist et al. (2003, Table A.1; sexes combined). Two FishBase records that
  duplicate Quist populations (Glen Elder Reservoir, Deep Creek Lake) are
  left out. Slow 779 mm / K 0.216 / t0 -0.62, moderate 694 / 0.262 / -0.33,
  fast 603 / 0.342 / 0.00 (was 750 / 0.25 / -0.66, 683 / 0.31 / -0.52,
  622 / 0.39 / -0.20); M = 1.5 K. Rerun the Walleye simulations,
  `deterministic_grid.R` and the figures.
* Black Crappie, Smallmouth Bass and both catfishes are recomputed from the
  same FishBase records with the rule above (the old values did not come out
  of the records). Black Crappie: 403 / 0.184, 381 / 0.243, 356 / 0.447
  (M = K). Smallmouth Bass: 606 / 0.150 / -0.49, 525 / 0.170 / -0.33,
  507 / 0.210 / 0.03. Channel Catfish: 888 / 0.118 / -0.89, 602 / 0.167 /
  -0.62, 500 / 0.228 / -0.50. Blue Catfish: 1396 / 0.051 / -1.83,
  1300 / 0.079 / -1.32, 1234 / 0.095 / -0.72. White Crappie and Largemouth
  Bass are unchanged.
* The app's About tab and the sim script headers describe where each growth
  preset comes from, and the White Crappie comments now say slow and moderate
  growth are Allen and Miranda (1995) and fast growth is the Texas curve.
* SPR is again fished egg production divided by unfished equilibrium egg
  production (the average over the last 10 years of the deterministic,
  unfished burn-in), so recruitment variability shows in SPR and single
  replicates can exceed 1. The earlier change that divided by the eggs the
  same recruits would have produced unfished is undone, with its two tests.
  With constant recruitment both give the traditional per-recruit SPR.
* New case-study regulations, at most five per species. White Crappie: no
  regulation, 254-mm and 279-mm minimum length limits, a 305-mm maximum
  length limit, and a 254-356 mm harvest slot. Walleye: no regulation, 457-
  and 508-mm minimum length limits, and 356-457 and 406-559 mm harvest slots
  (no regulation replaces the 356-mm minimum, so every species is compared
  with no regulation). Largemouth
  Bass: no regulation, a 305-mm minimum length limit, and a 305-508 mm
  protected slot, the last two at discard mortality 0.05 and 0.30 (high
  discard mortality was 0.20; 0.30 tests the threshold in Allen, Walters and
  Myers 2008). Scenario names in the results are now the labels the figures
  use (for example "Min. 254 mm", "Min. 305 mm, D = 0.30"); results saved
  with the older names are still read.
* New `scripts/deterministic_grid.R`: every regulation at every growth rate
  across exploitation rates from 0 to 100% in steps of 1% with constant
  recruitment, the years fish are open to harvest before memorable and trophy
  length, and Walleye egg production by length. `sim_everything.R` runs it
  first.
* New manuscript figures (`scripts/manuscript_figures.R`, one function per
  figure in `scripts/figure_functions.R`): model inputs by length, with the
  unfished length distribution at each growth rate; SPR against
  yield per recruit; Walleye eggs and mega-spawners; change from no
  regulation; Largemouth Bass gains in memorable fish, SPR and yield over no
  regulation at both discard mortalities; White Crappie exposure to harvest
  before memorable size; and the exposure figures for every species (S1,
  S2). The violin figures stay, for the main runs and every sensitivity run.
  Figures
  carry no title text; captions are in `scripts/figure_captions.md`. Each
  regulation keeps one color in every figure, and regulations run from least
  to most restrictive (by SPR at the middle exploitation rate, averaged over
  growth rates), with no regulation first.
* The sensitivity-run table takes fecundity exponents and natural mortality
  from the presets (the fecundity text had the old exponents).

* New size-structure outputs: PSD (the proportion of stock-size fish that are
  quality size, averaged over the final 50 years like PSD-M) and quality fish
  per 100 recruits (`QPR`, computed like `MPR` with the quality length as the
  cutoff). QPR counts a fish in every year it is quality size, so it can
  exceed 100. Species presets gain `quality_size`, the Gabelhouse (1984)
  quality length (crappies 200 mm, Walleye 380, Largemouth Bass 300,
  Smallmouth Bass 280, Channel Catfish 410, Blue Catfish 510).
  `make_vulnerability_curves()` takes an optional `quality_size` and returns
  `quality_bins`; `run_population_simulation()` takes `quality_bins` and adds
  `PSD` and `QPR` to `sim_df` (all three code paths, `NA` when no quality
  length is given) and `all_PSD` and `all_QPR` to the full output.
  `run_yield_curve()`, `run_uncertainty_simulation()`,
  `summarize_timeseries()`, `summarize_uncertainty_timeseries()` (new optional
  `psd_list` and `qpr_list`), `summarize_uncertainty_results()` and
  `summarize_length_data()` (`VulQuality`) carry them through. The app has a
  Quality Size input between Stock Size and Memorable Size (set by the species
  presets) and shows PSD and QPR on the Results Summary, Time Series,
  Population Structure, Compare Scenarios and Yield Curves tabs.
* The simulation scripts pass the quality length, so the results files gain
  `PSD` and `QPR` columns; the scripts stop if the installed regSim does not
  report them, and the figure scripts stop if a results file predates them.
  `all_results_summary.csv` reports PSD, PSD-M, QPR, MPR and TPR, and
  `supplementary_table_sensitivity.csv` adds PSD, PSD-M and QPR. The second
  figure for each species is now PSD, MPR and TPR
  (`figures/<species>_psd_mpr_tpr.png`, and the same in `supp figures`), with
  PSD on a linear axis in whole numbers. Rerun `scripts/sim_everything.R`.
* The app's About tab shows the regSim version. Input ranges now cover every
  species preset (memorable size up to 1,500 mm, L-infinity up to 2,000 mm,
  t0 down to -3; the catfish presets were outside the old ranges). The app
  cites Kerns et al. (2015), as the manuscript does, for keeping Largemouth
  Bass capture sigmoid (capture and fishing mortality rates from angler tag
  returns did not differ between 350 to 500 mm and longer fish), in place of
  Pullen (2024).
* README updated for TPR, the case-study scripts and figures, and the package
  layout.
* New size-structure output: trophy fish per 100 recruits (`TPR`), computed
  like `MPR` with the trophy length as the cutoff. Species presets gain
  `trophy_size`, the Gabelhouse (1984) trophy length (crappies 380 mm,
  Walleye 760, Largemouth Bass 630, Smallmouth Bass 510, Channel Catfish 910,
  Blue Catfish 1140). `make_vulnerability_curves()` takes an optional
  `trophy_size` and returns `trophy_bins`; `run_population_simulation()` takes
  `trophy_bins` and adds `TPR` to `sim_df` (all three code paths, `NA` when no
  trophy length is given) and `all_TPR` to the full output.
  `run_yield_curve()`, `run_uncertainty_simulation()`,
  `summarize_timeseries()`, `summarize_uncertainty_timeseries()` (new optional
  `tpr_list`), `summarize_uncertainty_results()` and
  `summarize_length_data()` (`VulTrophy`) carry it through. The app has a
  Trophy Size input (set by the species presets) and shows TPR next to MPR on
  the Results, Time Series, Population Structure, Compare Scenarios and Yield
  Curves tabs.
* The simulation scripts pass the trophy length, so the results files gain a
  `TPR` column. `all_results_summary.csv` and
  `supplementary_table_sensitivity.csv` report TPR next to MPR. The simulation
  scripts stop if the installed regSim does not report TPR, and the figure
  scripts stop if a results file predates it. Rerun
  `scripts/sim_everything.R`.
* New figure layout. The manuscript has six violin figures, two per species
  (`figures/<species>_spr_ypr.png` and `figures/<species>_mpr_tpr.png`, for
  crappie, walleye and lmb), each with one row per growth rate and the
  regulations side by side at each of the three exploitation rates. Each
  column shares one y-axis across the growth rows. SPR runs from 0 with the
  30% line; MPR and TPR, and YPR for Walleye and Largemouth Bass, use log10
  axes so small values stay readable (crappie YPR stays linear). All come from `make_violin_figure(df, species_key, metrics)`,
  which replaces the per-species violin figures and `make_mpr_tpr_figure()`.
  The supplement has the same two figures for every species in every
  sensitivity run (`supp figures/<run>_<species>_spr_ypr.png` and
  `_mpr_tpr.png`). The line figures and `make_line_figure()` are gone.
* The scripts in `scripts/` find the regSim folder themselves: if R is not
  already in it, they move to `Shiny/regSim` in the computer's OneDrive
  folder, taken from the system (`OneDrive` environment variable), so they
  run under any Windows user name.
* Manuscript and supplementary figures set the variables *D* and *U* in
  italics (facet strips, scenario labels and the exploitation-rate axis
  title).

* New size-structure output: memorable fish per 100 recruits (`MPR`), the
  number of memorable-size fish in the population summed over the final 50
  years, divided by recruitment over the same years, times 100. It is a ratio
  of sums like YPR, so it keeps the per-recruit framing, and unlike PSD-M it
  does not rise when anglers remove smaller stock-size fish or when
  recruitment drops. `run_population_simulation()` adds `MPR` to `sim_df` (all
  three code paths) and `all_MPR` (annual values that average to `MPR`) to the
  full output; `run_yield_curve()`, `run_uncertainty_simulation()`,
  `summarize_timeseries()`, `summarize_uncertainty_timeseries()` (new optional
  `mpr_list`) and `summarize_uncertainty_results()` carry it through. PSD-M is
  unchanged. The app shows MPR next to PSD-M on the Results, Time Series,
  Compare Scenarios and Yield Curves tabs.
* The manuscript and supplementary figures now plot MPR instead of PSD-M, and
  `supplementary_table_sensitivity.csv` reports MPR (main, sensitivity, and
  percent change) instead of PSD-M. `all_results_summary.csv` gains MPR
  columns and keeps PSD-M for reference. The simulation scripts stop with a
  message if the installed regSim does not report MPR, and the figure scripts
  stop if a results file predates it. Rerun `scripts/sim_everything.R`.

* `run_population_simulation()` computes all replicates at once when
  `collect_full_output = FALSE` and density-dependent recruitment is off (the
  case-study settings). Abundance in each year is a weighted sum of earlier
  recruitment draws, so the year-by-year replicate loop is not needed. Results
  match the loop to machine precision at the same seed. One 10,000-replicate
  combination now takes under half a second instead of 45 seconds to over 4
  minutes, and `scripts/sim_everything.R` (all case studies, sensitivity runs,
  and figures) takes about 4 minutes on two cores.

* PSD-M now uses length cutoffs, as field PSD-M does (Gabelhouse 1984): a fish
  counts as memorable size once it reaches memorable length, and as stock size
  once it reaches stock length. `make_vulnerability_curves()` previously gave
  partial credit on logistic curves (scale 10% of each cutoff length), which
  counted many fish below memorable length and inflated PSD-M. A length bin
  that straddles a cutoff counts for the share of the bin at or above it. The
  app uses the same function, so its PSD-M changes too. Every case study and
  sensitivity run needs to be rerun; `scripts/sim_everything.R` runs them all
  on four workers and logs progress to `worker.log`.

* The vulnerability-by-length plot labels the memorable-size curve "VulMem"
  (was "VulTrophy"), and the length summary column is now `VulMem`. The plot
  caption describes the gold curve.

* All simulation scripts (`crappie_sim*.R`, `walleye_sim*.R`, `lmb_sim.R`,
  `run_scenarios.R`, `sensitivity_runs.R`) now use a capture curve spread of
  10% of the 50% capture length (`cap_spread = 0.10`; Allen et al. 2013)
  instead of 1%. Every case study and sensitivity run needs to be rerun. The
  app default is also 10%; the `make_vulnerability_curves()` default stays
  0.01.

* New `scripts/supplementary_figures.R` makes the manuscript line and violin
  figures for every sensitivity run (growth CV 0.10 and 0.20, no dome, fixed
  natural mortality, fecundity exponent 1.0, Walleye dome 560-620 mm,
  largemouth bass dome) and saves them, with `figure_index.csv`, in the
  "supp figures" folder. Figure code shared with `manuscript_figures.R` moved
  to `scripts/figure_functions.R`. `manuscript_figures.R` also writes
  `supplementary_table_sensitivity_runs.csv`, describing each sensitivity run.

* Capture vulnerability shape is now adjustable. `make_vulnerability_curves()`
  gains `cap_spread` (spread of the capture logistic as a fraction of the 50%
  capture length; default 0.01, near knife-edge; Allen et al. 2013 used 0.10)
  and an optional dome (`dome_start`, `dome_half`) that lowers capture
  vulnerability for the largest fish, as reported for crappie angling (Miranda
  and Dorr 2000). The dome is off by default. The app has matching inputs under
  Vulnerability & Selectivity, and the simulation scripts have `cap_spread`,
  `dome_start`, and `dome_half` settings near the top. Harvest edges stay near
  knife-edge.
* Species presets now carry dome defaults (`dome_on`, `dome_start`,
  `dome_half`). The dome is on for crappie (300 and 360 mm; Miranda and Dorr
  2000, Table 2 logistic fits) and Walleye (430 and 600 mm; Serns and
  Kempinger 1981, Table 3), and off for other species. Largemouth bass stay
  sigmoid because tag returns show no decline for large bass (Pullen 2024).
  Placeholder lengths for the other species start the decline at memorable
  length and reach 50% at L-infinity (channel catfish: 1.2 times memorable).
  Selecting a species in the app sets the dome checkbox and lengths, and the
  simulation scripts read them from the preset. This changes crappie and
  Walleye script results.
* New scripts for the manuscript analysis. `scripts/crappie_sim_dome.R` and
  `scripts/walleye_sim_dome.R` rerun the case studies with dome-shaped capture
  (main results) and save `*_sim_results_dome.rds`; `crappie_sim.R` and
  `walleye_sim.R` keep the original no-dome runs. `scripts/sensitivity_runs.R`
  runs fixed natural mortality, isometric fecundity, an alternative Walleye
  dome (560-620 mm), and a placeholder largemouth bass dome, and saves
  `scripts/sensitivity_results.rds`. `scripts/manuscript_figures.R` now builds
  the figures from the main results and writes `all_results_summary.csv`
  (every run) and `supplementary_table_sensitivity.csv` (each sensitivity run
  next to the main result).
* Harvest-slot harvest vulnerability is now multiplied by capture
  vulnerability, as in every other regulation. With the default capture curve
  this changes harvest vulnerability by less than 1e-7, so published results
  are unchanged; it matters once the capture curve is widened or domed.
* Corrected stale capture-length comments in `scripts/walleye_sim.R` (300 mm)
  and `scripts/lmb_sim.R` (200 mm) to match the species presets.

* `inst/extdata/lmb_growth_presets.xlsx` now includes the source tables behind
  the refitted Largemouth Bass growth records: Porak et al. (1986) Table 5 and
  Beamesderfer and North (1995) Table A.1 (largemouth bass rows), each checked
  against the published pages. The new script
  `inst/extdata/lmb_growth_refits.R` refits those curves from the workbook
  sheets and compares them with the Records sheet (all 6 Porak lakes and all
  42 Table A.1 states match). The Records and Sources sheets now cite that
  script for these fits. Preset values are unchanged. The script needs readxl.

* The size-structure output is now called PSD-M (proportional size
  distribution of memorable-size fish; Gabelhouse 1984, Guy et al. 2007)
  throughout the app, the manuscript figures, the documentation, and the code,
  replacing "proportion memorable". The calculation is unchanged.
  **Breaking:** output columns are renamed `Prop` -> `PSDM` (in
  `run_population_simulation()$sim_df` and `run_uncertainty_simulation()`),
  `all_Prop` -> `all_PSDM`, and `Prop_mean`/`Prop_sd`/`Prop_n` -> `PSDM_mean`/
  `PSDM_sd`/`PSDM_n` (in `run_yield_curve()` and the time-series summaries).
  `scripts/manuscript_figures.R` still reads results saved with `Prop`.

* Largemouth Bass now has separate northern and southern presets, shown in the
  app as "Largemouth Bass (North)" (`lmb_north`) and "Largemouth Bass (South)"
  (`lmb_south`). The old `lmb` key is removed. The previous Largemouth Bass
  presets were quartiles of all FishBase records, northern and southern mixed.
  Each region now has its own pool: South = 37 N or below, North = above 37 N
  (New Mexico kept North for its 1,396 m elevation). Linf and K pools use the
  Beamesderfer and North (1995, Table A.2) state means plus single-lake fits
  (North n = 26, South n = 21); slow = 75th pct Linf with 25th pct K,
  moderate = medians, fast = 25th pct Linf with 75th pct K. t0 is ordered the
  same way from records with an estimated t0 (state values from free-t0
  refits of Beamesderfer and North Table A.1). North: Linf 687/591/556 mm,
  K 0.143/0.185/0.220, t0 -0.15/0.05/0.18. South: Linf 666/619/563 mm,
  K 0.160/0.254/0.280, t0 -0.75/-0.33/-0.07. M stays 0.46 for both.
* Every record, its source, and the percentile formulas are in
  `inst/extdata/lmb_growth_presets.xlsx`. The app's About tab describes how the
  presets were built.
* `scripts/lmb_sim.R` now uses the southern presets, and the manuscript case
  study (`scripts/manuscript_figures.R`) uses southern moderate growth instead
  of the old fast growth. Rerun `lmb_sim.R` and `manuscript_figures.R` to
  regenerate the Largemouth Bass results and figures.
* Comments now say the black bass M values (0.46 and 0.43) are the
  Beamesderfer and North (1995) Table 2 means; the medians are 0.42 and 0.39.

* Walleye and Largemouth Bass growth presets updated to the current FishBase
  quartiles (records not flagged questionable, pulled Nov 23, 2026): K at the
  25th/50th/75th percentiles for slow/moderate/fast, with Linf inversely
  paired. Walleye: K 0.25/0.31/0.39, Linf 750/683/622 mm (was 0.24/0.32/0.43,
  748/683/615). Largemouth Bass: K 0.16/0.21/0.28, Linf 640/592/554 mm (was
  0.17/0.22/0.28, 638/584/540). Walleye M stays 1.5K; Largemouth Bass M stays
  0.46.
* Growth variability is now a coefficient of variation in length at age
  (default 0.15), replacing the CV on the annual growth increment. At each
  age, length has SD = CV x mean length at age, so absolute spread grows with
  age and individual fish can exceed Linf. `make_growth_matrix()` takes a new
  required `Amax` argument and returns one transition matrix per age
  (an L x L x (Amax - 1) array). `run_population_simulation()` uses the
  age-specific matrices and still accepts a single L x L matrix. The old CV on
  the increment collapsed toward zero near Linf, so no fish could grow past it.
* Harvest slot, protective slot and maximum length edges now use SD = 1% of
  the edge length, like the capture and minimum length curves (they were a
  fixed 0.01 mm). A slot and a minimum sharing a lower limit now treat it the
  same; previously the slot harvested more fish in the bin just above the
  limit.
* Proportion memorable is now memorable-size fish divided by stock-size fish
  (an RSD-M-type index; Gabelhouse 1984), not divided by every fish in the
  population. Species presets gain `stock_size`, and stock and memorable sizes
  now use the Gabelhouse (1984) metric lengths: stock 130 (crappies), 250
  (Walleye), 200 (Largemouth Bass), 180 (Smallmouth Bass), 280 (Channel
  Catfish), 300 mm (Blue Catfish); memorable 300, 630, 510, 430, 710 and
  890 mm (previously inch conversions: 305, 635, 508, 432, 711, 889 mm).
  `make_vulnerability_curves(stock_size =)` returns `stockvul_bins`, which
  `run_population_simulation()`, `run_yield_curve()` and
  `run_uncertainty_simulation()` accept; the app has a Stock Size input.
* Recruitment noise under density-dependent recruitment is now mean-corrected
  (meanlog = -sigma^2 / 2), like the default path. It inflated mean
  recruitment by exp(sigma^2 / 2) (1.28x crappie, 1.49x Walleye, 1.12x
  Largemouth Bass). The case studies don't use DDR.
* App help text for steepness had its meaning reversed and now reads
  correctly; the depensation text now gives the actual formula.
* `make_length_bins()` spans 0 to 1.6 x Linf by default (was 1.2) so the
  length grid holds fish larger than Linf; `max_mult = 1.2` restores the old
  grid.
* Case-study scripts run growth CV 0.10, 0.15 and 0.20 as a sensitivity
  factor and tag results with `growth_cv`; `manuscript_figures.R` plots
  CV = 0.15 and writes all three to Supplementary Table S1.
* YPR is now total yield over the final 50 years divided by total recruits
  over the same years. The previous mean of annual yield / recruits ratios
  inflated YPR by about 1 + rec_cv^2 under stochastic recruitment. The app's
  YPR time series now averages to the reported YPR (#53).
* Largemouth Bass and Smallmouth Bass presets use fixed species-median natural
  mortality from Beamesderfer and North (1995): M = 0.46 and 0.43, held
  constant across growth scenarios, in place of M = 1.5K (#52).
* "Traditional slot" is now "harvest slot" throughout the app, code and
  scripts (`slot_type = "harvest"`). `slot_type = "traditional"` still works
  as the old name.
* Adds `scripts/manuscript_figures.R`, which builds manuscript Figures 1-6
  and Supplementary Table S1 from the case-study results.
* Case-study scripts set a fixed seed so reruns reproduce the published
  numbers.

# regSim 0.1.0

* Initial version.
