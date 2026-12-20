# Type 2 (continuous) harvest check

`run_population_simulation()` takes two new arguments on this branch:

- `harvest_timing`: `"pulse"` (default, type 1, regSim as published) or `"continuous"` (type 2, as in FAMS and rFAMS).
- `spawn_time`: when fish spawn, so when eggs are counted. `NULL` (default) keeps regSim as published for pulse fishing (after the harvest, before natural deaths) and means before any deaths for continuous fishing. 0 is before any deaths of the year and 1 is after all of them, for either timing.

Unfished (burn-in) eggs are counted at the same point as fished eggs, so SPR compares like with like. With the defaults, every result is unchanged.

## How continuous fishing works

For each 10-mm length bin, the pulse's share killed by fishing, d = harvest + dead discards, becomes the instantaneous rate F = -ln(1 - d). F is split between harvest and release deaths in the same proportions. The bin dies at Z = F + M. Harvest, catch, and dead discards follow the Baranov catch equation, rate / Z x (1 - exp(-Z)). With no natural deaths this equals the pulse, so U keeps its meaning as conditional fishing mortality.

## Matched 2 x 2 (type2_2x2.R)

Harvest timing (type 1 pulse, type 2 continuous) crossed with spawning point (before any deaths of the year, after all of them), plus regSim as published. Moderate growth, 10,000 runs per cell.

Matching:

- **Recruitment:** every cell of a case uses the same seed, so the same draws.
- **Inputs:** growth, M, vulnerability, release, discard mortality, and every other setting are identical.
- **Harvest:** type 2's U input is raised until its realized exploitation equals type 1's. Realized exploitation (Ueff) is fish harvested divided by legal fish at the start of the year (legal before voluntary release), summed over the final 50 years. The `Ueff` column shows it for every cell.
- **Unfished baseline:** eggs counted at the same point as in the fished runs.

Two SPR tests are reported separately:

- `pct_runs_below30`: share of runs whose 50-year mean SPR is below 30% (the manuscript's Methods test).
- `pct_years_below30`: share of individual years (final 50 years, all runs) with egg output below 30% of unfished. This is a simulated annual egg-output crossing, not a probability of recruitment failure.

Crappie 254-mm minimum at U 70%: mean SPR, then % of runs below 30%, then % of years below 30%.

| Spawning point | Type 1 | Type 2 |
| --- | --- | --- |
| Before any deaths | 41.0, 0.2, 25.7 | 35.8, 6.0, 41.5 |
| After all deaths | 23.1, 99.2, 82.7 | 17.4, 100, 94.4 |
| As published (type 1 only) | 25.5, 93.5, 74.8 | |

Walleye 457-mm minimum at U 50%, same layout:

| Spawning point | Type 1 | Type 2 |
| --- | --- | --- |
| Before any deaths | 36.8, 9.2, 35.0 | 31.7, 39.0, 53.2 |
| After all deaths | 28.7, 65.7, 63.5 | 23.2, 96.2, 83.5 |
| As published (type 1 only) | 29.0, 62.1, 62.1 | |

What the 2 x 2 shows:

- **Spawning point drives the change.** Moving spawning from after to before the year's deaths raises mean SPR by 1.6 to 18.6 points across every case and both timings. The earlier "94% to 6%" crappie shift compared type 1 as published (eggs after fishing) with type 2 with eggs before any deaths, so it mixed both changes.
- **At a matched spawning point, type 2 lowers SPR.** Mean SPR is 3.9 to 9.4 points lower under type 2 than type 1 in every case and at both spawning points.
- **Published regSim sits close to "after all deaths".** Its eggs are counted after the harvest pulse, which takes most of the year's deaths at these exploitation rates.
- **Rankings:** crappie and bass rankings are the same in every cell. In Walleye, the close pairs (508 mm against the 356-457 slot, and 457 mm against the 406-559 slot) swap in some cells.
- Agreement with Smith et al. (2025) or rFAMS is not evidence that either timing better represents these fisheries. That depends on when harvest and spawning actually happen in them.

Files: `output/type2_2x2.csv` (every cell), `output/type2_runs.csv` and `output/type2_summary.csv` (constant recruitment, all growth rates), and `output/type2_stochastic.csv` (10,000 runs, published type 1 against type 2 with spawning before deaths).
