# Type 2 (continuous) harvest check

`run_population_simulation()` takes two new arguments on this branch:

- `harvest_timing`: `"pulse"` (default, type 1, regSim as published) or `"continuous"` (type 2, as in FAMS and rFAMS).
- `spawn_time`: with continuous fishing, the share of the year gone when fish spawn (0 = before any deaths, 1 = after all of them).

With the default, every result is unchanged.

## How continuous fishing works

For each 10-mm length bin, the pulse's share killed by fishing, d = harvest + dead discards, becomes the instantaneous rate F = -ln(1 - d). F is split between harvest and release deaths in the same proportions. The bin dies at Z = F + M. Harvest, catch, and dead discards follow the Baranov catch equation, rate / Z x (1 - exp(-Z)). With no natural deaths this equals the pulse, so U keeps its meaning as conditional fishing mortality.

## What the comparison runs

`type2_compare.R` runs every case-study regulation at slow, moderate, and fast growth with constant recruitment, four ways:

| Method | U input | Spawning |
| --- | --- | --- |
| pulse | as in the paper | after fishing, before natural deaths |
| cont_same_U | same U | before any deaths |
| cont_matched_U | raised until realized exploitation of legal fish (Ueff) equals the pulse run's | before any deaths |
| cont_matched_end | as cont_matched_U | after all deaths |

Two crappie no-limit runs at U 70% (slow and moderate growth) can't reach the pulse's realized exploitation under continuous fishing, so they have no matched rows.

## Results (moderate growth)

- **White Crappie:** the SPR ranking is the same in every version. With exploitation matched and spawning before deaths, SPR rises 4 to 10 points. The 254-mm minimum at U 70% goes from 25.5% to 35.8% and passes 30%.
- **Walleye:** at U 50% with exploitation matched, the 457-mm minimum rises from 29.0% to 31.7% and passes 30%. The 406-559 slot falls from 29.4% to 28.5%. The 508-mm minimum and the 356-457 slot swap first and second place at U 30% and 50% (44.3% vs 37.3% at U 50%).
- **Largemouth Bass:** the protected slot stays first. At 90% release and D 0.30, the 305-mm minimum and the slot swap fourth and fifth place.
- **Spawning time matters more than harvest timing for SPR:** spawning after all deaths lowers SPR by 6 to 40 points against the pulse.
- **Yield:** with the same U input, YPR is 11% to 29% lower than the pulse.

Files: `output/type2_runs.csv` (every run) and `output/type2_summary.csv` (rank and 30% SPR changes against the pulse, all growth rates).
