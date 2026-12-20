# regSim compared with rFAMS and with Smith et al. (2025)

Two scripts, each runs top to bottom from the regSim folder and writes its results to `output/`.

| Script | What it does | Time |
| --- | --- | --- |
| `rfams_full_check.R` | Yield per recruit from regSim and rFAMS for every case-study species, growth rate, and length limit, at U = 0.05 to 0.95 (627 matched runs), plus a step-by-step breakdown of the differences | about 8 minutes |
| `slot_timing.R` | Why slots differ most: time each fish spends in a slot under each model, and the bass protected slot split into fish below and above it | a few seconds |
| `smith_comparison.R` | Re-codes Smith et al.'s 2025 crappie model, then moves it toward regSim one assumption at a time, and regSim toward it, until the two agree | about 1 minute |

Needs regSim, rFAMS 0.0.5, FSA 0.10.0 or later. Results here came from regSim commit df0315c in R 4.3.3.

## How regSim and rFAMS differ

| Feature | regSim | rFAMS (yprBH_MinLL, yprBH_SlotLL) |
| --- | --- | --- |
| Structure | 10-mm length bins; fish keep their relative size as they grow | Ages; every fish on the von Bertalanffy curve |
| When fish are harvested | Once a year, at the start of the year | All through the year |
| Weight of a harvested fish | Its length at the start of the year | Grows through the year |
| When a fish becomes legal | First birthday at or above the limit | The moment it reaches the limit |
| Natural mortality | Size-based (Lorenzen) in the paper; constant here | Constant |
| Catch and release | Separate catch and harvest curves, voluntary release, discard deaths | One fishing rate by zone; no discard deaths in these functions |
| Dome-shaped catch | Yes | No |
| Recruitment | Random in the paper; constant here | Constant (random only in dpmBH_MinLL) |
| Slot above L-infinity | Allowed | Refused; here it is run as a minimum limit |

The check matches everything it can: same growth, weight-length, constant M, knife-edge limit, no release or discard deaths, constant recruitment, tmax = Amax + 1, cf = U.

## What the rFAMS check found

1. **rFAMS is reproduced.** An independent age model built with rFAMS's assumptions matches rFAMS within 0.9% in every run (most under 0.1%), so the comparison is set up correctly.
2. **The crappie gaps in scripts/benchmark_rfams.R mostly come from the benchmark's setup, not the model.** The benchmark uses a growth CV of 0.01. With so little spread, each fish's age-1 length is rounded to a 10-mm bin, and that rounding carries through its life (slow crappie: 294 mm at age 8 instead of 307; moderate: 344 instead of 334). At the paper's CV of 0.15, mean length at age matches von Bertalanffy to the millimeter. With 1-mm bins, slow and moderate crappie at 254 mm come within 3.1% of rFAMS.
3. **What remains are three modeling choices that partly cancel** (percent of rFAMS yield at U = 0.5, `output/rfams_attribution_U50.csv`):
   - Harvest at the start of the year adds 12% to 37%.
   - Weighing fish at their start-of-year length takes away 3% to 45%.
   - Opening harvest at the first birthday above the limit takes away 0% to 43%.
4. **The largest remaining gaps** are where a limit sits close to where growth levels off (slow crappie at 305 mm, fast crappie at 279 mm), the bass protected slot, and some Walleye harvest slots.

### Why slots differ most

rFAMS lets a fish into and out of a slot the moment it reaches each limit. regSim checks length once a year, at the birthday, so a fish is in a slot for whole years. Where a slot spans more birthdays than the time rFAMS gives, regSim yields more; where it spans fewer, it yields less (`output/slot_timing.csv`):

- Walleye 356-457 mm, moderate growth: 1 birthday in the slot against 1.35 years, so regSim is lower (down to -25%).
- Walleye 356-457 mm, fast growth: 2 birthdays against 1.54 years, so regSim is higher (up to +25%).
- Walleye 406-559 mm, slow growth: 3 birthdays against 2.44 years, so regSim is higher (up to +19%).

For the bass protected slot, nearly all the gap is in fish above 508 mm (`output/bass_protected_slot_zones.csv`). regSim starts harvesting a bass at its first birthday past 508 mm, so each fish loses part of a year of harvest; at moderate growth and U = 0.5, yield above the slot is 0.029 kg per recruit under regSim's rules and 0.047 under rFAMS's. Below the slot the two agree within 2% at slow and moderate growth. At fast growth they differ by 27% below the slot too, because a 248-mm age-2 bass grows to 325 mm within the year: rFAMS harvests it at its growing weight until it reaches 305 mm, while regSim weighs it at 248 mm.

### All 33 cases

| Species | Limit | Growth | regSim (10-mm bins) vs rFAMS | regSim (1-mm bins) vs rFAMS | U at most yield: regSim, rFAMS |
| --- | --- | --- | --- | --- | --- |
| Largemouth Bass (south) | min305 | slow | +2.9% to +4.3% | -6.2% to +2.7% | 0.95, 0.85 |
| Largemouth Bass (south) | min305 | moderate | -5.8% to +5.1% | -2.2% to +9.1% | 0.85, 0.7 |
| Largemouth Bass (south) | min305 | fast | -1.6% to +1.2% | -0.4% to +3.0% | 0.8, 0.75 |
| Largemouth Bass (south) | min356 | slow | +2.8% to +6.4% | -3.3% to -2.5% | 0.95, 0.95 |
| Largemouth Bass (south) | min356 | moderate | -7.9% to -3.6% | -4.8% to +0.2% | 0.95, 0.9 |
| Largemouth Bass (south) | min356 | fast | -2.0% to -1.4% | -0.3% to +0.2% | 0.95, 0.95 |
| Largemouth Bass (south) | pslot305_508 | slow | -21.4% to +8.2% | -23.9% to +11.8% | 0.45, 0.6 |
| Largemouth Bass (south) | pslot305_508 | moderate | -31.8% to -3.1% | -29.5% to +3.7% | 0.45, 0.6 |
| Largemouth Bass (south) | pslot305_508 | fast | -38.2% to -10.9% | -37.3% to -11.4% | 0.5, 0.6 |
| Walleye | hslot356_457 | slow | -14.6% to +13.7% | -15.5% to +14.5% | 0.95, 0.95 |
| Walleye | hslot356_457 | moderate | -18.1% to +6.6% | -25.4% to +4.7% | 0.95, 0.95 |
| Walleye | hslot356_457 | fast | +1.2% to +9.4% | +2.8% to +24.5% | 0.95, 0.95 |
| Walleye | hslot406_559 | slow | -1.4% to +5.4% | -1.7% to +18.6% | 0.8, 0.8 |
| Walleye | hslot406_559 | moderate | -1.4% to +1.6% | -8.9% to +2.0% | 0.95, 0.85 |
| Walleye | hslot406_559 | fast | -7.2% to -1.9% | -7.2% to -2.9% | 0.95, 0.95 |
| Walleye | min457 | slow | -0.8% to +2.8% | -0.9% to +2.8% | 0.9, 0.75 |
| Walleye | min457 | moderate | +1.2% to +4.6% | +0.4% to +4.7% | 0.95, 0.95 |
| Walleye | min457 | fast | -4.6% to -0.0% | -10.4% to -8.8% | 0.95, 0.95 |
| Walleye | min508 | slow | -2.1% to -0.4% | -4.4% to -0.2% | 0.95, 0.95 |
| Walleye | min508 | moderate | +0.1% to +3.5% | -0.1% to +4.0% | 0.95, 0.95 |
| Walleye | min508 | fast | -4.5% to +2.7% | -9.5% to -4.2% | 0.95, 0.95 |
| White Crappie | hslot254_356 | slow | -30.0% to -26.9% | -3.1% to +1.1% | 0.95, 0.95 |
| White Crappie | hslot254_356 | moderate | +9.5% to +13.0% | -2.1% to +1.9% | 0.95, 0.95 |
| White Crappie | hslot254_356 | fast | +3.0% to +11.7% | +2.3% to +13.4% | 0.95, 0.95 |
| White Crappie | min254 | slow | -29.9% to -26.9% | -3.1% to +1.1% | 0.95, 0.95 |
| White Crappie | min254 | moderate | +9.5% to +14.7% | -2.1% to +1.9% | 0.95, 0.95 |
| White Crappie | min254 | fast | +3.0% to +14.9% | +2.3% to +13.9% | 0.95, 0.95 |
| White Crappie | min279 | slow | -40.9% to -38.6% | -2.5% to +2.5% | 0.95, 0.95 |
| White Crappie | min279 | moderate | +16.2% to +29.6% | -11.3% to -7.5% | 0.95, 0.95 |
| White Crappie | min279 | fast | -23.3% to -17.2% | -26.8% to -22.2% | 0.95, 0.95 |
| White Crappie | min305 | slow | -54.4% to -34.6% | -28.4% to -27.1% | 0.95, 0.95 |
| White Crappie | min305 | moderate | +27.8% to +46.4% | -8.9% to -3.4% | 0.95, 0.95 |
| White Crappie | min305 | fast | -5.2% to +10.0% | +1.5% to +18.2% | 0.95, 0.95 |

## Smith et al. (2025) and the 254-mm crappie result

The manuscript finds mean SPR of 25.5% for the 254-mm minimum at U = 70% and moderate growth. Smith et al. found it safe. Starting from Smith et al.'s code (`Rcode` in github.com/dsmi313/Age-Structured-Models-LIS-Paper), at moderate growth and U = 70%:

| Step | Mean SPR | Runs below 30% |
| --- | --- | --- |
| Smith et al.'s code as published | 48.9% | 1.8% |
| Recruitment set to average 1 (the code's rlnorm(meanlog 0, sdlog 0.8) averages 1.38; the supplement says 1) | 35.6% | 20.8% |
| Eggs counted after the year's harvest, as regSim does | 16.5% | 99.5% |

With every input matched (Smith et al.'s M = K, no dome, Smith et al.'s egg measure, almost no length spread), the two models agree within 0.6 points of SPR at all three growth rates and U = 50%, 70%, and 79% (`output/reconcile.csv`). This is a matched-model implementation check, not a field validation.

Going the other way, regSim's own settings explain the rest (`output/regsim_ladder.csv`, moderate growth, U = 70%): the manuscript setup gives 25.5%; constant M instead of Lorenzen gives 31.5%; Smith et al.'s M gives 23.3%; dropping the dome gives 20.3%.

The dome already helps: removing it alone drops SPR from 25.5% to 21.5% at moderate growth and from 34.1% to 21.7% at fast growth. It can't do more because moderate-growth crappie reach only 334 mm by age 8, and the dome barely starts until 300 mm.
