# Figure captions

Captions for the figures made by `scripts/manuscript_figures.R` (folder
`figures`) and `scripts/supplementary_figures.R` (folder `supp figures`). The
figures carry no title text; everything a reader needs is here. File names are
in brackets.

Lengths used below: memorable length (Largemouth Bass 510 mm, Walleye
630 mm, White Crappie 300 mm) and trophy length (630, 760 and 380 mm). Exploitation rates marked in the line figures and used
in the stochastic runs: Largemouth Bass 10, 25 and 50%; Walleye 15, 30 and
50%; White Crappie 30, 50 and 70%.

## Main figures

**Figure 1.** [fig1_inputs.png] Model inputs by total length for Largemouth
Bass (top), Walleye (middle) and White Crappie (bottom). The panels in each row
share one length axis that runs just past trophy length (Walleye to 1,000 mm,
so the upper tail of the length distribution shows). First column:
proportion of females mature (cumulative normal ogive); the dotted line marks
length at 50% maturity (L50). Second: eggs per mature female (thousands).
Third: natural mortality (M) from the length-inverse Lorenzen model, on a log
scale. The horizontal dotted line is the species' adult M and the vertical
dotted line the reference length where the curve equals it, chosen so that the
unfished, abundance-weighted mean M of stock-length and longer fish equals the
adult M. The first three columns are at moderate growth. Fourth: unfished
length distribution (percentage of fish in each 10-mm length class) at
slow, moderate and fast growth, from recruits followed through growth
(coefficient of variation of length at age 0.15) and natural mortality only;
the dotted line marks L50 and the dashed lines memorable and trophy length.
Age-1 fish stand out more than in survey length frequencies because the
panel shows the whole population, not a gear sample biased by catchability.

**Figure 2.** [fig2_spr_ypr_tradeoff.png] Spawning potential ratio (SPR)
against yield per recruit (YPR, kg) for each regulation as the exploitation
rate (U) rises from 0 to 100%, for Largemouth Bass (top), Walleye (middle) and
White Crappie (bottom) at slow, moderate and fast growth. Each curve starts at
SPR = 100% and zero yield (U = 0). Runs are deterministic (constant
recruitment), so values are per-recruit expectations. Tick marks cross every
curve at the three exploitation rates used in the stochastic runs, light to
dark from low to high U, with each rate labeled once. Largemouth Bass
regulations are shown at discard mortality (D) 0.05 (solid) and 0.30
(dashed). The dashed horizontal line marks 30% SPR. Where curves would lie on
top of each other they are spread apart, by at most 5 percentage points of
SPR, so every curve stays visible. The spread fades out between 50% and 30%
SPR, so curves are at their true values at 30% SPR and below.

**Figure 3.** [fig3_walleye_eggs.png] Walleye egg production under each
regulation at slow, moderate and fast growth. (A) Eggs per recruit in each
10-mm length class (thousands), unfished (gray) and at U = 30% (lines). The
dotted line marks L50 (451 mm) and the shaded area the lengths of
mega-spawners, fish at least 10% longer than the optimum length (Lopt, the
length at which an unfished cohort's biomass peaks; Froese 2004). (B) Eggs
from mega-spawners as a percentage of unfished against U. (C) Mega-spawners as
a percentage of stock-length and longer fish in the population against U; the
gray band and the dashed line mark the values Froese (2004) gave for a catch
that mirrors the stock's size structure (30-40% a healthy age structure, below
20% a matter of concern). Vertical lines in B and C mark U = 15, 30 and 50%.

**Figure 4.** [fig4_change_from_reference.png] Change in SPR, YPR,
memorable-size fish per 100 recruits (MPR) and trophy-size fish per 100
recruits (TPR) under each regulation relative to no regulation, at U = 25%
(Largemouth Bass), 30% (Walleye) and 50% (White Crappie). Points are growth rates. The horizontal axis is on a log
scale, so a halving and a doubling are the same distance from 0%.

**Figure 5.** [fig5_lmb_discard_mortality.png] Largemouth Bass gains over no
regulation against U at slow, moderate and fast growth: memorable-size fish
per 100 recruits (top), SPR in percentage points (middle) and yield per
recruit in kg (bottom; below 0 is a loss), under the
305-mm minimum length limit and the 305-508 mm protected slot at discard
mortality 0.05 (solid) and 0.30 (dashed). Allen et al. (2008) found that
discard mortality would not negate the benefit of lower exploitation unless it
was 0.3 or higher. Vertical lines mark U = 10, 25 and 50%.

**Figure 6.** [fig6_crappie_exposure.png] White Crappie memorable-size (top)
and trophy-size (bottom) fish left in the population, as a share of unfished,
against the years a fish is vulnerable to harvest before it reaches that
length, at U = 30, 50 and 70% (columns). Years vulnerable is the mean, over
the fish that reach the length with natural mortality only, of the years
spent at harvestable lengths, each year weighted by harvest vulnerability.
Colors are regulations and shapes growth rates. The vertical axis is on a log
scale, so the dashed exponential fit through every regulation and growth rate
is a straight line; r is the correlation between years vulnerable and the log
of the share left.

## Violin figures (stochastic runs)

Each violin figure shows one species: one row per growth rate (slow, moderate,
fast) and the regulations side by side at the three exploitation rates.
Results are 10,000 replicates per combination with lognormal recruitment
(coefficient of variation: Largemouth Bass 0.5, Walleye 1.1, White Crappie
0.8), each summarized over the final 50 simulated years. Violins show the
spread across replicates, points are means (one shape per regulation) and bars
the 2.5% and 97.5% quantiles. Largemouth Bass regulations at discard mortality
0.30 have the lighter fill.

**White Crappie SPR and YPR.** [crappie_spr_ypr.png] SPR (left) and YPR (kg,
right) for White Crappie. SPR is fished egg production divided by unfished
equilibrium egg production, so replicates with above-average recruitment can
exceed 100%. The dashed line marks 30% SPR.

**White Crappie size structure.** [crappie_psd_mpr_tpr.png] Proportional size
distribution (PSD; quality-length fish as a percentage of stock-length fish),
memorable-size fish per 100 recruits (MPR) and trophy-size fish per 100
recruits (TPR) for White Crappie. MPR and TPR are on log scales.

**Walleye SPR and YPR.** [walleye_spr_ypr.png] As for White Crappie, for
Walleye; YPR is on a log scale.

**Walleye size structure.** [walleye_psd_mpr_tpr.png] As for White Crappie,
for Walleye.

**Largemouth Bass SPR and YPR.** [lmb_spr_ypr.png] As for White Crappie, for
Largemouth Bass; YPR is on a log scale.

**Largemouth Bass size structure.** [lmb_psd_mpr_tpr.png] As for White
Crappie, for Largemouth Bass.

## Supplementary figures

**Figure S1.** [figS1_memorable_exposure.png] Memorable-size fish per 100
recruits against years vulnerable to harvest before memorable length, for
Largemouth Bass (top; discard mortality 0.05), Walleye (middle) and White
Crappie (bottom) at slow, moderate and fast growth. Each regulation is a
column of three points, the exploitation rates used in the stochastic runs
(light to dark from low to high U). Regulations with nearly the same years
vulnerable (within 3% of the panel's largest value) are spread sideways so
both show. The vertical axis is on a log scale.

**Figure S2.** [figS2_trophy_exposure.png] As in Figure S1, for trophy-size
fish and years vulnerable to harvest before trophy length.

**Sensitivity runs.** [supp figures/<run>_<species>_spr_ypr.png and
<run>_<species>_psd_mpr_tpr.png; listed in supp figures/figure_index.csv]
The violin figures above for each sensitivity run, each changing one setting
from the main runs: growth CV 0.10 or 0.20 instead of 0.15; sigmoid capture
instead of dome-shaped (White Crappie and Walleye); natural mortality held at
the moderate-growth value (White Crappie and Walleye, slow and fast growth
only, since moderate growth is unchanged); fecundity proportional to weight;
a Walleye dome at 560-620 mm instead of 430-600 mm; a placeholder
Largemouth Bass dome at 510-619 mm; Beverton-Holt recruitment (steepness
0.7) for all three species; and, for Walleye only, density-dependent growth
(L-infinity changing with total fish, tau = 1.11) alone and with
Beverton-Holt recruitment. Supplementary table
supplementary_table_sensitivity_runs.csv gives the details.


## Updated release scenarios and sensitivity outputs

`sim_everything.R` writes separate complete figure sets to
`figures/bass_release_55/` and `figures/bass_release_90/`. Each set contains
Walleye and White Crappie at 10% legal release, and the indicated bass release
scenario. Compare bass at the same input catch rates (0.10, 0.25, 0.50): their
Ueff values are respectively 0.045, 0.1125, 0.225 at 55% release and 0.01,
0.025, 0.05 at 90% release. Ueff excludes discard deaths. Plot coordinates
are never shifted to separate curves. Result tables retain input U and
summaries of Ueff, grouped separately by release rate.

Main Figures 1–7 and their main-result violin supplements are generated before
any sensitivity simulations. Sensitivity figures and complete tables follow
once those simulations finish. An interrupted sensitivity run therefore leaves
the main figures available. The complete pipeline still defaults to 10,000
replicates; setting `options(regsim.nsim = ...)` before sourcing it overrides
that count. A different count invalidates resume/checkpoint reuse.

The sensitivity curve supplements have one page per species, with at most
four assumptions across a row. Grey curves show main settings; colored curves
show the changed assumption. Paired-point sensitivity figures use open symbols
for main settings and filled symbols for the altered assumption. Risk grids
show absolute probability of SPR below 30%, separately for each growth preset.

`sensitivity_overview.png` shows how an assumption changes each regulation's
benefit relative to no regulation. For each metric, benefit is
100 × (regulated / no-regulation − 1). The displayed change is altered-setting
benefit minus main-setting benefit, in percentage points. Baselines match
species, growth, release rate and catch-rate scenario. Positive change means
a larger relative metric response, not necessarily a universally better
management outcome. The comparison uses the middle catch-rate scenario;
colors identify regulations and shapes identify growth presets.

`scripts/check_figure_pipeline.R` uses small synthetic fixtures to check
rendering, release separation, and early-stage dependencies without a full run.
These fixtures are checks only and are never saved as manuscript results.
