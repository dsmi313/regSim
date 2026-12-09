# Figure captions

Captions for the figures made by `scripts/ms_figures.R` and
`scripts/supplementary_figures.R`, all in the folder `figures/manuscript`. The
figures carry no title text; everything a reader needs is here. File names are
in brackets.

Lengths used below: memorable length (Largemouth Bass 510 mm, Walleye
630 mm, White Crappie 300 mm) and trophy length (630, 760 and 380 mm).

Exploitation is shown as the exploitation rate U: fish harvested over the
legal fish anglers could catch. Each year anglers catch a share U0 of fully
vulnerable fish (the capture rate) and release a share of the legal fish they
catch by choice, so U = U0 x (1 - release share) (notation of Allen et al.
2009). Largemouth Bass were simulated at capture rates of 10, 25 and 50% with
55% of legal fish released (U 4.5, 11.3 and 22.5%) and with 90% released (U
1.0, 2.5 and 5.0%). Walleye and White Crappie were simulated with 10%
released, at U 15, 30 and 50% (Walleye) and 30, 50 and 70% (White Crappie).
Figures that show several species have four blocks: Largemouth Bass at 55%
release, Largemouth Bass at 90% release, Walleye, and White Crappie. Every
block compares regulations with no regulation at the same release share and
capture rate. U values are given to one decimal.

## Main figures

**Figure 1.** [Fig1.png] Model inputs by total length for Largemouth Bass
(top), Walleye (middle) and White Crappie (bottom). The panels in each row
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
The colored bars under each length distribution, on the same length axis,
are the lengths each regulation leaves open to harvest, one row per
regulation; the Largemouth Bass protected slot leaves fish below 305 mm and
above 508 mm open to harvest.

**Figure 2.** [Fig2.png] Spawning potential ratio (SPR) against yield per
recruit (YPR, kg) for each regulation as U rises from 0 to its largest
value (every fully vulnerable fish caught), for Largemouth Bass at 55% and at
90% release, Walleye and White Crappie (blocks, top to bottom) at slow,
moderate and fast growth. Each curve starts at SPR = 100% and zero yield.
Runs are deterministic (constant recruitment), so values are per-recruit
expectations. The filled circle on each curve marks the middle exploitation
rate of the stochastic runs: U 11.3% (Largemouth Bass, 55% release), 2.5%
(Largemouth Bass, 90% release; both a capture rate of 25%), 30% (Walleye) and
50% (White Crappie). Largemouth Bass regulations are shown at discard
mortality (D) 0.05 (solid) and 0.30 (dashed); one legend serves both
Largemouth Bass rows. The dashed horizontal line marks 30% SPR. Curves and
circles are at their model values; where regulations give nearly the same
tradeoff their curves overlap.

**Figure 3.** [Fig3.png] Walleye egg production under each regulation at
slow, moderate and fast growth. (A) Eggs per recruit in each 10-mm length
class (thousands), unfished (gray) and at U = 30% (lines). The dotted line
marks L50 (451 mm) and the shaded area the lengths of mega-spawners, fish at
least 10% longer than the optimum length (Lopt, the length at which an
unfished cohort's biomass peaks; Froese 2004). The bars beneath, on the same
length axis, are the lengths each regulation leaves open to harvest. (B) Eggs
from mega-spawners as a percentage of unfished against U. (C)
Mega-spawners as a percentage of stock-length and longer fish in the
population against U; the gray band and the dashed line mark the values
Froese (2004) gave for mega-spawners as a percentage of the catch, when the
catch mirrors the stock's size structure (30-40% a healthy age structure,
below 20% a matter of concern), shown here as a reference for the
population. Vertical lines in B and C mark U = 15, 30 and 50%.

**Figure 4.** [Fig4.png] Change in SPR, YPR, memorable-size fish per 100
recruits (MPR) and trophy-size fish per 100 recruits (TPR) under each
regulation relative to no regulation at the same release share and catch
rate, at the middle exploitation rate of each block: U 11.3% (Largemouth
Bass, 55% release), 2.5% (Largemouth Bass, 90% release; both a capture rate of
25%), 30% (Walleye) and 50% (White Crappie). Points are growth rates. The
horizontal axis is on a log scale, so a halving and a doubling are the same
distance from 0%, and each output has the same axis in every block.

**Figure 5.** [Fig5.png] Largemouth Bass gains over no regulation against
U at slow, moderate and fast growth, with (A) 55% and (B) 90% of legal
fish released: memorable-size fish per 100 recruits (top), SPR in percentage
points (middle) and yield per recruit in kg (bottom; below 0 is a loss),
under the 305-mm minimum length limit and the 305-508 mm protected slot at
discard mortality 0.05 (solid) and 0.30 (dashed). Each output has the same
vertical scale in A and B. Allen et al. (2008) found that discard mortality
would not negate the benefit of lower exploitation unless it was 0.3 or
higher. Vertical lines mark the effective rates of the stochastic runs and the
largest U (every fully vulnerable fish caught).

**Figure 6.** [Fig6.png] White Crappie memorable-size (top) and trophy-size
(bottom) fish left in the population, as a percentage of the number with no
fishing, against the
years a fish is vulnerable to harvest before it reaches that length, at
U = 30, 50 and 70% (columns). Years vulnerable is the mean, over the fish
that reach the length with natural mortality only, of the years spent at
harvestable lengths, each year weighted by harvest vulnerability. Colors are
regulations and shapes growth rates. The vertical axis is on a log scale, so
the exponential fit through every regulation and growth rate is a straight
line, drawn over the range of the points; r is the correlation between years
vulnerable and the log of the percentage left.

**Figure 7.** [Fig7.png] Probability that SPR falls below 30%: the share of
stochastic replicates whose SPR (mean over the final 50 simulated years) is
below 30%, for each regulation, growth rate and exploitation rate, in four
blocks (Largemouth Bass at 55% and at 90% release, Walleye, White Crappie),
each labeled with its own U values. The line beside each regulation is its
color and line type in Figure 2.

## Violin figures (stochastic runs)

Each violin figure shows one species: one row per growth rate (slow, moderate,
fast) and the regulations side by side at the three exploitation rates.
Results are 10,000 replicates per combination with lognormal recruitment
(coefficient of variation: Largemouth Bass 0.5, Walleye 1.1, White Crappie
0.8), each summarized over the final 50 simulated years. Violins show the
spread across replicates, points are means (one shape per regulation) and bars
the 2.5% and 97.5% quantiles. Largemouth Bass figures show 55% release (left)
and 90% release (right) on the same vertical axes; regulations at discard
mortality 0.30 have the lighter fill.

**Figure S1.** [FigS1.png] SPR (left of each set) and YPR (kg, right; log
scale) for Largemouth Bass. SPR is fished egg production divided by unfished
equilibrium egg production, so replicates with above-average recruitment can
exceed 100%. The dashed line marks 30% SPR.

**Figure S2.** [FigS2.png] Proportional size distribution (PSD; quality-length
fish as a percentage of stock-length fish), memorable-size fish per 100
recruits (MPR) and trophy-size fish per 100 recruits (TPR) for Largemouth
Bass. MPR and TPR are on log scales.

**Figure S3.** [FigS3.png] As Figure S1, for Walleye.

**Figure S4.** [FigS4.png] As Figure S2, for Walleye.

**Figure S5.** [FigS5.png] As Figure S1, for White Crappie; YPR is on a
linear scale.

**Figure S6.** [FigS6.png] As Figure S2, for White Crappie.

## Sensitivity figures

**Figures S7 and S8.** [FigS7_<block>.png, FigS8_<block>.png; block lmb55,
lmb90, walleye or crappie] SPR against yield per recruit at moderate growth
under the main settings (gray in every panel) and each changed setting
(colored): natural mortality x 0.75 and x 1.25 and growth CV 0.10 and 0.20
(S7); capture length x 0.75 and x 1.25, no dome, Beverton-Holt recruitment
(steepness 0.7) and density-dependent growth (tau = 1.11) (S8). Points mark
the middle exploitation rate.

**Figures S9 to S17.** [FigS9.png to FigS17.png] Figure 4 for one changed
setting each: open symbols are the main settings and filled symbols the
changed setting, joined by a line, each compared with no regulation under the
same settings.

**Figures S18 to S20.** [FigS18.png to FigS20.png] Probability that SPR falls
below 30% under the main settings and each sensitivity setting, at slow (S18),
moderate (S19) and fast (S20) growth.

**Figure S21.** [FigS21.png] As Figure 6, from the stochastic runs, for
every species and Largemouth Bass release share (rows) at the middle
effective exploitation rate of each: Largemouth Bass at 55% (U = 11.3%) and
90% release (U = 2.5%), Walleye (U = 30%), and White Crappie (U = 50%).
Points are the mean over the replicates of the fish left, as a percentage of
the number with no fishing (deterministic run, same settings), and vertical
bars span the 2.5% to 97.5% quantiles of the replicates; the fits and r use
the means. Memorable (left) and trophy (right) lengths are given in each
panel. For Largemouth Bass, runs with
discard mortality D = 0.05 (darker colors, solid line) and D = 0.30 (lighter
colors, dotted line) are fitted separately, since discard deaths are not
counted in years vulnerable to harvest; no regulation was run at D = 0.05
only. All rows share both axes.

**Sensitivity overview.** [sensitivity_overview.png] Change from the main
settings in each regulation's % gain over no regulation, under each
sensitivity setting, at the middle exploitation rate. For each output, the
gain is 100 x (regulated / no regulation - 1), with no regulation under the
same settings, release share and capture rate; the change is in percentage
points. A positive change means a larger relative response, not necessarily a
better management outcome. With no dome, SPR is lower under every regulation,
but under the harvest slots and the 305-mm maximum length limit it falls less
than under no regulation, so their gain over no regulation grows.

**Sensitivity-run violins.** [supplementary/<run>_<species>_spr_ypr.png and
<run>_<species>_psd_mpr_tpr.png; listed in supplementary/figure_index.csv]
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

`scripts/check_figure_pipeline.R` renders the figure functions from small
synthetic results and checks the order of `sim_everything.R`; its numbers are
made up and never saved as results.
