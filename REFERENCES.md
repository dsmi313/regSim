# regSim references

Every work cited in the regSim app, R code, scripts and data, with what regSim
uses it for.

**Ahrens et al. 2020.** Ahrens, R.N.M., M.S. Allen, C. Walters, and R.
Arlinghaus. 2020. Saving large fish through harvest slots outperforms the
classical minimum-length limit when the aim is to achieve multiple harvest and
catch-related fisheries objectives. Fish and Fisheries 21:483-510.
Why: form of the experimental density-dependent growth option and its tau
(default 1.11, range 1 to 1.5); the angler catch outputs (fish caught and
trophy fish caught per recruit).

**Allen et al. 2013.** Allen, M.S., R.N.M. Ahrens, M.J. Hansen, and R.
Arlinghaus. 2013. Dynamic angling effort influences the value of
minimum-length limits to prevent recruitment overfishing. Fisheries
Management and Ecology 20:247-257.
Why: capture vulnerability spread of 10% of the 50% capture length; Walleye
weight-length (Table 1: a = 3.52e-9 with W in kg, b = 3.18).

**Allen and Miranda 1995.** Allen, M.S., and L.E. Miranda. 1995. An
evaluation of the value of harvest restrictions in managing crappie
fisheries. North American Journal of Fisheries Management 15:766-772.
Why: White Crappie slow and moderate growth (mean minus 1 SD and mean of 65
lake-years).

**Allen and Pine 2000.** Allen, M.S., and W.E. Pine III. 2000. Detecting fish
population responses to a minimum length limit: effects of variable
recruitment and duration of evaluation. North American Journal of Fisheries
Management 20:672-682.
Why: the Beamesderfer and North (1995) 75th-percentile ("high productivity")
Largemouth Bass growth curve in the southern growth pool; empirical
recruitment CV of 82% for White Crappie (N = 14) and 66% for Largemouth Bass
(N = 13), the basis for the crappie default of 0.8.

**Allen et al. 2008.** Allen, M.S., C.J. Walters, and R. Myers. 2008.
Temporal trends in largemouth bass mortality, with fishery implications.
North American Journal of Fisheries Management 28:418-427.
Why: Largemouth Bass exploitation rates, 200-mm capture length and the 0.30
discard mortality scenario in the case-study script; its report of Henry
(2003) that the largest bass were exploited more, one reason Largemouth Bass
capture is sigmoid.

**Baker and Heidinger 1994.** Baker, S.C., and R.C. Heidinger. 1994.
Individual and relative fecundity of black crappie (Pomoxis nigromaculatus)
in Baldwin Cooling Pond. Transactions of the Illinois State Academy of
Science 87:145-150.
Why: a Black Crappie fecundity study listed in the fecundity sheet; not
used in the preset (Black Crappie fecundity is borrowed from Bunnell et al.
2005).

**Beamesderfer and North 1995.** Beamesderfer, R.C.P., and J.A. North. 1995.
Growth, natural mortality, and predicted response to fishing for largemouth
bass and smallmouth bass populations in North America. North American
Journal of Fisheries Management 15:688-704.
Why: black bass weight-length (Table 1: Largemouth Bass a = 2.75e-6 average
and 2.96e-6 high productivity, b = 3.273; Smallmouth Bass a = 4.36e-6, b =
3.200); maximum age 15 (Table 1); default natural mortality for Largemouth Bass (0.46) and Smallmouth Bass
(0.43), the Table 2 means; the reason M is not tied to growth for black bass;
Largemouth Bass state growth records (Table A.2) and mean lengths at age
refit for t0 (Table A.1); slower growth of northern Largemouth Bass;
recruitment SD of 50% of the mean in their variable-recruitment runs, the
same as the Largemouth Bass default recruitment CV of 0.5.

**Beverton 1992.** Beverton, R.J.H. 1992. Patterns of reproductive strategy
parameters in some marine teleost fishes. Journal of Fish Biology
41(Supplement B):137-160.
Why: optimum length, Lopt = L-infinity x 3 / (3 + M/K), used by the
length-based indicators and the mega-spawner figure.

**Bozek et al. 2011.** Bozek, M.A., D.A. Baccante, and N.P. Lester. 2011.
Walleye and sauger life history. Chapter 7 in B.A. Barton, editor. Biology,
management, and culture of Walleye and Sauger. American Fisheries Society,
Bethesda, Maryland.
Why: Walleye female length at 50% maturity (451 mm, the mean in their Figure
7.6).

**Brown and Maceina 2002.** Brown, S.J., and M.J. Maceina. 2002. The
influence of disparate levels of submersed aquatic vegetation on largemouth
bass population characteristics in a Georgia reservoir. Journal of Aquatic
Plant Management 40:28-35.
Why: Largemouth Bass fecundity exponent and southern eggs per kg.

**Brown et al. 1995.** Brown, M.L., F. Jaramillo, Jr., D.M. Gatlin III, and
B.R. Murphy. 1995. A revised standard weight (Ws) equation for channel
catfish. Journal of Freshwater Ecology 10(3).
https://doi.org/10.1080/02705060.1995.9663448
Why: Channel Catfish weight-length, log10 Ws (g) = -5.800 + 3.294 log10 TL (mm).

**Bunnell et al. 2005.** Bunnell, D.B., M.A. Scantland, and R.A. Stein. 2005.
Testing for evidence of maternal effects among individuals and populations
of white crappie. Transactions of the American Fisheries Society
134:607-619.
Why: crappie fecundity (exponent and eggs per kg for White Crappie, and for
Black Crappie with its own weight-length) and maturity by 18 cm.

**Clady 1970.** Clady, M.D. 1970. Regulation of fish populations in three
lightly exploited lakes in northern Michigan. Doctoral dissertation.
University of Michigan, Ann Arbor.
Why: Smallmouth Bass egg counts behind Latta's (1975) fecundity regression.

**Colby et al. 1979.** Colby, P.J., R.E. McNicol, and R.A. Ryder. 1979.
Synopsis of biological data on the walleye, Stizostedion v. vitreum
(Mitchill 1818). FAO Fisheries Synopsis 119.
Why: Walleye eggs per kg values it compiles from other studies; Walleye
exploitation rates in the case-study script.

**Cope and Punt 2009.** Cope, J.M., and A.E. Punt. 2009. Length-based
reference points for data-limited situations: applications and
restrictions. Marine and Coastal Fisheries 1:169-186.
Why: the Pobj indicator (Pmat + Popt + Pmega) and its reference values.

**Doll and Ogle 2026.** Doll, J.C., and D.H. Ogle. 2026. rFAMS: Fisheries
Analysis and Modeling Simulator. R package version 0.0.5.
https://CRAN.R-project.org/package=rFAMS
Why: regSim builds on rFAMS rather than redoing it: natural mortality
estimates (est_natmort), FAMS mortality conversions and type-1 and type-2
exploitation (seeMorts), strong year classes (genRecruits), and the FAMS
yield-per-recruit benchmark (yprBH_MinLL). The complement figures follow the
rFAMS articles.

**Dotson et al. 2009.** Dotson, J.R., M.S. Allen, W.E. Johnson, and J.
Benton. 2009. Impacts of commercial gill-net bycatch and recreational
fishing on a Florida black crappie population. North American Journal of
Fisheries Management 29:1454-1465.
Why: the 30% SPR reference line (recruitment overfishing); Black Crappie
weight-length (Table 1: a = 2.40991e-6, b = 3.345).

**Driscoll and Ashe 2023.** Driscoll, M.T., and D.E. Ashe. 2023. 2022
fisheries management survey report: Sam Rayburn Reservoir. Texas Parks and
Wildlife Department, Inland Fisheries Division, Performance Report PWD RP
T3200-1371.
Why: crappie voluntary release default: 3% of legal crappie released, June
2022-May 2023 creel (Table 13).

**Fayram 2003.** Fayram, A.H. 2003. A comparison of regulatory and voluntary
release of muskellunge and walleyes in northern Wisconsin. North American
Journal of Fisheries Management 23:619-624.
Why: low voluntary release of Walleye, a food fish (Walleye release default).

**Feltz 2015.** Feltz, N.G. 2015. Factors affecting Largemouth Bass size
structure at Wheeler and Guntersville reservoirs, Alabama. Master's thesis.
Auburn University, Auburn, Alabama.
Why: Largemouth Bass length at 50% maturity (227 and 235 mm) and the spread
of the maturity ogive.

**Froese 2004.** Froese, R. 2004. Keep it simple: three indicators to deal
with overfishing. Fish and Fisheries 5:86-91.
Why: the Pmat, Popt and Pmega indicators and their reference values; the
mega-spawner definition (longer than Lopt plus 10%) in the Walleye egg
figure.

**FishBase.** Froese, R., and D. Pauly, editors. 2024. FishBase. World Wide
Web electronic publication. www.fishbase.org.
Why: growth records for Black Crappie, Walleye, Smallmouth Bass, the
catfishes and some Largemouth Bass populations; weight-length relationships;
a Channel Catfish fecundity record; Smallmouth Bass and Channel Catfish
maturity records.

**Gabelhouse 1984.** Gabelhouse, D.W., Jr. 1984. A length-categorization
system to assess fish stocks. North American Journal of Fisheries Management
4:273-285.
Why: stock, quality, preferred, memorable and trophy lengths for every
species preset, taken from FSA's PSDlit table, which gives Gabelhouse
(1984) as the source for every preset species.

**Gabelhouse and Willis 1986.** Gabelhouse, D.W., Jr., and D.W. Willis. 1986.
Biases and utility of angler catch data for assessing size structure and
density of largemouth bass. North American Journal of Fisheries Management
6:481-489.
Why: the incremental PSD outputs (PSD S-Q, Q-P, P-M and M-T).

**Gaeta et al. 2013.** Gaeta, J.W., B. Beardmore, A.W. Latzka, B.
Provencher, and S.R. Carpenter. 2013. Catch-and-release rates of sport fishes
in northern Wisconsin from an angler diary survey. North American Journal of
Fisheries Management 33:606-614.
Why: Walleye among the species released at the lowest rates (Walleye release
default).

**Glade et al. 2023.** Glade, K.C., A.J. Kennedy, B.J. Miller, B.D. Erb,
A.L. Thompson, and A.W. Hafs. 2023. Comparisons of Walleye fecundity before,
during, and after rehabilitation of the Red Lakes fishery. Journal of Fish
and Wildlife Management 14:400-409.
Why: Sample sizes (30 females per year) for the Miller and Erb (2019)
fits; peer-reviewed report of the same Red Lakes fish.

**Haglund et al. 2016.** Haglund, J.M., D.A. Isermann, and G.G. Sass. 2016.
Walleye population and fishery responses after elimination of legal harvest
on Escanaba Lake, Wisconsin. North American Journal of Fisheries Management
36:1315-1324.
Why: Walleye exploitation rates in the case-study script.

**Hale and Timmons 1988.** Hale, R.S., and T.J. Timmons. 1988. Spawning
season and maturity of blue catfish in Kentucky Lake. Proceedings of the
Annual Conference Southeastern Association of Fish and Wildlife Agencies
42:128-132.
Why: Blue Catfish maturity: 661 mm at 50% (half of the 575-mm median with
Perry and Carver 1977); 10% and 90% at 501 and 731 mm give the SD of 90 mm.

**Hammers and Miranda 1991.** Hammers, B.E., and L.E. Miranda. 1991.
Comparison of methods for estimating age, growth, and related population
characteristics of white crappies. North American Journal of Fisheries
Management 11:492-498.
Why: White Crappie length at maturity (175 mm), with Bunnell et al. (2005)
and Meyer et al. (2021) behind the 180-mm L50.

**Harford et al. 2019.** Harford, W.J., S.R. Sagarese, and M. Karnauskas.
2019. Coping with information gaps in stock productivity for rebuilding and
achieving maximum sustainable yield for grouper-snapper fisheries. Fish and
Fisheries 20:303-321.
Why: the 40% SPR reference line (a common management target).

**Helm 1975.** Helm, D.R. 1975. Variations in the abundance of channel
catfish year classes in the upper Mississippi River and causative factors.
Iowa Fisheries Research Technical Series 75-1.
Why: Channel Catfish fecundity (ova on weight, 277 fish): the fecundity
exponent for both catfishes and the Channel Catfish eggs per kg (reported mean of 6,088
ova per lb, 13,422 per kg).

**Helser and Lai 2004.** Helser, T.E., and H.-L. Lai. 2004. A Bayesian
hierarchical meta-analysis of fish growth: with an example for North
American largemouth bass, Micropterus salmoides. Ecological Modelling
178:399-416.
Why: negative correlation of L-infinity and K among populations (large
L-infinity paired with low K in the growth presets and in the growth
uncertainty option); slower growth of northern Largemouth Bass.

**Henry 2003.** Henry, K.R. 2003. Evaluation of largemouth bass exploitation
and potential harvest restrictions at Rodman Reservoir, Florida. Master's
thesis. University of Florida, Gainesville.
Why: cited through Allen et al. (2008): the largest Largemouth Bass were
exploited more, one reason Largemouth Bass capture is sigmoid.

**Hilling et al. 2018.** Hilling, C.D., A.J. Bunch, R.S. Greenlee, D.J. Orth,
and Y. Jiao. 2018. Natural mortality and size structure of introduced blue
catfish in Virginia tidal rivers. Journal of the Southeastern Association of
Fish and Wildlife Agencies 5:30-38.
Why: Blue Catfish maximum age (25, the oldest of 9,650 otolith-aged fish).

**Hubert 1976.** Hubert, W.A. 1976. Estimation of the fecundity of
smallmouth bass, Micropterus dolomieui Lacepede, found in Wilson Dam
tailwaters, Alabama. Journal of the Tennessee Academy of Science 51:142-144.
Why: Smallmouth Bass egg counts and weights behind its fecundity exponent and
eggs per kg.

**ICES 2015.** ICES. 2015. Report of the Fifth Workshop on the Development
of Quantitative Assessment Methodologies based on Life-history Traits,
Exploitation Characteristics and other Relevant Parameters for Data-limited
Stocks (WKLIFE V), 5-9 October 2015, Lisbon, Portugal. ICES CM
2015/ACOM:56.
Why: the length-based indicators Lc/Lmat, L25%/Lmat, Lmax5%/L-infinity,
Lmean/Lopt and Lmean/LF=M and their reference values.

**Isermann 2007.** Isermann, D.A. 2007. Evaluating walleye length limits in
the face of population variability: case histories from western Minnesota.
North American Journal of Fisheries Management 27:551-568.
Why: RSD at a chosen length (such as a length limit) and the year-to-year CV
of size-structure indices as a measure of stability; recruitment CV averaged
112% across 20 Walleye populations (Table 2), in line with the Walleye
default of 1.1.

**Jensen 1996.** Jensen, A.L. 1996. Beverton and Holt life history
invariants result from optimal trade-off of reproduction and survival.
Canadian Journal of Fisheries and Aquatic Sciences 53:820-822.
Why: the M/K ratio of 1.5, which the black bass notes compare with Idaho
catch-curve M/K ratios. It set Walleye and catfish M before regSim 0.4.0.

**Kelley 1962.** Kelley, J.W. 1962. Sexual maturity and fecundity of the
largemouth bass in Maine. Transactions of the American Fisheries Society
91:23-28.
Why: Largemouth Bass fecundity exponent and northern eggs per kg.

**Kerns et al. 2015.** Kerns, J.A., M.S. Allen, J.R. Dotson, and J.E.
Hightower. 2015. Estimating regional fishing mortality for freshwater
systems: a Florida Largemouth Bass example. North American Journal of
Fisheries Management 35:681-689.
Why: Largemouth Bass capture stays sigmoid (fishing mortality and capture
rates did not differ between 350-500-mm and longer bass).

**Laarman and Schneider 1985.** Laarman, P.W., and J.C. Schneider. 1985.
Maturity and fecundity of largemouth bass as a function of age and size.
Michigan Department of Natural Resources, Fisheries Research Report 1931.
Why: Largemouth Bass fecundity exponent, northern eggs per kg and length at
maturity.

**Latta 1957.** Latta, W.C. 1957. The ecology of the smallmouth bass,
Micropterus d. dolomieui Lacepede, at Waugoshance Point, Lake Michigan.
Doctoral dissertation. University of Michigan, Ann Arbor.
Why: one of three Smallmouth Bass lengths at maturity behind the 294-mm L50.

**Latta 1975.** Latta, W.C. 1975. Fishing regulations for smallmouth bass in
Michigan. Michigan Department of Natural Resources, Fisheries Research
Report 1834.
Why: Smallmouth Bass fecundity regression (fit to Clady's 1970 egg counts).

**Lorenzen 1996.** Lorenzen, K. 1996. The relationship between body weight
and natural mortality in juvenile and adult fish: a comparison of natural
ecosystems and aquaculture. Journal of Fish Biology 49:627-647.
Why: size-dependent natural mortality (with Lorenzen 2022).

**Lorenzen 2022.** Lorenzen, K. 2022. Size- and age-dependent natural
mortality in fish populations: biology, models, implications, and a
generalized length-inverse mortality paradigm. Fisheries Research
255:106454.
Why: length-inverse natural mortality (exponent -1).

**Lorenzen and Enberg 2002.** Lorenzen, K., and K. Enberg. 2002.
Density-dependent growth as a key mechanism in the regulation of fish
populations: evidence from among-population comparisons. Proceedings of the
Royal Society of London B 269:49-54.
Why: source of the 1.11 tau used by Ahrens et al. (2020) for density-dependent
growth.

**Meyer et al. 2021.** Meyer, K.A., T.J. Richter, J.E. Anderson, M.M. McLeod,
and M.P. Peterson. 2021. Factors related to crappie indices of abundance in a
large, fluctuating canyon reservoir in Idaho. Northwest Science 95:210-224.
Why: crappie spawner length (179 mm), behind the 180-mm White Crappie L50.

**Miller and Erb 2019.** Miller, B.J., and B.D. Erb. 2019. Changes in
Walleye fecundity and egg size before, during, and after rehabilitation of the
Red Lakes fishery. PINES Journal of Earth and Life Science, Bemidji State
University.
Why: Walleye fecundity exponent and eggs per kg (Table 2 linear fits of
fecundity on weight for 1989, 2004, and 2017; Red Lakes, Minnesota).

**Miranda and Dorr 2000.** Miranda, L.E., and B.S. Dorr. 2000. Size
selectivity of crappie angling. North American Journal of Fisheries
Management 20:706-710.
Why: dome-shaped capture for crappie (Table 2 logistic fits).

**Muoneke 1992.** Muoneke, M.I. 1992. Hooking mortality of white crappie,
Pomoxis annularis Rafinesque, and spotted bass, Micropterus punctulatus
(Rafinesque), in Texas reservoirs. Aquaculture and Fisheries Management
23:87-93.
Why: the app's default discard mortality of 0.09 (4 of 43 white crappie,
9.3%, died within 72 h of spring angling), as used by Dotson et al. (2009)
and Smith et al. (2025).

**Muoneke and Childress 1994.** Muoneke, M.I., and W.M. Childress. 1994.
Hooking mortality: a review for recreational fisheries. Reviews in Fisheries
Science 2:123-156.
Why: cited through Sylvia et al. (2021): catch-and-release mortality of
non-tournament black bass is generally 5-10%; the 0.05 Largemouth Bass discard
mortality scenario in the case-study script is the low end.

**Muoneke and Pope 1999.** Muoneke, M.I., and K.L. Pope. 1999. Development and
evaluation of a standard weight (Ws) equation for blue catfish. North
American Journal of Fisheries Management 19:878-879.
Why: Blue Catfish weight-length, log10 Ws (g) = -6.067 + 3.400 log10 TL (mm).

**Myers et al. 1999.** Myers, R.A., K.G. Bowen, and N.J. Barrowman. 1999.
Maximum reproductive rate of fish at low population sizes. Canadian Journal
of Fisheries and Aquatic Sciences 56:2404-2419.
Why: median steepness with 20th and 80th percentiles by species (Table 1),
cited in the app's steepness help.

**Myers et al. 2008.** Myers, R., J. Taylor, M. Allen, and T.F. Bonvechio.
2008. Temporal trends in voluntary release of largemouth bass. North
American Journal of Fisheries Management 28:428-433.
Why: Largemouth Bass voluntary release defaults (0.55, and 0.90 for the high
release scenario): release rates of legal fish since 1998 of 0.43-0.58
(Toledo Bend) and 0.77-0.81 (Sam Rayburn), and above 0.90 at slot-limit lakes.

**Neal and Lopez-Clayton 2001.** Neal, J.W., and D. Lopez-Clayton. 2001.
Mortality of largemouth bass during catch-and-release tournaments in a
Puerto Rico reservoir. North American Journal of Fisheries Management
21:834-842.
Why: tournament conditions behind the 0.30 Largemouth Bass discard mortality
scenario.

**Nepal and Fabrizio 2021.** Nepal, V., and M.C. Fabrizio. 2021.
Reproductive characteristics differ in two invasive populations of blue
catfish. North American Journal of Fisheries Management 41:S180-S194.
Why: Blue Catfish eggs per kg.

**Neumann et al. 2012.** Neumann, R.M., C.S. Guy, and D.W. Willis. 2012.
Length, weight, and associated indices. Pages 637-676 in A.V. Zale, D.L.
Parrish, and T.M. Sutton, editors. Fisheries techniques, 3rd edition.
American Fisheries Society, Bethesda, Maryland.
Why: PSD and PSD-X terminology and formula.

**Newby et al. 2000.** Newby, J.R., M.J. Hansen, S.P. Newman, and C.J.
Edwards. 2000. Catchability of walleyes to angling in Escanaba Lake,
Wisconsin, 1980-1995. North American Journal of Fisheries Management
20:873-881.
Why: the alternative Walleye dome (560-620 mm) in the sensitivity runs.

**Norman et al. 2022.** Norman, J., D. Smith, and Q. Dean. 2022. Lake Fork
2021 fisheries management survey report. Texas Parks and Wildlife Department,
Inland Fisheries Division, Performance Report PWD RP T3200-1293.
Why: crappie voluntary release default: 6% of legal crappie released,
2020-2021 creel (Table 12).

**Ogle 2023.** Ogle, D. 2023. FSAdata: Data to Support Fish Stock
Assessment ('FSA') Package. R package version 0.4.1.
https://CRAN.R-project.org/package=FSAdata
Why: the Lake Erie Walleye data (WalleyeErie2, location 3 in 2010, as in the
rFAMS growth article) for the growth and weight-length complement figures and
the app's example growth file. FSAdata gives the source as unpublished Ohio
Department of Natural Resources data, not for use beyond education without
permission, so the data are built at run time and not stored in regSim.

**Ogle et al. 2026.** Ogle, D.H., J.C. Doll, A.P. Wheeler, and A. Dinno.
2026. FSA: Simple Fisheries Stock Assessment Methods. R package version
0.10.2. https://CRAN.R-project.org/package=FSA
Why: the Gabelhouse length categories for every species preset (PSDlit,
psdVal), natural mortality estimators (metaM), including the PaulyLNoT
equation behind the crappie, Walleye and catfish default M, von Bertalanffy fits to
uploaded age and length data (findGrowthStarts, makeGrowthFun) and the
weight-length bias correction (logbtcf).

**Pauly 1980.** Pauly, D. 1980. On the interrelationships between natural
mortality, growth parameters, and mean environmental temperature in 175 fish
stocks. Journal du Conseil International pour l'Exploration de la Mer
39:175-192.
Why: cited through Beamesderfer and North (1995): M from Pauly's regression
ran 23-35% below their averages, so a growth-based M is not used for black
bass.

**Payer et al. 1989.** Payer, R.D., R.B. Pierce, and D.L. Pereira. 1989.
Hooking mortality of walleyes caught on live and artificial baits. North
American Journal of Fisheries Management 9:188-192.
Why: Walleye discard mortality (0.10), the app default and the case-study script.

**Perry and Carver 1972.** Perry, W.G., and D.C. Carver. 1972. Length at
maturity and total length-collarbone length conversions for channel catfish,
Ictalurus punctatus, and blue catfish, Ictalurus furcatus, collected from
the marshes of southwest Louisiana. Proceedings of the Annual Conference
Southeastern Association of Game and Fish Commissioners, pages 541-552.
Why: Channel Catfish maturity: 50% mature at 11.35 in (288 mm), and 10%
and 90% at 203 and 374 mm.

**Perry and Carver 1977.** Perry, W.G., and D.C. Carver. 1977. Length at
maturity, total-collarbone length, and dressout for flathead catfish and
length at maturity of blue catfish, southwest Louisiana. Proceedings of the
Annual Conference Southeastern Association of Fish and Wildlife Agencies
31:529-537.
Why: Blue Catfish length at 50% maturity (489 mm), half of the 575-mm median
with Hale and Timmons (1988).

**Porak et al. 1986.** Porak, W., W.S. Coleman, and S. Crawford. 1986. Age,
growth, and mortality of Florida largemouth bass utilizing otoliths.
Proceedings of the Annual Conference Southeastern Association of Fish and
Wildlife Agencies 40:206-215.
Why: six Florida Largemouth Bass growth records (Table 5 lengths, refit) in
the southern growth pool.

**Prince and Hordyk 2019.** Prince, J., and A. Hordyk. 2019. What to do when
you have almost nothing: a simple quantitative prescription for managing
extremely data-poor fisheries. Fish and Fisheries 20:224-238.
Why: the 40% SPR reference line (a common management target).

**Pullen 2024.** Pullen, T.J. 2024. Effects of size-selective
catch-and-release angling on population size structure of two black bass
(Micropterus spp.) species in an Alabama reservoir. Master's thesis. Auburn
University, Auburn, Alabama.
Why: a southern Largemouth Bass growth record.

**Quist et al. 2003.** Quist, M.C., C.S. Guy, R.D. Schultz, and J.L.
Stephen. 2003. Latitudinal comparisons of walleye growth in North America
and factors influencing growth of walleyes in Kansas reservoirs. North
American Journal of Fisheries Management 23:677-692.
Why: 74 Walleye growth records (Table A.1, sexes combined) in the Walleye
growth presets.

**Reeves and Bruesewitz 2007.** Reeves, K.A., and R.E. Bruesewitz. 2007.
Factors influencing the hooking mortality of walleyes caught by recreational
anglers on Mille Lacs, Minnesota. North American Journal of Fisheries
Management 27:443-452.
Why: Walleye discard mortality (0.10), the app default and the case-study script.

**Reid 1985.** Reid, D.M. 1985. Effects of an episodic removal scheme on a
walleye population. Master's thesis. Lakehead University.
Why: Walleye fecundity exponent (three study years).

**Ricker 1975.** Ricker, W.E. 1975. Computation and interpretation of
biological statistics of fish populations. Bulletin of the Fisheries
Research Board of Canada 191.
Why: type-1 and type-2 fisheries, as rFAMS::seeMorts() defines them, for
comparing regSim's U with rFAMS and FAMS exploitation. regSim harvests at the
start of each year, before natural deaths.

**Rochet 2000.** Rochet, M.-J. 2000. Does the concept of spawning per recruit
make sense? ICES Journal of Marine Science 57:1160-1174.
Why: with density-dependent growth on, SPR is spawning relative to the
unfished equilibrium, not strictly per recruit.

**Serns 1982.** Serns, S.L. 1982. Walleye fecundity, potential egg
deposition, and survival from egg to fall young-of-year in Escanaba Lake,
Wisconsin, 1979-1981. North American Journal of Fisheries Management
2:388-394.
Why: Walleye fecundity exponent and eggs per kg.

**Serns and Kempinger 1981.** Serns, S.L., and J.J. Kempinger. 1981.
Relationship of angler exploitation to the size, age, and sex of walleyes in
Escanaba Lake, Wisconsin. Transactions of the American Fisheries Society
110:216-220.
Why: dome-shaped capture for Walleye (Table 3 exploitation by length).

**Smith et al. 2025.** Smith, D.R., D.L. Bennett, J.D. Norman, and M.S.
Allen. 2025. Live-imaging sonar use in Texas crappie fisheries: examining
population-level responses due to potential increases in exploitation.
Fisheries 50:151-162.
Why: the model regSim was first built for; White Crappie fast growth (Texas
reservoirs); White Crappie weight-length; maturity SD of 20 mm; 50% capture
length of 204 mm; maximum age 8; R0 of 10,000; discard mortality 0.09; the
low exploitation scenario (34%) behind the app's default capture rate of
0.34 (all Table 1); the 30% SPR reference line.

**Sylvia et al. 2021.** Sylvia, A., S.J. Dinsmore, and M.J. Weber. 2021.
Tournament and non-tournament anglers have little effect on a largemouth bass
population compared to natural mortality. Canadian Journal of Fisheries and
Aquatic Sciences 78:1597-1610.
Why: reports the 5-10% catch-and-release mortality of non-tournament black
bass from Muoneke and Childress (1994).

**Then et al. 2015.** Then, A.Y., J.M. Hoenig, N.G. Hall, and D.A. Hewitt.
2015. Evaluating the predictive performance of empirical estimators of
natural mortality rate using information on over 200 fish species. ICES
Journal of Marine Science 72:82-92.
Why: the default natural mortality for crappie, Walleye and catfish, their modified
Pauly length equation without temperature (PaulyLNoT in FSA::metaM(),
M = 4.118 K^0.73 Linf^-0.33 with Linf in cm), which FSA's documentation gives
as their preferred method when maximum age is not known; regSim's maximum age
is a model setting, not an observed age. The natural mortality figure
(scripts/m_estimates.R) also marks HoenigNLS, their preferred method when
maximum age is known.

**Walters and Post 1993.** Walters, C.J., and J.R. Post. 1993.
Density-dependent growth and competitive asymmetries in size-structured fish
populations: a theoretical model and recommendations for field experiments.
Transactions of the American Fisheries Society 122:34-45.
Why: hyperbolic density-dependent growth in which only asymptotic length
changes with density.

**Wolfert 1969.** Wolfert, D.R. 1969. Maturity and fecundity of walleyes
from the eastern and western basins of Lake Erie. Journal of the Fisheries
Research Board of Canada 26:1877-1888.
Why: two Walleye eggs per kg values (via Colby et al. 1979).

## Data sources without a publication

- North Carolina Wildlife Resources Commission survey data: Lake Rhodhiss
  (2005 to 2007) and Glenville Reservoir (2000 to 2002, 2005 report).
  Why: southern Largemouth Bass growth records.
- Frawley, Idaho Department of Fish and Game, unpublished catch-curve data.
  Why: Idaho M/K ratios for black bass, a reason M is not tied to K for black
  bass.
- Smallmouth Bass maturity at St. Marys River (Chong et al. 2015, via
  FishBase) and Lake Nipissing (2020 Smallmouth Bass report). Why: with Latta
  (1957), the three lengths behind the 294-mm L50.

analysis/fecundity-maturity/data lists every fecundity and maturity study
behind the presets, including values reported through Colby et al. (1979)
and Serns (1982).

## Voluntary release and annual catch rates

- Driscoll, M. T., and D. E. Ashe. 2011. Survey report for Sam Rayburn Reservoir, 2010. Texas Parks and Wildlife Department, Inland Fisheries Division. https://tpwd.texas.gov/publications/pwdpubs/media/lake_survey/pwd_rp_t3200_1371_2010.pdf
- Driscoll, M. T., J. L. Smith, and R. A. Myers. 2007. Impact of tournaments on the largemouth bass population at Sam Rayburn Reservoir, Texas. North American Journal of Fisheries Management 27:425–433. https://doi.org/10.1577/M06-075.1
- Fayram, A. H. 2003. A comparison of regulatory and voluntary release of muskellunge and walleyes in northern Wisconsin. North American Journal of Fisheries Management 23:619–624.
- Gaeta, J. W., B. Beardmore, A. W. Latzka, B. Provencher, and S. R. Carpenter. 2013. Catch-and-release rates of sport fishes in northern Wisconsin from an angler diary survey. North American Journal of Fisheries Management 33:606–614. https://doi.org/10.1080/02755947.2013.785997
- McCormick, J. L. 2016. Using tag-return models to estimate the number of times fish are captured in fisheries with high catch-and-release rates. North American Journal of Fisheries Management 36:584–589. https://doi.org/10.1080/02755947.2016.1152330
- Myers, R., J. Taylor, M. Allen, and T. F. Bonvechio. 2008. Temporal trends in voluntary release of largemouth bass. North American Journal of Fisheries Management 28:428–433. https://doi.org/10.1577/M06-265.1
- Norman, J., D. Smith, and Q. Dean. 2022. Lake Fork 2021 fisheries management survey report. Texas Parks and Wildlife Department, Inland Fisheries Division. https://tpwd.texas.gov/publications/pwdpubs/media/lake_survey/pwd_rp_t3200_1293_2021.pdf
- Weber, M. J., A. Sylvia, and B. Maahs. 2026. Beyond the weigh-in: assessing population-level consequences of Largemouth Bass tournament mortality. North American Journal of Fisheries Management. https://doi.org/10.1093/najfmt/vqag065
