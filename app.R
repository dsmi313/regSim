library(shiny)
library(dplyr)
library(tidyr)
library(ggplot2)
library(plotly)

source("R/species_presets.R")
source("R/growth_presets.R")
source("R/length_bins.R")
source("R/model_core.R")
source("R/summarize.R")
source("R/yield_curve.R")
source("R/validation_checks.R")
source("R/uncertainty.R")
source("R/metrics.R")
source("R/rfams_fsa.R")
source("R/per_recruit.R")

# Version shown on the About tab (from DESCRIPTION in this development copy)
app_version <- tryCatch(read.dcf("DESCRIPTION", fields = "Version")[1, 1],
                        error = function(e) "development")

# Parameter symbols are set in italics. Text marks a symbol with asterisks,
# "*U*₀", and ital() turns the marks into <i></i> after escaping the text.
ital <- function(x) HTML(gsub("\\*([^*]+)\\*", "<i>\\1</i>", htmltools::htmlEscape(x)))

# Consistent precision for numeric result axes and hover values.
app_ggplotly <- function(p, ...) {
  plotly::ggplotly(p, ...) %>%
    plotly::layout(yaxis = list(tickformat = ".4f", hoverformat = ".4f"))
}

# UI Definition
ui <- fluidPage(
  titlePanel("Length-Structured Population Model: YPR Analysis"),
  
  sidebarLayout(
    sidebarPanel(
      h3("Model Parameters"),
      
      # Species Selection
      h4("Species / Biological Parameters"),
      selectInput("species", "Species:",
                  choices = c("White Crappie" = "white_crappie",
                              "Black Crappie" = "black_crappie",
                              "Walleye" = "walleye",
                              "Largemouth Bass (North)" = "lmb_north",
                              "Largemouth Bass (South)" = "lmb_south",
                              "Smallmouth Bass" = "smb",
                              "Channel Catfish" = "channel_catfish",
                              "Blue Catfish" = "blue_catfish",
                              "Custom" = "custom"),
                  selected = "white_crappie"),
      
      h5(ital("Weight-Length Relationship: *W* = *a* × *L*^*b*")),
      helpText(tags$small(tags$em("W in g, L in mm (the model converts weight to kg)"))),
      numericInput("wl_a", ital("*a* (coefficient):"), value = 2.40991e-6, min = 1e-8, max = 1e-3, step = 1e-7),
      numericInput("wl_b", ital("*b* (exponent):"), value = 3.375, min = 2.5, max = 4.0, step = 0.001),
      
      numericInput("mat_size", "Length at 50% Maturity (mm):", value = 200, min = 50, max = 800, step = 10),
      numericInput("mat_sd", "SD of Length at Maturity (mm):", value = 20, min = 1, max = 200, step = 1),
      helpText(tags$small(tags$em("Fish at this size are sexually mature"))),
      
      numericInput("stock_size", "Stock Size (mm):", value = 130, min = 50, max = 400, step = 1),
      numericInput("quality_size", "Quality Size (mm):", value = 200, min = 50, max = 1000, step = 5),
      numericInput("preferred_size", "Preferred Size (mm):", value = 250, min = 50, max = 1500, step = 5),
      numericInput("memorable_size", "Memorable Size (mm):", value = 300, min = 100, max = 1500, step = 5),
      numericInput("trophy_size", "Trophy Size (mm):", value = 380, min = 100, max = 1500, step = 5),
      helpText(tags$small(tags$em("PSD = quality-size fish / stock-size fish; PSD-M = memorable-size fish / stock-size fish (Neumann et al. 2012). Each species preset takes these lengths from FSA's PSDlit table, which gives the Gabelhouse (1984) lengths for every preset species."))),
      helpText(tags$small(tags$em("QPR, MPR, and TPR = quality-, memorable-, and trophy-size fish in the population per 100 unfished recruits (final 50 years)."))),
      selectizeInput("psd_species", "Length categories from FSA for another species:", choices = NULL,
                     options = list(placeholder = "Choose a species")),
      helpText(tags$small(tags$em("Fills stock, quality, preferred, memorable, and trophy sizes from FSA::psdVal() (Ogle et al.) for any species in PSDlit, for example for a Custom species."))),
      
      numericInput("nat_mort", ital("Natural Mortality (*M*):"), value = 0.35, min = 0.05, max = 1.0, step = 0.01),
      helpText(tags$small(tags$em("Length-dependent natural mortality follows Lorenzen (2022), with M inversely proportional to fish length: smaller fish have higher M. The entered value is the annual instantaneous M calibrated to the abundance-weighted mean for stock-size and larger fish in the unfished population. Annual survival at each length is exp(-M)."))),
      actionLink("show_m_estimates", "Natural mortality estimates from rFAMS and FSA"),
      helpText(tags$small(tags$em("Estimates of adult M from the growth parameters, maximum age, and weight-length exponent entered here, with rFAMS::est_natmort(), which uses FSA::metaM()."))),
      
      numericInput("rec_cv", "Recruitment CV:", value = 0.8, min = 0.0, max = 1.5, step = 0.05),
      helpText(tags$small(tags$em("Coefficient of variation for stochastic recruitment (0 = deterministic, higher = more variable)"))),
      selectInput("rec_pattern_type", "Recruitment pattern:",
                  choices = c("Independent years" = "none",
                              "Autocorrelated years" = "ar1",
                              "Strong year class every Nth year (rFAMS)" = "nth",
                              "Strong year classes at random intervals (rFAMS)" = "randint",
                              "Upload a recruitment series (CSV)" = "upload"),
                  selected = "none"),
      conditionalPanel(
        condition = "input.rec_pattern_type == 'ar1'",
        sliderInput("rec_rho", ital("Correlation between successive years (*ρ*):"),
                    min = -0.9, max = 0.9, value = 0.5, step = 0.05)
      ),
      conditionalPanel(
        condition = "input.rec_pattern_type == 'nth'",
        numericInput("str_every", "Strong year class every (years):", value = 5, min = 2, max = 30, step = 1),
        numericInput("str_size", "Strong year class size (times other years):", value = 3, min = 1, max = 20, step = 0.5)
      ),
      conditionalPanel(
        condition = "input.rec_pattern_type == 'randint'",
        numericInput("str_freq", "Average years between strong year classes:", value = 5, min = 2, max = 30, step = 1),
        numericInput("str_size2", "Strong year class size (times other years):", value = 3, min = 1, max = 20, step = 0.5)
      ),
      conditionalPanel(
        condition = "input.rec_pattern_type == 'upload'",
        fileInput("rec_file", "CSV with recruits (or multipliers) by year in the first column:",
                  accept = c(".csv", "text/csv"))
      ),
      helpText(tags$small(tags$em("Autocorrelation keeps the same lognormal deviations and mean but makes good and poor years come in runs. Strong year classes come from rFAMS::genRecruits() (Doll and Ogle 2026). Patterns multiply each fished year's recruitment, scaled to average 1 so mean recruitment stays at R₀, and the recruitment CV above still adds lognormal noise. An uploaded series is recycled if it is shorter than the 100 fished years."))),
      
      numericInput("R0", ital("Unfished Recruitment (*R*₀):"), value = 10000, min = 100, max = 1000000, step = 1000),
      helpText(tags$small(tags$em("Average recruitment in unfished equilibrium (number of age-1 fish)"))),
      
      numericInput("amax", "Maximum Age (years):", value = 8, min = 5, max = 50, step = 1),
      helpText(tags$small(tags$em("Maximum age class in the model"))),
      
      # Density-Dependent Recruitment (Experimental)
      h4("Recruitment Dynamics (Experimental)", style = "color: orange;"),
      checkboxInput("enable_ddr", "Enable Density-Dependent Recruitment", value = FALSE),
      helpText(tags$small(tags$em(tags$strong("⚠️ Experimental:"), " When disabled (default), recruitment = constant R₀ with stochastic noise (traditional per-recruit model). When enabled, recruitment depends on egg production the year before."))),
      conditionalPanel(
        condition = "input.enable_ddr == true",
        radioButtons("sr_model", "Stock-recruitment curve:",
                     choices = c("Beverton-Holt" = "bevholt", "Ricker" = "ricker"),
                     selected = "bevholt", inline = TRUE),
        helpText(tags$small(tags$em("Both curves are set by steepness h and pass through unfished recruitment at unfished egg production. Ricker recruitment falls again when egg production is high, so moderate fishing can raise recruitment above R₀ (overcompensation)."))),
        sliderInput("steepness", ital("Steepness (*h*):"),
                    min = 0.5, max = 0.95, value = 0.7, step = 0.01),
        helpText(tags$small(tags$em("Steepness h = recruitment at 20% of unfished egg production, as a fraction of unfished recruitment. Higher h = stronger compensation: at h = 0.95 recruitment stays nearly constant until the stock is small; at h = 0.5 recruitment falls off sooner as the stock declines (h = 0.2 would make recruitment proportional to egg production). Myers et al. (1999, Table 1) list median steepness, with the 20th and 80th percentiles, for many species."))),
        br(),
        checkboxInput("enable_depensation", "Enable Depensation (Allee Effects)", value = FALSE),
        helpText(tags$small(tags$em("When enabled, recruitment is multiplied by (E / 0.2 E₀)² when egg production E falls below 20% of unfished (E₀), so it drops off steeply toward zero. Simulates mate-finding failure, predator swamping failure, and other critical thresholds.")))
      ),
      br(),

      # Density-Dependent Growth (Experimental)
      h4("Growth Dynamics (Experimental)", style = "color: orange;"),
      checkboxInput("enable_ddg", "Enable Density-Dependent Growth", value = FALSE),
      helpText(tags$small(tags$em(tags$strong("⚠️ Experimental:"), " When disabled (default), every year uses the growth curve below. When enabled, L∞ changes each year with the total number of fish (K stays the same): at unfished density growth equals the curve below, and with fewer fish they grow toward a larger L∞ (Walters and Post 1993; Ahrens et al. 2020). Natural mortality follows, since M depends on length. Runs are slower."))),
      conditionalPanel(
        condition = "input.enable_ddg == true",
        sliderInput("ddg_tau", ital("*L*∞ multiplier at very low density (*τ*):"),
                    min = 1, max = 1.5, value = 1.11, step = 0.01),
        helpText(tags$small(tags$em("How much larger L∞ gets as density falls toward zero. 1 = no effect. The default 1.11 makes L∞ 11% larger near zero density than at unfished density. Ahrens et al. (2020) used 1.11 for tau, the relative increase in size at low density, the average Lorenzen and Enberg (2002) reported for populations with density-dependent growth, and explored 1 to 1.5.")))
      ),
      br(),
      
      # Growth Parameters
      h4("Growth Parameters (von Bertalanffy)"),
      helpText(tags$small(tags$em("L∞ = max length, K = growth rate, t₀ = age at length 0"))),
      selectInput("growth_preset", "Load Preset:",
                  choices = c("Custom" = "custom", "Slow" = "slow", "Moderate" = "moderate", "Fast" = "fast"),
                  selected = "moderate"),
      numericInput("linf", ital("*L*∞ (mm):"), value = 353, min = 250, max = 2000, step = 1),
      numericInput("vbk", ital("*K*:"), value = 0.374, min = 0.01, max = 1.5, step = 0.001),
      numericInput("t0", ital("*t*₀:"), value = 0.197, min = -3.0, max = 2.0, step = 0.001),
      
      numericInput("growth_cv", "Growth CV (length at age):", value = 0.15, min = 0.0, max = 1.0, step = 0.05),
      helpText(tags$small(tags$em("Coefficient of variation in length at age (default 0.15, based on Texas crappie length-at-age data; 0 = deterministic). The SD of length at each age is CV times the mean length at that age, so absolute spread grows with age and some fish grow past Linf. Higher values produce more overlapping size modes in the length-frequency distribution; lower values produce clearly delineated year-class modes. Adjust to match length at age in your observed data."))),
      fileInput("growth_file", "Fit growth from your fish (CSV):", accept = c(".csv", "text/csv")),
      helpText(tags$small(tags$em("Columns age and length (mm), plus weight (g) for the weight-length fit. Growth is fitted with FSA::findGrowthStarts() and FSA::makeGrowthFun(), as in the rFAMS growth article; the growth CV is the spread of lengths around the fitted curve."))),
      uiOutput("erie_example_ui"),
      uiOutput("growth_fit_ui"),
      
      # Exploitation Parameters
      h4("Exploitation Parameters"),
      helpText(tags$small(tags$em("U₀ = capture rate: the annual proportion of fully vulnerable fish caught, before voluntary release (notation of Allen et al. 2009)"))),
      sliderInput("exploitation", ital("Capture rate (*U*₀):"),
                  min = 0.0, max = 1.0, value = 0.34, step = 0.01),
      helpText(tags$small(tags$em("Fish are harvested at the start of each year; the fish that survive fishing then spawn, and natural deaths follow. The Per Recruit tab compares the exploitation rate U with the rates in rFAMS and FAMS."))),
      sliderInput("release_legal", "Legal fish released voluntarily (%):",
                  min = 0, max = 100, value = 0, step = 5),
      selectInput("release_who", "Released fish:",
                  choices = c("Any legal size" = "all",
                              "Memorable size and larger" = "memorable",
                              "Trophy size and larger" = "trophy"),
                  selected = "all"),
      helpText(tags$small(tags$em("Share of legal fish that anglers catch and choose to release, either at any legal size or only big fish (memorable or trophy size and larger, using the lengths above). Released fish die at the discard mortality rate, like fish released because of a length limit, so catch stays the same, harvest falls, and dead discards rise."))),
      uiOutput("u_display"),
      
      # Vulnerability Parameters
      h4("Vulnerability & Selectivity"),
      helpText(tags$small(tags$em("Size at which fish become vulnerable to gear and regulations"))),
      numericInput("capsize", "Length at 50% Capture (mm):",
                   value = 204, min = 100, max = 300),
      numericInput("cap_spread", "Capture curve spread (% of 50% capture length):",
                   value = 10, min = 0.5, max = 30, step = 0.5),
      helpText(tags$small(tags$em("Default 10% follows Allen et al. (2013); 1% is close to knife-edge."))),
      checkboxInput("enable_dome", "Dome-shaped capture (largest fish less vulnerable)", value = TRUE),
      conditionalPanel(
        condition = "input.enable_dome == true",
        numericInput("dome_start", "Decline begins at (mm):", value = 300, min = 100, max = 2000),
        numericInput("dome_half", "50% vulnerable at (mm):", value = 360, min = 100, max = 2500),
        helpText(tags$small(tags$strong("These lengths should be informed by local catch or tag-return data when available."))),
        helpText(tags$small(tags$em(
          "The dome lowers capture vulnerability of the largest fish. Vulnerability is 99% of the ascending curve at the first length ",
          "and 50% at the second, and keeps falling above that. ",
          "The dome is on by default for crappie (300 and 360 mm; Miranda and Dorr 2000) and Walleye (430 and 600 mm; Serns and Kempinger 1981), ",
          "which have size-specific angler return data. It is off for other species; for Largemouth Bass, capture and fishing mortality rates from angler tag returns did not differ between 350 to 500 mm and longer fish (Kerns et al. 2015). ",
          "If turned on for those species, the placeholder starts the decline at memorable length and reaches 50% at L-infinity, with no supporting data.")))
      ),
      
      # Regulation type: mutually exclusive options
      h4("Length Regulations (choose one)"),
      helpText(tags$small(tags$em("Select either standard minimum, slot limit, OR maximum limit - not multiple"))),
      
      numericInput("harvlim", "Minimum Harvest Size (mm):",
                   value = 254, min = 150, max = 450),
      
      checkboxInput("enable_slot", "Enable Slot Limit", value = FALSE),
      conditionalPanel(
        condition = "input.enable_slot == true",
        radioButtons("slot_type", "Slot Type:",
                     choices = c("Harvest (keep fish WITHIN slot)" = "harvest",
                                 "Protective (protect fish WITHIN slot)" = "protective"),
                     selected = "harvest"),
        numericInput("slot_upper", "Maximum Size (mm):",
                     value = 406, min = 250, max = 500),
        helpText(tags$small(tags$em("Harvest: harvest ONLY between min-max. Protective: PROTECT between min-max")))
      ),
      
      conditionalPanel(
        condition = "input.enable_slot == false",
        checkboxInput("enable_max_limit", "Enable Maximum Length Limit", value = FALSE),
        conditionalPanel(
          condition = "input.enable_max_limit == true && input.enable_slot == false",
          numericInput("max_harvest_size", "Maximum Harvest Size (mm):",
                       value = 500, min = 300, max = 800),
          helpText(tags$small(tags$em("Protects all fish above this size. Harvestable window: Capture Size to Maximum Size.")))
        )
      ),
      
      # Regulation change part way through a run
      h4("Regulation Change (optional)"),
      checkboxInput("enable_change", "Change the regulation part way through the run", value = FALSE),
      conditionalPanel(
        condition = "input.enable_change == true",
        numericInput("change_year", "Fished year the new regulation starts:", value = 30, min = 1, max = 100, step = 1),
        sliderInput("exploitation2", ital("New capture rate (*U*₀):"), min = 0, max = 1, value = 0.34, step = 0.01),
        uiOutput("u2_display"),
        conditionalPanel(
          condition = "input.enable_slot == true || input.enable_max_limit == false",
          numericInput("harvlim2", "New minimum harvest size (mm):", value = 305, min = 0, max = 2000)),
        conditionalPanel(
          condition = "input.enable_slot == false && input.enable_max_limit == true",
          helpText(tags$small(tags$em("A maximum length limit has no minimum, so only U₀ changes.")))),
        helpText(tags$small(tags$em("From that year on, U₀ and the minimum length (or the lower edge of a slot) change; any slot or maximum length stays. The Time Series tab marks the change and gives the years each output takes to settle at its new level. Summaries use the last 50 fished years, so start the change at least 50 years before the run ends (Years to Simulate minus the burn-in of maximum age + 20) to summarize the new regulation.")))
      ),

      # Mortality Parameters
      h4("Mortality"),
      helpText(tags$small(tags$em("Proportion of released fish that die"))),
      numericInput("dismort", ital("Discard Mortality Rate (*D*):"),
                   value = 0.09, min = 0.0, max = 1.0, step = 0.01),
      
      # Simulation Parameters
      h4("Simulation Settings"),
      numericInput("nsim", "Number of Simulations:",
                   value = 1000, min = 100, max = 10000, step = 100),
      numericInput("ymax", "Years to Simulate:",
                   value = 128, min = 30, max = 500),
      helpText(tags$small(tags$em("Total years, including an unfished burn-in of maximum age + 20 years; the rest are fished. Results average the last 50 fished years (all of them if there are fewer). Species presets set maximum age + 120, so 100 fished years."))),

      h4("Uncertainty"),
      selectInput("mort_uncertainty", ital("Mortality Uncertainty (*M*, *U*₀, Discard):"),
                  choices = c("Off", "Low", "Medium", "High"),
                  selected = "Off"),
      helpText(tags$small(tags$em(
        "Adds CV-based variation (Low = 10%, Medium = 20%, High = 30%) to",
        "natural mortality (M), capture rate (U₀), and discard mortality.",
        "Use this when uncertain about the true mortality rates for this stock."
      ))),
      selectInput("growth_uncertainty", ital("Growth Uncertainty (*L*∞, *K*):"),
                  choices = c("Off", "Low", "Medium", "High"),
                  selected = "Off"),
      helpText(tags$small(tags$em(
        "Samples a single growth-vigor factor: larger-than-nominal L∞ is paired with slower K,",
        "and vice versa, keeping L∞ × K at its nominal value, since L∞ and K are negatively correlated among populations (Helser and Lai 2004).",
        "Low = 10%, Medium = 20%, High = 30% CV on the growth-vigor factor.",
        "Different from Growth CV, which controls within-population size variability.",
        "Rebuilds growth structures per sample — slower than mortality uncertainty."
      ))),

      actionButton("run_sim", "Run Simulation", class = "btn-primary"),
      br(),
      br(),
      
      # Scenario Comparison
      h4("Scenario Comparison"),
      textInput("scenario_name", "Scenario Name:", value = ""),
      actionButton("save_scenario", "Save Scenario for Comparison", class = "btn-success"),
      br(),
      br(),
      uiOutput("scenario_delete_ui"),
      br(),
      actionButton("clear_scenarios", "Clear All Scenarios", class = "btn-warning"),
      br(),
      br(),
      downloadButton("download_results", "Download Current Results"),
      downloadButton("download_comparison", "Download Comparison")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("Results Summary",
                 br(),
                 h4("Simulation Results"),
                 uiOutput("summary_stats"),
                 br(),
                 plotlyOutput("ypr_plot", height = "300px"),
                 plotlyOutput("spr_plot", height = "300px"),
                 plotlyOutput("bb0_plot", height = "300px"),
                 plotlyOutput("psd_plot", height = "300px"),
                 plotlyOutput("psdm_plot", height = "300px"),
                 plotlyOutput("qpr_plot", height = "300px"),
                 plotlyOutput("mpr_plot", height = "300px"),
                 plotlyOutput("tpr_plot", height = "300px"),
                 uiOutput("param_hist_ui")
        ),

        tabPanel("Time Series",
                 br(),
                 uiOutput("change_info"),
                 helpText("SPR above 1 means egg production exceeds the unfished reference. Good recruitment years can produce this result; density-dependent recruitment or growth can also contribute."),
                 plotlyOutput("timeseries_plot", height = "1750px")
        ),
        
        tabPanel("Population Structure",
                 br(),
                 h4("Age Distribution at Equilibrium"),
                 helpText("Shows fish in each age class in the final simulated year, after survival from the previous year, growth, and recruitment, and before that year's fishing. Ages are tracked directly from recruited cohorts (no back-calculation).",
                          tags$br(),
                          tags$strong("Bars show mean abundance across simulations."), "Shaded area shows the 2.5th–97.5th percentiles across simulations."),
                 plotlyOutput("pop_structure", height = "500px"),
                 br(),
                 h4("Length-Frequency Distribution"),
                 helpText("Shows fish lengths in the final simulated year, after survival from the previous year, growth, and recruitment, and before that year's fishing. Bars show mean abundance; the shaded area shows the 2.5th–97.5th percentiles across simulations.",
                          tags$br(),
                          tags$strong("Tip:"), " If year-class modes appear too sharply delineated compared to your data, increase the Growth CV parameter."),
                 plotlyOutput("length_frequency", height = "400px"),
                 br(),
                 h4("Vulnerability by Length"),
                 helpText("Blue curve: probability a fish is caught (capture vulnerability). Red curve: probability a caught fish is legally harvestable. Green line: quality-size cutoff; PSD counts fish at or above quality length among fish at or above stock length, and QPR counts them per 100 recruits. Gold line: memorable-size cutoff (VulMem); PSD-M counts fish at or above memorable length among fish at or above stock length, and MPR counts them per 100 recruits. Brown line: trophy-size cutoff; TPR counts fish at or above trophy length per 100 recruits."),
                 plotlyOutput("vulnerability_plot", height = "400px")
        ),
        
        tabPanel("Compare Scenarios",
                 br(),
                 h4("Saved Scenarios"),
                 uiOutput("scenarios_list"),
                 br(),
                 h4("Comparison Plots"),
                 plotlyOutput("compare_ypr", height = "400px"),
                 plotlyOutput("compare_spr", height = "400px"),
                 plotlyOutput("compare_psd", height = "400px"),
                 plotlyOutput("compare_psdm", height = "400px"),
                 plotlyOutput("compare_qpr", height = "400px"),
                 plotlyOutput("compare_mpr", height = "400px"),
                 plotlyOutput("compare_tpr", height = "400px"),
                 br(),
                 h4("Summary Table"),
                 helpText("Years open to harvest: the mean years a fish spends at lengths the regulation lets anglers keep before it first reaches memorable or trophy length, over all the fish that reach it, following fish with natural mortality only (regSim::harvest_exposure()). It depends on the regulation and growth, not on the exploitation rate or voluntary release; fewer years leave more fish to reach the length."),
                 tableOutput("compare_table")
        ),
        
        tabPanel("Yield Curves",
                 br(),
                 sliderInput("yield_curve_nsim", "Number of Simulations per Point:",
                             min = 500, max = 10000, value = 1000, step = 500, ticks = FALSE),
                 helpText(tags$small(tags$em("Higher values = smoother curves but slower. 1000-2000 recommended for publication quality."))),
                 actionButton("run_yield_curve", "Generate Yield Curve", class = "btn-primary"),
                 br(),
                 br(),
                 conditionalPanel(
                   condition = "input.enable_ddr == true && output.msy_plot",
                   h4("Maximum Sustainable Yield (MSY) Analysis"),
                   helpText(ital("Shows total yield and equilibrium recruitment across capture rates (*U*₀). With voluntary release the exploitation rate is *U* = *U*₀ × (1 - release)."),
                            tags$br(),
                            tags$strong("Red star marks MSY:"), ital(" the maximum sustainable yield and the capture rate that gives it (*U*₀ at MSY)."),
                            tags$br(),
                            tags$strong("Total Yield (blue):"), ital(" YPR × *R*₀ - the actual population-level harvest (YPR is per unfished recruit, so lost recruitment is already in it)."),
                            tags$br(),
                            tags$strong("Recruitment (green):"), " Equilibrium recruitment at each capture rate (with DDR if enabled).")
                 ),
                 conditionalPanel(
                   condition = "input.enable_ddr == true",
                   plotlyOutput("msy_plot", height = "500px"),
                   br()
                 ),
                 conditionalPanel(
                   condition = "output.yield_curve_plot",
                   h4("Yield Per Recruit vs Capture Rate"),
                   helpText(ital("Shows how YPR and SPR respond to different capture rates (*U*₀) with current growth and selectivity parameters."),
                            tags$br(),
                            tags$strong("Shaded bands show mean ± 1.96 × SD across simulations"),
                            "to show variability among simulated outcomes. Bounds are limited to valid ranges where applicable; the bands are not empirical 95% intervals.",
                            tags$br(),
                            "Reference lines show common SPR reference points: 40%, a common management target (Harford et al. 2019; Prince and Hordyk 2019), and 30%, below which recruitment overfishing is a concern (Dotson et al. 2009; Smith et al. 2025).")
                 ),
                 plotlyOutput("yield_curve_plot", height = "400px"),
                 plotlyOutput("spr_curve_plot", height = "400px"),
                 plotlyOutput("psd_curve_plot", height = "400px"),
                 plotlyOutput("psdm_curve_plot", height = "400px"),
                 plotlyOutput("qpr_curve_plot", height = "400px"),
                 plotlyOutput("mpr_curve_plot", height = "400px"),
                 plotlyOutput("tpr_curve_plot", height = "400px")
        ),
        
        tabPanel("Per Recruit",
                 br(),
                 helpText("Numbers, biomass, harvest, and yield per 100 recruits by age and by length at equilibrium with the current settings and constant recruitment (regSim::per_recruit_profile()), the length-structured counterpart of the results by age from the rFAMS dynamic pool model. Fish reaching a length are counted the first year they reach it (regSim::length_reach()), like the nAt outputs of rFAMS::yprBH_MinLL(); with growth variation, some fish reach lengths their cohort's mean never does."),
                 actionButton("run_profile", "Compute per-recruit profile", class = "btn-primary"),
                 br(), br(),
                 plotlyOutput("profile_age", height = "430px"),
                 plotlyOutput("profile_length", height = "430px"),
                 h4("Fish reaching lengths of interest (per 100 recruits)"),
                 helpText("Years open to harvest before reaching it: the mean years a fish spends at lengths the regulation lets anglers keep before it first reaches the length, over all the fish that reach it, following fish with natural mortality only (regSim::harvest_exposure()). It depends on the regulation and growth, not on the exploitation rate or voluntary release."),
                 tableOutput("reach_table"),
                 h4("Mortality rates in FAMS terms"),
                 helpText(ital("regSim harvests a share *U* of the legal fish at the start of each year (the exploitation rate, *U*₀ × (1 - release)), then natural deaths happen: FAMS calls this conditional fishing mortality (*cf*) in a type-1 fishery (Ricker 1975). rFAMS yield per recruit instead spreads fishing through the year alongside natural deaths (a type-2 fishery), so the same rate harvests fewer fish there; *u* below is the share harvested each year. From rFAMS::seeMorts() with *cf* = *U* and *cm* = 1 - exp(-*M*), using the adult *M* in the sidebar. When only memorable or trophy fish are released, *U* is the rate over all legal fish in a run with the current settings. Deaths of released fish are not included. *F*, *M*, and *Z* are instantaneous rates, *A* is total annual mortality, and *v* the share dying naturally.")),
                 tableOutput("fams_table")
        ),

        tabPanel("Length Limits",
                 br(),
                 helpText(ital("An output over a grid of minimum length limits and capture rates (*U*₀) with the current settings and deterministic recruitment (no random recruitment variation). Recruitment can still change with stock size when density-dependent recruitment is enabled. This is the regSim counterpart of the yield isopleths in the rFAMS minimum length article. The black line is SPR = 30%. Only the minimum length varies; a slot or maximum length limit set in the sidebar is ignored here.")),
                 fluidRow(
                   column(3, numericInput("grid_L_lo", "Shortest limit (mm):", value = 0, min = 0, step = 10)),
                   column(3, numericInput("grid_L_hi", "Longest limit (mm):", value = 310, min = 10, step = 10)),
                   column(3, numericInput("grid_L_by", "Step (mm):", value = 10, min = 5, step = 5)),
                   column(3, selectInput("grid_metric", "Output:",
                                         choices = c("SPR" = "SPR", "YPR (kg)" = "YPR", "B/B0" = "BB0",
                                                     "Memorable fish per 100 recruits" = "MPR",
                                                     "Trophy fish per 100 recruits" = "TPR", "PSD" = "PSD")))
                 ),
                 actionButton("run_grid", "Run grid", class = "btn-primary"),
                 br(), br(),
                 plotlyOutput("grid_plot", height = "560px")
        ),

        tabPanel("About",
                 br(),
                 h3("Length-Structured Population Model with Growth Variability"),
                 shiny::tags$p(em(paste("regSim version", app_version))),
                 shiny::tags$p("This Shiny app implements a length-structured population model with individual growth variability, originally developed for:"),
                 shiny::tags$p(em("Smith, D.R., Bennett, D.L., Norman, J.D., Allen, M.S. 2025. Live-imaging sonar use in Texas crappie fisheries: Examining population-level responses due to potential increases in exploitation. Fisheries 50:151-162. ",
                      a(href = "https://doi.org/10.1093/fshmag/vuae015", "https://doi.org/10.1093/fshmag/vuae015"))),
                 br(),
                 h4("Multi-Species Capability"),
                 shiny::tags$p("The model includes presets for multiple species with standardized parameters:"),
                 tags$ul(
                   tags$li(strong("White Crappie:"), "Parameters from Smith et al. (2025); slow and moderate growth from Allen and Miranda (1995), fast growth from Texas reservoirs (Smith et al. 2025)"),
                   tags$li(strong("Black Crappie:"), "Growth from FishBase medians; weight-length from Dotson et al. (2009)"),
                   tags$li(strong("Walleye:"), "Growth from 44 FishBase records and the 74 populations in Quist et al. (2003, Table A.1)"),
                   tags$li(strong("Largemouth Bass (North) and (South):"), "Separate northern and southern growth presets (see below)"),
                   tags$li(strong("Smallmouth Bass:"), "Growth from FishBase medians"),
                   tags$li(strong("Channel Catfish:"), "Growth from FishBase medians"),
                   tags$li(strong("Blue Catfish:"), "Growth from FishBase medians"),
                   tags$li(strong("Custom:"), "Enter your own species-specific parameters")
                 ),
                 shiny::tags$p(ital("Growth presets for Black Crappie, Walleye, Smallmouth Bass, and the catfishes are quartiles of published von Bertalanffy estimates: slow pairs the 75th percentile of *L*∞ with the 25th percentile of *K* and *t*₀, moderate uses the medians, and fast pairs the 25th percentile of *L*∞ with the 75th percentile of *K* and *t*₀. *L*∞ and *K* are negatively correlated among populations, so large *L*∞ goes with low *K*. inst/extdata/growth_records.csv in the regSim repository lists every record, and inst/extdata/growth_defaults.R builds the presets from it.")),
                 br(),
                 h4("Largemouth Bass growth presets: North and South"),
                 shiny::tags$p("Largemouth Bass grow differently with latitude: southern populations grow faster in their first years, and northern populations grow slower and live longer (Beamesderfer and North 1995; Helser and Lai 2004). The app therefore offers two Largemouth Bass options. Choose the one closest to your water body."),
                 tags$ul(
                   tags$li(strong("Records:"), "Each option is built from published von Bertalanffy growth estimates: the state means compiled by Beamesderfer and North (1995, Table A.2), which are also the FishBase records, plus single-population fits (e.g., six Florida lakes refit from Porak et al. 1986) and, in the southern option, the Beamesderfer and North 75th-percentile (\"high productivity\") curve used by Allen and Pine (2000). The northern option has 26 records and the southern option 21."),
                   tags$li(strong("Region:"), "South = 37 degrees N or below; North = above 37 degrees N. New Mexico (33 degrees N) is grouped with the North because of its high elevation (1,396 m) and slow growth."),
                   tags$li(strong(ital("*L*∞ and *K*:")), ital("Slow growth pairs the 75th percentile of *L*∞ with the 25th percentile of *K*; moderate uses the medians; fast pairs the 25th percentile of *L*∞ with the 75th percentile of *K*. Pairing large *L*∞ with low *K* follows the negative correlation between the two among Largemouth Bass populations (Helser and Lai 2004).")),
                   tags$li(strong(ital("*t*₀:")), ital("Set the same way (slow = 25th percentile, moderate = median, fast = 75th percentile) from records with an estimated *t*₀. Beamesderfer and North fixed *t*₀ at -0.024, so state *t*₀ values come from refitting their Table A.1 mean lengths at age with *t*₀ estimated.")),
                   tags$li(strong(ital("Values (*L*∞ mm / *K* / *t*₀):")), "North slow 687 / 0.143 / -0.15, moderate 591 / 0.185 / 0.05, fast 556 / 0.220 / 0.18. South slow 666 / 0.160 / -0.75, moderate 619 / 0.254 / -0.33, fast 563 / 0.280 / -0.07."),
                   tags$li(strong("Check:"), "Predicted length at age 1 (North 92 to 104 mm; South 146 to 177 mm) matches the observed state medians (North 93 mm; South 145 mm)."),
                   tags$li(strong("Full record list:"), "inst/extdata/lmb_growth_presets.xlsx in the regSim repository lists every record, its source, and the formulas.")
                 ),
                 br(),
                 h4("Model Features"),
                 shiny::tags$p("The model simulates fish populations using length-structured dynamics with:"),
                 tags$ul(
                   tags$li(strong("Length bins:"), "10mm bins tracking fish by total length (TL)"),
                   tags$li(strong("Growth variability:"), "Individual variation in growth using mechanistic von Bertalanffy with coefficient of variation (CV)"),
                   tags$li(strong("Growth transition matrix:"), ital("Age-specific movement between length bins that holds the CV of length at age constant; fish keep their relative size, so some grow past *L*∞")),
                   tags$li(strong("Weight-length relationships:"), "W = a × L^b (W in g, L in mm): White Crappie from Smith et al. (2025); Black Crappie from Dotson et al. (2009); Walleye from Allen et al. (2013); Largemouth Bass from Beamesderfer and North (1995; average productivity North, high productivity South); Smallmouth Bass from Beamesderfer and North (1995; average productivity); Channel Catfish and Blue Catfish from the standard-weight equations of Brown et al. (1995) and Muoneke and Pope (1999)"),
                   tags$li(strong("Density-dependent recruitment (DDR):"), "Optional Beverton-Holt or Ricker stock-recruitment with configurable steepness"),
                   tags$li(strong("Recruitment patterns:"), "Independent lognormal years, autocorrelated years, strong year classes from rFAMS::genRecruits(), or an uploaded series"),
                   tags$li(strong("Voluntary release:"), ital("A share of legal fish released by choice, dying at the discard mortality rate. Anglers catch a share *U*₀ of fully vulnerable fish each year (the capture rate); the exploitation rate, the share of legal fish harvested, is *U* = *U*₀ × (1 - release) (notation of Allen et al. 2009). Species defaults: crappie, Channel Catfish, and Blue Catfish use the median share of legal fish released across nine Texas Parks and Wildlife Department creel surveys; Largemouth and Smallmouth Bass use 0.55 (Myers et al. 2008); Walleye, with no published rate, borrows the conservative crappie value (0.10) from another harvest-oriented fishery, since anglers keep Walleye as food fish (Fayram 2003; Gaeta et al. 2013)")),
                   tags$li(strong("Regulation change:"), "A new capture rate and minimum length part way through a run, with the years each output takes to settle"),
                   tags$li(strong("Built on rFAMS and FSA:"), "Natural mortality estimates (rFAMS::est_natmort(), FSA::metaM()), FAMS mortality conversions (rFAMS::seeMorts()), strong year classes (rFAMS::genRecruits()), growth fits (FSA::findGrowthStarts(), FSA::makeGrowthFun()) and Gabelhouse length categories (FSA::psdVal()) come from these packages rather than being re-implemented"),
                    tags$li(strong("Density-dependent growth (experimental):"), "Optional yearly change in L-infinity with total fish, in the hyperbolic form of Walters and Post (1993) as used by Ahrens et al. (2020); anchored so unfished density gives the preset growth, and natural mortality follows through length-based M. With it on, SPR is spawning relative to the unfished equilibrium, not strictly per recruit (Rochet 2000)."),
                   tags$li(strong("Size-based selectivity:"), "Logistic vulnerability curves for capture and harvest. Harvest edges are near knife-edge (spread 1% of the limit). Capture spread is adjustable (Allen et al. 2013 used 10%), and an optional dome lowers capture vulnerability for the largest fish. The dome is on by default for crappie (Miranda and Dorr 2000) and Walleye (Serns and Kempinger 1981); Largemouth Bass capture stays sigmoid (Kerns et al. 2015)"),
                   tags$li(strong("Regulations:"), "Harvest slot limits, protective slots, and maximum length limits"),
                   tags$li(strong("Mortality:"), ital("Natural mortality (*M*) and configurable discard mortality. Default *M*: black bass (largemouth = 0.46, smallmouth = 0.43) use fixed literature values (Beamesderfer & North 1995, Table 2 means; the same *M* is used for northern and southern largemouth bass); crappie, Walleye, and catfish use Then et al.'s (2015) modified Pauly length equation (PaulyLNoT in FSA::metaM(): *M* = 4.118 *K*^0.73 *L*∞^-0.33, *L*∞ in cm), so *M* changes with growth. *M* is always a directly editable input.")),
                   tags$li(strong("Stochastic recruitment:"), "Lognormal variability with species-specific CV"),
                   tags$li(strong("Natural mortality:"), ital("Length-inverse (Lorenzen 2022): *M* falls in proportion to 1/length, "),
                           ital("scaled so unfished stock-size and larger fish average the adult *M* entered")),
                   tags$li(strong("Fecundity:"), "Eggs per kg times weight raised to a species exponent, for the female ",
                           "half of the population, from published fecundity studies; scaled by a cumulative normal ",
                           "maturity ogive whose width comes from maturity data where available"),
                   tags$li(strong("MSY analysis:"), "Maximum Sustainable Yield calculated from equilibrium yield and recruitment curves")
                 ),
                 br(),
                 h4("Key Outputs"),
                 tags$ul(
                   tags$li(strong("YPR:"), "Yield Per Recruit (kg): harvest over the final 50 years divided by unfished recruitment (Ro) over the same years, so lost recruitment and recruitment variation show up in it"),
                   tags$li(strong("Total Yield:"), ital("Population-level harvest per year: YPR × *R*₀, since YPR is per unfished recruit")),
                   tags$li(strong("MSY:"), ital("Maximum Sustainable Yield and the capture rate that gives it (*U*₀ at MSY)")),
                   tags$li(strong("SPR:"), "Spawning Potential Ratio - stock egg production relative to the unfished equilibrium, with each year's eggs counted after that year's harvest and dead discards; values > 1 occur in favourable recruitment years"),
                   tags$li(strong("B/B0:"), "Biomass of all fish relative to the unfished equilibrium, the mean of the yearly ratios over the final 50 years"),
                   tags$li(strong("Equilibrium Recruitment:"), "Recruits at equilibrium under DDR"),
                   tags$li(strong("Population Structure:"), "Age and length distributions with simulation variability bands"),
                   tags$li(strong("PSD:"), "Proportional size distribution: the proportion of stock-size fish that are quality size (Neumann et al. 2012), with length categories from FSA's PSDlit table (Gabelhouse 1984 for every preset species)"),
                   tags$li(strong("PSD-M:"), "Proportional size distribution of memorable-size fish: the proportion of stock-size fish that are memorable size (Gabelhouse 1984 lengths from FSA's PSDlit; Neumann et al. 2012)"),
                   tags$li(strong("QPR:"), "Quality fish per 100 recruits: quality-size fish in the population, summed over the final 50 years and divided by unfished recruitment (Ro) over the same years (Gabelhouse 1984 quality length by default)."),
                   tags$li(strong("MPR:"), "Memorable fish per 100 recruits: memorable-size fish in the population, summed over the final 50 years and divided by unfished recruitment (Ro) over the same years. It is a per-recruit count like YPR, so it does not depend on how many smaller fish are present."),
                   tags$li(strong("TPR:"), "Trophy fish per 100 recruits: the same count for trophy-size fish (Gabelhouse 1984 trophy length by default).")
                 ),
                 br(),
                 h4("References"),
                 shiny::tags$p(strong("Primary citation:")),
                 shiny::tags$p("Smith, D.R., Bennett, D.L., Norman, J.D., Allen, M.S. 2025. Live-imaging sonar use in Texas crappie fisheries: Examining population-level responses due to potential increases in exploitation. Fisheries 50:151-162. ",
                   a(href = "https://doi.org/10.1093/fshmag/vuae015", "https://doi.org/10.1093/fshmag/vuae015")),
                 br(),
                 shiny::tags$p(strong("Works cited in the app:")),
                 shiny::tags$p("Ahrens, R.N.M., M.S. Allen, C. Walters, and R. Arlinghaus. 2020. Saving large fish through harvest slots outperforms the classical minimum-length limit when the aim is to achieve multiple harvest and catch-related fisheries objectives. Fish and Fisheries 21:483-510. (Form and tau range of density-dependent growth.)"),
                 shiny::tags$p("Allen, M.S., P. Brown, J. Douglas, W. Fulton, and M. Catalano. 2009. An assessment of recreational fishery harvest policies for Murray cod in southeast Australia. Fisheries Research 95:260-267. (Notation for the capture rate U₀ and the exploitation rate U.)"),
                 shiny::tags$p("Allen, M.S., R.N.M. Ahrens, M.J. Hansen, and R. Arlinghaus. 2013. Dynamic angling effort influences the value of minimum-length limits to prevent recruitment overfishing. Fisheries Management and Ecology 20:247-257. (Capture spread of 10% of the 50% capture length.)"),
                 shiny::tags$p("Allen, M.S. and L.E. Miranda. 1995. An evaluation of the value of harvest restrictions in managing crappie fisheries. North American Journal of Fisheries Management 15:766-772. (White Crappie slow and moderate growth.)"),
                 shiny::tags$p("Allen, M.S. and W.E. Pine III. 2000. Detecting fish population responses to a minimum length limit: effects of variable recruitment and duration of evaluation. North American Journal of Fisheries Management 20:672-682. (Beamesderfer and North 75th-percentile Largemouth Bass growth curve in the southern growth option.)"),
                 shiny::tags$p("Ashe, D. 2025. Lake Livingston 2024 fisheries management survey report. Texas Parks and Wildlife Department, Inland Fisheries Division. (Crappie and catfish voluntary release defaults.)"),
                 shiny::tags$p("Baird, M.S. 2024. Whitney Reservoir, 2023 fisheries management survey report. Texas Parks and Wildlife Department, Inland Fisheries Division, PWD RP T3200-1398. (Crappie and catfish voluntary release defaults.)"),
                 shiny::tags$p("Beamesderfer, R.C.P. and J.A. North. 1995. Growth, natural mortality, and predicted response to fishing for largemouth bass and smallmouth bass populations in North America. North American Journal of Fisheries Management 15:688-704. (Source of the fixed default M for largemouth and smallmouth bass, and of the Largemouth Bass state growth records.)"),
                 shiny::tags$p("Brown, M.L., F. Jaramillo, Jr., D.M. Gatlin III, and B.R. Murphy. 1995. A revised standard weight (Ws) equation for channel catfish. Journal of Freshwater Ecology 10(3). https://doi.org/10.1080/02705060.1995.9663448 (Channel Catfish weight-length.)"),
                 shiny::tags$p("Bunnell, D.B., M.A. Scantland, and R.A. Stein. 2005. Testing for evidence of maternal effects among individuals and populations of white crappie. Transactions of the American Fisheries Society 134:607-619. (Crappie fecundity and length at maturity.)"),
                 shiny::tags$p("Doll, J.C., and D.H. Ogle. 2026. rFAMS: Fisheries Analysis and Modeling Simulator. R package version 0.0.5. ",
                   a(href = "https://CRAN.R-project.org/package=rFAMS", "https://CRAN.R-project.org/package=rFAMS"),
                   " (Natural mortality estimates, FAMS mortality conversions, strong year classes, and the yield-per-recruit benchmark.)"),
                 shiny::tags$p("Dotson, J.R., M.S. Allen, W.E. Johnson, and J. Benton. 2009. Impacts of commercial gill-net bycatch and recreational fishing on a Florida black crappie population. North American Journal of Fisheries Management 29:1454-1465. (30% SPR reference point.)"),
                 shiny::tags$p("Driscoll, M.T., and D.E. Ashe. 2023. 2022 fisheries management survey report: Sam Rayburn Reservoir. Texas Parks and Wildlife Department, Inland Fisheries Division, Performance Report PWD RP T3200-1371. (Crappie and catfish voluntary release defaults.)"),
                 shiny::tags$p("Fayram, A.H. 2003. A comparison of regulatory and voluntary release of muskellunge and walleyes in northern Wisconsin. North American Journal of Fisheries Management 23:619-624. (Walleye voluntary release default: anglers keep Walleye as food fish.)"),
                 shiny::tags$p("Froese, R. and D. Pauly. Editors. 2024. FishBase. World Wide Web electronic publication. ",
                   a(href = "https://www.fishbase.org", "www.fishbase.org")),
                 shiny::tags$p("Gabelhouse, D.W., Jr. 1984. A length-categorization system to assess fish stocks. North American Journal of Fisheries Management 4:273-285. (Stock, quality, preferred, memorable, and trophy lengths for every species preset.)"),
                 shiny::tags$p("Gaeta, J.W., B. Beardmore, A.W. Latzka, B. Provencher, and S.R. Carpenter. 2013. Catch-and-release rates of sport fishes in northern Wisconsin from an angler diary survey. North American Journal of Fisheries Management 33:606-614. (Walleye voluntary release default: Walleye were among the species released least.)"),
                 shiny::tags$p("Harford, W.J., S.R. Sagarese, and M. Karnauskas. 2019. Coping with information gaps in stock productivity for rebuilding and achieving maximum sustainable yield for grouper-snapper fisheries. Fish and Fisheries 20:303-321. (40% SPR target.)"),
                 shiny::tags$p("Helser, T.E. and H.-L. Lai. 2004. A Bayesian hierarchical meta-analysis of fish growth: with an example for North American largemouth bass, Micropterus salmoides. Ecological Modelling 178:399-416. (Negative correlation of L-infinity and K among populations, used for the growth presets and growth uncertainty; slower growth of northern Largemouth Bass.)"),
                 shiny::tags$p("Hilling, C.D., A.J. Bunch, R.S. Greenlee, D.J. Orth, and Y. Jiao. 2018. Natural mortality and size structure of introduced blue catfish in Virginia tidal rivers. Journal of the Southeastern Association of Fish and Wildlife Agencies 5:30-38. (Blue Catfish maximum age, 25.)"),
                 shiny::tags$p("Huber, C., and J. Clayton. 2023. Meredith Reservoir 2022 fisheries management survey report. Texas Parks and Wildlife Department, Inland Fisheries Division, PWD RP T3200-1335. (Crappie and Channel Catfish voluntary release defaults.)"),
                 shiny::tags$p("Kerns, J.A., M.S. Allen, J.R. Dotson, and J.E. Hightower. 2015. Estimating regional fishing mortality for freshwater systems: a Florida Largemouth Bass example. North American Journal of Fisheries Management 35:681-689. (Source for sigmoid Largemouth Bass capture: rates did not differ between 350 to 500 mm and longer fish.)"),
                 shiny::tags$p("Lorenzen, K. 2022. Size- and age-dependent natural mortality in fish populations: biology, models, implications, and a generalized length-inverse mortality paradigm. Fisheries Research 255:106454. (Length-inverse natural mortality.)"),
                 shiny::tags$p("Lorenzen, K. and K. Enberg. 2002. Density-dependent growth as a key mechanism in the regulation of fish populations: evidence from among-population comparisons. Proceedings of the Royal Society of London B 269:49-54. (Source of the 1.11 tau that Ahrens et al. 2020 used for density-dependent growth.)"),
                 shiny::tags$p("Mauk, R., and W. Dutter. 2023. Possum Kingdom Reservoir, 2022 fisheries management survey report. Texas Parks and Wildlife Department, Inland Fisheries Division, PWD RP T3200-1362. (Crappie and catfish voluntary release defaults.)"),
                 shiny::tags$p("McDonald, D., and S. Dorsey. 2024. Choke Canyon Reservoir, 2023 fisheries management survey report. Texas Parks and Wildlife Department, Inland Fisheries Division, PWD RP T3200-1269. (Crappie and catfish voluntary release defaults.)"),
                 shiny::tags$p("Muoneke, M.I. 1992. Hooking mortality of white crappie, Pomoxis annularis Rafinesque, and spotted bass, Micropterus punctulatus (Rafinesque), in Texas reservoirs. Aquaculture and Fisheries Management 23:87-93. (Crappie discard mortality, 0.09.)"),
                 shiny::tags$p("Muoneke, M.I., and K.L. Pope. 1999. Development and evaluation of a standard weight (Ws) equation for blue catfish. North American Journal of Fisheries Management 19:878-879. (Blue Catfish weight-length.)"),
                 shiny::tags$p("Myers, R.A., K.G. Bowen, and N.J. Barrowman. 1999. Maximum reproductive rate of fish at low population sizes. Canadian Journal of Fisheries and Aquatic Sciences 56:2404-2419. (Median steepness by species.)"),
                 shiny::tags$p("Myers, R., J. Taylor, M. Allen, and T.F. Bonvechio. 2008. Temporal trends in voluntary release of largemouth bass. North American Journal of Fisheries Management 28:428-433. (Black bass voluntary release default, 0.55.)"),
                 shiny::tags$p("Miranda, L.E., and B.S. Dorr. 2000. Size selectivity of crappie angling. North American Journal of Fisheries Management 20:706-710. (Source of the default crappie dome.)"),
                 shiny::tags$p("Neumann, R.M., C.S. Guy, and D.W. Willis. 2012. Length, weight, and associated indices. Pages 637-676 in A.V. Zale, D.L. Parrish, and T.M. Sutton, editors. Fisheries techniques, 3rd edition. American Fisheries Society, Bethesda, Maryland. (PSD terminology.)"),
                 shiny::tags$p("Norman, J., and D. Smith. 2023. Lake Tawakoni 2022 fisheries management survey report. Texas Parks and Wildlife Department, Inland Fisheries Division, PWD RP T3200-1381. (Crappie and catfish voluntary release defaults.)"),
                 shiny::tags$p("Norman, J., D. Smith, and Q. Dean. 2022. Lake Fork 2021 fisheries management survey report. Texas Parks and Wildlife Department, Inland Fisheries Division, Performance Report PWD RP T3200-1293. (Crappie and Channel Catfish voluntary release defaults.)"),
                 shiny::tags$p("Ogle, D.H., J.C. Doll, A.P. Wheeler, and A. Dinno. 2026. FSA: Simple Fisheries Stock Assessment Methods. R package version 0.10.2. ",
                   a(href = "https://CRAN.R-project.org/package=FSA", "https://CRAN.R-project.org/package=FSA"),
                   " (Growth fits, natural mortality methods including the default M for crappie, Walleye, and catfish, and the PSDlit length categories used for every species.)"),
                 shiny::tags$p("Payer, R.D., R.B. Pierce, and D.L. Pereira. 1989. Hooking mortality of walleyes caught on live and artificial baits. North American Journal of Fisheries Management 9:188-192. (Walleye discard mortality.)"),
                 shiny::tags$p("Porak, W., W.S. Coleman, and S. Crawford. 1986. Age, growth, and mortality of Florida largemouth bass utilizing otoliths. Proceedings of the Annual Conference Southeastern Association of Fish and Wildlife Agencies 40:206-215. (Six Florida Largemouth Bass growth records in the southern growth option.)"),
                 shiny::tags$p("Prince, J. and A. Hordyk. 2019. What to do when you have almost nothing: a simple quantitative prescription for managing extremely data-poor fisheries. Fish and Fisheries 20:224-238. (40% SPR target.)"),
                 shiny::tags$p("Quist, M.C., C.S. Guy, R.D. Schultz, and J.L. Stephen. 2003. Latitudinal comparisons of walleye growth in North America and factors influencing growth of walleyes in Kansas reservoirs. North American Journal of Fisheries Management 23:677-692. (Walleye growth records.)"),
                 shiny::tags$p("Reeves, K.A., and R.E. Bruesewitz. 2007. Factors influencing the hooking mortality of walleyes caught by recreational anglers on Mille Lacs, Minnesota. North American Journal of Fisheries Management 27:443-452. (Walleye discard mortality.)"),
                 shiny::tags$p("Ricker, W.E. 1975. Computation and interpretation of biological statistics of fish populations. Bulletin of the Fisheries Research Board of Canada 191. (Type-1 and type-2 fisheries, as defined in rFAMS::seeMorts().)"),
                 shiny::tags$p("Rochet, M.-J. 2000. Does the concept of spawning per recruit make sense? ICES Journal of Marine Science 57:1160-1174. (With density-dependent growth on, SPR is spawning relative to the unfished equilibrium, not strictly per recruit.)"),
                 shiny::tags$p("Serns, S.L. and J.J. Kempinger. 1981. Relationship of angler exploitation to the size, age, and sex of walleyes in Escanaba Lake, Wisconsin. Transactions of the American Fisheries Society 110:216-220. (Source of the default Walleye dome.)"),
                 shiny::tags$p("Sylvia, A., S.J. Dinsmore, and M.J. Weber. 2021. Tournament and non-tournament anglers have little effect on a largemouth bass population compared to natural mortality. Canadian Journal of Fisheries and Aquatic Sciences 78:1597-1610. (Black bass discard mortality, 0.05: the low end of 5-10% from Muoneke and Childress 1994.)"),
                 shiny::tags$p("Then, A.Y., J.M. Hoenig, N.G. Hall, and D.A. Hewitt. 2015. Evaluating the predictive performance of empirical estimators of natural mortality rate using information on over 200 fish species. ICES Journal of Marine Science 72:82-92. (Modified Pauly length equation for the default M of crappie, Walleye, and catfish.)"),
                 shiny::tags$p("Tibbs, J., and M.S. Baird. 2023. Belton Reservoir, 2022 fisheries management survey report. Texas Parks and Wildlife Department, Inland Fisheries Division, PWD RP T3200-1247. (Crappie and catfish voluntary release defaults.)"),
                 shiny::tags$p("Walters, C.J. and J.R. Post. 1993. Density-dependent growth and competitive asymmetries in size-structured fish populations: a theoretical model and recommendations for field experiments. Transactions of the American Fisheries Society 122:34-45. (Hyperbolic density-dependent growth in which only L-infinity changes with density.)"),
        )
      )
    )
  )
)

# Server Logic
server <- function(input, output, session) {
  
  # Reactive values to store simulation results
  sim_results <- reactiveVal(NULL)
  time_series_data <- reactiveVal(NULL)
  pop_structure_data <- reactiveVal(NULL)
  saved_scenarios <- reactiveVal(data.frame())
  detailed_results <- reactiveVal(data.frame())
  yield_curve_data    <- reactiveVal(NULL)
  uncertainty_results <- reactiveVal(NULL)
  uncertainty_ts_data <- reactiveVal(NULL)
  run_info            <- reactiveVal(NULL)   # burn-in and regulation change of the last run
  run_inputs          <- reactiveVal(NULL)   # sidebar settings when the last simulation ran
  profile_data        <- reactiveVal(NULL)   # Per Recruit tab
  grid_data           <- reactiveVal(NULL)   # Length Limits tab

  # Table headers with the parameter symbols in italics
  # (exact matches, since a regular expression with U₀ or L∞ fails in an R
  # session without UTF-8)
  ital_cols <- function(x) {
    sym <- x %in% c("U", "K", "M", "cm", "cf", "F", "Z", "A", "u", "v")
    x[sym] <- paste0("*", x[sym], "*")
    x[x == "U₀ (%)"] <- "*U*₀ (%)"
    x[x == "U (%)"] <- "*U* (%)"
    x[x == "L∞"] <- "*L*∞"
    x[x == "At the current U"] <- "At the current *U*"
    # One header per name (HTML() would paste them into one)
    gsub("\\*([^*]+)\\*", "<i>\\1</i>", htmltools::htmlEscape(x))
  }

  # Bins, growth matrices and vulnerability curves from the sidebar. The
  # minimum length can be changed (regulation change, length-limit grid),
  # and the slot and maximum length switched off.
  current_parts <- function(Harvlim = input$harvlim, slot = isTRUE(input$enable_slot),
                            max_limit = isTRUE(input$enable_max_limit), base = NULL) {
    # base: parts already made with the same sidebar settings, whose bins, growth
    # matrices and mortality calibration are reused (they do not depend on limits)
    gp   <- get_growth_params()
    bins <- if (is.null(base)) make_length_bins(gp$Linf) else base$bins
    sp_preset <- get_species_preset(input$species)
    gm <- if (!is.null(base)) base$gm else
      make_growth_matrix(Linf = gp$Linf, vbk = gp$vbk, t0 = gp$t0,
                             bin_midpoints = bins$bin_midpoints, length_bins = bins$length_bins,
                             growth_cv = input$growth_cv, Amax = input$amax)
    vc <- make_vulnerability_curves(
      bin_midpoints = bins$bin_midpoints, Capsize = input$capsize, Harvlim = Harvlim,
      mat_size = input$mat_size, memorable_size = input$memorable_size,
      stock_size = input$stock_size, trophy_size = input$trophy_size,
      quality_size = input$quality_size, wl_a = input$wl_a, wl_b = input$wl_b,
      nat_mort = input$nat_mort,
      fec_exp = if (!is.null(sp_preset)) sp_preset$fec_exp else 1.18,
      mat_sd = input$mat_sd,
      eggs_per_kg = if (!is.null(sp_preset$eggs_per_kg)) sp_preset$eggs_per_kg else 1,
      female_frac = if (!is.null(sp_preset$female_frac)) sp_preset$female_frac else 1,
      mort_method = "lorenzen", Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist,
      mort_ref_length = base$vc$mort_ref_length,
      enable_slot = slot, slot_type = input$slot_type, slot_upper = input$slot_upper,
      enable_max_limit = max_limit, max_harvest_size = input$max_harvest_size,
      cap_spread = input$cap_spread / 100,
      dome_start = if (isTRUE(input$enable_dome)) input$dome_start else NULL,
      dome_half  = if (isTRUE(input$enable_dome)) input$dome_half else NULL)
    list(bins = bins, gm = gm, vc = vc)
  }

  # Years to Simulate: the unfished burn-in (maximum age + 20) plus at least
  # one fished year; otherwise the presets' maximum age + 120
  sim_years <- function() {
    y <- input$ymax; burn <- input$amax + 20
    if (isTRUE(is.finite(y) && y > burn)) return(as.integer(y))
    showNotification(sprintf("Years to Simulate must be more than the burn-in of maximum age + 20 (%d years); using %d.",
                             as.integer(burn), as.integer(burn + 100)), type = "warning")
    as.integer(burn + 100)
  }

  # Arguments for one deterministic run (constant recruitment) with the
  # sidebar settings
  det_args <- function(p, U = input$exploitation) {
    vc <- p$vc; gm <- p$gm
    list(bin_midpoints = p$bins$bin_midpoints, length_bins = p$bins$length_bins,
         Growth_matrix = gm$Growth_matrix, recruit_dist = gm$recruit_dist,
         Vulcap_bins = vc$Vulcap_bins, Vulharv_bins = vc$Vulharv_bins,
         trophyvul_bins = vc$trophyvul_bins, stockvul_bins = vc$stockvul_bins,
         trophy_bins = vc$trophy_bins, quality_bins = vc$quality_bins,
         Fec_bins = vc$Fec_bins, Wt_bins = vc$Wt_bins, S_bins = vc$S_bins,
         Amax = input$amax, Ymax = sim_years(), Ro = input$R0, rec_cv = 0, U = U,
         DisMort = input$dismort, nsim = 1,
         enable_ddr = isTRUE(input$enable_ddr), steepness = input$steepness,
         enable_depensation = isTRUE(input$enable_depensation),
         enable_ddg = isTRUE(input$enable_ddg), ddg_tau = input$ddg_tau,
         mean_length_at_age = gm$mean_length_at_age, vbk = input$vbk,
         release_legal = input$release_legal / 100, release_length = release_len(),
         sr_model = input$sr_model, collect_full_output = FALSE)
  }

  # Voluntary release applies to fish at or above this length (NULL: every legal fish)
  release_len <- function() switch(if (is.null(input$release_who)) "all" else input$release_who,
                                   memorable = input$memorable_size,
                                   trophy    = input$trophy_size, NULL)

  # Exploitation rate U from the capture rate U₀ and voluntary release
  # (notation of Allen et al. 2009): U = U₀ x (1 - release), the share of
  # legal fish harvested each year. When only big fish are released, smaller
  # legal fish keep U = U₀, so the rate over all legal fish depends on their
  # sizes and the Results Summary reports it after a run.
  # inp: the sidebar, or the settings saved with a run (run_inputs()).
  u_text <- function(u0, what = "Exploitation rate", times = "×", inp = input) {
    if (is.null(u0)) return("")
    r   <- if (is.null(inp$release_legal)) 0 else inp$release_legal / 100
    who <- if (is.null(inp$release_who)) "all" else inp$release_who
    u   <- u0 * (1 - r)
    if (r <= 0) return(sprintf("%s *U* = *U*₀ = %.2f (no voluntary release)", what, u0))
    if (identical(who, "all"))
      return(sprintf("%s *U* = *U*₀ %s (1 - release) = %.2f %s (1 - %.2f) = %.2f: %.0f%% of fully vulnerable legal fish harvested each year",
                     what, times, u0, times, r, u, 100 * u))
    L <- if (identical(who, "memorable")) inp$memorable_size else inp$trophy_size
    sprintf("%s *U* = %.2f for legal fish under %.0f mm and *U*₀ %s (1 - release) = %.2f for fish %.0f mm and longer; the rate over all legal fish depends on their sizes (Results Summary)",
            what, u0, L, times, u, L)
  }
  # Settings for run_model_checks(): the run's exploitation rate U (not U₀),
  # and whether recruitment varied (a recruitment pattern; rec_cv covers
  # noise), which can lift SPR above 1 by chance
  check_params <- function(results, inp)
    list(U = if ("Ueff" %in% names(results)) mean(results$Ueff, na.rm = TRUE) else NA_real_,
         rec_cv = inp$rec_cv,
         variable_recruitment = !is.null(inp$rec_pattern_type) &&
           !(inp$rec_pattern_type %in% c("none", "ar1")),
         enable_ddr = isTRUE(inp$enable_ddr), enable_ddg = isTRUE(inp$enable_ddg))
  output$u_display  <- renderUI(helpText(tags$small(tags$strong(ital(u_text(input$exploitation))))))
  output$u2_display <- renderUI(helpText(tags$small(tags$strong(ital(u_text(input$exploitation2, "New exploitation rate"))))))

  # Recruitment pattern from the sidebar, for n_fished fished years
  uploaded_pattern <- reactive({
    f <- input$rec_file
    if (is.null(f)) return(NULL)
    d <- tryCatch(utils::read.csv(f$datapath, header = FALSE), error = function(e) NULL)
    if (is.null(d) || !ncol(d)) return(NULL)
    x <- suppressWarnings(as.numeric(d[[1]]))   # a header row becomes NA and is dropped
    x <- x[is.finite(x)]
    if (!length(x) || any(x < 0) || !(mean(x) > 0)) return(NULL)
    x / mean(x)
  })
  rec_options <- function(n_fished) {
    type <- input$rec_pattern_type
    if (is.null(type) || type == "none") return(list())
    if (type == "ar1") return(list(rec_rho = input$rec_rho))
    pat <- tryCatch(switch(type,
      nth     = make_rec_pattern(n_fished, "StrYC_Nth", nR = 100, nStr = input$str_every,
                                 sizeStr = input$str_size),
      randint = make_rec_pattern(n_fished, "StrYC_randInt", nR = 100, avgFreq = input$str_freq,
                                 sizeStr = input$str_size2),
      upload  = uploaded_pattern()), error = function(e) {
        showNotification(paste("Recruitment pattern not used:", conditionMessage(e)), type = "error")
        NULL
      })
    if (is.null(pat)) {
      if (type == "upload")
        showNotification("No usable recruitment series uploaded; using independent years.", type = "warning")
      return(list())
    }
    list(rec_pattern = pat)
  }

  # Regulation change from the sidebar: new U and minimum length
  change_options <- function() {
    if (!isTRUE(input$enable_change)) return(list())
    p2 <- current_parts(Harvlim = input$harvlim2)
    list(change_year = as.integer(input$change_year),
         regulation2 = list(U = input$exploitation2, Vulharv_bins = p2$vc$Vulharv_bins))
  }

  # Gabelhouse length categories from FSA's PSDlit
  updateSelectizeInput(session, "psd_species", choices = c("", psd_species()), server = TRUE)
  observeEvent(input$psd_species, {
    req(nzchar(input$psd_species))
    v <- tryCatch(psd_lengths(input$psd_species), error = function(e) e)
    if (inherits(v, "error")) {
      showNotification(conditionMessage(v), type = "error")
      return()
    }
    for (nm in c("stock_size", "quality_size", "preferred_size", "memorable_size", "trophy_size"))
      updateNumericInput(session, nm, value = v[[nm]])
    showNotification(paste("Length categories for", input$psd_species, "from FSA::psdVal()"),
                     type = "message")
  })

  # Natural mortality estimates from rFAMS and FSA
  m_estimates <- reactive({
    natural_mortality_estimates(Linf = input$linf, K = input$vbk, t0 = input$t0,
                                tmax = input$amax, wl_b = input$wl_b)
  })
  observeEvent(input$show_m_estimates, {
    e <- tryCatch(m_estimates(), error = function(err) err)
    if (inherits(e, "error")) {
      showNotification(paste("rFAMS could not estimate M:", conditionMessage(e)), type = "error")
      return()
    }
    avg <- e$M[e$method == "AVERAGE"]
    showModal(modalDialog(
      title = "Natural mortality estimates (rFAMS::est_natmort(), FSA::metaM())",
      p(sprintf("From L-infinity %.0f mm, K %.3f, t0 %.2f, maximum age %d and weight-length exponent %.2f. The M in the sidebar is %.3f.",
                input$linf, input$vbk, input$t0, as.integer(input$amax), input$wl_b, input$nat_mort)),
      p(tags$small("These methods estimate one adult M. regSim scales M with length (Lorenzen 2022) so that unfished stock-size and larger fish average the M in the sidebar.")),
      renderTable(e[c("method", "M", "cm", "givens")], digits = 3, striped = TRUE,
                  sanitize.colnames.function = ital_cols),
      footer = tagList(actionButton("use_m_avg", sprintf("Use the average (%.3f)", avg)),
                       modalButton("Close")),
      size = "l", easyClose = TRUE))
  })
  observeEvent(input$use_m_avg, {
    e <- m_estimates()
    updateNumericInput(session, "nat_mort", value = round(e$M[e$method == "AVERAGE"], 3))
    removeModal()
  })

  # Growth and weight-length fits to the user's fish
  growth_fit <- reactive({
    f <- input$growth_file
    req(f)
    d <- tryCatch(utils::read.csv(f$datapath, check.names = FALSE), error = function(e) NULL)
    validate(need(!is.null(d) && nrow(d) > 0, "Could not read that file as CSV."))
    nm <- tolower(trimws(names(d)))
    col <- function(opts) {
      i <- match(opts, nm); i <- i[!is.na(i)]
      if (length(i)) d[[i[1]]] else NULL
    }
    age <- col(c("age", "ages"))
    len <- col(c("length", "tl", "len", "total_length", "length_mm"))
    wt  <- col(c("weight", "w", "wt", "weight_g"))
    validate(need(!is.null(age) && !is.null(len), "The file needs columns named age and length (mm)."))
    list(g = tryCatch(fit_growth(age, len), error = function(e) e),
         w = if (!is.null(wt)) tryCatch(fit_weight_length(len, wt), error = function(e) e))
  })
  # Example growth file: Lake Erie Walleye from FSAdata (location 3, 2010, as in
  # the rFAMS growth article), built when FSAdata is installed; the data are
  # not stored in regSim
  output$erie_example_ui <- renderUI({
    if (!requireNamespace("FSAdata", quietly = TRUE)) return(NULL)
    tags$small(downloadLink("erie_example", "Example file: Lake Erie Walleye (FSAdata, educational use only)"))
  })
  output$erie_example <- downloadHandler(
    filename = "walleye_lake_erie_2010.csv",
    content = function(file) {
      e <- new.env()
      utils::data("WalleyeErie2", package = "FSAdata", envir = e)
      d <- e$WalleyeErie2[e$WalleyeErie2$loc == 3 & e$WalleyeErie2$year == 2010, ]
      utils::write.csv(data.frame(age = d$age, length = d$tl, weight = d$w), file, row.names = FALSE)
    })

  output$growth_fit_ui <- renderUI({
    req(input$growth_file)
    r <- growth_fit()
    msg <- list(
      if (inherits(r$g, "error")) p(strong("Growth fit failed: "), conditionMessage(r$g)) else
        p(sprintf("Von Bertalanffy fit to %d fish: L-infinity %.0f mm, K %.3f, t0 %.2f, growth CV %.2f.",
                  r$g$n, r$g$Linf, r$g$K, r$g$t0, r$g$growth_cv)),
      if (!is.null(r$w)) {
        if (inherits(r$w, "error")) p(strong("Weight-length fit failed: "), conditionMessage(r$w)) else
          p(sprintf("Weight-length fit to %d fish: a = %.4g, b = %.3f (r2 %.3f).",
                    r$w$n, r$w$wl_a, r$w$wl_b, r$w$r2))
      })
    tagList(msg, actionButton("use_growth_fit", "Use these values", class = "btn-sm"), br(), br())
  })
  observeEvent(input$use_growth_fit, {
    r <- growth_fit()
    if (!inherits(r$g, "error")) {
      updateSelectInput(session, "growth_preset", selected = "custom")
      updateNumericInput(session, "linf", value = round(r$g$Linf, 1))
      updateNumericInput(session, "vbk", value = round(r$g$K, 3))
      updateNumericInput(session, "t0", value = round(r$g$t0, 3))
      updateNumericInput(session, "growth_cv", value = round(r$g$growth_cv, 2))
    }
    if (!is.null(r$w) && !inherits(r$w, "error")) {
      updateNumericInput(session, "wl_a", value = signif(r$w$wl_a, 4))
      updateNumericInput(session, "wl_b", value = round(r$w$wl_b, 3))
    }
    showNotification("Fitted values entered in the sidebar", type = "message")
  })

  # Species parameter presets
  observeEvent(input$species, {
    preset <- get_species_preset(input$species)
    if (is.null(preset)) {
      updateSelectInput(session, "growth_preset", selected = "custom")
      return()
    }
    ui_fields <- setdiff(names(preset), c("label", "fec_exp", "dome_on",
                                              "eggs_per_kg", "female_frac", "release_legal",
                                              "exploitation"))
    for (field in ui_fields) {
      updateNumericInput(session, field, value = preset[[field]])
    }
    updateSliderInput(session, "release_legal", value = 100 * preset$release_legal)
    updateSliderInput(session, "exploitation", value = preset$exploitation)
    updateCheckboxInput(session, "enable_dome", value = isTRUE(preset$dome_on))
    # A species' growth values are its moderate growth preset
    updateSelectInput(session, "growth_preset", selected = "moderate")
    showNotification(preset$label, type = "message")
  })
  
  # Dynamic UI for deleting individual scenarios
  output$scenario_delete_ui <- renderUI({
    scenarios <- saved_scenarios()
    if(nrow(scenarios) == 0) return(NULL)
    
    selectInput("scenario_to_delete", "Delete Scenario:",
                choices = c("Select scenario..." = "", scenarios$Scenario),
                selectize = TRUE)
  })

  # Delete individual scenario
  observeEvent(input$scenario_to_delete, {
    req(input$scenario_to_delete != "")
    scenario_name <- input$scenario_to_delete
    scenarios <- saved_scenarios()
    scenarios <- scenarios[scenarios$Scenario != scenario_name, ]
    saved_scenarios(scenarios)
    details <- detailed_results()
    details <- details[details$Scenario != scenario_name, ]
    detailed_results(details)
    showNotification(paste("Deleted:", scenario_name), type = "warning")
    updateSelectInput(session, "scenario_to_delete", selected = "")
  })

  # Observer to update growth parameters when preset is selected
  observeEvent(input$growth_preset, {
    req(input$species, input$growth_preset)
    gp <- get_growth_preset(input$species, input$growth_preset)
    if (is.null(gp)) return()
    for (field in names(gp)) {
      updateNumericInput(session, field, value = gp[[field]])
    }
  })
  
  # Get growth parameters from inputs
  get_growth_params <- reactive({
    list(Linf = input$linf, vbk = input$vbk, t0 = input$t0)
  })
  
  # Run simulation when button is clicked
  observeEvent(input$run_sim, {
    # The settings this run uses, for the summary, plots and saved scenarios
    inp_run <- reactiveValuesToList(input)
    Ymax_run <- sim_years()
    if (isTRUE(input$enable_change) && isTRUE(input$change_year > Ymax_run - input$amax - 20)) {
      showNotification(sprintf("The regulation change starts after the last fished year (%d); start it earlier or simulate more years.",
                               as.integer(Ymax_run - input$amax - 20)), type = "error")
      return()
    }
    withProgress(message = 'Running simulation...', value = 0, {
      growth_params <- get_growth_params()
      Amax <- input$amax
      Ymax <- Ymax_run

      bins          <- make_length_bins(growth_params$Linf)
      length_bins   <- bins$length_bins
      bin_midpoints <- bins$bin_midpoints

      sp_preset <- get_species_preset(input$species)
      fec_exp   <- if (!is.null(sp_preset)) sp_preset$fec_exp else 1.18
      # Data-based ogive width and egg units from the species preset; custom
      # species keep the relative-units defaults.
      fec_args  <- list(
        eggs_per_kg = if (!is.null(sp_preset$eggs_per_kg)) sp_preset$eggs_per_kg else 1,
        female_frac = if (!is.null(sp_preset$female_frac)) sp_preset$female_frac else 1
      )

      gm <- make_growth_matrix(
        Linf = growth_params$Linf, vbk = growth_params$vbk, t0 = growth_params$t0,
        bin_midpoints = bin_midpoints, length_bins = length_bins,
        growth_cv = input$growth_cv, Amax = Amax
      )

      vc <- make_vulnerability_curves(
        bin_midpoints    = bin_midpoints,
        Capsize          = input$capsize,  Harvlim = input$harvlim,
        mat_size         = input$mat_size, memorable_size = input$memorable_size, stock_size = input$stock_size,
        trophy_size      = input$trophy_size,
        quality_size     = input$quality_size,
        wl_a             = input$wl_a,     wl_b    = input$wl_b,
        nat_mort         = input$nat_mort, fec_exp = fec_exp,
        mat_sd           = input$mat_sd, eggs_per_kg = fec_args$eggs_per_kg,
        female_frac      = fec_args$female_frac,
        # Length-inverse natural mortality (Lorenzen 2022), calibrated so
        # unfished stock-size fish average the adult M entered above
        mort_method      = "lorenzen",
        Growth_matrix    = gm$Growth_matrix, recruit_dist = gm$recruit_dist,
        # Preferred length (PSD-P, PPR) and L-infinity and K (length-based
        # indicators of the harvest)
        preferred_size   = input$preferred_size,
        linf             = growth_params$Linf, vbk = growth_params$vbk,
        enable_slot      = isTRUE(input$enable_slot),
        slot_type        = input$slot_type,
        slot_upper       = input$slot_upper,
        enable_max_limit = isTRUE(input$enable_max_limit),
        max_harvest_size = input$max_harvest_size,
        cap_spread       = input$cap_spread / 100,
        dome_start       = if (isTRUE(input$enable_dome)) input$dome_start else NULL,
        dome_half        = if (isTRUE(input$enable_dome)) input$dome_half else NULL
      )

      main_args <- list(
        bin_midpoints  = bin_midpoints,    length_bins   = length_bins,
        Growth_matrix  = gm$Growth_matrix, recruit_dist  = gm$recruit_dist,
        Vulcap_bins    = vc$Vulcap_bins,   Vulharv_bins  = vc$Vulharv_bins,
        trophyvul_bins = vc$trophyvul_bins, stockvul_bins = vc$stockvul_bins, Fec_bins     = vc$Fec_bins,
        trophy_bins    = vc$trophy_bins,   quality_bins  = vc$quality_bins,
        Wt_bins        = vc$Wt_bins,       S_bins        = vc$S_bins,
        Amax = Amax, Ymax = Ymax,
        Ro = input$R0, rec_cv = input$rec_cv,
        U = input$exploitation, DisMort = input$dismort,
        enable_ddr         = isTRUE(input$enable_ddr),
        steepness          = input$steepness,
        enable_depensation = isTRUE(input$enable_depensation),
        enable_ddg         = isTRUE(input$enable_ddg),
        ddg_tau            = input$ddg_tau,
        mean_length_at_age = gm$mean_length_at_age,
        vbk                = input$vbk,
        preferred_bins     = vc$preferred_bins,
        length_ref         = vc$length_ref
      )
      # Voluntary release, stock-recruitment curve, recruitment pattern and
      # regulation change
      sim_opts <- c(list(release_legal = input$release_legal / 100, release_length = release_len(),
                         sr_model = input$sr_model),
                    rec_options(Ymax - min(Ymax, Amax + 20)), change_options())
      sim_out <- do.call(run_population_simulation, c(main_args, list(
        nsim = input$nsim, collect_full_output = TRUE,
        progress_fn = function(k, n) incProgress(1/n, detail = paste("Simulation", k, "of", n))),
        sim_opts))

      # Years to the new level after a regulation change, from the same run
      # without recruitment variation (the mean of stochastic runs wobbles)
      info <- list(burnin = sim_out$burnin_years)
      if (!is.null(sim_opts$change_year)) {
        det <- do.call(run_population_simulation, c(
          modifyList(main_args, list(rec_cv = 0)), list(nsim = 1, collect_full_output = TRUE),
          sim_opts[c("release_legal", "release_length", "sr_model", "change_year", "regulation2")]))
        from <- sim_out$burnin_years + sim_opts$change_year
        info$change_year <- sim_opts$change_year
        info$change_at   <- from
        info$trans <- vapply(c(YPR = "all_YPR", SPR = "all_SPR", MPR = "all_MPR", BB0 = "all_BB0"),
                             function(nm) as.numeric(transition_years(det[[nm]][, 1], from = from)),
                             numeric(1))
      }
      # Years open to harvest before memorable and trophy length under this
      # regulation and growth (natural mortality only), for saved scenarios
      info$expo <- tryCatch(harvest_exposure(det_args(current_parts()),
                                             c(input$memorable_size, input$trophy_size))$years,
                            error = function(e) c(NA_real_, NA_real_))
      run_inputs(inp_run)
      run_info(info)

      burnin_years <- sim_out$burnin_years
      time_series_data(summarize_timeseries(sim_out, Ymax))

      length_data <- summarize_length_data(sim_out, bin_midpoints, vc)
      age_data    <- summarize_age_data(sim_out, Amax)
      pop_structure_data(list(length_data = length_data, age_data = age_data))
      sim_results(sim_out$sim_df)

      mort_cv       <- get_uncertainty_cv(input$mort_uncertainty)
      growth_cv_unc <- get_uncertainty_cv(input$growth_uncertainty)

      if (mort_cv > 0 || growth_cv_unc > 0) {
        incProgress(0, message = "Running parameter uncertainty...", detail = "Starting...")
        n            <- input$nsim
        mort_samps   <- sample_mortality_parameters(
          input$nat_mort, input$exploitation, input$dismort, mort_cv, n
        )
        growth_samps <- sample_growth_parameters(input$linf, input$vbk, growth_cv_unc, n)

        unc_list <- vector("list", n)
        # Per-year trajectories retained so the timeseries band reflects the
        # full path of each parameter draw, not just its equilibrium average.
        ypr_list <- vector("list", n); spr_list  <- vector("list", n)
        psdm_list <- vector("list", n); egg_list <- vector("list", n)
        mpr_list  <- vector("list", n); tpr_list <- vector("list", n)
        psd_list  <- vector("list", n); qpr_list <- vector("list", n)
        for (k in seq_len(n)) {
          if (k %% max(1L, n %/% 20L) == 0)
            incProgress(0, detail = paste("Uncertainty sample", k, "of", n))

          if (growth_cv_unc > 0) {
            bins_k <- make_length_bins(growth_samps$Linf[k])
            bm_k   <- bins_k$bin_midpoints
            lb_k   <- bins_k$length_bins
            gm_k   <- make_growth_matrix(
              Linf = growth_samps$Linf[k], vbk = growth_samps$vbk[k], t0 = input$t0,
              bin_midpoints = bm_k, length_bins = lb_k, growth_cv = input$growth_cv, Amax = Amax
            )
            vc_args_k <- list(
              bin_midpoints    = bm_k,
              Capsize          = input$capsize,    Harvlim        = input$harvlim,
              mat_size         = input$mat_size,   memorable_size = input$memorable_size, stock_size = input$stock_size,
              trophy_size      = input$trophy_size,
              quality_size     = input$quality_size,
              wl_a             = input$wl_a,       wl_b           = input$wl_b,
              nat_mort         = input$nat_mort,   fec_exp        = fec_exp,
              mat_sd           = input$mat_sd, eggs_per_kg = fec_args$eggs_per_kg,
              female_frac      = fec_args$female_frac,
              mort_method      = "lorenzen", mort_ref_length = vc$mort_ref_length,
              enable_slot      = isTRUE(input$enable_slot),
              slot_type        = input$slot_type,
              slot_upper       = input$slot_upper,
              enable_max_limit = isTRUE(input$enable_max_limit),
              max_harvest_size = input$max_harvest_size,
              cap_spread       = input$cap_spread / 100,
              dome_start       = if (isTRUE(input$enable_dome)) input$dome_start else NULL,
              dome_half        = if (isTRUE(input$enable_dome)) input$dome_half else NULL
            )
            vc_k <- do.call(make_vulnerability_curves, vc_args_k)
          } else {
            bm_k <- bin_midpoints; lb_k <- length_bins; gm_k <- gm; vc_k <- vc
          }
          # The regulation change with this draw's growth and capture rate; the
          # new capture rate gets the same relative draw as the first one
          reg2_k <- if (is.null(sim_opts$change_year)) NULL else list(
            U = if (mort_cv > 0 && input$exploitation > 0)
              min(1, input$exploitation2 * mort_samps$U[k] / input$exploitation) else
                input$exploitation2,
            Vulharv_bins = if (growth_cv_unc > 0)
              do.call(make_vulnerability_curves,
                      modifyList(vc_args_k, list(Harvlim = input$harvlim2)))$Vulharv_bins else
                sim_opts$regulation2$Vulharv_bins)

          S_bins_k <- exp(-vc_k$M_bins * (mort_samps$nat_mort[k] / input$nat_mort))

          sim_k <- run_population_simulation(
            bin_midpoints  = bm_k,                 length_bins    = lb_k,
            Growth_matrix  = gm_k$Growth_matrix,   recruit_dist   = gm_k$recruit_dist,
            Vulcap_bins    = vc_k$Vulcap_bins,     Vulharv_bins   = vc_k$Vulharv_bins,
            trophyvul_bins = vc_k$trophyvul_bins, stockvul_bins = vc_k$stockvul_bins,  Fec_bins       = vc_k$Fec_bins,
            trophy_bins    = vc_k$trophy_bins,   quality_bins  = vc_k$quality_bins,
            Wt_bins        = vc_k$Wt_bins,         S_bins         = S_bins_k,
            Amax = Amax, Ymax = Ymax,
            Ro = input$R0, rec_cv = input$rec_cv,
            U = mort_samps$U[k], DisMort = mort_samps$DisMort[k],
            nsim = 5L,
            enable_ddr         = isTRUE(input$enable_ddr),
            steepness          = input$steepness,
            enable_depensation = isTRUE(input$enable_depensation),
            enable_ddg         = isTRUE(input$enable_ddg),
            ddg_tau            = input$ddg_tau,
            mean_length_at_age = gm_k$mean_length_at_age,
            vbk                = if (growth_cv_unc > 0) growth_samps$vbk[k] else input$vbk,
            release_legal      = input$release_legal / 100,
            release_length     = sim_opts$release_length,
            sr_model           = input$sr_model,
            rec_rho            = if (is.null(sim_opts$rec_rho)) 0 else sim_opts$rec_rho,
            rec_pattern        = sim_opts$rec_pattern,
            change_year        = sim_opts$change_year,
            regulation2        = reg2_k,
            collect_full_output = TRUE
          )
          ypr_list[[k]]  <- sim_k$all_YPR
          spr_list[[k]]  <- sim_k$all_SPR
          psdm_list[[k]] <- sim_k$all_PSDM
          mpr_list[[k]]  <- sim_k$all_MPR
          # [k] <- list() keeps a NULL (no trophy or quality length) in place
          tpr_list[k]    <- list(sim_k$all_TPR)
          psd_list[k]    <- list(sim_k[["all_PSD"]])
          qpr_list[k]    <- list(sim_k[["all_QPR"]])
          egg_list[[k]]  <- sim_k$all_EggProd
          df_k <- sim_k$sim_df
          unc_list[[k]] <- data.frame(
            YPR                 = mean(df_k$YPR,                 na.rm = TRUE),
            SPR                 = mean(df_k$SPR,                 na.rm = TRUE),
            BB0                 = mean(df_k$BB0,                 na.rm = TRUE),
            Ueff                = mean(df_k$Ueff,                na.rm = TRUE),
            PSD                 = if (all(is.na(df_k$PSD))) NA_real_ else
                                    mean(df_k$PSD, na.rm = TRUE),
            PSDM                = mean(df_k$PSDM,                na.rm = TRUE),
            QPR                 = if (all(is.na(df_k$QPR))) NA_real_ else
                                    mean(df_k$QPR, na.rm = TRUE),
            MPR                 = mean(df_k$MPR,                 na.rm = TRUE),
            TPR                 = if (all(is.na(df_k$TPR))) NA_real_ else
                                    mean(df_k$TPR, na.rm = TRUE),
            MeanLengthHarvested = mean(df_k$MeanLengthHarvested, na.rm = TRUE),
            nat_mort = mort_samps$nat_mort[k],
            U        = mort_samps$U[k],
            DisMort  = mort_samps$DisMort[k],
            Linf     = growth_samps$Linf[k],
            vbk      = growth_samps$vbk[k]
          )
        }
        uncertainty_results(do.call(rbind, unc_list))
        uncertainty_ts_data(
          summarize_uncertainty_timeseries(ypr_list, spr_list, psdm_list,
                                           egg_list, Ymax, mpr_list = mpr_list,
                                           # NULL when no trophy length is set
                                           tpr_list = if (is.null(tpr_list[[1]])) NULL else tpr_list,
                                           # NULL when no quality length is set
                                           psd_list = if (is.null(psd_list[[1]])) NULL else psd_list,
                                           qpr_list = if (is.null(qpr_list[[1]])) NULL else qpr_list)
        )
      } else {
        uncertainty_results(NULL)
        uncertainty_ts_data(NULL)
      }
    })
  })

  # Summary statistics output: printed text, shown with the parameter
  # symbols in italics
  print_summary <- function() {
    req(sim_results())
    inp <- run_inputs(); req(inp)
    results <- sim_results()
    cat("SIMULATION SUMMARY\n")
    cat("==================\n\n")
    cat("Model Parameters:\n")
    cat(sprintf("  Capture rate (*U*₀): %.2f%%\n", inp$exploitation * 100))
    if (isTRUE(inp$release_legal > 0))
      cat(sprintf("  Legal fish released voluntarily: %.0f%%%s\n", inp$release_legal,
                  switch(if (is.null(inp$release_who)) "all" else inp$release_who,
                         memorable = sprintf(" of memorable size and larger (%.0f mm)", inp$memorable_size),
                         trophy    = sprintf(" of trophy size and larger (%.0f mm)", inp$trophy_size), "")))
    cat(sprintf("  %s\n", u_text(inp$exploitation, times = "x", inp = inp)))
    if (isTRUE(inp$enable_ddr))
      cat(sprintf("  Stock-recruitment: %s, steepness %.2f\n",
                  if (identical(inp$sr_model, "ricker")) "Ricker" else "Beverton-Holt", inp$steepness))
    if (!identical(inp$rec_pattern_type, "none"))
      cat(sprintf("  Recruitment pattern: %s\n", switch(inp$rec_pattern_type,
        ar1 = sprintf("autocorrelated, *ρ* = %.2f", inp$rec_rho),
        nth = sprintf("strong year class every %d years, %.1f times others", as.integer(inp$str_every), inp$str_size),
        randint = sprintf("strong year classes about every %d years, %.1f times others", as.integer(inp$str_freq), inp$str_size2),
        upload = "uploaded series")))
    if (isTRUE(inp$enable_change))
      cat(sprintf("  Regulation change in fished year %d: *U*₀ %.2f%%%s\n",
                  as.integer(inp$change_year), inp$exploitation2 * 100,
                  if (isTRUE(inp$enable_slot)) sprintf(", lower slot edge %.0f mm", inp$harvlim2) else
                    if (isTRUE(inp$enable_max_limit)) "" else
                      sprintf(", minimum length %.0f mm", inp$harvlim2)))
    if (isTRUE(inp$enable_slot)) {
      slot_label <- ifelse(inp$slot_type == "harvest",
                           "Harvest Slot (keep",
                           "Protective Slot (protect")
      cat(sprintf("  %s %.1f - %.1f\"): %.0f - %.0f mm\n",
                  slot_label,
                  inp$harvlim / 25.4,
                  inp$slot_upper / 25.4,
                  inp$harvlim,
                  inp$slot_upper))
    } else if (isTRUE(inp$enable_max_limit)) {
      cat(sprintf("  Maximum Length: %.1f\" (%.0f mm); fish from the capture length up to it may be kept\n",
                  inp$max_harvest_size / 25.4,
                  inp$max_harvest_size))
    } else {
      cat(sprintf("  Minimum Length: %.1f\" (%.0f mm)\n",
                  inp$harvlim / 25.4,
                  inp$harvlim))
    }
    cat(sprintf("  *L*∞: %.1f mm\n", inp$linf))
    cat(sprintf("  *K*: %.3f\n", inp$vbk))
    cat(sprintf("  *t*₀: %.3f\n", inp$t0))
    cat(sprintf("  Number of Simulations: %d\n\n", inp$nsim))
    unc <- uncertainty_results()
    if (is.null(unc)) {
      cat("Results (Mean ± SD):\n")
      cat(sprintf("  YPR:              %.4f ± %.4f kg\n",
                  mean(results$YPR, na.rm = TRUE),
                  sd(results$YPR, na.rm = TRUE)))
      cat(sprintf("  SPR:              %.4f ± %.4f\n",
                  mean(results$SPR, na.rm = TRUE),
                  sd(results$SPR, na.rm = TRUE)))
      cat(sprintf("  B/B0:             %.4f ± %.4f\n",
                  mean(results$BB0, na.rm = TRUE),
                  sd(results$BB0, na.rm = TRUE)))
      cat(sprintf("  Exploitation rate (*U*): %.4f ± %.4f\n",
                  mean(results$Ueff, na.rm = TRUE), sd(results$Ueff, na.rm = TRUE)))
      mean_length_mm <- mean(results$MeanLengthHarvested, na.rm = TRUE)
      mean_length_inches <- mean_length_mm / 25.4
      cat(sprintf("  Mean Length Harvested: %.1f\" (%.0f mm)\n",
                  mean_length_inches, mean_length_mm))
      checks <- run_model_checks(results, check_params(results, inp))
      if (!checks$pass) {
        cat("\n")
        for (w in checks$warnings) cat(paste0("  ⚠️  WARNING: ", w, "\n"))
      }
      if (!all(is.na(results[["PSD"]])))
        cat(sprintf("  PSD:              %.4f ± %.4f\n",
                    mean(results[["PSD"]], na.rm = TRUE),
                    sd(results[["PSD"]], na.rm = TRUE)))
      cat(sprintf("  PSD-M:            %.4f ± %.4f\n",
                  mean(results$PSDM, na.rm = TRUE),
                  sd(results$PSDM, na.rm = TRUE)))
      if (!all(is.na(results[["QPR"]])))
        cat(sprintf("  QPR:              %.4f ± %.4f quality fish per 100 recruits\n",
                    mean(results[["QPR"]], na.rm = TRUE),
                    sd(results[["QPR"]], na.rm = TRUE)))
      cat(sprintf("  MPR:              %.4f ± %.4f memorable fish per 100 recruits\n",
                  mean(results$MPR, na.rm = TRUE),
                  sd(results$MPR, na.rm = TRUE)))
      if (!all(is.na(results$TPR)))
        cat(sprintf("  TPR:              %.4f ± %.4f trophy fish per 100 recruits\n",
                    mean(results$TPR, na.rm = TRUE),
                    sd(results$TPR, na.rm = TRUE)))
    } else {
      unc_summary <- summarize_uncertainty_results(unc)
      unc_parts <- c(
        if (get_uncertainty_cv(inp$mort_uncertainty)   > 0) paste0(inp$mort_uncertainty,   " mortality") else NULL,
        if (get_uncertainty_cv(inp$growth_uncertainty) > 0) paste0(inp$growth_uncertainty, " growth")   else NULL
      )
      cat(sprintf("Results with %s uncertainty (median [95%% interval]):\n",
                  paste(unc_parts, collapse = " + ")))
      ypr_row  <- unc_summary[unc_summary$metric == "YPR",                 ]
      spr_row  <- unc_summary[unc_summary$metric == "SPR",                 ]
      psd_row  <- unc_summary[unc_summary$metric == "PSD",                 ]
      psdm_row <- unc_summary[unc_summary$metric == "PSDM",                ]
      qpr_row  <- unc_summary[unc_summary$metric == "QPR",                 ]
      mpr_row  <- unc_summary[unc_summary$metric == "MPR",                 ]
      tpr_row  <- unc_summary[unc_summary$metric == "TPR",                 ]
      mln_row  <- unc_summary[unc_summary$metric == "MeanLengthHarvested", ]
      cat(sprintf("  YPR:              %.4f [%.4f, %.4f] kg\n",
                  ypr_row$median, ypr_row$lower95, ypr_row$upper95))
      cat(sprintf("  SPR:              %.4f [%.4f, %.4f]\n",
                  spr_row$median, spr_row$lower95, spr_row$upper95))
      bb0_row <- unc_summary[unc_summary$metric == "BB0", ]
      if (nrow(bb0_row) == 1)
        cat(sprintf("  B/B0:             %.4f [%.4f, %.4f]\n",
                    bb0_row$median, bb0_row$lower95, bb0_row$upper95))
      ueff_row <- unc_summary[unc_summary$metric == "Ueff", ]
      if (nrow(ueff_row) == 1)
        cat(sprintf("  Exploitation rate (*U*): %.4f [%.4f, %.4f]\n",
                    ueff_row$median, ueff_row$lower95, ueff_row$upper95))
      mln_vals   <- c(mln_row$median, mln_row$lower95, mln_row$upper95)
      mln_inches <- mln_vals / 25.4
      cat(sprintf("  Mean Length Harvested: %.1f\" [%.1f\", %.1f\"] (%.0f [%.0f, %.0f] mm)\n",
                  mln_inches[1], mln_inches[2], mln_inches[3],
                  mln_vals[1],   mln_vals[2],   mln_vals[3]))
      checks <- run_model_checks(results, check_params(results, inp))
      if (!checks$pass) {
        cat("\n")
        for (w in checks$warnings) cat(paste0("  ⚠️  WARNING: ", w, "\n"))
      }
      if (nrow(psd_row) == 1)
        cat(sprintf("  PSD:              %.4f [%.4f, %.4f]\n",
                    psd_row$median, psd_row$lower95, psd_row$upper95))
      cat(sprintf("  PSD-M:            %.4f [%.4f, %.4f]\n",
                  psdm_row$median, psdm_row$lower95, psdm_row$upper95))
      if (nrow(qpr_row) == 1)
        cat(sprintf("  QPR:              %.4f [%.4f, %.4f] quality fish per 100 recruits\n",
                    qpr_row$median, qpr_row$lower95, qpr_row$upper95))
      cat(sprintf("  MPR:              %.4f [%.4f, %.4f] memorable fish per 100 recruits\n",
                  mpr_row$median, mpr_row$lower95, mpr_row$upper95))
      if (nrow(tpr_row) == 1)
        cat(sprintf("  TPR:              %.4f [%.4f, %.4f] trophy fish per 100 recruits\n",
                    tpr_row$median, tpr_row$lower95, tpr_row$upper95))
    }
  }
  output$summary_stats <- renderUI(tags$pre(ital(paste(capture.output(print_summary()), collapse = "\n"))))

  output$ypr_plot <- renderPlotly({
    req(sim_results())
    inp <- run_inputs(); req(inp)
    unc        <- uncertainty_results()
    plot_data  <- if (!is.null(unc)) unc else sim_results()
    sub        <- if (!is.null(unc)) {
      unc_parts <- c(
        if (get_uncertainty_cv(inp$mort_uncertainty)   > 0) paste0(inp$mort_uncertainty,   " mortality") else NULL,
        if (get_uncertainty_cv(inp$growth_uncertainty) > 0) paste0(inp$growth_uncertainty, " growth")   else NULL
      )
      paste0("Distribution across ", paste(unc_parts, collapse = " + "), " uncertainty")
    } else NULL
    p <- ggplot(plot_data, aes(x = "", y = YPR)) +
      geom_violin(fill = "steelblue", alpha = 0.7, color = "black") +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = "Yield Per Recruit Distribution",
           subtitle = sub,
           x = "", y = "YPR (kg)") +
      theme_minimal() +
      theme(axis.text.x = element_blank())
    app_ggplotly(p)
  })

  output$spr_plot <- renderPlotly({
    req(sim_results())
    inp <- run_inputs(); req(inp)
    unc        <- uncertainty_results()
    plot_data  <- if (!is.null(unc)) unc else sim_results()
    sub        <- if (!is.null(unc)) {
      unc_parts <- c(
        if (get_uncertainty_cv(inp$mort_uncertainty)   > 0) paste0(inp$mort_uncertainty,   " mortality") else NULL,
        if (get_uncertainty_cv(inp$growth_uncertainty) > 0) paste0(inp$growth_uncertainty, " growth")   else NULL
      )
      paste0("Distribution across ", paste(unc_parts, collapse = " + "), " uncertainty")
    } else NULL
    p <- ggplot(plot_data, aes(x = "", y = SPR)) +
      geom_violin(fill = "darkgreen", alpha = 0.7, color = "black") +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "gray40", alpha = 0.8) +
      geom_hline(yintercept = 0.3, linetype = "dotted", color = "red", alpha = 0.8) +
      labs(title = "SPR Distribution",
           subtitle = paste0(
             if (!is.null(sub)) paste0(sub, " | ") else "",
             "Dashed = unfished reference (1.0) | Dotted = 30% threshold"),
           x = "", y = "Spawning potential ratio (SPR)") +
      theme_minimal() +
      theme(axis.text.x = element_blank())
    app_ggplotly(p)
  })

  output$bb0_plot <- renderPlotly({
    req(sim_results())
    unc        <- uncertainty_results()
    plot_data  <- if (!is.null(unc)) unc else sim_results()
    req(any(!is.na(plot_data[["BB0"]])))
    p <- ggplot(plot_data, aes(x = "", y = BB0)) +
      geom_violin(fill = "sienna3", alpha = 0.7, color = "black") +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "gray40", alpha = 0.8) +
      labs(title = "Biomass Relative to Unfished (B/B0)",
           subtitle = "Biomass of all fish relative to the unfished equilibrium | Dashed = unfished (1.0)",
           x = "", y = "B/B0") +
      theme_minimal() +
      theme(axis.text.x = element_blank())
    app_ggplotly(p)
  })

  output$psd_plot <- renderPlotly({
    req(sim_results())
    inp <- run_inputs(); req(inp)
    unc        <- uncertainty_results()
    plot_data  <- if (!is.null(unc)) unc else sim_results()
    req(any(!is.na(plot_data[["PSD"]])))   # no quality length set
    sub        <- if (!is.null(unc)) {
      unc_parts <- c(
        if (get_uncertainty_cv(inp$mort_uncertainty)   > 0) paste0(inp$mort_uncertainty,   " mortality") else NULL,
        if (get_uncertainty_cv(inp$growth_uncertainty) > 0) paste0(inp$growth_uncertainty, " growth")   else NULL
      )
      paste0("Distribution across ", paste(unc_parts, collapse = " + "), " uncertainty")
    } else NULL
    quality_inches <- round(inp$quality_size / 25.4, 1)
    p <- ggplot(plot_data, aes(x = "", y = PSD)) +
      geom_violin(fill = "seagreen", alpha = 0.7, color = "black") +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = paste0("PSD (quality ≥", quality_inches, " inches)"),
           subtitle = sub,
           x = "", y = "PSD") +
      theme_minimal() +
      theme(axis.text.x = element_blank())
    app_ggplotly(p)
  })

  output$psdm_plot <- renderPlotly({
    req(sim_results())
    inp <- run_inputs(); req(inp)
    unc        <- uncertainty_results()
    plot_data  <- if (!is.null(unc)) unc else sim_results()
    sub        <- if (!is.null(unc)) {
      unc_parts <- c(
        if (get_uncertainty_cv(inp$mort_uncertainty)   > 0) paste0(inp$mort_uncertainty,   " mortality") else NULL,
        if (get_uncertainty_cv(inp$growth_uncertainty) > 0) paste0(inp$growth_uncertainty, " growth")   else NULL
      )
      paste0("Distribution across ", paste(unc_parts, collapse = " + "), " uncertainty")
    } else NULL
    memorable_inches <- round(inp$memorable_size / 25.4, 1)
    p <- ggplot(plot_data, aes(x = "", y = PSDM)) +
      geom_violin(fill = "orange", alpha = 0.7, color = "black") +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = paste0("PSD-M (memorable ≥", memorable_inches, " inches)"),
           subtitle = sub,
           x = "", y = "PSD-M") +
      theme_minimal() +
      theme(axis.text.x = element_blank())
    app_ggplotly(p)
  })

  output$qpr_plot <- renderPlotly({
    req(sim_results())
    inp <- run_inputs(); req(inp)
    unc        <- uncertainty_results()
    plot_data  <- if (!is.null(unc)) unc else sim_results()
    req(any(!is.na(plot_data[["QPR"]])))   # no quality length set
    sub        <- if (!is.null(unc)) {
      unc_parts <- c(
        if (get_uncertainty_cv(inp$mort_uncertainty)   > 0) paste0(inp$mort_uncertainty,   " mortality") else NULL,
        if (get_uncertainty_cv(inp$growth_uncertainty) > 0) paste0(inp$growth_uncertainty, " growth")   else NULL
      )
      paste0("Distribution across ", paste(unc_parts, collapse = " + "), " uncertainty")
    } else NULL
    quality_inches <- round(inp$quality_size / 25.4, 1)
    p <- ggplot(plot_data, aes(x = "", y = QPR)) +
      geom_violin(fill = "mediumseagreen", alpha = 0.7, color = "black") +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = paste0("Quality Fish per 100 Recruits (quality ≥", quality_inches, " inches)"),
           subtitle = sub,
           x = "", y = "Quality fish per 100 recruits") +
      theme_minimal() +
      theme(axis.text.x = element_blank())
    app_ggplotly(p)
  })

  output$mpr_plot <- renderPlotly({
    req(sim_results())
    inp <- run_inputs(); req(inp)
    unc        <- uncertainty_results()
    plot_data  <- if (!is.null(unc)) unc else sim_results()
    sub        <- if (!is.null(unc)) {
      unc_parts <- c(
        if (get_uncertainty_cv(inp$mort_uncertainty)   > 0) paste0(inp$mort_uncertainty,   " mortality") else NULL,
        if (get_uncertainty_cv(inp$growth_uncertainty) > 0) paste0(inp$growth_uncertainty, " growth")   else NULL
      )
      paste0("Distribution across ", paste(unc_parts, collapse = " + "), " uncertainty")
    } else NULL
    memorable_inches <- round(inp$memorable_size / 25.4, 1)
    p <- ggplot(plot_data, aes(x = "", y = MPR)) +
      geom_violin(fill = "goldenrod", alpha = 0.7, color = "black") +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = paste0("Memorable Fish per 100 Recruits (memorable ≥", memorable_inches, " inches)"),
           subtitle = sub,
           x = "", y = "Memorable fish per 100 recruits") +
      theme_minimal() +
      theme(axis.text.x = element_blank())
    app_ggplotly(p)
  })

  output$tpr_plot <- renderPlotly({
    req(sim_results())
    inp <- run_inputs(); req(inp)
    unc        <- uncertainty_results()
    plot_data  <- if (!is.null(unc)) unc else sim_results()
    req(any(!is.na(plot_data$TPR)))   # no trophy length set
    sub        <- if (!is.null(unc)) {
      unc_parts <- c(
        if (get_uncertainty_cv(inp$mort_uncertainty)   > 0) paste0(inp$mort_uncertainty,   " mortality") else NULL,
        if (get_uncertainty_cv(inp$growth_uncertainty) > 0) paste0(inp$growth_uncertainty, " growth")   else NULL
      )
      paste0("Distribution across ", paste(unc_parts, collapse = " + "), " uncertainty")
    } else NULL
    trophy_inches <- round(inp$trophy_size / 25.4, 1)
    p <- ggplot(plot_data, aes(x = "", y = TPR)) +
      geom_violin(fill = "sienna", alpha = 0.7, color = "black") +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = paste0("Trophy Fish per 100 Recruits (trophy ≥", trophy_inches, " inches)"),
           subtitle = sub,
           x = "", y = "Trophy fish per 100 recruits") +
      theme_minimal() +
      theme(axis.text.x = element_blank())
    app_ggplotly(p)
  })

  output$timeseries_plot <- renderPlotly({
    req(time_series_data())
    inp <- run_inputs(); req(inp)
    ts_data <- time_series_data()
    burnin_years_plot <- if("burnin_years" %in% names(ts_data)) ts_data$burnin_years[1] else 20
    yr_max  <- max(ts_data$Year)

    # When parameter uncertainty is on, unc_ts holds a per-year band pooling
    # every parameter draw and its recruitment replicates. It is drawn as a
    # wider OUTER band beneath the recruitment-only INNER band from the main
    # simulation, so the two uncertainty sources stay visually distinct.
    unc    <- uncertainty_results()
    unc_ts <- uncertainty_ts_data()
    band_lbl <- if (!is.null(unc_ts))
      "Inner: mean ± 1.96 SD | Outer: 2.5th–97.5th percentiles with parameter uncertainty"
    else
      "Band: mean ± 1.96 SD across simulations"

    # Inner ribbon = recruitment PI from ts_data; outer ribbon (when uncertainty
    # is on) = combined per-year band from unc_ts, drawn first so it sits behind.
    # Both data frames share the *_lower/*_upper column names.
    band_geom <- function(lo_col, hi_col, fill) {
      inner <- geom_ribbon(aes(ymin = .data[[lo_col]], ymax = .data[[hi_col]]),
                           alpha = 0.30, fill = fill)
      if (is.null(unc_ts)) return(inner)
      outer <- geom_ribbon(data = unc_ts,
                           aes(x = Year, ymin = .data[[lo_col]], ymax = .data[[hi_col]]),
                           inherit.aes = FALSE, alpha = 0.15, fill = fill)
      list(outer, inner)
    }

    p1 <- ggplot(ts_data, aes(x = Year, y = YPR_mean)) +
      annotate("rect", xmin = 1, xmax = burnin_years_plot, ymin = -Inf, ymax = Inf,
               fill = "gray", alpha = 0.2) +
      band_geom("YPR_lower", "YPR_upper", "steelblue") +
      geom_line(color = "steelblue", size = 1) +
      geom_vline(xintercept = burnin_years_plot, linetype = "dotted", color = "gray40", alpha = 0.7) +
      labs(title = "YPR Over Time",
           subtitle = band_lbl,
           x = "", y = "YPR (kg)") +
      theme_minimal()
    p2 <- ggplot(ts_data, aes(x = Year, y = SPR_mean)) +
      annotate("rect", xmin = 1, xmax = burnin_years_plot, ymin = -Inf, ymax = Inf,
               fill = "gray", alpha = 0.2) +
      band_geom("SPR_lower", "SPR_upper", "darkgreen") +
      geom_line(color = "darkgreen", size = 1) +
      geom_vline(xintercept = burnin_years_plot, linetype = "dotted", color = "gray40", alpha = 0.7) +
      geom_hline(yintercept = 0.40, linetype = "dashed", color = "orange", alpha = 0.7) +
      geom_hline(yintercept = 0.30, linetype = "dashed", color = "red", alpha = 0.7) +
      labs(title = "SPR Over Time",
           subtitle = paste0("Dashed: 40%/30% thresholds | ", band_lbl),
           x = "", y = "SPR") +
      theme_minimal()
    memorable_inches <- round(inp$memorable_size / 25.4, 1)
    has_psd <- "PSD_mean" %in% names(ts_data)
    if (has_psd) {
      quality_inches <- round(inp$quality_size / 25.4, 1)
      p2q <- ggplot(ts_data, aes(x = Year, y = PSD_mean)) +
        annotate("rect", xmin = 1, xmax = burnin_years_plot, ymin = -Inf, ymax = Inf,
                 fill = "gray", alpha = 0.2) +
        band_geom("PSD_lower", "PSD_upper", "seagreen") +
        geom_line(color = "seagreen", size = 1) +
        geom_vline(xintercept = burnin_years_plot, linetype = "dotted", color = "gray40", alpha = 0.7) +
        labs(title = paste0("PSD (quality ≥", quality_inches, "\") Over Time"),
             subtitle = band_lbl,
             x = "", y = "PSD") +
        theme_minimal()
    }
    p3 <- ggplot(ts_data, aes(x = Year, y = PSDM_mean)) +
      annotate("rect", xmin = 1, xmax = burnin_years_plot, ymin = -Inf, ymax = Inf,
               fill = "gray", alpha = 0.2) +
      band_geom("PSDM_lower", "PSDM_upper", "darkorange") +
      geom_line(color = "darkorange", size = 1) +
      geom_vline(xintercept = burnin_years_plot, linetype = "dotted", color = "gray40", alpha = 0.7) +
      labs(title = paste0("PSD-M (memorable ≥", memorable_inches, "\") Over Time"),
           subtitle = band_lbl,
           x = "", y = "PSD-M") +
      theme_minimal()
    has_qpr <- "QPR_mean" %in% names(ts_data)
    if (has_qpr) {
      p3q <- ggplot(ts_data, aes(x = Year, y = QPR_mean)) +
        annotate("rect", xmin = 1, xmax = burnin_years_plot, ymin = -Inf, ymax = Inf,
                 fill = "gray", alpha = 0.2) +
        band_geom("QPR_lower", "QPR_upper", "mediumseagreen") +
        geom_line(color = "mediumseagreen", size = 1) +
        geom_vline(xintercept = burnin_years_plot, linetype = "dotted", color = "gray40", alpha = 0.7) +
        labs(title = "Quality Fish per 100 Recruits Over Time",
             subtitle = band_lbl,
             x = "", y = "QPR") +
        theme_minimal()
    }
    p3b <- ggplot(ts_data, aes(x = Year, y = MPR_mean)) +
      annotate("rect", xmin = 1, xmax = burnin_years_plot, ymin = -Inf, ymax = Inf,
               fill = "gray", alpha = 0.2) +
      band_geom("MPR_lower", "MPR_upper", "goldenrod") +
      geom_line(color = "goldenrod", size = 1) +
      geom_vline(xintercept = burnin_years_plot, linetype = "dotted", color = "gray40", alpha = 0.7) +
      labs(title = "Memorable Fish per 100 Recruits Over Time",
           subtitle = band_lbl,
           x = "", y = "MPR") +
      theme_minimal()
    has_tpr <- "TPR_mean" %in% names(ts_data)
    if (has_tpr) {
      p3c <- ggplot(ts_data, aes(x = Year, y = TPR_mean)) +
        annotate("rect", xmin = 1, xmax = burnin_years_plot, ymin = -Inf, ymax = Inf,
                 fill = "gray", alpha = 0.2) +
        band_geom("TPR_lower", "TPR_upper", "sienna") +
        geom_line(color = "sienna", size = 1) +
        geom_vline(xintercept = burnin_years_plot, linetype = "dotted", color = "gray40", alpha = 0.7) +
        labs(title = "Trophy Fish per 100 Recruits Over Time",
             subtitle = band_lbl,
             x = "", y = "TPR") +
        theme_minimal()
    }
    p4 <- ggplot(ts_data, aes(x = Year, y = EggProd_mean)) +
      annotate("rect", xmin = 1, xmax = burnin_years_plot, ymin = -Inf, ymax = Inf,
               fill = "gray", alpha = 0.2) +
      band_geom("EggProd_lower", "EggProd_upper", "purple") +
      geom_line(color = "purple", size = 1) +
      geom_vline(xintercept = burnin_years_plot, linetype = "dotted", color = "gray40", alpha = 0.7) +
      labs(title = "Total Egg Production Over Time",
           subtitle = paste0("Absolute egg output | Gray: burn-in | ", band_lbl),
           x = "Year", y = "Egg production") +
      theme_minimal()
    # Regulation change (red dashed line) and two more panels: B/B0 and recruits
    info <- run_info()
    chg  <- if (!is.null(info$change_at))
      geom_vline(xintercept = info$change_at - 0.5, linetype = "dashed", color = "red", alpha = 0.8)
    ts_panel <- function(col, colour, title, ylab, ref = NULL)
      ggplot(ts_data, aes(x = Year, y = .data[[paste0(col, "_mean")]])) +
        annotate("rect", xmin = 1, xmax = burnin_years_plot, ymin = -Inf, ymax = Inf,
                 fill = "gray", alpha = 0.2) +
        geom_ribbon(aes(ymin = .data[[paste0(col, "_lower")]], ymax = .data[[paste0(col, "_upper")]]),
                    alpha = 0.30, fill = colour) +
        geom_line(color = colour, size = 1) +
        geom_vline(xintercept = burnin_years_plot, linetype = "dotted", color = "gray40", alpha = 0.7) +
        (if (!is.null(ref)) geom_hline(yintercept = ref, linetype = "dashed", color = "gray40", alpha = 0.7)) +
        chg +
        labs(title = title, subtitle = "Band: mean ± 1.96 SD across simulations", x = "", y = ylab) +
        theme_minimal()
    has_bb0 <- "BB0_mean" %in% names(ts_data)
    has_rec <- "Recruit_mean" %in% names(ts_data)
    p1 <- p1 + chg; p2 <- p2 + chg; p3 <- p3 + chg; p3b <- p3b + chg; p4 <- p4 + chg
    if (has_psd) p2q <- p2q + chg
    if (has_qpr) p3q <- p3q + chg
    if (has_tpr) p3c <- p3c + chg
    panels <- c(list(app_ggplotly(p1), app_ggplotly(p2)),
                if (has_bb0) list(app_ggplotly(ts_panel("BB0", "sienna3", "B/B0 Over Time", "B/B0", ref = 1))),
                if (has_psd) list(app_ggplotly(p2q)),
                list(app_ggplotly(p3)), if (has_qpr) list(app_ggplotly(p3q)), list(app_ggplotly(p3b)),
                if (has_tpr) list(app_ggplotly(p3c)), list(app_ggplotly(p4)),
                if (has_rec) list(app_ggplotly(ts_panel("Recruit", "gray30", "Recruits Over Time", "Recruits"))))
    subplot(panels, nrows = length(panels), shareX = TRUE, titleY = TRUE) %>%
      layout(
        title  = list(
          text    = paste0("Population Metrics Over Time<br>",
                           "<sup>Mean across ", inp$nsim, " simulations",
                           if (!is.null(unc_ts)) " | Inner: mean ± 1.96 SD; outer: 2.5th–97.5th percentiles with parameter uncertainty" else " with mean ± 1.96 SD bands",
                           "</sup>"),
          x       = 0.5,
          xanchor = "center"
        ),
        margin = list(l = 90, r = 30, t = 80, b = 60)
      )
  })

  output$change_info <- renderUI({
    info <- run_info()
    req(!is.null(info), !is.null(info$change_at))
    fmt <- function(x) if (is.na(x)) "did not settle" else paste(x, if (x == 1) "year" else "years")
    tr <- info$trans
    div(style = "margin: 4px 0 10px 0;",
        strong(sprintf("Regulation change in fished year %d (red dashed line).", as.integer(info$change_year))),
        sprintf(" Years until each output stays within 5%% of its new level, from the same run without recruitment variation: YPR %s, SPR %s, MPR %s, B/B0 %s.",
                fmt(tr[["YPR"]]), fmt(tr[["SPR"]]), fmt(tr[["MPR"]]), fmt(tr[["BB0"]])))
  })

  output$param_hist_ui <- renderUI({
    unc <- uncertainty_results()
    if (is.null(unc)) return(NULL)
    tagList(
      br(),
      h4("Sampled Parameter Distributions"),
      helpText(tags$small(tags$em(
        "Histograms of the parameter values actually sampled across uncertainty draws.",
        "Dashed line marks the nominal (input) value."
      ))),
      plotlyOutput("param_hist_plot", height = "220px")
    )
  })

  output$param_hist_plot <- renderPlotly({
    req(uncertainty_results())
    inp <- run_inputs(); req(inp)
    unc          <- uncertainty_results()
    mort_cv      <- get_uncertainty_cv(inp$mort_uncertainty)
    growth_cv_u  <- get_uncertainty_cv(inp$growth_uncertainty)
    plots        <- list()

    if (mort_cv > 0) {
      p_m <- ggplot(unc, aes(x = nat_mort)) +
        geom_histogram(fill = "tomato3", alpha = 0.7, bins = 30, color = "white") +
        geom_vline(xintercept = inp$nat_mort, linetype = "dashed", color = "black", size = 0.8) +
        labs(x = "Natural Mortality (<i>M</i>)", y = "") + theme_minimal()
      p_u <- ggplot(unc, aes(x = U)) +
        geom_histogram(fill = "steelblue", alpha = 0.7, bins = 30, color = "white") +
        geom_vline(xintercept = inp$exploitation, linetype = "dashed", color = "black", size = 0.8) +
        labs(x = "Capture rate (<i>U</i>₀)", y = "") + theme_minimal()
      p_dm <- ggplot(unc, aes(x = DisMort)) +
        geom_histogram(fill = "darkorchid", alpha = 0.7, bins = 30, color = "white") +
        geom_vline(xintercept = inp$dismort, linetype = "dashed", color = "black", size = 0.8) +
        labs(x = "Discard Mortality", y = "") + theme_minimal()
      plots <- c(plots, list(app_ggplotly(p_m), app_ggplotly(p_u), app_ggplotly(p_dm)))
    }

    if (growth_cv_u > 0) {
      p_linf <- ggplot(unc, aes(x = Linf)) +
        geom_histogram(fill = "seagreen", alpha = 0.7, bins = 30, color = "white") +
        geom_vline(xintercept = inp$linf, linetype = "dashed", color = "black", size = 0.8) +
        labs(x = "<i>L</i>∞ (mm)", y = "") + theme_minimal()
      p_k <- ggplot(unc, aes(x = vbk)) +
        geom_histogram(fill = "goldenrod3", alpha = 0.7, bins = 30, color = "white") +
        geom_vline(xintercept = inp$vbk, linetype = "dashed", color = "black", size = 0.8) +
        labs(x = "<i>K</i>", y = "") + theme_minimal()
      plots <- c(plots, list(app_ggplotly(p_linf), app_ggplotly(p_k)))
    }

    do.call(subplot, c(plots, list(nrows = 1, shareY = FALSE, titleX = TRUE))) %>%
      layout(showlegend = FALSE, margin = list(l = 40, r = 20, t = 40, b = 50))
  })

  output$pop_structure <- renderPlotly({
    req(pop_structure_data())
    pop_data <- pop_structure_data()
    age_data <- pop_data$age_data
    max_age <- max(age_data$Age[age_data$Abundance_mean > 0.1], na.rm = TRUE)
    all_ages <- data.frame(Age = 1:max_age)
    age_data <- all_ages %>%
      left_join(age_data, by = "Age") %>%
      mutate(
        Abundance_mean = replace_na(Abundance_mean, 0),
        Abundance_lower = replace_na(Abundance_lower, 0),
        Abundance_upper = replace_na(Abundance_upper, 0)
      )
    p <- ggplot(age_data, aes(x = Age)) +
      geom_ribbon(aes(ymin = Abundance_lower, ymax = Abundance_upper),
                  fill = "steelblue", alpha = 0.3) +
      geom_col(aes(y = Abundance_mean), fill = "steelblue", alpha = 0.7, width = 0.8) +
      geom_line(aes(y = Abundance_mean), color = "darkblue", size = 1) +
      scale_x_continuous(breaks = 1:max_age, limits = c(0.5, max_age + 0.5)) +
      labs(title = "Age Distribution at Equilibrium",
           subtitle = "Bars show mean abundance; shading shows the 2.5th–97.5th percentiles.",
           x = "Age (years)", y = "Abundance") +
      theme_minimal()
    app_ggplotly(p)
  })

  output$vulnerability_plot <- renderPlotly({
    req(pop_structure_data())
    inp <- run_inputs(); req(inp)
    pop_data <- pop_structure_data()
    length_data <- pop_data$length_data
    capture_data <- data.frame(
      Length = length_data$Length,
      Vulnerability = length_data$VulCapture,
      Type = "VulCapture"
    )
    harvest_data <- data.frame(
      Length = length_data$Length + 2,
      Vulnerability = length_data$VulHarvest,
      Type = "VulHarvest"
    )
    trophy_data <- data.frame(
      Length = length_data$Length + 4,
      Vulnerability = length_data$VulMem,
      Type = "VulMem"
    )
    vul_long <- rbind(capture_data, harvest_data, trophy_data)
    has_tro  <- !is.null(length_data$VulTrophy)
    has_qual <- !is.null(length_data[["VulQuality"]])
    if (has_tro)
      vul_long <- rbind(vul_long, data.frame(
        Length        = length_data$Length + 6,
        Vulnerability = length_data$VulTrophy,
        Type          = "VulTrophy"
      ))
    if (has_qual)
      vul_long <- rbind(vul_long, data.frame(
        Length        = length_data$Length + 8,
        Vulnerability = length_data[["VulQuality"]],
        Type          = "VulQuality"
      ))
    length_range <- range(length_data$Length, na.rm = TRUE)
    x_max <- ceiling(length_range[2] * 1.05 / 100) * 100
    memorable_mm <- inp$memorable_size
    vul_cols <- c(VulCapture = "blue", VulHarvest = "red", VulQuality = "seagreen",
                  VulMem = "goldenrod", VulTrophy = "sienna")
    vul_labs <- c(VulCapture = "Capture", VulHarvest = "Harvest", VulQuality = "Quality",
                  VulMem = "Memorable", VulTrophy = "Trophy")
    vul_keep <- c("VulCapture", "VulHarvest", if (has_qual) "VulQuality", "VulMem",
                  if (has_tro) "VulTrophy")
    thr      <- c(if (has_qual) "quality", "memorable", if (has_tro) "trophy")
    thr_text <- if (length(thr) == 1) "line: memorable size threshold." else
      paste0("lines: ", paste(head(thr, -1), collapse = ", "), " and ", tail(thr, 1),
             " size thresholds.")
    p <- ggplot(vul_long, aes(x = Length, y = Vulnerability, color = Type)) +
      geom_line(size = 1.2) +
      geom_vline(xintercept = memorable_mm, linetype = "dashed", color = "goldenrod", alpha = 0.6) +
      annotate("text", x = memorable_mm + 15, y = 0.5, label = "Memorable\nthreshold",
               color = "goldenrod", size = 3, hjust = 0) +
      (if (has_qual) list(
        geom_vline(xintercept = inp$quality_size, linetype = "dashed", color = "seagreen", alpha = 0.6),
        annotate("text", x = inp$quality_size + 15, y = 0.7, label = "Quality\nthreshold",
                 color = "seagreen", size = 3, hjust = 0))) +
      (if (has_tro) list(
        geom_vline(xintercept = inp$trophy_size, linetype = "dashed", color = "sienna", alpha = 0.6),
        annotate("text", x = inp$trophy_size + 15, y = 0.3, label = "Trophy\nthreshold",
                 color = "sienna", size = 3, hjust = 0))) +
      scale_x_continuous(limits = c(0, x_max), breaks = seq(0, x_max, by = 100), expand = c(0, 0)) +
      labs(title = "Vulnerability Curves by Length",
           subtitle = paste0("Curves slightly offset for visibility. Dashed ", thr_text),
           x = "Total Length (mm)", y = "Vulnerability",
           color = "Type") +
      scale_color_manual(values = vul_cols[vul_keep], breaks = vul_keep,
                         labels = unname(vul_labs[vul_keep])) +
      theme_minimal()
    app_ggplotly(p) %>%
      layout(legend = list(orientation = "h", x = 0.5, xanchor = "center", y = -0.2))
  })

  output$length_frequency <- renderPlotly({
    req(pop_structure_data())
    inp <- run_inputs(); req(inp)
    pop_data <- pop_structure_data()
    length_data <- pop_data$length_data
    length_range <- range(length_data$Length, na.rm = TRUE)
    x_max <- ceiling(length_range[2] * 1.05 / 100) * 100
    growth_cv <- inp$growth_cv
    p <- ggplot(length_data, aes(x = Length)) +
      geom_ribbon(aes(ymin = Abundance_lower, ymax = Abundance_upper),
                  fill = "steelblue", alpha = 0.3) +
      geom_col(aes(y = Abundance_mean), fill = "steelblue", alpha = 0.7, color = "black", width = 10) +
      geom_line(aes(y = Abundance_mean), color = "darkblue", size = 1) +
      scale_x_continuous(limits = c(0, x_max), breaks = seq(0, x_max, by = 100), expand = c(0, 0)) +
      labs(title = paste0("Length-Frequency Distribution (Equilibrium) - Growth CV = ", growth_cv),
           subtitle = "Bars show mean abundance; shading shows the 2.5th–97.5th percentiles.",
           x = "Total Length (mm)", y = "Abundance") +
      theme_minimal()
    app_ggplotly(p)
  })

  observeEvent(input$save_scenario, {
    req(sim_results())
    inp <- run_inputs(); req(inp)
    results <- sim_results()
    existing_names <- if (nrow(saved_scenarios()) > 0) saved_scenarios()$Scenario else character()
    name_key <- function(x) tolower(trimws(x))
    scenario_name <- trimws(input$scenario_name)
    if (!nzchar(scenario_name)) {
      next_id <- 1L
      while (name_key(paste0("Scenario_", next_id)) %in% name_key(existing_names))
        next_id <- next_id + 1L
      scenario_name <- paste0("Scenario_", next_id)
    } else if (name_key(scenario_name) %in% name_key(existing_names)) {
      showNotification("That scenario name is already in use. Choose a different name.", type = "error")
      return()
    }
    # Mean years open to harvest before memorable and trophy length, from the run
    expo <- run_info()$expo
    if (is.null(expo)) expo <- c(NA_real_, NA_real_)
    new_scenario <- data.frame(
      Scenario = scenario_name,
      Exploitation = inp$exploitation,
      Release = inp$release_legal,
      Linf = inp$linf,
      K = inp$vbk,
      t0 = inp$t0,
      MLL_mm = inp$harvlim,
      MLL_inches = round(inp$harvlim / 25.4, 1),
      Slot_enabled = inp$enable_slot,
      Slot_type = ifelse(inp$enable_slot, inp$slot_type, NA),
      Slot_upper_mm = ifelse(inp$enable_slot, inp$slot_upper, NA),
      Slot_upper_inches = ifelse(inp$enable_slot, round(inp$slot_upper / 25.4, 1), NA),
      # A maximum length limit applies only without a slot (the slot wins)
      Max_enabled = isTRUE(inp$enable_max_limit) && !isTRUE(inp$enable_slot),
      Max_inches = if (isTRUE(inp$enable_max_limit) && !isTRUE(inp$enable_slot))
        round(inp$max_harvest_size / 25.4, 1) else NA_real_,
      YPR_mean = mean(results$YPR, na.rm = TRUE),
      YPR_sd = sd(results$YPR, na.rm = TRUE),
      SPR_mean = mean(results$SPR, na.rm = TRUE),
      SPR_sd = sd(results$SPR, na.rm = TRUE),
      BB0_mean = mean(results$BB0, na.rm = TRUE),
      BB0_sd = sd(results$BB0, na.rm = TRUE),
      PSD_mean = if (all(is.na(results[["PSD"]]))) NA_real_ else mean(results[["PSD"]], na.rm = TRUE),
      PSD_sd = if (all(is.na(results[["PSD"]]))) NA_real_ else sd(results[["PSD"]], na.rm = TRUE),
      PSDM_mean = mean(results$PSDM, na.rm = TRUE),
      PSDM_sd = sd(results$PSDM, na.rm = TRUE),
      QPR_mean = if (all(is.na(results[["QPR"]]))) NA_real_ else mean(results[["QPR"]], na.rm = TRUE),
      QPR_sd = if (all(is.na(results[["QPR"]]))) NA_real_ else sd(results[["QPR"]], na.rm = TRUE),
      MPR_mean = mean(results$MPR, na.rm = TRUE),
      MPR_sd = sd(results$MPR, na.rm = TRUE),
      TPR_mean = if (all(is.na(results$TPR))) NA_real_ else mean(results$TPR, na.rm = TRUE),
      TPR_sd = if (all(is.na(results$TPR))) NA_real_ else sd(results$TPR, na.rm = TRUE),
      Ueff_mean = if ("Ueff" %in% names(results)) mean(results$Ueff, na.rm = TRUE) else NA_real_,
      Memorable_years = expo[1],
      Trophy_years = expo[2],
      stringsAsFactors = FALSE
    )
    results$Scenario <- scenario_name
    current_scenarios <- saved_scenarios()
    if(nrow(current_scenarios) == 0) {
      current_scenarios <- new_scenario
    } else {
      current_scenarios <- rbind(current_scenarios, new_scenario)
    }
    saved_scenarios(current_scenarios)
    current_detailed <- detailed_results()
    if(nrow(current_detailed) == 0) {
      detailed_results(results)
    } else {
      detailed_results(rbind(current_detailed, results))
    }
    showNotification(paste("Saved:", scenario_name), type = "message")
  })

  observeEvent(input$clear_scenarios, {
    saved_scenarios(data.frame())
    detailed_results(data.frame())
    showNotification("All scenarios cleared", type = "warning")
  })

  print_scenarios <- function() {
    scenarios <- saved_scenarios()
    if(nrow(scenarios) == 0) {
      cat("No scenarios saved yet.\n")
      cat("Run a simulation and click 'Save Scenario for Comparison'")
    } else {
      cat(sprintf("Total Scenarios: %d\n\n", nrow(scenarios)))
      for(i in 1:nrow(scenarios)) {
        cat(sprintf("%d. %s\n", i, scenarios$Scenario[i]))
        if(scenarios$Slot_enabled[i]) {
          slot_label <- ifelse(scenarios$Slot_type[i] == "harvest",
                               "keep", "protect")
          cat(sprintf("   *U*₀=%.2f%%, %s %.1f-%.1f\", *L*∞=%.0f, *K*=%.3f\n",
                      scenarios$Exploitation[i] * 100,
                      slot_label,
                      scenarios$MLL_inches[i],
                      scenarios$Slot_upper_inches[i],
                      scenarios$Linf[i],
                      scenarios$K[i]))
        } else if (isTRUE(scenarios$Max_enabled[i])) {
          cat(sprintf("   *U*₀=%.2f%%, max %.1f\", *L*∞=%.0f, *K*=%.3f\n",
                      scenarios$Exploitation[i] * 100,
                      scenarios$Max_inches[i],
                      scenarios$Linf[i],
                      scenarios$K[i]))
        } else {
          cat(sprintf("   *U*₀=%.2f%%, MLL=%.1f\", *L*∞=%.0f, *K*=%.3f\n",
                      scenarios$Exploitation[i] * 100,
                      scenarios$MLL_inches[i],
                      scenarios$Linf[i],
                      scenarios$K[i]))
        }
        cat(sprintf("   YPR=%.4f, SPR=%.4f, B/B0=%.4f, PSD=%.4f, PSD-M=%.4f, QPR=%.4f, MPR=%.4f, TPR=%.4f\n\n",
                    scenarios$YPR_mean[i],
                    scenarios$SPR_mean[i],
                    scenarios$BB0_mean[i],
                    scenarios$PSD_mean[i],
                    scenarios$PSDM_mean[i],
                    scenarios$QPR_mean[i],
                    scenarios$MPR_mean[i],
                    scenarios$TPR_mean[i]))
      }
    }
  }
  output$scenarios_list <- renderUI(tags$pre(ital(paste(capture.output(print_scenarios()), collapse = "\n"))))

  output$compare_ypr <- renderPlotly({
    details <- detailed_results()
    req(nrow(details) > 0)
    p <- ggplot(details, aes(x = Scenario, y = YPR, fill = Scenario)) +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = "YPR Comparison Across Scenarios",
           x = "Scenario", y = "YPR (kg)") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none")
    app_ggplotly(p)
  })

  output$compare_spr <- renderPlotly({
    details <- detailed_results()
    req(nrow(details) > 0)
    p <- ggplot(details, aes(x = Scenario, y = SPR, fill = Scenario)) +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = "SPR Comparison Across Scenarios",
           x = "Scenario", y = "SPR") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none")
    app_ggplotly(p)
  })

  output$compare_psd <- renderPlotly({
    details <- detailed_results()
    req(nrow(details) > 0, any(!is.na(details[["PSD"]])))
    p <- ggplot(details, aes(x = Scenario, y = PSD, fill = Scenario)) +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = "PSD Comparison",
           x = "Scenario", y = "PSD") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none")
    app_ggplotly(p)
  })

  output$compare_psdm <- renderPlotly({
    details <- detailed_results()
    req(nrow(details) > 0)
    p <- ggplot(details, aes(x = Scenario, y = PSDM, fill = Scenario)) +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = "PSD-M Comparison",
           x = "Scenario", y = "PSD-M") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none")
    app_ggplotly(p)
  })

  output$compare_qpr <- renderPlotly({
    details <- detailed_results()
    req(nrow(details) > 0, any(!is.na(details[["QPR"]])))
    p <- ggplot(details, aes(x = Scenario, y = QPR, fill = Scenario)) +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = "Quality Fish per 100 Recruits Comparison",
           x = "Scenario", y = "Quality fish per 100 recruits") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none")
    app_ggplotly(p)
  })

  output$compare_mpr <- renderPlotly({
    details <- detailed_results()
    req(nrow(details) > 0)
    p <- ggplot(details, aes(x = Scenario, y = MPR, fill = Scenario)) +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = "Memorable Fish per 100 Recruits Comparison",
           x = "Scenario", y = "Memorable fish per 100 recruits") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none")
    app_ggplotly(p)
  })

  output$compare_tpr <- renderPlotly({
    details <- detailed_results()
    req(nrow(details) > 0, any(!is.na(details$TPR)))
    p <- ggplot(details, aes(x = Scenario, y = TPR, fill = Scenario)) +
      geom_violin(alpha = 0.7) +
      geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
      stat_summary(fun = mean, geom = "point", color = "red", size = 3) +
      labs(title = "Trophy Fish per 100 Recruits Comparison",
           x = "Scenario", y = "Trophy fish per 100 recruits") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none")
    app_ggplotly(p)
  })

  output$compare_table <- renderTable({
    scenarios <- saved_scenarios()
    req(nrow(scenarios) > 0)
    scenarios %>%
      mutate(Regulation = ifelse(Slot_enabled,
                                 ifelse(Slot_type == "harvest",
                                        paste0("keep ", MLL_inches, "-", Slot_upper_inches, "\""),
                                        paste0("protect ", MLL_inches, "-", Slot_upper_inches, "\"")),
                                 ifelse(Max_enabled %in% TRUE,
                                        paste0(Max_inches, "\" max"),
                                        paste0(MLL_inches, "\" min")))) %>%
      select(Scenario, Exploitation, any_of(c("Release", "Ueff_mean")), Regulation, Linf, K,
             YPR_mean, SPR_mean, BB0_mean, PSD_mean, PSDM_mean, QPR_mean, MPR_mean, TPR_mean,
             any_of(c("Memorable_years", "Trophy_years"))) %>%
      rename(
        `U₀ (%)` = Exploitation,
        any_of(c(`Release (%)` = "Release", `U (%)` = "Ueff_mean")),
        `L∞` = Linf,
        `YPR` = YPR_mean,
        `SPR` = SPR_mean,
        `B/B0` = BB0_mean,
        PSD = PSD_mean,
        `PSD-M` = PSDM_mean,
        QPR = QPR_mean,
        MPR = MPR_mean,
        TPR = TPR_mean,
        any_of(c(`Years open to harvest before memorable` = "Memorable_years",
                 `Years open to harvest before trophy` = "Trophy_years"))
      ) %>%
      mutate(`U₀ (%)` = round(`U₀ (%)` * 100, 1),
             across(any_of("U (%)"), \(x) round(x * 100, 1)),
             YPR = round(YPR, 4),
             SPR = round(SPR, 4),
             `B/B0` = round(`B/B0`, 4),
             PSD = round(PSD, 4),
             `PSD-M` = round(`PSD-M`, 4),
             QPR = round(QPR, 4),
             MPR = round(MPR, 4),
             TPR = round(TPR, 4),
             across(starts_with("Years open"), \(x) round(x, 2)))
  }, digits = 4, striped = TRUE, hover = TRUE, bordered = TRUE, sanitize.colnames.function = ital_cols)

  observeEvent(input$run_yield_curve, {
    withProgress(message = 'Generating yield curve...', value = 0, {
      growth_params <- get_growth_params()
      Amax <- input$amax

      bins          <- make_length_bins(growth_params$Linf)
      length_bins   <- bins$length_bins
      bin_midpoints <- bins$bin_midpoints

      sp_preset <- get_species_preset(input$species)
      fec_exp   <- if (!is.null(sp_preset)) sp_preset$fec_exp else 1.18
      # Data-based ogive width and egg units from the species preset; custom
      # species keep the relative-units defaults.
      fec_args  <- list(
        eggs_per_kg = if (!is.null(sp_preset$eggs_per_kg)) sp_preset$eggs_per_kg else 1,
        female_frac = if (!is.null(sp_preset$female_frac)) sp_preset$female_frac else 1
      )

      gm <- make_growth_matrix(
        Linf = growth_params$Linf, vbk = growth_params$vbk, t0 = growth_params$t0,
        bin_midpoints = bin_midpoints, length_bins = length_bins,
        growth_cv = input$growth_cv, Amax = Amax
      )

      vc <- make_vulnerability_curves(
        bin_midpoints    = bin_midpoints,
        Capsize          = input$capsize,  Harvlim = input$harvlim,
        mat_size         = input$mat_size, memorable_size = input$memorable_size, stock_size = input$stock_size,
        trophy_size      = input$trophy_size,
        quality_size     = input$quality_size,
        wl_a             = input$wl_a,     wl_b    = input$wl_b,
        nat_mort         = input$nat_mort, fec_exp = fec_exp,
        mat_sd           = input$mat_sd, eggs_per_kg = fec_args$eggs_per_kg,
        female_frac      = fec_args$female_frac,
        # Length-inverse natural mortality (Lorenzen 2022), calibrated so
        # unfished stock-size fish average the adult M entered above
        mort_method      = "lorenzen",
        Growth_matrix    = gm$Growth_matrix, recruit_dist = gm$recruit_dist,
        # Preferred length (PSD-P, PPR) and L-infinity and K (length-based
        # indicators of the harvest)
        preferred_size   = input$preferred_size,
        linf             = growth_params$Linf, vbk = growth_params$vbk,
        enable_slot      = isTRUE(input$enable_slot),
        slot_type        = input$slot_type,
        slot_upper       = input$slot_upper,
        enable_max_limit = isTRUE(input$enable_max_limit),
        max_harvest_size = input$max_harvest_size,
        cap_spread       = input$cap_spread / 100,
        dome_start       = if (isTRUE(input$enable_dome)) input$dome_start else NULL,
        dome_half        = if (isTRUE(input$enable_dome)) input$dome_half else NULL
      )

      Ymax_yield <- sim_years()

      curve_results <- run_yield_curve(
        bin_midpoints  = bin_midpoints,    length_bins   = length_bins,
        Growth_matrix  = gm$Growth_matrix, recruit_dist  = gm$recruit_dist,
        Vulcap_bins    = vc$Vulcap_bins,   Vulharv_bins  = vc$Vulharv_bins,
        trophyvul_bins = vc$trophyvul_bins, stockvul_bins = vc$stockvul_bins, Fec_bins     = vc$Fec_bins,
        trophy_bins    = vc$trophy_bins,   quality_bins  = vc$quality_bins,
        Wt_bins        = vc$Wt_bins,       S_bins        = vc$S_bins,
        Amax = Amax, Ymax = Ymax_yield,
        Ro = input$R0, rec_cv = input$rec_cv,
        DisMort = input$dismort, nsim = input$yield_curve_nsim,
        U_values           = seq(0, 1, by = 0.1),
        enable_ddr         = isTRUE(input$enable_ddr),
        steepness          = input$steepness,
        enable_depensation = isTRUE(input$enable_depensation),
        enable_ddg         = isTRUE(input$enable_ddg),
        ddg_tau            = input$ddg_tau,
        mean_length_at_age = gm$mean_length_at_age,
        vbk                = input$vbk,
        release_legal      = input$release_legal / 100,
        release_length     = release_len(),
        sr_model           = input$sr_model,
        rec_rho            = if (identical(input$rec_pattern_type, "ar1")) input$rec_rho else 0,
        rec_pattern        = rec_options(Ymax_yield - min(Ymax_yield, Amax + 20))$rec_pattern,
        progress_fn = function(u_idx, n) incProgress(1/n,
          detail = paste("U₀ =", round(seq(0, 1, by = 0.1)[u_idx], 2)))
      )
      yield_curve_data(curve_results)
    })
  })

  output$msy_plot <- renderPlotly({
    curve_data <- yield_curve_data()
    req(!is.null(curve_data))
    msy <- compute_msy(curve_data)
    msy_value <- msy$total_yield
    u_msy <- msy$U * 100
    curve_data$TotalYield_lower <- curve_data$TotalYield_mean - 1.96 * curve_data$TotalYield_sd
    curve_data$TotalYield_upper <- curve_data$TotalYield_mean + 1.96 * curve_data$TotalYield_sd
    curve_data$Recruit_lower <- curve_data$Recruit_mean - 1.96 * curve_data$Recruit_sd
    curve_data$Recruit_upper <- curve_data$Recruit_mean + 1.96 * curve_data$Recruit_sd
    yield_max <- max(curve_data$TotalYield_upper, na.rm = TRUE) * 1.1
    recruit_max <- max(curve_data$Recruit_upper, na.rm = TRUE) * 1.1
    p <- plot_ly(curve_data) %>%
      add_ribbons(x = ~U * 100, ymin = ~TotalYield_lower, ymax = ~TotalYield_upper,
                  fillcolor = "rgba(70, 130, 180, 0.2)", line = list(color = "transparent"),
                  showlegend = FALSE, name = "Total yield mean ± 1.96 SD") %>%
      add_trace(x = ~U * 100, y = ~TotalYield_mean, type = "scatter", mode = "lines+markers",
                line = list(color = "steelblue", width = 3), marker = list(size = 6),
                name = "Total Yield (kg)", yaxis = "y1") %>%
      add_trace(x = u_msy, y = msy_value, type = "scatter", mode = "markers",
                marker = list(color = "red", size = 12, symbol = "star"),
                name = paste0("MSY = ", round(msy_value, 1), " kg at <i>U</i>₀ = ", round(u_msy, 1), "%"),
                yaxis = "y1") %>%
      add_ribbons(x = ~U * 100, ymin = ~Recruit_lower, ymax = ~Recruit_upper,
                  fillcolor = "rgba(34, 139, 34, 0.2)", line = list(color = "transparent"),
                  showlegend = FALSE, name = "Recruitment mean ± 1.96 SD", yaxis = "y2") %>%
      add_trace(x = ~U * 100, y = ~Recruit_mean, type = "scatter", mode = "lines+markers",
                line = list(color = "forestgreen", width = 3, dash = "dash"),
                marker = list(size = 6), name = "Equilibrium Recruitment", yaxis = "y2") %>%
      layout(
        title = "Maximum Sustainable Yield (MSY) Analysis",
        xaxis = list(title = "Capture rate, <i>U</i>₀ (%)"),
        yaxis = list(title = "Total Yield (kg)", side = "left", showgrid = FALSE,
                     range = c(0, yield_max)),
        yaxis2 = list(title = "Equilibrium Recruitment (number)", side = "right", overlaying = "y", showgrid = FALSE,
                      range = c(0, recruit_max)),
        hovermode = "x unified",
        legend = list(x = 0.7, y = 0.95),
        margin = list(r = 100)
      )
    p
  })

  output$yield_curve_plot <- renderPlotly({
    curve_data <- yield_curve_data()
    req(!is.null(curve_data))
    curve_data$YPR_lower <- pmax(0, curve_data$YPR_mean - 1.96 * curve_data$YPR_sd)
    curve_data$YPR_upper <- curve_data$YPR_mean + 1.96 * curve_data$YPR_sd
    p <- ggplot(curve_data, aes(x = U * 100, y = YPR_mean)) +
      geom_line(color = "steelblue", size = 1.5) +
      geom_ribbon(aes(ymin = YPR_lower, ymax = YPR_upper),
                  alpha = 0.2, fill = "steelblue") +
      geom_point(color = "steelblue", size = 2) +
      labs(title = "Yield Per Recruit vs Capture Rate",
           subtitle = "Shaded band: mean ± 1.96 SD across simulations (bounded where applicable)",
           x = "Capture rate, <i>U</i>₀ (%)",
           y = "YPR (kg)") +
      theme_minimal()
    app_ggplotly(p)
  })

  output$spr_curve_plot <- renderPlotly({
    curve_data <- yield_curve_data()
    req(!is.null(curve_data))
    curve_data$SPR_lower <- pmax(0, curve_data$SPR_mean - 1.96 * curve_data$SPR_sd)
    curve_data$SPR_upper <- curve_data$SPR_mean + 1.96 * curve_data$SPR_sd
    p <- ggplot(curve_data, aes(x = U * 100, y = SPR_mean)) +
      geom_line(color = "darkgreen", size = 1.5) +
      geom_ribbon(aes(ymin = SPR_lower, ymax = SPR_upper),
                  alpha = 0.2, fill = "darkgreen") +
      geom_point(color = "darkgreen", size = 2) +
      geom_hline(yintercept = 0.40, linetype = "dashed", color = "orange", size = 1) +
      geom_hline(yintercept = 0.30, linetype = "dashed", color = "red", size = 1) +
      annotate("text", x = 90, y = 0.42, label = "SPR = 40% (Target)", color = "orange", size = 3) +
      annotate("text", x = 90, y = 0.32, label = "SPR = 30% (Overfishing)", color = "red", size = 3) +
      labs(title = "Spawning Potential Ratio vs Capture Rate",
           subtitle = "Shaded band: mean ± 1.96 SD across simulations (bounded where applicable)",
           x = "Capture rate, <i>U</i>₀ (%)",
           y = "SPR") +
      theme_minimal()
    app_ggplotly(p)
  })

  output$psd_curve_plot <- renderPlotly({
    curve_data <- yield_curve_data()
    req(!is.null(curve_data), any(!is.na(curve_data$PSD_mean)))
    curve_data$PSD_lower <- pmax(0, curve_data$PSD_mean - 1.96 * curve_data$PSD_sd)
    curve_data$PSD_upper <- pmin(1, curve_data$PSD_mean + 1.96 * curve_data$PSD_sd)
    quality_inches <- round(input$quality_size / 25.4, 1)
    p <- ggplot(curve_data, aes(x = U * 100, y = PSD_mean)) +
      geom_line(color = "seagreen", size = 1.5) +
      geom_ribbon(aes(ymin = PSD_lower, ymax = PSD_upper),
                  alpha = 0.2, fill = "seagreen") +
      geom_point(color = "seagreen", size = 2) +
      labs(title = paste0("PSD (quality ≥", quality_inches, "\") vs Capture Rate"),
           subtitle = "Shaded band: mean ± 1.96 SD across simulations (bounded where applicable)",
           x = "Capture rate, <i>U</i>₀ (%)",
           y = "PSD") +
      theme_minimal()
    app_ggplotly(p)
  })

  output$psdm_curve_plot <- renderPlotly({
    curve_data <- yield_curve_data()
    req(!is.null(curve_data))
    curve_data$PSDM_lower <- pmax(0, curve_data$PSDM_mean - 1.96 * curve_data$PSDM_sd)
    curve_data$PSDM_upper <- pmin(1, curve_data$PSDM_mean + 1.96 * curve_data$PSDM_sd)
    memorable_inches <- round(input$memorable_size / 25.4, 1)
    p <- ggplot(curve_data, aes(x = U * 100, y = PSDM_mean)) +
      geom_line(color = "darkorange", size = 1.5) +
      geom_ribbon(aes(ymin = PSDM_lower, ymax = PSDM_upper),
                  alpha = 0.2, fill = "darkorange") +
      geom_point(color = "darkorange", size = 2) +
      labs(title = paste0("PSD-M (memorable ≥", memorable_inches, "\") vs Capture Rate"),
           subtitle = "Shaded band: mean ± 1.96 SD across simulations (bounded where applicable)",
           x = "Capture rate, <i>U</i>₀ (%)",
           y = "PSD-M") +
      theme_minimal()
    app_ggplotly(p)
  })

  output$qpr_curve_plot <- renderPlotly({
    curve_data <- yield_curve_data()
    req(!is.null(curve_data), any(!is.na(curve_data$QPR_mean)))
    curve_data$QPR_lower <- pmax(0, curve_data$QPR_mean - 1.96 * curve_data$QPR_sd)
    curve_data$QPR_upper <- curve_data$QPR_mean + 1.96 * curve_data$QPR_sd
    quality_inches <- round(input$quality_size / 25.4, 1)
    p <- ggplot(curve_data, aes(x = U * 100, y = QPR_mean)) +
      geom_line(color = "mediumseagreen", size = 1.5) +
      geom_ribbon(aes(ymin = QPR_lower, ymax = QPR_upper),
                  alpha = 0.2, fill = "mediumseagreen") +
      geom_point(color = "mediumseagreen", size = 2) +
      labs(title = paste0("Quality Fish per 100 Recruits (quality ≥", quality_inches, "\") vs Capture Rate"),
           subtitle = "Shaded band: mean ± 1.96 SD across simulations (bounded where applicable)",
           x = "Capture rate, <i>U</i>₀ (%)",
           y = "Quality fish per 100 recruits") +
      theme_minimal()
    app_ggplotly(p)
  })

  output$mpr_curve_plot <- renderPlotly({
    curve_data <- yield_curve_data()
    req(!is.null(curve_data))
    curve_data$MPR_lower <- pmax(0, curve_data$MPR_mean - 1.96 * curve_data$MPR_sd)
    curve_data$MPR_upper <- curve_data$MPR_mean + 1.96 * curve_data$MPR_sd
    memorable_inches <- round(input$memorable_size / 25.4, 1)
    p <- ggplot(curve_data, aes(x = U * 100, y = MPR_mean)) +
      geom_line(color = "goldenrod", size = 1.5) +
      geom_ribbon(aes(ymin = MPR_lower, ymax = MPR_upper),
                  alpha = 0.2, fill = "goldenrod") +
      geom_point(color = "goldenrod", size = 2) +
      labs(title = paste0("Memorable Fish per 100 Recruits (memorable ≥", memorable_inches, "\") vs Capture Rate"),
           subtitle = "Shaded band: mean ± 1.96 SD across simulations (bounded where applicable)",
           x = "Capture rate, <i>U</i>₀ (%)",
           y = "Memorable fish per 100 recruits") +
      theme_minimal()
    app_ggplotly(p)
  })

  output$tpr_curve_plot <- renderPlotly({
    curve_data <- yield_curve_data()
    req(!is.null(curve_data), any(!is.na(curve_data$TPR_mean)))
    curve_data$TPR_lower <- pmax(0, curve_data$TPR_mean - 1.96 * curve_data$TPR_sd)
    curve_data$TPR_upper <- curve_data$TPR_mean + 1.96 * curve_data$TPR_sd
    trophy_inches <- round(input$trophy_size / 25.4, 1)
    p <- ggplot(curve_data, aes(x = U * 100, y = TPR_mean)) +
      geom_line(color = "sienna", size = 1.5) +
      geom_ribbon(aes(ymin = TPR_lower, ymax = TPR_upper),
                  alpha = 0.2, fill = "sienna") +
      geom_point(color = "sienna", size = 2) +
      labs(title = paste0("Trophy Fish per 100 Recruits (trophy ≥", trophy_inches, "\") vs Capture Rate"),
           subtitle = "Shaded band: mean ± 1.96 SD across simulations (bounded where applicable)",
           x = "Capture rate, <i>U</i>₀ (%)",
           y = "Trophy fish per 100 recruits") +
      theme_minimal()
    app_ggplotly(p)
  })

  # Per Recruit tab: profiles by age and length, fish reaching lengths of
  # interest, and the FAMS mortality conversions
  observeEvent(input$run_profile, {
    a <- det_args(current_parts())
    lens <- c(Stock = input$stock_size, Quality = input$quality_size, Memorable = input$memorable_size,
              Trophy = input$trophy_size, `Minimum length` = input$harvlim)
    a0 <- a; a0$U <- 0
    reach <- data.frame(`Length category` = names(lens), `Length (mm)` = unname(lens),
                        Unfished = 100 * length_reach(a0, lens)$n_reach,
                        `At the current U` = 100 * length_reach(a, lens)$n_reach,
                        `Years open to harvest before reaching it` = harvest_exposure(a, lens)$years,
                        check.names = FALSE)
    # FAMS cf is the exploitation rate U = U₀ x (1 - release); when only big
    # fish are released, the rate over all legal fish in a deterministic run
    r_rel <- if (is.null(input$release_legal)) 0 else input$release_legal / 100
    who   <- if (is.null(input$release_who)) "all" else input$release_who
    u_fams <- if (r_rel <= 0 || identical(who, "all")) input$exploitation * (1 - r_rel) else
      tryCatch(do.call(run_population_simulation, a)$sim_df$Ueff[1], error = function(e) NA_real_)
    fams <- tryCatch(rbind(
      cbind(Fishery = "Type 1 (regSim)", fams_mortality(u_fams, input$nat_mort, type = 1)),
      cbind(Fishery = "Type 2 (rFAMS yield per recruit)",
            fams_mortality(u_fams, input$nat_mort, type = 2))),
      error = function(e) data.frame(Note = conditionMessage(e)))
    profile_data(list(prof = per_recruit_profile(a), reach = reach, fams = fams))
  })
  profile_plot <- function(d, x, xlab, title) {
    lev  <- c("Fish", "Biomass (kg)", "Fish harvested", "Yield (kg)")
    long <- data.frame(x = rep(d[[x]], 4), metric = factor(rep(lev, each = nrow(d)), lev),
                       value = 100 * c(d$N, d$biomass, d$harvest, d$yield))
    p <- ggplot(long, aes(x, value)) +
      geom_col(fill = "steelblue") +
      facet_wrap(~ metric, scales = "free_y", nrow = 1) +
      labs(title = title, x = xlab, y = "Per 100 recruits") +
      theme_minimal()
    plotly::ggplotly(p)
  }
  output$profile_age <- renderPlotly({
    d <- profile_data(); req(d)
    profile_plot(d$prof$by_age, "age", "Age (years)", "Per 100 recruits by age, at the start of each year")
  })
  output$profile_length <- renderPlotly({
    d <- profile_data(); req(d)
    b <- d$prof$by_length
    b <- b[b$length <= max(b$length[b$N * 100 >= 0.01]) + 10, ]
    profile_plot(b, "length", "Total length (mm, bin midpoint)", "Per 100 recruits by length")
  })
  output$reach_table <- renderTable({
    d <- profile_data(); req(d)
    d$reach
  }, digits = 3, striped = TRUE, bordered = TRUE, sanitize.colnames.function = ital_cols)
  output$fams_table <- renderTable({
    d <- profile_data(); req(d)
    d$fams
  }, digits = 3, striped = TRUE, bordered = TRUE, sanitize.colnames.function = ital_cols)

  # Length Limits tab: deterministic grid over minimum length and U
  observeEvent(input$linf, {
    req(input$linf)
    updateNumericInput(session, "grid_L_hi", value = 10 * floor(0.9 * input$linf / 10))
  })
  observeEvent(input$run_grid, {
    lim <- c(input$grid_L_lo, input$grid_L_hi, input$grid_L_by)
    if (length(lim) != 3 || any(!is.finite(lim)) || lim[3] <= 0 || lim[2] <= lim[1]) {
      showNotification("Set the shortest limit below the longest and a step above 0.", type = "error")
      return()
    }
    lens <- seq(lim[1], lim[2], by = lim[3])
    if (length(lens) < 2 || length(lens) > 100) {
      showNotification("Choose 2 to 100 limits (check the shortest, longest, and step).", type = "error")
      return()
    }
    Us <- seq(0, 1, by = 0.05)
    withProgress(message = "Running length-limit grid...", value = 0, {
      parts   <- NULL
      harvest <- vector("list", length(lens))
      for (i in seq_along(lens)) {
        parts <- current_parts(Harvlim = lens[i], slot = FALSE, max_limit = FALSE, base = parts)
        harvest[[i]] <- parts$vc$Vulharv_bins
      }
      grid_data(equilibrium_grid(det_args(parts), lens, harvest, Us, progress_fn = function(i, n)
        incProgress(1 / n, detail = paste(lens[i], "mm"))))
    })
  })
  output$grid_plot <- renderPlotly({
    g <- grid_data(); req(g)
    m <- input$grid_metric
    req(any(is.finite(g[[m]])))
    lab <- c(SPR = "SPR", YPR = "YPR (kg)", BB0 = "B/B0", MPR = "Memorable per 100 recruits",
             TPR = "Trophy per 100 recruits", PSD = "PSD")[[m]]
    plot_ly() %>%
      add_trace(x = g$U * 100, y = g$min_length, z = g[[m]], type = "contour", colorscale = "Viridis",
                contours = list(showlabels = TRUE, labelfont = list(color = "white", size = 12)),
                colorbar = list(title = lab), name = lab) %>%
      add_trace(x = g$U * 100, y = g$min_length, z = g$SPR, type = "contour", showscale = FALSE,
                contours = list(start = 0.3, end = 0.3, size = 1, coloring = "none"),
                line = list(color = "black", width = 3), name = "SPR = 30%", hoverinfo = "skip") %>%
      layout(title = paste(lab, "by minimum length limit and capture rate"),
             xaxis = list(title = "Capture rate, <i>U</i>₀ (%)"),
             yaxis = list(title = "Minimum length limit (mm)"))
  })

  output$download_results <- downloadHandler(
    filename = function() {
      paste0("ypr_simulation_", Sys.Date(), ".csv")
    },
    content = function(file) {
      req(sim_results())
      # RSD-X needs a length the app doesn't ask for, so it is left out
      d <- sim_results()
      write.csv(d[setdiff(names(d), c("RSDX", "CV_RSDX"))], file, row.names = FALSE)
    }
  )

  output$download_comparison <- downloadHandler(
    filename = function() {
      paste0("ypr_comparison_", Sys.Date(), ".csv")
    },
    content = function(file) {
      scenarios <- saved_scenarios()
      req(nrow(scenarios) > 0)
      write.csv(scenarios, file, row.names = FALSE)
    }
  )
}

# Run the application
shinyApp(ui = ui, server = server)
