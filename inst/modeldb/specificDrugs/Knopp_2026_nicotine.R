Knopp_2026_nicotine <- function() {
  description <- "In vitro-in vivo buccal absorption model for plasma nicotine from oral nicotine pouches (ONPs). One-compartment disposition with the elimination half-life (2.0 h) and apparent volume of distribution (2.0 L/kg) fixed from the nicotine literature; the in vitro nicotine dissolution profile is dosed into the central compartment and the buccal/saliva pH drives the fraction absorbed through a four-parameter logistic sigmoid of pH, applied as bioavailability. Deterministic typical-value prediction model: the source reports no between-subject variability and no residual-error model."
  reference <- paste(
    "Knopp MM, Jorgensen JR, Li X, Zhuang S, Rensch J, Edmiston J, Aldeek F (2026).",
    "Development of a model to predict nicotine pharmacokinetics from oral nicotine pouches.",
    "Sci Rep 16:25582. doi:10.1038/s41598-026-53537-w. PMCID PMC13478309.",
    "Structural convolution Eq. 1 and the pH-dependent fraction-absorbed Eq. 2;",
    "in vitro dissolution and dynamic pH inputs from Figure 1; clinical validation in Table 1",
    "and Supplementary Tables S1-S3.",
    sep = " "
  )
  vignette <- "Knopp_2026_nicotine"
  units <- list(time = "min", dosing = "ug", concentration = "ng/mL")

  # Dissolved nicotine is dosed into the central compartment; the pH-dependent
  # fraction absorbed f(central) sends only the absorbed fraction to plasma.
  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Scales the apparent volume of distribution linearly (Vd = 2.0 L/kg * WT). The authors used the study-average participant weight, which the paper does not report; 70 kg is assumed in the validation vignette.",
      source_name = "WT"
    ),
    PH_BUCCAL = list(
      description = "pH at the buccal absorption site, measured in saliva (the artificial-saliva dissolution medium).",
      units = "pH units",
      type = "continuous",
      reference_category = NULL,
      notes = "Single-paper covariate column (not a shared register entry): the buccal-site pH is measured in the artificial-saliva dissolution medium (Fig. 1B dynamic pH profiles) and taken to represent the in vivo buccal/saliva pH during pouch use. Drives the fraction absorbed through the Eq. 2 sigmoid; supply one value per dissolution interval and interpolate last-observation-carried-forward. The 'buccal' site word is the registered place word (a_buccal).",
      source_name = "pH"
    )
  )

  compartmentData <- list(
    central = list(analyte = "nicotine", units = "ug", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 34L,
    n_studies = 1L,
    age_range = "21-45 years",
    age_median = "33.8 years (mean)",
    sex_female_pct = 38,
    race_ethnicity = c(White = 79, Other = 21),
    disease_state = "healthy adult exclusive smokers of combustible cigarettes (>= 10 cigarettes/day)",
    dose_range = "single 30-min use of one oral nicotine pouch: ZYN Cool Mint 6 mg, DRYFT Spearmint 7 mg, or VELO Mint 4 mg",
    regions = "United States",
    notes = "Randomized 7-way crossover (7x7 Latin square); 34 randomized, 25 completed all procedures. Controlled 30-min single-pouch PK session after overnight abstinence, nicotine sampled 5 min before and 5-120 min after placement. Baseline-adjusted plasma nicotine. See Results 'Clinical study' and Table 1."
  )

  paper_specific_parameters <- c("fa0", "faspan", "fapHslope", "fapH50")

  ini({
    lthalf <- fixed(log(120)); label("Elimination half-life (min)") # Eq.1 / Table 1 'T1/2: 2.0 h' = 120 min (refs 25-28; T1/2 estimated from the clinical study was also ~2 h)
    lvc <- fixed(log(2.0)); label("Apparent volume of distribution per kg body weight (L/kg)") # Eq.1 / Table 1 'Vd: 2.0 L/kg' (refs 25-28)
    fa0 <- fixed(0.23); label("Lower asymptote of the fraction absorbed (fraction)") # Eq.2 '0.23'
    faspan <- fixed(0.77); label("Span of the fraction absorbed between the asymptotes (fraction)") # Eq.2 '0.77'
    fapHslope <- fixed(4.1); label("Logistic slope of the fraction absorbed on buccal pH (unitless)") # Eq.2 '4.1' (per pH unit; pH is dimensionless)
    fapH50 <- fixed(7.8); label("Buccal pH at the half-maximal fraction absorbed (unitless)") # Eq.2 '7.8' (pH value, ~ nicotine pKa 7.7-7.9)
  })

  model({
    thalf <- exp(lthalf)
    kel <- log(2) / thalf
    vc <- exp(lvc) * WT
    # pH-dependent buccal fraction absorbed (Eq. 2), applied as the bioavailability
    # of the dissolved-nicotine dose entering the central compartment. Nicotine is a
    # weak base (pKa ~7.8): as saliva pH rises the unionised fraction and buccal
    # permeability rise, so more of the dissolved dose is absorbed.
    fa <- fa0 + faspan / (1 + exp(-fapHslope * (PH_BUCCAL - fapH50)))
    f(central) <- fa
    d/dt(central) <- -kel * central
    Cc <- central / vc
  })
}
