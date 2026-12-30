Miller_2016_imipramine <- function() {
  description <- paste(
    "Ecotoxicology (freshwater amphipod, Gammarus pulex). OECD 305",
    "one-compartment toxicokinetic bioconcentration model of imipramine in",
    "G. pulex exposed to a nominal 1 ug/L in artificial freshwater for a 48 h",
    "uptake phase followed by a 48 h depuration phase in clean water (Miller",
    "2016, simultaneous curve-fitting method). dCorg/dt = k1 * Cwater - k2 *",
    "Corg, where Corg is the whole-body concentration and Cwater the water",
    "concentration (Eq. 1); the reported kinetic bioconcentration factor is",
    "BCF = k1 / k2 = 212 L/kg (Table 1), the highest of the eight compounds.",
    "The water concentration and the end of the uptake phase are",
    "exposure-scenario inputs, not estimates. Fitted by least squares to the",
    "mean concentration at each sampling time; no between-animal variability or",
    "residual error was reported."
  )
  reference <- paste(
    "Miller TH, McEneff GL, Stott LC, Owen SF, Bury NR, Barron LP. Assessing",
    "the reliability of uptake and elimination kinetics modelling approaches",
    "for estimating bioconcentration factors in the freshwater invertebrate,",
    "Gammarus pulex. Sci Total Environ. 2016;547:396-404.",
    "doi:10.1016/j.scitotenv.2015.12.145."
  )
  vignette <- "Miller_2016_gammarus_bioconcentration"
  paper_specific_parameters <- c("cwater_depur", "cwater_uptake")
  units <- list(
    time = "day",
    dosing = "none (exposure enters through the water-concentration inputs)",
    concentration = "ug/kg"
  )

  # There is no dose: the compound enters through the water-concentration
  # inputs cwater_uptake / cwater_depur, and central(0) is 0 (organisms start
  # free of the test compound). The model has no dosing compartment.
  dosing <- character(0)

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "imipramine",
      units = "ug/kg (whole-body wet weight concentration)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "freshwater amphipod (Gammarus pulex, adult, > 5 mg wet weight)",
    n_subjects = 33,
    n_studies = 1,
    disease_state = "none (aqueous pharmaceutical exposure experiment)",
    dose_range = paste(
      "Static waterborne exposure at a nominal 1 ug/L in artificial freshwater;",
      "48 h uptake then 48 h depuration in clean water"
    ),
    regions = "United Kingdom (laboratory study; G. pulex from the River Cray, London)",
    notes = paste(
      "Miller 2016, toxicokinetic exposure at 15 C, pH 8.2. Thirty-three",
      "organisms per compound, sampled n = 3 per time at 2, 5, 18, 24 and 48 h",
      "in each of the uptake and depuration phases. 3H-imipramine quantified by",
      "liquid scintillation counting. k1 and k2 were estimated simultaneously by",
      "Levenberg-Marquardt curve fitting (Minitab) on the mean concentration at",
      "each time (OECD 305 simultaneous method). Water imipramine fell about 52%",
      "over 48 h (27% within 2 h, partly sorption), the largest departure from",
      "the constant-Cwater assumption of any compound in the study."
    )
  )

  ini({
    # Exposure-scenario inputs (Methods and Table 1). Measured / design
    # quantities held fixed; override them to simulate another exposure.
    cwater_uptake <- fixed(1)
    label("Water concentration during the uptake phase, Cwater (ug/L)") # Toxicokinetic exposure: nominal 1 ug/L
    cwater_depur <- fixed(0)
    label("Water concentration during the depuration phase (ug/L)") # organisms moved to clean artificial freshwater
    tdepur <- fixed(2)
    label("Time of transfer to clean water, te (day)") # 48 h uptake phase

    lkassim <- log(1.408)
    label("Uptake rate constant, k1 (L/kg/day)") # Table 1, simultaneous method: k1 = 1.408 (SE 0.205)
    lkel <- log(0.007)
    label("Elimination rate constant, k2 (1/day)") # Table 1, simultaneous method: k2 = 0.007 (SE 0.004); reported BCF 212 implies k2 ~ 0.00664 before rounding
    addSd <- fixed(0)
    label("Additive residual SD; not reported, least-squares fit to means (ug/kg)") # not reported in Miller 2016
  })
  model({
    kassim <- exp(lkassim)
    kel <- exp(lkel)

    # Eq. 1: the water concentration steps to the depuration value when the
    # organisms are moved to clean water at te.
    cwater <- cwater_uptake
    if (t > tdepur) {
      cwater <- cwater_depur
    }

    # The state is the whole-body concentration Corganism (ug/kg wet weight),
    # starting from 0 (organisms free of the test compound before exposure).
    central(0) <- 0
    d/dt(central) <- kassim * cwater - kel * central

    Cc <- central
    Cc ~ add(addSd)
  })
}
