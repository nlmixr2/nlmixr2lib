Zmudzki_2017_copper_nc_nm <- function() {
  description <- paste(
    "Ecotoxicology (flour beetle, Tribolium castaneum, adult male).",
    "One-compartment, two-phase, four-stage toxicokinetic model of copper (Cu)",
    "in after-migration lines with no migrants (NM), reared in the",
    "non-contaminated selection environment (Zmudzki 2017, Table 1).",
    "dCI/dt = kA * CE - kE * CI, where CI is the whole-body Cu concentration",
    "(mg/kg) and CE the Cu concentration in the medium. kA and kE are estimated",
    "separately for each of four stages: stage 1 accumulation, stage 2",
    "depuration and stage 3 stabilization within the 28-day intoxication phase",
    "(CE = 2000 mg/kg), then stage 4 elimination on clean medium",
    "(CE = 4.95 mg/kg); the rate constants step at two subjectively demarcated",
    "breakpoints and, with CE, at transfer to clean medium on day 28",
    "(Eqs. 1-2). Fitted by least squares to the geometric-mean concentration at",
    "each sampling time; no between-animal variability or residual error was",
    "reported. The accumulation rate constants are entered at 1000x the value",
    "printed in Table 1, a unit correction needed for Eq. 1 with CE in mg/kg to",
    "reproduce the published Figure 2 (see the vignette)."
  )
  reference <- paste(
    "Zmudzki S, Hamda NT, Gibas-Tybur P. A new TK model approach to assess the",
    "effect of migration on copper toxicokinetics in inbred populations of the",
    "flour beetle, Tribolium castaneum. Bull Environ Contam Toxicol.",
    "2017;99(1):9-16. doi:10.1007/s00128-017-2093-7."
  )
  vignette <- "Zmudzki_2017_copper_migration"
  units <- list(
    time = "day",
    dosing = "none (exposure enters through the medium-concentration inputs)",
    concentration = "mg/kg"
  )

  # There is no dose: Cu enters through the medium-concentration inputs
  # cfood_uptake / cfood_depur, and central(0) is the body Cu concentration
  # measured at the start of the experiment. The model has no dosing
  # compartment.
  dosing <- character(0)

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "copper",
      units = "mg/kg (whole-body dry weight concentration)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "flour beetle (Tribolium castaneum, adult male)",
    n_subjects = 105,
    n_studies = 1,
    disease_state = "none (dietary copper exposure experiment)",
    dose_range = paste(
      "Flour medium spiked with Cu at a nominal 2000 mg/kg (measured 2055.19",
      "+/- 4.89 mg/kg) for a 28-day intoxication phase, then control medium",
      "(measured 4.95 +/- 0.11 mg/kg) for a 12-day elimination phase"
    ),
    regions = "Poland (laboratory study)",
    notes = paste(
      "After-migration line NM (no migrants), non-contaminated selection",
      "environment; F1 progeny of lines selected for 25 generations on",
      "non-contaminated medium. 105 males sampled per treatment, three",
      "individuals per time point, gut voided 24 h before analysis. Cu measured",
      "by the Bednarska-Stepien (2015) method. Sampling days from the start of",
      "the intoxication phase: 0, 0.5, 1, 1.5, 2, 4, 6, 8, 12, 16, 20, 24, 28",
      "(intoxication) and 28.5, 29, 29.5, 30, 32, 34, 36, 40 (elimination);",
      "day 40 was excluded from fitting as an analytical outlier. Fitted to the",
      "geometric-mean concentration at each time in MATLAB R2012b."
    )
  )

  ini({
    # Exposure-scenario inputs (Materials and Methods). Measured medium Cu
    # concentrations, held fixed; override to simulate another exposure.
    cfood_uptake <- fixed(2000)
    label("Cu concentration in the medium during the intoxication phase, CE; per kg dry weight (mg/kg)") # Methods: nominal 2000 mg/kg (measured 2055.19)
    cfood_depur <- fixed(4.95)
    label("Cu concentration in the control medium during the elimination phase, CE; per kg dry weight (mg/kg)") # Methods: control medium 4.95 mg/kg
    tdepur <- fixed(28)
    label("Time of transfer to control medium, end of the intoxication phase (day)") # Methods: 28-day intoxication phase

    # Breakpoints and initial concentration are not tabulated; read from
    # Figure 2 (breakpoints at exact sampling days, C0 the t0 point). C0 uses
    # the non-contaminated-environment baseline (the Fig. 2 NM panel duplicates
    # the IM50 panel, so NM's own t0 point is not shown).
    lc0 <- fixed(log(22))
    label("Whole-body Cu concentration at the start of exposure, C0 (mg/kg)") # Fig 2, t0 (non-contaminated baseline); not tabulated
    tkchange <- fixed(4)
    label("Breakpoint t1, stage 1 accumulation to stage 2 depuration (day)") # Fig 2 NM: first breakpoint at day 4
    tkchange_stabilization <- fixed(8)
    label("Breakpoint t2, stage 2 depuration to stage 3 stabilization (day)") # Fig 2 NM: second breakpoint at day 8

    # Table 1, NM column. ka entered at 1000x the printed value (unit
    # correction for Eq. 1 with CE in mg/kg; see vignette Errata); ke as
    # printed.
    lkassim <- log(1.439e-5 * 1000)
    label("Assimilation rate constant, stage 1 accumulation, kA1 (1/day)") # Table 1 NM ka1 = 1.439e-5; x1000 unit correction
    lkel <- log(1.146e-5)
    label("Elimination rate constant, stage 1 accumulation, kE1 (1/day)") # Table 1 NM ke1 = 1.146e-5
    lkassim_late <- log(5.792e-6 * 1000)
    label("Assimilation rate constant, stage 2 depuration, kA2 (1/day)") # Table 1 NM ka2 = 5.792e-6; x1000 unit correction
    lkel_late <- log(0.297)
    label("Elimination rate constant, stage 2 depuration, kE2 (1/day)") # Table 1 NM ke2 = 0.297
    lkassim_stabilization <- log(1.343e-5 * 1000)
    label("Assimilation rate constant, stage 3 stabilization, kA3 (1/day)") # Table 1 NM ka3 = 1.343e-5; x1000 unit correction
    lkel_stabilization <- log(0.309)
    label("Elimination rate constant, stage 3 stabilization, kE3 (1/day)") # Table 1 NM ke3 = 0.309
    lkassim_depur <- log(8.157e-4 * 1000)
    label("Assimilation rate constant, stage 4 elimination, kA4 (1/day)") # Table 1 NM ka4 = 8.157e-4; x1000 unit correction
    lkel_depur <- log(0.122)
    label("Elimination rate constant, stage 4 elimination, kE4 (1/day)") # Table 1 NM ke4 = 0.122

    addSd <- fixed(0)
    label("Additive residual SD; not reported, least-squares fit to geometric means (mg/kg)") # not reported in Zmudzki 2017
  })
  model({
    kassim <- exp(lkassim)
    kel <- exp(lkel)
    kassim_late <- exp(lkassim_late)
    kel_late <- exp(lkel_late)
    kassim_stab <- exp(lkassim_stabilization)
    kel_stab <- exp(lkel_stabilization)
    kassim_depur <- exp(lkassim_depur)
    kel_depur <- exp(lkel_depur)
    c0 <- exp(lc0)

    # Eq. 1 integrated stage by stage (the closed form is Eq. 2). Within each
    # stage the state follows d/dt(central) <- kassim_t * cfood - kel_t *
    # central; the rate constants step at the two intoxication-phase
    # breakpoints and again, with the medium concentration, at transfer to
    # clean medium (tdepur).
    cfood <- cfood_uptake
    kassim_t <- kassim
    kel_t <- kel
    if (t > tkchange) {
      kassim_t <- kassim_late
      kel_t <- kel_late
    }
    if (t > tkchange_stabilization) {
      kassim_t <- kassim_stab
      kel_t <- kel_stab
    }
    if (t > tdepur) {
      cfood <- cfood_depur
      kassim_t <- kassim_depur
      kel_t <- kel_depur
    }

    # The state is the whole-body Cu concentration CI (mg/kg), starting from
    # the measured pre-exposure concentration C0.
    central(0) <- c0
    d/dt(central) <- kassim_t * cfood - kel_t * central

    Cc <- central
    Cc ~ add(addSd)
  })
}
