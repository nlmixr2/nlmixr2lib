Yang_2022_omadacycline_oral <- function() {
  description <- paste(
    "Two-compartment pharmacokinetic model of oral omadacycline (fasted",
    "tablets) in healthy Chinese adults (Yang 2022), with two parallel",
    "first-order absorption compartments that explain the double-peak",
    "profile: a fraction P1 of the dose is absorbed slowly from the first",
    "compartment from the time of dosing and the rest is absorbed rapidly",
    "from the second after a lag time. Clearances and volumes are apparent",
    "(CL/F, V1/F, CL2/F, V2/F). Yang 2022 fitted every subject individually in",
    "Phoenix WinNonlin (no population model) and reported the arithmetic mean",
    "of the individual estimates separately for the 150 mg (n = 8), 300 mg",
    "(n = 6) and 450 mg (n = 6) single-dose groups; DOSE_LOW selects the",
    "150 mg set, DOSE_HIGH the 450 mg set, and the 300 mg clinical",
    "maintenance-dose set is the reference. The model carries no",
    "between-subject variability (the authors did not assess it) and the",
    "residual error, which was not reported, is fixed at zero. Doses are mg",
    "and concentrations ug/mL; each dose is given as two records of the full",
    "amount, one into depot and one into depot2. The intravenous",
    "three-compartment model is Yang_2022_omadacycline_iv."
  )
  reference <- paste(
    "Yang X, Wu J, Liu Y, Wu H, Cao G, Guo B, Zhang J, Yu J, Chen Y, Wang J,",
    "Fan Y, Yang M, Lin W, Zhang J (2022). Pharmacokinetics, Safety and",
    "Pharmacokinetics/Pharmacodynamics Analysis of Omadacycline in Chinese",
    "Healthy Subjects. Front Pharmacol 13:869237.",
    "doi:10.3389/fphar.2022.869237"
  )
  vignette <- "Yang_2022_omadacycline"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # Both absorption compartments receive a dose record carrying the FULL
  # dose; f(depot) and f(depot2) split it into P1 and 1 - P1. Declared
  # explicitly because the auto-detection only recognises `depot` and
  # `central`.
  dosing <- c("depot", "depot2")

  paper_specific_parameters <- c(
    "ltlag2_highdose",
    "ltlag2_lowdose"
  )

  compartmentData <- list(
    depot = list(analyte = "omadacycline", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "omadacycline", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "omadacycline", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "omadacycline", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    DOSE_LOW = list(
      description = "Dose group: 1 = 150 mg oral omadacycline group, 0 = the 300 mg or 450 mg group.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (300 mg group when DOSE_HIGH is also 0)",
      notes = paste(
        "Time-fixed per subject. Yang 2022 fitted every subject individually",
        "and summarised the estimates separately for each oral dose group",
        "(Table 2). DOSE_LOW = 1 selects the 150 mg column of Table 2.",
        "DOSE_LOW and DOSE_HIGH must not both be 1. With both 0 the 300 mg",
        "(clinical maintenance dose) column applies. Oral exposure was less",
        "than dose-proportional (Table 1; absolute bioavailability 62.3, 57.2",
        "and 42.0 percent), so the three sets genuinely differ; the indicators",
        "select a studied group's parameter set and the model does not",
        "interpolate between groups."
      ),
      source_name = "Dose group (Table 2 column label: 150 mg)"
    ),
    DOSE_HIGH = list(
      description = "Dose group: 1 = 450 mg oral omadacycline group, 0 = the 150 mg or 300 mg group.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (300 mg group when DOSE_LOW is also 0)",
      notes = paste(
        "Time-fixed per subject. DOSE_HIGH = 1 selects the 450 mg column of",
        "Yang 2022 Table 2 (the highest oral dose studied). See DOSE_LOW for",
        "the three-level coding."
      ),
      source_name = "Dose group (Table 2 column label: 450 mg)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "18-45 years (inclusion criterion)",
    age_mean = "28.6 +/- 7.0 (150 mg), 30.5 +/- 2.5 (300 mg) and 28.3 +/- 4.0 (450 mg) years",
    weight_mean = "63.6 +/- 9.1 (150 mg), 60.8 +/- 9.0 (300 mg) and 60.6 +/- 9.7 (450 mg) kg",
    bmi_range = "18-26 kg/m^2 (inclusion criterion)",
    sex_female_pct = 50,
    race_ethnicity = c(Asian = 100),
    disease_state = "healthy volunteers",
    dose_range = paste(
      "Single oral doses of 150, 300 or 450 mg omadacycline tablets (150 mg",
      "tablets) after a fast of at least 10 h; the 300 mg group then received",
      "300 mg once daily for 7 days."
    ),
    regions = "China (Huashan Hospital, Fudan University, Shanghai)",
    notes = paste(
      "Randomised, double-blind, placebo-controlled, dose-escalation phase I",
      "study (CTR20190089); 10 subjects per group (drug:placebo 4:1). Two",
      "subjects each in the 300 mg and 450 mg groups vomited within 1 h of",
      "dosing and were excluded from the PK analysis, leaving 8 / 6 / 6",
      "subjects. Demographics in Supplementary Table S1. Plasma was sampled to",
      "96 h and quantified by UPLC-MS/MS (LLOQ 0.0200 mg/L; BQL samples",
      "excluded)."
    )
  )

  ini({
    # Table 2, oral columns: arithmetic mean (CV%) of the individual
    # two-compartment, two-absorption-compartment Phoenix WinNonlin fits
    # (n = 8 / 6 / 6). The CV% is the spread of the individual estimates, not
    # a population variance. Table 2 footnote: the oral V1, V2, CL and CL2
    # are V1/F, V2/F, CL/F and CL2/F. Paper V1 / V2 -> vc / vp; CL / CL2 ->
    # cl / q. Paper ka1 (first absorption compartment, no lag) is the slower
    # rate and ka2 (second compartment, lagged) the faster in every group, so
    # ka1 -> ka_slow and ka2 -> ka_fast; P1 (fraction of the dose in the
    # first compartment) -> frel.
    lcl <- fixed(log(15.2)); label("Apparent clearance CL/F, 300 mg group (L/h)") # Table 2 oral 300 mg: CL = 15.2 (20.7) L/h
    lcl_lowdose <- fixed(log(14.5)); label("Apparent clearance CL/F, 150 mg group (L/h)") # Table 2 oral 150 mg: CL = 14.5 (17.3) L/h
    lcl_highdose <- fixed(log(20.2)); label("Apparent clearance CL/F, 450 mg group (L/h)") # Table 2 oral 450 mg: CL = 20.2 (11.7) L/h

    lvc <- fixed(log(103)); label("Apparent central volume V1/F, 300 mg group (L)") # Table 2 oral 300 mg: V1 = 103 (17.0) L
    lvc_lowdose <- fixed(log(110)); label("Apparent central volume V1/F, 150 mg group (L)") # Table 2 oral 150 mg: V1 = 110 (54.6) L
    lvc_highdose <- fixed(log(146)); label("Apparent central volume V1/F, 450 mg group (L)") # Table 2 oral 450 mg: V1 = 146 (28.2) L

    lq <- fixed(log(34.2)); label("Apparent intercompartmental clearance CL2/F, 300 mg group (L/h)") # Table 2 oral 300 mg: CL2 = 34.2 (23.8) L/h
    lq_lowdose <- fixed(log(38.8)); label("Apparent intercompartmental clearance CL2/F, 150 mg group (L/h)") # Table 2 oral 150 mg: CL2 = 38.8 (39.7) L/h
    lq_highdose <- fixed(log(41.5)); label("Apparent intercompartmental clearance CL2/F, 450 mg group (L/h)") # Table 2 oral 450 mg: CL2 = 41.5 (38.2) L/h

    lvp <- fixed(log(244)); label("Apparent peripheral volume V2/F, 300 mg group (L)") # Table 2 oral 300 mg: V2 = 244 (30.1) L
    lvp_lowdose <- fixed(log(215)); label("Apparent peripheral volume V2/F, 150 mg group (L)") # Table 2 oral 150 mg: V2 = 215 (28.4) L
    lvp_highdose <- fixed(log(281)); label("Apparent peripheral volume V2/F, 450 mg group (L)") # Table 2 oral 450 mg: V2 = 281 (24.2) L

    lka_slow <- fixed(log(0.342)); label("Absorption rate constant ka1 of the first (slow, unlagged) compartment, 300 mg group (1/h)") # Table 2 oral 300 mg: ka1 = 0.342 (57.2) 1/h
    lka_slow_lowdose <- fixed(log(0.967)); label("Absorption rate constant ka1 of the first (slow, unlagged) compartment, 150 mg group (1/h)") # Table 2 oral 150 mg: ka1 = 0.967 (63.8) 1/h
    lka_slow_highdose <- fixed(log(1.09)); label("Absorption rate constant ka1 of the first (slow, unlagged) compartment, 450 mg group (1/h)") # Table 2 oral 450 mg: ka1 = 1.09 (98.5) 1/h

    lka_fast <- fixed(log(4.58)); label("Absorption rate constant ka2 of the second (fast, lagged) compartment, 300 mg group (1/h)") # Table 2 oral 300 mg: ka2 = 4.58 (72.1) 1/h
    lka_fast_lowdose <- fixed(log(1.95)); label("Absorption rate constant ka2 of the second (fast, lagged) compartment, 150 mg group (1/h)") # Table 2 oral 150 mg: ka2 = 1.95 (117.8) 1/h
    lka_fast_highdose <- fixed(log(2.29)); label("Absorption rate constant ka2 of the second (fast, lagged) compartment, 450 mg group (1/h)") # Table 2 oral 450 mg: ka2 = 2.29 (123.8) 1/h

    logitfrel <- fixed(log(0.786 / (1 - 0.786))); label("Logit of the dose fraction P1 in the first (slow) absorption compartment, 300 mg group (unitless)") # Table 2 oral 300 mg: P1 = 0.786 (10.8)
    logitfrel_lowdose <- fixed(log(0.581 / (1 - 0.581))); label("Logit of the dose fraction P1 in the first (slow) absorption compartment, 150 mg group (unitless)") # Table 2 oral 150 mg: P1 = 0.581 (35.8)
    logitfrel_highdose <- fixed(log(0.657 / (1 - 0.657))); label("Logit of the dose fraction P1 in the first (slow) absorption compartment, 450 mg group (unitless)") # Table 2 oral 450 mg: P1 = 0.657 (32.5)

    ltlag2 <- fixed(log(1.85)); label("Lag time Tlag of the second (fast) absorption compartment, 300 mg group (h)") # Table 2 oral 300 mg: Tlag = 1.85 (15.7) h
    ltlag2_lowdose <- fixed(log(0.678)); label("Lag time Tlag of the second (fast) absorption compartment, 150 mg group (h)") # Table 2 oral 150 mg: Tlag = 0.678 (54.2) h
    ltlag2_highdose <- fixed(log(2.19)); label("Lag time Tlag of the second (fast) absorption compartment, 450 mg group (h)") # Table 2 oral 450 mg: Tlag = 2.19 (14.6) h

    propSd <- fixed(0); label("Proportional residual error on plasma omadacycline; not reported (fraction)") # Not reported; fixed to 0
  })

  model({
    # DOSE_LOW selects the 150 mg column of Table 2, DOSE_HIGH the 450 mg
    # column; with both 0 the 300 mg column applies.
    lo <- DOSE_LOW
    hi <- DOSE_HIGH
    mid <- 1 - DOSE_LOW - DOSE_HIGH
    cl <- exp(lo * lcl_lowdose + mid * lcl + hi * lcl_highdose)
    vc <- exp(lo * lvc_lowdose + mid * lvc + hi * lvc_highdose)
    q <- exp(lo * lq_lowdose + mid * lq + hi * lq_highdose)
    vp <- exp(lo * lvp_lowdose + mid * lvp + hi * lvp_highdose)
    ka_slow <- exp(lo * lka_slow_lowdose + mid * lka_slow + hi * lka_slow_highdose)
    ka_fast <- exp(lo * lka_fast_lowdose + mid * lka_fast + hi * lka_fast_highdose)
    frel <- expit(lo * logitfrel_lowdose + mid * logitfrel + hi * logitfrel_highdose)
    tlag2 <- exp(lo * ltlag2_lowdose + mid * ltlag2 + hi * ltlag2_highdose)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka_slow * depot
    d/dt(depot2) <- -ka_fast * depot2
    d/dt(central) <- ka_slow * depot + ka_fast * depot2 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Supplementary Figure S1B: the dose is split between the two absorption
    # compartments A1 (fraction P1, no lag) and A2 (1 - P1, lag Tlag).
    f(depot) <- frel
    f(depot2) <- 1 - frel
    alag(depot2) <- tlag2

    # Dose in mg and apparent volume in L give mg/L = ug/mL, the reported unit.
    Cc <- central / vc

    Cc ~ prop(propSd)
  })
}
