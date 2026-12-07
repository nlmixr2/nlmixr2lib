Yang_2022_omadacycline_iv <- function() {
  description <- paste(
    "Three-compartment pharmacokinetic model of intravenous omadacycline in",
    "healthy Chinese adults (Yang 2022), with zero-order infusion into the",
    "central compartment and first-order elimination from it. Yang 2022 fitted",
    "every subject individually in Phoenix WinNonlin (no population model) and",
    "reported the arithmetic mean of the individual estimates separately for",
    "the 50, 100 and 150 mg single-dose groups (n = 8 each); DOSE_LOW selects",
    "the 50 mg set, DOSE_HIGH the 150 mg set, and the 100 mg clinical",
    "maintenance-dose set is the reference. The model carries no",
    "between-subject variability (the authors did not assess it) and the",
    "residual error, which was not reported, is fixed at zero. Doses are mg",
    "and concentrations ug/mL. The oral two-compartment model with two",
    "parallel absorption compartments is Yang_2022_omadacycline_oral."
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

  compartmentData <- list(
    central = list(analyte = "omadacycline", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "omadacycline", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "omadacycline", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    DOSE_LOW = list(
      description = "Dose group: 1 = 50 mg intravenous omadacycline group, 0 = the 100 mg or 150 mg group.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (100 mg group when DOSE_HIGH is also 0)",
      notes = paste(
        "Time-fixed per subject. Yang 2022 fitted every subject individually",
        "and summarised the estimates separately for each intravenous dose",
        "group (Table 2). DOSE_LOW = 1 selects the 50 mg column of Table 2.",
        "DOSE_LOW and DOSE_HIGH must not both be 1. With both 0 the 100 mg",
        "(clinical maintenance dose) column applies. The indicators select a",
        "studied group's parameter set; the model does not interpolate between",
        "groups, and doses outside 50-150 mg take whichever set the user",
        "selects (the vignette uses the 100 mg set for the 200 mg loading",
        "dose)."
      ),
      source_name = "Dose group (Table 2 column label: 50 mg)"
    ),
    DOSE_HIGH = list(
      description = "Dose group: 1 = 150 mg intravenous omadacycline group, 0 = the 50 mg or 100 mg group.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (100 mg group when DOSE_LOW is also 0)",
      notes = paste(
        "Time-fixed per subject. DOSE_HIGH = 1 selects the 150 mg column of",
        "Yang 2022 Table 2 (the highest intravenous dose studied). See",
        "DOSE_LOW for the three-level coding."
      ),
      source_name = "Dose group (Table 2 column label: 150 mg)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "18-45 years (inclusion criterion)",
    age_mean = "24.1 +/- 3.7 (50 mg), 28.0 +/- 5.4 (100 mg) and 26.9 +/- 5.2 (150 mg) years",
    weight_mean = "59.3 +/- 8.9 (50 mg), 60.3 +/- 7.5 (100 mg) and 60.5 +/- 8.0 (150 mg) kg",
    bmi_range = "18-26 kg/m^2 (inclusion criterion)",
    sex_female_pct = 50,
    race_ethnicity = c(Asian = 100),
    disease_state = "healthy volunteers",
    dose_range = paste(
      "Single intravenous infusions of 50, 100 or 150 mg omadacycline (8 per",
      "group); the 100 mg group then received 100 mg once daily for 7 days."
    ),
    regions = "China (Huashan Hospital, Fudan University, Shanghai)",
    notes = paste(
      "Randomised, double-blind, placebo-controlled, dose-escalation phase I",
      "study (CTR20190089); 10 subjects per group (drug:placebo 4:1, male:female",
      "1:1). Demographics in Supplementary Table S1. Plasma was sampled to 96 h",
      "and quantified by UPLC-MS/MS (LLOQ 0.0200 mg/L; BQL samples excluded).",
      "Subjects in the intravenous groups could have a standardised breakfast",
      "before dosing."
    )
  )

  ini({
    # Table 2, intravenous columns: arithmetic mean (CV%) of the individual
    # three-compartment Phoenix WinNonlin fits (n = 8 per dose group). The CV%
    # is the spread of the individual estimates, not a population variance.
    # Paper V1 / V2 / V3 -> vc / vp / vp2; CL / CL2 / CL3 -> cl / q / q2.
    lcl <- fixed(log(8.5)); label("Clearance CL, 100 mg group (L/h)") # Table 2 IV 100 mg: CL = 8.5 (12.4) L/h
    lcl_lowdose <- fixed(log(8.76)); label("Clearance CL, 50 mg group (L/h)") # Table 2 IV 50 mg: CL = 8.76 (8.8) L/h
    lcl_highdose <- fixed(log(8.48)); label("Clearance CL, 150 mg group (L/h)") # Table 2 IV 150 mg: CL = 8.48 (14.2) L/h

    lvc <- fixed(log(19.7)); label("Central volume V1, 100 mg group (L)") # Table 2 IV 100 mg: V1 = 19.7 (24.3) L
    lvc_lowdose <- fixed(log(17.2)); label("Central volume V1, 50 mg group (L)") # Table 2 IV 50 mg: V1 = 17.2 (24.3) L
    lvc_highdose <- fixed(log(19.3)); label("Central volume V1, 150 mg group (L)") # Table 2 IV 150 mg: V1 = 19.3 (14.9) L

    lq <- fixed(log(78.9)); label("Intercompartmental clearance CL2 to the shallow peripheral, 100 mg group (L/h)") # Table 2 IV 100 mg: CL2 = 78.9 (9.1) L/h
    lq_lowdose <- fixed(log(65.6)); label("Intercompartmental clearance CL2 to the shallow peripheral, 50 mg group (L/h)") # Table 2 IV 50 mg: CL2 = 65.6 (17.0) L/h
    lq_highdose <- fixed(log(99.8)); label("Intercompartmental clearance CL2 to the shallow peripheral, 150 mg group (L/h)") # Table 2 IV 150 mg: CL2 = 99.8 (16.4) L/h

    lvp <- fixed(log(63.2)); label("Shallow peripheral volume V2, 100 mg group (L)") # Table 2 IV 100 mg: V2 = 63.2 (6.8) L
    lvp_lowdose <- fixed(log(58.1)); label("Shallow peripheral volume V2, 50 mg group (L)") # Table 2 IV 50 mg: V2 = 58.1 (23.4) L
    lvp_highdose <- fixed(log(71.7)); label("Shallow peripheral volume V2, 150 mg group (L)") # Table 2 IV 150 mg: V2 = 71.7 (21.0) L

    lq2 <- fixed(log(18.7)); label("Intercompartmental clearance CL3 to the deep peripheral, 100 mg group (L/h)") # Table 2 IV 100 mg: CL3 = 18.7 (23.1) L/h
    lq2_lowdose <- fixed(log(18.7)); label("Intercompartmental clearance CL3 to the deep peripheral, 50 mg group (L/h)") # Table 2 IV 50 mg: CL3 = 18.7 (29.2) L/h
    lq2_highdose <- fixed(log(20.8)); label("Intercompartmental clearance CL3 to the deep peripheral, 150 mg group (L/h)") # Table 2 IV 150 mg: CL3 = 20.8 (43.8) L/h

    lvp2 <- fixed(log(109)); label("Deep peripheral volume V3, 100 mg group (L)") # Table 2 IV 100 mg: V3 = 109 (23.5) L
    lvp2_lowdose <- fixed(log(115)); label("Deep peripheral volume V3, 50 mg group (L)") # Table 2 IV 50 mg: V3 = 115 (29.2) L
    lvp2_highdose <- fixed(log(118)); label("Deep peripheral volume V3, 150 mg group (L)") # Table 2 IV 150 mg: V3 = 118 (31.7) L

    propSd <- fixed(0); label("Proportional residual error on plasma omadacycline (fraction; not reported)") # Not reported; fixed to 0
  })

  model({
    # DOSE_LOW selects the 50 mg column of Table 2, DOSE_HIGH the 150 mg
    # column; with both 0 the 100 mg column applies.
    lo <- DOSE_LOW
    hi <- DOSE_HIGH
    mid <- 1 - DOSE_LOW - DOSE_HIGH
    cl <- exp(lo * lcl_lowdose + mid * lcl + hi * lcl_highdose)
    vc <- exp(lo * lvc_lowdose + mid * lvc + hi * lvc_highdose)
    q <- exp(lo * lq_lowdose + mid * lq + hi * lq_highdose)
    vp <- exp(lo * lvp_lowdose + mid * lvp + hi * lvp_highdose)
    q2 <- exp(lo * lq2_lowdose + mid * lq2 + hi * lq2_highdose)
    vp2 <- exp(lo * lvp2_lowdose + mid * lvp2 + hi * lvp2_highdose)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Dose in mg and volume in L give mg/L = ug/mL, the reported unit.
    Cc <- central / vc

    Cc ~ prop(propSd)
  })
}
