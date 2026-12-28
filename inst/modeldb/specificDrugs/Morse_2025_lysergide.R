Morse_2025_lysergide <- function() {
  description <- paste(
    "One-compartment population pharmacokinetic model of sublingual microdosed",
    "lysergide (LSD, d-lysergic acid diethylamide, 10 ug single dose) in",
    "healthy adult male volunteers (Morse 2025), with first-order absorption",
    "parameterised by absorption half-life (T1/2 ABS) without lag time and",
    "first-order elimination. Clearance and volume are apparent (CL/F, V1/F)",
    "and scale allometrically with total body weight standardised to 70 kg",
    "(theory-based exponents fixed at 3/4 for CL and 1 for V1). Combined",
    "additive and proportional residual error with between-subject variability",
    "on the residual error magnitude. Companion PK-PD models for heart rate",
    "and visual analogue scale 'feel effect' are Morse_2025_lysergide_hr and",
    "Morse_2025_lysergide_anydrugeffect."
  )
  reference <- paste(
    "Morse JD, Jeong SH, Murphy RJ, Muthukumaraswamy SD, Sumner RL (2025).",
    "Pharmacokinetics and pharmacodynamics of sublingual microdosed lysergic",
    "acid diethylamide in healthy adult volunteers.",
    "J Psychopharmacol 39(9):976-989.",
    "doi:10.1177/02698811251330747"
  )
  vignette <- "Morse_2025_lysergide"
  paper_specific_etas <- c("etaltabs", "etaRUV")
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Used for theory-based allometric scaling standardised to 70 kg (Eq. 1): (WT / 70)^0.75 on CL/F and (WT / 70)^1 on V1/F.",
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "lysergide", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lysergide", units = "ug", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    n_observations = 193L,
    age_range = "25-56 years",
    age_median = "37.4 years (SD 9.2)",
    weight_range = "64-129 kg",
    weight_median = "85.1 kg (SD 14.9)",
    bmi_range = "20-39 kg/m^2",
    bmi_median = "26.4 kg/m^2 (SD 1.9)",
    sex_female_pct = 0,
    disease_state = "healthy adult male volunteers",
    dose_range = "Single 10 ug sublingual dose of d-lysergic acid diethylamide base (1 mL aqueous solution with 0.2% ethanol, held sublingually for 30 s before swallowing).",
    regions = "New Zealand (University of Auckland Clinical Research Centre)",
    notes = paste(
      "Phase 1 double-blind placebo-controlled parallel-groups trial (MDLSD,",
      "ANZCTR 381476; N = 80 healthy males randomised 40 LSD / 40 placebo;",
      "demographics in Table S1). Plasma samples were collected at 0.5, 1, 2,",
      "4 and 6 h post-dose in 39/40 LSD participants (one cannula failure and",
      "two missed samples; 193/200 samples, 100% quantifiable by LC-MS/MS,",
      "LLOQ 0.025 ng/mL). CYP2D6, CYP1A2, CYP2B6, CYP2C9, CYP2C19 and CYP3A4",
      "genotypes were assessed qualitatively only and not incorporated into",
      "the popPK model."
    )
  )

  ini({
    # Structural PK parameters (Table 1); CL/F and V1/F standardised to 70 kg.
    lcl <- log(7.78); label("Apparent elimination clearance CL/F for a 70 kg adult (L/h)") # Table 1: CL = 7.78 L/h/70 kg (95% CI 6.75, 8.77)
    lvc <- log(32.9); label("Apparent central volume of distribution V1/F for a 70 kg adult (L)") # Table 1: V1 = 32.9 L/70 kg (95% CI 30.1, 36.0)
    lthalf_abs <- log(0.47); label("First-order absorption half-life T1/2 ABS (h)") # Table 1: T_ABS = 0.47 h (95% CI 0.36, 0.57); Methods defines T1/2 ABS

    # Theory-based allometric exponents (Methods Eq. 1)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F (unitless)") # Methods Eq. 1: theory-based exponent fixed at 3/4
    cov_wt_vc <- fixed(1); label("Allometric exponent on V1/F (unitless)") # Methods Eq. 1: theory-based exponent fixed at 1

    # Population parameter variability (Table 1; Methods: PPV = sqrt(omega^2), so omega^2 = PPV^2)
    etalcl ~ 0.1369 # Table 1: CL PPV = 0.37 -> 0.37^2 = 0.1369
    etalvc ~ 0.1089 # Table 1: V1 PPV = 0.33 -> 0.33^2 = 0.1089
    etalthalf_abs ~ 0.1521 # Table 1: T_ABS PPV = 0.39 -> 0.39^2 = 0.1521
    etaRUV ~ 0.0256 # Table 1: RUV PPV = 0.16 -> 0.16^2 = 0.0256 (Eq. 6 eta on residual SD)

    # Combined residual error (Table 1, Eqs. 6-7)
    propSd <- 0.146; label("Proportional residual error SD (fraction)") # Table 1: Proportional residual error = 14.6% (95% CI 7.1, 17.5%)
    addSd <- 0.001; label("Additive residual error SD (ug/L)") # Table 1: Additive residual error = 0.001 ug/L (95% CI 0.001, 0.009 ug/L)
  })

  model({
    # 1. Allometric size scaling (Eq. 1; standard weight 70 kg)
    fsize_cl <- (WT / 70)^cov_wt_cl
    fsize_vc <- (WT / 70)^cov_wt_vc

    # 2. Individual PK parameters (Eq. 5)
    cl <- exp(lcl + etalcl) * fsize_cl
    vc <- exp(lvc + etalvc) * fsize_vc
    tabs <- exp(lthalf_abs + etalthalf_abs)
    ka <- log(2) / tabs

    # 3. Micro-constants
    kel <- cl / vc

    # 4. One-compartment ODE system
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 5. Observation (dose in ug and volume in L give ug/L = ng/mL)
    Cc <- central / vc

    # 6. Combined residual error with BSV on RUV (Eqs. 6-7):
    # SDij = sqrt((Cc * propSd)^2 + addSd^2) * exp(etaRUV)
    ruv_scale <- exp(etaRUV)
    propSd_i <- propSd * ruv_scale
    addSd_i <- addSd * ruv_scale
    Cc ~ add(addSd_i) + prop(propSd_i)
  })
}
