Fan_2026_atomoxetine_bw <- function() {
  description <- "One-compartment population PK model for oral atomoxetine with first-order absorption (ka fixed at 1/h) and first-order elimination in Chinese children and adolescents with ADHD, fitted to routine therapeutic drug monitoring data; apparent clearance and volume scale allometrically on body weight (fixed exponents 0.75 and 1, centred at 30.7 kg). Model I of Fan 2026 (clinical scenario 1: body weight only, no CYP2D6 information)."
  reference <- paste(
    "Fan L, Wu DD, Huang J, Li Y, Xu X, Wang J, Zhang YY, Liu QQ, Guo HL, Chen F. (2026).",
    "An Exploratory Model-Informed Precision Dosing Strategy for Atomoxetine",
    "Treatment in Chinese Children with ADHD: Integrating Body Weight and CYP2D6",
    "Pharmacogenetics Across Potential Real-World Clinical Scenarios.",
    "Pharmaceutics 18(11):1401.",
    "doi:10.3390/pharmaceutics18111401.",
    sep = " "
  )
  vignette <- "Fan_2026_atomoxetine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "atomoxetine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "atomoxetine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling centred on the model-building cohort median of 30.7 kg (Fan 2026 Table 1; Equations 1-2), with fixed exponents 0.75 on CL/F and 1 on V/F (Supplementary Equations S9-S10, 'Model B'). Observed range 17.0-61.2 kg.",
      source_name = "BW"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested as an age-driven maturation factor on CL/F (Supplementary Equation S11, 'Model C') and as an age-dependent allometric exponent (Equation S13, 'Model E'); neither improved the fit and both were poorly identifiable (Fan 2026 Section 3.2)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened as a categorical covariate (Section 2.6) and not retained (Section 3.2; Discussion)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Serum biochemical indices were screened in every scenario; none was retained (Section 3.2)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened, not retained (Section 3.2)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened, not retained (Section 3.2)."
    ),
    ALP = list(
      description = "Alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      notes = "Screened, not retained (Section 3.2)."
    ),
    GGT = list(
      description = "Gamma-glutamyl transferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened, not retained (Section 3.2)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened, not retained (Section 3.2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 102L,
    n_studies = 1L,
    n_observations = 247L,
    age_range = "6.3-14.6 years (median 9.5)",
    weight_range = "17.0-61.2 kg (median 30.7)",
    sex_female_pct = 12.7,
    race_ethnicity = "Chinese (100%)",
    disease_state = "Attention-deficit/hyperactivity disorder (ADHD) on atomoxetine with routine therapeutic drug monitoring",
    dose_range = "Oral atomoxetine 10-75 mg/day (median 33 mg/day); once daily in the morning, once daily in the evening or twice daily",
    regions = "China (Children's Hospital of Nanjing Medical University, June 2021 - February 2024)",
    sampling = "Sparse routine TDM: mostly about 2 h after a morning dose (1.0-12.0 h) plus 10.7-19.0 h samples after evening doses (Table S1); LLOQ 5 ng/mL, below-LLOQ samples (about 3%) excluded",
    cyp2d6 = "rs1065852 CC 24.5%, CT 47.1%, TT 28.4%; activity score 0.5 / 1.25 / 1.5 / 2 in 28.4 / 47.1 / 2.0 / 22.5%; predicted phenotype NM 71.6%, IM 28.4% (no poor or ultrarapid metabolizers); genotyping panel CYP2D6*2, *10, *14 only",
    notes = "Retrospective single-centre model-building dataset (Fan 2026 Table 1). A separate 65-patient holdout dataset of single ~2 h samples was used only for evaluation."
  )

  ini({
    # Fan 2026 Table 2, Model I (OFV 2559.91); structural form Equations 1-2.
    lka <- fixed(log(1)); label("Absorption rate constant (1/h)") # Table 2 Model I: Ka = 1 h-1 (FIX); Section 2.5 'Ka was fixed to 1 h-1'
    lcl <- log(14.1); label("Apparent clearance CL/F at 30.7 kg (L/h)") # Table 2 Model I: TVCL = 14.1 L/h (RSE 7%); Equation 1
    lvc <- log(69.4); label("Apparent volume of distribution V/F at 30.7 kg (L)") # Table 2 Model I: TVV = 69.4 L (RSE 7%); Equation 2

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Equation 1 exponent 0.75; Section 2.6 'fixed allometric exponents of 0.75 for CL/F and 1 for V/F (Model B)'
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)") # Equation 2 (linear in BW/30.7); Section 2.6 Model B

    # Table 2 reports IIV as %CV = 100 * sqrt(omega^2): Table S2 (Model II)
    # lists omega^2 CL/F 0.156 and V/F 0.329 next to Table 2's 39.5% and 57.4%,
    # and 0.395^2 = 0.156, 0.574^2 = 0.329. The same convention is applied here.
    etalcl ~ 0.190096 # Table 2 Model I: IIV CL 43.6 %CV -> omega^2 = 0.436^2
    etalvc ~ 0.358801 # Table 2 Model I: IIV V 59.9 %CV -> omega^2 = 0.599^2

    propSd <- 0.268; label("Proportional residual error (fraction)") # Table 2 Model I: RV proportional 26.8 %CV (Supplementary Equation S4)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 30.7)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 30.7)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L: mg/L x 1000 = ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
