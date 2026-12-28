Fan_2026_atomoxetine_phenotype <- function() {
  description <- "One-compartment population PK model for oral atomoxetine with first-order absorption (ka fixed at 1/h) and first-order elimination in Chinese children and adolescents with ADHD, fitted to routine therapeutic drug monitoring data; apparent clearance and volume scale allometrically on body weight (fixed exponents 0.75 and 1, centred at 30.7 kg); CYP2D6 intermediate-metabolizer phenotype lowers apparent clearance by 47.5% versus normal metabolizers. Model IV of Fan 2026 (clinical scenario 4: body weight plus predicted CYP2D6 phenotype); in the source cohort it partitions patients identically to, and has the same estimates as, the rs1065852 Model II."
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
    ),
    CYP2D6_IM = list(
      description = "CYP2D6 intermediate-metabolizer predicted phenotype indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal metabolizer)",
      notes = "Fan 2026 Equation 7: theta_CYP2D6 = 0 for NM and -0.645 for IM. Phenotype was assigned from the CPIC 2020 activity score (IM: AS 0.25-1; NM: AS 1.25-2.25) on a restricted *2/*10/*14 genotyping panel. No poor or ultrarapid metabolizers were present, so 0 here means normal metabolizer only; the model has no information on PM or UM patients. In this cohort the only IM diplotype was CYP2D6*10/*10, so the IM group equals the rs1065852 T/T group of Model II (Section 3.2). Cohort: NM 73 (71.6%), IM 29 (28.4%) (Table 1).",
      source_name = "CYP2D6 predicted phenotype (IM)"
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
    # Fan 2026 Table 2, Model II/IV (OFV 2545.77); structural form Equations 3-4.
    # Table S2 (Ka = 1 column) prints the variances of the same fit.
    lka <- fixed(log(1)); label("Absorption rate constant (1/h)") # Table 2 Model II/IV: Ka = 1 h-1 (FIX); Section 2.5 'Ka was fixed to 1 h-1'
    lcl <- log(17.1); label("Apparent clearance CL/F at 30.7 kg, CYP2D6 normal metabolizer (L/h)") # Table 2 Model II/IV: TVCL = 17.1 L/h (RSE 5%); Equation 7
    lvc <- log(67.6); label("Apparent volume of distribution V/F at 30.7 kg (L)") # Table 2 Model II/IV: TVV = 67.6 L (RSE 7%); Equation 8

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Equation 7 exponent 0.75; Section 2.6 'fixed allometric exponents of 0.75 for CL/F and 1 for V/F (Model B)'
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)") # Equation 8 (linear in BW/30.7); Section 2.6 Model B
    cov_cyp2d6_im_cl <- -0.645; label("Log-scale effect of CYP2D6 intermediate-metabolizer phenotype on CL/F (unitless)") # Equation 7 footnote: theta_CYP2D6 = -0.645 for IM; Table 2 Model II/IV theta = -0.645 (RSE 19%)

    etalcl ~ 0.156 # Table S2 Ka = 1 h-1 column: omega^2 CL/F = 0.156 (Table 2: IIV CL 39.5 %CV = 100 * sqrt(0.156))
    etalvc ~ 0.329 # Table S2 Ka = 1 h-1 column: omega^2 V/F = 0.329 (Table 2: IIV V 57.4 %CV = 100 * sqrt(0.329))

    propSd <- 0.267; label("Proportional residual error (fraction)") # Table 2 Model II/IV: proportional RV 26.7 %CV; Table S2 sigma^2 prop = 0.0712 = 0.267^2
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl + cov_cyp2d6_im_cl * CYP2D6_IM) * (WT / 30.7)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 30.7)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L: mg/L x 1000 = ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
