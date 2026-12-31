Janssen_2022_factorviii <- function() {
  description <- paste(
    "Covariate-free base two-compartment intravenous population PK model for",
    "clotting factor VIII (FVIII) concentrates in 119 patients with moderate",
    "or severe hemophilia A undergoing surgery (197 surgical procedures,",
    "3350 one-stage clotting assay FVIII levels; Janssen 2022). Fitted in",
    "NONMEM without covariates solely to generate empirical Bayes estimates",
    "(EBEs) of CL and V1 for downstream random-forest, XGBoost, and SHAP",
    "covariate-form inference; the paper presents no final covariate NLME",
    "model. Typical CL, V1, Q, and V2 are 163 mL/h, 3030 mL, 56.9 mL/h, and",
    "1270 mL. Diagonal exponential IIV is estimated on CL (65.2% CV) and V1",
    "(83.5% CV) only; because body size and other covariates are omitted",
    "across a 5-111 kg pediatric-to-adult cohort, between-subject variability",
    "is large. Combined residual error is fixed at 0.08 IU/mL additive and",
    "17% proportional.",
    sep = " "
  )
  reference <- paste(
    "Janssen A, Hoogendoorn M, Cnossen MH, Mathot RAA; OPTI-CLOT Study Group",
    "and SYMPHONY Consortium. Application of SHAP values for inferring the",
    "optimal functional form of covariates in pharmacokinetic modeling.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(8):1100-1110.",
    "doi:10.1002/psp4.12828. PMID:38100100. PMCID:PMC9381890.",
    sep = " "
  )
  vignette <- "Janssen_2022_factorviii"
  units <- list(time = "h", dosing = "IU", concentration = "IU/mL")

  compartmentData <- list(
    central = list(analyte = "factor VIII", units = "IU", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "factor VIII", units = "IU", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  # All covariates were excluded from the base NLME model by design and instead
  # analyzed on the resulting CL and V1 empirical Bayes estimates using random
  # forest, XGBoost, and SHAP (Janssen 2022 Methods and Table 1).
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 median 75.0 kg (range 5-111 kg, 0% missing). Ranked most influential for both CL and V1 in SHAP analysis (Figure 1, Figure 3a/g); not included in the base NLME model.",
      source_name = "Weight"
    ),
    AGE = list(
      description = "Patient age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 median 39.8 years (range 0.24-77.7 years, 0% missing). Negative SHAP relationship with CL (Figure 3b) and interaction with weight (Figure 4a); not included in the base NLME model.",
      source_name = "Age"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 median 24.1 kg/m^2 (range 13.6-32.8 kg/m^2, 10.7% missing). Sharp decrease in V1 SHAP values above BMI 25 (Figure 3h); not included in the base NLME model.",
      source_name = "BMI"
    ),
    SITEN = list(
      description = "Treatment center (1 to 5)",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Table 1: 5 Netherlands hemophilia treatment centers (center 1: 20.3%, 2: 22.8%, 3: 38.6%, 4: 8.1%, 5: 10.2%; 0% missing). Lower CL SHAP values in center 1 (Figure 3e, Figure 4c); not included in the base NLME model.",
      source_name = "Treatment center"
    ),
    BLOOD_GROUP_O = list(
      description = "ABO blood group O indicator (1 = O, 0 = non-O)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-O)",
      notes = "Table 1: O in 40.6%, non-O in 41.6%, missing in 13.2% of procedures. Higher CL SHAP values for blood group O (Figure 3d, Figure 4d); not included in the base NLME model.",
      source_name = "Blood group"
    ),
    FORM_FVIII_BDD = list(
      description = "B-domain-deleted recombinant FVIII concentrate indicator (moroctocog alfa / Refacto AF)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-BDD-rFVIII)",
      notes = "Table 1: BDD-rFVIII in 14.2%, non-BDD-rFVIII in 84.3%, missing in 1.5% of procedures. Higher CL and V1 SHAP values (Figure 3f/i), attributed in Discussion to one-stage assay underestimation; not included in the base NLME model.",
      source_name = "FVIII concentrate"
    ),
    SURG_SEV_MAJOR = list(
      description = "Pre-assessed surgical risk (high vs low)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (low surgical risk)",
      notes = "Table 1: high pre-assessed surgical risk in 49.2% of procedures (0% missing). Low SHAP importance (Figure 1); not included in the base NLME model.",
      source_name = "High pre-assessed surgical risk"
    ),
    FVIII_BL = list(
      description = "Endogenous baseline FVIII level",
      units = "IU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 median 0.0 IU/mL (range 0.0-0.05 IU/mL, 0% missing). Low SHAP importance (Figure 1); not included in the base NLME model.",
      source_name = "FVIII baseline level"
    ),
    VWF = list(
      description = "Von Willebrand factor antigen (VWF:Ag)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 median 120% (range 25-250%, 40.1% missing). Higher CL SHAP values for VWF:Ag < 100% (Figure 3c); VWF activity (VWF:Act, median 130%, range 24-270%, 50.3% missing) was also screened in ML/SHAP; neither was included in the base NLME model.",
      source_name = "VWF:Ag"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 119L,
    n_studies = 1L,
    n_procedures = 197L,
    n_observations = 3350L,
    age_range = "0.24-77.7 years",
    age_median = "39.8 years",
    weight_range = "5-111 kg",
    weight_median = "75.0 kg",
    bmi_range = "13.6-32.8 kg/m^2 (median 24.1; 10.7% missing)",
    sex_female_pct = 0,
    race_ethnicity = "not reported; Netherlands multi-center cohort",
    disease_state = paste(
      "Moderate or severe hemophilia A undergoing surgery (74.6% of",
      "procedures in severe hemophilia; FVIII baseline 0.0 [0.0-0.05] IU/mL;",
      "49.2% high pre-assessed surgical risk; 15.2% bleeding complication;",
      "median blood loss 0 [0-6700] mL; Table 1)",
      sep = " "
    ),
    dose_range = paste(
      "Perioperative FVIII concentrate (bolus or continuous infusion) dosed",
      "at physician discretion to target Dutch National Hemophilia Consensus",
      "peak levels: 0.80-1.00 IU/mL (0-24 h), 0.50-0.80 IU/mL (24-120 h),",
      "and 0.30-0.50 IU/mL (>120 h post-surgery). BDD-rFVIII (moroctocog",
      "alfa / Refacto AF) used in 14.2% of procedures, non-BDD-rFVIII in",
      "84.3%, missing in 1.5%.",
      sep = " "
    ),
    regions = "Netherlands (5 hemophilia treatment centers)",
    notes = paste(
      "Retrospective perioperative cohort from 5 Dutch hemophilia treatment",
      "centers (OPTI-CLOT; same 119-patient cohort as Hazendonk 2016,",
      "modellib('Hazendonk_2016_factor_viii'), which carries the full",
      "covariate model). All 3350 FVIII levels across 197 surgical procedures",
      "were measured by one-stage clotting assay (Methods, Table 1). Hemophilia",
      "A is X-linked recessive; sex is not separately tabulated in Table 1",
      "(sex_female_pct = 0 assumed). Thirteen candidate covariates were",
      "analyzed in the downstream random-forest / XGBoost / SHAP workflow:",
      "weight, age, BMI, treatment center, blood group, BDD-rFVIII concentrate,",
      "pre-assessed surgical risk, hemophilia severity, blood loss, bleeding",
      "complication, FVIII baseline level, VWF:Ag, and VWF:Act; none entered",
      "this base NLME model.",
      sep = " "
    )
  )

  ini({
    # Base two-compartment structural PK parameters (Table 1 'NLME model
    # parameters'). Volumes are kept in mL and clearances in mL/h as printed,
    # so with dose in IU the observable central / vc is directly in IU/mL.
    lcl <- log(163); label("Clearance CL (mL/h)") # Table 1 'NLME model parameters': CL = 163 [29.5-387] mL/h
    lvc <- log(3030); label("Central volume V1 (mL)") # Table 1 'NLME model parameters': V1 = 3030 [260-9710] mL
    lq <- log(56.9); label("Intercompartmental clearance Q (mL/h)") # Table 1 'NLME model parameters': Q = 56.9 mL/h
    lvp <- log(1270); label("Peripheral volume V2 (mL)") # Table 1 'NLME model parameters': V2 = 1270 mL

    # Diagonal exponential IIV on CL and V1 only (Methods: 'Random effects were
    # only estimated for the clearance and central volume parameters'). Table 1
    # reports %CV; omega^2 = log(CV^2 + 1).
    etalcl ~ 0.354245 # Table 1 'NLME model parameters': omega_CL = 65.2 %CV; log(0.652^2 + 1) = 0.354245
    etalvc ~ 0.528997 # Table 1 'NLME model parameters': omega_V1 = 83.5 %CV; log(0.835^2 + 1) = 0.528997

    # Combined additive and proportional residual error, fixed by the authors
    # to improve model stability and shrinkage (Methods).
    addSd <- fixed(0.08); label("Additive residual SD (IU/mL)") # Methods: fixed additive residual error sigma1 = 0.08 IU/mL
    propSd <- fixed(0.17); label("Proportional residual SD (fraction)") # Methods: fixed proportional residual error sigma2 = 0.17
  })

  model({
    # Individual PK parameters (covariate-free base model; IIV on CL and V1 only).
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Micro-constants for the two-compartment IV disposition model.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV ODEs (bolus or continuous infusion into central).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Observation: FVIII plasma activity in IU/mL (dose in IU, vc in mL).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
