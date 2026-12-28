Lee_2025_everolimus <- function() {
  description <- "Final refined one-compartment population PK model with first-order absorption (ka fixed) for oral everolimus in Korean adult liver transplant recipients (Lee 2025, Table 5; retrospective 100-patient data pooled with 20 prospectively dosed patients). Apparent oral clearance carries an exponential serum-albumin effect and linear body-surface-area and tacrolimus-trough effects; the apparent volume carries a linear serum-albumin effect. Everolimus is assayed in whole blood and concentrations are in ng/mL."
  reference <- paste(
    "Lee J, Kim IW, Hong SK, Han N, Suh KS, Oh JM.",
    "Development and Clinical Validation of Model-Informed Precision Dosing",
    "for Everolimus in Liver Transplant Recipients.",
    "ACS Pharmacol Transl Sci. 2025;8(1):216-224.",
    "doi:10.1021/acsptsci.4c00581.",
    sep = " "
  )
  vignette <- "Lee_2025_everolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "everolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "everolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    ALB = list(
      description = "Serum albumin.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied in the canonical SI unit g/L and converted inside model()",
        "to the g/dL the paper used (alb_gdL = ALB * 0.1). Enters CL/F",
        "exponentially, exp(cov_alb_cl * (ALB_gdL - 4.09)), and Vd/F linearly,",
        "1 + cov_alb_vc * (ALB_gdL - 4.09). The centring value 4.09 g/dL is the",
        "population median printed in the paper's covariate equations for the",
        "retrospective model; the refined (Table 5) model is stated to use the",
        "same covariates and procedures but its centring values are not",
        "reprinted, so the published 4.09 g/dL is carried over. Retrospective",
        "cohort 3.89 +/- 0.50 g/dL (Table 1, N = 85); prospective cohort",
        "4.27 +/- 0.36 g/dL (Table 4)."
      ),
      source_name = "ALB"
    ),
    BSA = list(
      description = "Body surface area.",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL/F linearly, 1 + cov_bsa_cl * (BSA - 1.71); 1.71 m^2 is the",
        "population median printed in the paper's covariate equations and is",
        "carried over to the refined model (see ALB notes). Retrospective",
        "cohort 1.7 +/- 0.1 m^2 (Table 1); prospective cohort 1.76 +/- 0.19",
        "m^2 (Table 4). The paper does not name the BSA formula."
      ),
      source_name = "BSA"
    ),
    CP_TACROLIMUS_NGML = list(
      description = "Concomitant tacrolimus whole-blood trough concentration (perpetrator covariate on everolimus clearance).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL/F linearly, 1 + cov_cp_tacrolimus_cl * (CP_TACROLIMUS_NGML -",
        "4.11), with a negative slope (higher tacrolimus trough, lower",
        "everolimus CL/F; both are CYP3A / P-glycoprotein substrates).",
        "4.11 ng/mL is the population median printed in the paper's covariate",
        "equations and is carried over to the refined model. Retrospective",
        "cohort 8.29 +/- 9.80 ng/mL (Table 1, N = 79); prospective cohort",
        "6.64 +/- 1.88 ng/mL (Table 4). The paper does not state how records",
        "without tacrolimus (6 of 100 retrospective patients were on a",
        "tacrolimus-free regimen) or with a missing trough were coded."
      ),
      source_name = "TAC"
    )
  )

  # Screened in the stepwise covariate search (Methods, Covariate Model) but not
  # retained in the final model, so none is referenced in model().
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      notes = "Screened; not retained (strongly correlated with BSA, r2 = 0.974). 64.4 +/- 8.8 kg retrospective (Table 1).",
      source_name = "weight"
    ),
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      notes = "Screened; not retained. Median 58 (22-75) years retrospective (Table 1).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened; not retained. 79% male retrospective (Table 1).",
      source_name = "sex"
    ),
    HCT = list(
      description = "Hematocrit.",
      units = "%",
      type = "continuous",
      notes = "Screened; not retained. 34.25 +/- 5.69% retrospective (Table 1).",
      source_name = "hematocrit"
    ),
    BILI = list(
      description = "Total bilirubin.",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; not retained. 1.13 +/- 1.22 mg/dL retrospective (Table 1).",
      source_name = "total bilirubin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 120L,
    n_studies = 2L,
    n_observations = "1,130 retrospective (Results) plus 79 prospective (Final Model Refinement) everolimus whole-blood trough concentrations.",
    age_range = "22-75 years (retrospective, Table 1); 33-79 years (prospective, Table 4)",
    age_median = "58 years (retrospective); 58.5 years (prospective)",
    weight_median = "64.4 +/- 8.8 kg (retrospective mean +/- SD); 67.83 +/- 11.99 kg (prospective)",
    bsa_median = "1.7 +/- 0.1 m^2 (retrospective mean +/- SD); 1.76 +/- 0.19 m^2 (prospective)",
    sex_female_pct = 20.8,
    race_ethnicity = "Korean (non-Korean individuals excluded).",
    disease_state = paste(
      "Adult liver transplant recipients (94% living-donor in the retrospective",
      "cohort, 100% in the prospective cohort) receiving everolimus twice daily",
      "with tacrolimus, mycophenolate mofetil and/or prednisolone."
    ),
    dose_range = paste(
      "Retrospective: 0.25-2.5 mg every 12 h by clinical judgement with TDM to",
      "a 3-8 ng/mL trough. Prospective: model-informed 1-1.75 mg every 12 h",
      "by albumin, BSA and tacrolimus trough (Table 3)."
    ),
    regions = "Republic of Korea (Seoul National University Hospital).",
    notes = paste(
      "Retrospective cohort: 100 patients, June 2015 - February 2021 (Table 1),",
      "LC-MS/MS whole-blood assay. Prospective single-arm MIPD trial: 20",
      "patients (Table 4), troughs from day 7 to 6 months, electrochemi-",
      "luminescence immunoassay concentrations adjusted to the LC-MS/MS scale",
      "using published data before refitting. Female percentage pooled:",
      "(21 + 4) / 120."
    )
  )

  ini({
    # Final refined estimates, Lee 2025 Table 5 ('Final Population
    # Pharmacokinetic Parameters'); covariate equation forms from the
    # Results covariate equations (printed for the retrospective model, same
    # covariates in the refined model).
    lka <- fixed(log(0.647)); label("Absorption rate constant Ka (1/h)") # Table 5 Ka = 0.647 FIX (fixed from de Wit 2016, Methods ref 29)
    lcl <- log(15.0); label("Apparent oral clearance CL/F at ALB 4.09 g/dL, BSA 1.71 m^2, tacrolimus trough 4.11 ng/mL (L/h)") # Table 5 CL/F = 15.0 L/h (RSE 3.3%)
    lvc <- log(862.0); label("Apparent volume of distribution Vd/F at ALB 4.09 g/dL (L)") # Table 5 Vd/F = 862.0 L (RSE 9.2%)

    cov_alb_cl <- 0.122; label("Exponential albumin coefficient on CL/F (1/(g/dL))") # Table 5 CL ALB = 0.122 (RSE 22.9%)
    cov_bsa_cl <- 0.474; label("Linear BSA coefficient on CL/F (1/m^2)") # Table 5 CL BSA = 0.474 (RSE 91.4%)
    cov_cp_tacrolimus_cl <- -0.026; label("Linear tacrolimus-trough coefficient on CL/F (1/(ng/mL))") # Table 5 CL TAC = -0.026 (RSE 17.9%)
    cov_alb_vc <- 0.101; label("Linear albumin coefficient on Vd/F (1/(g/dL))") # Table 5 Vd ALB = 0.101 (RSE 19.3%)

    etalcl ~ 0.127 # Table 5 omega2 CL/F = 0.127 (36.8% CV)
    etalvc ~ 0.743 # Table 5 omega2 Vd/F = 0.743 (105% CV)

    propSd <- 0.4919; label("Proportional residual error (fraction)") # Table 5 sigma2 proportional = 0.242 -> SD sqrt(0.242) = 0.4919
  })

  model({
    # Paper reports albumin in g/dL; canonical ALB column is g/L.
    alb_gdL <- ALB * 0.1

    # Covariate equations (Results): CL_ALB = exp(theta * (ALB - 4.09)),
    # CL_BSA = 1 + theta * (BSA - 1.71), CL_TAC = 1 - 0.0236 * (TAC - 4.11)
    # in the retrospective print; Vd/F = TV * (1 + theta * (ALB - 4.09)).
    cl_alb <- exp(cov_alb_cl * (alb_gdL - 4.09))
    cl_bsa <- 1 + cov_bsa_cl * (BSA - 1.71)
    cl_tac <- 1 + cov_cp_tacrolimus_cl * (CP_TACROLIMUS_NGML - 4.11)
    vc_alb <- 1 + cov_alb_vc * (alb_gdL - 4.09)

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * cl_alb * cl_bsa * cl_tac
    vc <- exp(lvc + etalvc) * vc_alb
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and vc in L give mg/L; x1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
