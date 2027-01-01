Lee_2025_everolimus_retrospective <- function() {
  description <- "Retrospective one-compartment population PK model with first-order absorption (ka fixed) for oral everolimus in Korean adult liver transplant recipients (Lee 2025, Table 2 and printed covariate equations; 100 retrospective patients). This is the model the authors used to derive the model-informed precision dosing table (Table 3) that was prospectively validated; the refined model fitted after adding the prospective data is Lee_2025_everolimus. Apparent oral clearance carries an exponential serum-albumin effect and linear body-surface-area and tacrolimus-trough effects; the apparent volume carries a linear serum-albumin effect. Everolimus is assayed in whole blood and concentrations are in ng/mL."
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
        "population median printed in the paper's covariate equations.",
        "Retrospective",
        "cohort 3.89 +/- 0.50 g/dL (Table 1, N = 85)."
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
        "population median printed in the paper's covariate equations.",
        "Retrospective",
        "cohort 1.7 +/- 0.1 m^2 (Table 1). The paper does not name the BSA",
        "formula."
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
        "equations. Retrospective",
        "cohort 8.29 +/- 9.80 ng/mL (Table 1, N = 79). The paper does not",
        "state how records",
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
    n_subjects = 100L,
    n_studies = 1L,
    n_observations = "1,130 everolimus whole-blood trough concentrations (Results).",
    age_range = "22-75 years (Table 1)",
    age_median = "58 years (Table 1)",
    weight_median = "64.4 +/- 8.8 kg (mean +/- SD; Table 1)",
    bsa_median = "1.7 +/- 0.1 m^2 (mean +/- SD; Table 1)",
    sex_female_pct = 21,
    race_ethnicity = "Korean (non-Korean individuals excluded).",
    disease_state = paste(
      "Adult liver transplant recipients (94% living-donor, 75% with",
      "hepatocellular carcinoma) receiving everolimus twice daily with",
      "tacrolimus, mycophenolate mofetil and/or prednisolone (Table 1)."
    ),
    dose_range = paste(
      "0.25-2.5 mg every 12 h by clinical judgement, adjusted by TDM to a",
      "3-8 ng/mL trough (Methods)."
    ),
    regions = "Republic of Korea (Seoul National University Hospital).",
    notes = paste(
      "Retrospective cohort, June 2015 - February 2021 (Table 1); everolimus",
      "started on average 82.8 days after transplantation; troughs from",
      "outpatient visits over one year, LC-MS/MS whole-blood assay."
    )
  )

  ini({
    # Retrospective-model estimates, Lee 2025 Table 2 ('Population
    # Pharmacokinetic Parameters'), identical to the values printed in the
    # Results covariate equations.
    lka <- fixed(log(0.647)); label("Absorption rate constant Ka (1/h)") # Table 2 / Results equation Ka = 0.647 FIX (fixed from de Wit 2016, Methods ref 29)
    lcl <- log(14.7); label("Apparent oral clearance CL/F at ALB 4.09 g/dL, BSA 1.71 m^2, tacrolimus trough 4.11 ng/mL (L/h)") # Table 2 CL/F = 14.7 L/h (RSE 4.1%); Results equation 14.7
    lvc <- log(857.0); label("Apparent volume of distribution Vd/F at ALB 4.09 g/dL (L)") # Table 2 Vd/F = 857.0 L (RSE 10.3%); Results equation 857

    cov_alb_cl <- 0.115; label("Exponential albumin coefficient on CL/F (1/(g/dL))") # Table 2 CL ALB = 0.115 (RSE 5.6%); Results equation exp(0.115 x (ALB - 4.09))
    cov_bsa_cl <- 0.492; label("Linear BSA coefficient on CL/F (1/m^2)") # Table 2 CL BSA = 0.492 (RSE 101%); Results equation 1 + 0.492 x (BSA - 1.71)
    cov_cp_tacrolimus_cl <- -0.0236; label("Linear tacrolimus-trough coefficient on CL/F (1/(ng/mL))") # Table 2 CL TAC = -0.0236 (RSE 23.8%); Results equation 1 - 0.0236 x (TAC - 4.11)
    cov_alb_vc <- 0.112; label("Linear albumin coefficient on Vd/F (1/(g/dL))") # Table 2 Vd ALB = 0.112 (RSE 14.4%); Results equation 857 x (1 + 0.112 x (ALB - 4.09))

    etalcl ~ 0.146 # Table 2 omega2 CL/F = 0.146 (39.6% CV); Results equation exp(0.146)
    etalvc ~ 0.777 # Table 2 omega2 Vd/F = 0.777 (108.4% CV); Results equation exp(0.777)

    propSd <- 0.4930; label("Proportional residual error (fraction)") # Table 2 sigma2 proportional = 0.243 -> SD sqrt(0.243) = 0.4930
  })

  model({
    # Paper reports albumin in g/dL; canonical ALB column is g/L.
    alb_gdL <- ALB * 0.1

    # Covariate equations (Results): CL_ALB = exp(0.115 * (ALB - 4.09)),
    # CL_BSA = 1 + 0.492 * (BSA - 1.71), CL_TAC = 1 - 0.0236 * (TAC - 4.11),
    # Vd/F = 857 * (1 + 0.112 * (ALB - 4.09)).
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
