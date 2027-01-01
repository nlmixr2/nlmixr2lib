Chen_2026_busulfan <- function() {
  description <- "Two-compartment IV popPK model for busulfan in Chinese pediatric allogeneic hematopoietic stem cell transplantation recipients, with allometric body-weight scaling (exponent fixed at 0.75) and a postnatal-age sigmoid maturation function on CL, linear body-weight scaling on V1, and correlated IIV on CL and V1 (Chen 2026)."
  reference <- "Chen Y, Jiang W, Wang P, Yu L, Qian X, Wang G, Cai J, Hu M, Zhai X, Li Z. Population pharmacokinetics and model-informed precision dosing of busulfan in Chinese pediatric allogeneic hematopoietic stem cell transplantation: a prospective real-world cohort study. Front Pharmacol. 2026;17:1974352. doi:10.3389/fphar.2026.1974352"
  vignette <- "Chen_2026_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c("age50_cl")

  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed at baseline. Allometric scaling on CL with the exponent fixed at 0.75 and linear scaling on V1, both referenced to a 70 kg adult (Equation 3; Table 3 final-model equations).",
      source_name = "BW"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the sigmoid maturation of CL, 1 / (1 + (AGE / TM50)^-gamma) (Equation 4; Table 3). The paper used postnatal age because gestational age was not recorded (Discussion).",
      source_name = "Age"
    )
  )

  # Screened in the forward-inclusion / backward-elimination search after body
  # weight and age were included a priori, and not retained (Results: 'no
  # additional covariates significantly improved model performance';
  # Discussion). Documentation only.
  covariatesDataExcluded <- list(
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Not a significant predictor of CL (Discussion).",
      source_name = "ALT"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Not a significant predictor of CL (Discussion).",
      source_name = "AST"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Not a significant predictor of CL (Discussion).",
      source_name = "Scr"
    ),
    CRCL = list(
      description = "Creatinine clearance (Schwartz equation)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Estimated with the Schwartz formula (k = 0.45 / 0.55 / 0.7 by age and sex; Methods). Not a significant predictor of CL (Discussion).",
      source_name = "CLCR"
    ),
    CONMED_FLUDARABINE = list(
      description = "Concomitant fludarabine in the conditioning regimen",
      units = "(binary)",
      type = "binary",
      notes = "No significant effect of fludarabine co-administration on CL (Discussion).",
      source_name = "fludarabine"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 290,
    n_subjects_model_building = 210,
    n_subjects_internal_evaluation = 80,
    n_studies = 1,
    n_centers = 1,
    n_observations = 1543,
    age_range = "0.2-17.2 years (model-building median 2.7); 0.3-17.3 years in the evaluation cohort",
    weight_range = "2.9-70.0 kg (model-building median 12.5); 4.3-55.3 kg in the evaluation cohort",
    sex_female_pct = 27.0,
    race_ethnicity = "Chinese",
    disease_state = "Pediatric (< 18 years) allogeneic hematopoietic stem cell transplantation recipients receiving IV busulfan conditioning; predominantly non-malignant disorders (272 of 290)",
    dose_range = "0.5-1.5 mg/kg per dose as a 2 h IV infusion every 6 h for 12 doses",
    regions = "China (Children's Hospital of Fudan University, Shanghai)",
    notes = "Prospective single-centre cohort, August 2020 to January 2026 (Methods). Before November 2021: samples at 2, 2.5, 3, 4 and 6 h after the start of the first infusion, troughs before the 6th or 12th dose, and terminal samples after the 12th dose; afterwards 2, 3, 4 and 6 h only. Plasma HPLC-MS/MS, LLOQ 10 ng/mL. Female percentage is (61 + 17) / 290 from Table 1. The model was fitted to the 210-patient model-building cohort; the 80-patient cohort was held out for internal evaluation (Results; Table 1)."
  )

  ini({
    # Table 3 final model. CL = theta1 * (BW/70)^0.75 * 1 / (1 + (Age/theta5)^-theta6);
    # V1 = theta2 * BW/70; Q = theta3; V2 = theta4.
    lcl <- log(12.4); label("Clearance for a 70 kg mature individual (L/h)") # Table 3 theta1 = 12.4 L/h (RSE 10.4%)
    lvc <- log(40.8); label("Central volume of distribution for a 70 kg individual (L)") # Table 3 theta2 = 40.8 L (RSE 4.2%)
    lq <- log(0.897); label("Inter-compartmental clearance (L/h)") # Table 3 theta3 = 0.897 L/h (RSE 27.4%)
    lvp <- log(1.27); label("Peripheral volume of distribution (L)") # Table 3 theta4 = 1.27 L (RSE 20.8%)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # Methods Equation 3: k1 fixed to 0.75; Table 3 CL equation

    age50_cl <- 0.217; label("Postnatal age at which CL reaches 50% of the mature value (year)") # Table 3 theta5 = 0.217 years (RSE 36.6%)
    hill_cl <- 0.6; label("Hill coefficient of the CL maturation function (unitless)") # Table 3 theta6 = 0.6 (RSE 34.0%)

    # IIV (exponential, Equation 1). Table 3 'CL (%CV)' 31.1 and 'V1 (%CV)' 26.9
    # are read as sqrt(omega^2), so omega^2 = 0.311^2 and 0.269^2; this reading
    # reproduces the printed covariance 0.055 and correlation 0.661 together
    # (0.661 * 0.311 * 0.269 = 0.0553).
    etalcl + etalvc ~ c(
      0.096721,
      0.055, 0.072361
    ) # Table 3: CL 31.1 %CV -> 0.311^2; Cov(CL, V1) = 0.055; V1 26.9 %CV -> 0.269^2

    propSd <- 0.179; label("Proportional residual error (fraction)") # Table 3 'Proportional (%CV)' = 17.9
  })

  model({
    # Sigmoid maturation of CL on postnatal age (Equation 4; Table 2 footnote).
    fmat <- 1 / (1 + (AGE / age50_cl)^(-hill_cl))

    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * fmat
    vc <- exp(lvc + etalvc) * (WT / 70)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
