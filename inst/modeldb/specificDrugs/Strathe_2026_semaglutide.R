Strathe_2026_semaglutide <- function() {
  description <- "One-compartment population PK model for once-weekly subcutaneous semaglutide with first-order absorption, fitted jointly to adolescents with obesity (STEP TEENS) and adults with overweight or obesity (STEP 1); body weight, sex, Hispanic ethnicity and prediabetes on CL/F, body weight on V/F, and a study-specific proportional residual error (Strathe 2026)."
  reference <- "Strathe A, Bomberg EM, Jensch G, Kildegaard J, Harder-Lauridsen NM, Weghuber D, Overgaard RV. Efficacy, Safety and Pharmacokinetics of Semaglutide 1.7 mg for Obesity Treatment in Adolescents: A Model-Informed Drug Development Approach. Diabetes Obes Metab. 2026;28:4926-4934. doi:10.1111/dom.70678"
  vignette <- "Strathe_2026_semaglutide"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/L")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F (exponent 0.885) and V/F (exponent 0.806), Supplement Table S3. The reference weight is not printed in Table S3; 100 kg is pinned by the paper's own printed relative exposures (Results, 'Population PK Models'): (147/100)^-0.885 = 0.711 (printed 0.71) and (76/100)^-0.885 = 1.275 (printed 1.28), whereas an 85 kg reference would give 0.616 and 1.104. Baseline value, time-fixed.",
      source_name = "BW"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female)",
      notes = "Table S3 labels CL.sex = 1.08 only as 'Sex factor on CL/F'. Female is taken as the reference, so the factor applies to males as 1.08^(1 - SEXF): this follows the same sponsor's coding in this paper's own Tables S4/S5 ('Sex (male) factor') and in the sibling semaglutide and liraglutide models (Overgaard 2019, Carlsson Petri 2018, Carlsson Petri 2021).",
      source_name = "SEX"
    ),
    RACE_HISPANIC = list(
      description = "Hispanic or Latino ethnicity indicator, 1 = Hispanic or Latino, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not Hispanic or Latino)",
      notes = "Table S3 'Ethnicity factor on CL/F (Hispanic or Latino)' = 1.05, applied as 1.05^RACE_HISPANIC. The paper reports ethnicity as a dimension separate from race; the 1/0 encoding is the canonical one.",
      source_name = "ETHNIC"
    ),
    DIS_PREDIAB = list(
      description = "Prediabetes at baseline, 1 = prediabetes, 0 = normoglycaemia",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normoglycaemia)",
      notes = "Table S3 'Glycemic status factor on CL/F (prediabetes)' = 1.03, applied as 1.03^DIS_PREDIAB. The joint model was fitted to STEP 1 (adults without type 2 diabetes) and STEP TEENS; Table S3 prints no type 2 diabetes factor, so subjects with type 2 diabetes are outside the covariate model as published.",
      source_name = "GLYC"
    ),
    ADOLESCENT = list(
      description = "Adolescent (STEP TEENS, 12 to <18 years) versus adult (STEP 1) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (adult, STEP 1)",
      notes = "Selects the study-specific proportional residual error of Table S3 (STEP 1 26.6%, STEP TEENS 31.1%). In this joint data set the cohort and the study coincide exactly (all adolescents are from STEP TEENS and all adults from STEP 1), so one indicator selects both. It has no effect on the structural parameters.",
      source_name = "STUDY"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "semaglutide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "semaglutide", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 2162L, # STEP TEENS 201 + STEP 1 1961 (Supplement Table S2; the joint PK model used these two studies)
    n_studies = 2L, # STEP TEENS (NN9536-4451) and STEP 1 (NN9536-4373); Supplement Methods, 'Population PK models'
    age_range = "12-86 years (STEP TEENS 12-18, mean 15.2; STEP 1 18-86, mean 46.5)", # Supplement Table S2
    weight_range = "61-245.6 kg (STEP TEENS 61-211.9, mean 107.5 SD 24.5; STEP 1 61.8-245.6, mean 105.3 SD 21.9)", # Supplement Table S2
    bmi_range = "26.5-83 kg/m^2 (STEP TEENS mean 37, STEP 1 mean 37.9)", # Supplement Table S2
    sex_female_pct = 73.0, # (125 + 1453) / 2162, Supplement Table S2
    race_ethnicity = c(White = 75.4, Asian = 12.3, Black = 5.9, Other = 6.4, Hispanic_or_Latino = 11.9), # Supplement Table S2, STEP TEENS + STEP 1 pooled (Hispanic is an ethnicity, reported separately from race)
    disease_state = "Adolescents (12 to <18 years) with obesity, or overweight with at least one obesity-related complication (STEP TEENS), and adults without type 2 diabetes with obesity or overweight with a weight-related comorbidity (STEP 1).",
    dose_range = "Semaglutide 0.25 to 2.4 mg once weekly SC: 4-weekly escalation 0.25, 0.5, 1.0, 1.7 mg to a 2.4 mg maintenance dose (maximum tolerated dose allowed in STEP TEENS), for 68 weeks.",
    regions = "Multinational (STEP programme).",
    trials = c("STEP TEENS (NN9536-4451)", "STEP 1 (NN9536-4373)"),
    notes = "Demographics from Supplement Table S2. The exposure-response models of Tables S4/S5 also used Phase 2 (NN9536-4153), STEP 2 and STEP 6; those are not part of this PK model."
  )

  ini({
    lka <- log(0.0565); label("First-order absorption rate constant (1/h)") # Supplement Table S3, KA = 0.0565 1/h (RSE 12.6%)
    lcl <- log(0.0415); label("Apparent clearance CL/F for a 100 kg female, non-Hispanic, normoglycaemic subject (L/h)") # Supplement Table S3, CL/F = 0.0415 L/h (RSE 0.87%)
    lvc <- log(11.3); label("Apparent volume of distribution V/F at 100 kg (L)") # Supplement Table S3, V/F = 11.3 L (RSE 1.86%)

    cov_wt_cl <- 0.885; label("Power exponent of baseline body weight on CL/F (unitless)") # Supplement Table S3, CL.BW = 0.885 (RSE 3.33%)
    cov_wt_vc <- 0.806; label("Power exponent of baseline body weight on V/F (unitless)") # Supplement Table S3, V.BW = 0.806 (RSE 10.3%)
    cov_sex_cl <- 1.08; label("Male-to-female CL/F ratio, applied as ratio^(1 - SEXF) (unitless)") # Supplement Table S3, CL.sex = 1.08 (RSE 1.31%)
    cov_hisp_cl <- 1.05; label("Hispanic-to-non-Hispanic CL/F ratio (unitless)") # Supplement Table S3, CL.hisp = 1.05 (RSE 2.15%)
    cov_prediab_cl <- 1.03; label("Prediabetes-to-normoglycaemia CL/F ratio (unitless)") # Supplement Table S3, CL.predia = 1.03 (RSE 1.1%)

    # Table S3 note: %CV = 100 * sqrt(exp(omega^2) - 1), so omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.179^2) # Supplement Table S3, IIV CL/F 17.9% CV
    etalvc ~ log(1 + 0.350^2) # Supplement Table S3, IIV V/F 35% CV

    propSd_Cc_study1 <- 0.266; label("Proportional residual error, STEP 1 adults (fraction)") # Supplement Table S3, 'Prop. Error STEP 1' = 26.6%
    propSd_Cc_study2 <- 0.311; label("Proportional residual error, STEP TEENS adolescents (fraction)") # Supplement Table S3, 'Prop. Error STEP TEENS' = 31.1%
  })

  model({
    # Covariate model on CL/F (Supplement Table S3); reference subject: 100 kg,
    # female, not Hispanic or Latino, normoglycaemic.
    cl_cov <- (WT / 100)^cov_wt_cl *
      cov_sex_cl^(1 - SEXF) *
      cov_hisp_cl^RACE_HISPANIC *
      cov_prediab_cl^DIS_PREDIAB

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * cl_cov
    vc <- exp(lvc + etalvc) * (WT / 100)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # central is in mg and vc in L; semaglutide molecular weight 4113.6 g/mol
    # (C187H291N45O59), so 1 mg/L = 1e6 / 4113.6 = 243.1 nmol/L.
    Cc <- central / vc * 1e6 / 4113.6

    # STEP 1 and STEP TEENS residual errors; ADOLESCENT = 1 exactly for STEP TEENS.
    propSd <- propSd_Cc_study1 * (1 - ADOLESCENT) + propSd_Cc_study2 * ADOLESCENT
    Cc ~ prop(propSd)
  })
}
