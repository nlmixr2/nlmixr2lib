Roshammar_2021_dabigatran <- function() {
  description <- paste(
    "Two-compartment population PK model for total dabigatran after oral",
    "dabigatran etexilate (oral solution, pellets or capsules) in children",
    "from birth to <18 years with venous thromboembolism pooled with healthy",
    "adult males (Roshammar 2021). First-order absorption with an absorption",
    "lag time; ka, lag time and relative bioavailability are",
    "formulation-specific and relative bioavailability also differs between",
    "children and adults. Apparent clearance carries fixed allometric weight",
    "scaling (0.75), a sigmoid postmenstrual-age maturation, a power effect",
    "of BSA-normalised eGFR (Schwartz) and a female factor; all volumes scale",
    "with weight (exponent 1). Combined proportional plus additive residual",
    "error with formulation- and study-phase-specific proportional SDs and",
    "between-subject variability on both residual components."
  )
  reference <- paste(
    "Roshammar D, Huang F, Albisetti M, Bomgaars L, Chalmers E, Luciani M,",
    "Halton J, Mitchell LG, Bergstrand M, Ibrahim MMA, Joseph D,",
    "Tartakovsky I, Gropper S, Brueckmann M, Brandao LR. Pharmacokinetic",
    "modeling and simulation support for age- and weight-adjusted dosing of",
    "dabigatran etexilate in children with venous thromboembolism.",
    "J Thromb Haemost. 2021;19(5):1259-1270. doi:10.1111/jth.15277"
  )
  vignette <- "Roshammar_2021_dabigatran"
  paper_specific_parameters <- c(
    "ltm50_cl"
  )

  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Table S1 estimates the proportional residual SD per formulation group
  # (capsules vs oral solution + pellets) within each study-phase stratum,
  # and the IIV on the proportional residual SD per study-phase stratum.
  paper_specific_residual_sds <- c(
    "propSd_Cc_capsule_phase12",
    "propSd_Cc_noncapsule_phase12",
    "propSd_Cc_capsule_phase23",
    "propSd_Cc_noncapsule_phase23"
  )
  paper_specific_etas <- c("etapropSd_phase12", "etapropSd_phase23")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling (WT/70)^0.75 on CL/F and Q/F and (WT/70)^1 on Vc/F and Vp/F, exponents fixed (Supplementary Appendix, Covariate model; Table S1 footnote).",
      source_name = "WT"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "The model's maturation covariate is postmenstrual age, defined in the paper as postnatal age plus 40 weeks because every child was born at >= 37 weeks of gestation (Methods, Population PK model development). model() forms PMA = PNA + 40 * 7 / 30.4375 months.",
      source_name = "AGE"
    ),
    CRCL = list(
      description = "BSA-normalised estimated glomerular filtration rate (Schwartz formula, used for children and adults)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (CRCL/100)^cov_crcl_cl on CL/F; reference 100 mL/min/1.73 m^2 (Table S1 footnote). Observed range 48.3-466 mL/min/1.73 m^2 (Table 1); no cap is reported.",
      source_name = "eGFR"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "CL/F multiplied by (1 + cov_sexf_cl) in females; Table S1 'SEX on CL/F' = -0.10 is the 'factor for CL/F in females relative to males' (10% lower, Results).",
      source_name = "SEX"
    ),
    FORM_SOLUTION = list(
      description = "Oral-solution formulation indicator (1 = dabigatran etexilate oral solution)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (capsule; FORM_SOLUTION = 0 and FORM_GRANULE = 0)",
      notes = "Comparator and F = 1 anchor is the capsule (Table S1 'FR pediatric capsules' = 'FR adult capsules' = 1.00, fixed). Selects the oral-solution ka, lag time, relative bioavailability and their IIV, and the oral-solution-and-pellets proportional residual SD.",
      source_name = "formulation"
    ),
    FORM_GRANULE = list(
      description = "Pellet (coated-granule) formulation indicator (1 = dabigatran etexilate pellets)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (capsule; FORM_SOLUTION = 0 and FORM_GRANULE = 0)",
      notes = "The paper's 'pellets' are the dabigatran etexilate coated granules sprinkled on food or apple juice. Comparator and F = 1 anchor is the capsule. Selects the pellet ka, lag time, relative bioavailability and their IIV, and the oral-solution-and-pellets proportional residual SD.",
      source_name = "formulation"
    ),
    CHILD = list(
      description = "Paediatric-subject indicator (1 = child aged <18 years in one of the five paediatric VTE studies, 0 = healthy adult in NCT02044367)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy adult)",
      notes = "Selects the paediatric versus adult relative bioavailability of the oral solution and pellets (Table S1 'FR pediatric ...' versus 'FR adult ...') and the paediatric versus adult IIV on pellet bioavailability.",
      source_name = "pediatric/adult study population"
    ),
    STUDY_PHASE3 = list(
      description = "Phase 2b/3 paediatric study indicator (1 = DIVERSITY NCT01895777 or NCT02197416, 0 = the phase 2a paediatric studies or the phase 1 adult study)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phase 1 / phase 2a studies)",
      notes = "Selects the residual-error stratum only: the phase IIb/III proportional SDs (Table S1 'Prop. RUV ..., phase IIb/III') and the phase IIb/III IIV on the proportional residual SD. Touches no structural parameter.",
      source_name = "phase IIb/III"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "dabigatran etexilate", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dabigatran", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dabigatran", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 390L,
    n_studies = 6L,
    n_observations = 4271L,
    age_range = "0.1-39.8 years (children 0.1 to <18 years; healthy adults 20.6-39.8 years)",
    weight_range = "3.7-132.0 kg",
    sex_female_pct = 45.4,
    race_ethnicity = "Predominantly White (children 329 of 358; adults 32 of 32); Black 6, Asian 14 and multiple race 4 children (Table 1 counts excluding the 60 roll-over patients).",
    disease_state = "Children with venous thromboembolism (treatment and secondary prevention) plus healthy adult male volunteers.",
    dose_range = "Children: 12.5-330 mg dabigatran etexilate twice daily by an age- and weight-based (or weight-based for capsules in NCT00844415) algorithm; adults: 150 mg twice daily.",
    regions = "Multinational (Boehringer Ingelheim paediatric VTE programme).",
    notes = paste(
      "358 children from three phase 2a studies (NCT02223260, NCT01083732,",
      "NCT00844415) and two phase 2b/3 studies (DIVERSITY NCT01895777 and",
      "NCT02197416) with 2748 PK observations, plus 32 healthy adult males",
      "from NCT02044367 (oral solution 10, pellets 11, capsules 11) with 1523",
      "PK observations (Table 1). Female percentage = 177 of 390 subjects."
    )
  )

  ini({
    lcl <- log(110); label("Apparent clearance CL/F, 70 kg male, eGFR 100, fully matured (L/h)") # Table S1 'CL/F, L/h' = 110 (RSE 2.70%)
    lvc <- log(1090); label("Apparent central volume Vc/F at 70 kg (L)") # Table S1 'Vc/F, L' = 1090 (RSE 5.11%)
    lq <- log(47.8); label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)") # Table S1 'Q/F, L/h' = 47.8 (RSE 7.93%)
    lvp <- log(496); label("Apparent peripheral volume Vp/F at 70 kg (L)") # Table S1 'Vp/F, L' = 496 (RSE 10.8%)

    cov_wt_cl <- fixed(0.75); label("Allometric weight exponent on CL/F and Q/F (unitless)") # Supplementary Appendix Covariate model: fixed exponent 0.75 for clearances
    cov_wt_vc <- fixed(1); label("Allometric weight exponent on Vc/F and Vp/F (unitless)") # Supplementary Appendix Covariate model: fixed exponent 1 for volumes

    ltm50_cl <- log(10.3575); label("Postmenstrual age at 50% CL/F maturation (month)") # Not printed; back-solved from Results '90% of the full-maturation ... at a postnatal age of 20 months' with HILLCL 2.12: (20 + 40 weeks) / 9^(1/2.12) = 10.36 months (45.0 weeks)
    hill <- 2.12; label("Hill coefficient of the CL/F maturation function (unitless)") # Table S1 'HILLCL' = 2.12 (RSE 22.2%)
    cov_crcl_cl <- 0.2219; label("Power exponent of BSA-normalised eGFR on CL/F (unitless)") # Not printed; back-solved from Results 'CL 15% lower at eGFR 50 vs 104 mL/min/1.73 m2': log(0.85)/log(50/104) = 0.222
    cov_sexf_cl <- -0.10; label("Fractional change in CL/F in females (unitless)") # Table S1 'SEX on CL/F' = -0.10 (RSE 23.2%)

    lka_capsule <- log(0.939); label("Absorption rate constant, capsules (1/h)") # Results ka capsules 0.939 h-1; Table S1 'ka capsules' = 0.94 (RSE 15.3%)
    lka_granule <- log(1.56); label("Absorption rate constant, pellets (1/h)") # Results / Table S1 'ka pellets' = 1.56 (RSE 18.9%)
    lka_solution <- log(1.84); label("Absorption rate constant, oral solution (1/h)") # Results / Table S1 'ka oral solution' = 1.84 (RSE 14.8%)

    ltlag_capsule <- log(0.431); label("Absorption lag time, capsules (h)") # Results 0.431 h; Table S1 'Tlag capsules' = 0.43 (RSE 1.96%)
    ltlag_granule <- log(0.408); label("Absorption lag time, pellets (h)") # Results 0.408 h; Table S1 'Tlag pellets' = 0.41 (RSE 1.30%)
    ltlag_solution <- log(0.300); label("Absorption lag time, oral solution (h)") # Results 0.300 h; Table S1 'Tlag oral solution' = 0.30 (RSE 3.48%)

    lfdepot_capsule <- fixed(log(1)); label("Relative bioavailability, capsules, children and adults, reference (unitless)") # Table S1 'FR pediatric capsules' = 'FR adult capsules' = 1.00 (fixed)
    lfdepot_granule_child <- log(0.62); label("Relative bioavailability, pellets, children (unitless)") # Table S1 'FR pediatric pellets' = 0.62 (RSE 7.52%)
    lfdepot_solution_child <- log(0.69); label("Relative bioavailability, oral solution, children (unitless)") # Table S1 'FR pediatric oral solution' = 0.69 (RSE 7.44%)
    lfdepot_granule_adult <- log(1.25); label("Relative bioavailability, pellets, adults (unitless)") # Table S1 'FR adult pellets' = 1.25 (RSE 15.3%)
    lfdepot_solution_adult <- log(1.16); label("Relative bioavailability, oral solution, adults (unitless)") # Table S1 'FR adult oral solution' = 1.16 (RSE 11.3%)

    propSd_Cc_capsule_phase12 <- 0.09; label("Proportional residual SD, capsules, phase 1/2a studies (fraction)") # Table S1 'Prop. RUV capsules' = 0.09 (RSE 29.1%)
    propSd_Cc_noncapsule_phase12 <- 0.02; label("Proportional residual SD, oral solution and pellets, phase 1/2a studies (fraction)") # Table S1 'Prop. RUV oral solution and pellets' = 0.02 (RSE 33.7%)
    propSd_Cc_capsule_phase23 <- 0.28; label("Proportional residual SD, capsules, phase 2b/3 studies (fraction)") # Table S1 'Prop. RUV capsules, phase IIb/III' = 0.28 (RSE 2.88%)
    propSd_Cc_noncapsule_phase23 <- 0.31; label("Proportional residual SD, oral solution and pellets, phase 2b/3 studies (fraction)") # Table S1 'Prop. RUV oral solution and pellets, phase IIb/III' = 0.31 (RSE 5.73%)
    addSd <- 6.47; label("Additive residual SD (ng/mL)") # Table S1 'Add. RUV, ug/L' = 6.47 (RSE 4.64%)

    etalvc ~ 0.0784 # Table S1 'IIV Vc, CV' 0.28 on the SD scale -> 0.28^2
    etalka_capsule ~ 0.6724 # Table S1 'IIV ka capsules, CV' 0.82 -> 0.82^2
    etalka_granule ~ 0.3721 # Table S1 'IIV ka pellets, CV' 0.61 -> 0.61^2
    etalka_solution ~ 0.3136 # Table S1 'IIV ka oral solution, CV' 0.56 -> 0.56^2
    etalfdepot_capsule ~ 0.09 # Table S1 'IIV FR capsules, CV' 0.30 -> 0.30^2
    etalfdepot_granule_child ~ 0.1849 # Table S1 'IIV FR pellets, CV' 0.43 -> 0.43^2
    etalfdepot_granule_adult ~ 0.1024 # Table S1 'IIV FR adult pellets, CV' 0.32 -> 0.32^2
    etalfdepot_solution ~ 0.0841 # Table S1 'IIV FR oral solution, CV' 0.29 -> 0.29^2
    etapropSd_phase12 ~ 1.3225 # Table S1 'IIV Prop. RUV, CV' 1.15 -> 1.15^2
    etapropSd_phase23 ~ 0.0961 # Table S1 'IIV Prop. RUV, phase IIb/III, CV' 0.31 -> 0.31^2
    etaaddSd ~ 0.0441 # Table S1 'IIV Add. RUV, CV' 0.21 -> 0.21^2
  })
  model({
    # Formulation selector: capsule is the reference (FORM_SOLUTION = FORM_GRANULE = 0)
    form_capsule <- 1 - FORM_SOLUTION - FORM_GRANULE

    # Postmenstrual age (months) = postnatal age + 40 weeks
    pma <- PNA + 40 * 7 / 30.4375
    tm50_cl <- exp(ltm50_cl)
    fmat_cl <- pma^hill / (tm50_cl^hill + pma^hill)

    cl <- exp(lcl) * (WT / 70)^cov_wt_cl * fmat_cl * (CRCL / 100)^cov_crcl_cl * (1 + cov_sexf_cl * SEXF)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc

    ka <- form_capsule * exp(lka_capsule + etalka_capsule) +
      FORM_GRANULE * exp(lka_granule + etalka_granule) +
      FORM_SOLUTION * exp(lka_solution + etalka_solution)
    tlag <- form_capsule * exp(ltlag_capsule) +
      FORM_GRANULE * exp(ltlag_granule) +
      FORM_SOLUTION * exp(ltlag_solution)

    fdepot_granule <- CHILD * exp(lfdepot_granule_child + etalfdepot_granule_child) +
      (1 - CHILD) * exp(lfdepot_granule_adult + etalfdepot_granule_adult)
    fdepot_solution <- (CHILD * exp(lfdepot_solution_child) +
      (1 - CHILD) * exp(lfdepot_solution_adult)) * exp(etalfdepot_solution)
    fdepot <- form_capsule * exp(lfdepot_capsule + etalfdepot_capsule) +
      FORM_GRANULE * fdepot_granule +
      FORM_SOLUTION * fdepot_solution

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag

    # Dose in mg dabigatran etexilate, volumes in L: mg/L x 1000 = ng/mL
    Cc <- 1000 * central / vc

    propSd_phase12 <- form_capsule * propSd_Cc_capsule_phase12 + (1 - form_capsule) * propSd_Cc_noncapsule_phase12
    propSd_phase23 <- form_capsule * propSd_Cc_capsule_phase23 + (1 - form_capsule) * propSd_Cc_noncapsule_phase23
    propSd <- STUDY_PHASE3 * propSd_phase23 * exp(etapropSd_phase23) +
      (1 - STUDY_PHASE3) * propSd_phase12 * exp(etapropSd_phase12)
    addSdCc <- addSd * exp(etaaddSd)
    Cc ~ prop(propSd) + add(addSdCc) + combined2()
  })
}
