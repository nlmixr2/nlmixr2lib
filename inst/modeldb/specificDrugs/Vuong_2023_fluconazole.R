Vuong_2023_fluconazole <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for fluconazole in",
    "critically ill adult ICU patients from an eight-study individual patient",
    "data meta-analysis (Vuong 2023, PAGE 31 Abstr 10666). Clearance switches",
    "on time-varying CRRT state between a CRRT clearance (1.71 L/h) and a",
    "non-CRRT clearance (0.66 L/h) scaled by time-varying CKD-EPI eGFR",
    "((CRCL / 91.55)^0.696). Central volume (42.5 L) scales with time-varying",
    "Boer lean body mass ((LBM / 58.05)^1.26), with combined additive and",
    "proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Vuong ML, Elkayal O, Alffenaar JC, Debaveye Y, Wauters J, Mertens B,",
    "Boonstra JM, Roberts JA, Bergner R, Buijk S, Sandaradura I,",
    "Bruggemann RJ, Schouten JA, Spriet I, Dreesen E. Population",
    "pharmacokinetics of fluconazole in critically ill patients: an",
    "individual patient data meta-analysis. PAGE 31 (2023) Abstr 10666",
    "[www.page-meeting.org/?abstract=10666].",
    sep = " "
  )
  vignette <- "Vuong_2023_fluconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "fluconazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fluconazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    LBM = list(
      description = "Time-varying lean body mass calculated by Boer's 1984 formula (labelled FFM in Vuong 2023)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Vuong 2023 Methods defines this covariate as 'fat-free mass (FFM;",
        "approximated by lean body weight calculated using Boer's formula",
        "[14])'. Mapped to canonical LBM (rather than FFM, which is reserved",
        "for the Janmahasatian formula) because the covariate register",
        "discriminates LBM from FFM by the estimating equation; no value",
        "transformation (kg to kg). Time-varying per time point j (Eq. 1);",
        "scales Vc as (LBM / 58.05)^1.26. Reported cohort range 31.97-87.44",
        "kg; reference value 58.05 kg (Eq. 1). Median imputation was used for",
        "patient-level covariate missingness.",
        sep = " "
      ),
      source_name = "FFM"
    ),
    CRCL = list(
      description = "Time-varying estimated glomerular filtration rate calculated with the CKD-EPI equation (BSA-normalized)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Vuong 2023 Eq. 2 covariate eGFR_CKD-EPI in mL/min/1.73 m^2",
        "(BSA-normalized; stored under canonical CRCL per the covariate",
        "register). Time-varying per time point j; scales CL_no CRRT as",
        "(CRCL / 91.55)^0.696 when RRT_CRRT_ACTIVE = 0. Reported cohort range",
        "6.38-257.30 mL/min/1.73 m^2; reference value 91.55 mL/min/1.73 m^2",
        "(Eq. 2). Not applied while on CRRT (RRT_CRRT_ACTIVE = 1); supply any",
        "non-negative finite value (e.g., 91.55) during CRRT periods. Median",
        "imputation was used for patient-level covariate missingness.",
        sep = " "
      ),
      source_name = "eGFR_CKD-EPI"
    ),
    RRT_CRRT_ACTIVE = list(
      description = "Time-varying binary indicator for continuous renal replacement therapy (1 = on CRRT, 0 = not on CRRT)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not on CRRT)",
      notes = paste(
        "Switches clearance between CL_CRRT (lcl_crrt_on = log(1.71) L/h,",
        "IIV 45.6% CV, no covariate effect) when RRT_CRRT_ACTIVE = 1 and",
        "CL_no CRRT (lcl_crrt_off = log(0.66) L/h, IIV 49.1% CV, scaled by",
        "(CRCL / 91.55)^0.696) when RRT_CRRT_ACTIVE = 0. Encoded as",
        "RRT_CRRT_ACTIVE rather than RRT_CRRT_STATUS so a subject can switch",
        "on and off CRRT over time.",
        sep = " "
      ),
      source_name = "CRRT"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Time-varying total body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened in two-way stepwise covariate modelling (alpha_forward =",
        "0.010, alpha_backward = 0.001; Methods) and not retained in the final",
        "model; no baseline summary reported in abstract.",
        sep = " "
      )
    ),
    BMI = list(
      description = "Time-varying body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = paste(
        "Screened in two-way stepwise covariate modelling (alpha_forward =",
        "0.010, alpha_backward = 0.001; Methods) and not retained in the final",
        "model; no baseline summary reported in abstract.",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 177L,
    n_studies = 8L,
    n_observations = 1616L,
    age_range = "not reported in abstract",
    weight_range = "not reported in abstract",
    lbm_range = "31.97-87.44 kg (Boer formula, labelled FFM in abstract; reference 58.05 kg in Eq. 1)",
    renal_function = paste(
      "eGFR (CKD-EPI) range 6.38-257.30 mL/min/1.73 m^2 (reference 91.55",
      "mL/min/1.73 m^2 in Eq. 2); includes critically ill ICU patients with",
      "augmented renal clearance and patients receiving CRRT.",
      sep = " "
    ),
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract",
    disease_state = paste(
      "Critically ill adult ICU patients receiving intravenous fluconazole",
      "for prevention or treatment of invasive candidiasis (pooled individual",
      "patient data meta-analysis of 8 prospective observational PK studies).",
      sep = " "
    ),
    dose_range = "Intravenous fluconazole; specific dosing regimens not reported in abstract.",
    regions = paste(
      "Multinational (8 clinical centres across Belgium, the Netherlands,",
      "Australia, France, and Germany per cited studies and author",
      "affiliations).",
      sep = " "
    ),
    sampling = paste(
      "1616 plasma samples from 177 ICU patients, of which 392 (24.3%) were",
      "trough samples (Results). Cmin target attainment of 7.5 vs 15 mg/L",
      "was 64% vs 18% on day 1 and 81% vs 53% during the overall treatment",
      "period.",
      sep = " "
    ),
    protein_binding = "Plasma protein binding cited in Introduction as approximately 11-12% (not fitted; total plasma concentrations modelled).",
    notes = paste(
      "Source is a PAGE 31 (2023) conference abstract (Abstr 10666); baseline",
      "demographics (age, total body weight, sex, race, CRRT subgroup size)",
      "and dosing regimens are not reported in the abstract. Fitted in NONMEM",
      "7.5 with two-way stepwise covariate modelling (alpha_forward = 0.010,",
      "alpha_backward = 0.001), median imputation for patient-level missing",
      "covariates, and pcVPC (1000 replicates) evaluation. A subsequent full",
      "article on this study was published in Infection 2026;54(1):299-313",
      "(doi:10.1007/s15010-025-02663-0) and was not used for this extraction.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (Vuong 2023 PAGE 31 Abstr 10666, Results and Eqs. 1-2).
    lcl_crrt_on  <- log(1.71); label("Clearance while on CRRT (L/h)")                                    # Results: CL_CRRT = 1.71 L/h [RSE 8.1%]
    lcl_crrt_off <- log(0.66); label("Clearance while not on CRRT at eGFR 91.55 mL/min/1.73 m^2 (L/h)")  # Results and Eq. 2: CL_no CRRT = 0.66 L/h [RSE 4.9%]
    lq           <- log(9.40); label("Intercompartmental clearance Q (L/h)")                             # Results: Q = 9.40 L/h [RSE 31.4%]
    lvc          <- log(42.5); label("Central volume of distribution at Boer LBM 58.05 kg (L)")          # Results and Eq. 1: Vc = 42.5 L [RSE 7.5%]
    lvp          <- log(7.4);  label("Peripheral volume of distribution Vp (L)")                         # Results: Vp = 7.4 L [RSE 38.1%]

    # Covariate effects estimated via two-way stepwise covariate modelling (Eqs. 1-2).
    cov_lbm_vc           <- 1.26;  label("Power exponent of Boer LBM on central volume (unitless)")        # Eq. 1: (FFM / 58.05 kg)^1.26
    cov_crcl_cl_crrt_off <- 0.696; label("Power exponent of CKD-EPI eGFR on non-CRRT clearance (unitless)") # Eq. 2: (eGFR_CKD-EPI / 91.55)^0.696

    # Inter-individual variability (Results and Eqs. 1-2).
    # Eqs. 1-2 print eta ~ N(0, 0.265) and N(0, 0.216) as variances (omega^2),
    # matching the Results CVs via sqrt(exp(omega^2) - 1): 55.08% (55.1% CV)
    # and 49.10% (49.1% CV). CL_CRRT IIV is reported as 45.6% CV -> log(1 + 0.456^2) = 0.1889.
    # No IIV reported on Q or Vp, and no off-diagonal omega covariances reported.
    etalcl_crrt_on  ~ log(1 + 0.456^2) # Results: IIV in CL_CRRT = 45.6% CV; omega^2 = log(1 + 0.456^2) = 0.1889
    etalcl_crrt_off ~ 0.216            # Eq. 2: eta ~ N(0, 0.216) variance; matches Results 49.1% CV
    etalvc          ~ 0.265            # Eq. 1: eta ~ N(0, 0.265) variance; matches Results 55.1% CV

    # Combined residual unexplained variability (Results).
    addSd  <- 0.796; label("Additive residual error (mg/L)")        # Results: additive error +/-0.796 mg/L
    propSd <- 0.139; label("Proportional residual error (fraction)") # Results: proportional error 13.9% CV
  })

  model({
    # Individual PK parameters (Eqs. 1-2 and Results).
    # Clearance switches on time-varying CRRT state (RRT_CRRT_ACTIVE = 1 on CRRT, 0 off CRRT).
    cl_crrt_on  <- exp(lcl_crrt_on + etalcl_crrt_on)
    cl_crrt_off <- exp(lcl_crrt_off + etalcl_crrt_off) * (CRCL / 91.55)^cov_crcl_cl_crrt_off
    cl          <- cl_crrt_on * RRT_CRRT_ACTIVE + cl_crrt_off * (1 - RRT_CRRT_ACTIVE)
    q           <- exp(lq)
    vc          <- exp(lvc + etalvc) * (LBM / 58.05)^cov_lbm_vc
    vp          <- exp(lvp)

    # Micro-constants (1/h).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV PK ODEs (amounts in mg, volumes in L, time in h).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                  k12 * central - k21 * peripheral1

    # Total plasma fluconazole concentration (mg/L) and combined RUV.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
