Nijstad_2022_dexamethasone_aprepitant <- function() {
  description <- paste(
    "Integrated population PK model of intravenous/oral dexamethasone and its",
    "drug-drug interaction with (fos)aprepitant in children receiving antiemetic",
    "therapy for chemotherapy-induced nausea and vomiting (Nijstad 2022).",
    "Dexamethasone is a two-compartment model with first-order absorption; its",
    "clearance is scaled by the relative amount of active CYP3A4 enzyme, which",
    "aprepitant reversibly inactivates in an enzyme-turnover sub-model (active",
    "fraction converted to inactive at a rate proportional to the aprepitant",
    "central concentration and reactivated first-order). Aprepitant PK is a",
    "one-compartment model with a three-transit-compartment absorption chain,",
    "fixed from the companion model (Nijstad 2022, J Oncol Pharm Pract).",
    "Allometric body-weight scaling is applied a priori to all disposition",
    "parameters of both drugs."
  )
  reference <- paste(
    "Nijstad AL, de Vos-Kerkhof E, Enters-Weijnen CF, van de Wetering MD,",
    "Tissing WJE, Tibben MM, Rosing H, Lalmohamed A, Huitema ADR, Zwaan CM.",
    "Overestimation of the effect of (fos)aprepitant on intravenous dexamethasone",
    "pharmacokinetics requires adaptation of the guidelines for children with",
    "chemotherapy-induced nausea and vomiting. Support Care Cancer. 2022;30(12):",
    "9991-9999. doi:10.1007/s00520-022-07423-6.",
    "Aprepitant sub-model (fixed): Nijstad AL, de Vos-Kerkhof E, Enters-Weijnen CF,",
    "et al. A simple extemporaneous oral suspension of aprepitant yields sufficient",
    "pharmacokinetic exposure in children. J Oncol Pharm Pract. 2023;29(4):899-904.",
    "doi:10.1177/10781552221089243.",
    "Enzyme-turnover DDI mechanism: Huitema ADR, Mathot RAA, Tibben MM, et al.",
    "J Pharmacokinet Pharmacodyn. 2001;28(3):211-230. doi:10.1023/A:1011543508731."
  )
  vignette <- "Nijstad_2022_dexamethasone_aprepitant"
  dosing <- c("depot", "central", "depot_aprepitant", "central_aprepitant")
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  paper_specific_parameters <- c("lkreac")

  compartmentData <- list(
    depot = list(analyte = "dexamethasone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dexamethasone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dexamethasone", units = "mg", specimen = "tissue", verified = TRUE),
    depot_aprepitant = list(analyte = "aprepitant", units = "mg", specimen = "administration site", verified = TRUE),
    transit1_aprepitant = list(analyte = "aprepitant", units = "mg", specimen = "administration site", verified = TRUE),
    transit2_aprepitant = list(analyte = "aprepitant", units = "mg", specimen = "administration site", verified = TRUE),
    transit3_aprepitant = list(analyte = "aprepitant", units = "mg", specimen = "administration site", verified = TRUE),
    central_aprepitant = list(analyte = "aprepitant", units = "mg", specimen = "plasma", verified = TRUE),
    enzyme_3a4 = list(
      analyte = "active CYP3A4 (relative amount)",
      units = "(fraction of baseline)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of both drugs' disposition on a 70 kg reference,",
        "with theory-based fixed exponents (0.75 on clearances, 1 on volumes;",
        "West 1997). Cohort median 29.5 kg, range 8.4-74.1 kg (Table 2)."
      ),
      source_name = "WT"
    ),
    FORM_SUSPENSION = list(
      description = "Aprepitant extemporaneous oral suspension indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = aprepitant capsule (oral reference)",
      notes = paste(
        "1 = aprepitant given as the extemporaneous 10 mg/mL oral suspension,",
        "which shortens the aprepitant mean absorption time to 0.606 of the",
        "capsule value (companion model, J Oncol Pharm Pract 2023 Table 2).",
        "Per-dose-record indicator with no effect on intravenous fosaprepitant",
        "doses (which enter central_aprepitant directly)."
      ),
      source_name = "FORM"
    ),
    OCC = list(
      description = "Dexamethasone dosing/sampling occasion for inter-occasion variability",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a; decomposed into binary indicators oc1..oc4",
      notes = paste(
        "Each dexamethasone dose and its subsequent sampling window is a separate",
        "occasion (Methods, 'Dexamethasone model development'). Decomposed inside",
        "model() into binary indicators oc1..oc4 multiplexing the IOV etas on",
        "log-CL and log-Vc. Pass OCC = 1 for a single-dose simulation."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 65L,
    n_studies = 1L,
    age_range = "0.6-17.9 years",
    age_median = "8.8 years",
    weight_range = "8.4-74.1 kg",
    weight_median = "29.5 kg",
    sex_female_pct = 40,
    disease_state = paste(
      "Pediatric oncology patients receiving moderately or highly emetogenic",
      "chemotherapy (various solid tumours and leukaemias) with antiemetic",
      "dexamethasone with or without (fos)aprepitant"
    ),
    dose_range = paste(
      "Dexamethasone 2-6 mg/m2 iv/po (BID or QID); aprepitant 3 mg/kg (max 125 mg)",
      "day 1 then 2 mg/kg (max 80 mg) po, or iv fosaprepitant 3 mg/kg (max 115 mg)",
      "day 1 then 2 mg/kg (max 80 mg) (Table 1)"
    ),
    regions = "Netherlands (Princess Maxima Center for Pediatric Oncology)",
    notes = paste(
      "305 dexamethasone plasma concentrations; 62/65 (95%) received intravenous",
      "dexamethasone, 47/65 received concomitant (fos)aprepitant. Baseline",
      "demographics in Table 2. NONMEM 7.3.0, FOCE-I."
    )
  )

  ini({
    # --- Dexamethasone disposition (Table 3; typical values at 70 kg) ---
    lcl <- log(23.3); label("Dexamethasone clearance CL (L/h)") # Table 3 'CL_dex,70kg' 23.3 L/h (95% CI 20.4-26.0)
    lvc <- log(51.0); label("Dexamethasone central volume Vc (L)") # Table 3 'Vc_dex,70kg' 51.0 L (95% CI 43.1-63.2)
    lvp <- log(42.5); label("Dexamethasone peripheral volume Vp (L)") # Table 3 'Vp_dex,70kg' 42.5 L (95% CI 36.2-47.4)
    lq <- log(47.6); label("Dexamethasone intercompartmental clearance Q (L/h)") # Table 3 'Q_dex,70kg' 47.6 L/h (95% CI 40.1-57.9)
    lka <- fixed(log(1.5)); label("Dexamethasone absorption rate constant ka (1/h)") # Results 'ka was fixed to 1.5 h-1' (refs 36, 37)

    # --- CYP3A4 enzyme-turnover DDI driven by aprepitant (Table 3) ---
    lslope_kinact_aprepitant <- log(0.906); label("Enzyme inactivation rate constant per aprepitant concentration kinh (L/(mg*h))") # Table 3 'kinh' 0.906 (95% CI 0.704-1.200); printed 'L/ug*h', applied to aprepitant in mg/L (see model file notes)
    lkreac <- log(1.30); label("Enzyme reactivation rate constant kreac (1/h)") # Table 3 'kreact' 1.30 (95% CI 0.888-1.90)

    # --- Allometric exponents (a priori fixed, West 1997 ref 26) ---
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on clearances with body weight (unitless)") # Methods 'Allometric scaling using body weight was a priori included on all parameters'
    cov_wt_vc <- fixed(1.0); label("Allometric exponent on volumes with body weight (unitless)") # Methods 'Allometric scaling using body weight was a priori included on all parameters'

    # --- Aprepitant disposition, fixed from the companion model ---
    # (Nijstad 2022, J Oncol Pharm Pract Table 2; typical values at 70 kg)
    lcl_aprepitant <- fixed(log(5.83)); label("Aprepitant clearance CL (L/h)") # companion Table 2 'CL70kg' 5.83 L/h (95% CI 5.02-7.20)
    lvc_aprepitant <- fixed(log(86.8)); label("Aprepitant volume of distribution V (L)") # companion Table 2 'V70kg' 86.8 L (95% CI 74.2-98.1)
    lmat_aprepitant <- fixed(log(1.78)); label("Aprepitant mean absorption time MAT through 3 transit compartments (h)") # companion Table 2 'MAT' 1.78 h (95% CI 1.32-2.35)
    cov_susp_mat_aprepitant <- fixed(0.606); label("Multiplicative effect of oral suspension on aprepitant MAT (unitless)") # companion Table 2 'Effect of suspension on MAT' 0.606 (95% CI 0.426-0.805)
    lfdepot_aprepitant <- fixed(log(0.83)); label("Aprepitant oral bioavailability F1 (fraction)") # companion Table 2 'F1' 83% (95% CI 69-97)

    # --- Interindividual variability (Table 3; exponential, reported as CV%) ---
    etalcl ~ 0.12571 # Table 3 'IIV CL_dex' 36.6%; log(0.366^2 + 1)
    etalvc ~ 0.29870 # Table 3 'IIV Vc_dex' 59.0%; log(0.590^2 + 1)
    etalq ~ 0.28824 # Table 3 'IIV Q_dex' 57.8%; log(0.578^2 + 1)

    # --- Interoccasion variability on CL and Vc (Table 3) ---
    # One eta per occasion, each with the SAME variance (an IOV term is a single
    # variance realised afresh per occasion); occasions 2-4 are fixed equal to
    # occasion 1.
    etaiov_cl_1 ~ 0.031538 # Table 3 'IOV CL_dex' 17.9%; log(0.179^2 + 1)
    etaiov_cl_2 ~ fixed(0.031538) # same variance as occasion 1
    etaiov_cl_3 ~ fixed(0.031538) # same variance as occasion 1
    etaiov_cl_4 ~ fixed(0.031538) # same variance as occasion 1
    etaiov_vc_1 ~ 0.020524 # Table 3 'IOV Vc_dex' 14.4%; log(0.144^2 + 1)
    etaiov_vc_2 ~ fixed(0.020524) # same variance as occasion 1
    etaiov_vc_3 ~ fixed(0.020524) # same variance as occasion 1
    etaiov_vc_4 ~ fixed(0.020524) # same variance as occasion 1

    # --- Residual error (Table 3) ---
    propSd <- 0.281; label("Proportional residual error on dexamethasone (fraction)") # Table 3 'Proportional residual error' 28.1% (95% CI 25.1-32.0)
  })

  model({
    # Inter-occasion variability selectors (one dose/sampling window per occasion)
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 + oc4 * etaiov_cl_4
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2 + oc3 * etaiov_vc_3 + oc4 * etaiov_vc_4

    # Dexamethasone individual parameters (allometric to 70 kg)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl + iov_cl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc + iov_vc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc
    q <- exp(lq + etalq) * (WT / 70)^cov_wt_cl

    # Aprepitant individual parameters (fixed typical values, allometric to 70 kg)
    cl_aprepitant <- exp(lcl_aprepitant) * (WT / 70)^cov_wt_cl
    vc_aprepitant <- exp(lvc_aprepitant) * (WT / 70)^cov_wt_vc
    fdepot_aprepitant <- exp(lfdepot_aprepitant)
    # MAT is shortened for the extemporaneous oral suspension; a 3-transit chain
    # with a dosing depot gives ktr = (n + 1) / MAT = 4 / MAT.
    mat_aprepitant <- exp(lmat_aprepitant) * cov_susp_mat_aprepitant^FORM_SUSPENSION
    ktr <- 4 / mat_aprepitant

    # CYP3A4 enzyme-turnover DDI rate constants
    slope_kinact_aprepitant <- exp(lslope_kinact_aprepitant)
    kreac <- exp(lkreac)

    # Aprepitant central concentration driving the enzyme inhibition (mg/L)
    Cc_aprepitant <- central_aprepitant / vc_aprepitant

    # Dexamethasone micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Aprepitant absorption chain and one-compartment disposition
    d/dt(depot_aprepitant) <- -ktr * depot_aprepitant
    d/dt(transit1_aprepitant) <- ktr * depot_aprepitant - ktr * transit1_aprepitant
    d/dt(transit2_aprepitant) <- ktr * transit1_aprepitant - ktr * transit2_aprepitant
    d/dt(transit3_aprepitant) <- ktr * transit2_aprepitant - ktr * transit3_aprepitant
    d/dt(central_aprepitant) <- ktr * transit3_aprepitant - cl_aprepitant / vc_aprepitant * central_aprepitant
    f(depot_aprepitant) <- fdepot_aprepitant

    # CYP3A4 active fraction: active(0) = 1, inactive = 1 - active (mass
    # conserved), so the published two-state active/inactive pair collapses to a
    # single conserved state. Aprepitant drives active -> inactive; first-order
    # reactivation restores it.
    d/dt(enzyme_3a4) <- -slope_kinact_aprepitant * Cc_aprepitant * enzyme_3a4 + kreac * (1 - enzyme_3a4)
    enzyme_3a4(0) <- 1

    # Dexamethasone two-compartment disposition; clearance scaled by the active
    # CYP3A4 fraction.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * enzyme_3a4 * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Observation: dexamethasone plasma concentration (mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
