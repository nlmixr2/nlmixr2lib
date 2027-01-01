Chu_2026_miltefosine <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order oral absorption for",
    "miltefosine in Eastern African and (by extrapolation) South Asian women",
    "with visceral leishmaniasis (VL) or post-kala-azar dermal leishmaniasis",
    "(PKDL). This is a re-estimation, for a contraceptive-cover simulation",
    "study (Chu 2026), of the Eastern African disease-specific miltefosine",
    "model of Chu 2024 (the same structural model and source data). Relative",
    "to Chu 2024 the allometric fat-free-mass scaling is extended to ALL",
    "clearance parameters (CL/F and Q/F) and ALL volume parameters (V2/F and",
    "V3/F), with the reference fat-free mass changed from 25 kg to 53 kg;",
    "parameters were then re-estimated. ka is disease-specific (5.15 1/day in",
    "PKDL; 0.85 1/day in VL). Relative oral bioavailability F (reference 1",
    "after week 1) carries three effects: a first-week reduction in VL",
    "(multiplier 1 - 0.67 = 0.33, with 70% CV IIV; no reduction in PKDL), a",
    "continuous power decrease with cumulative miltefosine dose",
    "(DOSE_MF_CUM_MGKG^-0.11), and an 18% (fixed) higher bioavailability in",
    "South Asian (Indian) relative to Eastern African patients. Includes",
    "log-normal BSV on CL/F (19% CV) and a variance-scaled shared eta on V2/F",
    "(sqrt(0.37) x etalcl, ~11% CV). The CL simulations of the same paper used",
    "an unmodified three-compartment Colombian model (Kip 2018, J Antimicrob",
    "Chemother 73:2104-2111) that is NOT reproduced here; see the vignette",
    "Errata. The companion Eastern-African model with LAmB coadministration is",
    "Chu_2024_miltefosine."
  )
  reference <- paste(
    "Chu WY, Alves F, Dorlo TPC. Female contraceptive cover duration for",
    "miltefosine-containing regimens for the treatment of women with",
    "leishmaniasis. J Antimicrob Chemother. 2026;dkag440.",
    "doi:10.1093/jac/dkag440. PMID: 43226102. PMCID: PMC13894099.",
    "Model re-estimated from Chu WY, Verrest L, Younis BM, et al.",
    "Disease-Specific Differences in Pharmacokinetics of Paromomycin and",
    "Miltefosine Between Post-Kala-Azar Dermal Leishmaniasis and Visceral",
    "Leishmaniasis Patients in Eastern Africa. J Infect Dis.",
    "2024;230(6):e1375-e1384. doi:10.1093/infdis/jiae413.",
    sep = " "
  )
  vignette <- "Chu_2026_miltefosine_contraception"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c("lfred_mult")

  compartmentData <- list(
    depot = list(analyte = "miltefosine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "miltefosine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "miltefosine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power scaling on all clearance parameters (CL/F and Q/F,",
        "exponent fixed 0.75) and all volume parameters (V2/F and V3/F,",
        "exponent fixed 1), normalized to a standardized fat-free mass of",
        "53 kg (Supplement S2; Table S1 footnote a). FFM is computed with the",
        "Janmahasatian lean-body-mass equation plus the Al-Sallami age-adjusted",
        "form from weight, height, age, and sex (Supplement S1). Simulated",
        "cohort median (IQR) FFM: 28 (26, 30) kg Indian and 33 (30, 37) kg",
        "Eastern African (Table 1)."
      ),
      source_name = "FFM"
    ),
    DIS_VISCERAL_LEISHMANIASIS = list(
      description = "Visceral leishmaniasis disease-state indicator (1 = VL, 0 = PKDL reference)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (PKDL)",
      notes = paste(
        "Time-fixed per subject. 0 = post-kala-azar dermal leishmaniasis (PKDL,",
        "reference); 1 = visceral leishmaniasis (VL). Drives two disease-specific",
        "effects in Table S1: (1) oral absorption rate ka is 5.15 1/day in PKDL",
        "vs 0.85 1/day in VL, and (2) the first-week relative bioavailability",
        "reduction (COVF,VL) applies only in VL (multiplier 1 - 0.67 = 0.33,",
        "with 70% CV BSV); PKDL has no first-week reduction."
      ),
      source_name = "VL"
    ),
    RACE_INDIAN = list(
      description = "South Asian (Indian) origin indicator (1 = Indian, 0 = Eastern African reference)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Eastern African)",
      notes = paste(
        "Time-fixed per subject. 0 = Eastern African (reference); 1 = South",
        "Asian / Indian. Drives the fixed geographical bioavailability effect",
        "COVF,GEO in Table S1: Indian patients have an 18% (fixed) higher",
        "relative bioavailability than Eastern African patients. Applied",
        "multiplicatively to F across the whole profile (not week-1 only). The",
        "18% is quantified from prior PKDL work (reference 9) and, per Table 2,",
        "reproduces the ~13% higher Indian exposure seen in both VL and PKDL",
        "simulations."
      ),
      source_name = "geographical region (Indian vs Eastern African)"
    ),
    DOSE_MF_CUM_MGKG = list(
      description = "Cumulative administered miltefosine dose per kg body weight",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TIME-VARYING running cumulative miltefosine dose in mg/kg up to and",
        "including the current dose. Enters relative bioavailability continuously",
        "from treatment start via COVF,CD = DOSE_MF_CUM_MGKG^(-0.11) with no",
        "threshold or normalizing value (Table S1; carried from Chu 2024",
        "Supplement S4 Eq. 4). Must be strictly positive on every dose record",
        "(guard returns 1 if <= 0 on a pre-dose observation row)."
      ),
      source_name = "cumulative dose (mg/kg)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 373L,
    n_studies = 2L,
    age_range = "Women of childbearing age (15-49 y) in the simulated cohorts; underlying fit is the Chu 2024 Eastern African VL/PKDL cohort (children and adults).",
    weight_range = "Standardized fat-free mass reference 53 kg. Simulated-cohort median (IQR) weight 39 (36, 42) kg Indian and 45 (40, 49) kg Eastern African (Table 1).",
    sex_female_pct = 100,
    race_ethnicity = "Eastern African (fit data; predominantly South Sudan) with extrapolation to South Asian (Indian) via a fixed 18% bioavailability covariate",
    disease_state = paste(
      "Visceral leishmaniasis (VL) and post-kala-azar dermal leishmaniasis",
      "(PKDL) caused by Leishmania donovani."
    ),
    dose_range = paste(
      "Oral miltefosine: WHO weight-band regimen for <30 kg (Table S3);",
      "100 mg/day for 30-44 kg and 150 mg/day for >=45 kg. Treatment durations",
      "14 and 28 days (VL); 21, 28, and 42 days (PKDL)."
    ),
    regions = "Eastern Africa (Sudan, Kenya, Uganda, Ethiopia; fit data) and India (simulation extrapolation)",
    co_medication = "None in this re-estimated simulation model (the LAmB coadministration effect of Chu 2024 is omitted).",
    samples = paste(
      "Re-estimated on the Chu 2024 Eastern African miltefosine data (1516",
      "plasma concentrations across 109 PKDL and 264 VL patients); Table S1",
      "reports the final re-estimated parameters."
    ),
    notes = paste(
      "Simulation study: virtual WOCBP cohorts (10 000 each Indian and Eastern",
      "African) were simulated with mrgsolve to evaluate contraceptive-cover",
      "duration. Table S1 omits the residual-error estimate; the proportional",
      "residual SD here is carried from the Chu 2024 Eastern African fit on the",
      "same source data (see the model file comment and vignette Errata). The",
      "paper's CL (cutaneous leishmaniasis) simulations used the unmodified",
      "Kip 2018 Colombian three-compartment model, which is not reproduced in",
      "this file."
    )
  )

  ini({
    # Structural PK parameters -- Chu 2026 Supplement Table S1 (re-estimated; FFM reference 53 kg)
    lka <- log(5.15)
    label("First-order oral absorption rate constant ka in PKDL (1/day)") # Table S1 'Absorption rate in PKDL (ka PKDL)': 5.15 1/day (RSE 8.7%)
    cov_dis_visceral_leishmaniasis_ka <- log(0.85 / 5.15)
    label("Log ratio of absorption rate constant ka in VL relative to PKDL (unitless)") # Table S1 'Absorption rate in VL (ka VL)': 0.85 1/day (RSE 24.8%) vs PKDL 5.15 1/day
    lcl <- log(2.9)
    label("Apparent clearance CL/F at FFM = 53 kg (L/day)") # Table S1 'Clearance (CL/F)': 2.9 L/day (RSE 8.6%), reference FFM 53 kg (footnote a)
    lvc <- log(29)
    label("Apparent central volume of distribution V2/F at FFM = 53 kg (L)") # Table S1 'Volume of central compartment (V2/F)': 29 L (RSE 6.9%), reference FFM 53 kg (footnote a)
    lq <- log(0.163)
    label("Apparent intercompartmental clearance Q/F at FFM = 53 kg (L/day)") # Table S1 'Inter-compartmental clearance (Q/F)': 0.163 (RSE 21.9%); unit printed 'L/h' is a typo for L/day (model is in days); FFM-scaled (Supplement S2)
    lvp <- log(4.2)
    label("Apparent peripheral volume of distribution V3/F at FFM = 53 kg (L)") # Table S1 'Volume of peripheral compartment (V3/F)': 4.2 L (RSE 13.7%), reference FFM 53 kg (footnote a)

    # Relative bioavailability and covariate modifiers -- Table S1 (F structure carried from Chu 2024 ref 7/17)
    lfdepot <- fixed(log(1))
    label("Reference relative oral bioavailability F after week 1 (fraction)") # Table S1 'F after a week of treatment': 100% (fixed)
    lfred_mult <- log(1 - 0.67)
    label("Log relative bioavailability multiplier during week 1 in VL (unitless)") # Table S1 'Relative change in F during the first week of treatment in VL patients (COVF,VL)': 0.67 (RSE 10.6%), read as the first-week fractional decrease (multiplier 1 - 0.67 = 0.33, matching the Chu 2024 COVF,W1 parameterization); PKDL has no first-week reduction
    cov_dose_mf_cum_mgkg_fdepot <- -0.11
    label("Power exponent of cumulative miltefosine dose on relative bioavailability (unitless)") # Table S1 'Exponent of power relationship between cumulative MF dose and F (COVF,CD)': -0.11 (RSE 19.4%)
    cov_race_indian_fdepot <- fixed(0.18)
    label("Fractional increase in relative bioavailability in Indian vs Eastern African patients (fraction)") # Table S1 'Percentage increase in F in Indian patients compared with Eastern African patients (COVF,GEO)': 18% (fixed)

    # Allometric exponents on fat-free mass (Table S1 footnote a; Supplement S2)
    cov_ffm_cl <- fixed(0.75)
    label("Allometric fat-free mass exponent shared by CL/F and Q/F (unitless)") # Table S1 footnote a: power exponent 0.75 for clearance, reference FFM 53 kg; Supplement S2 extends it to Q/F
    cov_ffm_vc_vp <- fixed(1)
    label("Allometric fat-free mass exponent shared by V2/F and V3/F (unitless)") # Table S1 footnote a: power exponent 1 for volume of distribution, reference FFM 53 kg; Supplement S2 extends it to V3/F

    # Inter-individual variability (Table S1; exponential variance model: omega^2 = log(1 + CV^2))
    # Footnote b: V2/F shares the CL/F eta distribution with a variance scaling factor 0.37 -> sqrt(0.37) * etalcl in model() (~11% CV vs Table S1 printed 11% CV)
    etalcl ~ 0.0354666
    # Table S1 'Between subject variability in CL/F': 19% CV (RSE 10.9%) -> log(1 + 0.19^2) = 0.0354666
    etalfred_mult ~ 0.3987761
    # Table S1 'Between subject variability in COVF,VL': 70% CV (RSE 13.7%) -> log(1 + 0.70^2) = 0.3987761

    # Residual unexplained variability
    # NOT reported in Table S1; carried from the Chu 2024 Eastern African fit on the same source data (Chu 2024 Table 5: proportional 31% CV). Does not affect the AUC validation (computed from the smooth individual profile).
    propSd <- 0.31
    label("Proportional residual error on plasma miltefosine concentration (fraction)") # Non-paper provenance: carried from Chu 2024 (ref 7/17), which re-estimation Table S1 omits
  })

  model({
    # 1. Individual PK parameters (allometric FFM scaling, reference 53 kg; all clearances exponent 0.75, all volumes exponent 1)
    ka <- exp(lka + cov_dis_visceral_leishmaniasis_ka * DIS_VISCERAL_LEISHMANIASIS)
    cl <- exp(lcl + etalcl) * (FFM / 53)^cov_ffm_cl
    # Footnote b: V2/F shares etalcl with 0.37 variance scaling (~11% CV vs printed 11% CV)
    vc <- exp(lvc + sqrt(0.37) * etalcl) * (FFM / 53)^cov_ffm_vc_vp
    q <- exp(lq) * (FFM / 53)^cov_ffm_cl
    vp <- exp(lvp) * (FFM / 53)^cov_ffm_vc_vp

    # 2. Relative oral bioavailability modifiers (F structure from Chu 2024 ref 7/17)
    # On a 0-based time axis (Day 1 starts at t = 0), treatment days 1-7 correspond to t < 7
    week1 <- (t < 7)
    vl_w1 <- week1 * DIS_VISCERAL_LEISHMANIASIS
    covf_w1 <- exp(lfred_mult + etalfred_mult) * vl_w1 + 1 * (1 - vl_w1)
    covf_cd <- ifelse(DOSE_MF_CUM_MGKG > 0, DOSE_MF_CUM_MGKG^cov_dose_mf_cum_mgkg_fdepot, 1)
    covf_geo <- 1 + cov_race_indian_fdepot * RACE_INDIAN

    # 3. Micro-constants and 2-compartment oral ODE system
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Bioavailability
    f(depot) <- exp(lfdepot) * covf_w1 * covf_cd * covf_geo

    # 5. Observation and residual error (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
