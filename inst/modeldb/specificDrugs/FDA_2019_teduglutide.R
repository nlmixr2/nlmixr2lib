FDA_2019_teduglutide <- function() {
  description <- paste(
    "One-compartment population PK model with first-order subcutaneous",
    "absorption and an absorption lag time for the GLP-2 analog teduglutide",
    "(GATTEX) in adult and pediatric (1-17 years) subjects, fitted by the",
    "sponsor (Shire-NPS) to 459 subjects pooled from 12 studies including the",
    "pediatric short bowel syndrome (SBS) studies TED-C13-003 and TED-C14-006,",
    "as printed in the FDA NDA Inter-Disciplinary Review and Evaluation for",
    "NDA 203441 Supplement 013 (action date 2019-05-16), Table 36. Power",
    "effects of body weight on CL/F, Vc/F and Ka; power effects of capped",
    "eGFR and ALT on CL/F and of age on Vc/F; CL/F x 0.833 in subjects",
    "without SBS or Crohn's disease; Ka x 0.690 for injection outside the",
    "abdomen.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. NDA Inter-Disciplinary Review and Evaluation for GATTEX",
    "(teduglutide), NDA 203441 Supplement 013 (S-013; pediatric patients 1",
    "year and older with short bowel syndrome), submitted September 11, 2018,",
    "action date May 16, 2019 (Reference ID 4434501). Section 14.3.1",
    "'Applicant's Population PK Analyses', Table 36 (PDF p. 125).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/419_203441 S-013_teduglutide_Unireview prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2019_teduglutide"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot")

  # Teduglutide is given by subcutaneous injection (abdomen, arm or thigh;
  # Table 36 'SC administration other than abdomen') and measured in plasma
  # (review Section 6.3.1, Figure 1 'Plasma Concentrations').
  compartmentData <- list(
    depot = list(analyte = "teduglutide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "teduglutide", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects normalized to 70 kg on CL/F (exponent 0.590), Vc/F (1.65) and Ka (-0.624) (Table 36). The review's worked examples quote 10.1 and 127 kg, apparently the extremes of the pooled data (Section 14.3.1, PDF p. 124).",
      source_name = "Body Weight"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate (eGFR), BSA-normalized; the estimating equation is not stated in the review",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL/F as (min(eGFR, 150) / 102)^0.322 (Table 36; footnote 'eGFRT = estimated glomerular filtration rate capped to 150 mL/min/1.73m^2'). The cap is applied inside model(), so supply the uncapped eGFR. The review's worked examples quote 4.43 and 473 mL/min/1.73 m^2.",
      source_name = "eGFRT"
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F, (ALT / 24.0)^0.125 (Table 36). The review's worked examples quote 3 and 412 U/L.",
      source_name = "ALT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on Vc/F, (AGE / 34.0)^-0.332 (Table 36). The youngest subject was 1 year old (Section 14.3.1, PDF p. 126); the worked examples quote 1 and 79 years.",
      source_name = "Age"
    ),
    DIS_SBS = list(
      description = "Short bowel syndrome patient indicator: 1 = patient with SBS, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (SBS patient)",
      notes = "With DIS_CD defines the reference group of the CL/F disease effect: Table 36 multiplies CL/F by 0.833 'if not SBS or Crohn's Disease', i.e. for subjects with DIS_SBS = 0 and DIS_CD = 0 (healthy volunteers and subjects with renal or hepatic impairment). The two indicators are mutually exclusive. The typical values describe an SBS or Crohn's disease patient.",
      source_name = "SBS"
    ),
    DIS_CD = list(
      description = "Crohn's disease patient indicator: 1 = patient with Crohn's disease, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-CD subject)",
      notes = "Shares the CL/F reference group with DIS_SBS (see the DIS_SBS notes). The review states that SBS versus Crohn's disease was not a significant covariate (Section 14.3.1, PDF p. 126).",
      source_name = "Crohn's Disease"
    ),
    INJSITE_ARM = list(
      description = "SC injection-site indicator: 1 = arm, 0 = abdomen",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (abdomen)",
      notes = "Pooled with INJSITE_THIGH into one non-abdomen stratum: Ka x 0.690 'for SC administration other than abdomen' (Table 36). Per-dose-record covariate.",
      source_name = "SC administration other than abdomen"
    ),
    INJSITE_THIGH = list(
      description = "SC injection-site indicator: 1 = thigh, 0 = abdomen",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (abdomen)",
      notes = "Pooled with INJSITE_ARM into the non-abdomen stratum (see INJSITE_ARM). Both indicators 0 is the abdomen reference.",
      source_name = "SC administration other than abdomen"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 459L,
    n_studies = 12L,
    age_range = "1 to about 79 years (youngest subject 1 year; worked covariate examples 1 and 79 years)",
    weight_range = "about 10.1 - 127 kg (worked covariate examples)",
    disease_state = "Pediatric patients with short bowel syndrome (studies TED-C13-003 and TED-C14-006) pooled with adult subjects from the teduglutide clinical program (patients with SBS or Crohn's disease, healthy volunteers, subjects with renal or hepatic impairment).",
    dose_range = "Subcutaneous teduglutide once daily; 0.0125, 0.025 and 0.05 mg/kg in the pediatric studies; proposed pediatric dose 0.05 mg/kg.",
    renal_function = "Baseline eGFR capped at 150 mL/min/1.73 m^2 for the model; worked examples quote 4.43 - 473 mL/min/1.73 m^2. No pediatric patients with renal impairment were enrolled.",
    notes = "Sponsor analysis (Applicant's Population PK Analysis, report SHIR-CSC-148) summarized in FDA review Section 14.3.1. Below-LOQ samples handled with the M3 method (Table 36 title). The review does not print demographic tables for the analysis dataset, the number of samples, or the IIV covariances."
  )

  ini({
    # ---- Structural PK parameters (FDA review Table 36, PDF p. 125) ----
    # Reference subject: SBS or Crohn's disease patient, 70 kg, 34 years,
    # eGFRT 102 mL/min/1.73 m^2, ALT 24.0 U/L, abdominal injection.
    lka <- log(0.318); label("First-order SC absorption rate constant (1/h)") # Table 36: Ka = 0.318 x (Body Weight/70)^-0.624
    lcl <- log(13.6); label("Apparent clearance CL/F (L/h)") # Table 36: CL/F = 13.6 x (Body Weight/70)^0.590
    lvc <- log(33.1); label("Apparent central volume Vc/F (L)") # Table 36: Vc/F = 33.1 x (Body Weight/70)^1.65
    ltlag <- log(0.207); label("Absorption lag time (h)") # Table 36: ALAG (h) = 0.207

    # ---- Covariate effects (Table 36) ----
    cov_wt_cl <- 0.590; label("Power exponent of WT/70 on CL/F (unitless)") # Table 36: (Body Weight/70)^0.590
    cov_crcl_cl <- 0.322; label("Power exponent of capped eGFR/102 on CL/F (unitless)") # Table 36: (eGFRT/102)^0.322
    cov_alt_cl <- 0.125; label("Power exponent of ALT/24.0 on CL/F (unitless)") # Table 36: (ALT/24.0)^0.125
    cov_nonsbscd_cl <- 0.833; label("Multiplier on CL/F for subjects without SBS or Crohn's disease (unitless)") # Table 36: x 0.833 if not SBS or Crohn's Disease
    cov_wt_vc <- 1.65; label("Power exponent of WT/70 on Vc/F (unitless)") # Table 36: (Body Weight/70)^1.65
    cov_age_vc <- -0.332; label("Power exponent of AGE/34.0 on Vc/F (unitless)") # Table 36: (Age/34.0)^-0.332
    cov_wt_ka <- -0.624; label("Power exponent of WT/70 on Ka (unitless)") # Table 36: (Body Weight/70)^-0.624
    cov_injsite_ka <- 0.690; label("Multiplier on Ka for injection outside the abdomen (unitless)") # Table 36: x 0.690 for SC administration other than abdomen

    # ---- IIV (Table 36 'BSV (%)') ----
    # BSV reported as %CV of log-normal random effects, so
    # omega^2 = log(CV^2 + 1). Only variances are printed; the lag time
    # carries no IIV (Table 36 BSV '0, Fixed').
    etalcl ~ 0.06688 # Table 36 BSV CL/F = 26.3% -> log(0.263^2 + 1)
    etalvc ~ 0.14294 # Table 36 BSV Vc/F = 39.2% -> log(0.392^2 + 1)
    etalka ~ 0.06590 # Table 36 BSV Ka = 26.1% -> log(0.261^2 + 1)

    # ---- Residual error (Table 36 'Error Model') ----
    propSd <- 0.244; label("Proportional residual error (fraction)") # Table 36: Proportional Error (%) = 24.4
    addSd <- 7.16; label("Additive residual error (ng/mL)") # Table 36: Additive Error (ng/mL) = 7.16
  })

  model({
    # ---- 1. Derived covariate terms ----
    # eGFR capped at 150 mL/min/1.73 m^2 (Table 36 footnote 'eGFRT').
    crcl_capped <- min(CRCL, 150)
    # Arm and thigh share the non-abdomen stratum; the indicators are
    # mutually exclusive.
    injsite_nonabd <- INJSITE_ARM + INJSITE_THIGH
    # Subjects with neither SBS nor Crohn's disease take the 0.833 factor.
    nonsbscd <- 1 - DIS_SBS - DIS_CD

    # ---- 2. Individual PK parameters ----
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (crcl_capped / 102)^cov_crcl_cl *
      (ALT / 24.0)^cov_alt_cl * cov_nonsbscd_cl^nonsbscd
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * (AGE / 34.0)^cov_age_vc
    ka <- exp(lka + etalka) * (WT / 70)^cov_wt_ka * cov_injsite_ka^injsite_nonabd
    tlag <- exp(ltlag)

    # ---- 3. Micro-constants ----
    kel <- cl / vc

    # ---- 4. ODE system ----
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # ---- 5. Lag time ----
    alag(depot) <- tlag

    # ---- 6. Observation and error ----
    # central / vc is mg/L; x 1000 gives ng/mL, the units of addSd.
    Cc <- central / vc * 1000

    Cc ~ add(addSd) + prop(propSd)
  })
}
