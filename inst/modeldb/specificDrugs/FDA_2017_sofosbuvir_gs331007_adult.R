FDA_2017_sofosbuvir_gs331007_adult <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption, an",
    "absorption lag time and first-order elimination for GS-331007, the",
    "predominant circulating nucleoside metabolite of sofosbuvir, after oral",
    "sofosbuvir 400 mg (alone or as ledipasvir/sofosbuvir 90/400 mg) in adults",
    "(healthy subjects and patients with chronic hepatitis C). The metabolite",
    "is modelled directly from the sofosbuvir dose, so CL/F, V/F and F are",
    "apparent values per mg of sofosbuvir. Sponsor (Gilead Sciences) model",
    "from the original NDA 205834, reprinted as the 'Original Model (Adult)'",
    "column of the NDA 205834 S-017 pediatric review. CL/F depends on",
    "creatinine clearance, sex, race and ribavirin; Vc/F on creatinine",
    "clearance, ribavirin and HCV infection; Ka on HCV infection and food;",
    "relative bioavailability on food."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. NDA 205834 S-017 (Harvoni,",
    "ledipasvir/sofosbuvir 90 mg/400 mg fixed-dose combination tablets; Gilead",
    "Sciences), Pediatric Clinical Pharmacology Review (PREA), submitted",
    "2016-10-07, signed 2017-03-10 (Jenny Zheng, Jeffry Florian, Shirley Seo),",
    "approved 2017-04-07. Table 2 'Population PK Model Parameters for",
    "GS-331007' (PDF p. 9), 'Original Model (Adult)' column. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/114_205834%20ledipasvir-sofosbuvir%20clinpharm%20prea.pdf.",
    "Same model in FDA, NDA 205834 (original application), Clinical",
    "Pharmacology Review, signed 2014-07-10 (Jenny H. Zheng), population PK",
    "appendix, Table 3 'Key GS-331007 Population PK Parameter Values and",
    "Covariate Effects for Representative Subjects' (printed p. 151), source",
    "of the reference covariate values, the HCV-infection effects on Vc/F and",
    "Ka, the healthy-subject residual error and the lag time and relative",
    "bioavailability to three digits. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2014/205834Orig1s000ClinPharmR.pdf"
  )
  vignette <- "FDA_2017_ledipasvir_sofosbuvir"
  # Dose in mg of sofosbuvir and V/F in L give central / vc in mg/L; * 1000
  # gives ng/mL of GS-331007.
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "depot"

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Raw creatinine clearance in mL/min, NOT BSA-normalized; neither",
        "review names the estimating equation. Reference 106 mL/min (2014",
        "review Table 3). Enters CL/F as exp(cov_crcl_cl * log10(CRCL / 106))",
        "and Vc/F as exp(cov_crcl_vc * log10(CRCL / 106)), the form that",
        "reproduces the 2014 Table 3 5th/95th-percentile values (67 and 171",
        "mL/min) with the 2017 adult coefficients."
      ),
      source_name = "CLCR"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "CL/F * exp(cov_sexf_cl * SEXF) (2017 Table 2 'Influence of gender on CL/F'; 2014 Table 3 female CL/F 26.8 vs 31.8 L/h).",
      source_name = "gender"
    ),
    CONMED_RIBAVIRIN = list(
      description = "Ribavirin co-administration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ribavirin)",
      notes = "CL/F * exp(cov_conmed_ribavirin_cl * CONMED_RIBAVIRIN) and Vc/F * exp(cov_conmed_ribavirin_vc * CONMED_RIBAVIRIN) (2017 Table 2; 2014 Table 3 'With RBV').",
      source_name = "RBV"
    ),
    RACE_WHITE = list(
      description = "White race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (white); the effect applies to non-white subjects",
      notes = "CL/F * exp(cov_race_nonwhite_cl * (1 - RACE_WHITE)) (2017 Table 2 'Influence of RACE (white vs. non-white) on CL/F' = 0.12; 2014 Table 3 non-white CL/F 35.9 vs 31.8 L/h).",
      source_name = "RACE"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-subject indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (healthy subject) for Vc/F and Ka, whose printed typical values are healthy-subject values",
      notes = paste(
        "HCV-infected patients (DIS_HEALTHY = 0) take Vc/F * cov_patient_vc and",
        "Ka * cov_patient_ka (2014 Table 3: 'HCV-Infected subject' Vc/F 534 vs",
        "192 L; 'Patient' Ka 0.608 vs 0.320 1/h) and the patient residual",
        "error; healthy subjects take the healthy-volunteer residual error."
      ),
      source_name = "HCV infection status"
    ),
    FED = list(
      description = "Fed state at dosing",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = "Ka * exp(cov_fed_ka * FED) and F = cov_fed_fdepot^FED (2017 Table 2; 2014 Table 3 'Fed' Ka 0.225 1/h and 'Relative Bioavailability, Fed (Fasted = 1)' 0.956).",
      source_name = "Food"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "GS-331007 (dosed as sofosbuvir)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "GS-331007", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "GS-331007", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1966L,
    n_studies = 10L,
    studies = "Phase 1 (healthy subjects), Phase 2 and Phase 3 studies of sofosbuvir with or without ledipasvir (2014 review population PK appendix, Table 1)",
    age_range = "adults (summary not printed)",
    weight_range = "not printed",
    disease_state = "207 healthy subjects and 1759 subjects with chronic HCV infection",
    dose_range = "Sofosbuvir 400 mg orally once daily (alone or as ledipasvir/sofosbuvir 90/400 mg), with or without ribavirin",
    regions = "not reported",
    notes = paste(
      "Subject count from the 2014 review population PK appendix text",
      "(measurable GS-331007 observations from 1966 subjects across 10",
      "studies). CLcr 5th-95th percentile 67-171 mL/min (2014 Table 3)."
    )
  )

  ini({
    lcl <- log(31.8); label("Apparent clearance CL/F, white male, CLcr 106 mL/min, no ribavirin (L/h)") # 2017 Table 2 exp(theta1) adult = 31.8 L/hr; 2014 Table 3 = 31.8
    lvc <- log(192.5); label("Apparent central volume Vc/F, healthy subject, CLcr 106 mL/min, no ribavirin (L)") # 2017 Table 2 exp(theta2) adult = 192.5 L; 2014 Table 3 = 192 (healthy subject)
    lq <- log(51.9); label("Apparent inter-compartmental clearance Q/F (L/h)") # 2017 Table 2 exp(theta3) adult = 51.9 L/hr
    lvp <- log(788.4); label("Apparent peripheral volume Vp/F (L)") # 2017 Table 2 exp(theta4) adult = 788.4 L
    lka <- log(0.320); label("Absorption rate constant Ka, healthy subject, fasted (1/h)") # 2017 Table 2 exp(theta5) adult = 0.32 1/hr; 2014 Table 3 'Typical Ka (HV, fasted)' = 0.320
    ltlag <- log(0.273); label("Absorption lag time (h)") # 2014 Table 3 typical lag time = 0.273 hr; 2017 Table 2 adult = 0.27
    lfdepot <- fixed(log(1)); label("Relative bioavailability, fasted (reference) (fraction)") # 2014 Table 3 'Relative Bioavailability, Fed (Fasted = 1)'

    cov_crcl_cl <- 0.47; label("Coefficient of log10(CRCL/106) in the exponent of CL/F (unitless)") # 2017 Table 2 'Influence of creatinine clearance on CL/F' adult = 0.47
    cov_sexf_cl <- -0.17; label("Exponential effect of female sex on CL/F (unitless)") # 2017 Table 2 'Influence of gender on CL/F' adult = -0.17
    cov_conmed_ribavirin_cl <- 0.19; label("Exponential effect of ribavirin co-administration on CL/F (unitless)") # 2017 Table 2 'Influence of RBV on CL/F' adult = 0.19
    cov_race_nonwhite_cl <- 0.12; label("Exponential effect of non-white race on CL/F (unitless)") # 2017 Table 2 'Influence of RACE (white vs. non-white) on CL/F' adult = 0.12
    cov_conmed_ribavirin_vc <- 0.34; label("Exponential effect of ribavirin co-administration on Vc/F (unitless)") # 2017 Table 2 'Influence of RBV on Vc/F' adult = 0.34
    cov_crcl_vc <- 0.43; label("Coefficient of log10(CRCL/106) in the exponent of Vc/F (unitless)") # 2017 Table 2 'Influence of CLCR on Vc/F' adult = 0.43
    cov_patient_vc <- 2.78125; label("Vc/F multiplier for HCV-infected patients vs healthy subjects (unitless)") # 2014 Table 3 'HCV-Infected subject' Vc/F 534 / healthy 192 = 2.78125
    cov_patient_ka <- 1.9; label("Ka multiplier for HCV-infected patients vs healthy subjects (unitless)") # 2014 Table 3 'Patient' Ka 0.608 / 0.320 = 1.9
    cov_fed_ka <- -0.35; label("Exponential effect of fed state on Ka (unitless)") # 2017 Table 2 'Influence of Food on Ka' adult = -0.35
    cov_fed_fdepot <- 0.956; label("Relative bioavailability fed vs fasted (fraction)") # 2014 Table 3 'Relative Bioavailability, Fed (Fasted = 1)' = 0.956; 2017 Table 2 'Influence of food on F' adult = 0.96

    # IIV: %CV printed with covariances on the variance scale;
    # omega^2 = (CV/100)^2 (see vignette).
    etalcl + etalvc ~ c(0.052441, 0.020, 0.281961) # 2017 Table 2 adult: IIV CL/F 22.9%, Vc/F 53.1%; covariance CL/F-Vc/F 0.020
    etalq + etalvp ~ c(0.225625, 0.146, 0.108241) # 2017 Table 2 adult: IIV Q/F 47.5%, Vp/F 32.9%; covariance Q/F-Vp/F 0.146
    etalka ~ 0.082369 # 2017 Table 2 adult: IIV Ka 28.7% -> 0.287^2

    expSd_Cc_patient <- 0.233; label("Residual error SD on the log scale, HCV-infected patients (unitless)") # 2014 Table 3 'Residual variability as coefficient of variation (%) - HCV Patient' = 23.3; 2017 Table 2 adult = 23.3
    expSd_Cc_hv <- 0.180; label("Residual error SD on the log scale, healthy subjects (unitless)") # 2014 Table 3 'Residual variability as coefficient of variation (%) - Healthy volunteer' = 18.0
  })

  model({
    lcrcl <- log10(CRCL / 106)
    cl <- exp(lcl + etalcl) * exp(cov_crcl_cl * lcrcl + cov_sexf_cl * SEXF +
      cov_conmed_ribavirin_cl * CONMED_RIBAVIRIN + cov_race_nonwhite_cl * (1 - RACE_WHITE))
    vc <- exp(lvc + etalvc) * exp(cov_crcl_vc * lcrcl + cov_conmed_ribavirin_vc * CONMED_RIBAVIRIN) *
      cov_patient_vc^(1 - DIS_HEALTHY)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka) * cov_patient_ka^(1 - DIS_HEALTHY) * exp(cov_fed_ka * FED)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot) * cov_fed_fdepot^FED

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag
    f(depot) <- fdepot

    expSd <- expSd_Cc_patient * (1 - DIS_HEALTHY) + expSd_Cc_hv * DIS_HEALTHY
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
