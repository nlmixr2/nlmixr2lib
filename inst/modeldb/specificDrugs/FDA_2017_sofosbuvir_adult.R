FDA_2017_sofosbuvir_adult <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption, an",
    "absorption lag time and first-order elimination for oral sofosbuvir (SOF)",
    "in adults (healthy subjects and patients with chronic hepatitis C) given",
    "sofosbuvir alone or as ledipasvir/sofosbuvir. Sponsor (Gilead Sciences)",
    "model from the original NDA 205834, reprinted as the 'Original Model",
    "(Adult)' column of the NDA 205834 S-017 pediatric review. CL/F depends on",
    "creatinine clearance through exp(theta * log10(CLcr / 106)) and is higher",
    "in healthy subjects; Ka is lower when fed."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. NDA 205834 S-017 (Harvoni,",
    "ledipasvir/sofosbuvir 90 mg/400 mg fixed-dose combination tablets; Gilead",
    "Sciences), Pediatric Clinical Pharmacology Review (PREA), submitted",
    "2016-10-07, signed 2017-03-10 (Jenny Zheng, Jeffry Florian, Shirley Seo),",
    "approved 2017-04-07. Table 1 'Population PK Model Parameters for SOF'",
    "(PDF p. 7), 'Original Model (Adult)' column. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/114_205834%20ledipasvir-sofosbuvir%20clinpharm%20prea.pdf.",
    "Same model in FDA, NDA 205834 (original application), Clinical",
    "Pharmacology Review, signed 2014-07-10 (Jenny H. Zheng), population PK",
    "appendix, Table 2 'Key SOF Population PK Parameter Values and Covariate",
    "Effects for Representative Subjects' (printed p. 150), source of the",
    "reference covariate values, the healthy-subject effect on CL/F and the",
    "lag time to three digits. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2014/205834Orig1s000ClinPharmR.pdf"
  )
  vignette <- "FDA_2017_ledipasvir_sofosbuvir"
  # Dose in mg and V/F in L give central / vc in mg/L; * 1000 gives ng/mL.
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
        "review Table 2). Enters CL/F as exp(cov_crcl_cl * log10(CRCL / 106)),",
        "the form that reproduces the 2014 Table 2 5th/95th-percentile CL/F",
        "values (67.5 mL/min -> 292.1 L/h; 175 mL/min -> 319.8 L/h) with",
        "cov_crcl_cl = 0.22. Adult 5th-95th percentile range 67.5-175 mL/min."
      ),
      source_name = "CLCR"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-subject indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HCV-infected patient)",
      notes = "CL/F multiplied by cov_dis_healthy_cl in healthy subjects (2014 Table 2 'Healthy volunteer' CL/F 336.5 vs 304.9 L/h).",
      source_name = "HCV infection status"
    ),
    FED = list(
      description = "Fed state at dosing",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = "Ka = ka_fasted * exp(cov_fed_ka * FED) (2017 Table 1 'Influence of Food on Ka' = -0.81; 2014 Table 2 Ka fed 1.55 vs fasted 3.49 1/h).",
      source_name = "Food"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "sofosbuvir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sofosbuvir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1455L,
    n_studies = 10L,
    studies = "Phase 1 (healthy subjects), Phase 2 and Phase 3 studies of sofosbuvir with or without ledipasvir (2014 review population PK appendix, Table 1)",
    age_range = "adults (summary not printed)",
    weight_range = "not printed",
    disease_state = "209 healthy subjects and 1246 subjects with chronic HCV infection",
    dose_range = "Sofosbuvir 400 mg orally once daily (alone or as ledipasvir/sofosbuvir 90/400 mg)",
    regions = "not reported",
    notes = paste(
      "Subject count from the 2014 review population PK appendix text",
      "(measurable SOF observations from 1455 subjects across 10 studies).",
      "CLcr 5th-95th percentile 67.5-175 mL/min (2014 Table 2)."
    )
  )

  ini({
    lcl <- log(304.9); label("Apparent clearance CL/F, HCV-infected, CLcr 106 mL/min (L/h)") # 2017 Table 1 exp(theta1) adult = 304.9 L/hr; 2014 Table 2 = 304.9
    lvc <- log(298.9); label("Apparent central volume Vc/F (L)") # 2017 Table 1 exp(theta2) adult = 298.9 L; 2014 Table 2 = 298.9
    lka <- log(3.49); label("Absorption rate constant Ka, fasted (1/h)") # 2017 Table 1 exp(theta3) adult = 3.49 1/hr; 2014 Table 2 fasted = 3.49
    ltlag <- log(0.188); label("Absorption lag time (h)") # 2014 Table 2 typical lag time = 0.188 hr; 2017 Table 1 adult = 0.19

    cov_crcl_cl <- 0.22; label("Coefficient of log10(CRCL/106) in the exponent of CL/F (unitless)") # 2017 Table 1 'Influence of creatinine clearance on CL/F' adult = 0.22
    cov_dis_healthy_cl <- 1.1036; label("CL/F multiplier for healthy subjects vs HCV-infected (unitless)") # 2014 Table 2 healthy volunteer CL/F 336.5 / typical 304.9 = 1.1036 (+10.4%)
    cov_fed_ka <- -0.81; label("Exponential effect of fed state on Ka (unitless)") # 2017 Table 1 'Influence of Food on Ka' adult = -0.81

    # IIV: %CV printed; omega^2 = (CV/100)^2. The CL-V covariance of the adult
    # model is not printed in either review, so the etas are independent.
    etalcl ~ 0.161604 # 2017 Table 1 IIV CL/F adult = 40.2% -> 0.402^2
    etalvc ~ 0.110889 # 2017 Table 1 IIV Vc/F adult = 33.3% -> 0.333^2
    etalka ~ 1.340964 # 2017 Table 1 IIV Ka adult = 115.8% -> 1.158^2

    expSd <- 0.953; label("Residual error SD on the log scale (unitless)") # 2017 Table 1 'Residual error (%CV)' adult = 95.3; 2014 Table 2 = 95.3
  })

  model({
    cl <- exp(lcl + etalcl) * exp(cov_crcl_cl * log10(CRCL / 106)) * cov_dis_healthy_cl^DIS_HEALTHY
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka) * exp(cov_fed_ka * FED)
    tlag <- exp(ltlag)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag

    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
