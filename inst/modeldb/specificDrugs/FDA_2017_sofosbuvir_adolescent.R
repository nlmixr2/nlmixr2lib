FDA_2017_sofosbuvir_adolescent <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption, an",
    "absorption lag time and first-order elimination for oral sofosbuvir (SOF)",
    "in adolescents aged 12 to <18 years with chronic genotype 1 hepatitis C",
    "given ledipasvir/sofosbuvir 90/400 mg once daily (Study GS-US-337-1116,",
    "Group 1). The sponsor (Gilead Sciences) re-estimated the adult SOF full",
    "covariate model on the adolescent data, replacing the CL-V covariance by a",
    "single shared eta, and the FDA reviewer reproduced the fit (NDA 205834",
    "S-017 pediatric review). CL/F depends on creatinine clearance through",
    "exp(theta * log10(CLcr / 106)); Ka is lower when fed."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. NDA 205834 S-017 (Harvoni,",
    "ledipasvir/sofosbuvir 90 mg/400 mg fixed-dose combination tablets; Gilead",
    "Sciences), Pediatric Clinical Pharmacology Review (PREA), submitted",
    "2016-10-07, signed 2017-03-10 (Jenny Zheng, Jeffry Florian, Shirley Seo),",
    "approved 2017-04-07. Section 4.2.2 and Table 1 'Population PK Model",
    "Parameters for SOF' (PDF p. 7), 'Model Estimates from Current Study'",
    "column. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/114_205834%20ledipasvir-sofosbuvir%20clinpharm%20prea.pdf.",
    "Reference covariate values and the covariate functional forms are taken",
    "from the original adult model as reported in FDA, NDA 205834 (original",
    "application), Clinical Pharmacology Review, signed 2014-07-10 (Jenny H.",
    "Zheng), population PK appendix, Table 2 (printed p. 150). URL:",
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
        "review names the estimating equation. Reference 106 mL/min is the",
        "typical value of the adult model (2014 review Table 2: 'Typical CL/F",
        "(CLCR=106 mL/min, HCV-infected)'). Enters CL/F as",
        "exp(cov_crcl_cl * log10(CRCL / 106)); the log10 form is the one that",
        "reproduces the 2014 review's 5th/95th-percentile CL/F values with the",
        "adult coefficient printed in the 2017 review (see the vignette)."
      ),
      source_name = "CLCR"
    ),
    FED = list(
      description = "Fed state at dosing",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = "Ka = ka_fasted * exp(cov_fed_ka * FED) (2017 Table 1 'Influence of Food on Ka').",
      source_name = "Food"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "sofosbuvir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sofosbuvir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 70L,
    n_studies = 1L,
    n_observations = 252L,
    studies = "GS-US-337-1116 Group 1 (Phase 2, open-label; PK lead-in n = 10 with intensive Day 10 sampling, then sparse sampling at weeks 1, 2, 4, 8 and 12)",
    age_range = "12 to <18 years",
    weight_range = "16 of 100 enrolled weighed <45 kg (3 <35 kg); no weight summary printed",
    disease_state = "Chronic genotype 1 HCV infection; 80 treatment-naive (with or without cirrhosis) and 20 treatment-experienced (without cirrhosis) of 100 enrolled",
    dose_range = "Ledipasvir/sofosbuvir 90/400 mg orally once daily for 12 weeks",
    regions = "not reported",
    notes = paste(
      "570 SOF samples from 100 subjects; 301 below the LLOQ and 17",
      "measurable samples beyond 12 h post dose were excluded, leaving 252",
      "concentrations from 70 subjects. Demographic summaries (sex, race,",
      "weight, CLcr) are not printed in the review."
    )
  )

  ini({
    lcl <- log(257.2); label("Apparent clearance CL/F at CLcr 106 mL/min (L/h)") # 2017 Table 1 exp(theta1) current study = 257.2 L/hr
    lvc <- log(415.7); label("Apparent central volume Vc/F (L)") # 2017 Table 1 exp(theta2) current study = 415.7 L
    lka <- log(1.94); label("Absorption rate constant Ka, fasted (1/h)") # 2017 Table 1 exp(theta3) current study = 1.94 1/hr (fasted)
    ltlag <- log(0.15); label("Absorption lag time (h)") # 2017 Table 1 exp(theta4) current study = 0.15 hr

    cov_crcl_cl <- 0.73; label("Coefficient of log10(CRCL/106) in the exponent of CL/F (unitless)") # 2017 Table 1 'Influence of creatinine clearance on CL/F' current study = 0.73
    cov_fed_ka <- -0.64; label("Exponential effect of fed state on Ka (unitless)") # 2017 Table 1 'Influence of Food on Ka' current study = -0.64

    # IIV: %CV printed; omega^2 = (CV/100)^2 (see vignette). CL and V share
    # one eta; Vc/F carries vc_eta_scale * etalcl.
    etalcl ~ 0.206116 # 2017 Table 1 IIV CL/F = 45.4% -> 0.454^2
    vc_eta_scale <- 0.4581; label("Scale of the shared CL eta applied to Vc/F (unitless)") # 2017 p. 7 'shared ETA term between CL and V'; Table 1 IIV Vc/F 20.8% / CL/F 45.4% = 0.4581
    etalka ~ 0.990025 # 2017 Table 1 IIV Ka = 99.5% -> 0.995^2

    expSd <- 1.229; label("Residual error SD on the log scale (unitless)") # 2017 Table 1 sigma^2 'Residual error (%CV)' current study = 122.9
  })

  model({
    cl <- exp(lcl + etalcl) * exp(cov_crcl_cl * log10(CRCL / 106))
    vc <- exp(lvc + vc_eta_scale * etalcl)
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
