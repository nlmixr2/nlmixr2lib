FDA_2017_sofosbuvir_gs331007_adolescent <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption, an",
    "absorption lag time and first-order elimination for GS-331007, the",
    "predominant circulating nucleoside metabolite of sofosbuvir, in",
    "adolescents aged 12 to <18 years with chronic genotype 1 hepatitis C",
    "given ledipasvir/sofosbuvir 90/400 mg once daily (Study GS-US-337-1116,",
    "Group 1). The metabolite is modelled directly from the 400 mg sofosbuvir",
    "dose, so CL/F, V/F and F are apparent values per mg of sofosbuvir. The",
    "sponsor (Gilead Sciences) re-estimated the adult GS-331007 full covariate",
    "model on the adolescent data and the FDA reviewer reproduced the fit",
    "(NDA 205834 S-017 pediatric review). CL/F depends on creatinine",
    "clearance, sex, race and ribavirin; Vc/F on creatinine clearance and",
    "ribavirin; Ka and relative bioavailability on food."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. NDA 205834 S-017 (Harvoni,",
    "ledipasvir/sofosbuvir 90 mg/400 mg fixed-dose combination tablets; Gilead",
    "Sciences), Pediatric Clinical Pharmacology Review (PREA), submitted",
    "2016-10-07, signed 2017-03-10 (Jenny Zheng, Jeffry Florian, Shirley Seo),",
    "approved 2017-04-07. Section 4.2.3 and Table 2 'Population PK Model",
    "Parameters for GS-331007' (PDF p. 9), 'Model Estimates from Current",
    "Study' column. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/114_205834%20ledipasvir-sofosbuvir%20clinpharm%20prea.pdf.",
    "Reference covariate values and the covariate functional forms are taken",
    "from the original adult model as reported in FDA, NDA 205834 (original",
    "application), Clinical Pharmacology Review, signed 2014-07-10 (Jenny H.",
    "Zheng), population PK appendix, Table 3 (printed p. 151). URL:",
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
        "review names the estimating equation (in adults or adolescents).",
        "Reference 106 mL/min carried from the adult model (2014 review",
        "Table 3). Enters CL/F as exp(cov_crcl_cl * log10(CRCL / 106)) and Vc/F",
        "as exp(cov_crcl_vc * log10(CRCL / 106))."
      ),
      source_name = "CLCR"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "CL/F * exp(cov_sexf_cl * SEXF) (2017 Table 2 'Influence of gender on CL/F').",
      source_name = "gender"
    ),
    CONMED_RIBAVIRIN = list(
      description = "Ribavirin co-administration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ribavirin)",
      notes = "CL/F * exp(cov_conmed_ribavirin_cl * CONMED_RIBAVIRIN) and Vc/F * exp(cov_conmed_ribavirin_vc * CONMED_RIBAVIRIN) (2017 Table 2).",
      source_name = "RBV"
    ),
    RACE_WHITE = list(
      description = "White race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (white); the effect applies to non-white subjects",
      notes = "CL/F * exp(cov_race_nonwhite_cl * (1 - RACE_WHITE)) (2017 Table 2 'Influence of RACE (white vs. non-white) on CL/F').",
      source_name = "RACE"
    ),
    FED = list(
      description = "Fed state at dosing",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = "Ka * exp(cov_fed_ka * FED) and F = cov_fed_fdepot^FED (2017 Table 2 'Influence of Food on Ka' and 'Influence of food on F').",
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
    n_subjects = 100L,
    n_studies = 1L,
    n_observations = 569L,
    studies = "GS-US-337-1116 Group 1 (Phase 2, open-label; PK lead-in n = 10 with intensive Day 10 sampling, then sparse sampling at weeks 1, 2, 4, 8 and 12)",
    age_range = "12 to <18 years",
    weight_range = "16 of 100 weighed <45 kg (3 <35 kg); no weight summary printed",
    disease_state = "Chronic genotype 1 HCV infection; 80 treatment-naive (with or without cirrhosis) and 20 treatment-experienced (without cirrhosis)",
    dose_range = "Ledipasvir/sofosbuvir 90/400 mg orally once daily for 12 weeks",
    regions = "not reported",
    notes = paste(
      "570 GS-331007 samples from 100 subjects; one below the LLOQ was",
      "excluded. All subjects were HCV-infected, so the adult model's",
      "HCV-infection effects on Vc/F and Ka are not part of this model and",
      "the printed Vc/F and Ka are patient values (see the vignette).",
      "Demographic summaries are not printed in the review."
    )
  )

  ini({
    lcl <- log(29.1); label("Apparent clearance CL/F, white male, CLcr 106 mL/min, no ribavirin (L/h)") # 2017 Table 2 exp(theta1) current study = 29.1 L/hr
    lvc <- log(411.6); label("Apparent central volume Vc/F, CLcr 106 mL/min, no ribavirin (L)") # 2017 Table 2 exp(theta2) current study = 411.6 L
    lq <- log(56.8); label("Apparent inter-compartmental clearance Q/F (L/h)") # 2017 Table 2 exp(theta3) current study = 56.8 L/hr
    lvp <- log(765.1); label("Apparent peripheral volume Vp/F (L)") # 2017 Table 2 exp(theta4) current study = 765.1 L
    lka <- log(0.67); label("Absorption rate constant Ka, fasted (1/h)") # 2017 Table 2 exp(theta5) current study = 0.67 1/hr (fasted)
    ltlag <- log(0.92); label("Absorption lag time (h)") # 2017 Table 2 exp(theta6) current study = 0.92 hr
    lfdepot <- fixed(log(1)); label("Relative bioavailability, fasted (reference) (fraction)") # adult model convention, 2014 Table 3 'Relative Bioavailability, Fed (Fasted = 1)'

    cov_crcl_cl <- 0.35; label("Coefficient of log10(CRCL/106) in the exponent of CL/F (unitless)") # 2017 Table 2 'Influence of creatinine clearance on CL/F' current study = 0.35
    cov_sexf_cl <- -0.07; label("Exponential effect of female sex on CL/F (unitless)") # 2017 Table 2 'Influence of gender on CL/F' current study = -0.07
    cov_conmed_ribavirin_cl <- 0.04; label("Exponential effect of ribavirin co-administration on CL/F (unitless)") # 2017 Table 2 'Influence of RBV on CL/F' current study = 0.04
    cov_race_nonwhite_cl <- 0.28; label("Exponential effect of non-white race on CL/F (unitless)") # 2017 Table 2 'Influence of RACE (white vs. non-white) on CL/F' current study = 0.28
    cov_conmed_ribavirin_vc <- -0.09; label("Exponential effect of ribavirin co-administration on Vc/F (unitless)") # 2017 Table 2 'Influence of RBV on Vc/F' current study = -0.09
    cov_crcl_vc <- 0.31; label("Coefficient of log10(CRCL/106) in the exponent of Vc/F (unitless)") # 2017 Table 2 'Influence of CLCR on Vc/F' current study = 0.31
    cov_fed_ka <- 0.29; label("Exponential effect of fed state on Ka (unitless)") # 2017 Table 2 'Influence of Food on Ka' current study = 0.29
    cov_fed_fdepot <- 1.01; label("Relative bioavailability fed vs fasted (fraction)") # 2017 Table 2 'Influence of food on F' current study = 1.01

    # IIV: %CV printed with covariances on the variance scale;
    # omega^2 = (CV/100)^2 (see vignette).
    etalcl + etalvc ~ c(0.030276, 0.018, 0.011025) # 2017 Table 2 current study: IIV CL/F 17.4%, Vc/F 10.5%; covariance CL/F-Vc/F 0.018
    etalq + etalvp ~ c(0.199809, 0.006, 0.080089) # 2017 Table 2 current study: IIV Q/F 44.7%, Vp/F 28.3%; covariance Q/F-Vp/F 0.006
    etalka ~ 0.568516 # 2017 Table 2 current study: IIV Ka 75.4% -> 0.754^2

    expSd <- 0.301; label("Residual error SD on the log scale (unitless)") # 2017 Table 2 'Residual error (%CV)' current study = 30.1
  })

  model({
    lcrcl <- log10(CRCL / 106)
    cl <- exp(lcl + etalcl) * exp(cov_crcl_cl * lcrcl + cov_sexf_cl * SEXF +
      cov_conmed_ribavirin_cl * CONMED_RIBAVIRIN + cov_race_nonwhite_cl * (1 - RACE_WHITE))
    vc <- exp(lvc + etalvc) * exp(cov_crcl_vc * lcrcl + cov_conmed_ribavirin_vc * CONMED_RIBAVIRIN)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka) * exp(cov_fed_ka * FED)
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

    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
