FDA_2017_ledipasvir_adolescent <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption, an",
    "absorption lag time and first-order elimination for oral ledipasvir (LDV)",
    "in adolescents aged 12 to <18 years with chronic genotype 1 hepatitis C",
    "given ledipasvir/sofosbuvir 90/400 mg once daily (Study GS-US-337-1116,",
    "Group 1). The sponsor (Gilead Sciences) re-estimated the adult LDV full",
    "covariate model on the adolescent data and the FDA reviewer reproduced",
    "the fit (NDA 205834 S-017 pediatric review). CL/F scales with body",
    "weight (power, 80 kg reference) and depends on sex and ribavirin; Vc/F",
    "scales with body weight; relative bioavailability is lower in",
    "treatment-experienced than in treatment-naive patients."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. NDA 205834 S-017 (Harvoni,",
    "ledipasvir/sofosbuvir 90 mg/400 mg fixed-dose combination tablets; Gilead",
    "Sciences), Pediatric Clinical Pharmacology Review (PREA), submitted",
    "2016-10-07, signed 2017-03-10 (Jenny Zheng, Jeffry Florian, Shirley Seo),",
    "approved 2017-04-07. Section 4.2.4 and Table 3 'Population PK Model",
    "Parameters for LDV' (PDF p. 11), 'Model Estimates from Current Study'",
    "column. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/114_205834%20ledipasvir-sofosbuvir%20clinpharm%20prea.pdf.",
    "Reference covariate values and the covariate functional forms are taken",
    "from the original adult model as reported in FDA, NDA 205834 (original",
    "application), Clinical Pharmacology Review, signed 2014-07-10 (Jenny H.",
    "Zheng), population PK appendix, Table 4 (printed p. 153). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2014/205834Orig1s000ClinPharmR.pdf"
  )
  vignette <- "FDA_2017_ledipasvir_sofosbuvir"
  # Dose in mg and V/F in L give central / vc in mg/L; * 1000 gives ng/mL.
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling (WT / 80)^cov_wt_cl on CL/F and (WT / 80)^cov_wt_vc on",
        "Vc/F; 80 kg is the reference of the adult model (2014 Table 4),",
        "assumed retained when the sponsor re-estimated the model on the",
        "adolescents. 16 of 100 adolescents weighed <45 kg (3 <35 kg)."
      ),
      source_name = "WT"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "CL/F * exp(cov_sexf_cl * SEXF) (2017 Table 3 'Influence of gender on CL/F').",
      source_name = "gender"
    ),
    CONMED_RIBAVIRIN = list(
      description = "Ribavirin co-administration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ribavirin)",
      notes = "CL/F * exp(cov_conmed_ribavirin_cl * CONMED_RIBAVIRIN) (2017 Table 3 'Influence of RBV on CL/F').",
      source_name = "RBV"
    ),
    LINE_1L = list(
      description = "HCV treatment-naive indicator (1 = treatment-naive, 0 = treatment-experienced)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (treatment-naive); the effect applies to treatment-experienced patients",
      notes = "Treatment-experienced patients take F = cov_txexp_fdepot (2017 Table 3 'Influence of patient status on F' = 0.61). 80 treatment-naive and 20 treatment-experienced adolescents.",
      source_name = "Patient status"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ledipasvir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ledipasvir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ledipasvir", units = "mg", specimen = "tissue", verified = TRUE)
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
      "569 LDV samples from 100 subjects, none below the LLOQ. All subjects",
      "were HCV-infected, so the adult model's healthy-subject effects on",
      "CL/F and F are not part of this model. Demographic summaries are not",
      "printed in the review."
    )
  )

  ini({
    lcl <- log(8.76); label("Apparent clearance CL/F, male, 80 kg, treatment-naive, no ribavirin (L/h)") # 2017 Table 3 exp(theta1) current study = 8.76 L/hr
    lvc <- log(175.9); label("Apparent central volume Vc/F at 80 kg (L)") # 2017 Table 3 exp(theta2) current study = 175.9 L
    lq <- log(33.1); label("Apparent inter-compartmental clearance Q/F (L/h)") # 2017 Table 3 exp(theta3) current study = 33.1 L/hr
    lvp <- log(399.4); label("Apparent peripheral volume Vp/F (L)") # 2017 Table 3 exp(theta4) current study = 399.4 L
    lka <- log(0.26); label("Absorption rate constant Ka (1/h)") # 2017 Table 3 exp(theta5) current study = 0.26 1/hr
    ltlag <- log(0.72); label("Absorption lag time (h)") # 2017 Table 3 exp(theta6) current study = 0.72 hr
    lfdepot <- fixed(log(1)); label("Relative bioavailability, treatment-naive (reference) (fraction)") # adult model convention, 2014 Table 4 'Relative Bioavailability, F1 (TN)' = 1.00

    cov_wt_cl <- 0.53; label("Power exponent of (WT/80) on CL/F (unitless)") # 2017 Table 3 'Influence of weight on CL/F' current study = 0.53
    cov_sexf_cl <- -0.38; label("Exponential effect of female sex on CL/F (unitless)") # 2017 Table 3 'Influence of gender on CL/F' current study = -0.38
    cov_conmed_ribavirin_cl <- -0.43; label("Exponential effect of ribavirin co-administration on CL/F (unitless)") # 2017 Table 3 'Influence of RBV on CL/F' current study = -0.43
    cov_wt_vc <- 1.35; label("Power exponent of (WT/80) on Vc/F (unitless)") # 2017 Table 3 'Influence of weight on Vc/F' current study = 1.35
    cov_txexp_fdepot <- 0.61; label("Relative bioavailability, treatment-experienced vs treatment-naive (fraction)") # 2017 Table 3 'Influence of patient status on F' current study = 0.61

    # IIV: %CV printed with covariances on the variance scale;
    # omega^2 = (CV/100)^2 (see vignette).
    etalcl + etalvc + etalvp ~ c(
      0.155236,
      0.147, 0.139876,
      0.044, 0.038, 0.844561
    ) # 2017 Table 3 current study: IIV CL/F 39.4%, Vc/F 37.4%, Vp/F 91.9%; covariances CL-Vc 0.147, CL-Vp 0.044, Vc-Vp 0.038
    etalka ~ 0.057121 # 2017 Table 3 current study: IIV Ka 23.9% -> 0.239^2

    expSd <- 0.268; label("Residual error SD on the log scale (unitless)") # 2017 Table 3 'Residual error (%CV)' current study = 26.8
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 80)^cov_wt_cl * exp(cov_sexf_cl * SEXF + cov_conmed_ribavirin_cl * CONMED_RIBAVIRIN)
    vc <- exp(lvc + etalvc) * (WT / 80)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot) * cov_txexp_fdepot^(1 - LINE_1L)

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
