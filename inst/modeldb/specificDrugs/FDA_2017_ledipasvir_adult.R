FDA_2017_ledipasvir_adult <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption, an",
    "absorption lag time and first-order elimination for oral ledipasvir (LDV)",
    "in adults (healthy subjects and patients with chronic hepatitis C) given",
    "ledipasvir alone or as ledipasvir/sofosbuvir 90/400 mg. Sponsor (Gilead",
    "Sciences) model from the original NDA 205834, reprinted as the 'Original",
    "Model (Adult)' column of the NDA 205834 S-017 pediatric review. CL/F",
    "scales with body weight (power, 80 kg reference) and depends on sex,",
    "ribavirin and healthy-subject status; Vc/F scales with body weight;",
    "relative bioavailability differs between treatment-naive patients",
    "(reference), treatment-experienced patients and healthy subjects."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. NDA 205834 S-017 (Harvoni,",
    "ledipasvir/sofosbuvir 90 mg/400 mg fixed-dose combination tablets; Gilead",
    "Sciences), Pediatric Clinical Pharmacology Review (PREA), submitted",
    "2016-10-07, signed 2017-03-10 (Jenny Zheng, Jeffry Florian, Shirley Seo),",
    "approved 2017-04-07. Table 3 'Population PK Model Parameters for LDV'",
    "(PDF p. 11), 'Original Model (Adult)' column. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/114_205834%20ledipasvir-sofosbuvir%20clinpharm%20prea.pdf.",
    "Same model in FDA, NDA 205834 (original application), Clinical",
    "Pharmacology Review, signed 2014-07-10 (Jenny H. Zheng), population PK",
    "appendix, Table 4 'Key LDV Population PK Parameter Values and Covariate",
    "Effects for Representative Subjects' (printed p. 153) and the text below",
    "it, source of the reference covariate values, the healthy-subject",
    "effects on CL/F and F, and Ka and the lag time to three digits. URL:",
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
        "Vc/F; 80 kg is the typical subject of 2014 Table 4. The power form",
        "reproduces the Table 4 5th/95th-percentile values (55 kg -> CL/F 11,",
        "Vc/F 257; 111 kg -> 15.2, 588). Adult 5th-95th percentile 55-111 kg."
      ),
      source_name = "WT"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "CL/F * exp(cov_sexf_cl * SEXF) (2017 Table 3 'Influence of gender on CL/F' = -0.40; 2014 Table 4 female CL/F 8.78 vs 13.1 L/h).",
      source_name = "gender"
    ),
    CONMED_RIBAVIRIN = list(
      description = "Ribavirin co-administration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ribavirin)",
      notes = "CL/F * exp(cov_conmed_ribavirin_cl * CONMED_RIBAVIRIN) (2017 Table 3 'Influence of RBV on CL/F' = 0.17; 2014 Table 4 'With RBV' 15.5 L/h).",
      source_name = "RBV"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-subject indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HCV-infected patient)",
      notes = "Healthy subjects take CL/F * cov_dis_healthy_cl and F = cov_dis_healthy_fdepot (2014 Table 4: healthy volunteer CL/F 16.6 L/h; F1 1.57). LINE_1L is ignored when DIS_HEALTHY = 1.",
      source_name = "Disease status"
    ),
    LINE_1L = list(
      description = "HCV treatment-naive indicator (1 = treatment-naive, 0 = treatment-experienced)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (treatment-naive); the effect applies to treatment-experienced patients",
      notes = "Treatment-experienced HCV patients take F = cov_txexp_fdepot (2017 Table 3 'Influence of patient status on F' = 0.83; 2014 Table 4 F1 0.83).",
      source_name = "Disease status (treatment-naive / treatment-experienced)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ledipasvir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ledipasvir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ledipasvir", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 2150L,
    n_studies = 14L,
    studies = "Phase 1 (healthy subjects), Phase 2 and Phase 3 studies of ledipasvir or ledipasvir/sofosbuvir (2014 review population PK appendix, Table 1)",
    age_range = "adults (summary not printed)",
    weight_range = "5th-95th percentile 55-111 kg",
    disease_state = "391 healthy subjects and 1759 subjects with chronic HCV infection (treatment-naive or treatment-experienced)",
    dose_range = "Ledipasvir 90 mg orally once daily (as ledipasvir/sofosbuvir 90/400 mg in Phase 3), with or without ribavirin",
    regions = "not reported",
    notes = "Subject count from the 2014 review population PK appendix text (measurable LDV observations from 2150 subjects across 14 studies)."
  )

  ini({
    lcl <- log(13.1); label("Apparent clearance CL/F, male, 80 kg, treatment-naive, no ribavirin (L/h)") # 2017 Table 3 exp(theta1) adult = 13.1 L/hr; 2014 Table 4 = 13.1
    lvc <- log(399); label("Apparent central volume Vc/F at 80 kg (L)") # 2017 Table 3 exp(theta2) adult = 399 L; 2014 Table 4 = 399
    lq <- log(28.5); label("Apparent inter-compartmental clearance Q/F (L/h)") # 2017 Table 3 exp(theta3) adult = 28.5 L/hr; 2014 Table 4 = 28.5
    lvp <- log(620.2); label("Apparent peripheral volume Vp/F (L)") # 2017 Table 3 exp(theta4) adult = 620.2 L
    lka <- log(0.326); label("Absorption rate constant Ka (1/h)") # 2014 Table 4 typical ka = 0.326 1/hr; 2017 Table 3 adult = 0.33
    ltlag <- log(0.442); label("Absorption lag time (h)") # 2014 Table 4 typical lag time = 0.442 hr; 2017 Table 3 adult = 0.44
    lfdepot <- fixed(log(1)); label("Relative bioavailability, treatment-naive HCV patients (reference) (fraction)") # 2014 Table 4 'Relative Bioavailability, F1 (TN)' = 1.00

    cov_wt_cl <- 0.47; label("Power exponent of (WT/80) on CL/F (unitless)") # 2017 Table 3 'Influence of weight on CL/F' adult = 0.47
    cov_sexf_cl <- -0.40; label("Exponential effect of female sex on CL/F (unitless)") # 2017 Table 3 'Influence of gender on CL/F' adult = -0.40
    cov_conmed_ribavirin_cl <- 0.17; label("Exponential effect of ribavirin co-administration on CL/F (unitless)") # 2017 Table 3 'Influence of RBV on CL/F' adult = 0.17
    cov_dis_healthy_cl <- 1.2672; label("CL/F multiplier for healthy subjects vs HCV patients (unitless)") # 2014 Table 4 healthy volunteer CL 16.6 / 13.1 = 1.2672 (+26.7%)
    cov_wt_vc <- 1.18; label("Power exponent of (WT/80) on Vc/F (unitless)") # 2017 Table 3 'Influence of weight on Vc/F' adult = 1.18
    cov_txexp_fdepot <- 0.83; label("Relative bioavailability, treatment-experienced vs treatment-naive HCV patients (fraction)") # 2017 Table 3 'Influence of patient status on F' adult = 0.83; 2014 Table 4 F1 treatment experienced = 0.83
    cov_dis_healthy_fdepot <- 1.57; label("Relative bioavailability, healthy subjects vs treatment-naive HCV patients (fraction)") # 2014 Table 4 F1 healthy volunteer = 1.57

    # IIV: %CV printed with covariances on the variance scale;
    # omega^2 = (CV/100)^2 (see vignette).
    etalcl + etalvc + etalvp ~ c(
      0.226576,
      0.178, 0.3136,
      0.081, 0.272, 0.6084
    ) # 2017 Table 3 adult: IIV CL/F 47.6%, Vc/F 56.0%, Vp/F 78.0%; covariances CL-Vc 0.178, CL-Vp 0.081, Vc-Vp 0.272
    etalka ~ 0.210681 # 2017 Table 3 adult: IIV Ka 45.9% -> 0.459^2

    expSd <- 0.249; label("Residual error SD on the log scale (unitless)") # 2017 Table 3 'Residual error (%CV)' adult = 24.9 (2014 Table 4 prints 6.2, the variance 0.062 = 0.249^2)
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 80)^cov_wt_cl * exp(cov_sexf_cl * SEXF + cov_conmed_ribavirin_cl * CONMED_RIBAVIRIN) *
      cov_dis_healthy_cl^DIS_HEALTHY
    vc <- exp(lvc + etalvc) * (WT / 80)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot) * cov_dis_healthy_fdepot^DIS_HEALTHY * cov_txexp_fdepot^((1 - DIS_HEALTHY) * (1 - LINE_1L))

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
