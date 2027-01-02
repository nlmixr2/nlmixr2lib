Jones_2021_fremanezumab <- function() {
  description <- "Two-compartment population PK model for fremanezumab (anti-CGRP IgG2 delta-a/kappa mAb) with first-order SC absorption and body-weight allometric scaling in pediatric migraine patients aged 6-11 years weighing <45 kg (Jones 2021)."
  reference <- paste(
    "Jones A, Cohen-Barak O, Radivojevic A, Fiedler-Kelly J.",
    "Scaling Approaches for Pediatric Dose Selection: The Fremanezumab (AJOVY)",
    "Journey to Select a Phase 3 Dose Using Pharmacokinetic Data from a Phase 1 Study.",
    "Pharmaceutics. 2021;13(6):785.",
    "doi:10.3390/pharmaceutics13060785 (PMID 34074002; PMCID PMC8225049).",
    "Developed with Bayesian $PRIOR information from the adult population PK model",
    "of Fiedler-Kelly et al. (2019) Br J Clin Pharmacol 85(12):2721-2733;",
    "see modellib('FiedlerKelly_2019_fremanezumab').",
    sep = " "
  )
  vignette <- "Jones_2021_fremanezumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(analyte = "fremanezumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fremanezumab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fremanezumab", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline (time-invariant) body weight used for power-law allometric scaling on CL (exponent 0.245) and Vc (exponent 1.20), normalized to the adult reference median of 71 kg (Jones 2021 Sections 2.1, 3.3.1, 3.3.2, and Table 1). Q and Vp are fixed to the adult values without weight scaling.",
      source_name = "Body weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened via stepwise forward selection (alpha = 0.01 plus >=5% IIV reduction) and backward elimination (alpha = 0.001). Statistically significant on Vc, but not retained due to high collinearity with body weight (|r| = 0.89) in the pediatric cohort and lack of clinical relevance (Jones 2021 Sections 2.1, 2.2, and 3.2).",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened via stepwise forward selection and backward elimination and not retained in the final model (Jones 2021 Sections 2.1, 2.2, and 3.2).",
      source_name = "Sex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_observations = 75L,
    n_studies = 1L,
    study = "Open-label phase 1 pediatric PK study (Study TV48125-CNS-10141) at five US sites; informative adult population PK priors from Fiedler-Kelly 2019 (n = 2546 adults across 7 phase 1-3 studies).",
    age_range = "6-11 years (inclusive; virtual dose-selection simulations spanned 6-17 years)",
    weight_range = "21.4-44.9 kg observed (inclusion criteria 17.0 to <45.0 kg: n = 6 in 17 to <30 kg and n = 9 in >=30 to <45 kg; virtual <45 kg cohort median 29.0 kg, range 17.0-44.8 kg)",
    disease_state = "Pediatric patients with migraine (ICHD-3 criteria), otherwise in good health and naive to anti-CGRP monoclonal antibodies.",
    dose_range = "Single 75 mg SC injection into the abdomen (simulated steady-state monthly SC doses 60-225 mg; recommended Phase 3 dose 120 mg SC monthly for patients weighing <45 kg).",
    regions = "United States (five clinical sites)",
    sampling = "Five sparse plasma samples per patient on Study Days 2, 11, 29, 85, and 113 post-dose (75 samples total; validated chemiluminescence ELISA, LLOQ 0.25 ug/mL).",
    reference_subject = "WT = 71 kg (adult median reference retained from Fiedler-Kelly 2019; typical apparent CL/F at 29 kg median pediatric weight is 0.0726 L/day).",
    notes = "Phase 1 pediatric demographics from Jones 2021 Sections 2.1 and 4 (n = 15; 6 patients 17 to <30 kg, 9 patients >=30 to <45 kg; observed body weight 21.4-44.9 kg; age 6-11 years). Sex distribution and race/ethnicity counts for the 15 patients were not tabulated in Jones 2021 (reported in the companion clinical publication Cohen-Barak et al., Cephalalgia 2021)."
  )

  ini({
    # Structural typical-value parameters at the reference body weight (71 kg)
    # for the final pediatric model supporting Phase 3 development (Jones 2021
    # Table 1, column 'Pediatric Model to Support Phase 3 Development').
    # Units: time in day, dose in mg, volume in L -> Cc = central / vc in mg/L = ug/mL.
    lcl     <- log(0.0905);       label("Apparent central clearance at 71 kg (L/day)")                       # Jones 2021 Table 1 col 2: CL = 0.0905 L/day (0.0937 %RSE)
    lvc     <- log(1.89);         label("Apparent central volume of distribution at 71 kg (L)")              # Jones 2021 Table 1 col 2: Vc = 1.89 L (0.213 %RSE)
    lka     <- log(0.252);        label("First-order SC absorption rate constant (1/day)")                   # Jones 2021 Table 1 col 2: ka = 0.252 1/day (14.8 %RSE)
    lq      <- fixed(log(0.262)); label("Inter-compartmental clearance, from Fiedler-Kelly 2019 (L/day)")    # Jones 2021 Table 1 col 2: Q = 0.262 L/day (FIXED)
    lvp     <- fixed(log(1.72));  label("Peripheral volume of distribution, from Fiedler-Kelly 2019 (L)")    # Jones 2021 Table 1 col 2: Vp = 1.72 L (FIXED)
    lfdepot <- fixed(log(1));     label("Apparent SC bioavailability (fraction)")                            # Jones 2021 Table 1 col 2: F1 = Apparent (F1 = 1); ALAG1 removed

    # Estimated allometric body-weight exponents normalized to 71 kg (Jones 2021 Table 1 col 2)
    cov_wt_cl <- 0.245;             label("Power exponent of body weight on CL (unitless)")                    # Jones 2021 Table 1 col 2: CL allometric exponent = 0.245 (32.7 %RSE)
    cov_wt_vc <- 1.20;              label("Power exponent of body weight on Vc (unitless)")                    # Jones 2021 Table 1 col 2: Vc allometric exponent = 1.20 (32.7 %RSE)

    # Inter-individual variability (log-normal; diagonal Omega, no off-diagonal
    # covariance estimated; IIV on ka was not estimable from sparse absorption
    # data). Table 1 reports %CV -> omega^2 = log(1 + CV^2):
    #   CL: 34.2 %CV -> log(1 + 0.342^2) = 0.11062
    #   Vc: 79.9 %CV -> log(1 + 0.799^2) = 0.49372
    etalcl ~ 0.11062              # Jones 2021 Table 1 col 2: IIV CL = 34.2 %CV (53.2 %RSE)
    etalvc ~ 0.49372              # Jones 2021 Table 1 col 2: IIV Vc = 79.9 %CV (49.6 %RSE)

    # Proportional residual variability (additive component not estimated).
    # Table 1 reports sigma^2 = 0.0338 (43.7 %RSE); Section 3.2 reports 18.4 %CV
    # (sqrt(0.0338) = 0.18385).
    propSd <- 0.18385;            label("Proportional residual error SD (fraction)")                         # Jones 2021 Table 1 col 2: sigma^2 = 0.0338 (43.7 %RSE); Sec 3.2: 18.4 %CV
  })

  model({
    # Individual structural PK parameters (allometric weight scaling on CL and Vc only;
    # Q and Vp fixed to adult values from Fiedler-Kelly 2019 without weight scaling)
    cl     <- exp(lcl + etalcl) * (WT / 71)^cov_wt_cl
    vc     <- exp(lvc + etalvc) * (WT / 71)^cov_wt_vc
    ka     <- exp(lka)
    q      <- exp(lq)
    vp     <- exp(lvp)
    fdepot <- exp(lfdepot)

    # Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Two-compartment PK with first-order SC absorption (no lag time)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1
    f(depot)          <- fdepot

    # Central plasma concentration (mg/L = ug/mL) and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
