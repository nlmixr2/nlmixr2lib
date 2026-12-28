FDA_2008_eplerenone <- function() {
  description <- paste(
    "Two-compartment population PK model for oral eplerenone with first-order",
    "absorption and an absorption lag time in pediatric patients aged 4-16",
    "years with hypertension (FDA NDA 021437 SUPPL-5 Clinical Pharmacology",
    "BPCA review, 2008; sponsor report RR 754-00063, final model pooling",
    "Studies NE3-01-02-055 and A6141077). Body weight enters apparent central",
    "volume as a linear additive term (0.500 L/kg about 45 kg); Q/F and Vp/F",
    "are fixed from rich-sampling modelling; the log-scale residual error",
    "differs by study."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology Review (Pediatric, BPCA), NDA 021437 SUPPL-5",
    "(NDA 21-437 SE5), Inspra (eplerenone) tablets, Pfizer; decision date",
    "2008-01-31. Section 4.2.3 'Population PK study report in pediatric",
    "patients (754-00063)', Table 6 'Mean and 95% Confidence Interval Results",
    "for the Base and Final Models' (PDF p. 47).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021437S005_Eplerenone_Clinpharm_BPCA.pdf",
    sep = " "
  )
  vignette <- "FDA_2008_eplerenone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "eplerenone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "eplerenone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "eplerenone", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear additive effect on Vc/F centred on 45 kg: Vc/F = 30.7 + 0.500 *",
        "(WT - 45) L (Table 6 footnote d, 'For a 45-kg subject'; Section 4.2.3",
        "RESULTS, 'increased or decreased by 0.5 L for every kg of total body",
        "weight'). The sponsor used baseline weight because weight changed little",
        "over the study. Studied range about 17-150 kg (Figure 2)."
      ),
      source_name = "BWT"
    ),
    STUDY_A6141077 = list(
      description = paste(
        "1 = record from Study A6141077 (open-label long-term safety study, sparse",
        "sampling at Weeks 6 and 12); 0 = Study NE3-01-02-055 (single-dose study,",
        "intensive sampling)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study NE3-01-02-055)",
      notes = paste(
        "Selects the study-specific log-scale residual SD (Table 6 sigma_55 vs",
        "sigma_1077). No effect on any PK parameter; set to 0 or 1 for a",
        "simulated population according to which assay/sampling design is meant."
      ),
      source_name = "study (sigma_55 / sigma_1077)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Tested on CL/F and Vc/F; not retained (Section 4.2.3 CONCLUSIONS). Age",
        "and weight were highly correlated (Figure 2), so weight was carried",
        "forward instead."
      )
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "No statistically significant sex effect (Section 2.3.1, Figure 5)."
    ),
    RACE_BLACK = list(
      description = "Black race indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "No statistically significant race effect (Section 2.3.1, Figure 6);",
        "only 5 white subjects were in the analysis."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 51L,
    n_studies = 2L,
    age_range = "4-16 years (5 aged 2-6, 15 aged 6-11, 31 aged 12-16; Table 3)",
    weight_range = "about 17-150 kg (Figure 2)",
    race_ethnicity = "40% black across the two pediatric PK studies; 5 white subjects (9.8%); most others Asian (Sections 1.3 and 2.3.1)",
    disease_state = "Pediatric hypertension",
    dose_range = paste(
      "Study NE3-01-02-055: single oral dose of 12.5 mg (2-5 years), 50 mg",
      "(6-11 years) or 100 mg (12-16 years). Study A6141077: 25 mg once daily",
      "titrated up to 50 mg twice daily (25-100 mg/day)."
    ),
    regions = "United States, India and the Russian Federation (Study A6141077 sites)",
    notes = paste(
      "Model fitted by the sponsor (Pfizer, report RR 754-00063) in NONMEM",
      "with FOCE and reviewed as acceptable by the FDA Office of Clinical",
      "Pharmacology. The 8 adults of Study NE3-01-02-055 were not part of",
      "this cross-study pediatric analysis."
    )
  )

  ini({
    lka <- log(1.56)
    label("First-order absorption rate constant (1/h)") # Table 6 final model: ka (theta3) = 1.56 (0.53-2.59) hr^-1
    ltlag <- log(0.273)
    label("Absorption lag time (h)") # Table 6 final model: tlag (theta4) = 0.273 (0.097-0.449) hr
    lcl <- log(5.95)
    label("Apparent clearance CL/F (L/h)") # Table 6 final model: CL/F (theta1) = 5.95 (4.72-7.18) L/hr
    lvc <- log(30.7)
    label("Apparent central volume Vc/F at 45 kg (L)") # Table 6 final model: Vc/F (theta2) = 30.7 (24.6-36.8) L, footnote d 'For a 45-kg subject'
    lvp <- fixed(log(42.1))
    label("Apparent peripheral volume Vp/F (L)") # Table 6: Vp/F (theta5) = 42.1 (FIXED); Section 4.2.3 METHODS: fixed from rich-sampling modelling
    lq <- fixed(log(0.856))
    label("Apparent intercompartmental clearance Q/F (L/h)") # Table 6: Q/F (theta6) = 0.856 (FIXED)
    cov_wt_vc <- 0.500
    label("Linear additive effect of WT on Vc/F per kg above 45 kg (L/kg)") # Table 6 final model: theta_BWT(Vc/F) (theta9) = 0.500 (0.298-0.702) L/kg

    # IIV reported as 'approximate CV' (Section 4.2.3 METHODS), i.e. sqrt(omega^2);
    # omega^2 = CV^2. Covariance = 0.327 * 0.736 * 0.330 = 0.07942.
    etalcl + etalvc ~ c(0.5417, 0.07942, 0.1089) # Table 6 final model: omega CL/F 73.6% CV, omega Vc/F 33.0% CV, rho 0.327
    etalka ~ 2.4649 # Table 6 final model: omega ka 157% CV

    # Additive error on log-transformed concentrations, study-dependent; CV = log-scale SD.
    expSd_Cc_study55 <- 0.177
    label("Log-scale residual SD, Study NE3-01-02-055 (unitless)") # Table 6 final model: sigma_55 = 17.7 (10.7-24.7) CV%
    expSd_Cc_study1077 <- 0.293
    label("Log-scale residual SD, Study A6141077 (unitless)") # Table 6 final model: sigma_1077 = 29.3 (20.4-38.2) CV%
  })

  model({
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl)
    vc <- (exp(lvc) + cov_wt_vc * (WT - 45)) * exp(etalvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    expSd <- expSd_Cc_study55 * (1 - STUDY_A6141077) + expSd_Cc_study1077 * STUDY_A6141077
    Cc ~ lnorm(expSd)
  })
}
