Zheng_2018_durvalumab_tk <- function() {
  description <- paste(
    "Tumor kinetic model of the sum of longest diameters (SLD) of target lesions",
    "in locally advanced or metastatic urothelial carcinoma treated with",
    "durvalumab 10 mg/kg every 2 weeks (Zheng 2018, study 1108). First-order",
    "tumor growth and second-order (TS^2) tumor killing switched on through a",
    "5-stage transit-compartment immune-response delay; a two-class mixture gives",
    "about half of the patients no delay (MIX_DELAY_KILL = 0). Liver metastasis",
    "increases the growth rate; immune-cell PD-L1 expression and baseline SLD",
    "(power, capped above 145 mm) modify the killing rate. Box-Cox random effects",
    "on growth and killing. There is no PK or exposure term: durvalumab acts",
    "through the killing term from the first dose. The output tumor_size is the",
    "predicted SLD that drives modellib('Zheng_2018_durvalumab_os') and",
    "modellib('Zheng_2018_durvalumab_dropout') as SLD_PRED.",
    sep = " "
  )
  reference <- paste(
    "Zheng Y, Narwal R, Jin C, Baverel PG, Jin X, Gupta A, Ben Y, Wang B,",
    "Mukhopadhyay P, Higgs BW, Roskos L. Population Modeling of Tumor Kinetics",
    "and Overall Survival to Identify Prognostic and Predictive Biomarkers of",
    "Efficacy for Durvalumab in Patients With Urothelial Carcinoma. Clin",
    "Pharmacol Ther. 2018;103(4):643-652. doi:10.1002/cpt.986.",
    "Final estimates are in Table 2; the structural and random-effect equations",
    "are in the Supplementary Information (Model Equations). Sister model files",
    "from the same paper: modellib('Zheng_2018_durvalumab_os') and",
    "modellib('Zheng_2018_durvalumab_dropout').",
    sep = " "
  )
  vignette <- "Zheng_2018_durvalumab"

  units <- list(
    time = "week",
    dosing = "n/a (no dose events; the killing term is active from time 0)",
    concentration = "mm (tumor_size is the sum of longest diameters)"
  )

  compartmentData <- list(
    tumor_size = list(
      analyte = "sum of longest diameters of target lesions (RECIST 1.1)",
      units = "mm",
      specimen = "tumor",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "immune-response delay signal, transit stage 1 of 5",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "immune-response delay signal, transit stage 2 of 5",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "immune-response delay signal, transit stage 3 of 5",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit4 = list(
      analyte = "immune-response delay signal, transit stage 4 of 5",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit5 = list(
      analyte = "immune-response delay signal, transit stage 5 of 5 (Rim in the delayed-killing class)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    TUM_SLD = list(
      description = "Observed baseline sum of longest diameters of the target lesions (RECIST 1.1, blinded independent central review). Sets the initial tumor size and enters the killing rate.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      source_name = "TBSL (Table 2; Supplementary Information TS(0) = TBSL)",
      notes = "Population median 59.9 mm, range 16.2-333 mm (Table 1). The killing-rate effect is (min(TUM_SLD, 145) / 59.9)^-1.24, so SLD above 145 mm has no further effect."
    ),
    LMET = list(
      description = "Liver metastasis at baseline (1 = present, 0 = absent).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no liver metastasis)",
      source_name = "LM (Table 2)",
      notes = "43.5% of the cohort had liver metastasis (Table 1). Growth rate multiplied by (1 + 0.616 * LMET)."
    ),
    PDL1_IC = list(
      description = "Baseline PD-L1 expression on tumor-infiltrating immune cells, percent of tumor area (0-100).",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      source_name = "IC (Table 1, Table 2)",
      notes = paste(
        "Population median 20%, range 0-100%, available in 146 of 186 patients (Table 1).",
        "The coefficient is per unit fraction: kkill is multiplied by (1 + 1.08 * (PDL1_IC / 100 - 0.20)), which reproduces the paper's statement that an IC of 100% raises kkill by 86%.",
        "The paper does not say how missing values were handled or name the assay; set a missing value to the median (20) to give no effect.",
        sep = " "
      )
    ),
    MIX_DELAY_KILL = list(
      description = "Latent mixture class: 1 = delayed tumor killing (transit-compartment delay with mean delay time DTIM), 0 = immediate killing (DTIM = 0).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (immediate killing)",
      source_name = "mp (Supplementary Information; mp = 1 delayed, mp = 2 no delay)",
      notes = "Table 2 P(DTIM = 0) = 0.489, so draw MIX_DELAY_KILL ~ Bernoulli(0.511) for population simulation. Encoded as a covariate because the NONMEM $MIXTURE assignment is a per-subject latent class."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 186L,
    n_studies = 1L,
    age_range = "34-88 years",
    age_median = "67 years",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "Locally advanced or metastatic urothelial carcinoma that progressed on, was ineligible for, or refused prior chemotherapy (dose-expansion cohort of study 1108, NCT01693562)",
    dose_range = "durvalumab 10 mg/kg IV every 2 weeks",
    regions = "not reported",
    n_with_post_baseline_tumor = 159L,
    notes = paste(
      "Table 1: baseline SLD median 59.9 mm (16.2-333); TC median 5%, IC median 20%;",
      "liver metastasis 43.5%; lymph-node-only disease 7%; ECOG 1 66.7%; line of therapy 2 60.8%, >= 3 34.4%.",
      "Tumor assessments at weeks 6, 12 and 16 and every 8 weeks thereafter; data cutoff October 2016.",
      sep = " "
    )
  )

  paper_specific_parameters <- c("ltum_sld_hinge")

  ini({
    # Table 2 (final tumor kinetic model). kg,TV and kkill,TV are the values at
    # LM = 0, the median IC (20%) and the median baseline SLD (59.9 mm).
    lkgrow <- log(0.076)
    label("Typical tumor growth rate constant kg at LM = 0 (1/week)") # Table 2: kg,TV = 0.076 1/week
    lkkill <- log(0.00145)
    label("Typical second-order tumor killing rate constant kkill (1/(mm*week))") # Table 2: kkill,TV = 0.00145 1/(week*mm)
    lmtt <- log(4.49)
    label("Typical mean delay time DTIM of the immune-response transit chain in the delayed-killing class (week)") # Table 2: DTIM,TV = 4.49 weeks

    cov_lmet_kgrow <- 0.616
    label("Fractional change in kg with liver metastasis (unitless)") # Table 2: theta LM~kg = 0.616
    cov_pdl1_ic_kkill <- 1.08
    label("Linear change in kkill per unit fraction of immune-cell PD-L1 from 0.20 (unitless)") # Table 2: theta IC~kkill = 1.08
    cov_tum_sld_kkill <- -1.24
    label("Power exponent of baseline SLD (relative to 59.9 mm) on kkill (unitless)") # Table 2: theta TBSL~kkill = -1.24
    ltum_sld_hinge <- log(145)
    label("Baseline SLD above which kkill no longer depends on baseline SLD (mm)") # Table 2: theta2,TBSL~kkill = 145 mm

    boxcox_lkgrow <- -2.63
    label("Box-Cox shape parameter of the random effect on kg (unitless)") # Table 2: gamma eta kg = -2.63
    boxcox_lkkill <- 0.033
    label("Box-Cox shape parameter of the random effect on kkill (unitless)") # Table 2: gamma eta kkill = 0.033

    # Table 2 variances and covariances; the table reports no kkill-DTIM
    # covariance (Table S3 M0: covariance between kg and kkill and kg and DTIM).
    etalkgrow + etalkkill + etalmtt ~ c(
      0.465,
      0.368, 0.778,
      -0.282, fixed(0), 0.776
    ) # Table 2: omega2 kg 0.465, kkill 0.778, DTIM 0.776; cov kg-kkill 0.368, kg-DTIM -0.282

    addSd <- 3.6
    label("Additive residual error on the SLD (mm)") # Table 2: epsilon add = 3.6 mm
  })

  model({
    # Box-Cox transformed random effects (Table 2 Eq. 2; Supplementary
    # Information): eta_tilde = ((exp(eta))^gamma - 1) / gamma.
    phi_lkgrow <- (exp(etalkgrow)^boxcox_lkgrow - 1) / boxcox_lkgrow
    phi_lkkill <- (exp(etalkkill)^boxcox_lkkill - 1) / boxcox_lkkill

    # Final covariate equations (Table 2 footnote); IC enters as a fraction.
    tum_sld_hinge <- exp(ltum_sld_hinge)
    kgrow <- exp(lkgrow + phi_lkgrow) * (1 + cov_lmet_kgrow * LMET)
    kkill <- exp(lkkill + phi_lkkill) *
      (1 + cov_pdl1_ic_kkill * (PDL1_IC / 100 - 0.20)) *
      (min(TUM_SLD, tum_sld_hinge) / 59.9)^cov_tum_sld_kkill
    mtt <- exp(lmtt + etalmtt)
    ktr <- 5 / mtt

    # Immune-response delay: 5 transit stages, mean transit time DTIM = 5 / ktr
    # (Supplementary Information). Rim is the cumulative step response, which
    # rises from 0 to 1; the supplement prints Rim(t) = R4(t) of a decaying
    # chain, which falls back to 0 and contradicts the steady-state tumor size
    # stated in the Methods (see the vignette, Assumptions and deviations).
    d/dt(transit1) <- ktr * (1 - transit1)
    d/dt(transit2) <- ktr * (transit1 - transit2)
    d/dt(transit3) <- ktr * (transit2 - transit3)
    d/dt(transit4) <- ktr * (transit3 - transit4)
    d/dt(transit5) <- ktr * (transit4 - transit5)
    rim <- MIX_DELAY_KILL * transit5 + (1 - MIX_DELAY_KILL)

    # Eq. 1: TS' = kg * TS - kkill * TS^2 * Rim, with TS(0) = TBSL.
    tumor_size(0) <- TUM_SLD
    d/dt(tumor_size) <- kgrow * tumor_size - kkill * tumor_size^2 * rim

    tumor_size ~ add(addSd)
  })
}
