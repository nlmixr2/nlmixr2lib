White_2025_phosphatidylethanol <- function() {
  description <- paste(
    "One-compartment first-order population PK elimination model for erythrocyte",
    "phosphatidylethanol (PEth) in healthy adult drinkers voluntarily abstaining",
    "from alcohol for 4 weeks. Models post-abstinence washout from an individual",
    "initial PEth concentration (rbase = 109 ug/L, IIV 70% CV) with first-order",
    "elimination (kel = ln(2)/t1/2, t1/2 = 7.9 days, k = 0.088 1/day, IIV 7.9% CV)",
    "and log-normal residual unexplained variability (8.5% CV); no demographic or",
    "haematological covariates were significant. Developed in NONMEM 7.5.1 (ADVAN1",
    "TRANS1, FOCE-I) to support a paired-measurement clinical nomogram with a 99.9%",
    "prediction interval distinguishing sustained alcohol abstinence from resumed",
    "consumption.",
    sep = " "
  )
  reference <- paste(
    "White D, Salman S, Joyce DA. Utilising paired measurements of",
    "phosphatidylethanol to monitor early success in alcohol abstinence.",
    "Drug Alcohol Rev. 2025;44(1):80-89.",
    "doi:10.1111/dar.13947. PMID: 39285670. PMCID: PMC11743193.",
    sep = " "
  )
  vignette <- "White_2025_phosphatidylethanol"
  units <- list(time = "day", dosing = "none", concentration = "ug/L")

  compartmentData <- list(
    central = list(
      analyte = "phosphatidylethanol",
      units = "ug/L",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator (baseline)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on t1/2 by forward inclusion (delta OFV > 3.84, p < 0.05); not significant and excluded from final model (Section 2.3 and Section 3.2; Table 1: 15 female [65%], 8 male [35%]).",
      source_name = "SEX"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on t1/2 by forward inclusion (delta OFV > 3.84, p < 0.05); not significant and excluded from final model (Section 2.3 and Section 3.2; Table 1: median 49, IQR 34-59, range 19-74 years).",
      source_name = "AGE"
    ),
    HT = list(
      description = "Height at baseline",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on t1/2 by forward inclusion (delta OFV > 3.84, p < 0.05); not significant and excluded from final model (Section 2.3 and Section 3.2; Table 1: median 173, IQR 163-175, range 153-190 cm).",
      source_name = "HT"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on t1/2 by forward inclusion (delta OFV > 3.84, p < 0.05); not significant and excluded from final model (Section 2.3 and Section 3.2; Table 1: median 79, IQR 68-89, range 47-121 kg).",
      source_name = "WT"
    ),
    RBC = list(
      description = "Red blood cell count (time-varying, measured at each weekly collection)",
      units = "10^12/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on t1/2 by forward inclusion (delta OFV > 3.84, p < 0.05); not significant and excluded from final model (Section 2.3 and Section 3.2; Table 1: median 4.7, IQR 4.5-5.0, range 3.7-5.5 x 10^12/L).",
      source_name = "RCC"
    ),
    HCT = list(
      description = "Haematocrit (time-varying, measured at each weekly collection)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on t1/2 by forward inclusion (delta OFV > 3.84, p < 0.05); not significant and excluded from final model (Section 2.3 and Section 3.2; Table 1: median 42, IQR 40-44, range 36-49%).",
      source_name = "HCT"
    ),
    MCV = list(
      description = "Mean cell volume (time-varying, measured at each weekly collection)",
      units = "fL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on t1/2 by forward inclusion (delta OFV > 3.84, p < 0.05); not significant and excluded from final model (Section 2.3 and Section 3.2; Table 1: median 89.7, IQR 87.9-92.5, range 82-100 fL).",
      source_name = "MCV"
    ),
    RET = list(
      description = "Reticulocyte percentage (time-varying, measured at each weekly collection)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on t1/2 by forward inclusion (delta OFV > 3.84, p < 0.05); not significant and excluded from final model (Section 2.3 and Section 3.2; Table 1: median 1.2, IQR 1.0-1.4, range 0.5-2.4%).",
      source_name = "RET"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    n_observations = 107L,
    age_range = "19-74 years",
    age_median = "49 years (IQR 34-59 years)",
    weight_range = "47-121 kg",
    weight_median = "79 kg (IQR 68-89 kg)",
    height_range = "153-190 cm",
    height_median = "173 cm (IQR 163-175 cm)",
    sex_female_pct = 65.2,
    disease_state = "Healthy adult usual drinkers voluntarily abstaining from alcohol for 4 weeks",
    dose_range = "No administered drug; prior 7-day recalled alcohol consumption (n = 14) median 48 g/day (IQR 32-73, range 14-139 g/day); day-0 erythrocyte PEth median 112 ug/L (IQR 62-189 ug/L)",
    regions = "Perth, Western Australia (PathWest Laboratory Medicine / Sir Charles Gairdner and Osborne Park Hospital)",
    haematology_baseline = "RBC median 4.7 (IQR 4.5-5.0, range 3.7-5.5) x 10^12/L; Hct median 42 (IQR 40-44, range 36-49)%; MCV median 89.7 (IQR 87.9-92.5, range 82-100) fL; reticulocytes median 1.2 (IQR 1.0-1.4, range 0.5-2.4)%",
    notes = "29 usual drinkers recruited; 6 excluded because <=1 sample exceeded LLOQ (8 ug/L); 23 included (21 abstinent throughout 4 weeks plus pre-drinking observations of 2 participants who consumed alcohol on days 18 and 27), yielding 107 quantifiable erythrocyte PEth observations (4 late observations below LOD of 4 ug/L excluded). Demographics in Table 1; serial PEth summaries in Table 2. Estimated in NONMEM 7.5.1 (FOCE-I, ADVAN1 TRANS1) with 1000-sample PsN nonparametric bootstrap."
  )

  ini({
    # Structural parameters -- Table 3 and Supporting Information Data S1 NONMEM control file.
    # Data S1 parameterises T12 in hours ($THETA(2) = 190 h = 7.917 days) and derives
    # K = LOG(2)/T12 (Eq. 1); all paper tables and figures report time in days.
    lrbase <- log(109);                 label("Initial erythrocyte PEth concentration at start of abstinence (ug/L)") # Table 3 'Initial PEth' = 109 ug/L (bootstrap median 108, 95% CI 81.0-144); Data S1 $THETA(1) = 109
    lkel   <- log(log(2) / (190 / 24)); label("First-order erythrocyte PEth elimination rate constant (1/day)")       # Data S1 $THETA(2) 'T12' = 190 h (7.917 days) -> k = 0.0876 1/day; Table 3 't1/2' = 7.9 days [7.6-8.2], 'k' = 0.088 day^-1 (0.085-0.091)

    # Inter-individual variability -- Data S1 diagonal $OMEGA block.
    # Table 3 reports %CV via the small-variance approximation 100 * sqrt(omega^2).
    # Because etalkel is an independent symmetric Gaussian random effect, exp(etalkel)
    # on kel = ln(2)/t1/2 has the exact same distribution as exp(eta) on t1/2.
    etalrbase ~ 0.494   # Data S1 $OMEGA(1) 'INITIALPPV' = 0.494; Table 3 IIV initial PEth = 70% CV (100*sqrt(0.494) = 70.3%, shrinkage 0.4%)
    etalkel   ~ 0.00626 # Data S1 $OMEGA(2) 'T12PPV' = 0.00626; Table 3 IIV t1/2 = 7.9% CV (100*sqrt(0.00626) = 7.91%, shrinkage 16%)

    # Residual unexplained variability -- Data S1 $ERROR: Y = LOG(F) + ERR(1)*W (W = 1), $SIGMA = 0.00727.
    # Additive error on the natural-log scale is exact log-normal error Cc ~ lnorm(expSd).
    expSd <- sqrt(0.00727); label("Log-normal residual error SD on erythrocyte PEth (unitless)") # Data S1 $SIGMA = 0.00727 (SD = 0.08526); Table 3 residual variability = 8.5% CV (shrinkage 20%)
  })

  model({
    # Individual parameters
    rbase <- exp(lrbase + etalrbase)
    kel   <- exp(lkel + etalkel)

    # One-compartment first-order washout initialized at individual day-0 erythrocyte PEth.
    # Equivalent to Data S1 ADVAN1 TRANS1 with S1 = 1, F1 = rbase, and a unit bolus at t = 0.
    central(0)    <- rbase
    d/dt(central) <- -kel * central

    # Observation and log-normal residual error
    Cc <- central
    Cc ~ lnorm(expSd)
  })
}
