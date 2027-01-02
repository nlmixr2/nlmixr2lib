Bondareva_2021_meropenem <- function() {
  description <- paste(
    "One-compartment IV population PK model for meropenem in 116 adult",
    "intensive care unit (ICU) patients estimated from routine therapeutic",
    "drug monitoring (TDM) peak-trough data (Bondareva 2021, PAGE 29 Abstr",
    "9827). Pmetrics non-parametric fit parameterised by an elimination rate",
    "constant (Kel) and an absolute volume of distribution (Vd), with",
    "zero-order (IV infusion) input and no covariates in the population model:",
    "post-hoc regressions of individual clearance on Cockcroft-Gault",
    "creatinine clearance and age were evaluated separately and are not part",
    "of the population model. The non-parametric joint density is approximated",
    "by independent log-normal marginals anchored at the reported medians and",
    "CV%. Residual error was not reported in the conference abstract and is",
    "carried as fixed zero.",
    sep = " "
  )
  reference <- "Bondareva I, Zyryanov S, Chenkurov M. Population pharmacokinetics of meropenem in adult intensive care unit (ICU) patients estimated from therapeutic drug monitoring data (TDM) data. PAGE 29 (2021) Abstr 9827 [www.page-meeting.org/?abstract=9827]."
  vignette <- "Bondareva_2021_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "meropenem",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  # Investigated in Objectives / post-hoc regression analyses against individual
  # Bayesian posterior clearance (Results), but not included in the population
  # PK model itself.
  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Cockcroft-Gault estimated creatinine clearance",
      units = "L/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Source alias 'CL_Cr' reported in L/h (mean 4.24 +/- 2.27 L/h, approx 70.7 +/- 37.8 mL/min; canonical CRCL carries mL/min/1.73 m^2). Post-hoc linear regression of individual CL on CL_Cr was statistically significant for CL_Cr <= 7 L/h (CL = 0.95 * CL_Cr + 4.3 L/h, n = 96, p < 0.001) with no correlation for CL_Cr > 7 L/h (n = 20, p = 0.62); not part of the population PK model.",
      source_name = "CL_Cr"
    ),
    AGE = list(
      description = "Patient age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Mean 67.7 +/- 13.6 years (range 24-93 years). Post-hoc regression showed age negatively influenced individual meropenem CL (p = 0.009; mean CL 8.0 L/h in elderly vs 10.3 L/h in younger patients, p = 0.032, attributed to reduced renal function); no regression coefficient reported and not part of the population PK model.",
      source_name = "age"
    ),
    WT = list(
      description = "Body weight at blood sampling",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Mean 79.5 +/- 19.7 kg at blood sampling. Listed among covariates investigated in Objectives, but not retained in the population PK model; Vd and derived CL are absolute (L and L/h).",
      source_name = "weight"
    ),
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Source alias 'gender' (about 60% male, i.e. approx 40% female). Listed among covariates investigated in Objectives, but not retained in the population PK model.",
      source_name = "gender"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 116L,
    n_studies = 1L,
    n_observations = 223L,
    age_range = "24-93 years (mean 67.7 +/- 13.6 years)",
    weight_range = "mean 79.5 +/- 19.7 kg at blood sampling (range not reported)",
    sex_female_pct = 40,
    race_ethnicity = "Not reported (single-centre Russian adult ICU cohort)",
    disease_state = paste(
      "Adult ICU patients treated with meropenem for severe infections.",
      "From 131 adult ICU patients with routine TDM data, 116 non-dialysis",
      "patients (223 concentrations) informed the population PK model, and",
      "15 patients on dialysis were described separately."
    ),
    renal_function = paste(
      "Cockcroft-Gault creatinine clearance 4.24 +/- 2.27 L/h",
      "(approx 70.7 +/- 37.8 mL/min); n = 96 with CLcr <= 7 L/h and",
      "n = 20 with CLcr > 7 L/h."
    ),
    dose_range = "1-6 g/day IV (0.5-3 h infusions, 1-3 times daily)",
    regions = "Russia (Moscow; RUDN University / State Budgetary Institution of Healthcare)",
    notes = paste(
      "Demographics and dosing from Bondareva 2021 PAGE 29 Abstr 9827 Methods",
      "and Results. Retrospective routine TDM with predose (C_trough) and",
      "end-of-infusion (peak) blood samples assayed by HPLC; TDM occurred",
      "within the first 4 days of therapy in 90/116 (77.6%) patients.",
      "External validation used a separate TDM dataset of 25 patients not",
      "included in estimation. Note: Results trough-breakpoint counts",
      "(15 = 11.5% < 2 ug/mL, 50 = 38.2% >= 8 ug/mL, 12 = 9.2% > 16 ug/mL,",
      "3 = 2.3% > 44.5 ug/mL) use N = 131 as denominator."
    )
  )

  ini({
    # Structural parameters: Bondareva 2021 PAGE 29 Abstr 9827 Results,
    # 'mean +/- SD (median)' of the Pmetrics non-parametric population
    # distribution. The MEDIAN is encoded as exp(theta) because in a
    # log-normal marginal X = exp(theta + eta), exp(theta) is the median and
    # exp(theta) * sqrt(1 + CV^2) is the arithmetic mean. Using the medians
    # (0.321 1/h and 25.0 L) reproduces the abstract's derived medians
    # (CL = 0.321 * 25.0 = 8.03 L/h vs 8.1 L/h; T1/2 = log(2)/0.321 = 2.16 h
    # vs 2.14 h) and closely matches the reported arithmetic mean/SD of Kel
    # (0.353 +/- 0.160 vs 0.351 +/- 0.160 1/h). Consistent with sibling
    # RUDN/Pmetrics model Zyryanov_2023_meropenem.R.
    lkel <- log(0.321); label("Elimination rate constant Kel (1/h)")   # PAGE 29 Abstr 9827 Results: Kel 0.351 +/- 0.160 (median 0.321) 1/h
    lvc  <- log(25.0);  label("Volume of distribution Vd (L)")         # PAGE 29 Abstr 9827 Results: Vd 27.2 +/- 15.91 (median 25.0) L

    # Between-subject variability: PAGE 29 Abstr 9827 Results reports
    # 'interindividual variability (CV) of 45.4 and 58.6%, respectively'
    # (= SD / mean of the Pmetrics non-parametric distribution). Encoded as
    # independent log-normal marginals with omega^2 = log(CV^2 + 1); joint
    # support-point correlations between Kel and Vd are not reported.
    etalkel ~ 0.187405 # PAGE 29 Abstr 9827 Results: Kel IIV CV 45.4%, log(0.454^2 + 1)
    etalvc  ~ 0.295201 # PAGE 29 Abstr 9827 Results: Vd IIV CV 58.6%, log(0.586^2 + 1)

    # Residual error: NOT reported in Bondareva 2021 PAGE 29 Abstr 9827
    # (neither the Pmetrics assay-error polynomial coefficients nor gamma /
    # lambda are printed). Encoded as fixed(0) rather than substituting
    # class-typical placeholders; see vignette Errata.
    propSd <- fixed(0); label("Proportional residual SD; not reported in abstract (fraction)") # PAGE 29 Abstr 9827: residual error not reported
    addSd  <- fixed(0); label("Additive residual SD; not reported in abstract (ug/mL)")       # PAGE 29 Abstr 9827: residual error not reported
  })

  model({
    # Methods: linear one-compartment model with IV infusion input and
    # first-order elimination, parameterised by Kel and Vd. Derived CL = Kel * Vd.
    kel <- exp(lkel + etalkel)
    vc  <- exp(lvc + etalvc)
    cl  <- kel * vc

    d/dt(central) <- -kel * central

    # Dose in mg, Vd in L -> mg/L == ug/mL (matches abstract serum ug/mL).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
