Simon_2018_baclofen <- function() {
  description <- paste(
    "One-compartment linear population PK model with first-order oral",
    "absorption and elimination for high-dose racemic baclofen (30-300",
    "mg/day, Xylka 20 mg tablet formulation) in adults with alcohol use",
    "disorder. Parameterized in apparent clearance (CL/F), apparent volume",
    "of distribution (Vd/F), and absorption rate constant (Ka) with",
    "exponential between-subject variability on all three parameters,",
    "exponential residual unexplained variability, and no retained",
    "covariates.",
    sep = " "
  )
  reference <- paste(
    "Simon N, Moirand R, Dematteis M, Bordet R, Deplanque D, Rolland B.",
    "Full-Profile Pharmacokinetic Study of High Dose Baclofen in Subjects",
    "With Alcohol Use Disorder. Front Psychiatry. 2018;9:385.",
    "doi:10.3389/fpsyt.2018.00385. PMID: 30190685. PMCID: PMC6115517.",
    sep = " "
  )
  vignette <- "Simon_2018_baclofen"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "baclofen",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "baclofen",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in upward/backward covariate modeling (Materials and methods, Results); not significant and not retained.",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in upward/backward covariate modeling (Materials and methods, Results); not significant and not retained.",
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened as sex (1 male, 2 female; coded SEX = 0 male, 1 female in covariate equation) in upward/backward modeling; not significant and not retained.",
      source_name = "sex"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in upward/backward covariate modeling (Materials and methods, Results); not significant and not retained.",
      source_name = "BMI"
    ),
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in upward/backward covariate modeling (Materials and methods, Results); not significant and not retained.",
      source_name = "LBM"
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in upward/backward covariate modeling (Materials and methods, Results); patients with CrCl < 30 mL/min were excluded; not significant and not retained.",
      source_name = "CRCL"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in upward/backward covariate modeling (Materials and methods, Results); not significant and not retained.",
      source_name = "CREA"
    ),
    TBILI = list(
      description = "Bilirubin",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in upward/backward covariate modeling (Materials and methods, Results); not significant and not retained.",
      source_name = "bilirubin"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in upward/backward covariate modeling (Materials and methods, Results); not significant and not retained.",
      source_name = "AST"
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in upward/backward covariate modeling (Materials and methods, Results); not significant and not retained.",
      source_name = "ALT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 57L,
    n_studies = 1L,
    n_observations = 522L,
    age_range = "23.4-75.0 years (Table 1)",
    age_mean = "46.76 years (SD 11.73; Table 1)",
    sex_female_pct = 33.3,
    disease_state = paste(
      "Adults with DSM-5 alcohol use disorder on stable oral baclofen for",
      "abstinence maintenance (57.9%) or drinking reduction (42.1%). Normal",
      "hepatic function or Child-Pugh A/B cirrhosis allowed (3 subjects had",
      "Child-Pugh A cirrhosis); Child-Pugh C and severe renal impairment",
      "(Cockcroft-Gault CrCl < 30 mL/min) excluded."
    ),
    dose_range = paste(
      "30-300 mg/day oral baclofen at steady state (mean 147.19 +/- 81.91",
      "mg/day; 2-8 intakes/day, mean 3.46 +/- 1.13; 10.0-125.0 mg/intake,",
      "mean 43.80 +/- 25.26 mg) stratified into four groups: <60 mg/day",
      "(N = 10), 60-120 mg/day (N = 15), >120-180 mg/day (N = 16), and",
      ">180 mg/day (N = 16) (Table 1)."
    ),
    regions = "France (three university hospital CICs: Lille, Rennes, Grenoble)",
    notes = paste(
      "Phase I open-label steady-state study (EudraCT 2013-003412-46) of",
      "racemic baclofen (Xylka 20 mg oral tablets). 60 subjects enrolled;",
      "3 discontinued prior to dosing, leaving 57 subjects and 522 plasma",
      "concentrations (9-10 samples/subject across 2 consecutive doses on",
      "Day 1 plus a Day 2 pre-dose trough; LC-MS/MS linear range 5.00-500",
      "ng/mL with dilution above ULOQ). 73.7% smokers (mean 18.31 cig/day).",
      "Daily baclofen dose, dose group (GP), daily intake count, and",
      "prothrombin time (%) were also screened as covariates and not",
      "retained. Fitted with NONMEM 7.3.0 (ADVAN2 TRANS2, FOCE with",
      "interaction)."
    )
  )

  ini({
    # Structural PK parameters (Table 2; NONMEM ADVAN2 TRANS2)
    lka <- log(1.64); label("First-order absorption rate constant Ka (1/h)")  # Table 2: Ka = 1.64 1/h (RSE 10%, bootstrap 95% CI 1.34-2.00)
    lcl <- log(11.6); label("Apparent oral clearance CL/F (L/h)")             # Table 2: CL/F = 11.6 L/h (RSE 3%, bootstrap 95% CI 10.8-12.3)
    lvc <- log(72.8); label("Apparent volume of distribution Vd/F (L)")       # Table 2: Vd/F = 72.8 L (RSE 5%, bootstrap 95% CI 66.5-80.4)

    # Exponential between-subject variability (Table 2 reports SD omega; converted to variance omega^2)
    etalcl ~ 0.0441  # Table 2: omega(CL/F) = 0.21 (RSE 14%, bootstrap 95% CI 0.16-0.27); omega^2 = 0.21^2
    etalvc ~ 0.0484  # Table 2: omega(Vd/F) = 0.22 (RSE 31%, bootstrap 95% CI 0.11-0.36); omega^2 = 0.22^2
    etalka ~ 0.1936  # Table 2: omega(Ka) = 0.44 (RSE 24%, bootstrap 95% CI 0.19-0.65); omega^2 = 0.44^2

    # Exponential residual unexplained variability (Results, Table 2)
    expSd <- 0.24; label("Exponential (log-scale) residual error SD (unitless)")  # Table 2: sigma exponential = 0.24 (RSE 5%, bootstrap 95% CI 0.21-0.26)
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
