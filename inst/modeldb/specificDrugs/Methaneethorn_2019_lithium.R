Methaneethorn_2019_lithium <- function() {
  description <- paste(
    "One-compartment population pharmacokinetic model with first-order",
    "absorption (ka fixed) and first-order elimination (V/F fixed) for",
    "lithium in 222 Thai patients with bipolar disorder and acute mania",
    "(trough therapeutic-drug-monitoring samples), from Methaneethorn and",
    "Sringam 2019. Apparent clearance CL/F scales as a power of body weight",
    "(centered on 65 kg) and age (centered on 38 years). Doses are in mg of",
    "lithium carbonate and concentrations in mg/L of lithium carbonate",
    "(1 mEq/L = 1 mmol/L = 36.945 mg/L lithium carbonate; MW Li2CO3 =",
    "73.89 g/mol, 2 mEq Li+ per mmol).",
    sep = " "
  )
  reference <- paste(
    "Methaneethorn J, Sringam S.",
    "Factors influencing lithium pharmacokinetics in patients with acute",
    "mania: A population pharmacokinetic analysis.",
    "Hum Psychopharmacol Clin Exp. 2019;34:e2697.",
    "doi:10.1002/hup.2697.",
    "Parameter estimates are in Table 4; final CL/F equation is on page 5.",
    sep = " "
  )
  vignette <- "Methaneethorn_2019_lithium"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F centered on the cohort median of 65 kg",
        "(page 5 equation: (WT/65)^0.425; Table 2 model-building set",
        "mean +/- SD 64.6 +/- 14.4 kg, range 40.0-106.0 kg).",
        sep = " "
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Subject age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F centered on the cohort median of 38 years",
        "(page 5 equation: (age/38)^(-0.242); Table 2 model-building set",
        "mean +/- SD 37.5 +/- 14.4 years, range 16.0-75.0 years).",
        sep = " "
      ),
      source_name = "age"
    )
  )

  # Covariates screened in stepwise modeling (Table 3) and not retained
  # in the final model. Documentation only -- none is referenced in model().
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Tested as a linear additive effect on CL/F (Table 3). Significant",
        "in Step 1 forward addition (dMOFV = -5.715), but not retained in",
        "Step 2 after adding WT (dMOFV = -1.157). No final coefficient",
        "reported.",
        sep = " "
      )
    ),
    BMI = list(
      description = "Body mass index.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested as an exponential effect on CL/F in Step 1 (Table 3;",
        "dMOFV = +86.436). Not retained.",
        sep = " "
      )
    ),
    CREAT = list(
      description = "Serum creatinine.",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested as an exponential effect on CL/F in Step 1 (Table 3;",
        "dMOFV = +126.577). Not retained; most patients had normal renal",
        "function (mean 0.8 +/- 0.2 mg/dL, range 0.4-1.6 mg/dL).",
        sep = " "
      )
    ),
    CRCL = list(
      description = "Creatinine clearance.",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested as an exponential effect on CL/F in Step 1 (Table 3;",
        "dMOFV = +152.316). Not retained.",
        sep = " "
      )
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "lithium carbonate",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "lithium carbonate",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 222L,
    n_subjects_validation = 40L,
    n_studies = 1L,
    age_range = "16.0-75.0 years",
    age_mean = "37.5 +/- 14.4 years",
    age_median = "38 years",
    weight_range = "40.0-106.0 kg",
    weight_mean = "64.6 +/- 14.4 kg",
    weight_median = "65 kg",
    sex_female_pct = 48.5,
    race_ethnicity = c(Asian = 100),
    disease_state = "Bipolar disorder (DSM-IV) with acute mania.",
    dose_range = paste(
      "Oral lithium carbonate 300-1,500 mg/day (mean 848.6 +/- 231.4 mg/day;",
      "3.4-24.5 mg/kg/day), administered two or three times daily.",
      sep = " "
    ),
    renal_function = paste(
      "Serum creatinine 0.4-1.6 mg/dL (mean 0.8 +/- 0.2 mg/dL); only 5",
      "patients had serum creatinine > 1.2 mg/dL.",
      sep = " "
    ),
    regions = "Thailand",
    notes = paste(
      "Retrospective routine therapeutic-drug-monitoring cohort from Somdet",
      "Chaopraya Institute of Psychiatry Hospital, Thailand (Methods 2.1,",
      "Table 2). Model-building set N = 222 (Table 2 lists 106 male [51.5%]",
      "and 100 female [48.5%], summing to 206; 214 aged 18-65 [96.4%] and",
      "8 aged >65 [3.6%]); external validation set N = 40 (mean WT 58.9 kg,",
      "mean age 41.2 years, 57.5% female, mean dose 847.5 mg/day). Steady",
      "state assumed after >5 days on the same dosage. Trough serum samples",
      "collected before the morning dose and assayed by ion-selective",
      "electrode (SpotLyte, Menarini Diagnostics; LLOQ 0.01 mEq/L, no BLQ).",
      "Commonly coprescribed drugs screened on CL/F and excluded (Table 3):",
      "risperidone, diazepam, clonazepam, valproic acid, and perphenazine.",
      "NONMEM 7.3, FOCE-I, ADVAN2 TRANS2. Baseline demographics: Table 2.",
      sep = " "
    )
  )

  ini({
    # All parameter estimates: Methaneethorn and Sringam 2019, Table 4
    # ('Estimates of fixed and random effects of the final model and
    # bootstrap results', p. 5) and final CL/F equation (p. 5).
    # Disposition parameters are apparent (relative to unestimated F).

    # ---- Absorption ------------------------------------------------
    lka <- fixed(log(0.462))
    label("First-order absorption rate constant ka, literature value from Jermain 1991 (1/h)")
    # Table 4 (p. 5) and Section 3.2 (p. 3): Ka = 0.462 hr^-1 [fixed] (Jermain et al. 1991); Abstract typo prints 0.426

    # ---- Disposition -----------------------------------------------
    lcl <- log(1.43)
    label("Apparent clearance CL/F at WT = 65 kg and AGE = 38 years (L/h)")
    # Table 4 (p. 5): CL/F = 1.43 L/hr [95% CI 1.34, 1.52], RSE 3.11%; Equation p. 5

    lvc <- fixed(log(54.0))
    label("Apparent volume of distribution V/F, literature value from Murphy 2011 (L)")
    # Table 4 (p. 5) and Section 3.2 (p. 3): V/F = 54.0 L [fixed] (Murphy 2011)

    # ---- Covariate effects on CL/F (power, median-centered) --------
    cov_wt_cl <- 0.425
    label("Power exponent of (WT / 65 kg) on CL/F (unitless)")
    # Table 4 (p. 5): Weight on CL/F = 0.425 [95% CI 0.155, 0.695], RSE 32.5%; Equation p. 5

    cov_age_cl <- -0.242
    label("Power exponent of (AGE / 38 years) on CL/F (unitless)")
    # Table 4 (p. 5): Age on CL/F = -0.242 [95% CI -0.374, -0.110], RSE 27.9%; Equation p. 5

    # ---- Between-subject variability -------------------------------
    # Exponential IIV on CL/F (Table 1 and Section 3.2, p. 4). Table 4
    # reports the NONMEM omega^2 variance 0.141 with approximate CV% =
    # 100 * sqrt(0.141) = 37.5%. Eta shrinkage = 10.5% (Section 3.2).
    etalcl ~ 0.141
    # Table 4 (p. 5): BSV of CL/F = 0.141 [95% CI 0.0959, 0.186], RSE 16.3%, CV 37.5%

    # ---- Residual error --------------------------------------------
    # Additive residual error on lithium carbonate serum concentrations
    # in mg/L (Table 1, Section 3.2, and Table 4). Table 4 reports
    # variance sigma^2 = 19.0 (mg/L)^2 [95% CI 0.635, 37.4], RSE 49.3%,
    # and printed SD = 4.36 mg/L (sqrt(19.0) = 4.3589 mg/L, equivalent
    # to 0.118 mEq/L via 1 mEq/L = 36.945 mg/L Li2CO3). Epsilon
    # shrinkage = 54.9% (Section 3.2).
    addSd <- 4.36
    label("Additive residual error SD for serum lithium carbonate (mg/L)")
    # Table 4 (p. 5): RV (mg/L) = 19.0 [95% CI 0.635, 37.4], RSE 49.3%, SD = 4.36 mg/L
  })

  model({
    # ---- Individual parameters (Equation p. 5; Table 4) ------------
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 65)^cov_wt_cl * (AGE / 38)^cov_age_cl
    vc <- exp(lvc)

    # ---- Micro-constant --------------------------------------------
    kel <- cl / vc

    # ---- ODE system (ADVAN2 TRANS2, Methods 2.3.1) -----------------
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # ---- Observation -----------------------------------------------
    # Doses in mg lithium carbonate and vc in L, so Cc is in mg/L of
    # lithium carbonate (divide by 36.945 to convert to mEq/L or mmol/L
    # of lithium ion).
    Cc <- central / vc

    Cc ~ add(addSd)
  })
}
