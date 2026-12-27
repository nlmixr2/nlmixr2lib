Miljkovic_2022_itraconazole_female <- function() {
  description <- paste(
    "One-compartment oral pharmacokinetic model with first-order absorption and",
    "lag time for itraconazole in healthy adult females given a single 100 mg",
    "capsule under fed conditions (Miljkovic 2022). The authors fitted",
    "individual plasma profiles in Thermo Kinetica 5.0 (47 converged profiles",
    "of 48 from 16 female subjects across three bioequivalence periods) and",
    "reported geometric mean and SD summaries of the individual estimates",
    "(Table 5). Apparent clearance (Cl/F = 301.55 L/h), elimination rate",
    "constant (ke = 0.18 1/h, yielding Vc/F = Cl/ke = 1675.28 L), absorption",
    "rate constant (ka = 0.67 1/h), and lag time (tlag = 1.35 h) are fixed at",
    "the Table 5 female geometric means. Because this is a two-stage summary",
    "of individual fits, no between-subject variability or residual-error",
    "model was estimated; additive residual SD is fixed at zero. Companion",
    "model for males: Miljkovic_2022_itraconazole_male.",
    sep = " "
  )
  reference <- paste(
    "Miljkovic MN, Rancic N, Kovacevic A, Cikota-Aleksic B, Skadric I,",
    "Jacevic V, Mikov M, Dragojevic-Simic V.",
    "Influence of Gender, Body Mass Index, and Age on the Pharmacokinetics of",
    "Itraconazole in Healthy Subjects: Non-Compartmental Versus Compartmental",
    "Analysis. Front Pharmacol. 2022;13:796336.",
    "doi:10.3389/fphar.2022.796336.",
    sep = " "
  )
  vignette <- "Miljkovic_2022_itraconazole"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened in Table 2 multiple linear regression on NCA AUCinf of",
        "itraconazole (p = 0.331) and hydroxy-itraconazole (p = 0.715);",
        "not significant and not retained in the compartmental model.",
        sep = " "
      ),
      source_name = "Age"
    ),
    BMI = list(
      description = "Body mass index at baseline",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened in Table 2 multiple linear regression on NCA AUCinf of",
        "itraconazole (p = 0.851) and hydroxy-itraconazole (p = 0.138);",
        "not significant and not retained in the compartmental model.",
        sep = " "
      ),
      source_name = "BMI"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Not included as a structural covariate in the Kinetica 5.0",
        "compartmental fits; used only post-hoc to express Vd/F per kg",
        "(Table 5: 24.04 L/kg in women) and dose-per-kg corrected exposure",
        "(Cmaxcalc corr, AUCcorr).",
        sep = " "
      ),
      source_name = "Body weight"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "itraconazole",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "itraconazole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "23-55 years (combined 38-subject cohort, Discussion; mean +/- SD 38.0 +/- 6.7 years, median 37.00, IQR 33.75-41.00, Table 1)",
    weight_range = "mean +/- SD 78.47 +/- 11.86 kg, median 77.50, IQR 68.75-90.00 kg (combined 38-subject cohort, Methods and Table 1; female geometric mean implied from Table 5 Cmax/Cmaxcorr is 69.20 kg)",
    bmi_range = "19-30 kg/m^2 (combined cohort, Methods; median 25.22, IQR 22.99-27.41 kg/m^2, Table 1)",
    sex_female_pct = 100,
    race_ethnicity = c(Caucasian = 100),
    disease_state = "healthy adult volunteers",
    dose_range = "Single oral 100 mg itraconazole hard capsule (Sporanox or Kanazol, bioequivalent) taken 30 min after a standardized high-fat, high-calorie meal across three crossover periods separated by a 14-day washout",
    regions = "Serbia (Military Medical Academy, Belgrade)",
    notes = paste(
      "Sixteen healthy Caucasian females contributed 48 plasma concentration-time",
      "profiles (3 periods each; 16 samples per profile from 0 to 72 h: pre-dose",
      "and 1, 2, 3, 3.5, 4, 4.5, 5, 5.5, 6, 7, 9, 12, 24, 36, 72 h; LC-MS assay,",
      "LLOQ 2.00 ng/mL, Supplement 1). Forty-seven of 48 female profiles",
      "converged under the one-compartment model with lag time in Thermo",
      "Kinetica 5.0 (Table 5). Baseline demographics in Table 1 are reported only",
      "for the combined cohort of 38 subjects (22 men, 16 women). Male fits are",
      "packaged separately in Miljkovic_2022_itraconazole_male.",
      sep = " "
    )
  )

  ini({
    # Two-stage individual one-compartment fits in Thermo Kinetica 5.0
    # (Miljkovic 2022 Table 5, Women n = 47 profiles; geometric mean +/- SD).
    lka <- fixed(log(0.67)); label("First-order absorption rate constant ka (1/h)") # Table 5 Women ka = 0.67 +/- 0.67 1/h
    ltlag <- fixed(log(1.35)); label("Absorption lag time tlag (h)") # Table 5 Women tlag = 1.35 +/- 0.89 h
    lcl <- fixed(log(301.55)); label("Apparent oral clearance Cl/F (L/h)") # Table 5 Women Cl/F = 301.55 +/- 316.42 L/h
    lkel <- fixed(log(0.18)); label("Elimination rate constant ke (1/h)") # Table 5 Women ke = 0.18 +/- 0.19 1/h (alpha = 0.18 +/- 0.19 1/h)

    # Two-stage individual fits; no residual-error model was reported.
    addSd <- fixed(0); label("Additive residual SD; not reported (ng/mL)") # Miljkovic 2022 reports no residual-error model
  })

  model({
    ka <- exp(lka)
    tlag <- exp(ltlag)
    cl <- exp(lcl)
    kel <- exp(lkel)

    # Apparent central volume of distribution Vc/F (L) from Cl/F and ke
    # (Materials and Methods: Kel = alpha, Cl = Dose / AUC; gives 1675.28 L,
    # corresponding to 24.21 L/kg at 69.20 kg vs Table 5 Vd/F = 24.04 L/kg).
    vc <- cl / kel

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- tlag

    # Amounts are in mg and vc in L (mg/L = ug/mL); multiply by 1000 for ng/mL.
    Cc <- central / vc * 1000
    Cc ~ add(addSd)
  })
}
