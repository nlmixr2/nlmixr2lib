Miljkovic_2022_itraconazole_male <- function() {
  description <- paste(
    "One-compartment oral pharmacokinetic model with first-order absorption and",
    "lag time for itraconazole in healthy adult males given a single 100 mg",
    "capsule under fed conditions (Miljkovic 2022). The authors fitted",
    "individual plasma profiles in Thermo Kinetica 5.0 (66 profiles from 22",
    "male subjects across three bioequivalence periods) and reported geometric",
    "mean and SD summaries of the individual estimates (Table 5). Apparent",
    "clearance (Cl/F = 262.69 L/h), elimination rate constant (ke = 0.22 1/h,",
    "yielding Vc/F = Cl/ke = 1194.05 L), absorption rate constant (ka = 0.87",
    "1/h), and lag time (tlag = 2.42 h) are fixed at the Table 5 male",
    "geometric means. Because this is a two-stage summary of individual fits,",
    "no between-subject variability or residual-error model was estimated;",
    "additive residual SD is fixed at zero. Companion model for females:",
    "Miljkovic_2022_itraconazole_female.",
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
        "(Table 5: 14.18 L/kg in men) and dose-per-kg corrected exposure",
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
    n_subjects = 22L,
    n_studies = 1L,
    age_range = "23-55 years (combined 38-subject cohort, Discussion; mean +/- SD 38.0 +/- 6.7 years, median 37.00, IQR 33.75-41.00, Table 1)",
    weight_range = "mean +/- SD 78.47 +/- 11.86 kg, median 77.50, IQR 68.75-90.00 kg (combined 38-subject cohort, Methods and Table 1; male geometric mean implied from Table 5 Cmax/Cmaxcorr is 84.27 kg)",
    bmi_range = "19-30 kg/m^2 (combined cohort, Methods; median 25.22, IQR 22.99-27.41 kg/m^2, Table 1)",
    sex_female_pct = 0,
    race_ethnicity = c(Caucasian = 100),
    disease_state = "healthy adult volunteers",
    dose_range = "Single oral 100 mg itraconazole hard capsule (Sporanox or Kanazol, bioequivalent) taken 30 min after a standardized high-fat, high-calorie meal across three crossover periods separated by a 14-day washout",
    regions = "Serbia (Military Medical Academy, Belgrade)",
    notes = paste(
      "Twenty-two healthy Caucasian males contributed 66 plasma concentration-time",
      "profiles (3 periods each; 16 samples per profile from 0 to 72 h: pre-dose",
      "and 1, 2, 3, 3.5, 4, 4.5, 5, 5.5, 6, 7, 9, 12, 24, 36, 72 h; LC-MS assay,",
      "LLOQ 2.00 ng/mL, Supplement 1). All 66 male profiles converged under the",
      "one-compartment model with lag time in Thermo Kinetica 5.0 (Table 5).",
      "Baseline demographics in Table 1 are reported only for the combined cohort",
      "of 38 subjects (22 men, 16 women). Female fits are packaged separately in",
      "Miljkovic_2022_itraconazole_female.",
      sep = " "
    )
  )

  ini({
    # Two-stage individual one-compartment fits in Thermo Kinetica 5.0
    # (Miljkovic 2022 Table 5, Men n = 66 profiles; geometric mean +/- SD).
    lka <- fixed(log(0.87)); label("First-order absorption rate constant ka (1/h)") # Table 5 Men ka = 0.87 +/- 5.55 1/h
    ltlag <- fixed(log(2.42)); label("Absorption lag time tlag (h)") # Table 5 Men tlag = 2.42 +/- 0.97 h
    lcl <- fixed(log(262.69)); label("Apparent oral clearance Cl/F (L/h)") # Table 5 Men Cl/F = 262.69 +/- 229.82 L/h
    lkel <- fixed(log(0.22)); label("Elimination rate constant ke (1/h)") # Table 5 Men ke = 0.22 +/- 0.16 1/h (alpha = 0.22 +/- 0.16 1/h)

    # Two-stage individual fits; no residual-error model was reported.
    addSd <- fixed(0); label("Additive residual SD; not reported (ng/mL)") # Miljkovic 2022 reports no residual-error model
  })

  model({
    ka <- exp(lka)
    tlag <- exp(ltlag)
    cl <- exp(lcl)
    kel <- exp(lkel)

    # Apparent central volume of distribution Vc/F (L) from Cl/F and ke
    # (Materials and Methods: Kel = alpha, Cl = Dose / AUC; gives 1194.05 L,
    # corresponding to 14.17 L/kg at 84.27 kg vs Table 5 Vd/F = 14.18 L/kg).
    vc <- cl / kel

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- tlag

    # Amounts are in mg and vc in L (mg/L = ug/mL); multiply by 1000 for ng/mL.
    Cc <- central / vc * 1000
    Cc ~ add(addSd)
  })
}
