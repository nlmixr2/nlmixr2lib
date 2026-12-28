Xiao_2021_olanzapine <- function() {
  description <- paste(
    "One-compartment population PK model for oral olanzapine in elderly",
    "(>= 65 years) Chinese non-smoking psychiatric inpatients on routine",
    "therapeutic drug monitoring (Xiao 2021; 140 patients, 474 serum",
    "concentrations, mostly steady-state troughs). First-order absorption with",
    "ka fixed from an earlier meta-analysis, log-normal between-subject",
    "variability on CL/F and V/F, and combined additive and proportional",
    "residual error. No covariate was retained in the final model."
  )
  reference <- paste(
    "Xiao T, Wang Z, Li G, Huang S, Zhu X, Liu S, Li X, Hu J, Shang D, Wen Y",
    "(2021). What to Do About Missed Doses? A Retrospective Study of",
    "Olanzapine in the Elderly. Drug Des Devel Ther 15:3411-3423.",
    "doi:10.2147/DDDT.S316110.",
    sep = " "
  )
  vignette <- "Xiao_2021_olanzapine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "olanzapine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "olanzapine", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened by forward inclusion / backward elimination (Methods",
        "'Covariate Testing', linear centered form, Equation 2) but not",
        "retained (Results: 'No covariates had a significant effect').",
        "Cohort 73.04 +/- 7.26 years, range 65-96 (Table 1)."
      ),
      source_name = "age"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened but not retained (Methods 'Covariate Testing'; Discussion).",
        "Recorded for 107 of 140 patients: 60.60 +/- 11.28 kg, range 35-90",
        "(Table 1)."
      ),
      source_name = "body weight"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened with the paper's coding COV = 1 for male (Equation 1) but",
        "not retained; the Discussion judges the sex difference on V/F not",
        "clinically meaningful. 80 male / 60 female (Table 1)."
      ),
      source_name = "gender"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 140L,
    n_studies = 1L,
    n_observations = 474L,
    age_range = "65-96 years",
    age_mean = "73.04 years (SD 7.26)",
    weight_range = "35-90 kg (recorded for 107 patients)",
    weight_mean = "60.60 kg (SD 11.28)",
    sex_female_pct = 42.9,
    race_ethnicity = "Chinese (non-Chinese patients excluded)",
    disease_state = "Elderly psychiatric inpatients (schizophrenia and other psychoses) on oral olanzapine",
    dose_range = "Oral olanzapine 1.25-20 mg/day (mean 7.94 mg/day), mostly once or twice daily",
    regions = "China (Affiliated Brain Hospital of Guangzhou Medical University)",
    smoking = "Non-smokers only (two smoking patients and their five samples excluded)",
    notes = paste(
      "Xiao 2021 Methods and Table 1. Retrospective TDM data, January 2019 to",
      "May 2020; serum samples drawn 10-22.5 h after the last dose, before the",
      "morning meal; 434 of 474 concentrations (91.56%) were steady-state",
      "troughs. HPLC-MS/MS assay, LLOQ 2 ng/mL. Mean serum concentration",
      "26.46 +/- 19.10 ng/mL."
    )
  )

  ini({
    # Structural parameters: Xiao 2021 Table 2 'Final Model' column.
    lka <- fixed(log(0.868)); label("First-order absorption rate constant ka (1/h)") # Table 2 'Ka (h-1)' = 0.868 fixed; Results: fixed from the Yin 2016 meta-analysis (ref 22)
    lcl <- log(18); label("Apparent oral clearance CL/F (L/h)") # Table 2 'CL/F (L/h)' = 18 (RSE 4%; bootstrap median 17.95)
    lvc <- log(785); label("Apparent volume of distribution V/F (L)") # Table 2 'V/F (L)' = 785 (RSE 15%; bootstrap median 787.42)

    # Between-subject variability. Table 2 prints the estimates as %CV with the
    # bootstrap medians on the omega^2 scale; those medians (0.20, 0.91) match
    # omega^2 = (CV/100)^2 (0.207, 0.955) and not log(1 + CV^2) (0.190, 0.670).
    etalcl ~ 0.207025 # Table 2 'CL INTER VAR, %' = 45.5 -> 0.455^2; bootstrap median 0.20 (95% CI 0.14-0.29)
    etalvc ~ 0.954529 # Table 2 'V INTER VAR, %' = 97.7 -> 0.977^2; bootstrap median 0.91 (95% CI 0.27-1.65)

    # Residual error. Table 2 prints the raw NONMEM $SIGMA variances (the
    # proportional 0.0521 is labelled '%' but matches its bootstrap median
    # 0.05, as the additive 1.2 matches 1.22); the SDs are their square roots.
    propSd <- sqrt(0.0521); label("Proportional residual error (fraction)") # Table 2 'Proportional error' = 0.0521 (RSE 11%) -> SD 0.228
    addSd <- sqrt(1.2); label("Additive residual error (ng/mL)") # Table 2 'Additive error' = 1.2 (RSE 57%) -> SD 1.10
  })

  model({
    # ADVAN2 TRANS2 (Methods 'Model Development'): one compartment with
    # first-order absorption and elimination, exponential IIV on CL/F and V/F.
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and volume in L give mg/L; x 1000 converts to ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
