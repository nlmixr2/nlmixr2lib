Wilson_2015_paroxetine_trem <- function() {
  description <- paste(
    "Emax exposure-response model for the change from day -1 baseline in",
    "total time spent in REM sleep (DeltaTREM, min) as a function of the",
    "average overnight plasma paroxetine concentration (Cav,sleep) in 24",
    "healthy young men given 20 mg paroxetine for three days, the SSRI",
    "comparator arm of Wilson 2015 (Table 3, paroxetine column):",
    "DeltaTREM = e0 + Emax * CAV / (EC50 + CAV) + eps, Emax = -119 min",
    "(REM suppression), EC50 = 7.1 ng/mL, e0 = -8.9 min, no Hill exponent.",
    "PD-only model: paroxetine exposure is supplied as the covariate CAV",
    "(the day-3/day-4 average Cav,sleep). Companion files in modellib():",
    "Wilson_2015_paroxetine_rol, Wilson_2015_paroxetine_s1 and the four",
    "vortioxetine files Wilson_2015_vortioxetine_rol,",
    "Wilson_2015_vortioxetine_trem, Wilson_2015_vortioxetine_waso,",
    "Wilson_2015_vortioxetine_s1.",
    sep = " "
  )

  reference <- paste(
    "Wilson S, Hojer AM, Buchberg J, Areberg J, Nutt DJ. (2015).",
    "Differentiated effects of the multimodal antidepressant vortioxetine",
    "on sleep architecture: Part 1, a pharmacokinetic/pharmacodynamic",
    "comparison with paroxetine in healthy men.",
    "J Psychopharmacol 29(10):1085-1091.",
    "doi:10.1177/0269881115599387. PMID 26253622. PMC4579403.",
    sep = " "
  )

  vignette <- "Wilson_2015_sleep_architecture"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external paroxetine Cav,sleep covariate)",
    concentration = "(observation dTREM is the change from day -1 baseline in total REM sleep time, min; the driving covariate CAV is the average overnight plasma paroxetine concentration Cav,sleep in ng/mL)"
  )

  covariateData <- list(
    CAV = list(
      description = "Average overnight plasma paroxetine concentration during the night-3 EEG measurement (Cav,sleep), supplied as a per-subject exposure covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaTREM = e0 + Emax * CAV / (EC50 + CAV). Wilson 2015",
        "estimated paroxetine Cav,sleep as the average of the day-3 and",
        "pre-dose day-4 observed concentrations. Observed Cav,sleep:",
        "11.7 ng/mL after paroxetine 20 mg. Set to 0 for placebo.",
        sep = " "
      ),
      source_name = "Cav,sleep"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "20-34 years",
    weight_range = "BMI 20-29 kg/m^2",
    sex_female_pct = 0,
    race_ethnicity = "not reported",
    disease_state = "Healthy drug-free young men with a regular sleep pattern.",
    dose_range = paste(
      "Paroxetine 20 mg once daily for three consecutive days, randomised",
      "four-period crossover versus vortioxetine 20 mg, vortioxetine 40 mg",
      "and placebo with >= 3-week washouts."
    ),
    regions = "United Kingdom (Hammersmith Medicines Research, London)",
    notes = paste(
      "EudraCT study; 19 of 24 subjects completed all four periods.",
      "Baseline total REM sleep (night -1) was 118 min in the paroxetine",
      "arm (Table 1).",
      sep = " "
    )
  )

  ini({
    # Wilson 2015 Table 3, paroxetine column, model
    # DeltaTREM = e0 + Emax * Cav,sleep / (EC50 + Cav,sleep) + eps (no gamma).
    # Emax is a REM-suppression effect and is negative, so it is carried on
    # the bare (natural) scale rather than log-transformed.
    emax <- -119
    label("Maximum paroxetine effect on total REM sleep (min)")
    # Table 3: Emax (min) = -119 (RSE 22; 95% CI -170 to -68)
    lec50 <- log(7.1)
    label("Paroxetine Cav,sleep giving half-maximal DeltaTREM (ng/mL)")
    # Table 3: EC50 (ng/mL) = 7.1 (RSE 57)
    e0 <- -8.9
    label("DeltaTREM at zero paroxetine, i.e. placebo (min)")
    # Table 3: E0 (min) = -8.9 (RSE 51)

    # Table 3 'Inter-individual variability (%)' column, exponential %CV:
    # omega^2 = log((CV/100)^2 + 1). Only EC50 carries IIV.
    etalec50 ~ 0.109410
    # Table 3: EC50 IIV 34%; log(0.34^2 + 1) = 0.109410

    addSd <- 20
    label("Additive residual SD of DeltaTREM (min)")
    # Table 3: epsilon (SD) = 20 (RSE 37). The table unit '(ng/mL)' is a
    # copy-paste error; the residual is added to DeltaTREM (min).
  })

  model({
    # Wilson 2015 Table 3: hyperbolic Emax (no Hill) in the average overnight
    # paroxetine concentration. No ODE states: purely algebraic in CAV.
    ec50 <- exp(lec50 + etalec50)
    dTREM <- e0 + emax * CAV / (ec50 + CAV)
    dTREM ~ add(addSd)
  })
}
