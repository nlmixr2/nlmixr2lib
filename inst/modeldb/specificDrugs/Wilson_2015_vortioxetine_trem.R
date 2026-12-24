Wilson_2015_vortioxetine_trem <- function() {
  description <- paste(
    "Emax exposure-response model for the change from day -1 baseline in",
    "total time spent in REM sleep (DeltaTREM, min) as a function of the",
    "average overnight plasma vortioxetine concentration (Cav,sleep) in 24",
    "healthy young men given 20 or 40 mg vortioxetine for three days",
    "(Wilson 2015 Table 3, vortioxetine column):",
    "DeltaTREM = e0 + Emax * CAV / (EC50 + CAV) + eps, Emax = -149 min",
    "(REM suppression), EC50 = 36 ng/mL, e0 = -9.0 min, no Hill exponent.",
    "PD-only model: vortioxetine exposure is supplied as the covariate CAV",
    "(the Areberg 2012 popPK-derived Cav,sleep). Companion files in",
    "modellib(): Wilson_2015_vortioxetine_rol,",
    "Wilson_2015_vortioxetine_waso, Wilson_2015_vortioxetine_s1 and the",
    "paroxetine-comparator files Wilson_2015_paroxetine_rol,",
    "Wilson_2015_paroxetine_trem, Wilson_2015_paroxetine_s1.",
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
    dosing = "(none; PD-only model fed by an external vortioxetine Cav,sleep covariate)",
    concentration = "(observation dTREM is the change from day -1 baseline in total REM sleep time, min; the driving covariate CAV is the average overnight plasma vortioxetine concentration Cav,sleep in ng/mL)"
  )

  covariateData <- list(
    CAV = list(
      description = "Average overnight plasma vortioxetine concentration during the night-3 EEG measurement (Cav,sleep), supplied as a per-subject exposure covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaTREM = e0 + Emax * CAV / (EC50 + CAV). Wilson 2015",
        "estimated Cav,sleep with all PK parameters fixed to the Areberg 2012",
        "vortioxetine popPK meta-analysis. Observed Cav,sleep: 13.8 ng/mL",
        "after 20 mg and 29.5 ng/mL after 40 mg. Set to 0 for placebo.",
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
      "Vortioxetine 20 mg or 40 mg once daily for three consecutive days,",
      "randomised four-period crossover versus paroxetine 20 mg and placebo",
      "with >= 3-week washouts."
    ),
    regions = "United Kingdom (Hammersmith Medicines Research, London)",
    notes = paste(
      "EudraCT study; 19 of 24 subjects completed all four periods.",
      "Baseline total REM sleep (night -1) was 113-115 min in the",
      "vortioxetine arms (Table 1).",
      sep = " "
    )
  )

  ini({
    # Wilson 2015 Table 3, vortioxetine column, model
    # DeltaTREM = e0 + Emax * Cav,sleep / (EC50 + Cav,sleep) + eps (no gamma).
    # Emax is a REM-suppression effect and is negative, so it is carried on
    # the bare (natural) scale rather than log-transformed.
    emax <- -149
    label("Maximum vortioxetine effect on total REM sleep (min)")
    # Table 3: Emax (min) = -149 (RSE 38; 95% CI -298 to -38)
    lec50 <- log(36)
    label("Vortioxetine Cav,sleep giving half-maximal DeltaTREM (ng/mL)")
    # Table 3: EC50 (ng/mL) = 36 (RSE 65)
    e0 <- -9.0
    label("DeltaTREM at zero vortioxetine, i.e. placebo (min)")
    # Table 3: E0 (min) = -9.0 (RSE 51)

    # Table 3 'Inter-individual variability (%)' column, exponential %CV:
    # omega^2 = log((CV/100)^2 + 1). Only EC50 carries IIV.
    etalec50 ~ 0.207341
    # Table 3: EC50 IIV 48%; log(0.48^2 + 1) = 0.207341

    addSd <- 19
    label("Additive residual SD of DeltaTREM (min)")
    # Table 3: epsilon (SD) = 19 (RSE 25). The table unit '(ng/mL)' is a
    # copy-paste error; the residual is added to DeltaTREM (min).
  })

  model({
    # Wilson 2015 Table 3: hyperbolic Emax (no Hill) in the average overnight
    # vortioxetine concentration. No ODE states: purely algebraic in CAV.
    ec50 <- exp(lec50 + etalec50)
    dTREM <- e0 + emax * CAV / (ec50 + CAV)
    dTREM ~ add(addSd)
  })
}
