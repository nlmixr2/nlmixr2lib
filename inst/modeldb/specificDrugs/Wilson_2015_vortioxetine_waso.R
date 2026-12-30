Wilson_2015_vortioxetine_waso <- function() {
  description <- paste(
    "Linear exposure-response model for the change from day -1 baseline in",
    "wake after sleep onset (DeltaWASO, min) as a function of the average",
    "overnight plasma vortioxetine concentration (Cav,sleep) in 24 healthy",
    "young men given 20 or 40 mg vortioxetine for three days (Wilson 2015",
    "Table 4): DeltaWASO = e0 + slope * CAV + eps, slope = 0.48 min per",
    "ng/mL, e0 = 1.6 min. An Emax model did not converge for WASO; only the",
    "weak linear vortioxetine relationship was significant (paroxetine",
    "showed none, so there is no paroxetine WASO file). PD-only model:",
    "vortioxetine exposure is supplied as the covariate CAV. Companion files",
    "in modellib(): Wilson_2015_vortioxetine_rol,",
    "Wilson_2015_vortioxetine_trem, Wilson_2015_vortioxetine_s1 and the",
    "paroxetine files Wilson_2015_paroxetine_rol,",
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
    concentration = "(observation dWASO is the change from day -1 baseline in wake after sleep onset, min; the driving covariate CAV is the average overnight plasma vortioxetine concentration Cav,sleep in ng/mL)"
  )

  covariateData <- list(
    CAV = list(
      description = "Average overnight plasma vortioxetine concentration during the night-3 EEG measurement (Cav,sleep), supplied as a per-subject exposure covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaWASO = e0 + slope * CAV. Wilson 2015 estimated",
        "Cav,sleep with all PK parameters fixed to the Areberg 2012",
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
      "Baseline wake after sleep onset (night -1) was 22-27 min in the",
      "vortioxetine arms (Table 1).",
      sep = " "
    )
  )

  ini({
    # Wilson 2015 Table 4, vortioxetine, linear model
    # DeltaWASO = e0 + k * Cav,sleep + eps (Equation 2). The slope k and the
    # intercept e0 are positive, so both are carried on the log scale with
    # exponential IIV.
    lslope <- log(0.48)
    label("Linear vortioxetine effect on wake after sleep onset (min/(ng/mL))")
    # Table 4: k (min/ng/mL) = 0.48 (RSE 30)
    le0 <- log(1.6)
    label("DeltaWASO at zero vortioxetine, i.e. placebo (min)")
    # Table 4: E0 (min) = 1.6 (RSE 233)

    # Table 4 'Inter-individual variability (%)' column, exponential %CV:
    # omega^2 = log((CV/100)^2 + 1).
    etalslope ~ 0.070372
    # Table 4: k IIV 27%; log(0.27^2 + 1) = 0.070372
    etale0 ~ 1.726868
    # Table 4: E0 IIV 215%; log(2.15^2 + 1) = 1.726868

    addSd <- 18
    label("Additive residual SD of DeltaWASO (min)")
    # Table 4: epsilon (SD) = 18 (RSE 35). The table unit '(ng/mL)' is a
    # copy-paste error; the residual is added to DeltaWASO (min).
  })

  model({
    # Wilson 2015 Table 4 / Equation 2: linear in the average overnight
    # vortioxetine concentration. No ODE states: purely algebraic in CAV.
    slope <- exp(lslope + etalslope)
    e0 <- exp(le0 + etale0)
    dWASO <- e0 + slope * CAV
    dWASO ~ add(addSd)
  })
}
