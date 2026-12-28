Wilson_2015_paroxetine_rol <- function() {
  description <- paste(
    "Sigmoid Emax exposure-response model for the change from day -1",
    "baseline in REM onset latency (DeltaROL, min) as a function of the",
    "average overnight plasma paroxetine concentration (Cav,sleep) in 24",
    "healthy young men given 20 mg paroxetine for three days, the SSRI",
    "comparator arm of Wilson 2015 (Table 2, paroxetine column):",
    "DeltaROL = e0 + Emax * CAV^gamma / (EC50^gamma + CAV^gamma) + eps,",
    "Emax = 297 min, EC50 = 6.2 ng/mL, gamma = 2.3, e0 = -2.8 min. PD-only",
    "model: paroxetine exposure is supplied as the covariate CAV, estimated",
    "as the average of the day-3 and pre-dose day-4 observed concentrations.",
    "Companion files in modellib(): Wilson_2015_paroxetine_trem,",
    "Wilson_2015_paroxetine_s1 and the four vortioxetine files",
    "Wilson_2015_vortioxetine_rol, Wilson_2015_vortioxetine_trem,",
    "Wilson_2015_vortioxetine_waso, Wilson_2015_vortioxetine_s1.",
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
    concentration = "(observation dROL is the change from day -1 baseline in REM onset latency, min; the driving covariate CAV is the average overnight plasma paroxetine concentration Cav,sleep in ng/mL)"
  )

  covariateData <- list(
    CAV = list(
      description = "Average overnight plasma paroxetine concentration during the night-3 EEG measurement (Cav,sleep), supplied as a per-subject exposure covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaROL = e0 + Emax * CAV^gamma / (EC50^gamma + CAV^gamma).",
        "Wilson 2015 estimated paroxetine Cav,sleep as the average of the",
        "day-3 and pre-dose day-4 observed concentrations (Methods,",
        "'Pharmacokinetic/pharmacodynamic modelling'). Observed Cav,sleep:",
        "11.7 ng/mL after paroxetine 20 mg (Results). Set to 0 for placebo.",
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
      "and placebo with >= 3-week washouts; dosed at 09:00 on days 1-3."
    ),
    regions = "United Kingdom (Hammersmith Medicines Research, London)",
    notes = paste(
      "EudraCT study; 19 of 24 subjects completed all four periods.",
      "Polysomnography on days -2, -1 (baseline) and 3 of each period.",
      "Baseline REM onset latency (night -1) was 58 min in the paroxetine",
      "arm (Table 1).",
      sep = " "
    )
  )

  ini({
    # Wilson 2015 Table 2, paroxetine column, model
    # DeltaROL = e0 + Emax * Cav,sleep^gamma / (EC50^gamma + Cav,sleep^gamma) + eps.
    # The Table 2 caption prints the simplified hyperbola without gamma, but
    # the gamma row is populated (2.3, RSE 18) with IIV (1.1%) and Equation 1
    # carries the Hill exponent, so the sigmoid form is the one fitted.
    lemax <- log(297)
    label("Maximum paroxetine effect on REM onset latency (min)")
    # Table 2: Emax (min) = 297 (RSE 5.8; 95% CI 263-331)
    lec50 <- log(6.2)
    label("Paroxetine Cav,sleep giving half-maximal DeltaROL (ng/mL)")
    # Table 2: EC50 (ng/mL) = 6.2 (RSE 15)
    hill <- 2.3
    label("Hill coefficient of the concentration-DeltaROL sigmoid (unitless)")
    # Table 2: gamma = 2.3 (RSE 18); estimated on the natural scale
    e0 <- -2.8
    label("DeltaROL at zero paroxetine, i.e. placebo (min)")
    # Table 2: E0 (min) = -2.8 (RSE 132)

    # Table 2 'Inter-individual variability (%)' column, read as exponential
    # (log-normal) %CV: omega^2 = log((CV/100)^2 + 1).
    etalemax ~ 0.000961
    # Table 2: Emax IIV 3.1%; log(0.031^2 + 1) = 0.000961
    etalec50 ~ 0.109410
    # Table 2: EC50 IIV 34%; log(0.34^2 + 1) = 0.109410
    etahill ~ 0.000121
    # Table 2: gamma IIV 1.1%; log(0.011^2 + 1) = 0.000121

    addSd <- 15
    label("Additive residual SD of DeltaROL (min)")
    # Table 2: epsilon (SD) = 15 (RSE 35). The table unit '(ng/mL)' is a
    # copy-paste error; the residual is added to DeltaROL (min) per Equation 1.
  })

  model({
    # Wilson 2015 Equation 1 / Table 2: sigmoid Emax in the average overnight
    # paroxetine concentration. No ODE states: purely algebraic in CAV.
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)
    hilli <- hill * exp(etahill)
    dROL <- e0 + emax * CAV^hilli / (ec50^hilli + CAV^hilli)
    dROL ~ add(addSd)
  })
}
