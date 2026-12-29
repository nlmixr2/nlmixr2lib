Wilson_2015_paroxetine_s1 <- function() {
  description <- paste(
    "Linear exposure-response model for stage-1 sleep time (S1, min,",
    "uncorrected day-3 value) as a function of the average overnight plasma",
    "paroxetine concentration (Cav,sleep) in 24 healthy young men given 20 mg",
    "paroxetine for three days, the SSRI comparator arm of Wilson 2015",
    "(Table 5, paroxetine column): S1 = e0 + slope * CAV + eps, slope = 1.2",
    "min per ng/mL, e0 = 41 min. The relationship was significant only for",
    "the uncorrected (not baseline-corrected) S1 values, so e0 is the",
    "drug-free S1 level rather than a change from baseline. PD-only model:",
    "paroxetine exposure is supplied as the covariate CAV. Companion files in",
    "modellib(): Wilson_2015_paroxetine_rol, Wilson_2015_paroxetine_trem and",
    "the four vortioxetine files Wilson_2015_vortioxetine_rol,",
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
    concentration = "(observation S1 is the uncorrected day-3 stage-1 sleep time, min; the driving covariate CAV is the average overnight plasma paroxetine concentration Cav,sleep in ng/mL)"
  )

  covariateData <- list(
    CAV = list(
      description = "Average overnight plasma paroxetine concentration during the night-3 EEG measurement (Cav,sleep), supplied as a per-subject exposure covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives S1 = e0 + slope * CAV. Wilson 2015 estimated paroxetine",
        "Cav,sleep as the average of the day-3 and pre-dose day-4 observed",
        "concentrations. Observed Cav,sleep: 11.7 ng/mL after paroxetine",
        "20 mg. Set to 0 for placebo (the drug-free S1 level e0).",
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
      "Baseline stage-1 sleep (night -1) was 44 min in the paroxetine arm",
      "(Table 1); the uncorrected day-3 values were modelled.",
      sep = " "
    )
  )

  ini({
    # Wilson 2015 Table 5, paroxetine, linear model on the UNCORRECTED day-3
    # stage-1 sleep: S1 = e0 + k * Cav,sleep + eps (Equation 2). Both the
    # slope k and the drug-free intercept e0 are positive, so both are
    # carried on the log scale with exponential IIV.
    lslope <- log(1.2)
    label("Linear paroxetine effect on stage-1 sleep (min/(ng/mL))")
    # Table 5: k (min/ng/mL) = 1.2 (RSE 33)
    le0 <- log(41)
    label("Stage-1 sleep at zero paroxetine, i.e. placebo (min)")
    # Table 5: E0 (min) = 41 (RSE 9.0)

    # Table 5 'Inter-individual variability (%)' column, exponential %CV:
    # omega^2 = log((CV/100)^2 + 1).
    etalslope ~ 0.121893
    # Table 5: k IIV 36%; log(0.36^2 + 1) = 0.121893
    etale0 ~ 0.086178
    # Table 5: E0 IIV 30%; log(0.30^2 + 1) = 0.086178

    addSd <- 10
    label("Additive residual SD of stage-1 sleep (min)")
    # Table 5: epsilon SD = 10 (RSE 40). The table unit '(ng/ml)' is a
    # copy-paste error; the residual is added to S1 (min).
  })

  model({
    # Wilson 2015 Table 5 / Equation 2: linear in the average overnight
    # paroxetine concentration. No ODE states: purely algebraic in CAV.
    slope <- exp(lslope + etalslope)
    e0 <- exp(le0 + etale0)
    S1 <- e0 + slope * CAV
    S1 ~ add(addSd)
  })
}
