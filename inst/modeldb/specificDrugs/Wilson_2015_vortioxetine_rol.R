Wilson_2015_vortioxetine_rol <- function() {
  description <- paste(
    "Sigmoid Emax exposure-response model for the change from day -1",
    "baseline in REM onset latency (DeltaROL, min) as a function of the",
    "average overnight plasma vortioxetine concentration (Cav,sleep) in 24",
    "healthy young men given 20 or 40 mg vortioxetine for three days",
    "(Wilson 2015 Table 2, vortioxetine column):",
    "DeltaROL = e0 + Emax * CAV^gamma / (EC50^gamma + CAV^gamma) + eps,",
    "Emax = 250 min, EC50 = 21 ng/mL, gamma = 2.5, e0 = 2.4 min. PD-only",
    "model: vortioxetine exposure is supplied as the covariate CAV; the",
    "paper fixes the vortioxetine PK to the Areberg 2012 meta-analysis",
    "population model and uses it only to estimate Cav,sleep. Companion",
    "files in modellib(): Wilson_2015_vortioxetine_trem,",
    "Wilson_2015_vortioxetine_waso, Wilson_2015_vortioxetine_s1 and the",
    "three paroxetine-comparator files Wilson_2015_paroxetine_rol,",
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
    concentration = "(observation dROL is the change from day -1 baseline in REM onset latency, min; the driving covariate CAV is the average overnight plasma vortioxetine concentration Cav,sleep in ng/mL)"
  )

  covariateData <- list(
    CAV = list(
      description = "Average overnight plasma vortioxetine concentration during the night-3 EEG measurement (Cav,sleep), supplied as a per-subject exposure covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaROL = e0 + Emax * CAV^gamma / (EC50^gamma + CAV^gamma).",
        "Wilson 2015 estimated Cav,sleep by non-linear mixed-effect analysis",
        "with all parameters fixed to the Areberg 2012 vortioxetine popPK",
        "meta-analysis (Methods, 'Pharmacokinetic/pharmacodynamic",
        "modelling'). Observed Cav,sleep: 13.8 ng/mL after 20 mg and",
        "29.5 ng/mL after 40 mg (Results). Set to 0 for placebo.",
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
      "with >= 3-week washouts; dosed at 09:00 on days 1-3 of each period."
    ),
    regions = "United Kingdom (Hammersmith Medicines Research, London)",
    notes = paste(
      "EudraCT study; 19 of 24 subjects completed all four periods.",
      "Polysomnography on days -2, -1 (baseline) and 3 of each period.",
      "Blood sampling for vortioxetine was sparse (pre-dose, 2, 4, 8, 12 h",
      "on day 1 and time-matched single samples on days 2-4), so the PK was",
      "fixed to the Areberg 2012 population model. Baseline REM onset",
      "latency (night -1) was 61-64 min across arms (Table 1).",
      sep = " "
    )
  )

  ini({
    # Wilson 2015 Table 2, vortioxetine column, model
    # DeltaROL = e0 + Emax * Cav,sleep^gamma / (EC50^gamma + Cav,sleep^gamma) + eps.
    # The Table 2 caption prints the simplified hyperbola without gamma, but
    # the gamma row is populated with an estimate (2.5, RSE 22%) and IIV
    # (74%), and the general model (Equation 1) carries the Hill exponent, so
    # the sigmoid form is the one fitted. See the vignette Errata.
    lemax <- log(250)
    label("Maximum vortioxetine effect on REM onset latency (min)")
    # Table 2: Emax (min) = 250 (RSE 7.4; 95% CI 216-284)
    lec50 <- log(21)
    label("Vortioxetine Cav,sleep giving half-maximal DeltaROL (ng/mL)")
    # Table 2: EC50 (ng/mL) = 21 (RSE 6.1)
    hill <- 2.5
    label("Hill coefficient of the concentration-DeltaROL sigmoid (unitless)")
    # Table 2: gamma = 2.5 (RSE 22); estimated on the natural scale
    e0 <- 2.4
    label("DeltaROL at zero vortioxetine, i.e. placebo (min)")
    # Table 2: E0 (min) = 2.4 (RSE 135)

    # Table 2 'Inter-individual variability (%)' column, read as exponential
    # (log-normal) %CV: omega^2 = log((CV/100)^2 + 1). The paper labels every
    # IIV as a percentage without stating the eta model; log-normal is the
    # NONMEM default and every parameter carrying IIV here is positive.
    etalemax ~ 0.080749
    # Table 2: Emax IIV 29%; log(0.29^2 + 1) = 0.080749
    etahill ~ 0.436850
    # Table 2: gamma IIV 74%; log(0.74^2 + 1) = 0.436850

    addSd <- 15
    label("Additive residual SD of DeltaROL (min)")
    # Table 2: epsilon (SD) = 15 (RSE 35). The table unit '(ng/mL)' is a
    # copy-paste error; the residual is added to DeltaROL (min) per Equation 1.
  })

  model({
    # Wilson 2015 Equation 1 / Table 2: sigmoid Emax in the average overnight
    # vortioxetine concentration. No ODE states: purely algebraic in CAV.
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)
    hilli <- hill * exp(etahill)
    dROL <- e0 + emax * CAV^hilli / (ec50^hilli + CAV^hilli)
    dROL ~ add(addSd)
  })
}
