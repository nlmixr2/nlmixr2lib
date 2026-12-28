Christie_2025_thiafentanil_2cmt <- function() {
  description <- "Goat (Capra hircus). Two-compartment population PK model for thiafentanil administered as single intravenous and intramuscular doses in goats (Christie 2025), with first-order intramuscular absorption, logistic-normal bioavailability, between-subject variability on all structural parameters, and proportional residual error. Per-kilogram parameterisation (clearances mL/min/kg, volumes mL/kg, dose ng/kg, concentration ng/mL). This is the preferred model (favoured by WAIC over the one-compartment fit in Christie_2025_thiafentanil_1cmt)."
  reference <- paste(
    "Christie JT, Laubscher L, Raath JP, Woodward AP, Whittem T. (2025).",
    "Pharmacokinetics and Bioavailability of Single-Dose Intramuscular and",
    "Intravenous Administration of Thiafentanil in Goats (Capra hircus).",
    "J Vet Pharmacol Ther 48(4):289-298. doi:10.1111/jvp.13507"
  )
  vignette <- "Christie_2025_thiafentanil"
  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")
  dosing <- c("depot", "central")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte is stated by the source (thiafentanil assayed in
  # plasma); the mapping of each ODE state to a matrix is a mechanical
  # inference, hence verified = FALSE. Amounts are per-kilogram (ng/kg) so that
  # central / vc gives the plasma concentration in ng/mL.
  compartmentData <- list(
    depot = list(analyte = "thiafentanil", units = "ng", specimen = "administration site", verified = FALSE),
    central = list(analyte = "thiafentanil", units = "ng", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "thiafentanil", units = "ng", specimen = "tissue", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    species = "goat (Capra hircus)",
    n_subjects = 10L,
    n_studies = 1L,
    n_observations = 198L,
    n_censored = 51L,
    age_range = "adult",
    weight_range = "18.3-27.0 kg",
    weight_median = "22.0 kg (IV event), 22.8 kg (IM event)",
    sex_female_pct = 20.0,
    disease_state = "Healthy adult goats used to characterise thiafentanil pharmacokinetics for wildlife chemical immobilisation.",
    dose_range = "Single 90 ug/kg dose given both intravenously (bolus) and intramuscularly (left vastus lateralis) in a crossover design, 14-day washout.",
    regions = "South Africa",
    notes = paste(
      "Crossover design: 10 subject-occasions received thiafentanil IM (8 males from",
      "the full-scale study plus 2 females from the pilot) and 8 subject-occasions",
      "received it IV (8 males). Pilot IV samples were excluded for catheter",
      "contamination. Parameters are posterior medians from a Bayesian (Stan) fit;",
      "between-subject variation is the posterior-median standard deviation on the",
      "linear-predictor scale (Table 1, two-compartment column). Observations below",
      "the LOQ of 7.00 ng/mL were left-censored in the original fit. The model is",
      "parameterised per kilogram of body weight, so simulate a 1-unit reference",
      "subject with the dose expressed in ng/kg (90 ug/kg = 90000 ng/kg)."
    )
  )

  ini({
    # Structural PK -- Christie 2025 Table 1, two-compartment model, population
    # median (50%) column. Clearances in mL/min/kg, volumes in mL/kg, ka in
    # 1/min; all per kilogram of body weight. Time in minutes.
    lcl <- log(29.0)
    label("Plasma clearance Cl_P (mL/min/kg)") # Table 1, 2-cmt: Cl_P median = 29.0
    lq <- log(44.6)
    label("Intercompartmental clearance Cl_Q (mL/min/kg)") # Table 1, 2-cmt: Cl_Q median = 44.6
    lvc <- log(89.9)
    label("Central volume of distribution V_C (mL/kg)") # Table 1, 2-cmt: V_C median = 89.9
    lvp <- log(588)
    label("Peripheral volume of distribution V_P (mL/kg)") # Table 1, 2-cmt: V_P median = 588
    lka <- log(0.058)
    label("First-order absorption rate constant ka (1/min)") # Table 1, 2-cmt: ka median = 0.058

    # Bioavailability for the intramuscular depot. Christie 2025 modelled F with
    # a logistic-normal population distribution, so F = expit(logitfdepot) and
    # the between-subject variation below is on the logit (linear-predictor)
    # scale. logit(0.677) = 0.7400.
    logitfdepot <- log(0.677 / (1 - 0.677))
    label("Logit of intramuscular bioavailability F (fraction)") # Table 1, 2-cmt: F median = 0.677

    # Between-subject variability -- Christie 2025 Table 1 reports the
    # between-subject standard deviation on the linear-predictor scale (log scale
    # for lognormal parameters, logit scale for F), posterior median. Variance =
    # SD^2. All random effects are independent (diagonal) in the Stan model.
    etalcl ~ 0.139^2 # Table 1, 2-cmt: BSV SD Cl_P = 0.139
    etalq ~ 0.166^2 # Table 1, 2-cmt: BSV SD Cl_Q = 0.166
    etalvc ~ 0.777^2 # Table 1, 2-cmt: BSV SD V_C = 0.777
    etalvp ~ 0.170^2 # Table 1, 2-cmt: BSV SD V_P = 0.170
    etalka ~ 0.158^2 # Table 1, 2-cmt: BSV SD ka = 0.158
    etalogitfdepot ~ 0.638^2 # Table 1, 2-cmt: BSV SD F (logit scale) = 0.638

    # Residual error -- normally distributed with proportional standard
    # deviation b.
    propSd <- 0.258
    label("Proportional residual error b (fraction)") # Table 1, 2-cmt: b median = 0.258
  })

  model({
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)
    fdepot <- expit(logitfdepot + etalogitfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment disposition with first-order absorption from the
    # intramuscular depot. Intravenous doses are given into `central`
    # (bioavailability 1 by default); intramuscular doses are given into `depot`
    # and carry the logistic-normal bioavailability fdepot.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # Plasma thiafentanil concentration: per-kilogram amount (ng/kg) in central
    # divided by the per-kilogram central volume (mL/kg) gives ng/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
