Christie_2025_thiafentanil_1cmt <- function() {
  description <- "Goat (Capra hircus). One-compartment population PK model for thiafentanil administered as single intravenous and intramuscular doses in goats (Christie 2025), with first-order intramuscular absorption, logistic-normal bioavailability, between-subject variability on all structural parameters, and proportional residual error. Per-kilogram parameterisation (clearance mL/min/kg, volume mL/kg, dose ng/kg, concentration ng/mL). Presented for completeness; the two-compartment model in Christie_2025_thiafentanil_2cmt was preferred by WAIC."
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
    central = list(analyte = "thiafentanil", units = "ng", specimen = "plasma", verified = FALSE)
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
      "linear-predictor scale (Table 1, one-compartment column). Observations below",
      "the LOQ of 7.00 ng/mL were left-censored in the original fit. The model is",
      "parameterised per kilogram of body weight, so simulate a 1-unit reference",
      "subject with the dose expressed in ng/kg (90 ug/kg = 90000 ng/kg)."
    )
  )

  ini({
    # Structural PK -- Christie 2025 Table 1, one-compartment model, population
    # median (50%) column. Clearance in mL/min/kg, volume in mL/kg, ka in 1/min;
    # all per kilogram of body weight. Time in minutes.
    lcl <- log(39.3)
    label("Plasma clearance Cl_P (mL/min/kg)") # Table 1, 1-cmt: Cl_P median = 39.3
    lvc <- log(1458)
    label("Volume of distribution V (mL/kg)") # Table 1, 1-cmt: V median = 1458
    lka <- log(0.484)
    label("First-order absorption rate constant ka (1/min)") # Table 1, 1-cmt: ka median = 0.484

    # Bioavailability for the intramuscular depot. Christie 2025 modelled F with
    # a logistic-normal population distribution, so F = expit(logitfdepot) and
    # the between-subject variation below is on the logit (linear-predictor)
    # scale. logit(0.936) = 2.6826.
    logitfdepot <- log(0.936 / (1 - 0.936))
    label("Logit of intramuscular bioavailability F (fraction)") # Table 1, 1-cmt: F median = 0.936

    # Between-subject variability -- Christie 2025 Table 1 reports the
    # between-subject standard deviation on the linear-predictor scale (log scale
    # for lognormal parameters, logit scale for F), posterior median. Variance =
    # SD^2. All random effects are independent (diagonal) in the Stan model.
    etalcl ~ 0.239^2 # Table 1, 1-cmt: BSV SD Cl_P = 0.239
    etalvc ~ 0.298^2 # Table 1, 1-cmt: BSV SD V = 0.298
    etalka ~ 0.977^2 # Table 1, 1-cmt: BSV SD ka = 0.977
    etalogitfdepot ~ 1.64^2 # Table 1, 1-cmt: BSV SD F (logit scale) = 1.64

    # Residual error -- normally distributed with proportional standard
    # deviation b.
    propSd <- 0.284
    label("Proportional residual error b (fraction)") # Table 1, 1-cmt: b median = 0.284
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    fdepot <- expit(logitfdepot + etalogitfdepot)

    kel <- cl / vc

    # One-compartment disposition with first-order absorption from the
    # intramuscular depot. Intravenous doses are given into `central`
    # (bioavailability 1 by default); intramuscular doses are given into `depot`
    # and carry the logistic-normal bioavailability fdepot.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot

    # Plasma thiafentanil concentration: per-kilogram amount (ng/kg) in central
    # divided by the per-kilogram volume (mL/kg) gives ng/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
