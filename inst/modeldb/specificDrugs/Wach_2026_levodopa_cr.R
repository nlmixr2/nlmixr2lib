Wach_2026_levodopa_cr <- function() {
  description <- "One-compartment population PK model with first-order absorption for levodopa after a single oral dose of controlled-release levodopa/carbidopa (Sinemet CR; carbidopa 25 mg/levodopa 100 mg) in fasted healthy Asian adult men (Wach 2026). CL and V are apparent (CL/F, V/F). The carbidopa of the same tablet is in Wach_2026_carbidopa_cr."
  reference <- "Wach A, Kopra J, Marjanovic I, Knecht M, Jenner P. Population pharmacokinetic analyses comparing immediate-release levodopa/carbidopa, controlled-release levodopa/carbidopa, and IPX203. Findings from a phase 1 study in healthy volunteers. J Neural Transm (Vienna). 2026;133(10):2979-2986. doi:10.1007/s00702-026-03233-w"
  vignette <- "Wach_2026_levodopa_carbidopa"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "levodopa", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "levodopa", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    age_range = "20-42 years (mean 33.6, SD 6.6)",
    weight_range = "50.4-96.1 kg (mean 61.6, SD 10.9)",
    bmi_range = "18.7-29.7 kg/m2 (mean 22.6, SD 3.4)",
    sex_female_pct = 0,
    race_ethnicity = c(Asian = 100),
    disease_state = "healthy adult male volunteers",
    dose_range = "single oral dose of Sinemet CR (carbidopa 25 mg/levodopa 100 mg), fasted",
    notes = paste(
      "Study IPX203-B16-05: randomised, single-centre, open-label, single-dose, three-treatment,",
      "three-period crossover in healthy Asian men (Wach 2026 Methods 'Study design and participants';",
      "Supplement 'Study overview and modelling approach'). Each participant received IPX203",
      "(CD 70 mg/LD 280 mg), Sinemet IR (CD 25 mg/LD 100 mg) and Sinemet CR (CD 25 mg/LD 100 mg)",
      "with 240 mL water after an overnight fast of at least 10 h, separated by six-day washouts.",
      "Fitted in nlmixr2; no allometric scaling and no covariates."
    )
  )

  ini({
    # Wach 2026 Supplement Table e2, 'Sinemet CR' rows; the Supplement
    # states levodopa from Sinemet CR was best described by one compartment.
    lka <- log(0.488); label("First-order absorption rate constant, k01 (1/h)") # Supplement Table e2, Sinemet CR 'k01' = 0.488 (0.416, 0.572) 1/h
    lvc <- log(45.3); label("Apparent volume of distribution Vc/F (L)") # Supplement Table e2, Sinemet CR 'Vc' = 45.3 (32.3, 63.5) L
    lcl <- log(39.6); label("Apparent clearance CL/F (L/h)") # Supplement Table e2, Sinemet CR 'CL' = 39.6 (35.6, 44.2) L/h

    # IIV: Supplement Table e2 'BSV (CV%)' column, which is nlmixr2's
    # back-transformed BSV, CV% = 100 * sqrt(exp(omega^2) - 1); variance
    # omega^2 = log(1 + CV^2). No correlations reported.
    etalka ~ 0.005000 # Supplement Table e2, Sinemet CR k01 BSV 7.08 CV%; log(1 + 0.0708^2)
    etalvc ~ 0.2559 # Supplement Table e2, Sinemet CR Vc BSV 54.0 CV%; log(1 + 0.54^2)
    etalcl ~ 0.05199 # Supplement Table e2, Sinemet CR CL BSV 23.1 CV%; log(1 + 0.231^2)

    # Residual error: Supplement Table e2 row 'add Error' = '9.87%'. Encoded
    # as an additive SD in the output unit ng/mL; see the vignette
    # 'Assumptions and deviations' for the alternative reading.
    addSd <- 9.87; label("Additive residual error (ng/mL)") # Supplement Table e2, Sinemet CR 'add Error' = 9.87%
  })

  model({
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L: mg/L x 1000 = ng/mL (Wach 2026 Figure 2 axis).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
