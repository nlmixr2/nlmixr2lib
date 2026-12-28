Wach_2026_carbidopa_ir <- function() {
  description <- "One-compartment population PK model with first-order absorption for carbidopa after a single oral dose of immediate-release levodopa/carbidopa (Sinemet IR; carbidopa 25 mg/levodopa 100 mg) in fasted healthy Asian adult men (Wach 2026). CL and V are apparent (CL/F, V/F). The levodopa of the same tablet is in Wach_2026_levodopa_ir."
  reference <- "Wach A, Kopra J, Marjanovic I, Knecht M, Jenner P. Population pharmacokinetic analyses comparing immediate-release levodopa/carbidopa, controlled-release levodopa/carbidopa, and IPX203. Findings from a phase 1 study in healthy volunteers. J Neural Transm (Vienna). 2026;133(10):2979-2986. doi:10.1007/s00702-026-03233-w"
  vignette <- "Wach_2026_levodopa_carbidopa"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "carbidopa", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "carbidopa", units = "mg", specimen = "plasma", verified = TRUE)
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
    dose_range = "single oral dose of Sinemet IR (carbidopa 25 mg/levodopa 100 mg), fasted",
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
    # Wach 2026 Supplement Table e1, 'Sinemet IR' rows; carbidopa was
    # described by one compartment for all three formulations.
    lka <- log(0.401); label("First-order absorption rate constant, k01 (1/h)") # Supplement Table e1, Sinemet IR 'k01' = 0.401 (0.368, 0.438) 1/h
    lvc <- log(78.4); label("Apparent volume of distribution Vc/F (L)") # Supplement Table e1, Sinemet IR 'Vc' = 78.4 (69.7, 88.2) L
    lcl <- log(41.3); label("Apparent clearance CL/F (L/h)") # Supplement Table e1, Sinemet IR 'CL' = 41.3 (35.1, 48.8) L/h

    # IIV: Supplement Table e1 'BSV (CV%)' column, which is nlmixr2's
    # back-transformed BSV, CV% = 100 * sqrt(exp(omega^2) - 1); variance
    # omega^2 = log(1 + CV^2). No correlations reported.
    etalka ~ 0.06936 # Supplement Table e1, Sinemet IR k01 BSV 26.8 CV%; log(1 + 0.268^2)
    etalvc ~ 0.1244 # Supplement Table e1, Sinemet IR Vc BSV 36.4 CV%; log(1 + 0.364^2)
    etalcl ~ 0.1829 # Supplement Table e1, Sinemet IR CL BSV 44.8 CV%; log(1 + 0.448^2)

    # Residual error: Supplement Table e1 row 'add Error' = '1.31%'. Encoded
    # as an additive SD in the output unit ng/mL; see the vignette
    # 'Assumptions and deviations' for the alternative reading.
    addSd <- 1.31; label("Additive residual error (ng/mL)") # Supplement Table e1, Sinemet IR 'add Error' = 1.31%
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
