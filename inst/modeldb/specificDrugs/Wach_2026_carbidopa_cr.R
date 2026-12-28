Wach_2026_carbidopa_cr <- function() {
  description <- "One-compartment population PK model with lagged first-order absorption for carbidopa after a single oral dose of controlled-release levodopa/carbidopa (Sinemet CR; carbidopa 25 mg/levodopa 100 mg) in fasted healthy Asian adult men (Wach 2026). CL and V are apparent (CL/F, V/F); V carries no IIV. The levodopa of the same tablet is in Wach_2026_levodopa_cr."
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
    # Wach 2026 Supplement Table e1, 'Sinemet CR' rows; carbidopa was
    # described by one compartment for all three formulations.
    lka <- log(0.236); label("First-order absorption rate constant, k01 (1/h)") # Supplement Table e1, Sinemet CR 'k01' = 0.236 (0.116, 0.479) 1/h
    ltlag <- log(0.493); label("Absorption lag time (h)") # Supplement Table e1, Sinemet CR 'lag time' = 0.493 (0.356, 0.684) h
    lvc <- log(84.5); label("Apparent volume of distribution Vc/F (L)") # Supplement Table e1, Sinemet CR 'Vc' = 84.5 L, no CI printed; BSV column 'bound (IR)'
    lcl <- log(58.2); label("Apparent clearance CL/F (L/h)") # Supplement Table e1, Sinemet CR 'CL' = 58.2 (46.6, 72.7) L/h

    # IIV: Supplement Table e1 'BSV (CV%)' column, which is nlmixr2's
    # back-transformed BSV, CV% = 100 * sqrt(exp(omega^2) - 1); variance
    # omega^2 = log(1 + CV^2). No correlations reported. Vc has no BSV
    # value (the column reads 'bound (IR)'), so it carries no eta.
    etalka ~ 0.9992 # Supplement Table e1, Sinemet CR k01 BSV 131 CV%; log(1 + 1.31^2)
    etaltlag ~ 1.225 # Supplement Table e1, Sinemet CR lag time BSV 155 CV%; log(1 + 1.55^2)
    etalcl ~ 0.4704 # Supplement Table e1, Sinemet CR CL BSV 77.5 CV%; log(1 + 0.775^2)

    # Residual error: Supplement Table e1 row 'add Error' = '1.03%'. Encoded
    # as an additive SD in the output unit ng/mL; see the vignette
    # 'Assumptions and deviations' for the alternative reading.
    addSd <- 1.03; label("Additive residual error (ng/mL)") # Supplement Table e1, Sinemet CR 'add Error' = 1.03%
  })

  model({
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)
    vc <- exp(lvc)
    cl <- exp(lcl + etalcl)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag

    # Dose in mg, volume in L: mg/L x 1000 = ng/mL (Wach 2026 Figure 2 axis).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
