Wach_2026_levodopa_ir <- function() {
  description <- "Two-compartment population PK model with first-order absorption for levodopa after a single oral dose of immediate-release levodopa/carbidopa (Sinemet IR; carbidopa 25 mg/levodopa 100 mg) in fasted healthy Asian adult men (Wach 2026). CL, V and Q are apparent (CL/F, V/F, Q/F). Its disposition estimates were the initial values and bounds of the IPX203 fit (Wach_2026_levodopa_ipx203). The carbidopa of the same tablet is in Wach_2026_carbidopa_ir."
  reference <- "Wach A, Kopra J, Marjanovic I, Knecht M, Jenner P. Population pharmacokinetic analyses comparing immediate-release levodopa/carbidopa, controlled-release levodopa/carbidopa, and IPX203. Findings from a phase 1 study in healthy volunteers. J Neural Transm (Vienna). 2026;133(10):2979-2986. doi:10.1007/s00702-026-03233-w"
  vignette <- "Wach_2026_levodopa_carbidopa"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "levodopa", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "levodopa", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "levodopa", units = "mg", specimen = "plasma", verified = TRUE)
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
    # Wach 2026 Supplement Table e2, 'Sinemet IR' rows. The Supplement
    # describes this as the best-fit Sinemet IR model: two compartments,
    # no lag time.
    lka <- log(3.94); label("First-order absorption rate constant, k01 (1/h)") # Supplement Table e2, Sinemet IR 'k01' = 3.94 (2.42, 6.40) 1/h
    lvc <- log(34.2); label("Apparent central volume of distribution Vc/F (L)") # Supplement Table e2, Sinemet IR 'Vc' = 34.2 (27.5, 42.6) L
    lcl <- log(33.1); label("Apparent clearance CL/F (L/h)") # Supplement Table e2, Sinemet IR 'CL' = 33.1 (30.1, 36.4) L/h
    lq <- log(16.0); label("Apparent intercompartmental clearance Q/F (L/h)") # Supplement Table e2, Sinemet IR 'Q' = 16.0 (10.2, 25.1) L/h
    lvp <- log(19.7); label("Apparent peripheral volume of distribution Vp/F (L)") # Supplement Table e2, Sinemet IR 'Vp' = 19.7 (15.7, 24.6) L

    # IIV: Supplement Table e2 'BSV (CV%)' column, which is nlmixr2's
    # back-transformed BSV, CV% = 100 * sqrt(exp(omega^2) - 1); variance
    # omega^2 = log(1 + CV^2). No correlations reported.
    etalka ~ 1.601 # Supplement Table e2, Sinemet IR k01 BSV 199 CV%; log(1 + 1.99^2)
    etalvc ~ 0.5123 # Supplement Table e2, Sinemet IR Vc BSV 81.8 CV%; log(1 + 0.818^2)
    etalcl ~ 0.06062 # Supplement Table e2, Sinemet IR CL BSV 25.0 CV%; log(1 + 0.25^2)
    etalq ~ 0.3334 # Supplement Table e2, Sinemet IR Q BSV 62.9 CV%; log(1 + 0.629^2)
    etalvp ~ 0.01015 # Supplement Table e2, Sinemet IR Vp BSV 10.1 CV%; log(1 + 0.101^2)

    # Residual error: Supplement Table e2 row 'add Error' = '11.9%'. Encoded
    # as an additive SD in the output unit ng/mL; see the vignette
    # 'Assumptions and deviations' for the alternative reading.
    addSd <- 11.9; label("Additive residual error (ng/mL)") # Supplement Table e2, Sinemet IR 'add Error' = 11.9%
  })

  model({
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: mg/L x 1000 = ng/mL (Wach 2026 Figure 2 axis).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
