Wach_2026_levodopa_ipx203 <- function() {
  description <- "Two-compartment population PK model for levodopa after a single oral dose of IPX203 (extended-release levodopa/carbidopa capsule; carbidopa 70 mg/levodopa 280 mg) in fasted healthy Asian adult men (Wach 2026). The capsule's levodopa is split 25% immediate release (IR) and 75% extended release (ER): the IR fraction enters the gut absorption depot directly, and the ER fraction is held in a release reservoir that, after a lag time, releases first-order into the same gut depot, from which levodopa is absorbed first-order into the central compartment. Disposition parameters were bounded to the Sinemet IR fit (Wach_2026_levodopa_ir). CL, V and Q are apparent (CL/F, V/F, Q/F). The carbidopa of the same capsule is in Wach_2026_carbidopa_ipx203."
  reference <- "Wach A, Kopra J, Marjanovic I, Knecht M, Jenner P. Population pharmacokinetic analyses comparing immediate-release levodopa/carbidopa, controlled-release levodopa/carbidopa, and IPX203. Findings from a phase 1 study in healthy volunteers. J Neural Transm (Vienna). 2026;133(10):2979-2986. doi:10.1007/s00702-026-03233-w"
  vignette <- "Wach_2026_levodopa_carbidopa"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "depot2")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "levodopa", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "levodopa", units = "mg", specimen = "administration site", verified = TRUE),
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
    dose_range = "single oral dose of IPX203 (carbidopa 70 mg/levodopa 280 mg), fasted",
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
    # Wach 2026 Supplement Table e2, 'IPX203' rows. Rows marked '*' (k01 IR,
    # Vc, CL, Q, Vp) had their initial values and bounds set to the
    # Sinemet IR estimates; the table reports separate IPX203 estimates for
    # them, used here.
    lka <- log(4.03); label("First-order absorption rate constant from the gut depot, k01 IR (1/h)") # Supplement Table e2, IPX203 '*k01 IR' = 4.03 (2.42, 6.40) 1/h
    lvc <- log(34.6); label("Apparent central volume of distribution Vc/F (L)") # Supplement Table e2, IPX203 '*Vc' = 34.6 (27.5, 42.6) L
    lcl <- log(33.5); label("Apparent clearance CL/F (L/h)") # Supplement Table e2, IPX203 '*CL' = 33.5 (30.1, 36.4) L/h
    lq <- log(16.4); label("Apparent intercompartmental clearance Q/F (L/h)") # Supplement Table e2, IPX203 '*Q' = 16.4 (10.2, 25.1) L/h
    lvp <- log(19.7); label("Apparent peripheral volume of distribution Vp/F (L)") # Supplement Table e2, IPX203 '*Vp' = 19.7 (15.7, 24.6) L
    lkrel <- log(0.386); label("First-order release rate constant of levodopa from the ER reservoir into the gut depot, k01 ER (1/h)") # Supplement Table e2, IPX203 'k01 ER' = 0.386 1/h (no CI printed)
    ltlag <- log(0.611); label("Lag time before release from the ER reservoir starts (h)") # Supplement Table e2, IPX203 'lag time ER' = 0.611 h (no CI printed)
    logitfrel <- fixed(qlogis(0.25)); label("Fraction of the levodopa dose in the IR component (fraction)") # Wach 2026 Figure 1, IPX203 capsule 'LD IR 25%' / 'ER 75%'; a formulation attribute, not estimated

    # IIV: Supplement Table e2 'BSV (CV%)' column, which is nlmixr2's
    # back-transformed BSV, CV% = 100 * sqrt(exp(omega^2) - 1); variance
    # omega^2 = log(1 + CV^2). No correlations reported.
    etalka ~ 0.9702 # Supplement Table e2, IPX203 k01 IR BSV 128 CV%; log(1 + 1.28^2)
    etalvc ~ 0.5675 # Supplement Table e2, IPX203 Vc BSV 87.4 CV%; log(1 + 0.874^2)
    etalcl ~ 0.2626 # Supplement Table e2, IPX203 CL BSV 54.8 CV%; log(1 + 0.548^2)
    etalq ~ 1.234 # Supplement Table e2, IPX203 Q BSV 156 CV%; log(1 + 1.56^2)
    etalvp ~ 0.7231 # Supplement Table e2, IPX203 Vp BSV 103 CV%; log(1 + 1.03^2)
    etalkrel ~ 0.5586 # Supplement Table e2, IPX203 k01 ER BSV 86.5 CV%; log(1 + 0.865^2)
    etaltlag ~ 0.4918 # Supplement Table e2, IPX203 lag time ER BSV 79.7 CV%; log(1 + 0.797^2)

    # Residual error: Supplement Table e2 row 'add Error' = '13.2%'. Encoded
    # as an additive SD in the output unit ng/mL; see the vignette
    # 'Assumptions and deviations' for the alternative reading.
    addSd <- 13.2; label("Additive residual error (ng/mL)") # Supplement Table e2, IPX203 'add Error' = 13.2%
  })

  model({
    frel <- expit(logitfrel)
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    krel <- exp(lkrel + etalkrel)
    tlag <- exp(ltlag + etaltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Each IPX203 dose is entered as two records carrying the full levodopa
    # amount, one into depot and one into depot2; f() splits it 25% IR /
    # 75% ER. The ER reservoir (depot2) releases into the same gut depot
    # that the IR component enters (Wach 2026 Figure 1: 'LD ER' -> kER LD,
    # tlag -> 'LDgut' -> k01 LD -> central).
    d/dt(depot) <- krel * depot2 - ka * depot
    d/dt(depot2) <- -krel * depot2
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- frel
    f(depot2) <- 1 - frel
    alag(depot2) <- tlag

    # Dose in mg, volume in L: mg/L x 1000 = ng/mL (Wach 2026 Figure 2 axis).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
