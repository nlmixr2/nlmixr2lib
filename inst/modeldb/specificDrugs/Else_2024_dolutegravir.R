Else_2024_dolutegravir <- function() {
  description <- paste(
    "Two-compartment oral population PK model for dolutegravir in HIV-negative healthy adult",
    "volunteers given 50 mg once daily to steady state and then followed for 14 days after drug",
    "intake cessation (Else 2024, APT-POCT-01, both study arms pooled). First-order absorption with",
    "an absorption lag time. Spot-urine dolutegravir is not a separate kinetic compartment: the",
    "urine concentration is the plasma concentration multiplied by an estimated urine accumulation",
    "ratio (ARU = 0.0862) carrying its own between-subject variability. Combined proportional and",
    "additive residual error in each matrix. No covariates were assessed.",
    sep = " "
  )
  reference <- paste(
    "Else LJ, Dickinson L, Edick S, Zyhowski A, Ho K, Meyn L, Dilly-Penchala S, Thompson B,",
    "Shaw V, Khoo S, Brand RM. Tenofovir, emtricitabine, lamivudine and dolutegravir",
    "concentrations in plasma and urine following drug intake cessation in a randomized",
    "controlled directly observed pharmacokinetic trial to aid point-of-care testing.",
    "J Antimicrob Chemother. 2024;79(7):1597-1605. doi:10.1093/jac/dkae147",
    sep = " "
  )
  vignette <- "Else_2024_tenofovir_dolutegravir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "dolutegravir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dolutegravir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dolutegravir", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 29,
    n_studies = 1,
    age_range = "20-67 years (median 36)",
    weight_range = "49.0-97.5 kg (median 73.0)",
    sex_female_pct = 72.4,
    race_ethnicity = c(White = 86.2, Black = 3.4, Asian = 10.3),
    disease_state = "HIV-1 seronegative healthy volunteers",
    dose_range = paste(
      "Dolutegravir 50 mg orally once daily for 15 days with either emtricitabine/tenofovir",
      "alafenamide (Arm 1) or tenofovir disoproxil fumarate plus lamivudine (Arm 2), then 14 days",
      "of drug intake cessation"
    ),
    regions = "United States (Magee-Women's Hospital CTRC; August 2020 - September 2021)",
    sampling = paste(
      "Plasma and spot urine on Days 1, 2 and 8 and at 0, 1, 4, 24, 48, 72, 96, 168 and 336 h",
      "after the final (Day 15) dose; samples below the LLQ handled with the M3 method"
    ),
    notes = paste(
      "APT-POCT-01 (NCT04302896): 30 randomized 1:1, 29 evaluable (15 Arm 1, 14 Arm 2); Else 2024",
      "Results and Table 1."
    )
  )

  ini({
    # Structural parameters (Else 2024 Supplementary Table S2, DTG column)
    lka <- log(1.88); label("Absorption rate constant (1/h)") # Table S2: ka = 1.88 1/h (90% CI 1.82-8.44)
    ltlag <- log(0.755); label("Absorption lag time (h)") # Table S2: Absorption lag-time = 0.755 h (90% CI 0.755-0.956)
    lcl <- log(0.867); label("Apparent clearance CL/F (L/h)") # Table S2: CL/F = 0.867 L/h (90% CI 0.814-0.972)
    lvc <- log(15.9); label("Apparent central volume Vc/F (L)") # Table S2: Vc/F = 15.9 L (90% CI 14.4-17.9)
    lq <- log(0.0144); label("Apparent intercompartmental clearance Q/F (L/h)") # Table S2: Q/F = 0.0144 L/h (90% CI 0.0114-0.0362)
    lvp <- log(0.381); label("Apparent peripheral volume Vp/F (L)") # Table S2: Vp/F = 0.381 L (90% CI 0.381-0.830)

    # Urine:plasma concentration ratio (the paper's urine accumulation ratio ARU)
    lratio_urine_central <- log(0.0862); label("Urine:plasma concentration ratio ARU (unitless)") # Table S2: ARU = 0.0862 (90% CI 0.0815-0.994); Results text 'ARU 0.086'

    # IIV: Table S2 reports %CV; converted to log-scale variance with
    # omega^2 = log(CV^2 + 1). The CL/F-Vc/F 'covariance' row (90.9%) is read
    # as the correlation coefficient: cov = 0.909 * sqrt(omega2_CL * omega2_Vc).
    etalcl + etalvc ~ c(
      0.21598,
      0.20277, 0.23038
    ) # Table S2: IIV CL/F 49.1%, IIV Vc/F 50.9%, Covariance IIV CL/F-Vc/F 90.9%
    etalka ~ 0.86243 # Table S2: IIV ka 117%
    etalratio_urine_central ~ 0.20268 # Table S2: IIV ARU 47.4%

    # Residual error: combined proportional + additive in each matrix (Table S2)
    propSd <- 0.210; label("Proportional residual SD, plasma (fraction)") # Table S2: Proportional Plasma 21.0%
    addSd <- 0.004; label("Additive residual SD, plasma (mg/L)") # Table S2: Additive Plasma 0.004 mg/L
    propSd_Curine <- 0.587; label("Proportional residual SD, urine (fraction)") # Table S2: Proportional Urine 58.7%
    addSd_Curine <- 0.006; label("Additive residual SD, urine (mg/L)") # Table S2: Additive Urine 0.006 mg/L
  })

  model({
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ratio_urine_central <- exp(lratio_urine_central + etalratio_urine_central)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    alag(depot) <- tlag
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma dolutegravir (mg/L); spot-urine dolutegravir is the plasma
    # concentration scaled by the urine accumulation ratio (Else 2024 Results
    # 'Predicted concentrations': urine modelled as a proportion of plasma).
    Cc <- central / vc
    Curine <- ratio_urine_central * Cc

    Cc ~ add(addSd) + prop(propSd)
    Curine ~ add(addSd_Curine) + prop(propSd_Curine)
  })
}
