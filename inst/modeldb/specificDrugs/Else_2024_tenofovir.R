Else_2024_tenofovir <- function() {
  description <- paste(
    "Two-compartment oral population PK model for tenofovir after once-daily tenofovir disoproxil",
    "fumarate (TDF) in HIV-negative healthy adult volunteers dosed to steady state and then followed",
    "for 14 days after drug intake cessation (Else 2024, APT-POCT-01). First-order absorption with",
    "a fixed absorption rate constant of 3 1/h and no lag time. Spot-urine tenofovir is not a",
    "separate kinetic compartment: the urine concentration is the plasma concentration multiplied",
    "by an estimated urine accumulation ratio (ARU = 244) carrying its own between-subject",
    "variability. Doses are entered as tenofovir: a 300 mg TDF tablet contains 136 mg tenofovir,",
    "which the authors used as the model input dose. No covariates were assessed.",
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
    depot = list(analyte = "tenofovir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tenofovir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tenofovir", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 14,
    n_studies = 1,
    age_range = "20-67 years (Arm 2 median 38 years)",
    weight_range = "49.0-97.5 kg (Arm 2 median 68.0 kg)",
    sex_female_pct = 57.1,
    race_ethnicity = c(White = 92.9, Asian = 7.1),
    disease_state = "HIV-1 seronegative healthy volunteers",
    dose_range = paste(
      "Tenofovir disoproxil fumarate 300 mg (136 mg tenofovir) with lamivudine 300 mg and",
      "dolutegravir 50 mg orally once daily for 15 days, then 14 days of drug intake cessation"
    ),
    regions = "United States (Magee-Women's Hospital CTRC, Pittsburgh; August 2020 - September 2021)",
    sampling = paste(
      "Plasma and spot urine on Days 1, 2 and 8 and at 0, 1, 4, 24, 48, 72, 96, 168 and 336 h",
      "after the final (Day 15) dose; samples below the LLQ handled with the M3 method"
    ),
    notes = paste(
      "Arm 2 (TDF/3TC/DTG) of APT-POCT-01 (NCT04302896): 15 randomized, 14 evaluable (Else 2024",
      "Results and Table 1). The tenofovir model was fitted to Arm 2 only; a tenofovir model for the",
      "tenofovir alafenamide arm was attempted but not pursued (Else 2024 Discussion)."
    )
  )

  ini({
    # Structural parameters (Else 2024 Supplementary Table S2, TFV column)
    lka <- fixed(log(3)); label("Absorption rate constant (1/h)") # Table S2: ka = 3 fixed
    lcl <- log(40.7); label("Apparent clearance CL/F (L/h)") # Table S2: CL/F = 40.7 L/h (90% CI 35.0-47.2)
    lvc <- log(839); label("Apparent central volume Vc/F (L)") # Table S2: Vc/F = 839 L (90% CI 675-1062)
    lq <- log(2.67); label("Apparent intercompartmental clearance Q/F (L/h)") # Table S2: Q/F = 2.67 L/h (90% CI 1.33-4.12)
    lvp <- log(197); label("Apparent peripheral volume Vp/F (L)") # Table S2: Vp/F = 197 L (90% CI 122-283)

    # Urine:plasma concentration ratio (the paper's urine accumulation ratio ARU)
    lratio_urine_central <- log(244); label("Urine:plasma concentration ratio ARU (unitless)") # Table S2: ARU = 244 (90% CI 192-313); Results text 'ARU 244 (192-313)'

    # IIV: Table S2 reports %CV; converted to log-scale variance with
    # omega^2 = log(CV^2 + 1). The CL/F-Vc/F 'covariance' row (91.7%) is read
    # as the correlation coefficient: cov = 0.917 * sqrt(omega2_CL * omega2_Vc).
    etalcl + etalvc ~ c(
      0.07968,
      0.09740, 0.14159
    ) # Table S2: IIV CL/F 28.8%, IIV Vc/F 39.0%, Covariance IIV CL/F-Vc/F 91.7%
    etalvp ~ 0.06300 # Table S2: IIV Vp/F 25.5%
    etalratio_urine_central ~ 0.25005 # Table S2: IIV ARU 53.3%

    # Residual error: proportional in each matrix (Table S2)
    propSd <- 0.375; label("Proportional residual SD, plasma (fraction)") # Table S2: Proportional Plasma 37.5%
    propSd_Curine <- 0.584; label("Proportional residual SD, urine (fraction)") # Table S2: Proportional Urine 58.4%
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    ratio_urine_central <- exp(lratio_urine_central + etalratio_urine_central)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma tenofovir (mg/L, dose in mg tenofovir); spot-urine tenofovir is the
    # plasma concentration scaled by the urine accumulation ratio (Else 2024
    # Results 'Predicted concentrations': urine modelled as a proportion of plasma).
    Cc <- central / vc
    Curine <- ratio_urine_central * Cc

    Cc ~ prop(propSd)
    Curine ~ prop(propSd_Curine)
  })
}
