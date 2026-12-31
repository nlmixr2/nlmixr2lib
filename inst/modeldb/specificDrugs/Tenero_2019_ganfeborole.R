Tenero_2019_ganfeborole <- function() {
  description <- paste0(
    "Two-compartment population PK model for oral ganfeborole (GSK3036656), ",
    "a Mycobacterium tuberculosis leucyl-tRNA synthetase inhibitor, in ",
    "healthy adults from the first-time-in-human study (single doses of 5-25 ",
    "mg fasted and 5 mg fed; 5 and 15 mg once daily for 14 days). First-order ",
    "absorption after a lag time, linear elimination, log-normal IIV on CL/F, ",
    "Vc/F, Q/F and Vp/F, and proportional residual error. No covariates were ",
    "tested."
  )
  reference <- paste(
    "Tenero D, Derimanov G, Carlton A, Tonkyn J, Davies M, Cozens S,",
    "Gresham S, Gaudion A, Puri A, Muliaditan M, Rullas-Trincado J,",
    "Mendoza-Losana A, Skingsley A, Barros-Aguirre D (2019). First-time-in-human",
    "study and prediction of early bactericidal activity for GSK3036656, a",
    "potent leucyl-tRNA synthetase inhibitor for tuberculosis treatment.",
    "Antimicrob Agents Chemother 63(8):e00240-19. doi:10.1128/AAC.00240-19",
    sep = " "
  )
  vignette <- "Tenero_2019_ganfeborole"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    depot = list(analyte = "ganfeborole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ganfeborole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ganfeborole", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "18-55 years (eligibility)",
    weight_range = ">= 60 kg (eligibility); BMI 19-29.9 kg/m^2",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "healthy adult volunteers (women of childbearing potential excluded)",
    dose_range = paste0(
      "Part A: single oral doses of 5, 15 and 25 mg fasted and 5 mg with a ",
      "high-fat meal (crossover, n = 6 active per period); Part B: 5 mg ",
      "(n = 7) or 15 mg (n = 8) once daily for 14 days"
    ),
    regions = "United Kingdom (Northern Ireland)",
    n_observations = paste0(
      "rich plasma sampling pre-dose to 72 h (extended to 144 h) after single ",
      "doses and after the day 1 and day 14 repeat doses; LLQ 10 ng/mL"
    ),
    notes = paste0(
      "Randomized, double-blind, placebo-controlled FTIH study NCT03075410. ",
      "The PK model is the 'preliminary population PK model' developed at ",
      "study completion from all available concentration-time data (Tenero ",
      "2019 Table 10). The number of subjects contributing to the model is ",
      "not stated: Part A randomized 11 subjects (9 + 2 replacements) in a ",
      "crossover with 6 active per period, and Part B dosed 15 subjects with ",
      "active drug. Demographics are not tabulated in the paper. Fitted in ",
      "NONMEM 7.3; bootstrap (1,000 runs) with PsN 3.7.6."
    )
  )

  ini({
    # Structural PK -- Tenero 2019 Table 10, 'Final model value', Estimate (%SE).
    lka <- log(0.925)
    label("First-order absorption rate constant Ka (1/h)") # Table 10: Ka 0.925 1/h (23% SE); bootstrap median 0.95
    ltlag <- log(0.235)
    label("Absorption lag time (h)") # Table 10: 'Absorption lag time (h)' 0.235 (3% SE); bootstrap median 0.24
    lcl <- log(3.69)
    label("Apparent clearance CL/F (L/h)") # Table 10: CL/F 3.69 L/h (3% SE); bootstrap median 3.7
    lvc <- log(14.9)
    label("Apparent central volume V2/F (L)") # Table 10: V2/F 14.9 L (30% SE); bootstrap median 15.9
    lq <- log(63)
    label("Apparent intercompartmental clearance Q/F (L/h)") # Table 10: Q/F 63 L/h (15% SE); bootstrap median 63.1
    lvp <- log(150)
    label("Apparent peripheral volume V3/F (L)") # Table 10: V3/F 150 L (6% SE); bootstrap median 149

    # IIV -- Table 10 'Random effects' rows 'IIV CL/F', 'IIV V2/F', 'IIV Q/F',
    # 'IIV V3/F' are read as %CV of a log-normal distribution and converted with
    # omega^2 = log(1 + CV^2). No IIV on Ka or lag time in the final model.
    etalcl ~ 0.025591 # Table 10: IIV CL/F 16.1 (%CV); log(1 + 0.161^2)
    etalvc ~ 0.80294 # Table 10: IIV V2/F 111 (%CV); log(1 + 1.11^2)
    etalq ~ 0.071882 # Table 10: IIV Q/F 27.3 (%CV); log(1 + 0.273^2)
    etalvp ~ 0.052867 # Table 10: IIV V3/F 23.3 (%CV); log(1 + 0.233^2)

    # Residual error -- Table 10 'Residual variability (%) (Prop)' 12.9.
    propSd <- 0.129
    label("Proportional residual error (fraction)") # Table 10: 12.9% (16% SE); bootstrap median 12.6
  })

  model({
    ka <- exp(lka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL (paper units).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
