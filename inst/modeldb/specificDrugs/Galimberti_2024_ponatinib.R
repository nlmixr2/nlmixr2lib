Galimberti_2024_ponatinib <- function() {
  description <- paste(
    "Two-compartment population PK model for oral ponatinib in adults with",
    "chronic myeloid leukemia treated in routine practice (Galimberti 2024),",
    "re-estimated in Monolix from 38 sparse therapeutic-drug-monitoring",
    "concentrations in 32 patients on 15, 30 or 45 mg once daily. Absorption",
    "is a Savic transit-compartment input (mean transit time Mtt) into a depot",
    "that drains into the central compartment at a rate ka equal to the",
    "transit rate constant ktr, so the non-integer number of transit",
    "compartments is n = Mtt * ka - 1 (3.43 at the typical values). Linear",
    "elimination; CL, Vc, Q and Vp are apparent (/F) quantities. Log-normal",
    "interindividual variability on ka, Mtt, CL/F and Vc/F; proportional",
    "residual error. No covariates.",
    sep = " "
  )
  reference <- paste(
    "Galimberti S, Abruzzese E, Luci G, Barate C, Luciano L, Iurlo A, Caocci G,",
    "Morganti R, Stefanelli F, Di Paolo A, Pea F. A New Algorithm Integrating",
    "Molecular Response, Toxicity, and Plasma Level Measures for Ponatinib Dose",
    "Choice in Patients Affected by Chronic Myeloid Leukemia. Pharmaceutics.",
    "2024;16(3):383. doi:10.3390/pharmaceutics16030383.",
    "Structural model adapted from Hanley MJ et al. J Clin Pharmacol.",
    "2022;62(4):555-567. doi:10.1002/jcph.1990.",
    sep = " "
  )
  vignette <- "Galimberti_2024_ponatinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "ponatinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ponatinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ponatinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 32L,
    n_studies = 1L,
    n_observations = 38L,
    age_range = "22-71 years (Table 1: median 56.5)",
    sex_female_pct = 50,
    disease_state = paste(
      "Chronic myeloid leukemia treated with ponatinib after failure (18/32)",
      "or intolerance (14/32) of earlier tyrosine kinase inhibitors; 17",
      "second line, 11 third line, 3 fourth line, 1 sixth line. Sokal risk",
      "at diagnosis low 11, intermediate 14, high 7. T315I mutation in 2",
      "patients."
    ),
    dose_range = paste(
      "Oral ponatinib once daily at 45 mg (9 occasions), 30 mg (17) or",
      "15 mg (12), at steady state during routine follow-up"
    ),
    regions = "Italy (five haematology centres: Pisa, Rome, Milan, Cagliari, Naples)",
    notes = paste(
      "Sparse therapeutic-drug-monitoring samples drawn at routine follow-up",
      "visits (often after the morning dose) with the time since the last",
      "dose recorded; some patients were sampled more than once, giving 38",
      "measurements in 32 patients. Plasma ponatinib by HPLC-HRMS, linear",
      "5-250 ng/mL, LLOQ 5 ng/mL. The model was fitted in Monolix 2021R2",
      "starting from the Hanley 2022 structure and estimates (Supplementary",
      "Table S1, 'Initial values' column); the lag-time absorption route and",
      "the covariates of Hanley 2022 were not carried into this fit.",
      "Weight was not reported."
    )
  )

  ini({
    # All values are FINAL estimates from Galimberti 2024 Supplementary
    # Table S1, 'Final values' column (Monolix 2021R2, 32 patients, 38
    # samples). The 'Initial values' column of the same table holds the
    # Hanley 2022 estimates the fit started from and is not used here.

    # Absorption. Supplement text: 'the absorption of PON was considered only
    # by transit compartments ... based on the value of ka (equal to ktr)'
    # and Mtt = (n + 1) / ktr. Table S1 lists ka1 (= ktr) and Mtt as the two
    # estimated absorption parameters; n is derived in model().
    lka <- log(0.979); label("Absorption rate constant ka, equal to the transit rate constant ktr (1/h)") # Table S1 'ka1 (= ktr, h-1)' final 0.979 (RSE 108.44%)
    lmtt <- log(4.525); label("Mean transit time Mtt (h)") # Table S1 'Mtt (h)' final 4.525 (RSE 24.13%)

    # Disposition (apparent, /F).
    lcl <- log(29.24); label("Apparent clearance CL/F (L/h)") # Table S1 'CL/F (L/h)' final 29.24 (RSE 16.11%)
    lvc <- log(746.59); label("Apparent central volume Vc/F (L)") # Table S1 'Vcentr/F (L)' final 746.59 (RSE 26.81%)
    lq <- log(15.83); label("Apparent intercompartmental clearance Q/F (L/h)") # Table S1 'Q/F (L/h)' final 15.83 (RSE 10.54%)
    lvp <- log(435.25); label("Apparent peripheral volume Vp/F (L)") # Table S1 'Vper/F (L)' final 435.25 (RSE 8.37%)

    # Interindividual variability. Table S1 prints each final IIV as a
    # percentage. Monolix reports omega, the SD of the log-scale random
    # effect, and the same column prints the proportional residual b as a
    # percentage too, so each entry is read as 100 * omega and encoded as
    # omega^2. The vignette tabulates the alternative log-normal-CV reading
    # (omega^2 = log(1 + CV^2)) and its effect.
    etalka ~ 0.31103 # Table S1 IIV 'ka' final 55.77% (RSE 15.28%) -> 0.5577^2
    etalmtt ~ 0.088328 # Table S1 IIV 'Mtt' final 29.72% (RSE 34.94%) -> 0.2972^2
    etalcl ~ 0.26440 # Table S1 IIV 'CL/F' final 51.42% (RSE 24.37%) -> 0.5142^2
    etalvc ~ 0.44249 # Table S1 IIV 'Vcentr/F' final 66.52% (RSE 15.12%) -> 0.6652^2

    # Residual error. One row, 'Residual variability (%)', no additive term:
    # the Monolix proportional model y = f + b * f * e with b = 0.3797.
    propSd <- 0.3797; label("Proportional residual error (fraction)") # Table S1 'Residual variability (%)' final 37.97 (RSE 34.50%)
  })
  model({
    ka <- exp(lka + etalka)
    mtt <- exp(lmtt + etalmtt)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Savic transit input with ktr = ka. The number of transit compartments
    # follows from Mtt = (n + 1) / ktr (supplement text), so n = Mtt * ka - 1;
    # it is non-integer and varies by subject through the ka and Mtt etas.
    ktr <- ka
    ntr <- mtt * ktr - 1

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # The dose record targets depot and f(depot) <- 0 suppresses the bolus,
    # so the whole dose enters through the gamma-density input (the expansion
    # of rxode2's transit(ntr, mtt, 1)). The input is driven by the most
    # recent dose only (podo/tad); the vignette quantifies the fraction of a
    # dose still in transit at the next 24 h dose.
    d/dt(depot) <- exp(log(podo(depot)) + log(ktr) + ntr * log(ktr * tad(depot)) -
      ktr * tad(depot) - lgamma(ntr + 1)) - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- 0

    # Dose in mg and volume in L give mg/L; x1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
