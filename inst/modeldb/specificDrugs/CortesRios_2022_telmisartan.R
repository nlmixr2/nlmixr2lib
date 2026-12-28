CortesRios_2022_telmisartan <- function() {
  description <- paste0(
    "Telmisartan (80 mg once daily) circadian PK-PD model of 24-hour ",
    "systolic and diastolic blood pressure (sbp and dbp, mmHg), from the multi-drug ",
    "chronopharmacology study of Cortes-Rios 2022. ",
    "Non-prodrug circadian PK-PD model (four ODE states: depot amount Xa, drug concentration central, and the two blood-pressure turnover states sbp and dbp). The orally administered drug is absorbed (Ka) and eliminated (Ke), and the plasma concentration drives the effect (Cortes-Rios 2022 Eqs 4-7). Circadian 24-hour variation was retained in both Ka and Ke for the selected model. ",
    "Blood pressure is an indirect-response (turnover) pair sharing one circadian ",
    "production rate kin(t) = M + A12*cos(2*pi/12*t + O12) + A24*cos(2*pi/24*t + O24) ",
    "(Eq 3) and differing only in their first-order loss constants kout_sbp and kout_dbp; ",
    "the drug inhibits kin by the fraction Imax*C^n/(IC50^n + C^n) with ",
    "a sigmoid Hill Emax. ",
    "The circadian absorption/elimination rate constants are Kx(t) = Kx + Ax*cos(2*pi/24*t + Ox) ",
    "(Eq 13), evaluated at the wall-clock hour t after awakening; the oral dose is given at the ",
    "chosen clock time, so dosing time is an event-table choice rather than a model parameter. ",
    "The concentration state carries F/Vd lumped (no separate volume); IC50 is a fixed ",
    "literature value (telmisartan) used as a plain number in the model's internal ",
    "concentration units, and the whole model is a deterministic typical-value fit with no ",
    "between-subject variability and no residual-error model (Imax, Hill and the PK rate ",
    "constants were estimated by global optimization; F, Vd and IC50 were fixed from the ",
    "literature). The default circadian baseline is the study's before-treatment fit for this ",
    "drug (S1 Text Table A, AM group); swap in the dipper or non-dipper ",
    "baseline (S1 Text Table F) to reproduce the dosing-time optimisation of Tables 3-4. ",
    ""
  )
  reference <- "Cortes-Rios J, Hermida RC, Rodriguez-Fernandez M. (2022). Dosing time optimization of antihypertensive medications by including the circadian rhythm in pharmacokinetic-pharmacodynamic models. PLoS Computational Biology 18(11):e1010711. doi:10.1371/journal.pcbi.1010711."
  vignette <- "CortesRios_2022_antihypertensive"
  units <- list(
    time = "h",
    dosing = "ug (oral dose into depot; Telmisartan 80 mg = 80000 ug)",
    concentration = "mmHg (sbp and dbp blood-pressure outputs)"
  )
  compartmentData <- list(
    depot = list(analyte = "telmisartan", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "telmisartan", units = "ug/L", specimen = "plasma", verified = TRUE),
    sbp = list(analyte = "systolic blood pressure", units = "mmHg", specimen = "not applicable", verified = TRUE),
    dbp = list(analyte = "diastolic blood pressure", units = "mmHg", specimen = "not applicable", verified = TRUE)
  )
  paper_specific_parameters <- c(
    "mesor",
    "amp12",
    "acro12",
    "amp24",
    "acro24",
    "kout_sbp",
    "kout_dbp",
    "ka",
    "amp_ka",
    "acro_ka",
    "fvd",
    "ic50",
    "imax",
    "hill",
    "kelim",
    "amp_kelim",
    "acro_kelim"
  )
  population <- list(
    species = "human",
    disease_state = "healthy subjects or grade I-II essential hypertension (adults > 18 years)",
    dose_range = "Telmisartan 80 mg once daily (fixed dose; two dosing times compared)",
    notes = paste0(
      "One of ten first-line antihypertensive drugs modelled in Cortes-Rios 2022. ",
      "Before-treatment circadian blood-pressure parameters were fitted per study and then ",
      "fixed; the PK-PD parameters were estimated from post-treatment blood-pressure (and, ",
      "where available, plasma-concentration) data by global optimization (MEIGO), selecting ",
      "the circadian configuration with the lowest corrected AIC. No between-subject ",
      "variability or residual-error model is reported (deterministic typical-value model)."
    )
  )

  ini({
    mesor <- 123.412
    label("Blood-pressure production mesor M (mmHg/h)") # Table A, telmisartan 'M' = 123.412 (AM before-treatment)
    amp12 <- 6.197
    label("Amplitude of the 12-hour BP production harmonic (mmHg/h)") # Table A, telmisartan 'A12' = 6.197
    acro12 <- -48.748
    label("Acrophase of the 12-hour BP production harmonic, radians (unitless)") # Table A, telmisartan 'O12' = -48.748
    amp24 <- 11.096
    label("Amplitude of the 24-hour BP production harmonic (mmHg/h)") # Table A, telmisartan 'A24' = 11.096
    acro24 <- -47.845
    label("Acrophase of the 24-hour BP production harmonic, radians (unitless)") # Table A, telmisartan 'O24' = -47.845
    kout_sbp <- 0.937
    label("First-order loss rate of systolic BP (1/h)") # Table A, telmisartan 'kout1' = 0.937
    kout_dbp <- 1.463
    label("First-order loss rate of diastolic BP (1/h)") # Table A, telmisartan 'kout2' = 1.463
    ka <- 0.086
    label("Mean absorption rate constant (1/h)") # Table D, telmisartan 'Ka' = 0.086
    amp_ka <- 0.078
    label("Amplitude of the circadian absorption rate (1/h)") # Table D, telmisartan 'Aa' = 0.078
    acro_ka <- -105.507
    label("Acrophase of the circadian absorption rate, radians (unitless)") # Table D, telmisartan 'Oa' = -105.507
    kelim <- 6.729
    label("Mean elimination rate constant (1/h)") # Table D, telmisartan 'Ke' = 6.729
    amp_kelim <- 6.399
    label("Amplitude of the circadian elimination rate (1/h)") # Table D, telmisartan 'Ae' = 6.399
    acro_kelim <- -10.67
    label("Acrophase of the circadian elimination rate, radians (unitless)") # Table D, telmisartan 'Oe' = -10.67
    fvd <- fixed(0.00086)
    label("Bioavailability over volume of distribution F/Vd (1/L)") # Table C, telmisartan 'F/Vd' = 0.00086 (F=43%, Vd=500 L)
    ic50 <- fixed(0.17)
    label("Concentration for 50% inhibition, literature value used as a plain number (unitless)") # Table C, telmisartan 'IC50' = 0.17 nM [telmisartan]
    imax <- 0.14
    label("Maximum fractional inhibition of BP production (fraction)") # Table D, telmisartan 'Imax' = 0.14
    hill <- 0.709
    label("Hill coefficient of the inhibition (unitless)") # Table D, telmisartan 'n' = 0.709
    addSd_sbp <- fixed(0)
    label("Additive residual SD on sbp; no residual model reported (mmHg)") # deterministic typical-value model (no IIV/RUV)
    addSd_dbp <- fixed(0)
    label("Additive residual SD on dbp; no residual model reported (mmHg)") # deterministic typical-value model (no IIV/RUV)
  })

  model({
    # Circadian BP production rate kin(t), shared by sbp and dbp (Eq 3);
    # t is the wall-clock hour after awakening (dose given at the chosen clock time).
    kin <- mesor + amp12 * cos(2 * pi / 12 * t + acro12) + amp24 * cos(2 * pi / 24 * t + acro24)
    # Circadian absorption and elimination rate constants (Eq 13).
    kat <- ka + amp_ka * cos(2 * pi / 24 * t + acro_ka)
    ket <- kelim + amp_kelim * cos(2 * pi / 24 * t + acro_kelim)
    # One-compartment PK (Eqs 4-5); central carries concentration (F/Vd lumped).
    d/dt(depot) <- -kat * depot
    d/dt(central) <- fvd * depot * kat - ket * central
    # Fractional inhibition of BP production by the drug concentration (Eqs 6-7).
    inh <- imax * central^hill / (ic50^hill + central^hill)
    # Indirect-response systolic and diastolic blood pressure.
    d/dt(sbp) <- kin * (1 - inh) - kout_sbp * sbp
    d/dt(dbp) <- kin * (1 - inh) - kout_dbp * dbp
    # Start each turnover state at its circadian-free steady state (mesor / kout).
    sbp(0) <- mesor / kout_sbp
    dbp(0) <- mesor / kout_dbp
    sbp ~ add(addSd_sbp)
    dbp ~ add(addSd_dbp)
  })
}
