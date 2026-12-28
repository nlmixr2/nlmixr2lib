CortesRios_2022_olmesartan <- function() {
  description <- paste0(
    "Olmesartan (20 mg once daily) circadian PK-PD model of 24-hour ",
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
    "literature value (olmesartan) used as a plain number in the model's internal ",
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
    dosing = "ug (oral dose into depot; Olmesartan 20 mg = 20000 ug)",
    concentration = "mmHg (sbp and dbp blood-pressure outputs)"
  )
  compartmentData <- list(
    depot = list(analyte = "olmesartan", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "olmesartan", units = "ug/L", specimen = "plasma", verified = TRUE),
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
    dose_range = "Olmesartan 20 mg once daily (fixed dose; two dosing times compared)",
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
    mesor <- 121.029
    label("Blood-pressure production mesor M (mmHg/h)") # Table A, olmesartan 'M' = 121.029 (AM before-treatment)
    amp12 <- 7.18
    label("Amplitude of the 12-hour BP production harmonic (mmHg/h)") # Table A, olmesartan 'A12' = 7.18
    acro12 <- -36.377
    label("Acrophase of the 12-hour BP production harmonic, radians (unitless)") # Table A, olmesartan 'O12' = -36.377
    amp24 <- 11.542
    label("Amplitude of the 24-hour BP production harmonic (mmHg/h)") # Table A, olmesartan 'A24' = 11.542
    acro24 <- -123.3
    label("Acrophase of the 24-hour BP production harmonic, radians (unitless)") # Table A, olmesartan 'O24' = -123.3
    kout_sbp <- 0.942
    label("First-order loss rate of systolic BP (1/h)") # Table A, olmesartan 'kout1' = 0.942
    kout_dbp <- 1.48
    label("First-order loss rate of diastolic BP (1/h)") # Table A, olmesartan 'kout2' = 1.48
    ka <- 0.084
    label("Mean absorption rate constant (1/h)") # Table D, olmesartan 'Ka' = 0.084
    amp_ka <- 0.073
    label("Amplitude of the circadian absorption rate (1/h)") # Table D, olmesartan 'Aa' = 0.073
    acro_ka <- -100.104
    label("Acrophase of the circadian absorption rate, radians (unitless)") # Table D, olmesartan 'Oa' = -100.104
    kelim <- 24.088
    label("Mean elimination rate constant (1/h)") # Table D, olmesartan 'Ke' = 24.088
    amp_kelim <- 19.421
    label("Amplitude of the circadian elimination rate (1/h)") # Table D, olmesartan 'Ae' = 19.421
    acro_kelim <- -105.448
    label("Acrophase of the circadian elimination rate, radians (unitless)") # Table D, olmesartan 'Oe' = -105.448
    fvd <- fixed(0.00819)
    label("Bioavailability over volume of distribution F/Vd (1/L)") # Table C, olmesartan 'F/Vd' = 0.00819 (F=28.6%, Vd=34.9 L)
    ic50 <- fixed(0.058)
    label("Concentration for 50% inhibition, literature value used as a plain number (unitless)") # Table C, olmesartan 'IC50' = 0.058 nM [olmesartan]
    imax <- 0.169
    label("Maximum fractional inhibition of BP production (fraction)") # Table D, olmesartan 'Imax' = 0.169
    hill <- 0.617
    label("Hill coefficient of the inhibition (unitless)") # Table D, olmesartan 'n' = 0.617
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
