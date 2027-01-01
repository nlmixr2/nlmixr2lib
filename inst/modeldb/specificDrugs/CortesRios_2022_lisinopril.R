CortesRios_2022_lisinopril <- function() {
  description <- paste0(
    "Lisinopril (20 mg once daily) circadian PK-PD model of 24-hour ",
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
    "literature value (lisinopril) used as a plain number in the model's internal ",
    "concentration units, and the whole model is a deterministic typical-value fit with no ",
    "between-subject variability and no residual-error model (Imax, Hill and the PK rate ",
    "constants were estimated by global optimization; F, Vd and IC50 were fixed from the ",
    "literature). The default circadian baseline is the study's before-treatment fit for this ",
    "drug (S1 Text Table B, AM/PM group); swap in the dipper or non-dipper ",
    "baseline (S1 Text Table F) to reproduce the dosing-time optimisation of Tables 3-4. ",
    "NUMERICAL CAVEAT: this is a degenerate published fit. The fitted circadian absorption amplitude Aa = -48.919 (S1 Text Table D) is far larger in magnitude than the mean absorption rate Ka = 0.039, so Ka(t) = Ka + Aa*cos(...) swings strongly negative over part of the day. A negative absorption rate constant makes the depot (and hence the concentration state) grow without bound and turn negative, and with the near-zero Hill coefficient n = 0.026 the term central^n is non-finite for a negative concentration. The model therefore does not integrate stably as written, and the paper's Table 3/4 lisinopril blood-pressure values could not be reproduced here; the parameters are recorded faithfully as published. The other nine Cortes-Rios 2022 drug models reproduce Tables 3 and 4 exactly. "
  )
  reference <- "Cortes-Rios J, Hermida RC, Rodriguez-Fernandez M. (2022). Dosing time optimization of antihypertensive medications by including the circadian rhythm in pharmacokinetic-pharmacodynamic models. PLoS Computational Biology 18(11):e1010711. doi:10.1371/journal.pcbi.1010711."
  vignette <- "CortesRios_2022_antihypertensive"
  units <- list(
    time = "h",
    dosing = "ug (oral dose into depot; Lisinopril 20 mg = 20000 ug)",
    concentration = "mmHg (sbp and dbp blood-pressure outputs)"
  )
  compartmentData <- list(
    depot = list(analyte = "lisinopril", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lisinopril", units = "ug/L", specimen = "plasma", verified = TRUE),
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
    dose_range = "Lisinopril 20 mg once daily (fixed dose; two dosing times compared)",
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
    mesor <- 144.576
    label("Blood-pressure production mesor M (mmHg/h)") # Table B, lisinopril 'M' = 144.576 (AM/PM before-treatment)
    amp12 <- 9.413
    label("Amplitude of the 12-hour BP production harmonic (mmHg/h)") # Table B, lisinopril 'A12' = 9.413
    acro12 <- -98.079
    label("Acrophase of the 12-hour BP production harmonic, radians (unitless)") # Table B, lisinopril 'O12' = -98.079
    amp24 <- 12.222
    label("Amplitude of the 24-hour BP production harmonic (mmHg/h)") # Table B, lisinopril 'A24' = 12.222
    acro24 <- -28.338
    label("Acrophase of the 24-hour BP production harmonic, radians (unitless)") # Table B, lisinopril 'O24' = -28.338
    kout_sbp <- 1.055
    label("First-order loss rate of systolic BP (1/h)") # Table B, lisinopril 'kout1' = 1.055
    kout_dbp <- 1.587
    label("First-order loss rate of diastolic BP (1/h)") # Table B, lisinopril 'kout2' = 1.587
    ka <- 0.039
    label("Mean absorption rate constant (1/h)") # Table D, lisinopril 'Ka' = 0.039
    amp_ka <- -48.919
    label("Amplitude of the circadian absorption rate (1/h)") # Table D, lisinopril 'Aa' = -48.919
    acro_ka <- 0.986
    label("Acrophase of the circadian absorption rate, radians (unitless)") # Table D, lisinopril 'Oa' = 0.986
    kelim <- 0.637
    label("Mean elimination rate constant (1/h)") # Table D, lisinopril 'Ke' = 0.637
    amp_kelim <- 0.475
    label("Amplitude of the circadian elimination rate (1/h)") # Table D, lisinopril 'Ae' = 0.475
    acro_kelim <- -16.977
    label("Acrophase of the circadian elimination rate, radians (unitless)") # Table D, lisinopril 'Oe' = -16.977
    fvd <- fixed(0.00202)
    label("Bioavailability over volume of distribution F/Vd (1/L)") # Table C, lisinopril 'F/Vd' = 0.00202 (F=25%, Vd=124 L)
    ic50 <- fixed(7.46)
    label("Concentration for 50% inhibition, literature value used as a plain number (unitless)") # Table C, lisinopril 'IC50' = 7.46 nM [lisinopril]
    imax <- 0.345
    label("Maximum fractional inhibition of BP production (fraction)") # Table D, lisinopril 'Imax' = 0.345
    hill <- 0.026
    label("Hill coefficient of the inhibition (unitless)") # Table D, lisinopril 'n' = 0.026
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
