CortesRios_2022_spirapril <- function() {
  description <- paste0(
    "Spirapril (6 mg once daily) circadian PK-PD model of 24-hour ",
    "systolic and diastolic blood pressure (sbp and dbp, mmHg), from the multi-drug ",
    "chronopharmacology study of Cortes-Rios 2022. ",
    "Prodrug circadian PK-PD model (five ODE states: depot amount Xa, prodrug concentration central, active-metabolite concentration metabolite, and the two blood-pressure turnover states sbp and dbp). The oral prodrug is absorbed (Ka), eliminated (Ke1) and metabolised (Km) to its active metabolite, which is eliminated (Ke2) and drives the effect (Cortes-Rios 2022 Eqs 8-12). Circadian 24-hour variation was retained in Ka and Ke2 for the selected model. ",
    "Blood pressure is an indirect-response (turnover) pair sharing one circadian ",
    "production rate kin(t) = M + A12*cos(2*pi/12*t + O12) + A24*cos(2*pi/24*t + O24) ",
    "(Eq 3) and differing only in their first-order loss constants kout_sbp and kout_dbp; ",
    "the drug inhibits kin by the fraction Imax*C^n/(IC50^n + C^n) with ",
    "a plain Emax (no Hill coefficient, n fixed to 1). ",
    "The circadian absorption/elimination rate constants are Kx(t) = Kx + Ax*cos(2*pi/24*t + Ox) ",
    "(Eq 13), evaluated at the wall-clock hour t after awakening; the oral dose is given at the ",
    "chosen clock time, so dosing time is an event-table choice rather than a model parameter. ",
    "The concentration state carries F/Vd lumped (no separate volume); IC50 is a fixed ",
    "literature value (spiraprilat (active metabolite)) used as a plain number in the model's internal ",
    "concentration units, and the whole model is a deterministic typical-value fit with no ",
    "between-subject variability and no residual-error model (Imax, Hill and the PK rate ",
    "constants were estimated by global optimization; F, Vd and IC50 were fixed from the ",
    "literature). The default circadian baseline is the study's before-treatment fit for this ",
    "drug (S1 Text Table B, AM group); swap in the dipper or non-dipper ",
    "baseline (S1 Text Table F) to reproduce the dosing-time optimisation of Tables 3-4. ",
    ""
  )
  reference <- "Cortes-Rios J, Hermida RC, Rodriguez-Fernandez M. (2022). Dosing time optimization of antihypertensive medications by including the circadian rhythm in pharmacokinetic-pharmacodynamic models. PLoS Computational Biology 18(11):e1010711. doi:10.1371/journal.pcbi.1010711."
  vignette <- "CortesRios_2022_antihypertensive"
  units <- list(
    time = "h",
    dosing = "ug (oral dose into depot; Spirapril 6 mg = 6000 ug)",
    concentration = "mmHg (sbp and dbp blood-pressure outputs)"
  )
  compartmentData <- list(
    depot = list(analyte = "spirapril", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "spirapril (prodrug)", units = "ug/L", specimen = "plasma", verified = TRUE),
    metabolite = list(
      analyte = "spiraprilat (active metabolite)",
      units = "ug/L",
      specimen = "plasma",
      verified = TRUE
    ),
    sbp = list(analyte = "systolic blood pressure", units = "mmHg", specimen = "not applicable", verified = TRUE),
    dbp = list(analyte = "diastolic blood pressure", units = "mmHg", specimen = "not applicable", verified = TRUE)
  )
  paper_specific_compartments <- "metabolite"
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
    "keprod",
    "kemet",
    "km",
    "amp_kemet",
    "acro_kemet"
  )
  population <- list(
    species = "human",
    disease_state = "healthy subjects or grade I-II essential hypertension (adults > 18 years)",
    dose_range = "Spirapril 6 mg once daily (fixed dose; two dosing times compared)",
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
    mesor <- 142.636
    label("Blood-pressure production mesor M (mmHg/h)") # Table B, spirapril 'M' = 142.636 (AM before-treatment)
    amp12 <- 7.36
    label("Amplitude of the 12-hour BP production harmonic (mmHg/h)") # Table B, spirapril 'A12' = 7.36
    acro12 <- -61.296
    label("Acrophase of the 12-hour BP production harmonic, radians (unitless)") # Table B, spirapril 'O12' = -61.296
    amp24 <- 11.297
    label("Amplitude of the 24-hour BP production harmonic (mmHg/h)") # Table B, spirapril 'A24' = 11.297
    acro24 <- -10.205
    label("Acrophase of the 24-hour BP production harmonic, radians (unitless)") # Table B, spirapril 'O24' = -10.205
    kout_sbp <- 1.12
    label("First-order loss rate of systolic BP (1/h)") # Table B, spirapril 'kout1' = 1.12
    kout_dbp <- 1.735
    label("First-order loss rate of diastolic BP (1/h)") # Table B, spirapril 'kout2' = 1.735
    ka <- 0.046
    label("Mean absorption rate constant (1/h)") # Table E, spirapril 'Ka' = 0.046
    amp_ka <- 0.024
    label("Amplitude of the circadian absorption rate (1/h)") # Table E, spirapril 'Aa' = 0.024
    acro_ka <- -30.633
    label("Acrophase of the circadian absorption rate, radians (unitless)") # Table E, spirapril 'Oa' = -30.633
    keprod <- 3
    label("Mean prodrug elimination rate constant (1/h)") # Table E, spirapril 'Ke1' = 3
    km <- 0.125
    label("Prodrug-to-metabolite conversion rate constant (1/h)") # Table E, spirapril 'Km' = 0.125
    kemet <- 1.96
    label("Mean active-metabolite elimination rate constant (1/h)") # Table E, spirapril 'Ke2' = 1.96
    amp_kemet <- 0.946
    label("Amplitude of the circadian metabolite-elimination rate (1/h)") # Table E, spirapril 'Ae2' = 0.946
    acro_kemet <- -30.193
    label("Acrophase of the circadian metabolite-elimination rate, radians (unitless)") # Table E, spirapril 'Oe2' = -30.193
    fvd <- fixed(0.0179)
    label("Bioavailability over volume of distribution F/Vd (1/L)") # Table C, spirapril 'F/Vd' = 0.0179 (F=50%, Vd=28 L)
    ic50 <- fixed(0.373)
    label("Metabolite concentration for 50% inhibition, literature value used as a plain number (unitless)") # Table C, spirapril 'IC50' = 0.373 nM [spiraprilat (active metabolite)]
    imax <- 0.387
    label("Maximum fractional inhibition of BP production (fraction)") # Table E, spirapril 'Imax' = 0.387
    hill <- fixed(1)
    label("Hill coefficient held at 1 for the plain-Emax selected model (unitless)") # Table 2: spirapril selected model has n = 1 (no Hill coefficient)
    addSd_sbp <- fixed(0)
    label("Additive residual SD on sbp; no residual model reported (mmHg)") # deterministic typical-value model (no IIV/RUV)
    addSd_dbp <- fixed(0)
    label("Additive residual SD on dbp; no residual model reported (mmHg)") # deterministic typical-value model (no IIV/RUV)
  })

  model({
    # Circadian BP production rate kin(t), shared by sbp and dbp (Eq 3);
    # t is the wall-clock hour after awakening (dose given at the chosen clock time).
    kin <- mesor + amp12 * cos(2 * pi / 12 * t + acro12) + amp24 * cos(2 * pi / 24 * t + acro24)
    # Circadian PK rate constants (Eq 13); constants without a retained circadian
    # term are held at their mean value for the selected model.
    kat <- ka + amp_ka * cos(2 * pi / 24 * t + acro_ka)
    keprod_t <- keprod
    kemet_t <- kemet + amp_kemet * cos(2 * pi / 24 * t + acro_kemet)
    # Two-compartment prodrug/metabolite PK (Eqs 8-10); concentrations lumped with F/Vd.
    d/dt(depot) <- -kat * depot
    d/dt(central) <- fvd * depot * kat - (keprod_t + km) * central
    d/dt(metabolite) <- km * central - kemet_t * metabolite
    # Fractional inhibition of BP production by the ACTIVE METABOLITE (Eqs 11-12).
    inh <- imax * metabolite^hill / (ic50^hill + metabolite^hill)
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
