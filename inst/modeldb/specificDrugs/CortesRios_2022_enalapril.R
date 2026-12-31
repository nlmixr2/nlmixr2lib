CortesRios_2022_enalapril <- function() {
  description <- paste0(
    "Enalapril (10 mg once daily) circadian PK-PD model of 24-hour ",
    "systolic and diastolic blood pressure (sbp and dbp, mmHg), from the multi-drug ",
    "chronopharmacology study of Cortes-Rios 2022. ",
    "Prodrug circadian PK-PD model (five ODE states: depot amount Xa, prodrug concentration central, active-metabolite concentration metabolite, and the two blood-pressure turnover states sbp and dbp). The oral prodrug is absorbed (Ka), eliminated (Ke1) and metabolised (Km) to its active metabolite, which is eliminated (Ke2) and drives the effect (Cortes-Rios 2022 Eqs 8-12). Circadian 24-hour variation was retained in Ka and Ke2 for the selected model. ",
    "Blood pressure is an indirect-response (turnover) pair sharing one circadian ",
    "production rate kin(t) = M + A12*cos(2*pi/12*t + O12) + A24*cos(2*pi/24*t + O24) ",
    "(Eq 3) and differing only in their first-order loss constants kout_sbp and kout_dbp; ",
    "the drug inhibits kin by the fraction Imax*C^n/(IC50^n + C^n) with ",
    "a sigmoid Hill Emax. ",
    "The circadian absorption/elimination rate constants are Kx(t) = Kx + Ax*cos(2*pi/24*t + Ox) ",
    "(Eq 13), evaluated at the wall-clock hour t after awakening; the oral dose is given at the ",
    "chosen clock time, so dosing time is an event-table choice rather than a model parameter. ",
    "The concentration state carries F/Vd lumped (no separate volume); IC50 is a fixed ",
    "literature value (enalaprilat (active metabolite)) used as a plain number in the model's internal ",
    "concentration units, and the whole model is a deterministic typical-value fit with no ",
    "between-subject variability and no residual-error model (Imax, Hill and the PK rate ",
    "constants were estimated by global optimization; F, Vd and IC50 were fixed from the ",
    "literature). The default circadian baseline is the study's before-treatment fit for this ",
    "drug (S1 Text Table B, AM/PM group); swap in the dipper or non-dipper ",
    "baseline (S1 Text Table F) to reproduce the dosing-time optimisation of Tables 3-4. ",
    ""
  )
  reference <- "Cortes-Rios J, Hermida RC, Rodriguez-Fernandez M. (2022). Dosing time optimization of antihypertensive medications by including the circadian rhythm in pharmacokinetic-pharmacodynamic models. PLoS Computational Biology 18(11):e1010711. doi:10.1371/journal.pcbi.1010711."
  vignette <- "CortesRios_2022_antihypertensive"
  units <- list(
    time = "h",
    dosing = "ug (oral dose into depot; Enalapril 10 mg = 10000 ug)",
    concentration = "mmHg (sbp and dbp blood-pressure outputs)"
  )
  compartmentData <- list(
    depot = list(analyte = "enalapril", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "enalapril (prodrug)", units = "ug/L", specimen = "plasma", verified = TRUE),
    metabolite = list(
      analyte = "enalaprilat (active metabolite)",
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
    dose_range = "Enalapril 10 mg once daily (fixed dose; two dosing times compared)",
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
    mesor <- 146.369
    label("Blood-pressure production mesor M (mmHg/h)") # Table B, enalapril 'M' = 146.369 (AM/PM before-treatment)
    amp12 <- 7.758
    label("Amplitude of the 12-hour BP production harmonic (mmHg/h)") # Table B, enalapril 'A12' = 7.758
    acro12 <- -54.53
    label("Acrophase of the 12-hour BP production harmonic, radians (unitless)") # Table B, enalapril 'O12' = -54.53
    amp24 <- 17.037
    label("Amplitude of the 24-hour BP production harmonic (mmHg/h)") # Table B, enalapril 'A24' = 17.037
    acro24 <- -53.894
    label("Acrophase of the 24-hour BP production harmonic, radians (unitless)") # Table B, enalapril 'O24' = -53.894
    kout_sbp <- 1.001
    label("First-order loss rate of systolic BP (1/h)") # Table B, enalapril 'kout1' = 1.001
    kout_dbp <- 1.716
    label("First-order loss rate of diastolic BP (1/h)") # Table B, enalapril 'kout2' = 1.716
    ka <- 0.77
    label("Mean absorption rate constant (1/h)") # Table E, enalapril 'Ka' = 0.77
    amp_ka <- 0.595
    label("Amplitude of the circadian absorption rate (1/h)") # Table E, enalapril 'Aa' = 0.595
    acro_ka <- -107.938
    label("Acrophase of the circadian absorption rate, radians (unitless)") # Table E, enalapril 'Oa' = -107.938
    keprod <- 0.74
    label("Mean prodrug elimination rate constant (1/h)") # Table E, enalapril 'Ke1' = 0.74
    km <- 0.288
    label("Prodrug-to-metabolite conversion rate constant (1/h)") # Table E, enalapril 'Km' = 0.288
    kemet <- 0.127
    label("Mean active-metabolite elimination rate constant (1/h)") # Table E, enalapril 'Ke2' = 0.127
    amp_kemet <- 0.013
    label("Amplitude of the circadian metabolite-elimination rate (1/h)") # Table E, enalapril 'Ae2' = 0.013
    acro_kemet <- -60.056
    label("Acrophase of the circadian metabolite-elimination rate, radians (unitless)") # Table E, enalapril 'Oe2' = -60.056
    fvd <- 0.018
    label("Bioavailability over volume of distribution, F/Vd estimated directly as Vd is not reported (1/L)") # Table E, enalapril 'F/Vd' = 0.018
    ic50 <- fixed(0.676)
    label("Metabolite concentration for 50% inhibition, literature value used as a plain number (unitless)") # Table C, enalapril 'IC50' = 0.676 nM [enalaprilat (active metabolite)]
    imax <- 0.171
    label("Maximum fractional inhibition of BP production (fraction)") # Table E, enalapril 'Imax' = 0.171
    hill <- 0.293
    label("Hill coefficient of the inhibition (unitless)") # Table E, enalapril 'n' = 0.293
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
