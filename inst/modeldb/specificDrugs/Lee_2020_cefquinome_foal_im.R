Lee_2020_cefquinome_foal_im <- function() {
  description <- paste0(
    "Preclinical (horse, Thoroughbred foal). One-compartment intramuscular pharmacokinetic model ",
    "with first-order absorption for cefquinome, a fourth-generation veterinary cephalosporin, ",
    "in six healthy 6-month to 1-year-old Thoroughbred foals given a single 1 mg/kg cervical ",
    "intramuscular injection in a two-phase crossover (Lee 2020). Lee 2020 selected a ",
    "one-compartment open model by AIC in Phoenix WinNonlin 8.1 for the intramuscular route ",
    "(distinct from the two-compartment model fitted to the intravenous route, which also had ",
    "a shorter elimination half-life of 2.77 h versus 4.39 h intramuscularly) and described ",
    "the profile by C_IM(t) = A*(exp(-K10*t) - exp(-K01*t)) with A = Dose*K01 / (V*(K01 - K10)) ",
    "(Methods 'Pharmacokinetics analysis', Table 4). First-order absorption rate constant ",
    "ka = K01 = 1.73 1/h and elimination rate constant kel = K10 = 0.16 1/h are taken verbatim ",
    "from Table 4. Because only the extravascular route informs this model and Lee 2020 does ",
    "not print V/F or CL/F directly, apparent clearance CL/F = Dose / AUC_IM = 1 / 5.93 = ",
    "0.16863 L/h/kg and apparent volume V/F = (CL/F) / K10 = 1.05396 L/kg are derived from the ",
    "reported Table 4 mean AUC (5.93 ug*h/mL) and K10 (0.16 1/h); the reported absolute ",
    "bioavailability across the crossover was F = 37.45 +/- 6.16%. These parameters reproduce ",
    "Table 4 AUC (5.93 ug*h/mL) exactly and predict Tmax = 1.516 h (Table 4: 1.52 +/- 0.42 h), ",
    "Cmax = 0.744 ug/mL (Table 4: 0.73 +/- 0.08 ug/mL) and elimination half-life 4.33 h ",
    "(Table 4: 4.39 +/- 0.79 h). All states and parameters are normalised per kg body weight ",
    "(dose in mg/kg, volume in L/kg, clearance in L/h/kg, serum concentration in ug/mL). Lee ",
    "2020 fitted each foal individually and reported only the mean +/- SD of the per-foal ",
    "estimates, so there are no eta parameters and addSd is held at 0 for deterministic ",
    "typical-value simulation. Companion models: modellib('Lee_2020_cefquinome_foal_iv') and ",
    "modellib('Lee_2020_cefquinome_pkpd_index')."
  )
  reference <- paste(
    "Lee DH, Birhanu BT, Lee EB, Lee SJ, Boby N, Park YS, Park SC. (2020).",
    "Pharmacokinetic and pharmacodynamic integration for optimal dosage of cefquinome",
    "against Streptococcus equi subsp. equi in foals.",
    "Veterinary Research 51:131.",
    "doi:10.1186/s13567-020-00853-2.",
    sep = " "
  )
  vignette <- "Lee_2020_cefquinome"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(analyte = "cefquinome", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cefquinome", units = "mg/kg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "horse (Thoroughbred foal)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "6 months to 1 year",
    weight_range = "186 +/- 23.5 kg (mean +/- SD)",
    disease_state = "Healthy. Foals were acclimatised for 3 weeks, confirmed healthy by physical examination, heart rate and rectal temperature, and had received no antibiotic treatment for 1 month prior to the experiment",
    dose_range = "Single 1 mg/kg IM injection of cefquinome sulphate (Cefa4 inj, 2 mL per 50 kg) in the neck region between scapula, cervical spine and nuchal ligament",
    design = "Two-phase crossover in six foals (3 IV / 3 IM in period 1, 2-week washout, routes reversed in period 2). IV and IM profiles were modelled separately in Phoenix WinNonlin 8.1",
    sampling = "Left jugular vein blood at 0, 0.25, 0.5, 0.75, 1, 2, 4, 8, 12 and 24 h after dosing; serum assayed by HPLC-UV at 268 nm (LOD 0.05 ug/mL, LOQ 0.16 ug/mL, linear 0.08-2.5 ug/mL, recovery >90%, repeatability CV 1.0-3.9%)",
    protein_binding = "3.91 +/- 0.95% in horse serum across 0.15625-20 ug/mL (Additional file 1)",
    regions = "Republic of Korea (Korea National College of Agriculture and Fisheries; Kyungpook National University)",
    notes = "Ethics approval Gyeongbuk IACUC-81 (Gyeongsangbuk-do, Republic of Korea). Lee 2020 Table 4 reports the intramuscular one-compartment parameters as mean +/- SD over the 6 foals: K01 1.73 +/- 0.64 1/h, K01_HL 0.45 +/- 0.16 h, K10 0.16 +/- 0.03 1/h, K10_HL 4.39 +/- 0.79 h, Cmax 0.73 +/- 0.08 ug/mL, Tmax 1.52 +/- 0.42 h, AUC 5.93 +/- 0.55 ug*h/mL, F 37.45 +/- 6.16%. Sex distribution was not reported."
  )

  ini({
    # =================================================================
    # One-compartment intramuscular disposition -- Lee 2020 Table 4
    # =================================================================
    # Lee 2020 Methods ('Pharmacokinetics analysis') and Table 4 report
    # a one-compartment first-order absorption model fitted to the 1 mg/kg
    # IM data in Phoenix WinNonlin 8.1:
    #   K01 = 1.73 +/- 0.64 1/h  (absorption rate constant)
    #   K10 = 0.16 +/- 0.03 1/h  (elimination rate constant)
    #   AUC = 5.93 +/- 0.55 ug*h/mL
    #
    # Because only the extravascular route enters this model, clearance
    # and volume are apparent (CL/F and V/F), derived directly from the
    # Table 4 mean AUC and K10:
    #   CL/F = Dose / AUC  = 1 / 5.93         = 0.168634 L/h/kg
    #   V/F  = (CL/F) / K10 = 0.168634 / 0.16 = 1.053963 L/kg
    #
    # Corroborated independently against Table 4 Cmax and Tmax:
    #   Tmax = ln(K01/K10) / (K01 - K10) = 1.516 h  (Table 4: 1.52 +/- 0.42 h)
    #   Cmax = (Dose / (V/F)) * exp(-K10 * Tmax) = 0.744 ug/mL (Table 4: 0.73 +/- 0.08 ug/mL)
    #   t1/2 = ln(2) / K10 = 4.332 h (Table 4: 4.39 +/- 0.79 h)
    # Absolute bioavailability F = 37.45 +/- 6.16% is absorbed into CL/F
    # and V/F (note AUC_IM / AUC_IV = 5.93 / 15.15 = 39.14% versus the
    # per-foal mean F of 37.45%).
    lka <- log(1.73)
    label("Intramuscular first-order absorption rate constant K01 (1/h)")  # Lee 2020 Table 4, K01 = 1.73 +/- 0.64 1/h
    lcl <- log(0.168634)
    label("Apparent intramuscular clearance CL/F (L/h/kg)")  # DERIVED from Lee 2020 Table 4 mean AUC = 5.93 ug*h/mL after 1 mg/kg IM: Dose/AUC
    lvc <- log(1.053963)
    label("Apparent central volume of distribution V/F (L/kg)")  # DERIVED from Lee 2020 Table 4 mean AUC = 5.93 ug*h/mL and K10 = 0.16 1/h: (Dose/AUC)/K10

    # =================================================================
    # Residual error
    # =================================================================
    # Lee 2020 fitted each foal separately in Phoenix WinNonlin 8.1
    # using unweighted nonlinear regression and reported no residual
    # error variance. Held at zero for deterministic typical-value
    # simulation.
    addSd <- fixed(0)
    label("Additive residual SD on serum concentration; not reported in Lee 2020 (ug/mL)")  # Lee 2020 reports no residual error model; only per-foal mean +/- SD
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    # One-compartment model with first-order IM absorption. Dose the
    # `depot` compartment (amounts in mg/kg); CL and V are apparent
    # (CL/F and V/F), so no separate f(depot) term is applied.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
