Papasouliotis_2022b_evobrutinib <- function() {
  description <- paste(
    "Two-compartment population PK model with sequential zero-order (into the depot) then",
    "first-order absorption, absorption lag time and first-order elimination for oral evobrutinib",
    "tablets, refitted to two phase I studies in healthy adults plus the phase II study in",
    "relapsing multiple sclerosis (RMS), with a food effect on bioavailability (x 1.49) and on the",
    "zero-order input duration (x 5.41) and a 40.6% lower apparent clearance in RMS patients,",
    "linked to an irreversible-binding turnover model of the fraction of unoccupied Bruton's",
    "tyrosine kinase (BTK) in peripheral blood mononuclear cells (week-48 update). Its AUC0-24 at",
    "steady state drives the exposure-response models Papasouliotis_2022b_evobrutinib_cel,",
    "Papasouliotis_2022b_evobrutinib_t2 and Papasouliotis_2022b_evobrutinib_arr."
  )
  reference <- paste(
    "Papasouliotis O, Mitchell D, Girard P, Dangond F, Dyroff M. Determination of a clinically",
    "effective evobrutinib dose: Exposure-response analyses of a phase II relapsing multiple",
    "sclerosis study. Clin Transl Sci. 2022;15(12):2888-2898. doi:10.1111/cts.13407"
  )
  vignette <- "Papasouliotis_2022b_evobrutinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    FED = list(
      description = "Prandial state at dosing: 1 = dosed with food, 0 = dosed fasted",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "Dose-record (time-varying) indicator. The phase I food-effect data were crossovers with",
        "a low-fat meal; in the phase II study evobrutinib was given fasted (> 1 h pre-meal or",
        "> 2 h post-meal) and all but five concentrations were fasted (Methods; Table S4).",
        "Multiplies relative bioavailability by 1.49 and the zero-order input duration D1 by",
        "5.41 when fed, and selects which of the two D1 etas applies (Table 2 and its footnote)."
      ),
      source_name = "food state"
    ),
    DIS_RMS = list(
      description = "Relapsing multiple sclerosis patient: 1 = patient with RMS (phase II study), 0 = healthy participant",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy participant)",
      notes = paste(
        "Time-fixed per subject. Multiplies CL/F by 0.594 (Table 2 'CL/F patients'; footnote",
        "'CL(L/h) = 269 for healthy participants; CL(L/h) = 269*0.594 for MS patients').",
        "Set to 1 to simulate patients with RMS, as the paper's dose-selection simulations did."
      ),
      source_name = "study population (healthy participants vs. patients with RMS)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "evobrutinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "evobrutinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "evobrutinib", units = "mg", specimen = "plasma", verified = TRUE),
    target = list(
      analyte = "Bruton's tyrosine kinase, free (unoccupied) fraction relative to predose",
      units = "(fraction)",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 235L,
    n_studies = 3L,
    age_range = "adults (not reported in this paper)",
    weight_range = "not reported in this paper",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in this paper (Study MS200527_0017 enrolled Japanese and non-Japanese participants)",
    disease_state = paste(
      "healthy adults (Studies MS200527_0019, n = 18, and MS200527_0017, n = 58) and adults",
      "with relapsing multiple sclerosis (phase II Study MS200527_0086, NCT02975349, n = 159)"
    ),
    dose_range = paste(
      "Phase I: 25, 75 or 200 mg once daily for 6 days fasted, and single 75 mg doses fed",
      "(low-fat meal) and fasted. Phase II: 25 mg q.d., 75 mg q.d. or 75 mg b.i.d. fasted for",
      "24 weeks, plus a 24-week blinded extension (placebo switched to 25 mg q.d.)."
    ),
    regions = "not reported in this paper",
    n_observations = paste(
      "3850 PK observations (800, 21%, below the 0.600 ng/mL LLOQ, handled with M3; 483 fed);",
      "909 BTK occupancy observations from 112 participants (41 from Study MS200527_0017,",
      "71 from MS200527_0086)"
    ),
    formulation = "tablet",
    notes = paste(
      "Papasouliotis 2022 (cts.13407) Methods 'Study population' and Tables S4-S5 (week-48",
      "database lock). The healthy-participant model this updates is",
      "Papasouliotis_2022_evobrutinib (doi:10.1111/cts.13417). Baseline demographics are not",
      "tabulated; the phase II population is described in Montalban 2019 (N Engl J Med",
      "380:2406)."
    )
  )

  ini({
    # PK structural parameters, healthy fasted tablet reference (Table 2, week 48)
    lcl <- log(269); label("Apparent clearance CL/F in healthy participants (L/h)") # Table 2 'CL/F (L/h)' = 269 (RSE 4.05%)
    lvc <- log(50.8); label("Apparent central volume V2/F (L)") # Table 2 'V2/F (L)' = 50.8 (RSE 9.37%)
    lq <- log(33.2); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 2 'Q/F (L/h)' = 33.2 (RSE 11.7%)
    lvp <- log(385); label("Apparent peripheral volume V3/F (L)") # Table 2 'V3/F (L)' = 385 (RSE 18.7%)
    lka <- log(0.793); label("First-order absorption rate constant ka (1/h)") # Table 2 'Ka (/h)' = 0.793 (RSE 2.57%)
    ltlag <- log(0.197); label("Absorption lag time ALAG (h)") # Table 2 'ALAG (h)' = 0.197 (RSE 7.11%)
    ld1 <- log(0.241); label("Duration of zero-order input into the depot D1, fasted (h)") # Table 2 'D1 (h)' = 0.241 (RSE 18.6%)

    # Covariate effects (multiplicative; Table 2 footnote equations)
    cov_fed_fdepot <- 1.49; label("Multiplicative food effect on relative bioavailability F1 (unitless)") # Table 2 'F1 in fed state' = 1.49 (RSE 3.81%); Results 'bioavailability was increased by 49%'
    cov_fed_d1 <- 5.41; label("Multiplicative food effect on D1 (unitless)") # Table 2 'D1 in fed state' = 5.41 (RSE 15.2%); footnote 'D1(h) = 0.241*5.41 for fed'; Results 'increased by 441%'
    cov_dis_rms_cl <- 0.594; label("Multiplicative effect of RMS (patient vs. healthy) on CL/F (unitless)") # Table 2 'CL/F patients' = 0.594 (RSE 6.57%); footnote 'CL(L/h) = 269*0.594 for MS patients'

    # PK between-participant variability (variances; log-normal)
    etalcl + etaltlag ~ c(0.257, 0.0572, 0.317) # Table 2 'omega2 CL/F' 0.257 (CV 54.1%), 'Cov CL/F + ALAG' 0.0572, 'omega2 ALAG' 0.317 (CV 61.1%)
    etalq + etalvp ~ c(1.25, 1.09, 1.82) # Table 2 'omega2 Q/F' 1.25 (CV 158%), 'Cov Q/F + V3/F' 1.09, 'omega2 V3/F' 1.82 (CV 227%)
    etalvc ~ 0.566 # Table 2 'omega2 V2/F' 0.566 (CV 87.52%)
    etald1_fasted ~ 0.784 # Table 2 'omega2 D1 fasted' 0.784 (CV 109%); separate eta per prandial state, same variance
    etald1_fed ~ 0.784 # Table 2 'omega2 D1 fed' 0.784 (CV 109%)

    # PK residual error (estimated as thetas; point estimate is the SD)
    addSd <- 0.272; label("Additive residual error on evobrutinib plasma concentration (ng/mL)") # Table 2 'Additive error (ng/ml)' = 0.272 (RSE 33.1%)
    propSd <- 0.509; label("Proportional residual error on evobrutinib plasma concentration (fraction)") # Table 2 'Proportional error' = 0.509 (RSE 2.87%, CV 50.9%)

    # BTK occupancy (irreversible binding) model (Table 3, week 48)
    lkout <- log(0.00346); label("First-order BTK protein elimination rate constant kout (1/h)") # Table 3 'Kout (1/h)' = 0.00346 (RSE 5.98%)
    lkirrev <- log(0.0146); label("Second-order irreversible BTK binding rate constant kirrev (mL/ng/h)") # Table 3 'Kirrev (ml/ng/h)' = 0.0146 (RSE 6.27%)

    etalkout ~ 0.350 # Table 3 'omega2 Kout' 0.350 (CV 64.7%)
    etalkirrev ~ 0.209 # Table 3 'omega2 Kirrev' 0.209 (CV 48.2%)

    addSd_target <- 0.00180; label("Additive residual error on the fraction of unoccupied BTK (fraction)") # Table 3 'Additive error' = 0.00180 (RSE 9.89%)
    propSd_target <- 0.617; label("Proportional residual error on the fraction of unoccupied BTK (fraction)") # Table 3 'Proportional error' = 0.617 (RSE 9.69%, CV 61.7%)
  })

  model({
    # Individual PK parameters; CL/F lower in RMS patients (Table 2 footnote)
    cl <- exp(lcl + etalcl) * cov_dis_rms_cl^DIS_RMS
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka)
    tlag <- exp(ltlag + etaltlag)

    # Zero-order input duration: one eta per prandial state (Table 2 'omega2
    # D1 fasted' / 'omega2 D1 fed'), fed duration = 0.241 * 5.41 (footnote).
    # FED is strictly 0 or 1.
    d1_fasted <- exp(ld1 + etald1_fasted)
    d1_fed <- exp(ld1 + etald1_fed) * cov_fed_d1
    d1 <- (1 - FED) * d1_fasted + FED * d1_fed

    # Relative bioavailability: fasted reference F1 = 1, x 1.49 when fed
    fdepot <- cov_fed_fdepot^FED

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # BTK turnover (Figure S2): kin = kout * BTK_FU,0 with BTK_FU,0 = 1
    kout <- exp(lkout + etalkout)
    kirrev <- exp(lkirrev + etalkirrev)
    kin <- kout

    # Plasma concentration in ng/mL (mg / L = 1000 ng/mL); kirrev (mL/ng/h)
    # x Cc (ng/mL) is a first-order rate in 1/h.
    Cc <- 1000 * central / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(target) <- kin - kout * target - kirrev * Cc * target

    target(0) <- 1
    f(depot) <- fdepot
    alag(depot) <- tlag
    dur(depot) <- d1

    # BTK occupancy (fraction occupied) for reporting
    btko <- 1 - target

    Cc ~ add(addSd) + prop(propSd)
    target ~ add(addSd_target) + prop(propSd_target)
  })
}
