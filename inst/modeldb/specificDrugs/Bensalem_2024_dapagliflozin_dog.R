Bensalem_2024_dapagliflozin_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Joint population pharmacokinetic and",
    "pharmacodynamic model for oral dapagliflozin and 24-hour urinary glucose",
    "excretion (24h-UGE) in 12 healthy male fasted Beagle dogs dosed 0, 0.125,",
    "0.5 and 2 mg/kg once daily for 5 days in a four-period sequential design",
    "(Bensalem 2024, PAGE 32 Abstr 11048 poster). Two-compartment oral PK with",
    "first-order absorption (ka and its random effect fixed from first-dose",
    "fits to handle interdigestive migrating myoelectric current variability in",
    "fasted dogs) and per-kg apparent clearances and volumes (doses entered in",
    "mg/kg; plasma concentration Cc in ng/mL). A direct Emax PD model links",
    "24-hour dapagliflozin plasma exposure (auc_central, ng*h/mL; reset every",
    "24 h in multi-day schedules) to 24h-UGE (g/day). Log-normal IIV on ka,",
    "CL/F, V2/F and Emax; combined additive plus proportional residual error",
    "on plasma dapagliflozin and proportional residual error on 24h-UGE."
  )
  reference <- paste(
    "Bensalem A, Magnier R, Zemirline C, Coussanes E, Toutain PL.",
    "Concentration-effect relationship of the sodium-glucose co-transporter 2",
    "inhibitor dapagliflozin in healthy Beagle dogs.",
    "PAGE 32 (2024) Abstr 11048 [www.page-meeting.org/?abstract=11048]."
  )
  vignette <- "Bensalem_2024_dapagliflozin_dog"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ng/mL",
    uge = "g/day"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "dapagliflozin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dapagliflozin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dapagliflozin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    auc_central = list(analyte = "dapagliflozin", units = "ng*h/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 12L,
    n_studies = 1L,
    sex_female_pct = 0,
    disease_state = "healthy (fasted state)",
    dose_range = "0 (untreated control), 0.125, 0.5 and 2 mg/kg oral tablets once daily for 5 consecutive days across 4 sequential 7-day periods with 2-week washouts",
    regions = "France (Ceva Sante Animale, Libourne)",
    notes = paste(
      "12 healthy male Beagle dogs studied in a 4-period sequential design",
      "(7 days per period, 2-week washout between periods; Period 1 untreated",
      "control, Periods 2-4 oral dapagliflozin tablets at 0.125, 0.5 and 2",
      "mg/kg once daily x 5 days in fasted state). Plasma dapagliflozin was",
      "sampled 9 times after the first dose, 12 times after the last dose,",
      "and 2 times between days 2 and 4 of each treatment period; urine was",
      "collected three times daily for 24h-UGE. Age and body weight ranges",
      "were not reported in the abstract or poster. Model fitted in Monolix",
      "Suite 2021R1 (Bensalem 2024 PAGE 32 Abstr 11048 poster)."
    )
  )

  ini({
    # Structural PK parameters (Bensalem 2024 poster Table 1, 'Fixed effects').
    # All apparent clearances and volumes are normalized per kg body weight;
    # doses enter in mg/kg. ka was estimated per dog from the first
    # administration and held constant along with its random effect in the
    # final multi-period fit (poster Results; no RSE% reported in Table 1).
    lka <- fixed(log(3.63)); label("First-order oral absorption rate constant ka; per-dog first-dose estimate (1/h)") # Poster Table 1: ka = 3.63 h^-1 (no RSE%; fixed per Results)
    lvc <- log(536.48); label("Apparent central volume of distribution V1/F (mL/kg)") # Poster Table 1: V1/F = 536.48 mL/kg (RSE 3.85%)
    lcl <- log(67); label("Apparent oral plasma clearance CL/F (mL/h/kg)") # Poster Table 1: CL/F = 67 mL/h/kg (RSE 3.74%)
    lq <- log(47.32); label("Apparent intercompartmental clearance CLd/F (mL/h/kg)") # Poster Table 1: CLd/F = 47.32 mL/h/kg (RSE 5.68%)
    lvp <- log(322.61); label("Apparent peripheral volume of distribution V2/F (mL/kg)") # Poster Table 1: V2/F = 322.61 mL/kg (RSE 8.00%)

    # Structural PD parameters (Bensalem 2024 poster Table 1, 'Fixed effects').
    lemax <- log(29.44); label("Maximum 24-hour urinary glucose excretion Emax (g/day)") # Poster Table 1: Emax = 29.44 g/day (RSE 4.90%)
    lauc50 <- log(879.41); label("24-hour dapagliflozin plasma AUC at half-maximal UGE, AUCtau50 (ng*h/mL)") # Poster Table 1: AUCtau50 = 879.41 ng*h/mL (RSE 14.30%)

    # Inter-individual variability (Bensalem 2024 poster Table 1, 'SD of the
    # Random Effects'). Monolix reports log-scale SD omega, where
    # CV = sqrt(exp(omega^2) - 1) matches every CV% cell in Table 1
    # (131.1%, 12.0%, 24.3%, 14.0%). nlmixr2 takes variance omega^2.
    # No IIV was included on V1/F, CLd/F or AUCtau50 in the final model.
    etalka ~ fixed(1) # Poster Table 1: omega_ka = 1 SD (CV 131.1%, no RSE%, from first-dose fit per Results); variance = 1^2 = 1
    etalcl ~ 0.0144 # Poster Table 1: omega_CL/F = 0.12 SD (RSE 20.6%, CV 12.0%); variance = 0.12^2 = 0.0144
    etalvp ~ 0.0576 # Poster Table 1: omega_V2/F = 0.24 SD (RSE 22.7%, CV 24.3%); variance = 0.24^2 = 0.0576
    etalemax ~ 0.0196 # Poster Table 1: omega_Emax = 0.14 SD (RSE 24.4%, CV 14.0%); variance = 0.14^2 = 0.0196

    # Residual variability (Bensalem 2024 poster Table 1, 'Residual variability').
    addSd <- 1.44; label("Additive residual error on plasma dapagliflozin concentration (ng/mL)") # Poster Table 1: sigma_add PK = 1.44 ng/mL (RSE 28.5%)
    propSd <- 0.18; label("Proportional residual error on plasma dapagliflozin concentration (fraction)") # Poster Table 1: sigma_prop PK = 18% (RSE 3.73%)
    propSd_uge <- 0.27; label("Proportional residual error on 24-hour urinary glucose excretion (fraction)") # Poster Table 1: sigma_prop UGE = 27% (RSE 5.77%)
  })

  model({
    # 1. Individual PK and PD parameters (log-normal IIV on ka, CL/F, V2/F, Emax).
    ka <- exp(lka + etalka)
    vc <- exp(lvc)
    cl <- exp(lcl + etalcl)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    emax <- exp(lemax + etalemax)
    auc50 <- exp(lauc50)

    # 2. Micro-constants (1/h); clearances in mL/h/kg, volumes in mL/kg.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment oral PK ODE system (state amounts in mg/kg).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Plasma dapagliflozin concentration (ng/mL).
    #    central (mg/kg) / vc (mL/kg) = mg/mL; multiplying by 1e6 gives ng/mL.
    Cc <- central / vc * 1e6

    # 5. Plasma exposure integrator (ng*h/mL) for the 24h-UGE direct Emax model.
    #    Over a single 24 h interval (0-24 h or steady-state dosing interval),
    #    auc_central equals AUCtau directly. For multi-day schedules, reset
    #    auc_central after each 24 h observation (evid = 2 with
    #    cmt = '-auc_central' followed by cmt = 'auc_central') so each day's
    #    UGE is driven by that 24 h interval's exposure.
    d/dt(auc_central) <- Cc

    # 6. Direct Emax PD model for 24-hour urinary glucose excretion (g/day).
    uge <- emax * auc_central / (auc50 + auc_central)

    # 7. Residual error models (poster Table 1).
    Cc ~ add(addSd) + prop(propSd)
    uge ~ prop(propSd_uge)
  })
}
