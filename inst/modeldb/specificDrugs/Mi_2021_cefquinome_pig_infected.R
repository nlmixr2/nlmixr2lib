Mi_2021_cefquinome_pig_infected <- function() {
  description <- paste0(
    "Preclinical (pig, Streptococcus suis-infected). Two-compartment PK model with first-order ",
    "intramuscular absorption for cefquinome after a single 2 mg/kg intramuscular dose to pigs ",
    "intranasally infected with Streptococcus suis strain SS0061, with an algebraic ex vivo ",
    "antibacterial-effect output against SS0061 (Mi 2021). The sibling file ",
    "Mi_2021_cefquinome_pig_healthy carries the same structure fitted to healthy pigs. Disposition ",
    "comes from the authors' two-compartment fit (Table 3, infected column: alpha 4.54 and beta ",
    "0.34 1/h, CL/F 202.77 mL/kg/h, Vd/F 0.10 L/kg, taken as the central volume); the ",
    "intercompartmental clearance and peripheral volume are DERIVED so that the disposition ",
    "exponents equal the printed alpha and beta exactly. The absorption rate constant was not ",
    "published and is DERIVED as the ka at which the model's Tmax equals the published 0.42 h; ",
    "the independently published Cmax (3.92 ug/mL) is then over-predicted by 13% (4.41 ug/mL). ",
    "Volumes and clearance are apparent (divided by the unknown intramuscular bioavailability), ",
    "so dose `depot` with F = 1. The output log_cfu is the predicted log10 CFU/mL of SS0061 after ",
    "24 h of ex vivo incubation (starting inoculum 10^5 CFU/mL) of a plasma sample drawn at the ",
    "current time. Mi 2021 fitted the inhibitory sigmoid Imax model ",
    "E = E0 - Imax * C^N / (C^N + EC50^N) (Methods 4.4; Table 4), where C is the ex vivo ",
    "AUC24h/MIC of the sample, i.e. the sample concentration times 24 h divided by the ex vivo ",
    "MIC of 0.125 ug/mL. The infected-group Table 4 targets drive the paper's proposed dose of ",
    "3.08 mg/kg. No between-animal variability or residual error was reported: there are no etas ",
    "and the residual SDs are FIXED at 0, so the model is for typical-value simulation."
  )
  reference <- paste(
    "Mi K, Li M, Sun L, Hou Y, Zhou K, Hao H, Pan Y, Liu Z, Xie C, Huang L. (2021).",
    "Determination of Susceptibility Breakpoint for Cefquinome against Streptococcus suis in Pigs.",
    "Antibiotics (Basel) 10(8):958. doi:10.3390/antibiotics10080958. PMCID: PMC8389024.",
    sep = " "
  )
  vignette <- "Mi_2021_cefquinome"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    depot = list(analyte = "cefquinome", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cefquinome", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cefquinome", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "pig (Streptococcus suis-infected)",
    n_subjects = 8L,
    n_studies = 1L,
    weight_range = "15 +/- 2 kg (mean +/- SD over all 16 pigs of the PK study)",
    disease_state = "Pigs (group B) inoculated intranasally with 3 mL of 1 x 10^8 CFU/mL S. suis SS0061 and dosed once streptococcosis signs appeared (high temperature, loss of appetite, fatigue, increased breathing rate, coughing, corneal flushing, joint swelling, central nervous system signs); the antibacterial effect was measured ex vivo",
    dose_range = "Single 2 mg/kg cefquinome sulfate by intramuscular injection into the posterior auricular muscle",
    design = "Sixteen pigs randomised to a healthy group (A, n = 8, sibling file) and an S. suis SS0061-infected group (B, n = 8, this file)",
    sampling = "Jugular-vein blood at 0, 0.08, 0.17, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 10, 12, 24, 36 and 48 h; plasma assayed by HPLC-UV at 265 nm (LOD 0.03 ug/mL, LOQ 0.08 ug/mL, linear 0.08-10 ug/mL)",
    organism = "Streptococcus suis strain SS0061 (highly virulent); cefquinome MIC 0.125 ug/mL in TSB and in pig plasma, MBC 0.125 ug/mL in vitro and 0.25 ug/mL ex vivo, MPC 0.4 ug/mL. MIC50 / MIC90 over 342 S. suis isolates 0.06 / 0.25 ug/mL",
    regions = "China (Huazhong Agricultural University, Wuhan)",
    notes = paste(
      "Ethics approval HZAUSW-2018-021 (Huazhong Agricultural University IACUC).",
      "Sex and breed were not reported. Table 3 and Table 4 values are means +/- SD of per-animal",
      "estimates (WinNonlin 5.2.1). Ex vivo assay: SS0061 in logarithmic phase diluted to",
      "10^5 CFU/mL and co-incubated for 24 h with plasma drawn after dosing; counts at 0, 3, 6, 9,",
      "12 and 24 h, detection limit 10 CFU/mL (Methods 4.2.2; Figure 4b)."
    )
  )

  ini({
    # =================================================================
    # Disposition -- Mi 2021 Table 3, infected column (two-compartment
    # model with first-order absorption, Results 2.4)
    # =================================================================
    # Clearance check: Dose / CL = 2 / 0.20277 = 9.86 h*ug/mL against the
    # printed AUC of 9.86 h*ug/mL.
    lcl <- log(0.20277)
    label("Apparent clearance CL/F (L/h/kg)") # Mi 2021 Table 3, infected, CL/F = 202.77 +/- 17.03 mL/kg/h
    # Vd/F is read as the central volume V1/F: it is smaller than both
    # the steady-state volume (0.37 L/kg) and the terminal-phase volume
    # CL/(F*beta) = 0.60 L/kg implied by the same table, so it can only
    # be the central volume of the two-compartment fit.
    lvc <- log(0.10)
    label("Apparent central volume of distribution V1/F (L/kg)") # Mi 2021 Table 3, infected, Vd/F = 0.10 +/- 0.02 L/kg
    # DERIVED (not printed): with k10 = CL/V1 = 2.027700 1/h, the printed
    # disposition exponents alpha = 4.54 and beta = 0.34 1/h fix
    # k21 = alpha * beta / k10 = 0.761257 1/h and
    # k12 = alpha + beta - k10 - k21 = 2.091043 1/h, so
    # Q = k12 * V1 = 0.209104 L/h/kg and Vp = Q / k21 = 0.274683 L/kg.
    # The model's exponents are then 4.54 and 0.34 1/h exactly
    # (t1/2alpha 0.153 h and t1/2beta 2.04 h, against the printed
    # 0.16 and 2.33 h; the printed beta and t1/2beta disagree with
    # each other, ln(2) / 0.34 = 2.04 h, and beta is used).
    lq <- log(0.209104)
    label("Apparent intercompartmental clearance Q/F (L/h/kg)") # DERIVED from Mi 2021 Table 3, infected: alpha = 4.54, beta = 0.34 1/h, CL/F and Vd/F
    lvp <- log(0.274683)
    label("Apparent peripheral volume of distribution Vp/F (L/kg)") # DERIVED from Mi 2021 Table 3, infected: alpha = 4.54, beta = 0.34 1/h, CL/F and Vd/F
    # =================================================================
    # Intramuscular absorption -- not published
    # =================================================================
    # DERIVED: ka is the value at which the two-compartment model with the
    # disposition above reaches its maximum at the Table 3 Tmax of
    # 0.42 h, giving ka = 1.575962 1/h. The independently published Cmax
    # (3.92 +/- 0.13 ug/mL) is then predicted at 4.41 ug/mL (+13%); the
    # ka that would instead reproduce Cmax (1.3076 1/h) moves Tmax to
    # 0.46 h. The Tmax anchor is used for both groups (see the healthy
    # sibling file for the rounding argument).
    lka <- log(1.575962)
    label("Intramuscular first-order absorption rate constant (1/h)") # DERIVED from Mi 2021 Table 3, infected, Tmax = 0.42 +/- 0.03 h, with the disposition above
    # =================================================================
    # Ex vivo antibacterial effect -- Mi 2021 Table 4, infected column
    # =================================================================
    # Methods 4.4: E = E0 - Imax * C^N / (C^N + EC50^N), E = change in
    # log10 CFU/mL over 24 h of ex vivo incubation, C = ex vivo
    # AUC24h/MIC. Check against Table 4's own targets: E = 0, -1 and -2
    # solve to C = 46.28, 47.58 and 49.30 h against the printed 46.00,
    # 47.59 and 49.66 h. Table 4 prints '-' for E = -3, which the curve
    # reaches only at its edge (C = 55.2 h; plateau e0 - imax = -3.08).
    e0 <- 2.92
    label("Change in S. suis count over 24 h in drug-free ex vivo plasma, e0 (log10 CFU/mL)") # Mi 2021 Table 4, infected, E0 = 2.92 +/- 0.47 Log CFU/mL
    limax <- log(6.00)
    label("Maximum reduction from e0, imax (log10 CFU/mL)") # Mi 2021 Table 4, infected, Imax = 6.00 +/- 0.25 Log CFU/mL
    lec50 <- log(46.38)
    label("Ex vivo AUC24h/MIC at half the maximum effect, ec50 (h)") # Mi 2021 Table 4, infected, EC50 = 46.38 +/- 4.48 h
    hill <- 24.81
    label("Hill coefficient of the ex vivo AUC24h/MIC effect curve (unitless)") # Mi 2021 Table 4, infected, N = 24.81 +/- 10.12
    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(0.125)
    label("Cefquinome MIC against S. suis SS0061 in pig plasma (ug/mL)") # Mi 2021 Results 2.2: MIC of cefquinome against SS0061 0.125 ug/mL both in vitro and ex vivo
    # Ex vivo starting inoculum, a design input.
    log10_cfu0 <- fixed(5)
    label("Starting S. suis density of the ex vivo incubation (log10 CFU/mL)") # Mi 2021 Methods 4.2.2: SS0061 diluted to 10^5 CFU/mL before co-incubation with plasma
    # =================================================================
    # Residual error -- not reported
    # =================================================================
    addSd <- fixed(0)
    label("Additive residual SD on plasma cefquinome; not reported (ug/mL)") # Mi 2021 reports only mean +/- SD of per-animal estimates
    addSd_log_cfu <- fixed(0)
    label("Additive residual SD on ex vivo log10 CFU/mL; not reported (log10 CFU/mL)") # Mi 2021 Table 4 gives parameter SDs only, no residual error
  })
  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka)
    imax <- exp(limax)
    ec50 <- exp(lec50)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # Ex vivo PK/PD index of a plasma sample drawn now: the sample is
    # incubated for 24 h at its fixed concentration, so its AUC24h is
    # Cc * 24 h. The floor at zero keeps a sub-atol integrator undershoot
    # of Cc from turning the non-integer power below into NaN.
    aucmic_exvivo <- max(Cc, 0) * 24 / mic
    dlog10cfu <- e0 - imax * aucmic_exvivo^hill / (aucmic_exvivo^hill + ec50^hill)
    # Predicted ex vivo count after 24 h of incubation of that sample.
    log_cfu <- log10_cfu0 + dlog10cfu

    Cc ~ add(addSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
