Xu_2021_danofloxacin_elf_pig <- function() {
  description <- paste(
    "Preclinical (pig, Duroc x Large White x Landrace crossbred). Two-compartment",
    "PK model with first-order absorption fitted directly to danofloxacin",
    "concentrations in PULMONARY EPITHELIAL LINING FLUID (PELF; urea-dilution",
    "corrected bronchoalveolar lavage) after a single 2.5 mg/kg intramuscular dose",
    "in healthy six-week-old pigs (Xu 2021), plus the paper's ex vivo PK/PD model.",
    "Xu 2021 fitted each animal's PELF profile in WinNonlin 5.2.1 as if PELF were",
    "the central compartment of an oral two-compartment model and reports the",
    "means of the individual estimates (Table 1, n = 6); the WinNonlin primary",
    "parameters (V/F and the micro-constants K01, K10, K12, K21) are packaged as",
    "typical values, so the central compartment here IS the PELF and its volume",
    "is an apparent PELF volume, not a physiological one. The model is dosed in",
    "mg/kg and returns Cc (PELF concentration) in ug/mL. Ex vivo PK/PD: PELF",
    "sampled at time t was incubated 24 h with G. parasuis H80, so the PK/PD",
    "index is AUIC = 24 * Cc / MIC (MIC in PELF 2 ug/mL), and the 24 h change in",
    "log10 CFU/mL follows the sigmoid model of Section 2.4.5, dlog10cfu = e0 -",
    "imax * AUIC^hill / (AUIC^hill + ec50^hill) with E0 = 3.62, PDmax = 8.67,",
    "EC50 = 15.24 h and gamma = 1.85 (Table 2). dlog10cfu is a derived output",
    "with no residual error. No between-animal variability or residual error was",
    "reported, so there are no etas and propSd is fixed at 0. Companion model:",
    "Xu_2021_danofloxacin_plasma_pig (the plasma fit of the same study)."
  )
  reference <- paste(
    "Xu Z, Huang A, Luo X, Zhang P, Huang L, Wang X, Mi K, Fang S, Huang X, Li J,",
    "Yuan Z, Hao H. (2021). Exploration of Clinical Breakpoint of Danofloxacin for",
    "Glaesserella parasuis in Plasma and in PELF. Antibiotics (Basel) 10(7):808.",
    "doi:10.3390/antibiotics10070808. PMID: 34356730. PMCID: PMC8300709.",
    "PK parameters: Table 1, PELF column. Sigmoid model: Section 2.4.5;",
    "parameters and ex vivo data: Table 2. MIC in PELF: Section 3.2.2.",
    "Observed mean concentrations: Supplementary Table S2 and Figure 3.",
    sep = " "
  )
  vignette <- "Xu_2021_danofloxacin_pig"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL (Cc, PELF); log10 CFU/mL (dlog10cfu)"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "danofloxacin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "danofloxacin", units = "mg/kg", specimen = "epithelial lining fluid", verified = TRUE),
    peripheral1 = list(analyte = "danofloxacin", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "pig (crossbred, Duroc x Large White x Landrace)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "six weeks old at purchase, acclimatised for 7 days before the study",
    weight_range = "20 +/- 2 kg",
    sex_female_pct = NA_real_,
    disease_state = "healthy",
    dose_range = "single 2.5 mg/kg body-weight intramuscular dose",
    regions = "China (Huazhong Agricultural University, Wuhan)",
    organism = "Glaesserella parasuis H80 (serotype 5, field isolate); danofloxacin MIC 4 ug/mL in broth and 2 ug/mL in PELF, MBC 8 and 4 ug/mL (Section 3.2.2)",
    sampling = "Bronchoalveolar lavage of the right middle lung lobe (50 mL saline) under atropine/propofol anaesthesia at 0, 0.5, 1, 1.5, 2, 4, 6, 8, 10, 12, 24, 36 and 48 h; not detected at 36 and 48 h (Table S2). PELF concentration = BAL concentration x plasma urea / BAL urea (Section 2.4.4).",
    bioanalysis = "HPLC-UV (280 nm); PELF LOD 0.01 ug/mL, LOQ 0.025 ug/mL, linear 0.025-2.5 ug/mL (Section 3.2.3).",
    notes = paste(
      "Section 2.4.3 states that twelve pigs were dosed; Table 1 and Table S2 report",
      "n = 6 for each matrix. Ex vivo time-kill: PELF samples incubated 24 h with",
      "G. parasuis H80; the 24 h change in log10 CFU/mL against AUIC is listed in",
      "Table 2 (limit of detection 10 CFU/mL). Danofloxacin fraction unbound 0.8974."
    )
  )

  ini({
    # Xu 2021 Table 1, PELF column: means of the six per-animal WinNonlin
    # two-compartment fits to PELF concentrations (per-kg apparent values).
    # 'Vd/F' is the WinNonlin primary central volume V/F (see the plasma
    # companion and the vignette).
    lka <- log(1.41)
    label("Absorption rate constant from the intramuscular site into PELF ka (1/h)") # Table 1, PELF, K01 = 1.41 +/- 0.50 1/h
    lvc <- log(0.43504)
    label("Apparent volume of the PELF (central) compartment V/F (L/kg)") # Table 1, PELF, Vd/F = 435.04 +/- 45.43 mL/kg
    lkel <- log(0.10)
    label("Elimination rate constant from the PELF (central) compartment kel (1/h)") # Table 1, PELF, K10 = 0.10 +/- 0.85 1/h
    lk12 <- log(0.17)
    label("PELF-to-peripheral distribution rate constant k12 (1/h)") # Table 1, PELF, K12 = 0.17 +/- 0.78 1/h
    lk21 <- log(0.02)
    label("Peripheral-to-PELF distribution rate constant k21 (1/h)") # Table 1, PELF, K21 = 0.02 +/- 0.18 1/h

    # Ex vivo sigmoid model, Section 2.4.5:
    #   E = E0 - PDmax * X^gamma / (X^gamma + EC50^gamma)
    # E is the signed 24 h change in log10 CFU/mL (positive = growth) and
    # X is the ex vivo AUIC = 24 h * PELF concentration / MIC.
    e0 <- 3.62
    label("24 h change in log10 CFU/mL in drug-free PELF E0 (log10 CFU/mL)") # Table 2, E0 = 3.62
    limax <- log(8.67)
    label("Maximal kill relative to E0, PDmax (log10 CFU/mL)") # Table 2, PDmax = 8.67
    lec50 <- log(15.24)
    label("Ex vivo AUIC giving half the maximal kill EC50 (h)") # Table 2, EC50 = 15.24
    hill <- 1.85
    label("Sigmoidicity of the AUIC-effect curve gamma (unitless)") # Table 2, gamma = 1.85

    mic <- fixed(2)
    label("Danofloxacin MIC against G. parasuis H80 in PELF (ug/mL)") # Section 3.2.2: MIC in PELF = 2 ug/mL

    propSd <- fixed(0)
    label("Proportional residual SD on PELF concentration (fraction); not reported") # Section 2.4.5 reports no error model
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    imax <- exp(limax)
    ec50 <- exp(lec50)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # PELF concentration: mg/kg / (L/kg) = mg/L = ug/mL
    Cc <- central / vc

    # Ex vivo PK/PD index of a PELF sample taken at time t and incubated
    # for 24 h at its fixed concentration (Table 2: AUIC = 24 * Cvivo / 2).
    auic <- 24 * Cc / mic

    # Signed 24 h change in log10 CFU/mL of that ex vivo incubation.
    dlog10cfu <- e0 - imax * auic^hill / (auic^hill + ec50^hill)

    Cc ~ prop(propSd)
  })
}
