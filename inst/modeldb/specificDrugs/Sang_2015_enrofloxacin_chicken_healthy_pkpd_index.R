Sang_2015_enrofloxacin_chicken_healthy_pkpd_index <- function() {
  description <- paste0(
    "Preclinical (chicken, KeBao broiler, healthy). ",
    "Ex vivo inhibitory sigmoid Emax PK/PD-integration model for the antibacterial effect of oral ",
    "enrofloxacin against Escherichia coli O2:K88 (strain Anhui 112) in intestinal contents collected ",
    "from HEALTHY broilers after a single 10 mg/kg oral dose (Sang 2015 Table 4, 'Healthy' column). ",
    "The effect E is the signed change in log10 CFU/mL over a 24 h ex vivo incubation, driven by the ",
    "PK/PD index AUC24h/MIC of the summed enrofloxacin + ciprofloxacin exposure: ",
    "E = e0 - (e0 - emax) * idx^N / (idx^N + EC50^N), with e0 = +2.35 (drug-free 24 h growth), ",
    "emax = -5.62 (maximal kill), EC50 = 348.51 h and N = 2.85. Sang 2015 labels these two plateaus ",
    "the other way round ('Emax' = 2.35, 'E0' = -5.62); its printed equation and Figure 5 fix the ",
    "roles. Exposure enters as an AUC over 24 h (covariate AUC_ENRO, enrofloxacin + ciprofloxacin; for ",
    "an ex vivo sample, 24 h times the sample concentration) divided by the MIC of the challenge strain ",
    "(0.25 ug/mL in broth and in intestinal contents). The bacterial density is integrated as ",
    "d/dt(bact) = ln(10) * (E / 24) * bact so log10(bact) changes by exactly E over each 24 h window. ",
    "There is no PK component; the intestinal-content PK fits are packaged separately ",
    "(Sang_2015_enrofloxacin_totalFluoroquinolone_chicken_healthy and siblings). No between-animal ",
    "variability or residual error was reported, so the model has no etas and addSd is fixed at 0."
  )
  reference <- paste(
    "Sang K, Hao H, Huang L, Wang X, Yuan Z. (2015).",
    "Pharmacokinetic-Pharmacodynamic Modeling of Enrofloxacin Against Escherichia coli in Broilers.",
    "Frontiers in Veterinary Science 2:80. doi:10.3389/fvets.2015.00080.",
    sep = " "
  )
  vignette <- "Sang_2015_enrofloxacin_chicken"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (enrofloxacin + ciprofloxacin AUC over 24 h, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_ENRO")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Escherichia coli O2:K88 strain Anhui 112",
      units = "CFU/mL",
      specimen = "faeces",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_ENRO = list(
      description = "Enrofloxacin + ciprofloxacin area under the intestinal-content concentration-time curve over 24 h (AUC24h)",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Sang 2015 used the SUM of enrofloxacin and its active metabolite ciprofloxacin for the PK/PD ",
        "integration (Abstract and Discussion), so this column carries the summed exposure, not the ",
        "parent alone. Divided by the model's mic parameter (0.25 ug/mL) to form the PK/PD index ",
        "AUC24h/MIC (h) that drives the sigmoid. For an ex vivo incubation of an intestinal-content ",
        "sample, the exposure over the 24 h incubation is 24 h times the sample's summed concentration: ",
        "this reproduces Figure 5A (healthy 12 h sample, about 5.3 ug/mL in Figure 3A -> index 509 h -> predicted ",
        "E -3.6 vs observed about -3.6; 24 h sample, about 1.6 ug/mL -> predicted E +1.6 vs observed ",
        "about +1.4). The in vivo AUC after a single 10 mg/kg oral dose is 228.97 h*ug/mL ",
        "(Table 2, 'Healthy model ENR + CIP'). Set to 0 for the drug-free control so the sigmoid term ",
        "vanishes and the predicted 24 h change equals e0."
      ),
      source_name = "AUC ex vivo (Sang 2015 Methods 'PK and PD Integration and Modeling' and 'Dosage Regiment'; Table 4 rows 'AUC24/MIC for ...')"
    )
  )

  population <- list(
    species = "chicken (KeBao broiler)",
    n_subjects = 80L,
    n_studies = 1L,
    age_range = "30 days at arrival, dosed after a 7-day acclimatisation",
    weight_range = "0.9-1.2 kg",
    sex_female_pct = 50,
    disease_state = "Healthy (not inoculated)",
    dose_range = "10 mg/kg enrofloxacin as a single oral dose",
    organism = paste(
      "Escherichia coli Anhui 112 (serotype O2:K88), the most virulent of 13 O/K-serotyped",
      "clinical isolates in a mouse pathogenicity screen (Table 1); enrofloxacin MIC 0.25 ug/mL",
      "and MBC 0.5 ug/mL in both Mueller-Hinton broth and intestinal contents; MPC 7 ug/mL",
      "(Table 3)"
    ),
    system = paste(
      "Ex vivo time-kill assay in intestinal contents collected at 0.25-48 h after dosing,",
      "inoculated at about 10^5.6 CFU/mL and counted at 1, 2, 4, 8, 12 and 24 h of incubation",
      "(Figure 5A); limit of detection 10 CFU/mL"
    ),
    regions = "China (Huazhong Agricultural University, Wuhan, Hubei)",
    notes = paste(
      "The infected-broiler fit is packaged separately as",
      "Sang_2015_enrofloxacin_chicken_infected_pkpd_index. Sang 2015 Table 4 prints the",
      "inverted index targets 258.73 h (E = 0), 451.35 h (E = -3) and 567.39 h (E = -4)."
    )
  )

  ini({
    # ===============================================================
    # Sang 2015 Table 4 -- inhibitory sigmoid Emax PK/PD integration,
    # 'Healthy' column
    # ===============================================================
    # Sang 2015 prints 'Emax' = 2.35 and 'E0' = -5.62 with the equation
    #   E = Emax - (Emax - E0) * C^N / (C^N + EC50^N),
    # so its 'Emax' is the zero-exposure value (the drug-free control
    # grew by about 2.4 log10 over 24 h in Figure 5A) and its 'E0' is the
    # high-exposure plateau. This file uses canonical roles:
    #   e0   <- Sang 2015 'Emax' = +2.35 (effect at zero exposure)
    #   emax <- Sang 2015 'E0'   = -5.62 (maximal drug effect)
    # Only the labels move; Table 4's 'Emax - E0' = 7.97 is e0 - emax.
    e0 <- 2.35
    label("Change in E. coli count over 24 h in drug-free intestinal contents (log10 CFU/mL)") # Sang 2015 Table 4, Healthy, 'Emax' = 2.35 log10 CFU/mL
    emax <- -5.62
    label("Maximal change in E. coli count over 24 h; negative = kill (log10 CFU/mL)") # Sang 2015 Table 4, Healthy, 'E0' = -5.62 log10 CFU/mL
    lec50 <- log(348.51)
    label("AUC24h/MIC producing half the maximal effect EC50 (h)") # Sang 2015 Table 4, Healthy, 'EC50' = 348.51 h
    lhill <- log(2.85)
    label("Hill coefficient N, steepness of the AUC24h/MIC effect curve (unitless)") # Sang 2015 Table 4, Healthy, 'Slope (N)' = 2.85

    # ===============================================================
    # Minimum inhibitory concentration (index denominator)
    # ===============================================================
    # Measured property of the challenge strain ('MIC tested' in the
    # dosage equation), identical in MH broth and intestinal contents.
    # The clinical MIC50 of 0.5 ug/mL is the in vivo target MIC of the
    # dosage equation, not the ex vivo denominator. Change mic to apply
    # the model to an isolate of different susceptibility.
    mic <- fixed(0.25)
    label("Enrofloxacin MIC against E. coli Anhui 112 in broth and intestinal contents (ug/mL)") # Sang 2015 Table 3, ENR 'MIC (ug/mL) Broths and intestinal' = 0.25

    # ===============================================================
    # Starting bacterial density (experimental design input)
    # ===============================================================
    # Not printed; digitised from the common t = 0 point of every curve in
    # Figure 5A. It equals -emax to the digitisation precision: the
    # maximal-kill plateau corresponds to driving the count to 1 CFU/mL.
    log10_cfu0 <- fixed(5.6)
    label("log10 starting E. coli density in the ex vivo incubation (log10 CFU/mL)") # Sang 2015 Figure 5A, t = 0 point, digitised by the maintainers (5.6)

    # ===============================================================
    # Residual error
    # ===============================================================
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Sang 2015 (unitless)") # Sang 2015 reports no residual error for the sigmoid fit
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC24h/MIC (h), as tabulated in Sang 2015 Table 4 (no
    # division by 24 h).
    idx <- AUC_ENRO / mic

    # Inhibitory sigmoid Emax equation with canonical roles (see ini()).
    # eff_log10 is the signed change in log10 CFU/mL accrued over a 24 h
    # incubation: e0 at zero exposure, emax at saturating exposure.
    eff_log10 <- e0 - (e0 - emax) * idx^hill / (idx^hill + ec50^hill)

    # Sang 2015 fitted the 0-to-24 h difference only. Spreading it
    # uniformly across the window makes log10(bact) change by exactly
    # eff_log10 over 24 h:
    #   d(log10 N)/dt = eff_log10 / 24  =>  dN/dt = ln(10) * (eff_log10 / 24) * N
    d/dt(bact) <- log(10) * (eff_log10 / 24) * bact
    bact(0) <- 10^log10_cfu0

    # log10 CFU/mL with a 1-CFU/mL floor so the log stays finite near the
    # maximal-kill plateau.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
