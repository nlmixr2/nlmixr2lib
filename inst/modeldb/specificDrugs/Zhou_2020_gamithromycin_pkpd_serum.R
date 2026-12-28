Zhou_2020_gamithromycin_pkpd_serum <- function() {
  description <- paste0(
    "Ex vivo (piglet serum). Sigmoid Emax PK/PD-integration model for the antibacterial effect of ",
    "gamithromycin against Haemophilus parasuis LM15 (serotype 5) incubated for 24 h in SERUM ",
    "sampled from healthy crossbred piglets 0-96 h after a single 6 mg/kg intramuscular dose. ",
    "Zhou 2020 equation (Methods, In vitro and ex vivo antimicrobial activities and PK/PD ",
    "modeling): E = E0 + (Emax - E0) * C^N / (EC50^N + C^N), where E is the SIGNED change in ",
    "log10 CFU/mL over the 24 h incubation (positive = net growth, negative = net kill) and C is ",
    "the PK/PD index AUC24h/MIC (h). Parameters are the means of the six per-piglet fits in Zhou ",
    "2020 Table 3: e0 = 0.91, emax = -4.68 log10 CFU/mL, EC50 = 24.3 h, N = 4.37. The index is ",
    "formed in model() as AUC_GAMITHROMYCIN / mic with the strain LM15 serum MIC of 0.031 mg/L; ",
    "each ex vivo serum sample holds one fixed concentration C for 24 h, so ",
    "AUC_GAMITHROMYCIN = 24 * C. The bacterial density (CFU/mL) is integrated as ",
    "d/dt(bacteria) = ln(10) * (E / 24) * bacteria so log10(bacteria) changes by exactly E over ",
    "each 24 h window. No PK component: Zhou 2020 analysed the serum concentrations ",
    "non-compartmentally (WinNonlin 5.2.1), so exposure enters as the covariate ",
    "AUC_GAMITHROMYCIN. Neither between-animal variability nor a residual error was reported, so ",
    "there are no etas and addSd is fixed at 0."
  )
  reference <- paste(
    "Zhou Y-F, Bu M-X, Liu P, Sun J, Liu Y-H, Liao X-P.",
    "Epidemiological and PK/PD cutoff values determination and PK/PD-based dose assessment of",
    "gamithromycin against Haemophilus parasuis in piglets.",
    "BMC Vet Res. 2020;16:81. doi:10.1186/s12917-020-02300-y. PMID: 32138735. PMCID: PMC7059257.",
    "Model equation from Methods (In vitro and ex vivo antimicrobial activities and PK/PD",
    "modeling); parameter values from Table 3; serum MIC of strain LM15 from Results (In vitro",
    "susceptibility testing) and the Figure 4 caption; inoculum from Methods.",
    sep = " "
  )
  vignette <- "Zhou_2020_gamithromycin"

  units <- list(
    time = "h",
    dosing = "mg*h/L (gamithromycin serum AUC over a 24 h window, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_GAMITHROMYCIN")

  compartmentData <- list(
    bacteria = list(
      analyte = "Haemophilus parasuis strain LM15 (serotype 5)",
      units = "CFU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_GAMITHROMYCIN = list(
      description = "Gamithromycin serum area under the concentration-time curve over a 24 h exposure window (AUC24h); in the ex vivo design this is the static sample concentration times 24 h",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Zhou 2020 drives its sigmoid Emax model with C = AUC24h/MIC (h), 'calculated at each ",
        "gamithromycin concentration tested'. Each ex vivo serum sample holds one fixed ",
        "gamithromycin concentration C (mg/L) for the 24 h incubation, so AUC24h = 24 * C. With the ",
        "LM15 serum MIC of 0.031 mg/L this reproduces the Figure 5 x-axis clusters from the Figure 4b ",
        "mean sample concentrations (0.485 mg/L at 2 h -> 375 h; 0.058 mg/L at 24 h -> 44.9 h; ",
        "0.007 mg/L at 96 h -> 5.4 h). Set to 0 for drug-free control serum so the sigmoid term ",
        "vanishes and the predicted 24 h change equals e0."
      ),
      source_name = "AUC24h (numerator of the PK/PD index AUC24h/MIC, Zhou 2020 Methods, Table 3 and Figure 5)"
    )
  )

  population <- list(
    species = "ex vivo (serum from crossbred piglets) challenged with Haemophilus parasuis",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "about 1.5-2.0 months",
    weight_range = "14.5-18.6 kg",
    sex_female_pct = 0,
    disease_state = "Healthy castrated Duroc x Landrace x Yorkshire piglets (serum donors)",
    dose_range = "Single intramuscular dose of gamithromycin (Zactran) 6.0 mg/kg in the serum donors",
    regions = "China (South China Agricultural University, Guangzhou)",
    organism = "Haemophilus parasuis LM15 (serotype 5); gamithromycin MIC 0.031 mg/L in porcine serum and 0.25 mg/L in HTM broth",
    notes = paste0(
      "Three-period Latin-square crossover of IV, IM and SC 6.0 mg/kg in the same six piglets; ",
      "only serum taken 0-96 h after the IM dose was used for the ex vivo time-kill curves (Figure ",
      "4b). Inoculum about 10^6 CFU/mL, viable counts at 1, 3, 6, 9, 12 and 24 h, limit of ",
      "detection 40 CFU/mL. The sigmoid Emax model was fitted per piglet in WinNonlin; Table 3 ",
      "reports the mean (SD, range) of the six fits and of the six per-piglet targets: ",
      "AUC24h/MIC = 15.8 h (bacteriostatic, E = 0), 30.3 h (bactericidal, E = -3) and 41.2 h ",
      "(eradication, E = -4). Serum NCA after 6 mg/kg IM (Table 1): Cmax 0.99 mg/L, Tmax 0.36 h, ",
      "AUC0-inf 6.63 mg*h/L, terminal half-life 29.4 h."
    )
  )

  ini({
    # Zhou 2020 equation (Methods): E = E0 + (Emax - E0) * C^N / (EC50^N + C^N).
    # E0 is the drug-free 24 h change and Emax the effect approached at
    # saturating exposure (Table 3 also prints Emax - E0 = -5.59), so the
    # paper's roles coincide with the canonical e0 / emax and model() writes
    # the same equation. e0 and emax are signed, so they stay on the natural
    # scale. WinNonlin estimated N on the natural scale, so it is bare hill.
    e0 <- 0.91
    label("Change in H. parasuis count over 24 h in drug-free serum (log10 CFU/mL)") # Zhou 2020 Table 3, 'E0 (log cfu/mL)' = 0.91 +/- 0.13
    emax <- -4.68
    label("Maximal change in H. parasuis count over 24 h; negative = reduction (log10 CFU/mL)") # Zhou 2020 Table 3, 'Emax (log cfu/mL)' = -4.68 +/- 0.06
    lec50 <- log(24.3)
    label("AUC24h/MIC producing half the maximal effect EC50 (h)") # Zhou 2020 Table 3, 'EC50 (h)' = 24.3 +/- 3.88
    hill <- 4.37
    label("Hill coefficient N, steepness of the AUC24h/MIC effect curve (unitless)") # Zhou 2020 Table 3, 'Slope (N)' = 4.37 +/- 2.12

    # Measured property of the challenge strain, not an estimate. The serum
    # MIC, not the HTM broth MIC of 0.25 mg/L, is the index denominator: it is
    # the MIC printed beside the ex vivo curves, and 24 * C / 0.031 reproduces
    # the Figure 5 x-axis clusters.
    mic <- fixed(0.031)
    label("Gamithromycin MIC against H. parasuis LM15 in porcine serum (mg/L)") # Zhou 2020 Results (In vitro susceptibility testing) and Figure 4 caption: LM15 MIC 0.031 mg/L in serum

    # Experimental design input, not an estimate. The 24 h change E does not
    # depend on it.
    log10_cfu0 <- fixed(6)
    label("log10 starting bacterial density in the ex vivo incubation (log10 CFU/mL)") # Zhou 2020 Methods: ex vivo time-kill curves 'using a 10^6 cfu/mL inoculum'

    # No residual SD is reported for the PK/PD-integration fit.
    addSd <- fixed(0)
    label("Additive residual SD; not reported in Zhou 2020 (log10 CFU/mL)") # Zhou 2020 reports R^2 = 0.97 only (Results)
  })

  model({
    ec50 <- exp(lec50)

    # PK/PD index AUC24h/MIC (h)
    aucmic <- AUC_GAMITHROMYCIN / mic

    # Zhou 2020 sigmoid Emax equation; signed 24 h change in log10 CFU/mL.
    effect <- e0 + (emax - e0) * aucmic^hill / (ec50^hill + aucmic^hill)

    # Spread the 24 h change uniformly so log10(bacteria) moves by exactly
    # `effect` over each 24 h window:
    #   d(log10 N)/dt = effect / 24  =>  dN/dt = ln(10) * (effect / 24) * N
    d/dt(bacteria) <- log(10) * (effect / 24) * bacteria
    bacteria(0) <- 10^log10_cfu0

    # log10 CFU/mL with a 1 CFU/mL floor so the log stays finite.
    log_cfu <- log10(bacteria + 1)
    log_cfu ~ add(addSd)
  })
}
