vanOs_2024_ceftaroline_pd <- function() {
  description <- paste0(
    "In vitro (methicillin-resistant Staphylococcus aureus, MRSA). Time-kill pharmacodynamic model of ",
    "ceftaroline bacterial killing. A single bacterial population grows logistically towards a maximum ",
    "density and is killed by a sigmoidal Emax function of the ceftaroline concentration, with the ",
    "minimum inhibitory concentration (MIC) entering the EC50 through a power function. A ",
    "concentration-driven adaptive-resistance compartment empirically captures the regrowth observed ",
    "under ceftaroline, and the applied well concentration decays by a fitted zero-order degradation ",
    "rate over the experiment. Fitted jointly to static time-kill curves of six MRSA isolates ",
    "(ceftaroline MICs 0.25-2 mg/L). Companion models from the same paper: the in vitro lefamulin ",
    "model (vanOs_2024_lefamulin_pd), which shares the bacteria-related parameters, and the coupled ",
    "clinical lefamulin model (vanOs_2024_lefamulin_pkpd). The analogous coupled clinical ceftaroline ",
    "model is not packaged: its target-site pharmacokinetics are adopted from Helfer et al. 2022 ",
    "(doi:10.1128/aac.00741-22), which is not yet on disk."
  )
  reference <- paste0(
    "van Os W, Pham AD, Eberl S, Minichmayr IK, van Hasselt JGC, Zeitlinger M. Integrative model-based ",
    "comparison of target site-specific antimicrobial effects: a case study with ceftaroline and lefamulin. ",
    "Int J Antimicrob Agents. 2024;63(5):107148. doi:10.1016/j.ijantimicag.2024.107148. ",
    "Pharmacodynamic parameter estimates: Table 3, column Ceftaroline (bacteria-related parameters CFUt0, ",
    "kg and Bmax are shared across both drugs). Strain MIC values: Table 2. Structural differential ",
    "equations are in the Supplementary material (Equations in vitro PD model). The zero-order ",
    "degradation rate was estimated from the ceftaroline stability data of Das S et al., reported in ",
    "the main text (Methods section 2.5)."
  )
  vignette <- "vanOs_2024_ceftaroline_lefamulin"
  units <- list(time = "h", dosing = "mg/L", concentration = "mg/L")

  paper_specific_compartments <- c("drug", "resistance", "bacteria")
  paper_specific_parameters <- c("armax", "pow_mic_ec50")

  compartmentData <- list(
    drug = list(analyte = "ceftaroline", units = "mg/L", specimen = "culture medium", verified = TRUE),
    resistance = list(
      analyte = "adaptive-resistance fraction",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    bacteria = list(analyte = "MRSA", units = "CFU/mL", specimen = "culture medium", verified = TRUE)
  )

  covariateData <- list(
    CONC_CEFTAROLINE_MGL = list(
      description = paste0(
        "Applied (initial) ceftaroline concentration in the time-kill well, mg/L. Sets the drug-state ",
        "initial condition and the constant zero-order degradation rate dC/dt = kdeg * CONC, so the ",
        "concentration declines linearly over the experiment. Exposures ranged 0.125-8x the isolate MIC ",
        "plus a growth control."
      ),
      units = "mg/L",
      type = "continuous",
      source_name = "CONC_CEFTAROLINE_MGL"
    ),
    MIC = list(
      description = paste0(
        "Minimum inhibitory concentration of ceftaroline against the MRSA isolate (broth microdilution). ",
        "Enters the EC50 through a power function (EC50_eff = EC50 * MIC^gamma). The six study isolates ",
        "had ceftaroline MICs of 0.25-2 mg/L (Table 2)."
      ),
      units = "mg/L",
      type = "continuous",
      source_name = "MIC"
    )
  )

  population <- list(
    species = "in vitro (MRSA)",
    n_subjects = 6L,
    n_studies = 1L,
    strain = paste0(
      "Six MRSA isolates (ATCC 33592, DSM 23622 and four clinical soft-tissue-infection strains) with ",
      "ceftaroline MICs 0.25-2 mg/L (Table 2), covering 93% of the ceftaroline MIC values reported for ",
      "MRSA by EUCAST."
    ),
    model_system = paste0(
      "In vitro static time-kill experiments in cation-adjusted Mueller-Hinton broth at 37 degrees C, in ",
      "triplicate, inoculated at ~10^6 CFU/mL, with ceftaroline at 0.125-8x MIC in two-fold steps plus a ",
      "growth control, sampled at 0, 2, 4, 6, 8, 10 and 24 h. The limit of detection was 50 CFU/mL; ",
      "observations below it were handled with the M3 method."
    ),
    regions = "Austria (Medical University of Vienna)",
    notes = paste0(
      "Estimated in NONMEM 7.4 (Laplacian with interaction), PsN 5.3.0 and Pirana 21.11.1. The ",
      "bacteria-related parameters (initial inoculum CFUt0, growth rate kg, maximum density Bmax) were ",
      "estimated jointly with the lefamulin time-kill data and are shared with vanOs_2024_lefamulin_pd. ",
      "Regrowth under ceftaroline is described by a concentration-driven adaptive-resistance compartment ",
      "that reduces the kill rate up to a maximum fraction ARmax; an alternative EC50-increasing ",
      "resistance function fitted worse (delta-AIC 103). No inter-individual variability was estimated; ",
      "the only random variability is the additive residual error on the log10 bacterial count."
    )
  )

  ini({
    # ---- In vitro pharmacodynamic model (Table 3, Ceftaroline) -------------
    log10_cfu0 <- 5.87; label("Initial inoculum size CFUt0 (log10 CFU/mL)")      # Table 3: CFUt0 5.87, %RSE 0.3 (shared)
    kgrow <- 1.01; label("Bacterial growth rate constant kg (1/h)")               # Table 3: kg 1.01, %RSE 2.9 (shared)
    log10_cfumax <- 8.57; label("Maximum bacterial density Bmax (log10 CFU/mL)")  # Table 3: Bmax 8.57, %RSE 0.4 (shared)

    emax <- 2.37; label("Maximum drug effect rate constant Emax (1/h)")                            # Table 3 (Ceftaroline): Emax 2.37, %RSE 4.1
    ec50 <- 0.549; label("Concentration at half-maximal effect at MIC 1 mg/L, EC50 (mg/L)")        # Table 3 (Ceftaroline): EC50 0.549, %RSE 3.2
    hill <- 1.76; label("Hill coefficient in the drug-effect equation (unitless)")                 # Table 3 (Ceftaroline): h 1.76, %RSE 5.4
    pow_mic_ec50 <- 0.841; label("Power exponent of the MIC-EC50 relationship (unitless)")                # Table 3 (Ceftaroline): gamma 0.841, %RSE 2.9

    k_resistance_on <- 0.108; label("Rate constant of adaptive-resistance development kAR (L/(mg*h))")         # Table 3 (Ceftaroline): kAR 0.108, %RSE 18.2
    armax <- 0.44; label("Maximum fractional reduction in drug effect from adaptive resistance ARmax (fraction)") # Table 3 (Ceftaroline): ARmax 0.44, %RSE 5.3
    kdeg <- -0.012; label("Zero-order in vitro drug degradation rate kdeg (1/h)")                  # Table 3 (Ceftaroline): kdeg -0.012, %RSE 5.4

    addSd <- 0.605; label("Additive residual SD on the log10 bacterial count (log10 CFU/mL)") # Table 3 (Ceftaroline): RUVadd 0.605, %RSE 2.3
  })

  model({
    eps <- 1e-30
    bmax <- 10^log10_cfumax
    ec_eff <- ec50 * MIC^pow_mic_ec50

    # Applied concentration decays by a constant zero-order rate kdeg*CONC
    # (Supplement: dC/dt = kdeg*CONC with CONC the initial well concentration).
    d/dt(drug) <- kdeg * CONC_CEFTAROLINE_MGL
    drug(0) <- CONC_CEFTAROLINE_MGL

    # Concentration-driven adaptive resistance (Supplement: dAR/dt = kAR*C*(1-AR/ARmax)).
    d/dt(resistance) <- k_resistance_on * drug * (1 - resistance / armax)
    resistance(0) <- 0

    kkill <- emax * drug^hill / (ec_eff^hill + drug^hill)

    d/dt(bacteria) <- kgrow * (1 - bacteria / bmax) * bacteria - kkill * (1 - resistance) * bacteria
    bacteria(0) <- 10^log10_cfu0

    log_cfu <- log10(max(bacteria, eps))
    log_cfu ~ add(addSd)
  })
}
