vanOs_2024_lefamulin_pd <- function() {
  description <- paste0(
    "In vitro (methicillin-resistant Staphylococcus aureus, MRSA). Time-kill pharmacodynamic model of ",
    "lefamulin bacterial killing. A single bacterial population grows logistically towards a maximum ",
    "density and is killed by a sigmoidal Emax function of the applied (static) lefamulin concentration, ",
    "with the minimum inhibitory concentration (MIC) entering the EC50 through a power function so that ",
    "one model describes all isolates. Fitted jointly to static time-kill curves of six MRSA isolates ",
    "(lefamulin MICs 0.06-0.25 mg/L). Lefamulin was stable over the 24 h experiment (degradation rate ",
    "fixed to zero), so the drug concentration is held at the applied well concentration ",
    "CONC_LEFAMULIN_MGL. Companion models from the same paper: the in vitro ceftaroline model ",
    "(vanOs_2024_ceftaroline_pd), which shares the bacteria-related parameters, and the coupled ",
    "clinical lefamulin model (vanOs_2024_lefamulin_pkpd)."
  )
  reference <- paste0(
    "van Os W, Pham AD, Eberl S, Minichmayr IK, van Hasselt JGC, Zeitlinger M. Integrative model-based ",
    "comparison of target site-specific antimicrobial effects: a case study with ceftaroline and lefamulin. ",
    "Int J Antimicrob Agents. 2024;63(5):107148. doi:10.1016/j.ijantimicag.2024.107148. ",
    "Pharmacodynamic parameter estimates: Table 3, column Lefamulin (bacteria-related parameters CFUt0, ",
    "kg and Bmax are shared across both drugs). Strain MIC values: Table 2. Structural differential ",
    "equations are in the Supplementary material (Equations in vitro PD model)."
  )
  vignette <- "vanOs_2024_ceftaroline_lefamulin"
  units <- list(time = "h", dosing = "mg/L", concentration = "mg/L")

  paper_specific_compartments <- c("bacteria")

  compartmentData <- list(
    bacteria = list(analyte = "MRSA", units = "CFU/mL", specimen = "culture medium", verified = TRUE)
  )

  covariateData <- list(
    CONC_LEFAMULIN_MGL = list(
      description = paste0(
        "Applied (static) lefamulin concentration in the time-kill well, mg/L. Drives the sigmoidal Emax ",
        "kill function directly; lefamulin was stable over 24 h (degradation fixed to zero), so the ",
        "concentration is time-invariant. Exposures ranged 0.125-8x the isolate MIC plus a growth control."
      ),
      units = "mg/L",
      type = "continuous",
      source_name = "CONC_LEFAMULIN_MGL"
    ),
    MIC = list(
      description = paste0(
        "Minimum inhibitory concentration of lefamulin against the MRSA isolate (broth microdilution). ",
        "Enters the EC50 through a power function (EC50_eff = EC50 * MIC^gamma). The six study isolates ",
        "had lefamulin MICs of 0.06-0.25 mg/L (Table 2)."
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
      "lefamulin MICs 0.06-0.25 mg/L (Table 2), covering 92% of the lefamulin MIC values reported for ",
      "MRSA by EUCAST."
    ),
    model_system = paste0(
      "In vitro static time-kill experiments in cation-adjusted Mueller-Hinton broth at 37 degrees C, in ",
      "triplicate, inoculated at ~10^6 CFU/mL, with lefamulin at 0.125-8x MIC in two-fold steps plus a ",
      "growth control, sampled at 0, 2, 4, 6, 8, 10 and 24 h. The limit of detection was 50 CFU/mL; ",
      "observations below it were handled with the M3 method."
    ),
    regions = "Austria (Medical University of Vienna)",
    notes = paste0(
      "Estimated in NONMEM 7.4 (Laplacian with interaction), PsN 5.3.0 and Pirana 21.11.1. The ",
      "bacteria-related parameters (initial inoculum CFUt0, growth rate kg, maximum density Bmax) were ",
      "estimated jointly with the ceftaroline time-kill data and are shared with ",
      "vanOs_2024_ceftaroline_pd. No inter-individual variability was estimated; the only random ",
      "variability is the additive residual error on the log10 bacterial count."
    )
  )

  paper_specific_parameters <- c("pow_mic_ec50")

  ini({
    # ---- In vitro pharmacodynamic model (Table 3, Lefamulin) ---------------
    log10_cfu0 <- 5.87; label("Initial inoculum size CFUt0 (log10 CFU/mL)")      # Table 3: CFUt0 5.87, %RSE 0.3 (shared)
    kgrow <- 1.01; label("Bacterial growth rate constant kg (1/h)")               # Table 3: kg 1.01, %RSE 2.9 (shared)
    log10_cfumax <- 8.57; label("Maximum bacterial density Bmax (log10 CFU/mL)")  # Table 3: Bmax 8.57, %RSE 0.4 (shared)

    emax <- 1.19; label("Maximum drug effect rate constant Emax (1/h)")                            # Table 3 (Lefamulin): Emax 1.19, %RSE 2.4
    ec50 <- 0.308; label("Concentration at half-maximal effect at MIC 1 mg/L, EC50 (mg/L)")        # Table 3 (Lefamulin): EC50 0.308, %RSE 6.3
    hill <- 2.66; label("Hill coefficient in the drug-effect equation (unitless)")                 # Table 3 (Lefamulin): h 2.66, %RSE 4.5
    pow_mic_ec50 <- 0.712; label("Power exponent of the MIC-EC50 relationship (unitless)")                # Table 3 (Lefamulin): gamma 0.712, %RSE 3.9

    # Lefamulin was stable in vitro (Table 3: kdeg 0, fixed), so the applied
    # concentration CONC_LEFAMULIN_MGL is held constant and is not a state.

    addSd <- 0.389; label("Additive residual SD on the log10 bacterial count (log10 CFU/mL)") # Table 3 (Lefamulin): RUVadd 0.389, %RSE 2.3
  })

  model({
    eps <- 1e-30
    bmax <- 10^log10_cfumax
    ec_eff <- ec50 * MIC^pow_mic_ec50

    # Static applied concentration drives the sigmoidal Emax kill.
    kkill <- emax * CONC_LEFAMULIN_MGL^hill / (ec_eff^hill + CONC_LEFAMULIN_MGL^hill)

    d/dt(bacteria) <- kgrow * (1 - bacteria / bmax) * bacteria - kkill * bacteria
    bacteria(0) <- 10^log10_cfu0

    log_cfu <- log10(max(bacteria, eps))
    log_cfu ~ add(addSd)
  })
}
