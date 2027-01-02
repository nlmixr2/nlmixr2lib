Mead_2025_florfenicol_Apleuropneumoniae <- function() {
  description <- paste0(
    "In vitro (porcine field isolates of Actinobacillus pleuropneumoniae). ",
    "Semi-mechanistic time-kill PD model of florfenicol against five pig-pneumonia field ",
    "isolates of A. pleuropneumoniae, adapted from Nielsen and Friberg (2013) as drawn in ",
    "Mead 2025 Figure 1. The bacterial system has two states: a growing drug-susceptible ",
    "population (bact_susceptible, paper S) and a non-growing, drug-insusceptible population ",
    "(bact_resting, paper P). Bacteria grow in the susceptible state at first-order rate ",
    "kgrowth, die in both states at a fixed natural death rate kdeath = 0.179 1/h, and ",
    "transfer irreversibly from susceptible to resting at rate kSP = (kgrowth - kdeath) * ",
    "(S + P) / Bmax, so the total population plateaus at Bmax at stationary phase. Florfenicol ",
    "adds a sigmoidal Emax killing rate kdrug = Emax * C^gamma / (EC50^gamma + C^gamma) to the ",
    "natural death rate on the susceptible population only (paper Equation 5); C is the static ",
    "in vitro florfenicol concentration CONC_FLORFENICOL_MGL (no degradation over 24 h). Growth ",
    "parameters (kgrowth, Bmax) and the drug Emax are shared across isolates; the EC50 is ",
    "estimated per isolate (coded as an additive difference from reference isolate APP_7) and ",
    "selected by the BACT strain indicator; a random effect was placed on gamma. The variance of ",
    "that random effect and the residual error magnitude are not reported, so etalhill and addSd ",
    "are fixed at 0 for typical-value simulation (see the vignette Assumptions and deviations). ",
    "IMPORTANT: the Mead 2025 supplement prints the inter-state transfer with reverse terms ",
    "(+kSP*P in dS/dt and -kSP*P in dP/dt); this file follows the IRREVERSIBLE transfer of ",
    "Figure 1 ('irreversible transfer rate to a non-growing state') and the cited ",
    "Nielsen-Friberg model, which is the form that reproduces the stated stationary plateau at ",
    "Bmax (see the vignette Errata). Siblings from the same paper: ",
    "Mead_2025_florfenicol_Pmultocida, Mead_2025_florfenicol_Gparasuis."
  )
  reference <- paste(
    "Mead A, Hughes A, Azzariti S, Toutain PL, Pelligand L.",
    "Phenotype-Specific Semi-Mechanistic Modelling of Florfenicol Time-Kill Curves in",
    "G. Parasuis Compared to Other Respiratory Pathogens.",
    "J Vet Pharmacol Ther. 2025;48(4):318-339. doi:10.1111/jvp.13500. PMCID: PMC12257270.",
    "Model equations: Appendix B (Semi-Mechanistic Model Description) and Figure 1.",
    "Parameter estimates: Table 2 (A. pleuropneumoniae).",
    "PD structure adapted from Nielsen EI, Friberg LE. Pharmacol Rev. 2013;65(3):1053-1090.",
    "doi:10.1124/pr.111.005769.",
    sep = " "
  )
  vignette <- "Mead_2025_florfenicol"

  units <- list(
    time = "h",
    dosing = "mg/L (static in vitro florfenicol concentration, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: total bacterial density)"
  )

  depends <- c("CONC_FLORFENICOL_MGL", "BACT")

  # Two bacterial-state compartments (growing susceptible vs non-growing
  # resting); there is no subject-level drug PK (florfenicol enters as a static
  # covariate), so these are paper-specific, not classical PK compartments.
  compartmentData <- list(
    bact_susceptible = list(
      analyte = "Actinobacillus pleuropneumoniae, growing drug-susceptible subpopulation (S)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_resting = list(
      analyte = "Actinobacillus pleuropneumoniae, non-growing drug-insusceptible subpopulation (P)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c("bact_susceptible", "bact_resting")

  covariateData <- list(
    CONC_FLORFENICOL_MGL = list(
      description = paste0(
        "Static (time-invariant) florfenicol concentration in the time-kill flask. Drives the ",
        "sigmoidal Emax killing rate kdrug on the susceptible bacterial population. In the ",
        "Mead 2025 assays each well held a fixed multiple of the isolate MIC (0, 0.25, 0.5, ",
        "0.75, 1, 1.5, 2, 3, 4, 6, 8 or 16 x MIC); florfenicol was assumed static with no ",
        "degradation over 24 h. Set to 0 for drug-free growth controls so kdrug vanishes."
      ),
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      source_name = "C (Mead 2025 Appendix B, Equation 4)"
    ),
    BACT = list(
      description = paste0(
        "Bacterial strain indicator selecting the isolate-specific EC50. Mead 2025 Table 2 ",
        "estimates one EC50 per A. pleuropneumoniae isolate (coded as an additive difference ",
        "from reference isolate APP_7); kgrowth, Bmax, Emax and gamma are shared across isolates."
      ),
      units = "(categorical)",
      type = "categorical",
      reference_category = "7 = APP_7 (reference isolate; its EC50 is the typical value)",
      notes = paste0(
        "Levels are the A. pleuropneumoniae isolate numbers: 6 = APP_6, 7 = APP_7 (reference), ",
        "8 = APP_8, 9 = APP_9, 10 = APP_10. Each level selects the Table 2 EC50 for that isolate."
      ),
      source_name = "Isolate identification number (Mead 2025 Table 1/Table 2)"
    )
  )

  population <- list(
    species = "in vitro (porcine field isolates of Actinobacillus pleuropneumoniae)",
    n_subjects = 5L,
    n_studies = 1L,
    organism = paste0(
      "Five field isolates of Actinobacillus pleuropneumoniae (APP_6, APP_7, APP_8, APP_9, ",
      "APP_10) from incidences of porcine disease (ECO Animal Health Ltd., 2019-2022); all ",
      "susceptible (MIC 0.45-0.60 mg/L by 5-overlapping dilution, below the EUCAST ECOFF of ",
      "1 mg/L). No florfenicol resistance genes (floR, cfr, fexA, fexB) detected."
    ),
    system = paste0(
      "Static-concentration time-kill assay in MH-F broth: target inoculum 5 x 10^5 CFU/mL, ",
      "florfenicol at 0-16 x MIC, sampled at 0, 1, 2, 4, 8, 12 and 24 h; limit of quantification ",
      "50 CFU/mL (20.6% of counts BLQ, handled by the M3 likelihood method). The representative ",
      "wild-type APP_7 was run in triplicate; the other isolates once. Fitted in Phoenix NLME ",
      "8.3; bootstrap n = 50."
    ),
    disease_state = "in vitro; isolates from pig (porcine) respiratory disease",
    regions = "United Kingdom (Royal Veterinary College)",
    notes = paste0(
      "The maximal growth rate kgrowth = 1.949 1/h corresponds to a mean generation time of ",
      "about 31 min. Model-estimated MICs (Table 2) track the measured MICs."
    )
  )

  ini({
    # --- Bacterial growth system (Mead 2025 Table 2, typical values) ---
    lkgrow <- log(1.949)
    label("Log maximal growth rate constant of susceptible bacteria kgrowth (1/h)") # Table 2: Kgrowth = 1.949 1/h (bootstrap median 1.943, 95% CI 1.622-2.236)
    lkdeath <- fixed(log(0.179))
    label("Log natural death rate constant, both bacterial states kdeath (1/h)") # Table 2: Kdeath = 0.179 1/h (fixed; Appendix B ref 67)
    lbmax <- log(6.02e8)
    label("Log maximum bacterial density at stationary phase Bmax (CFU/mL)") # Table 2: Bmax = 6.02e8 CFU/mL (bootstrap median 5.88e8, 95% CI 2.21e8-5.36e9)

    # --- Florfenicol drug effect (Mead 2025 Table 2) ---
    lemax <- log(3.907)
    label("Log maximal florfenicol killing rate Emax, additional to kdeath (1/h)") # Table 2: Emax = 3.907 1/h (bootstrap median 3.837, 95% CI 2.309-4.602)
    lhill <- log(0.968)
    label("Log Hill coefficient gamma, slope of the concentration-effect curve (unitless)") # Table 2: Gamma = 0.968 (bootstrap median 1.099, 95% CI 0.836-1.854)

    # Per-isolate EC50 (Table 2); reference isolate APP_7. Selected by BACT.
    lec50_app6 <- log(0.515)
    label("Log florfenicol EC50 for isolate APP_6 (mg/L)") # Table 2: EC50 (APP_6) = 0.515 mg/L
    lec50_app7 <- log(0.637)
    label("Log florfenicol EC50 for reference isolate APP_7 (mg/L)") # Table 2: EC50 (APP_7) = 0.637 mg/L (reference isolate typical value)
    lec50_app8 <- log(0.647)
    label("Log florfenicol EC50 for isolate APP_8 (mg/L)") # Table 2: EC50 (APP_8) = 0.647 mg/L
    lec50_app9 <- log(0.869)
    label("Log florfenicol EC50 for isolate APP_9 (mg/L)") # Table 2: EC50 (APP_9) = 0.869 mg/L
    lec50_app10 <- log(0.689)
    label("Log florfenicol EC50 for isolate APP_10 (mg/L)") # Table 2: EC50 (APP_10) = 0.689 mg/L

    # Inter-strain random effect on gamma. Mead 2025 placed a random effect on
    # gamma for A. pleuropneumoniae but does not report its variance, so it is
    # fixed at 0 for typical-value simulation (see the vignette).
    etalhill ~ fixed(0) # Table 2 / Appendix B: random effect on gamma; variance not reported

    # Residual error magnitude is not reported (BLQ handled by M3; VPC only), so
    # the additive residual SD on log10 CFU/mL is fixed at 0 for simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; magnitude not reported in Mead 2025 (log10 CFU/mL)") # Mead 2025 reports no residual error estimate
  })

  model({
    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    bmax <- exp(lbmax)
    emax <- exp(lemax)
    hill <- exp(lhill + etalhill)

    # Per-isolate EC50 selected by the strain indicator (reference APP_7).
    ec50 <- exp(lec50_app7)
    if (BACT == 6) {
      ec50 <- exp(lec50_app6)
    } else if (BACT == 8) {
      ec50 <- exp(lec50_app8)
    } else if (BACT == 9) {
      ec50 <- exp(lec50_app9)
    } else if (BACT == 10) {
      ec50 <- exp(lec50_app10)
    }

    # Florfenicol killing rate (Appendix B Equation 4). max(C, 0) guards the
    # non-integer Hill power against a slightly negative covariate value.
    cc_pos <- max(CONC_FLORFENICOL_MGL, 0)
    kdrug <- emax * cc_pos^hill / (ec50^hill + cc_pos^hill)

    # Irreversible susceptible->resting transfer (Figure 1; see description).
    bact_total <- bact_susceptible + bact_resting
    ksp <- (kgrow - kdeath) * bact_total / bmax

    # Bacterial system (Appendix B Equations 1, 2, 5). kdrug acts on the
    # susceptible population only.
    d/dt(bact_susceptible) <- kgrow * bact_susceptible -
      (kdeath + kdrug) * bact_susceptible -
      ksp * bact_susceptible
    d/dt(bact_resting) <- ksp * bact_susceptible - kdeath * bact_resting

    # Initial inoculum: all bacteria susceptible at the target 5e5 CFU/mL.
    bact_susceptible(0) <- 5e5
    bact_resting(0) <- 0

    # Observation: log10 of total bacterial density (1e-6 floor guards log10(0)).
    log_cfu <- log10(bact_susceptible + bact_resting + 1e-6)
    log_cfu ~ add(addSd)
  })
}
