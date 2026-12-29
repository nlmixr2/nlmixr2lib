Mead_2025_florfenicol_Gparasuis <- function() {
  description <- paste0(
    "In vitro (porcine field isolates of Glaesserella parasuis). ",
    "Semi-mechanistic time-kill PD model of florfenicol against seven pig-pneumonia field ",
    "isolates of Glaesserella (Haemophilus) parasuis, adapted from Nielsen and Friberg (2013) ",
    "as drawn in Mead 2025 Figure 1. The bacterial system has two states: a growing ",
    "drug-susceptible population (bact_susceptible, paper S) and a non-growing, ",
    "drug-insusceptible population (bact_resting, paper P). Bacteria grow in the susceptible ",
    "state at first-order rate kgrowth, die in both states at a fixed natural death rate ",
    "kdeath = 0.179 1/h, and transfer irreversibly from susceptible to resting at rate ",
    "kSP = (kgrowth - kdeath) * (S + P) / Bmax, so the total population plateaus at Bmax at ",
    "stationary phase. Florfenicol adds a sigmoidal Emax killing rate ",
    "kdrug = Emax * C^gamma / (EC50^gamma + C^gamma) to the natural death rate on the ",
    "susceptible population only (paper Equation 5); C is the static in vitro florfenicol ",
    "concentration CONC_FLORFENICOL_MGL (no degradation over 24 h). Growth parameters ",
    "(kgrowth, Bmax) and the drug gamma are shared across isolates; the EC50 is estimated per ",
    "isolate (coded as an additive difference from reference isolate GP_9) and selected by the ",
    "BACT strain indicator; a random effect was placed on Emax, which captures the paper's ",
    "central finding of 'slow-kill' and 'fast-kill' phenotypes that share MICs but differ in ",
    "speed of kill (higher Emax = faster kill). The variance of that random effect and the ",
    "residual error magnitude are not reported, so etalemax and addSd are fixed at 0 for ",
    "typical-value simulation; per-isolate posthoc Emax values (Table 6) are given in the ",
    "vignette. IMPORTANT: the Mead 2025 supplement prints the inter-state transfer with reverse ",
    "terms (+kSP*P in dS/dt and -kSP*P in dP/dt); this file follows the IRREVERSIBLE transfer of ",
    "Figure 1 ('irreversible transfer rate to a non-growing state') and the cited ",
    "Nielsen-Friberg model, which is the form that reproduces the stated stationary plateau at ",
    "Bmax (see the vignette Errata). Siblings from the same paper: ",
    "Mead_2025_florfenicol_Apleuropneumoniae, Mead_2025_florfenicol_Pmultocida."
  )
  reference <- paste(
    "Mead A, Hughes A, Azzariti S, Toutain PL, Pelligand L.",
    "Phenotype-Specific Semi-Mechanistic Modelling of Florfenicol Time-Kill Curves in",
    "G. Parasuis Compared to Other Respiratory Pathogens.",
    "J Vet Pharmacol Ther. 2025;48(4):318-339. doi:10.1111/jvp.13500. PMCID: PMC12257270.",
    "Model equations: Appendix B (Semi-Mechanistic Model Description) and Figure 1.",
    "Parameter estimates: Table 4 (G. parasuis); posthoc Emax: Table 6.",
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

  compartmentData <- list(
    bact_susceptible = list(
      analyte = "Glaesserella parasuis, growing drug-susceptible subpopulation (S)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_resting = list(
      analyte = "Glaesserella parasuis, non-growing drug-insusceptible subpopulation (P)",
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
        "Bacterial strain indicator selecting the isolate-specific EC50. Mead 2025 Table 4 ",
        "estimates one EC50 per G. parasuis isolate (coded as an additive difference from ",
        "reference isolate GP_9); kgrowth, Bmax and gamma are shared across isolates, and Emax ",
        "carries the (fixed-at-0) between-isolate random effect."
      ),
      units = "(categorical)",
      type = "categorical",
      reference_category = "9 = GP_9 (reference isolate; its EC50 is the typical value)",
      notes = paste0(
        "Levels are the G. parasuis isolate numbers: 2 = GP_2, 3 = GP_3, 4 = GP_4, 5 = GP_5, ",
        "6 = GP_6, 9 = GP_9 (reference), 10 = GP_10. Each level selects the Table 4 EC50 for ",
        "that isolate. Phenotype grouping from the paper: 'slow-kill' = GP_3, GP_4, GP_6, GP_9; ",
        "'fast-kill' = GP_2, GP_5, GP_10 (per-isolate posthoc Emax in Table 6; see the vignette)."
      ),
      source_name = "Isolate identification number (Mead 2025 Table 1/Table 4)"
    )
  )

  population <- list(
    species = "in vitro (porcine field isolates of Glaesserella parasuis)",
    n_subjects = 7L,
    n_studies = 1L,
    organism = paste0(
      "Seven field isolates of Glaesserella (Haemophilus) parasuis (GP_2, GP_3, GP_4, GP_5, ",
      "GP_6, GP_9, GP_10) from incidences of porcine disease (ECO Animal Health Ltd., ",
      "2019-2022); presumed susceptible (MIC 0.25-0.50 mg/L by 5-overlapping dilution; no ",
      "EUCAST ECOFF defined for G. parasuis). No florfenicol resistance genes (floR, cfr, ",
      "fexA, fexB) detected. Two phenotypes identified by speed of kill at shared MIC: ",
      "'slow-kill' (eradication by 8 h) and 'fast-kill' (eradication by 4 h)."
    ),
    system = paste0(
      "Static-concentration time-kill assay in MH-F broth: target inoculum 5 x 10^5 CFU/mL, ",
      "florfenicol at 0-16 x MIC, sampled at 0, 1, 2, 4, 8, 12 and 24 h; limit of quantification ",
      "33 CFU/mL (14.3% of counts BLQ, handled by the M3 likelihood method). All G. parasuis ",
      "isolates were run in triplicate. Fitted in Phoenix NLME 8.3; bootstrap n = 100."
    ),
    disease_state = "in vitro; isolates from pig (porcine) respiratory disease (Glasser's disease)",
    regions = "United Kingdom (Royal Veterinary College)",
    notes = paste0(
      "The maximal growth rate kgrowth = 1.171 1/h corresponds to a mean generation time of ",
      "about 51 min. Model-estimated MICs (Table 4) track the measured MICs. The slow-/fast-kill ",
      "phenotype is expressed through Emax (posthoc values Table 6), not through the MIC."
    )
  )

  ini({
    # --- Bacterial growth system (Mead 2025 Table 4, typical values) ---
    lkgrow <- log(1.171)
    label("Log maximal growth rate constant of susceptible bacteria kgrowth (1/h)") # Table 4: Kgrowth = 1.171 1/h (bootstrap median 1.176, 95% CI 1.114-1.251)
    lkdeath <- fixed(log(0.179))
    label("Log natural death rate constant, both bacterial states kdeath (1/h)") # Table 4: Kdeath = 0.179 1/h (fixed; Appendix B ref 67)
    lbmax <- log(2.8e9)
    label("Log maximum bacterial density at stationary phase Bmax (CFU/mL)") # Table 4: Bmax = 2.8e9 CFU/mL (bootstrap median 2.7e9, 95% CI 1.6e9-4.4e9)

    # --- Florfenicol drug effect (Mead 2025 Table 4) ---
    lemax <- log(2.485)
    label("Log maximal florfenicol killing rate Emax, additional to kdeath (1/h)") # Table 4: Emax = 2.485 1/h (bootstrap median 2.546, 95% CI 2.231-3.017)
    lhill <- log(1.528)
    label("Log Hill coefficient gamma, slope of the concentration-effect curve (unitless)") # Table 4: Gamma = 1.528 (bootstrap median 1.560, 95% CI 1.237-2.130)

    # Per-isolate EC50 (Table 4); reference isolate GP_9. Selected by BACT.
    lec50_gp2 <- log(0.541)
    label("Log florfenicol EC50 for isolate GP_2 (mg/L)") # Table 4: EC50 (GP_2) = 0.541 mg/L
    lec50_gp3 <- log(0.715)
    label("Log florfenicol EC50 for isolate GP_3 (mg/L)") # Table 4: EC50 (GP_3) = 0.715 mg/L
    lec50_gp4 <- log(0.335)
    label("Log florfenicol EC50 for isolate GP_4 (mg/L)") # Table 4: EC50 (GP_4) = 0.335 mg/L
    lec50_gp5 <- log(0.895)
    label("Log florfenicol EC50 for isolate GP_5 (mg/L)") # Table 4: EC50 (GP_5) = 0.895 mg/L
    lec50_gp6 <- log(0.656)
    label("Log florfenicol EC50 for isolate GP_6 (mg/L)") # Table 4: EC50 (GP_6) = 0.656 mg/L
    lec50_gp9 <- log(0.562)
    label("Log florfenicol EC50 for reference isolate GP_9 (mg/L)") # Table 4: EC50 (GP_9) = 0.562 mg/L (reference isolate typical value)
    lec50_gp10 <- log(0.562)
    label("Log florfenicol EC50 for isolate GP_10 (mg/L)") # Table 4: EC50 (GP_10) = 0.562 mg/L

    # Inter-strain random effect on Emax. Mead 2025 placed a random effect on
    # Emax for G. parasuis (the slow-/fast-kill phenotype) but does not report
    # its variance, so it is fixed at 0 for typical-value simulation; per-isolate
    # posthoc Emax values are in the vignette (Table 6).
    etalemax ~ fixed(0) # Table 4 / Appendix B: random effect on Emax; variance not reported

    # Residual error magnitude is not reported (BLQ handled by M3; VPC only), so
    # the additive residual SD on log10 CFU/mL is fixed at 0 for simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; magnitude not reported in Mead 2025 (log10 CFU/mL)") # Mead 2025 reports no residual error estimate
  })

  model({
    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    bmax <- exp(lbmax)
    emax <- exp(lemax + etalemax)
    hill <- exp(lhill)

    # Per-isolate EC50 selected by the strain indicator (reference GP_9).
    ec50 <- exp(lec50_gp9)
    if (BACT == 2) {
      ec50 <- exp(lec50_gp2)
    } else if (BACT == 3) {
      ec50 <- exp(lec50_gp3)
    } else if (BACT == 4) {
      ec50 <- exp(lec50_gp4)
    } else if (BACT == 5) {
      ec50 <- exp(lec50_gp5)
    } else if (BACT == 6) {
      ec50 <- exp(lec50_gp6)
    } else if (BACT == 10) {
      ec50 <- exp(lec50_gp10)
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
