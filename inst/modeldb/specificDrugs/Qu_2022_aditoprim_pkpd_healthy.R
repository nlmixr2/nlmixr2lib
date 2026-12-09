Qu_2022_aditoprim_pkpd_healthy <- function() {
  description <- paste0(
    "Veterinary (pig). Ex vivo inhibitory sigmoid Emax PK/PD-integration model for the ",
    "antibacterial effect of aditoprim against Streptococcus suis CVCC 607 incubated for 24 h ",
    "in alveolar fluid collected by bronchoalveolar lavage from HEALTHY pigs after a single ",
    "5 mg/kg intramuscular dose of a 10% aditoprim injection (Qu 2022, Table 2 healthy group; ",
    "the infected-group fit is Qu_2022_aditoprim_pkpd_infected). Qu 2022 Section 2.8 gives ",
    "E = Emax - (Emax - E0) * C^N / (C^N + EC50^N), where E is the signed change in log10 ",
    "CFU/mL over the 24 h incubation and C is the PK/PD index AUC0-24h/MIC (h). The paper ",
    "defines its Emax as the change in drug-free alveolar fluid (+2.17) and its E0 as the ",
    "maximal reduction (-5.10), the reverse of the usual naming, so this file maps the paper's ",
    "Emax onto the canonical `e0` (effect at zero exposure) and the paper's E0 onto the ",
    "canonical `emax` (maximal drug effect) and writes the algebraically identical ",
    "E = e0 - (e0 - emax) * C^N / (C^N + EC50^N); no value is altered. EC50 = 25.00 h and ",
    "N = 2.24. Solving E = 0, -3 and -4 returns the published targets 17.07, 37.38 and 53.98 h ",
    "exactly. The index is formed as AUC_ADITOPRIM / mic with the strain's MIC of 2 ug/mL ",
    "(identical in broth and alveolar fluid); in the ex vivo design each lavage sample, ",
    "concentrated back to the alveolar-fluid concentration, holds one concentration for the ",
    "24 h incubation, so AUC_ADITOPRIM = 24 h times that concentration. The bacterial density ",
    "bact (CFU/mL) is integrated as d/dt(bact) = ln(10) * (E / 24) * bact so that log10(bact) ",
    "changes by exactly E across each 24 h window. There is no PK component: the per-animal ",
    "WinNonlin two-compartment fits are summarised in Table 3 only as AUC, CL/F, Tmax, Cmax, ",
    "two intercepts and two half-lives, which do not reconstruct a usable structural model, so ",
    "exposure enters as the covariate AUC_ADITOPRIM. Neither between-animal variability nor a ",
    "residual error was reported, so there are no etas and addSd is fixed at 0; the model is ",
    "intended for typical-value simulation."
  )
  reference <- paste(
    "Qu W, Dong M, Pan Y, Xie S, Yuan Z, Huang L. (2022).",
    "Preparation of Aditoprim Injection against Streptococcus suis in Pigs and a Dose",
    "Regimen Based on Pharmacokinetic-Pharmacodynamic Modeling.",
    "Pharmaceutics 14(4):730.",
    "doi:10.3390/pharmaceutics14040730. PMCID: PMC9028088.",
    "Section 2.8 (sigmoid Emax equation) and Table 2, healthy group; MIC from Section 3.1.1.",
    sep = " "
  )
  vignette <- "Qu_2022_aditoprim"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (aditoprim ex vivo AUC over a 24 h window, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_ADITOPRIM")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Streptococcus suis CVCC 607 (serotype 2; ex vivo, in alveolar fluid from healthy pigs)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_ADITOPRIM = list(
      description = "Aditoprim area under the alveolar-fluid concentration-time curve over the 24 h ex vivo exposure window (AUC0-24h); in the ex vivo design this is the static sample concentration times 24 h",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Qu 2022 Section 3.1.2: 'The AUC0-24 h was evaluated by 24 x Cmax (Cmax was the ",
        "average value of ADP in alveolar fluid at different time points; 24 referred to the ",
        "incubation time of bacteria)'. Each lavage sample, collected 0-48 h after a single ",
        "5 mg/kg intramuscular dose, was concentrated 10-fold by lyophilisation (Section 2.6.2), ",
        "which restores the alveolar-fluid concentration (the urea-nitrogen dilution factor of ",
        "the lavage is 10, Discussion), so AUC0-24h = 24 * C with C the alveolar-fluid ",
        "concentration in ug/mL. The largest index the design reaches, 24 * 5.45 / 2 = 65.4 h ",
        "from the Table 3 healthy alveolar-fluid Cmax, lies just above the eradication target. ",
        "Set to 0 for drug-free control fluid so the sigmoid term vanishes and the predicted ",
        "24 h change reduces to e0."
      ),
      source_name = "AUC0-24 h (numerator of the PK/PD index AUC0-24 h/MIC, Qu 2022 Section 2.8 and Table 2)"
    )
  )

  population <- list(
    species = "pig (crossbred Duroc x Large White x Landrace, castrated male; ex vivo alveolar fluid)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = "20.0 +/- 2.5 kg (mean +/- SD of the 15 pigs purchased)",
    sex_female_pct = 0,
    disease_state = "Healthy pigs (fluid donors); ex vivo challenge with S. suis CVCC 607",
    dose_range = "Single intramuscular dose of aditoprim 5 mg/kg (10% w/v injection, hip)",
    regions = "China (Huazhong Agricultural University, Wuhan)",
    organism = "Streptococcus suis CVCC 607 (serotype 2), China Institute of Veterinary Drugs Control; aditoprim MIC 2 ug/mL and MBC 4 ug/mL in both TSB broth and porcine alveolar fluid, MPC 12.8 ug/mL",
    notes = paste0(
      "Ex vivo time-kill: S. suis CVCC 607 at 10^6 CFU/mL incubated at 37 C for 24 h in ",
      "alveolar fluid (bronchoalveolar lavage fluid concentrated 10-fold) sampled at 0, 0.5, ",
      "1, 1.5, 2, 3, 4, 6, 8, 12, 24, 36 and 48 h after the dose (Figure 1B). Alveolar-fluid PK ",
      "(Table 3, healthy, mean +/- SD, n = 6): AUC 95.38 +/- 11.74 h*ug/mL, CL/F ",
      "52.42 +/- 3.03 mL/h/kg (printed as mL/h; per kg because 5 mg/kg / AUC reproduces it), Tmax 1.96 h, Cmax 5.45 +/- 0.47 ug/mL; plasma AUC ",
      "8.82 h*ug/mL and Cmax 0.80 ug/mL. Alveolar-fluid protein binding below 1% ",
      "(Appendix B), so fu = 1. Doses from Dose = (AUC24/MIC) * MIC * (CL/F) / fu with the ",
      "alveolar-fluid CL/F: 1.79, 3.92 and 5.66 mg/kg for bacteriostasis, 3-log10 kill and ",
      "4-log10 kill (Table 4)."
    )
  )

  ini({
    # Qu 2022 Section 2.8, as printed:
    #   E = Emax - (Emax - E0) * C^N / (C^N + EC50^N)
    # The paper defines Emax as the 24 h change in blank (drug-free)
    # alveolar fluid and E0 as the maximal reduction, and Table 2 gives
    # Emax = +2.17 and E0 = -5.10. So the paper's Emax is the zero-exposure
    # effect and its E0 the saturating effect.
    #
    # Canonical roles used in this file:
    #   e0   <- paper Emax = +2.17  (effect at zero exposure)
    #   emax <- paper E0   = -5.10  (maximal drug effect)
    # and model() writes E = e0 - (e0 - emax) * C^N / (C^N + EC50^N).
    # E is signed, so e0 and emax stay on the natural scale.
    #
    # Check against Table 2's own targets: E = 0, -3, -4 solve to
    # C = 17.07, 37.38, 53.98 h (published 17.07, 37.38, 53.98 h).
    e0 <- 2.17
    label("Change in S. suis count over 24 h in drug-free alveolar fluid (log10 CFU/mL)") # Qu 2022 Table 2, healthy group, 'Emax' = 2.17 Log10 CFU (defined in Section 2.8 as the change in blank alveolar fluid)
    emax <- -5.10
    label("Maximal change in S. suis count over 24 h; negative = reduction (log10 CFU/mL)") # Qu 2022 Table 2, healthy group, 'E0' = -5.10 Log10 CFU (defined in Section 2.8 as the maximal reduction); Table 2 'Emax-E0' = 7.27 = 2.17 + 5.10
    lec50 <- log(25.00)
    label("AUC0-24h/MIC producing half the maximal effect EC50 (h)") # Qu 2022 Table 2, healthy group, EC50 = 25.00 h
    lhill <- log(2.24)
    label("Hill coefficient N, steepness of the AUC0-24h/MIC effect curve (unitless)") # Qu 2022 Table 2, healthy group, N = 2.24

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(2)
    label("Aditoprim MIC against S. suis CVCC 607 (ug/mL)") # Qu 2022 Section 3.1.1: MIC 2 ug/mL in TSB broth and in porcine alveolar fluid; Section 2.8: 'MIC was 2 ug/mL'

    # Experimental design input, not an estimate.
    log10_cfu0 <- fixed(6)
    label("log10 starting bacterial density in the ex vivo incubation (log10 CFU/mL)") # Qu 2022 Section 2.6.2: S. suis incubated in condensed alveolar fluid 'with a concentration of 10^6 CFU/mL'

    # No residual SD is reported for the PK/PD-integration fit.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported in Qu 2022 (log10 CFU/mL)") # Qu 2022 Table 2 reports point estimates only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC0-24h/MIC (h)
    aucmic <- AUC_ADITOPRIM / mic

    # Qu 2022 Section 2.8 equation with canonical parameter roles: signed
    # 24 h change in log10 CFU/mL, e0 at zero exposure and emax at saturation.
    effect <- e0 - (e0 - emax) * aucmic^hill / (aucmic^hill + ec50^hill)

    # Spread the 24 h change uniformly so log10(bact) moves by exactly
    # `effect` over each 24 h window:
    #   d(log10 N)/dt = effect / 24  =>  dN/dt = ln(10) * (effect / 24) * N
    d/dt(bact) <- log(10) * (effect / 24) * bact
    bact(0) <- 10^log10_cfu0

    # log10 CFU/mL with a 1 CFU/mL floor so the log stays finite.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
