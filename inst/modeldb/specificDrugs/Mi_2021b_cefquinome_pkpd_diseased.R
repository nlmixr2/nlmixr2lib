Mi_2021b_cefquinome_pkpd_diseased <- function() {
  description <- paste0(
    "Ex vivo (pig serum). Inhibitory sigmoid Emax PK/PD-integration model for the antibacterial ",
    "effect of cefquinome against Haemophilus parasuis strain HPS42 (serotype 5) incubated for 24 h ",
    "in serum drawn from crossbred pigs experimentally INFECTED with H. parasuis after a single 2 mg/kg intramuscular dose. Mi 2021 ",
    "Equation (1) parameterises the effect as E = Emax - (Emax - E0) * C^N / (C^N + EC50^N), where E ",
    "is the SIGNED change in log10 CFU/mL over the 24 h incubation (positive = net growth, negative = ",
    "net kill) and C is the PK/PD index AUC24h/MIC (h). NOTE THE INVERTED NAMING: in that equation ",
    "the paper's Emax is the effect at zero exposure and its E0 the effect at saturating exposure, ",
    "and Table 2 confirms it (Emax = 2.10, net growth; E0 = -4.34, net kill). This file therefore ",
    "maps the paper's Emax = 2.10 log10 CFU/mL onto the canonical `e0` and the paper's ",
    "E0 = -4.34 log10 CFU/mL onto the canonical `emax`, and writes the algebraically identical ",
    "E = e0 - (e0 - emax) * C^N / (C^N + EC50^N); no value is altered by the remapping. ",
    "Parameters from Mi 2021 Table 2, column 'Diseased': e0 = 2.10, emax = -4.34, EC50 = 47.66 h, ",
    "N = 3.45. The index is formed in model() as AUC_CEFQ / mic with the HPS42 serum MIC of ",
    "0.5 ug/mL (Mi 2021 Section 2.2), which reproduces the paper's in vivo Cmax/MIC and AUC24/MIC ",
    "values (Section 2.5) from the Table 1 NCA results. The parameterisation was confirmed against ",
    "the targets printed independently in the same table: solving E = 0, -3 and -4 returns ",
    "AUC24h/MIC = 38.6, 70.2 and 110.0 h against the published 39, 70 and 110 h. The bacterial density bact ",
    "(CFU/mL) is integrated as d/dt(bact) = ln(10) * (E / 24) * bact so log10(bact) changes by ",
    "exactly E over each 24 h window. No PK component: Mi 2021 analysed serum concentrations ",
    "non-compartmentally in WinNonlin 5.2.1 and published no structural PK model, so exposure enters ",
    "as the covariate AUC_CEFQ. Neither between-animal variability nor a residual error magnitude ",
    "was reported, so there are no etas and addSd is fixed at 0. Sibling: ",
    "Mi_2021b_cefquinome_pkpd_healthy (the same experiment in serum from healthy pigs)."
  )
  reference <- paste(
    "Mi K, Sun D, Li M, Hao H, Zhou K, Liu Z, Yuan Z, Huang L. (2021).",
    "Evidence for establishing the clinical breakpoint of cefquinome against Haemophilus parasuis in China.",
    "Pathogens 10(2):105. doi:10.3390/pathogens10020105. PMID: 33498972. PMCID: PMC7912692.",
    "Model equation: Section 4.7, Equation (1). Parameter estimates: Table 2, column 'Diseased'.",
    "Serum MIC: Section 2.2. Non-compartmental PK: Table 1.",
    sep = " "
  )
  vignette <- "Mi_2021b_cefquinome"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (cefquinome AUC over a 24 h window, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_CEFQ")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(analyte = "Haemophilus parasuis strain HPS42", units = "CFU/mL", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    AUC_CEFQ = list(
      description = "Cefquinome area under the serum concentration-time curve over the 24 h exposure window (AUC24h); in the ex vivo design this is the static sample concentration times 24 h",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Mi 2021 Section 4.7 defines the sigmoid driver C as the PK/PD index AUC24h/MIC (h). In ",
        "the ex vivo time-kill each serum sample holds a fixed concentration for the 24 h ",
        "incubation, so AUC24h = 24 * C(sample). For the in vivo integration (Section 2.5) the ",
        "paper uses the non-compartmental AUC of Table 1 (15.52 +/- 4.07 h*ug/mL in infected pigs ",
        "after 2 mg/kg IM), which with MIC = 0.5 ug/mL gives the reported AUC24/MIC of 31.04 h. ",
        "Set to 0 for drug-free control serum so the sigmoid term vanishes and the predicted ",
        "24 h change reduces to e0. Unlike Gao 2025, the index is NOT divided by 24 h."
      ),
      source_name = "AUC24h (numerator of the PK/PD index AUC24h/MIC, Mi 2021 Sections 2.5 and 4.7)"
    )
  )

  population <- list(
    species = "ex vivo (serum from H. parasuis-infected crossbred pigs, Duroc x Large White x Landrace) challenged with Haemophilus parasuis",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "six weeks old at purchase, acclimatised for 7 days",
    weight_range = "15-20 kg",
    sex_female_pct = NA_real_,
    disease_state = "Glaesser disease model: pigs inoculated intranasally with 10^9 CFU/mL H. parasuis (1-2 mL per nostril, four times over two consecutive days), febrile and depressed at 48 h; serum then challenged ex vivo",
    dose_range = "single intramuscular dose of cefquinome sulfate 2.5% injection, 2 mg/kg",
    regions = "China (Huazhong Agricultural University, Wuhan; pigs from the Livestock and Poultry Breeding Centre of Hubei Province)",
    organism = "Haemophilus parasuis strain HPS42 (serotype 5), the most virulent of eight MIC90 isolates in a BALB/c mouse virulence screen. Cefquinome MIC/MBC 1/2 ug/mL in TSB and 0.5/1 ug/mL in serum",
    system = "Ex vivo time-kill: about 10^6 CFU/mL of HPS42 incubated in serum sampled at 0.083-24 h after the dose; viable counts at 0, 3, 6, 9, 12 and 24 h of co-culture (detection limit 10 CFU/mL). The 24 h change in log10 CFU/mL was fitted against AUC24h/MIC in WinNonlin 5.2.1",
    notes = paste0(
      "Mi 2021 fitted the same inhibitory sigmoid Emax model separately to serum from healthy (n = 6) ",
      "and H. parasuis-infected (n = 6) pigs and reports both parameter sets side by side in Table 2. ",
      "Table 1 NCA (infected): Cmax 5.75 +/- 0.59 ug/mL, Tmax 0.26 +/- 0.11 h, AUC0-inf 15.52 +/- 4.07 ",
      "h*ug/mL, T1/2 3.19 +/- 0.92 h. The diseased targets are AUC24h/MIC 39, 70 and 110 h for E = 0, -3 and -4. The HEALTHY targets (AUC24h/MIC 23, 41 and 51 h for ",
      "bacteriostatic, bactericidal and eradication effects), not these, were used for a Crystal Ball Monte Carlo ",
      "simulation that gave a PK/PD cutoff of 0.125 ug/mL (PTA 90.41%); together with an ECOFF of ",
      "1 ug/mL and a clinical cutoff of 0.25-4 ug/mL the paper proposes a clinical breakpoint of 1 ug/mL."
    )
  )

  ini({
    # Mi 2021 Section 4.7, Equation (1), as printed:
    #   E = Emax - (Emax - E0) * C^N / (C^N + EC50^N)
    # In that equation the paper's Emax is the value at C = 0 and its E0
    # the value at saturating C, and Table 2 signs agree (Emax +2.10 net
    # growth, E0 -4.34 net kill). The Section 4.7 prose definitions
    # attach the words the other way round; the equation is followed:
    # with it this column reproduces its own printed targets (39, 70 and
    # 110 h for E = 0, -3, -4) to within 1%. Canonical roles here:
    #   e0   <- paper Emax = 2.10   (effect at zero exposure)
    #   emax <- paper E0   = -4.34  (maximal drug effect)
    # E is a SIGNED log10 CFU/mL change, so e0 and emax stay on the
    # natural scale; EC50 and N are strictly positive and carried as logs.
    e0 <- 2.10
    label("Change in H. parasuis count over 24 h in drug-free serum (log10 CFU/mL)") # Mi 2021 Table 2, Diseased, 'Emax' = 2.10 Log10CFU/mL (value of Equation 1 at C = 0)
    emax <- -4.34
    label("Maximal change in H. parasuis count over 24 h; negative = reduction (log10 CFU/mL)") # Mi 2021 Table 2, Diseased, 'E0' = -4.34 Log10CFU/mL (value of Equation 1 at saturating C)
    lec50 <- log(47.66)
    label("AUC24h/MIC producing half the maximal effect EC50 (h)") # Mi 2021 Table 2, Diseased, EC50 = 47.66 (unit printed as Log10CFU/mL; it is an AUC24h/MIC value in h)
    lhill <- log(3.45)
    label("Hill coefficient N, steepness of the AUC24h/MIC effect curve (unitless)") # Mi 2021 Table 2, Diseased, N = 3.45

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(0.5)
    label("Cefquinome MIC against H. parasuis HPS42 in serum (ug/mL)") # Mi 2021 Section 2.2: MIC 1 ug/mL in TSB and 0.5 ug/mL in serum; Section 2.5 indices use 0.5

    # Experimental design input, not an estimate.
    log10_cfu0 <- fixed(6)
    label("log10 starting bacterial density in the ex vivo incubation (log10 CFU/mL)") # Mi 2021 Section 4.5.2: bacteria (10^6 CFU/mL) cultured with the plasma samples

    # No residual SD is reported for the PK/PD-integration fit.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported in Mi 2021 (unitless)") # Mi 2021 Table 2 reports point estimates only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC24h/MIC (h)
    aucmic <- AUC_CEFQ / mic

    # Mi 2021 Equation (1) with canonical parameter roles; signed 24 h
    # change in log10 CFU/mL.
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
