Huang_2022_sulfamethoxazole_pkpd_infected <- function() {
  description <- paste0(
    "Veterinary (pig). Ex vivo inhibitory sigmoid Emax PK/PD-integration model for the ",
    "antibacterial effect of the sulfamethoxazole component of a 1:5 aditoprim/sulfamethoxazole ",
    "combination against Glaesserella parasuis H78 incubated for 24 h in pulmonary epithelial ",
    "lining fluid (PELF) from G. PARASUIS-INFECTED pigs after a single 5/25 mg/kg intramuscular dose ",
    "(Huang 2022, Table 7 infected-group SMZ column; the sibling fits are ",
    "Huang_2022_sulfamethoxazole_pkpd_healthy, Huang_2022_aditoprim_pkpd_healthy and ",
    "Huang_2022_aditoprim_pkpd_infected). Huang 2022 Section 2.11 gives ",
    "E = Emax - (Emax - E0) * C^N / (C^N + EC50^N), where E is the signed change in log10 ",
    "CFU/mL over the 24 h incubation and C is the PK/PD index AUC0-24h/MIC (h). Table 7 prints ",
    "the paper's Emax as the positive drug-free change (+2.36) and its E0 as the maximal ",
    "reduction (-4.55), so this file maps the paper's Emax onto the canonical `e0` (effect at ",
    "zero exposure) and the paper's E0 onto the canonical `emax` (maximal drug effect) and ",
    "writes the algebraically identical E = e0 - (e0 - emax) * C^N / (C^N + EC50^N); no value ",
    "is altered. EC50 = 27.43 h and N = 1.52. Solving E = 0, -3 and -4 returns 17.81, 62.05 and ",
    "137.29 h against the published 17.81, 62.04 and 137.28 h. The index is formed as ",
    "AUC_SULFAMETHOXAZOLE / mic with the ex vivo sulfamethoxazole MIC of the combination in ",
    "PELF (2.5 ug/mL); in the ex vivo design each PELF sample holds one concentration for the ",
    "24 h incubation, so AUC_SULFAMETHOXAZOLE = 24 h times that concentration. The bacterial ",
    "density bact (CFU/mL) is integrated as d/dt(bact) = ln(10) * (E / 24) * bact so that ",
    "log10(bact) changes by exactly E across each 24 h window. There is no PK component: the ",
    "plasma and PELF pharmacokinetics were analysed by non-compartmental analysis only ",
    "(Tables 4-6), so exposure enters as the covariate AUC_SULFAMETHOXAZOLE. Neither ",
    "between-animal variability nor a residual error was reported, so there are no etas and ",
    "addSd is fixed at 0; the model is intended for typical-value simulation."
  )
  reference <- paste(
    "Huang A, Huang X, Zhang Z, Yuan Z, Huang L, Wang Y, Tao Y, Chen D, Liu Z, Hao H. (2022).",
    "Dosing Regimen of Aditoprim and Sulfamethoxazole Combination for the Glaesserella",
    "parasuis Containing Resistance and Virulence Genes.",
    "Pharmaceutics 14(10):2058.",
    "doi:10.3390/pharmaceutics14102058. PMCID: PMC9607282.",
    "Section 2.11 (sigmoid Emax equation) and Table 7, infected group, SMZ column; MIC from Section 3.6.",
    sep = " "
  )
  vignette <- "Huang_2022_aditoprim_sulfamethoxazole"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (sulfamethoxazole ex vivo AUC over a 24 h window, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_SULFAMETHOXAZOLE")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Glaesserella parasuis H78 (serotype 5; ex vivo, in PELF from G. parasuis-infected pigs)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_SULFAMETHOXAZOLE = list(
      description = "Sulfamethoxazole area under the PELF concentration-time curve over the 24 h ex vivo exposure window (AUC0-24h); in the ex vivo design this is the static sample concentration times 24 h",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Huang 2022 Section 2.11 names C as 'the AUC0-24h/MIC ratio' of the ex vivo time-kill ",
        "samples. Each PELF sample, collected 0-36 h after a single 5/25 mg/kg intramuscular ",
        "dose of the aditoprim/sulfamethoxazole combination, holds one concentration for the ",
        "24 h incubation (the Figure 4 legend prints each sample's ADP/SMZ concentration), so ",
        "AUC0-24h = 24 * C. The largest index the design reaches, 24 * 26.45 / 2.5 = 254 h ",
        "from the 2 h infected sample, lies above the eradication target. Set to 0 for ",
        "drug-free control fluid so the sigmoid term vanishes and the predicted 24 h change ",
        "reduces to e0."
      ),
      source_name = "AUC0-24h (numerator of the PK/PD index AUC0-24h/MIC, Huang 2022 Section 2.11 and Table 7)"
    )
  )

  population <- list(
    species = "pig (crossbred, eight weeks old; ex vivo pulmonary epithelial lining fluid)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "8 weeks",
    weight_range = "20 +/- 2 kg",
    sex_female_pct = NA_real_,
    disease_state = "Pigs infected with G. parasuis H78 for 3 days before dosing (fluid donors); ex vivo challenge with G. parasuis H78",
    dose_range = "Single intramuscular dose of aditoprim/sulfamethoxazole 5/25 mg/kg",
    regions = "China (Huazhong Agricultural University, Wuhan)",
    organism = "Glaesserella parasuis H78 (serotype 5), the most virulent of 13 serotype-5 isolates in a mouse lethality screen; ex vivo MIC of the ADP/SMZ combination in PELF 0.5/2.5 ug/mL and MBC 1/5 ug/mL",
    notes = paste0(
      "Ex vivo time-kill of G. parasuis H78 in PELF sampled at 0, 0.5, 2, 3, 4, 6, 8, 12, ",
      "24 and 36 h after the dose (Figure 4B). PELF PK (Table 5, infected, mean +/- SD, n = 6): ",
      "SMZ AUC24h 166.16 +/- 12.67 h*ug/mL, Cmax 26.35 ug/mL, CL/F 0.14 (printed mL/h/kg; ",
      "25 mg/kg / 166.16 h*mg/L = 0.15 L/h/kg). Doses from Dose = CL * (AUC/MIC) * MIC / (F * fu): ",
      "6.23, 21.71 and 48.05 mg/kg SMZ for prevention (E = 0), treatment (E = -3) and ",
      "eradication (E = -4) (Table 8), reproduced by CL/(F*fu) = 0.14 L/h/kg and MIC = 2.5 ug/mL."
    )
  )

  ini({
    # Huang 2022 Section 2.11, as printed:
    #   E = Emax - (Emax - E0) * C^N / (C^N + EC50^N)
    # Table 7 prints Emax = +2.36 (the drug-free 24 h change) and
    # E0 = -4.55 (the maximal reduction). Table 7 prints 'Emax - E0' as
    # 6.94, but 2.36 + 4.55 = 6.91, and only E0 = -4.55 reproduces the three
    # printed targets (a misprinted difference row; E0 = -4.58 would move the
    # E = 0 target to 17.73 h).
    # So the paper's Emax is the zero-exposure effect and its E0 the
    # saturating effect.
    #
    # Canonical roles used in this file:
    #   e0   <- paper Emax = +2.36 (effect at zero exposure)
    #   emax <- paper E0   = -4.55 (maximal drug effect)
    # and model() writes E = e0 - (e0 - emax) * C^N / (C^N + EC50^N).
    #
    # Check against Table 7's own targets: E = 0, -3, -4 solve to
    # C = 17.81, 62.05, 137.29 h (published 17.81, 62.04, 137.28 h).
    e0 <- 2.36
    label("Change in G. parasuis count over 24 h in drug-free PELF (log10 CFU/mL)") # Huang 2022 Table 7, infected group, SMZ, 'Emax' = 2.36 Log10CFU/mL
    emax <- -4.55
    label("Maximal change in G. parasuis count over 24 h; negative = reduction (log10 CFU/mL)") # Huang 2022 Table 7, infected group, SMZ, 'E0' = -4.55 Log10CFU/mL; 'Emax - E0' printed 6.94 against 2.36 + 4.55 = 6.91
    lec50 <- log(27.43)
    label("AUC0-24h/MIC producing half the maximal effect EC50 (h)") # Huang 2022 Table 7, infected group, SMZ, EC50 = 27.43 h
    lhill <- log(1.52)
    label("Hill coefficient N, steepness of the AUC0-24h/MIC effect curve (unitless)") # Huang 2022 Table 7, infected group, SMZ, N = 1.52

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(2.5)
    label("Sulfamethoxazole MIC of the ADP/SMZ combination against G. parasuis H78 in PELF (ug/mL)") # Huang 2022 Section 3.6: 'the MIC of ADP/SMZ compound against G. parasuis H78 ex vivo was 0.5/2.5 ug/mL'

    # Experimental design input, not an estimate. The text does not state
    # the inoculum; it does not affect the predicted 24 h change E.
    log10_cfu0 <- fixed(6)
    label("log10 starting bacterial density in the ex vivo incubation (log10 CFU/mL)") # read from Huang 2022 Figure 4B: every curve starts at about 6 log10 CFU (not stated in the text)

    # No residual SD is reported for the PK/PD-integration fit.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported in Huang 2022 (log10 CFU/mL)") # Huang 2022 Table 7 reports point estimates only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC0-24h/MIC (h)
    aucmic <- AUC_SULFAMETHOXAZOLE / mic

    # Huang 2022 Section 2.11 equation with canonical parameter roles:
    # signed 24 h change in log10 CFU/mL, e0 at zero exposure and emax at
    # saturation.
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
