Zeng_2017_marbofloxacin_pkpd_index <- function() {
  description <- paste0(
    "Veterinary (pig). In vivo inhibitory sigmoid Emax PK/PD-integration model for the ",
    "antibacterial effect of marbofloxacin against Pasteurella multocida strain CVCC434 (type B, ",
    "serotype 2) in subcutaneous tissue-cage fluid of castrated piglets given single intramuscular ",
    "doses of 0.15 to 2.5 mg/kg. Zeng 2017 Equation 1 is ",
    "E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), where E is the SIGNED change in log10 ",
    "CFU/mL over 24 h after dosing (positive = net growth, negative = net kill) and Ce is the ",
    "PK/PD index AUC24TCF/MIC (h; R^2 = 0.9279 versus 0.9022 for Cmax/MIC and 0.8257 for ",
    "%T>MIC). NOTE THE INVERTED NAMING: in Equation 1, E equals the paper's Emax at zero exposure ",
    "and tends to the paper's E0 at saturating exposure, and both the Methods definitions and ",
    "Table 3 signs agree (Emax = +0.05 log10 CFU/mL in the drug-free cage; E0 = -4.20 log10 ",
    "CFU/mL at maximum drug effect), which is the reverse of the usual convention. This file maps ",
    "the paper's Emax = 0.05 onto canonical `e0` (effect at zero exposure) and the paper's ",
    "E0 = -4.20 onto canonical `emax` (maximal drug effect), writing the algebraically identical ",
    "E = e0 - (e0 - emax) * Ce^N / (EC50^N + Ce^N); no value is altered. EC50 = 29.78 h and ",
    "Hill slope N = 1.41 (Table 3, natural scale). Solving E = -1 and E = -3 yields ",
    "AUC24TCF/MIC = 13.51 h and 57.71 h, matching the published targets of 13.48 h and 57.70 h ",
    "to within 0.23% and 0.02%. The index is formed as AUC_MARBOFLOXACIN / mic using total ",
    "tissue-cage fluid AUC24 (h*ug/mL) and the strain's MIC measured in tissue-cage fluid ",
    "(0.12 ug/mL, unchanged after 24 h exposure; consistent with the Discussion's ",
    "12.03 / 0.12 = 100.25 h at 2.5 mg/kg). The bacterial density bact (CFU/mL) is integrated as ",
    "d/dt(bact) = ln(10) * (effect / 24) * bact from the mean baseline load of 8.79 log10 CFU/mL ",
    "so that log10(bact) changes by exactly `effect` over 24 h. There is no structural PK ",
    "component: Zeng 2017 analysed tissue-cage fluid concentrations non-compartmentally in ",
    "WinNonlin 6.2 (Table 1; linear regression AUC24 = 4.76 * Dose + 0.5776, R^2 = 0.9812, ",
    "Figure 3), so exposure enters as the covariate AUC_MARBOFLOXACIN. Neither between-animal ",
    "variability nor a residual error magnitude was reported, so there are no eta parameters and ",
    "addSd is fixed at 0 for deterministic typical-value simulation."
  )
  reference <- paste(
    "Zeng QL, Mei X, Su J, Li XH, Xiong WG, Lu Y, Zeng ZL. (2017).",
    "Integrated pharmacokinetic-Pharmacodynamic (PK/PD) model to evaluate the in vivo",
    "antimicrobial activity of Marbofloxacin against Pasteurella multocida in piglets.",
    "BMC Veterinary Research 13:178.",
    "doi:10.1186/s12917-017-1099-z. PMID: 28619095. PMCID: PMC5471993.",
    "Model Equation 1 (Methods); Table 3 (sigmoid Emax parameters and targets);",
    "Table 1 and Figure 3 (non-compartmental TCF AUC24 and Cmax); Results (TCF MIC and baseline load).",
    sep = " "
  )
  vignette <- "Zeng_2017_marbofloxacin"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (marbofloxacin 24 h area under the tissue-cage fluid concentration-time curve, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_MARBOFLOXACIN")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Pasteurella multocida strain CVCC434 (in vivo, in piglet tissue-cage fluid)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ) # subcutaneous tissue-cage interstitial fluid
  )

  covariateData <- list(
    AUC_MARBOFLOXACIN = list(
      description = "Marbofloxacin 24 h area under the tissue-cage fluid concentration-time curve (AUC24TCF) after a single intramuscular dose",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Zeng 2017 Equation 1 defines the inhibitory sigmoid Emax driver Ce as the PK/PD index ",
        "AUC24TCF/MIC (h), using TOTAL tissue-cage fluid AUC24 (Table 1: 0.72 to 12.03 h*ug/mL ",
        "across 0.15 to 2.5 mg/kg IM) divided by the tissue-cage fluid MIC (0.12 ug/mL). Using ",
        "total TCF AUC24 directly against the TCF MIC is verified by the Discussion: 12.03 / 0.12 ",
        "= 100.25 h at 2.5 mg/kg, and (57.70 * 0.12 - 0.5776) / 4.76 = 1.333 mg/kg (printed as ",
        "1.34 mg/kg) from Figure 3's regression AUC24 = 4.76 * Dose + 0.5776 (R^2 = 0.9812). ",
        "Set to 0 for saline-treated control cages so the sigmoid term vanishes and the predicted ",
        "24 h change reduces to e0."
      ),
      source_name = "AUC24TCF (numerator of the PK/PD index AUC24TCF/MIC, Zeng 2017 Equation 1, Table 1, Table 3, and Figure 4)"
    )
  )

  population <- list(
    species = "pig (castrated crossbred piglets, Duroc x Landrace x Yorkshire; in vivo tissue-cage fluid)",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "~1 month at purchase, plus 1 week acclimatisation and 3-4 weeks post-implantation healing",
    weight_range = "14-18 kg",
    sex_female_pct = 0,
    disease_state = "Subcutaneous neck tissue-cage infection with Pasteurella multocida type B, serotype 2 (2 cages per piglet, 4 cages per group across 10 groups)",
    dose_range = "Single intramuscular injection of 10% marbofloxacin aqueous solution at 0.15, 0.3, 0.5, 0.8, 1.0, 1.3, 1.6, 2.0, and 2.5 mg/kg, plus saline control",
    regions = "China (South China Agricultural University, Guangzhou; piglets from Guangdong pig breeding farm)",
    organism = "Pasteurella multocida strain CVCC434 (type B, serotype 2; China Veterinary Culture Collection Centre, isolated from a piglet in Jiangsu, China); marbofloxacin MIC 0.12 ug/mL in tissue-cage fluid (unchanged after 24 h exposure)",
    notes = paste0(
      "Ethics approval 2015-A028 (Committee on the Ethics for Animal Experiments of South China ",
      "Agricultural University, 10 November 2015). Tissue cages were inoculated with 0.5 mL of ",
      "~2.0 x 10^8 CFU/mL P. multocida saline suspension 24 h before dosing, reaching a mean ",
      "baseline bacterial density of 8.79 +/- 0.22 log10 CFU/mL across all tissue cages; control ",
      "saline cages reached 9.17 log10 CFU/mL at 24 h, while treated groups fell by 0.72 to 3.85 ",
      "log10 CFU/mL (LOD 500 CFU/mL; Figure 1). TCF was sampled at 1, 3, 6, 9, 12, 24, 30, 36, ",
      "48, 72, and 96 h for HPLC-fluorescence PK (LLOQ 0.01 ug/mL; Figure 2 and Table 1) and at ",
      "0, 3, 6, 9, 12, and 24 h for bacterial counts. Protein binding across 0.05-2 ug/mL was ",
      "47.89 +/- 1.86% in TCF and 52.90 +/- 3.30% in serum (Table 2). Non-compartmental PK and ",
      "inhibitory sigmoid Emax PD analyses were performed in WinNonlin 6.2."
    )
  )

  ini({
    # Zeng 2017 Equation 1, as printed:
    #   E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # Methods define Emax as the change of bacterial load (log10 CFU/mL)
    # in the infected tissue-cage with no drug present, and E0 as the
    # maximum drug effect 24 h after i.m. administration. Table 3 gives
    # Emax = 0.05 and E0 = -4.20 log10 CFU/mL, and Figure 4 left panel
    # starts near 0 at Ce = 0 and descends toward -4 at high Ce.
    #
    # Canonical roles used in this file:
    #   e0   <- paper Emax = +0.05  (effect at zero exposure)
    #   emax <- paper E0   = -4.20  (maximal drug effect)
    # and model() writes the algebraically identical
    #   effect <- e0 - (e0 - emax) * aucmic^hill / (ec50^hill + aucmic^hill)
    # E is signed, so e0 and emax stay on the natural scale.
    #
    # Verification against Table 3 targets: solving effect = -1 and -3
    # gives Ce = 13.51 h and 57.71 h (published 13.48 h and 57.70 h).
    e0 <- 0.05
    label("Change in P. multocida count over 24 h with no drug present (log10 CFU/mL)") # Zeng 2017 Table 3, 'Emax (log10(CFU/mL))' = 0.05 (defined in Methods as drug-free change in infected tissue cage)
    emax <- -4.20
    label("Maximal change in P. multocida count over 24 h; negative = reduction (log10 CFU/mL)") # Zeng 2017 Table 3, 'E0(log10(CFU/mL))' = -4.20 (defined in Methods as maximum drug effect 24 h after i.m. administration)
    lec50 <- log(29.78)
    label("AUC24TCF/MIC producing half the maximal effect EC50 (h)") # Zeng 2017 Table 3, 'AUC24/MIC EC50(h)' = 29.78
    hill <- 1.41
    label("Hill coefficient N, steepness of the AUC24TCF/MIC effect curve (unitless)") # Zeng 2017 Table 3, 'Slope(N)' = 1.41 (natural scale in WinNonlin 6.2 inhibitory sigmoid Emax fit)

    # Measured property of the challenge strain in tissue-cage fluid, not an estimate.
    mic <- fixed(0.12)
    label("Marbofloxacin MIC against P. multocida CVCC434 in tissue-cage fluid (ug/mL)") # Zeng 2017 Results ('MIC of marbofloxacin for P. multocida'): 0.12 ug/mL ex vivo in TCF, unchanged after 24 h exposure; verified by Discussion 12.03/0.12 = 100.25 h

    # Experimental baseline bacterial density at dosing (24 h post-inoculation), not an estimate.
    log10_cfu0 <- fixed(8.79)
    label("log10 baseline P. multocida density in tissue-cage fluid at dosing (log10 CFU/mL)") # Zeng 2017 Results ('TC infection and in vivo kill curve of marbofloxacin'): 8.79 +/- 0.22 log10 CFU/mL averaged over all tissue cages

    # No residual SD is reported for the WinNonlin inhibitory sigmoid Emax fit.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Zeng 2017 (log10 CFU/mL)") # Zeng 2017 reports R^2 = 0.9279 only (Results and Figure 4), no residual SD
  })

  model({
    ec50 <- exp(lec50)

    # PK/PD index AUC24TCF/MIC (h)
    aucmic <- AUC_MARBOFLOXACIN / mic

    # Zeng 2017 Equation 1 with canonical parameter roles: signed 24 h
    # change in log10 CFU/mL, e0 at zero exposure and emax at saturation.
    effect <- e0 - (e0 - emax) * aucmic^hill / (ec50^hill + aucmic^hill)

    # Spread the 24 h change uniformly so log10(bact) moves by exactly
    # `effect` over a 24 h window:
    #   d(log10 N)/dt = effect / 24  =>  dN/dt = ln(10) * (effect / 24) * N
    d/dt(bact) <- log(10) * (effect / 24) * bact
    bact(0) <- 10^log10_cfu0

    # log10 CFU/mL with a 1 CFU/mL floor so the log stays finite.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
