Luo_2021_ceftiofur <- function() {
  description <- paste0(
    "Veterinary (pig). Ex vivo inhibitory sigmoid Emax PK/PD-integration model for the ",
    "antibacterial effect of a ceftiofur hydrochloride oily suspension (measured as its active ",
    "metabolite desfuroylceftiofur, DFC) against Streptococcus suis strain cvcc 607 incubated for ",
    "24 h in PULMONARY EPITHELIAL LINING FLUID (PELF) sampled from S. suis-infected pigs after a ",
    "single 5 mg/kg intramuscular dose. Luo 2021 equation (PK-PD integration): ",
    "E = Emax - (Emax - E0) * C^N / (C^N + EC50^N), where E is the SIGNED change in log10 CFU/mL ",
    "over the 24 h incubation (positive = net growth, negative = net kill) and C is the PK/PD ",
    "index AUC0-24h/MIC (h). In that equation the paper's Emax is the value at zero exposure ",
    "(control growth, 1.68) and its E0 the value at saturating exposure (maximum kill, -5.14), ",
    "the reverse of the usual naming; this file uses e0 = 1.68 for the zero-exposure change and ",
    "imax = 6.82 for the printed span 'Emax - E0', and writes the algebraically identical ",
    "E = e0 - imax * C^N / (C^N + EC50^N). Parameters from Luo 2021 Table 4: Emax = 1.68, ",
    "E0 = -5.14, Emax - E0 = 6.82 log10 CFU/mL, EC50 = 8.24 h, N = 4.83. The index is formed in ",
    "model() as AUC_CEFTIOFUR / mic with the ceftiofur MIC of 0.25 ug/mL that the paper states it ",
    "used for the PK-PD modelling. The bacterial density bact (CFU/mL) is integrated as ",
    "d/dt(bact) = ln(10) * (E / 24) * bact so log10(bact) changes by exactly E over each 24 h ",
    "window. No PK component: Luo 2021 analysed plasma and PELF DFC non-compartmentally ",
    "(Table 1) and published no structural PK model, so exposure enters as the covariate ",
    "AUC_CEFTIOFUR. Neither between-animal variability nor a residual error magnitude was ",
    "reported (the +/- values in Table 4 are SDs of the estimates), so there are no etas and ",
    "addSd is fixed at 0."
  )
  reference <- paste(
    "Luo W, Wang D, Qin H, Chen D, Pan Y, Qu W, Huang L, Xie S.",
    "Formulation of a rational dosage regimen of ceftiofur hydrochloride oily suspension by",
    "pharmacokinetic-pharmacodynamic (PK-PD) model for treatment of swine Streptococcus suis",
    "infection. J Vet Sci. 2021;22(6):e41. doi:10.4142/jvs.2021.22.e41. PMCID: PMC8636649.",
    "Model equation from Materials and Methods, 'PK-PD integration'; parameter values from",
    "Table 4; MIC from Results, 'Antimicrobial susceptibility', and Discussion.",
    sep = " "
  )
  vignette <- "Luo_2021_ceftiofur"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (ceftiofur AUC over a 24 h window, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_CEFTIOFUR")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Streptococcus suis strain cvcc 607",
      units = "CFU/mL",
      specimen = "epithelial lining fluid",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_CEFTIOFUR = list(
      description = "Ceftiofur (as desfuroylceftiofur) area under the concentration-time curve over the 24 h exposure window (AUC0-24h), the numerator of the PK/PD index AUC0-24h/MIC",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Luo 2021 defines the sigmoid Emax driver C as the ex vivo AUC0-24h/MIC ratio (h) and ",
        "converts a target ratio back to exposure in its dose equation by multiplying by the MIC, ",
        "so AUC_CEFTIOFUR = (AUC0-24h/MIC) * mic with mic = 0.25 ug/mL. The paper does not say how ",
        "it computed the ratio for each ex vivo PELF sample, and the reading AUC0-24h = 24 h * C ",
        "(C the sample's DFC concentration) does not reproduce its Figure 4 kill curves; see the ",
        "vignette Assumptions and deviations. Set to 0 for drug-free control PELF so the sigmoid ",
        "term vanishes and the predicted 24 h change reduces to e0."
      ),
      source_name = "AUC0-24h (numerator of the PK/PD index AUC0-24h/MIC, Luo 2021 'PK-PD integration' and Table 4)"
    )
  )

  population <- list(
    species = "pig (castrated male, ex vivo pulmonary epithelial lining fluid)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "12-13 weeks",
    weight_range = "22-25 kg",
    sex_female_pct = 0,
    disease_state = "Streptococcus suis (strain cvcc 607) infection by oral gavage of 100 mL of a 10^9 CFU/mL suspension",
    dose_range = "single intramuscular dose of ceftiofur hydrochloride oily suspension 5 mg/kg",
    regions = "China (Huazhong Agricultural University, Wuhan)",
    organism = "Streptococcus suis strain cvcc 607, the most pathogenic of three strains in a mouse lethality test; ceftiofur MIC 0.25 ug/mL and MBC 0.5 ug/mL in TSB broth and in PELF; desfuroylceftiofur MIC 0.125 ug/mL and MBC 0.5 ug/mL",
    notes = paste0(
      "Twelve pigs were randomised to an infected and a healthy group (n = 6 each); the ex vivo ",
      "PK/PD fit uses PELF from the six infected pigs, sampled by bronchoscopic lavage of the ",
      "right middle lobe at 0-120 h after the dose. Ex vivo time-kill: S. suis cvcc 607 at a ",
      "starting inoculum of about 10^6 CFU/mL incubated in each PELF sample, counted at 1, 2, ",
      "4, 8, 12 and 24 h (limit of detection 10 CFU/mL). Table 4 parameters are reported as ",
      "mean +/- SD. The bacteriostatic, bactericidal and eradication targets (E = 0, -3, -4) ",
      "are AUC0-24h/MIC = 6.54, 9.69 and 11.49 h (the abstract; Table 4 prints 9.96 and the ",
      "Results text 9.49 for the bactericidal target, and only 9.69 is consistent with the ",
      "Table 4 curve parameters)."
    )
  )

  ini({
    # Luo 2021 'PK-PD integration' equation as printed:
    #   E = Emax - (Emax - E0) * C^N / (C^N + EC50^N)
    # E is the SIGNED 24 h change in log10 CFU/mL. It equals the paper's
    # Emax at zero exposure and the paper's E0 at saturating exposure, so
    # the paper's Emax is the canonical zero-exposure value e0 here and the
    # printed span 'Emax - E0' is the drug effect magnitude imax.
    le0 <- log(1.68)
    label("Change in bacterial count in drug-free control PELF over 24 h E0 (log10 CFU/mL)") # Luo 2021 Table 4, Emax = 1.68 +/- 0.32 (the zero-exposure term of the printed equation)

    limax <- log(6.82)
    label("Maximum antibacterial effect Imax, the span from control growth to maximum kill (log10 CFU/mL)") # Luo 2021 Table 4, Emax-E0 = 6.82 +/- 0.87 (= 1.68 - (-5.14))

    lic50 <- log(8.24)
    label("AUC0-24h/MIC producing half the maximum effect IC50 (h)") # Luo 2021 Table 4, EC50 = 8.24 +/- 1.36

    lhill <- log(4.83)
    label("Hill coefficient N, steepness of the AUC0-24h/MIC effect curve (unitless)") # Luo 2021 Table 4, N = 4.83 +/- 0.34

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(0.25)
    label("Ceftiofur MIC against S. suis cvcc 607 used for the PK-PD modelling (ug/mL)") # Luo 2021 Results 'Antimicrobial susceptibility': CEF MIC 0.25 ug/mL in TSB and PELF; Discussion: the higher MIC of CEF was selected in the PK-PD modeling

    # Experimental design input, not an estimate.
    log10_cfu0 <- fixed(log10(1e6))
    label("log10 starting bacterial density in the ex vivo incubation (log10 CFU/mL)") # Luo 2021 'In vitro and ex vivo time-killing study': starting inoculum 10^6 CFU/mL; ex vivo curves determined as described above

    # No residual SD is reported for the PK/PD-integration fit.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported in Luo 2021 (unitless)") # Luo 2021 Table 4 reports mean +/- SD of the estimates only
  })

  model({
    e0 <- exp(le0)
    imax <- exp(limax)
    ic50 <- exp(lic50)
    hill <- exp(lhill)

    # PK/PD index AUC0-24h/MIC (h)
    aucmic <- AUC_CEFTIOFUR / mic

    # Luo 2021 sigmoid Emax equation written with canonical roles; signed
    # 24 h change in log10 CFU/mL (e0 - imax = -5.14 at saturation).
    effect <- e0 - imax * aucmic^hill / (aucmic^hill + ic50^hill)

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
