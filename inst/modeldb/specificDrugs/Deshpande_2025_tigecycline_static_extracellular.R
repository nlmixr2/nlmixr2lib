Deshpande_2025_tigecycline_static_extracellular <- function() {
  description <- paste(
    "In vitro (static concentration-effect study, extracellular Mycobacterium avium",
    "reference strain ATCC 700898). Inhibitory sigmoid Emax model of the day-7",
    "bacterial burden against a static tigecycline concentration in Middlebrook 7H9",
    "broth with 10% OADC (Deshpande 2025 Table 2, 'Extracellular'). Algebraic model",
    "with no ODE and no time dependence: static tigecycline concentration enters as",
    "the covariate CONC_TIGECYCLINE_MGL (mg/L), matching the paper's mg/L EC50",
    "(5.31 mg/L; EC80 = 14.5 mg/L, equivalent to AUC0-24/MIC = 174 at MIC = 2 mg/L).",
    "No residual error was reported, so addSd is fixed at 0. Companion models:",
    "Deshpande_2025_tigecycline_static_intracellular (intracellular static assay),",
    "Deshpande_2025_tigecycline_hfs_atcc (ATCC 700898 HFS-MAC),",
    "Deshpande_2025_tigecycline_hfs_clinical (five clinical MAC strains HFS-MAC),",
    "and Deshpande_2025_tigecycline (human Monte Carlo PK model)."
  )
  reference <- paste(
    "Deshpande D, Srivastava S, Gumbo T.",
    "Tigecycline pharmacodynamics in the hollow fiber system of Mycobacterium",
    "avium-complex lung disease and the utility of MICs and time-kill studies in drug",
    "development.",
    "Front Pharmacol. 2025;16:1682477.",
    "doi:10.3389/fphar.2025.1682477. PMID 41311832. PMCID PMC12647067.",
    "Parameters from Table 2, Extracellular column; MIC from Table 1."
  )
  vignette <- "Deshpande_2025_tigecycline"
  units <- list(
    time = "day (day-7 readout; the model has no time dependence)",
    dosing = "mg/L (static tigecycline concentration, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("CONC_TIGECYCLINE_MGL")

  covariateData <- list(
    CONC_TIGECYCLINE_MGL = list(
      description = "Static in-vitro tigecycline concentration in Middlebrook 7H9 broth",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Deshpande 2025 Table 2 fitted the day-7 bacterial burden directly against",
        "static tigecycline concentration in mg/L (EC50 = 5.31 mg/L, EC80 = 14.5 mg/L).",
        "Tested concentrations: 0 to 128 mg/L (Methods). Set to 0 for drug-free",
        "controls so the sigmoid term vanishes and log_cfu equals Econ (10.83 log10 CFU/mL)."
      ),
      source_name = "tigecycline concentration (Methods, 'Static time-kill concentration-effect'; Table 2)"
    )
  )

  population <- list(
    species = "in vitro (static concentration-effect study; extracellular Mycobacterium avium ATCC 700898)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Mycobacterium avium reference strain ATCC 700898 (log-phase growth); tigecycline MIC 2 mg/L with a 3-tube-dilution trailing effect (Table 1)",
    system = paste(
      "Static 12-well tissue culture plate assay: ATCC 700898 in log-phase growth",
      "at ~10^5 CFU/mL co-incubated with tigecycline at 0-128 mg/L in Middlebrook",
      "7H9 broth supplemented with 10% OADC for 7 days (three replicates per",
      "concentration), washed, serially diluted, and plated on Middlebrook 7H10",
      "agar with 10% OADC for 10 days at 37 C."
    ),
    disease_state = "in vitro extracellular Mycobacterium avium-complex concentration-effect study",
    dose_range = "tigecycline 0 to 128 mg/L, static for 7 days",
    regions = "USA (Baylor University Medical Center, Dallas, TX)",
    notes = paste(
      "The number of discrete concentration levels in the 0-128 mg/L range is not",
      "stated, so n_subjects is NA. Table 2 also reports kill below B0 at Emax =",
      "1.45 +/- 0.05 log10 CFU/mL, EC80 = 14.5 +/- 1.17 mg/L (equivalent to",
      "AUC0-24/MIC = 174 at MIC 2 mg/L), and r2 = 0.99."
    )
  )

  ini({
    # Deshpande 2025 Table 2, Extracellular column (r2 = 0.99).
    # Inhibitory sigmoid Emax model: log_cfu = Econ - Emax * C^H / (C^H + EC50^H).
    le0 <- log(10.83)
    label("Day-7 bacterial burden in non-treated control Econ (log10 CFU/mL)") # Table 2, Extracellular, Econ = 10.83 +/- 0.23 log10 CFU/mL
    lemax <- log(10.0)
    label("Maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 2, Extracellular, Emax = 10.0 +/- 0.37 log10 CFU/mL
    hill <- 1.38
    label("Hill coefficient H (unitless)") # Table 2, Extracellular, H = 1.38 +/- 0.14
    lec50 <- log(5.31)
    label("Concentration at half-maximal effect EC50 (mg/L)") # Table 2, Extracellular, EC50 = 5.31 +/- 0.43 mg/L

    # Table 2 reports parameter SEs and r2 only; no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported (log10 CFU/mL)") # Table 2 reports SE and r2 = 0.99 only, no residual SD
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    conc <- CONC_TIGECYCLINE_MGL

    # Inhibitory sigmoid Emax model of day-7 extracellular MAC burden.
    log_cfu <- e0 - emax * conc^hill / (conc^hill + ec50^hill)
    log_cfu ~ add(addSd)
  })
}
