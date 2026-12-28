Deshpande_2025_tigecycline_static_intracellular <- function() {
  description <- paste(
    "In vitro (static concentration-effect study, intracellular Mycobacterium avium",
    "reference strain ATCC 700898 in THP-1 monocytes). Inhibitory sigmoid Emax",
    "model of the day-7 intracellular bacterial burden against a static tigecycline",
    "concentration in RPMI-1640 medium (Deshpande 2025 Table 2, 'Intracellular').",
    "Algebraic model with no ODE and no time dependence: static tigecycline",
    "concentration enters as the covariate CONC_TIGECYCLINE_MGL (mg/L), matching",
    "the paper's mg/L EC50 (0.01 mg/L, 531-fold lower than extracellular; EC80 =",
    "0.38 mg/L, equivalent to AUC0-24/MIC = 4.56 at MIC = 2 mg/L). No residual",
    "error was reported, so addSd is fixed at 0. Companion models:",
    "Deshpande_2025_tigecycline_static_extracellular (extracellular static assay),",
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
    "Parameters from Table 2, Intracellular column; MIC from Table 1."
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
      description = "Static in-vitro tigecycline concentration in RPMI-1640 medium",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Deshpande 2025 Table 2 fitted the day-7 intracellular bacterial burden",
        "directly against static tigecycline concentration in mg/L (EC50 = 0.01 mg/L,",
        "EC80 = 0.38 mg/L). Tested concentrations: 0 to 8 mg/L (Methods). Set to 0",
        "for drug-free controls so the sigmoid term vanishes and log_cfu equals Econ",
        "(7.19 log10 CFU/mL)."
      ),
      source_name = "tigecycline concentration (Methods, 'Static time-kill concentration-effect'; Table 2)"
    )
  )

  population <- list(
    species = "in vitro (static concentration-effect study; intracellular Mycobacterium avium ATCC 700898 in THP-1 monocytes)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Mycobacterium avium reference strain ATCC 700898 inside PMA-differentiated human THP-1 monocytes (ATCC TIB-202); tigecycline MIC 2 mg/L (Table 1)",
    system = paste(
      "Static 12-well tissue culture plate assay: adhered THP-1 monocytes infected",
      "with ATCC 700898 co-incubated with tigecycline dissolved in RPMI-1640 at",
      "0-8 mg/L for 7 days (three replicates per concentration), followed by cell",
      "lysis and CFU quantitation on Middlebrook 7H10 agar."
    ),
    disease_state = "in vitro intracellular Mycobacterium avium-complex concentration-effect study",
    dose_range = "tigecycline 0 to 8 mg/L, static for 7 days",
    regions = "USA (Baylor University Medical Center, Dallas, TX)",
    notes = paste(
      "The number of discrete concentration levels in the 0-8 mg/L range is not",
      "stated, so n_subjects is NA. Table 2 also reports kill below B0 at Emax =",
      "4.46 +/- 0.17 log10 CFU/mL, EC80 = 0.38 +/- 0.77 mg/L (equivalent to",
      "AUC0-24/MIC = 4.56 at MIC 2 mg/L), and r2 = 0.98."
    )
  )

  ini({
    # Deshpande 2025 Table 2, Intracellular column (r2 = 0.98).
    # Inhibitory sigmoid Emax model: log_cfu = Econ - Emax * C^H / (C^H + EC50^H).
    le0 <- log(7.19)
    label("Day-7 bacterial burden in non-treated control Econ (log10 CFU/mL)") # Table 2, Intracellular, Econ = 7.19 +/- 0.12 log10 CFU/mL
    lemax <- log(4.33)
    label("Maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 2, Intracellular, Emax = 4.33 +/- 0.1 log10 CFU/mL
    hill <- 0.38
    label("Hill coefficient H (unitless)") # Table 2, Intracellular, H = 0.38 +/- 0.17
    lec50 <- log(0.01)
    label("Concentration at half-maximal effect EC50 (mg/L)") # Table 2, Intracellular, EC50 = 0.01 +/- 0.02 mg/L

    # Table 2 reports parameter SEs and r2 only; no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported (log10 CFU/mL)") # Table 2 reports SE and r2 = 0.98 only, no residual SD
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    conc <- CONC_TIGECYCLINE_MGL

    # Inhibitory sigmoid Emax model of day-7 intracellular MAC burden.
    log_cfu <- e0 - emax * conc^hill / (conc^hill + ec50^hill)
    log_cfu ~ add(addSd)
  })
}
