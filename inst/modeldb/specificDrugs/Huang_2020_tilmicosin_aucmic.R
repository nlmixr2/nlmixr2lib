Huang_2020_tilmicosin_aucmic <- function() {
  description <- "In vitro (Mycoplasma hyopneumoniae strain ATCC 25934). Inhibitory sigmoid Emax PK/PD-index model for the anti-mycoplasma effect of tilmicosin against M. hyopneumoniae ATCC 25934 in Huang 2020's in vitro dynamic model simulating tilmicosin in porcine lung epithelial lining fluid, driven by the AUC0-96h/MIC index. Huang 2020 Section 2.6 fits E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N) in WinNonlin, where E is the SIGNED change in mycoplasma count in log10(CFU/mL) over the 96 h after a single dose (NEGATIVE = reduction) and Ce is the PK/PD index. THE PAPER'S LABELS ARE REVERSED RELATIVE TO THIS PACKAGE: Huang 2020 defines its Emax as the change in the drug-free control and its E0 as the largest anti-mycoplasma effect. This file maps the paper's Emax to e0 (the effect at zero exposure) and the paper's E0 to emax (the effect at saturating exposure), so the model equation reads e0 - (e0 - emax) * f, identical in form to the printed one. Parameters from Huang 2020 Table 2, AUC0-96h/MIC row: paper Emax = -0.30 log10(CFU/mL) (here e0), paper E0 = -5.28 log10(CFU/mL) (here emax), EC50 = 91.93 h, Hill N = 1.65 (R^2 = 0.99, the index the paper selected as best). The index is formed as the covariate AUC_TILMICOSIN (the 0-96 h AUC of the dose group, h*ug/mL) divided by the parameter mic = 1.6 ug/mL (broth microdilution at the 10^6 and 10^7 CFU/mL inocula); dividing the Table 1 AUCs by 1.6 reconstructs the Figure 5A index values. The bacterial density bacteria (linear CFU/mL) is integrated as d/dt(bacteria) = ln(10) * (E / 96) * bacteria so that log10(bacteria) changes by exactly E across the 96 h study period; the model is defined only over 0-96 h after the single dose. There is no PK compartment: Huang 2020 did not print the apparatus volume or the injected in vitro doses, so the exposure is supplied as a covariate. Sibling model from the same paper: Huang_2020_tilmicosin_cmaxmic (the same structure on Cmax/MIC). No between-replicate variability or residual error magnitude was reported, so no eta parameters are present and addSd is FIXED at 0."
  reference <- paste(
    "Huang Z, Hu Z, Zheng H, Xia X, Gu X, Shen X, Yang H, Ding H. (2020).",
    "The PK/PD Integration and Resistance of Tilmicosin against",
    "Mycoplasma hyopneumoniae. Pathogens 9(6):487.",
    "doi:10.3390/pathogens9060487. PMCID: PMC7350388.",
    "Model equation: Section 2.6. Parameter estimates: Table 2,",
    "AUC0-96h/MIC row. Exposures: Table 1. MIC: Section 3.1.",
    "Fitted curve: Figure 5A. Dynamic time-kill data: Figure 3.",
    sep = " "
  )
  vignette <- "Huang_2020_tilmicosin"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (tilmicosin 0-96 h AUC of the dose group, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_TILMICOSIN")

  compartmentData <- list(
    bacteria = list(
      analyte = "Mycoplasma hyopneumoniae strain ATCC 25934",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_TILMICOSIN = list(
      description = "Tilmicosin area under the concentration-time curve from 0 to 96 h after the single dose, in the external-compartment medium of the in vitro dynamic model",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-invariant within a run: one value per dose group, because each group received a single dose and the effect is defined over the whole 0-96 h period. Huang 2020 Table 1 prints 47.2, 119.6, 190.4, 260.5, 357.9, 513.9, 715.4 and 896.6 h*mg/L for the 10, 20, 40, 60, 80, 120, 160 and 200 mg groups. Set to 0 for the drug-free control so the sigmoid term vanishes and the predicted 96 h change equals e0.",
      source_name = "AUC (Huang 2020 Table 1; numerator of AUC0-96h/MIC in Section 2.6 and Table 2)"
    )
  )

  population <- list(
    species = "in vitro (Mycoplasma hyopneumoniae strain ATCC 25934 culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Mycoplasma hyopneumoniae standard strain ATCC 25934 (Chinese Veterinary Microorganism Culture Collection Center, Beijing); tilmicosin MIC = 1.6 ug/mL by broth microdilution at 10^6 and 10^7 CFU/mL inocula (0.8 ug/mL at 10^5), 3.2-6.4 ug/mL by agar dilution",
    system = "In vitro dynamic model: an absorption chamber feeding a central chamber of 300 mL medium (external compartment) holding a 10 mL dialysis tube (internal compartment) with the mycoplasma culture, supplied from a fresh-medium reservoir and draining to waste by peristaltic pump at 0.29 mL/min, designed to reproduce the porcine lung epithelial-lining-fluid tilmicosin absorption half-life of 12.17 h and elimination half-life of 17.16 h",
    starting_inoculum = "10^7 CFU/mL in the internal compartment (Discussion); Figure 3 shows 7.3-7.8 log10 CFU/mL at time 0",
    dose_range = "Drug-free control plus eight single doses labelled 10, 20, 40, 60, 80, 120, 160 and 200 mg; AUC0-96h 47.2-896.6 h*ug/mL and Cmax 1.09-16.5 ug/mL (Table 1)",
    sampling = "Drug: 1, 3, 6, 9, 12, 24, 36, 48, 72 and 96 h from the external compartment. Counts: before dosing and at 6, 12, 24, 36, 48, 72 and 96 h from the internal compartment; triplicate experiments",
    disease_state = "Not applicable (in vitro culture)",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "Huang 2020 Table 2 also fits the same model against Cmax/MIC (packaged as Huang_2020_tilmicosin_cmaxmic). %T>MIC was also examined (Figure 5C, R^2 = 0.91) but no parameters were reported for it. The paper's headline AUC0-96h/MIC targets are 70.55 h for a 2 log10 and 96.72 h for a 3 log10 CFU/mL reduction; the Table 2 parameters invert to 61.7 h and 101.9 h (see the validation article)."
  )

  ini({
    # Huang 2020 Section 2.6: E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N),
    # with Emax = change in the drug-free control and E0 = largest effect.
    # Mapped here as e0 = paper Emax, emax = paper E0. Both are signed
    # changes in log10 CFU/mL, so both stay on the natural scale.
    e0 <- -0.30
    label("Change in mycoplasma count over 96 h at zero exposure e0 (log10 CFU/mL)") # Huang 2020 Table 2, AUC0-96h/MIC row, 'Emax' = -0.30 (defined in Section 2.6 as the control-group change)
    emax <- -5.28
    label("Maximal change in mycoplasma count over 96 h emax; negative = reduction (log10 CFU/mL)") # Huang 2020 Table 2, AUC0-96h/MIC row, 'E0' = -5.28 (defined in Section 2.6 as the largest anti-mycoplasma effect)
    lec50 <- log(91.93)
    label("Log AUC0-96h/MIC producing half the maximal effect EC50 (h)") # Huang 2020 Table 2, AUC0-96h/MIC row, EC50 = 91.93
    lhill <- log(1.65)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Huang 2020 Table 2, AUC0-96h/MIC row, Hill's slope = 1.65

    # Measured property of the challenge strain, not estimated.
    mic <- fixed(1.6)
    label("Tilmicosin MIC against M. hyopneumoniae ATCC 25934; broth microdilution (ug/mL)") # Huang 2020 Section 3.1: 1.6 ug/mL at 10^6 and 10^7 CFU/mL by microdilution

    # Experimental design input, not an estimated parameter.
    log10_cfu0 <- fixed(7)
    label("log10 starting mycoplasma density in the dialysis tube (log10 CFU/mL)") # Huang 2020 Discussion: inoculum in the in vitro dynamic model was 10^7 CFU/mL

    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Huang 2020 (log10 CFU/mL)") # Huang 2020 Table 2 reports R^2 only, no residual SD
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index: 0-96 h AUC divided by the MIC.
    aucmic <- AUC_TILMICOSIN / mic

    # Signed change in log10(CFU/mL) accrued over the 96 h study period.
    eff_log10 <- e0 - (e0 - emax) * aucmic^hill / (ec50^hill + aucmic^hill)

    # Spread the change uniformly so log10(bacteria) changes by exactly
    # eff_log10 between 0 and 96 h.
    d/dt(bacteria) <- log(10) * (eff_log10 / 96) * bacteria
    bacteria(0) <- 10^log10_cfu0

    log_cfu <- log10(bacteria + 1)
    log_cfu ~ add(addSd)
  })
}
