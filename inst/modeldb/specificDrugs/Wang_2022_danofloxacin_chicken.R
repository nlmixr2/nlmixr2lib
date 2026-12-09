Wang_2022_danofloxacin_chicken <- function() {
  description <- paste0(
    "Preclinical (chicken, broiler, Mycoplasma gallisepticum-infected). Ex vivo sigmoid Emax PK/PD-index ",
    "model for the antimycoplasmal effect of danofloxacin against M. gallisepticum strain M19 in lung ",
    "tissue collected from infected broilers after a single 5 mg/kg oral dose. The effect E is the change ",
    "in log10 CCU/mL of M19 over a 24 h ex vivo incubation (positive = growth, negative = kill), driven by ",
    "the lung AUC24/MIC index. Wang 2022 writes E = Emax - (Emax - E0) * C^N / (C^N + EC50^N) with ",
    "INVERTED names: its Emax (+1.85) is the drug-free 24 h growth and its E0 (-6) is the maximal kill. ",
    "This file maps them to the canonical e0 (effect at zero exposure) and emax (effect at saturating ",
    "exposure); no value is changed, and the equation reproduces the paper's bacteriostatic, bactericidal ",
    "and eradication targets (20.09, 37.34 and 46.67 h). Exposure enters as the lung AUC over 24 h ",
    "(AUC_DANOFLOXACIN_LUNG) divided by the fixed strain-M19 MIC of 2 ug/mL. There is NO PK component: ",
    "Wang 2022 fitted a two-compartment first-order-absorption model in WinNonlin but printed only its ",
    "hybrid rate constants and CL/F, not the absorption rate constant or the volumes, so the PK model ",
    "cannot be reconstructed; supply AUC_DANOFLOXACIN_LUNG from the paper's Table 2 or another ",
    "danofloxacin PK model."
  )
  reference <- paste(
    "Wang S, Huang A, Gu Y, Li J, Huang L, Wang X, Tao Y, Liu Z, Wu C, Yuan Z, Hao H. (2022).",
    "Rational Use of Danofloxacin for Treatment of Mycoplasma gallisepticum in Chickens Based on",
    "the Clinical Breakpoint and Lung Microbiota Shift. Antibiotics (Basel) 11(3):403.",
    "doi:10.3390/antibiotics11030403. PMCID: PMC8944443.",
    "Model equation: Section 2.5.7 'PK-PD Integration and Modeling'. Parameter estimates and targets:",
    "Table 3. MIC: Section 3.2.1. Lung AUC24: Table 2.",
    sep = " "
  )
  vignette <- "Wang_2022_danofloxacin_chicken"

  units <- list(
    time = "h",
    dosing = "ug*h/mL (lung danofloxacin AUC over 24 h, supplied as a covariate)",
    concentration = "log10 CCU/mL (observation: change in M. gallisepticum titre over a 24 h ex vivo incubation)"
  )

  covariateData <- list(
    AUC_DANOFLOXACIN_LUNG = list(
      description = "Danofloxacin area under the lung-tissue concentration-time curve over 24 h (AUC24)",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Wang 2022 Table 2 reports the lung AUC24 after a single 5 mg/kg oral dose as 23.67 +/- 2.24 ",
        "h*ug/mL in M. gallisepticum-infected broilers (21.97 +/- 2.80 in healthy broilers), from a ",
        "two-compartment WinNonlin 5.2.1 fit to lung-tissue concentrations (unit printed as h*ug/mL ",
        "although the matrix is lung tissue). Divided inside model() by mic (2 ug/mL) to form the ",
        "AUC24/MIC index of Table 3, whose unit Wang 2022 prints as h. For a constant ex vivo ",
        "concentration C held over the 24 h incubation, AUC24 = 24 * C. Set to 0 for drug-free ",
        "records so the sigmoid term vanishes and the prediction reduces to e0."
      ),
      source_name = "AUC24 (Wang 2022 Table 2, Lung / Infected Group); C = AUC24/MIC in Section 2.5.7"
    )
  )

  population <- list(
    species = "chicken (broiler, Mycoplasma gallisepticum-infected; breed not reported)",
    n_subjects = 65L,
    n_studies = 1L,
    age_range = "three weeks old at the start of the PK study",
    weight_range = "500-550 g average body weight",
    sex_female_pct = 50,
    organism = "Mycoplasma gallisepticum strain M19 (field isolate, highly pathogenic in the chicken-embryo virulence test, Table S1); danofloxacin MIC 2 ug/mL in FM-4 broth and in healthy or infected lung tissue (Section 3.2.1)",
    system = "Ex vivo: lung tissue from infected broilers sampled 0-24 h after a single oral dose, inoculated with M19 and incubated at 37 degrees C; CCU counted at 0-48 h (Figure 3). The sigmoid is fitted to the 24 h change in log10 CCU/mL against AUC24/MIC",
    disease_state = "experimentally induced M. gallisepticum chronic respiratory disease (challenged with M19 for about one week until respiratory signs appeared)",
    dose_range = "danofloxacin 5 mg/kg single oral dose by gavage",
    regions = "China (Huazhong Agricultural University, Wuhan)",
    notes = "The 65 infected broilers are Group B of the PK study (13 sampling times x 5 birds, destructive sampling); a parallel 65-bird healthy Group A supplied healthy plasma and lung PK. Separate 165-bird clinical trial (Table 4) used five strains of different MIC and the PK/PD-derived regimen of 16.60 mg/kg once daily for 3 days."
  )

  ini({
    # =================================================================
    # Wang 2022 Table 3 -- sigmoid Emax PK/PD-index model (diseased lung)
    # =================================================================
    # Equation as printed (Section 2.5.7):
    #   E = Emax - (Emax - E0) * C^N / (C^N + EC50^N),  C = AUC24/MIC
    # With Table 3's values E(0) = Emax = +1.85 (drug-free growth over
    # 24 h; Figure 3's 0 ug/mL curve rises from 6 to 7.85 log10 CCU/mL)
    # and E(inf) = E0 = -6 (complete kill of the 6 log10 inoculum).
    # Inverting the printed form at E = 0, -3 and -4 returns 20.10, 37.37
    # and 46.67 h, matching Table 3's 20.09, 37.34 and 46.67 h; the
    # canonical-role reading (E(0) = E0) does not.
    #
    # Canonical roles used here:
    #   e0   <- Wang 2022 Emax = 1.85  (effect at zero exposure)
    #   emax <- Wang 2022 E0   = -6    (effect at saturating exposure)
    # model() writes the algebraically identical
    #   E = e0 - (e0 - emax) * C^N / (C^N + EC50^N)
    #
    # E is signed, so e0 and emax stay on the natural scale; EC50 and N
    # are strictly positive and carried as logs.
    e0 <- 1.85
    label("Change in M. gallisepticum titre over 24 h ex vivo at zero exposure; log10 CCU/mL (not stated)") # Wang 2022 Table 3, 'Emax (LgCCU/mL)' = 1.85 (drug-free growth; see comment block)
    emax <- -6
    label("Change in M. gallisepticum titre over 24 h ex vivo at saturating exposure; log10 CCU/mL (not stated)") # Wang 2022 Table 3, 'E0 (LgCCU/mL)' = -6 (maximal kill; Table 3 'Emax - E0' = 7.85)
    lec50 <- log(31.22)
    label("Log AUC24/MIC producing 50% of the maximal effect EC50 (h)") # Wang 2022 Table 3, 'EC50 (h)' = 31.22
    lhill <- log(2.67)
    label("Log Hill coefficient N (unitless)") # Wang 2022 Table 3, 'N' = 2.67

    # =================================================================
    # Minimum inhibitory concentration
    # =================================================================
    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(2)
    label("Danofloxacin MIC against M. gallisepticum strain M19 (ug/mL)") # Wang 2022 Section 3.2.1: 'The MICs of M19 to danofloxacin in FM-4 broth and lung tissue (healthy or infected) were 2 ug/mL'

    # =================================================================
    # Residual error
    # =================================================================
    # Wang 2022 reports point estimates only (no SE, no residual SD).
    addSd <- fixed(0)
    label("Additive residual SD on the change in log10 CCU/mL; not reported; log10 CCU/mL (not stated)") # Wang 2022 Table 3 prints no residual error
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Lung AUC24/MIC index (h); AUC_DANOFLOXACIN_LUNG in ug*h/mL, mic in ug/mL.
    ce <- AUC_DANOFLOXACIN_LUNG / mic

    # Wang 2022 sigmoid Emax with canonical roles. Cc is the change in
    # M. gallisepticum titre over a 24 h ex vivo incubation in lung tissue
    # (log10 CCU/mL; positive = growth, negative = kill).
    Cc <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
