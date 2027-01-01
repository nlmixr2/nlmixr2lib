Deshpande_2025_tigecycline_hfs_clinical <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of Mycobacterium avium-complex lung disease,",
    "HFS-MAC, five clinical MAC isolates in THP-1 monocytes: two M. avium and three",
    "M. intracellulare, MICs 1 to 8 mg/L). Co-modeled exposure-response model for",
    "once-daily tigecycline monotherapy (Deshpande 2025 Table 4, Figure 3D): on each",
    "sampling day (2, 7, 10, 14, 21 and 28) the signed microbial kill below the",
    "day-0 burden B0 (positive = kill below B0, negative = net growth above B0, in",
    "log10 CFU/mL) is a sigmoid Emax function of the AUC0-24/MIC exposure, with",
    "Econ < 0 (growth in non-treated controls) and Emax > 0 (maximal increase in",
    "kill above control): Cc = Econ + Emax * X^H / (X^H + EC50^H). The model is",
    "algebraic: it has no ODE, the day-specific parameter set is selected from the",
    "simulation time in days, and predictions are defined only at the six sampling",
    "days over the tested exposure range (AUC0-24/MIC 0 to 141). Exposure enters as",
    "the covariates AUC_TIGECYCLINE (mg*h/L) and MIC (mg/L), which the model divides",
    "to form AUC0-24/MIC. Across the six days EC50 is stable (CV = 18.18%) and the",
    "mean EC80 is AUC0-24/MIC = 33.65 (the efficacy target carried into the human",
    "Monte Carlo model Deshpande_2025_tigecycline). No residual error was reported,",
    "so addSd is fixed at 0."
  )
  reference <- paste(
    "Deshpande D, Srivastava S, Gumbo T.",
    "Tigecycline pharmacodynamics in the hollow fiber system of Mycobacterium",
    "avium-complex lung disease and the utility of MICs and time-kill studies in drug",
    "development.",
    "Front Pharmacol. 2025;16:1682477.",
    "doi:10.3389/fphar.2025.1682477. PMID 41311832. PMCID PMC12647067.",
    "Per-day sigmoid Emax parameters from Table 4; exposures from Figure 3A-3D;",
    "isolate MICs from Table 1."
  )
  vignette <- "Deshpande_2025_tigecycline"
  units <- list(
    time = "day",
    dosing = "none (tigecycline AUC0-24 and isolate MIC are supplied as covariates)",
    concentration = "log10 CFU/mL (observation Cc: signed microbial kill below B0; positive = kill, negative = growth)"
  )

  depends <- c("AUC_TIGECYCLINE", "MIC")

  covariateData <- list(
    AUC_TIGECYCLINE = list(
      description = "Tigecycline area under the concentration-time curve over one 24 h dosing interval (AUC0-24) in the hollow-fiber central compartment (or epithelial lining fluid in translation)",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Deshpande 2025 Figure 3A prints the achieved HFS-MAC AUC0-24 for the five",
        "clinical isolates: S1 = 140.5, S2 = 54.05, S3 = 20.02, S4 = 20.03 and",
        "D5 (S5) = 41.75 mg*h/L, giving AUC0-24/MIC values of 141, 27, 20, 2.5 and",
        "10 against the Table 1 MICs. Set to 0 for non-treated controls so the",
        "sigmoid term vanishes and Cc equals Econ (negative = control growth above B0)."
      ),
      source_name = "AUC (Figure 3A); numerator of AUC0-24/MIC (Figure 3D, Table 4)"
    ),
    MIC = list(
      description = "Tigecycline MIC against the challenge clinical MAC isolate by CLSI broth microdilution in CAMHB with 5% OADC",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Deshpande 2025 Table 1: S1 = 1, S2 = 2, S3 = 1, S4 = 8 and D5 (S5) = 4 mg/L",
        "(all with a 3-tube-dilution trailing effect). Must be positive."
      ),
      source_name = "Minimum inhibitory concentration (Table 1)"
    )
  )

  population <- list(
    species = "in vitro (hollow fiber system, five clinical Mycobacterium avium-complex isolates in THP-1 monocytes)",
    n_subjects = 10L,
    n_studies = 1L,
    organism = paste(
      "Five clinical MAC isolates (two M. avium, three M. intracellulare): S1",
      "(MIC 1 mg/L), S2 (2 mg/L), S3 (1 mg/L), S4 (8 mg/L) and D5/S5 (4 mg/L);",
      "selected to mirror clinical response heterogeneity to guideline-based therapy"
    ),
    system = paste(
      "Ten HFS-MAC cellulosic cartridges (FiberCell): each of the five clinical",
      "isolates had one non-treated control (AUC/MIC = 0) and one tigecycline",
      "treated unit receiving once-daily dosing at one of four target AUCs, yielding",
      "six AUC0-24/MIC ratios across the panel (0, 2.5, 10, 20, 27 and 141). Day-0",
      "burden B0 ranged from 4.8 to 5.73 log10 CFU/mL across isolates; bacterial",
      "burden on Middlebrook 7H10 agar was sampled on days 2, 7, 10, 14, 21 and 28",
      "and expressed as kill below B0 to account for isolate-specific B0 and Econ."
    ),
    disease_state = "in vitro intracellular Mycobacterium avium-complex lung disease model (multi-strain panel)",
    dose_range = "Once-daily tigecycline achieving AUC0-24 of 20.02-140.5 mg*h/L (AUC0-24/MIC 2.5-141) plus paired non-treated controls (0), for 28 days",
    regions = "USA (Baylor University Medical Center, Dallas, TX)",
    notes = paste(
      "Co-modeled across all five clinical isolates on each sampling day (Craig",
      "and Andes design). EC50 and H did not differ significantly across sampling",
      "days (p = 0.985; EC50 CV = 18.18%). Mean EC80 across the six days is",
      "AUC0-24/MIC = 33.65 (95% CI 23.73-43.96), with day-28 Emax = 4.84 log10",
      "CFU/mL (net kill below B0 = 2.38 log10 CFU/mL at saturating exposure)."
    )
  )

  ini({
    # Deshpande 2025 Table 4 (Figure 3D): microbial kill below B0 (log10 CFU/mL)
    # versus AUC0-24/MIC across five clinical MAC isolates co-modeled per day.
    # Because positive values denote kill below B0 and negative values denote
    # growth above B0, Econ is negative (kept on the natural scale) and the
    # sigmoid term adds to Econ: Cc = e0 + emax * X^hill / (X^hill + ec50^hill).
    e0_d2 <- -0.02
    label("Day 2 non-treated control kill below B0, Econ (log10 CFU/mL)") # Table 4, Day 2, Econ = -0.02 (SEM 0.12)
    lemax_d2 <- log(0.74)
    label("Day 2 maximal kill span above control Emax (log10 CFU/mL)") # Table 4, Day 2, Emax = 0.74 (SEM 0.22)
    hill_d2 <- 14.18
    label("Day 2 Hill coefficient H (unitless)") # Table 4, Day 2, H = 14.18 (SEM 20.10)
    lec50_d2 <- log(22.91)
    label("Day 2 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 4, Day 2, EC50 = 22.91 (SEM 4.95)

    e0_d7 <- -0.57
    label("Day 7 non-treated control kill below B0, Econ (log10 CFU/mL)") # Table 4, Day 7, Econ = -0.57 (SEM 0.12)
    lemax_d7 <- log(1.62)
    label("Day 7 maximal kill span above control Emax (log10 CFU/mL)") # Table 4, Day 7, Emax = 1.62 (SEM 0.33)
    hill_d7 <- 1.50
    label("Day 7 Hill coefficient H (unitless)") # Table 4, Day 7, H = 1.50 (SEM 1.18)
    lec50_d7 <- log(19.89)
    label("Day 7 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 4, Day 7, EC50 = 19.89 (SEM 8.50)

    e0_d10 <- -1.31
    label("Day 10 non-treated control kill below B0, Econ (log10 CFU/mL)") # Table 4, Day 10, Econ = -1.31 (SEM 0.13)
    lemax_d10 <- log(2.45)
    label("Day 10 maximal kill span above control Emax (log10 CFU/mL)") # Table 4, Day 10, Emax = 2.45 (SEM 0.31)
    hill_d10 <- 1.39
    label("Day 10 Hill coefficient H (unitless)") # Table 4, Day 10, H = 1.39 (SEM 0.65)
    lec50_d10 <- log(14.24)
    label("Day 10 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 4, Day 10, EC50 = 14.24 (SEM 4.22)

    e0_d14 <- -1.86
    label("Day 14 non-treated control kill below B0, Econ (log10 CFU/mL)") # Table 4, Day 14, Econ = -1.86 (SEM 0.12)
    lemax_d14 <- log(3.15)
    label("Day 14 maximal kill span above control Emax (log10 CFU/mL)") # Table 4, Day 14, Emax = 3.15 (SEM 0.25)
    hill_d14 <- 3.12
    label("Day 14 Hill coefficient H (unitless)") # Table 4, Day 14, H = 3.12 (SEM 1.21)
    lec50_d14 <- log(21.29)
    label("Day 14 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 4, Day 14, EC50 = 21.29 (SEM 2.26)

    e0_d21 <- -2.29
    label("Day 21 non-treated control kill below B0, Econ (log10 CFU/mL)") # Table 4, Day 21, Econ = -2.29 (SEM 0.16)
    lemax_d21 <- log(4.53)
    label("Day 21 maximal kill span above control Emax (log10 CFU/mL)") # Table 4, Day 21, Emax = 4.53 (SEM 0.33)
    hill_d21 <- 10.08
    label("Day 21 Hill coefficient H (unitless)") # Table 4, Day 21, H = 10.08 (SEM 3.10)
    lec50_d21 <- log(23.63)
    label("Day 21 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 4, Day 21, EC50 = 23.63 (SEM 1.16)

    e0_d28 <- -2.46
    label("Day 28 non-treated control kill below B0, Econ (log10 CFU/mL)") # Table 4, Day 28, Econ = -2.46 (SEM 0.30)
    lemax_d28 <- log(4.84)
    label("Day 28 maximal kill span above control Emax (log10 CFU/mL)") # Table 4, Day 28, Emax = 4.84 (SEM 0.64)
    hill_d28 <- 14.70
    label("Day 28 Hill coefficient H (unitless)") # Table 4, Day 28, H = 14.70 (SEM 17.39)
    lec50_d28 <- log(25.09)
    label("Day 28 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 4, Day 28, EC50 = 25.09 (SEM 2.57)

    # Table 4 reports parameter SEMs, r2 and AICc only; no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on kill below B0; 0; not reported (log10 CFU/mL)") # Table 4 gives SEM, r2 and AICc only, no residual SD
  })

  model({
    # PK/PD exposure index AUC0-24/MIC (h).
    aucmic <- AUC_TIGECYCLINE / MIC

    # Each sampling day has its own independent fit. The day is chosen from
    # the simulation time (days) with midpoints between sampling days as cut
    # points; predictions are meaningful only at t = 2, 7, 10, 14, 21 and 28.
    is_d2 <- (t < 4.5)
    is_d7 <- (t >= 4.5) * (t < 8.5)
    is_d10 <- (t >= 8.5) * (t < 12)
    is_d14 <- (t >= 12) * (t < 17.5)
    is_d21 <- (t >= 17.5) * (t < 24.5)
    is_d28 <- (t >= 24.5)

    e0 <- is_d2 * e0_d2 + is_d7 * e0_d7 + is_d10 * e0_d10 + is_d14 * e0_d14 + is_d21 * e0_d21 + is_d28 * e0_d28
    emax <- is_d2 * exp(lemax_d2) + is_d7 * exp(lemax_d7) + is_d10 * exp(lemax_d10) + is_d14 * exp(lemax_d14) + is_d21 * exp(lemax_d21) + is_d28 * exp(lemax_d28)
    hill <- is_d2 * hill_d2 + is_d7 * hill_d7 + is_d10 * hill_d10 + is_d14 * hill_d14 + is_d21 * hill_d21 + is_d28 * hill_d28
    ec50 <- is_d2 * exp(lec50_d2) + is_d7 * exp(lec50_d7) + is_d10 * exp(lec50_d10) + is_d14 * exp(lec50_d14) + is_d21 * exp(lec50_d21) + is_d28 * exp(lec50_d28)

    # Signed microbial kill below B0 in log10 CFU/mL (Figure 3D):
    # positive = kill below B0, negative = net growth above B0.
    Cc <- e0 + emax * aucmic^hill / (aucmic^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
