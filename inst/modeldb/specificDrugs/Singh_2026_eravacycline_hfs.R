Singh_2026_eravacycline_hfs <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of Mycobacterium abscessus lung",
    "disease, HFS-MAB, reference strain ATCC 19977). Exposure-response model",
    "for eravacycline monotherapy (Singh 2026): on each sampling day (1, 2, 3,",
    "4, 7, 10, 14 and 21) the bacterial burden is an inhibitory sigmoid Emax",
    "function of the AUC0-24/MIC exposure, fitted separately for each day",
    "(Table 2). The model is algebraic: it has no ODE, the day-specific",
    "parameter set is selected from the simulation time in days, and",
    "predictions are defined only at the eight sampling days and over the",
    "tested exposure range (AUC0-24/MIC 0 to 226.2). Exposure enters as the",
    "absolute daily AUC covariate AUC_ERAVACYCLINE divided by the strain MIC",
    "(0.15 mg/L). No residual error was reported, so the residual SD is fixed",
    "at 0. Companion models: Singh_2026_eravacycline_static (static",
    "concentration-response) and Singh_2026_eravacycline (human PK prior)."
  )
  reference <- paste(
    "Singh S, Shrivastava A, Boorgula GD, Long MC, Robbins B, Gumbo T, Srivastava S.",
    "Eravacycline pharmacokinetics/pharmacodynamics in the hollow fiber system",
    "model of Mycobacterium abscessus lung disease.",
    "Microbiol Spectr. 2026;14(1):e03432-25. doi:10.1128/spectrum.03432-25.",
    "PMID 41369235. PMCID PMC12772275. Sigmoid Emax parameters from Table 2;",
    "HFS exposures from Table 1; strain MIC from Results."
  )
  vignette <- "Singh_2026_eravacycline"
  units <- list(
    time = "day",
    dosing = "mg*h/L (eravacycline AUC0-24, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("AUC_ERAVACYCLINE")

  covariateData <- list(
    AUC_ERAVACYCLINE = list(
      description = "Eravacycline area under the concentration-time curve over one 24 h dosing interval (AUC0-24) in the hollow-fiber central compartment",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Singh 2026 expresses exposure as AUC0-24/MIC. The ratio is split",
        "into the absolute AUC0-24 and the model parameter mic = 0.15 mg/L",
        "(the ATCC 19977 MIC) because that MIC reproduces the paper's own",
        "exposures: the eight HFS-MAB AUC0-24 values of Table 1 (0.47-33.93",
        "mg*h/L) divided by 0.15 give the printed AUC0-24/MIC values",
        "(3.13-226.20). The HFS-MAB exposures mimic eravacycline exposures in",
        "the epithelial lining fluid. Set to 0 for non-treated controls."
      ),
      source_name = "AUC0-24 (Table 1); AUC0-24/MIC (Table 1, Table 2, Figure 2)"
    )
  )

  population <- list(
    species = "in vitro (hollow fiber system, Mycobacterium abscessus ATCC 19977)",
    n_subjects = 10L,
    n_studies = 1L,
    organism = "Mycobacterium abscessus reference strain ATCC 19977; eravacycline MIC 0.15 mg/L (broth microdilution)",
    system = paste(
      "Ten HFS-MAB units (FiberCell Systems cartridges C8008): eight",
      "eravacycline exposures (R1-R8, one unit each) and two non-treated",
      "controls. 20 mL of inoculum was loaded into the peripheral compartment;",
      "circulating medium Middlebrook 7H9 broth with 2% dextrose at a",
      "dilution rate of 0.12 mL/min (intended half-life 15 h). Eravacycline",
      "was infused over 1 h once daily for 21 days to mimic epithelial lining",
      "fluid exposures. PK sampled on day 1 pre-dose and 1, 3, 9, 18 and 23.5 h",
      "post-dose; bacterial burden on days 0, 1, 2, 3, 4, 7, 10, 14 and 21."
    ),
    disease_state = "in vitro Mycobacterium abscessus pulmonary disease model",
    dose_range = "Eight once-daily eravacycline exposures, AUC0-24 0.47-33.93 mg*h/L (AUC0-24/MIC 3.13-226.20), for 21 days",
    regions = "USA (University of Texas Health Science Center at Tyler)",
    notes = paste(
      "Day-0 burden (B0) 4.39 log10 CFU/mL; the non-treated controls grew to",
      "8.32 log10 CFU/mL by day 21. Only the two highest exposures killed",
      "below B0 (0.56 log10 CFU/mL during the first 2 days). The unit at",
      "AUC0-24/MIC 145.47 was contaminated on day 14 and its later data were",
      "excluded. Measured device PK: clearance 0.03 +/- 0.001 L/h, volume",
      "0.58 +/- 0.11 L, half-life 14.20 +/- 2.5 h (non-compartmental). The",
      "median EC80 over the eight days, AUC0-24/MIC 3,588, is the target used",
      "in the Monte Carlo experiments (see Singh_2026_eravacycline)."
    )
  )

  ini({
    # Eravacycline MIC of the HFS-MAB strain; design constant, not estimated.
    mic <- fixed(0.15)
    label("Eravacycline MIC of M. abscessus ATCC 19977 (mg/L)") # Results, 'The eravacycline MIC against the reference American Type Culture Collection 19977 (ATCC#19977) isolate was 0.15 mg/L'

    # ----- Singh 2026 Table 2, best-fit values ---------------------------
    # log_cfu = e0 - emax * X^hill / (X^hill + ec50^hill), X = AUC0-24/MIC.
    # The Table 2 footnote gives EC50 in mg/L, but the fits are against
    # AUC0-24/MIC (Methods; Figure 2B axis) and the EC50s reproduce the
    # AUC0-24/MIC EC80 target of 3,588, so EC50 is in AUC0-24/MIC units.
    le0_d1 <- log(5.628)
    label("Day 1 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Best-fit values, Econ, Day 1 = 5.628
    lemax_d1 <- log(1.789)
    label("Day 1 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 2, Best-fit values, Emax, Day 1 = 1.789
    lhill_d1 <- log(0.60)
    label("Day 1 Hill coefficient H (unitless)") # Table 2, Best-fit values, H, Day 1 = 0.60
    lec50_d1 <- log(1.275)
    label("Day 1 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, Best-fit values, EC50, Day 1 = 1.275

    le0_d2 <- log(6.0)
    label("Day 2 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Best-fit values, Econ, Day 2 = 6.0
    lemax_d2 <- log(1.66)
    label("Day 2 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 2, Best-fit values, Emax, Day 2 = 1.66
    lhill_d2 <- log(1.43)
    label("Day 2 Hill coefficient H (unitless)") # Table 2, Best-fit values, H, Day 2 = 1.43
    lec50_d2 <- log(86.27)
    label("Day 2 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, Best-fit values, EC50, Day 2 = 86.27

    le0_d3 <- log(7.05)
    label("Day 3 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Best-fit values, Econ, Day 3 = 7.05
    lemax_d3 <- log(6.76)
    label("Day 3 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 2, Best-fit values, Emax, Day 3 = 6.76
    lhill_d3 <- log(0.25)
    label("Day 3 Hill coefficient H (unitless)") # Table 2, Best-fit values, H, Day 3 = 0.25
    lec50_d3 <- log(31157)
    label("Day 3 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, Best-fit values, EC50, Day 3 = 31157

    le0_d4 <- log(7.68)
    label("Day 4 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Best-fit values, Econ, Day 4 = 7.68
    lemax_d4 <- log(3.18)
    label("Day 4 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 2, Best-fit values, Emax, Day 4 = 3.18
    lhill_d4 <- log(0.55)
    label("Day 4 Hill coefficient H (unitless)") # Table 2, Best-fit values, H, Day 4 = 0.55
    lec50_d4 <- log(37.72)
    label("Day 4 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, Best-fit values, EC50, Day 4 = 37.72

    le0_d7 <- log(7.886)
    label("Day 7 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Best-fit values, Econ, Day 7 = 7.886
    lemax_d7 <- log(6.001)
    label("Day 7 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 2, Best-fit values, Emax, Day 7 = 6.001
    lhill_d7 <- log(0.5419)
    label("Day 7 Hill coefficient H (unitless)") # Table 2, Best-fit values, H, Day 7 = 0.5419
    lec50_d7 <- log(446.1)
    label("Day 7 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, Best-fit values, EC50, Day 7 = 446.1

    le0_d10 <- log(8.740)
    label("Day 10 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Best-fit values, Econ, Day 10 = 8.740
    lemax_d10 <- log(6.764)
    label("Day 10 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 2, Best-fit values, Emax, Day 10 = 6.764
    lhill_d10 <- log(0.4689)
    label("Day 10 Hill coefficient H (unitless)") # Table 2, Best-fit values, H, Day 10 = 0.4689
    lec50_d10 <- log(298.1)
    label("Day 10 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, Best-fit values, EC50, Day 10 = 298.1

    le0_d14 <- log(9.054)
    label("Day 14 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Best-fit values, Econ, Day 14 = 9.054
    lemax_d14 <- log(4.494)
    label("Day 14 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 2, Best-fit values, Emax, Day 14 = 4.494
    lhill_d14 <- log(0.4493)
    label("Day 14 Hill coefficient H (unitless)") # Table 2, Best-fit values, H, Day 14 = 0.4493
    lec50_d14 <- log(65.96)
    label("Day 14 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, Best-fit values, EC50, Day 14 = 65.96

    le0_d21 <- log(8.204)
    label("Day 21 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 2, Best-fit values, Econ, Day 21 = 8.204
    lemax_d21 <- log(6.576)
    label("Day 21 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 2, Best-fit values, Emax, Day 21 = 6.576
    lhill_d21 <- log(0.5769)
    label("Day 21 Hill coefficient H (unitless)") # Table 2, Best-fit values, H, Day 21 = 0.5769
    lec50_d21 <- log(849.7)
    label("Day 21 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, Best-fit values, EC50, Day 21 = 849.7

    # ----- Residual error ------------------------------------------------
    # Table 2 reports 95% CIs, r2 and AICc only; no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported (log10 CFU/mL)") # Table 2 gives r2 and AICc only, no residual SD
  })

  model({
    # PK/PD exposure index AUC0-24/MIC (h).
    aucmic <- AUC_ERAVACYCLINE / mic

    # Each sampling day has its own independent fit. The day is chosen from
    # the simulation time (days) with midpoints between sampling days as
    # cut points; predictions are meaningful only at t = 1, 2, 3, 4, 7, 10,
    # 14 and 21.
    is_d1 <- (t < 1.5)
    is_d2 <- (t >= 1.5) * (t < 2.5)
    is_d3 <- (t >= 2.5) * (t < 3.5)
    is_d4 <- (t >= 3.5) * (t < 5.5)
    is_d7 <- (t >= 5.5) * (t < 8.5)
    is_d10 <- (t >= 8.5) * (t < 12)
    is_d14 <- (t >= 12) * (t < 17.5)
    is_d21 <- (t >= 17.5)

    e0 <- is_d1 * exp(le0_d1) + is_d2 * exp(le0_d2) + is_d3 * exp(le0_d3) + is_d4 * exp(le0_d4) + is_d7 * exp(le0_d7) + is_d10 * exp(le0_d10) + is_d14 * exp(le0_d14) + is_d21 * exp(le0_d21)
    emax <- is_d1 * exp(lemax_d1) + is_d2 * exp(lemax_d2) + is_d3 * exp(lemax_d3) + is_d4 * exp(lemax_d4) + is_d7 * exp(lemax_d7) + is_d10 * exp(lemax_d10) + is_d14 * exp(lemax_d14) + is_d21 * exp(lemax_d21)
    hill <- is_d1 * exp(lhill_d1) + is_d2 * exp(lhill_d2) + is_d3 * exp(lhill_d3) + is_d4 * exp(lhill_d4) + is_d7 * exp(lhill_d7) + is_d10 * exp(lhill_d10) + is_d14 * exp(lhill_d14) + is_d21 * exp(lhill_d21)
    ec50 <- is_d1 * exp(lec50_d1) + is_d2 * exp(lec50_d2) + is_d3 * exp(lec50_d3) + is_d4 * exp(lec50_d4) + is_d7 * exp(lec50_d7) + is_d10 * exp(lec50_d10) + is_d14 * exp(lec50_d14) + is_d21 * exp(lec50_d21)

    # Inhibitory sigmoid Emax on the bacterial burden (Singh 2026 Table 2).
    log_cfu <- e0 - emax * aucmic^hill / (aucmic^hill + ec50^hill)
    log_cfu ~ add(addSd)
  })
}
