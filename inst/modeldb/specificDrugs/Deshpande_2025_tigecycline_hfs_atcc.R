Deshpande_2025_tigecycline_hfs_atcc <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of Mycobacterium avium-complex lung disease,",
    "HFS-MAC, intracellular THP-1 infection, reference strain ATCC 700898).",
    "Exposure-response model for once-daily tigecycline monotherapy (Deshpande 2025",
    "Table 3, Figures 2C-2D): on each sampling day (2, 7, 14, 21 and 26) the",
    "bacterial burden is an inhibitory sigmoid Emax function of the AUC0-24/MIC",
    "exposure, fitted separately for the Middlebrook 7H10 agar log10 CFU/mL readout",
    "and for the MGIT time-to-positivity (TTP) readout. Longer TTP corresponds to",
    "lower bacterial burden, so drug effect subtracts from Econ for log_cfu and adds",
    "to Econ for ttp. The model is algebraic: it has no ODE, the day-specific",
    "parameter set is selected from the simulation time in days, and predictions are",
    "defined only at the five sampling days over the tested exposure range",
    "(AUC0-24/MIC 0 to 240.8). Exposure enters as the absolute daily AUC covariate",
    "AUC_TIGECYCLINE divided by the strain MIC (2 mg/L). EC50 increased 9.3-fold",
    "(TTP) to 23.7-fold (CFU) between days 7 and 26, motivating the five-strain",
    "co-modeled study in Deshpande_2025_tigecycline_hfs_clinical. No residual error",
    "was reported, so both residual SDs are fixed at 0."
  )
  reference <- paste(
    "Deshpande D, Srivastava S, Gumbo T.",
    "Tigecycline pharmacodynamics in the hollow fiber system of Mycobacterium",
    "avium-complex lung disease and the utility of MICs and time-kill studies in drug",
    "development.",
    "Front Pharmacol. 2025;16:1682477.",
    "doi:10.3389/fphar.2025.1682477. PMID 41311832. PMCID PMC12647067.",
    "Per-day sigmoid Emax parameters from Table 3; exposures from Figure 2A;",
    "strain MIC from Table 1."
  )
  vignette <- "Deshpande_2025_tigecycline"
  units <- list(
    time = "day",
    dosing = "mg*h/L (tigecycline AUC0-24, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu); day (ttp)"
  )

  depends <- c("AUC_TIGECYCLINE")

  covariateData <- list(
    AUC_TIGECYCLINE = list(
      description = "Tigecycline area under the concentration-time curve over one 24 h dosing interval (AUC0-24) in the hollow-fiber central compartment",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Deshpande 2025 expresses exposure as AUC0-24/MIC. The ratio is split into",
        "the absolute AUC0-24 and the model parameter mic = 2 mg/L (the ATCC 700898",
        "MIC, Table 1), matching the Methods target AUC range of 0-480 mg*h/L against",
        "the achieved Figure 2A AUC0-24/MIC values (0, 3.3, 8.2, 18.1, 34.2, 62.3,",
        "127.9 and 240.8; top AUC = 481.6 mg*h/L). The HFS-MAC mimicked human",
        "intrapulmonary ELF tigecycline exposures (t1/2 ~ 30 h). Set to 0 for",
        "non-treated controls."
      ),
      source_name = "AUC0-24 (AUC0-24/MIC x MIC); Methods, Figure 2A, Table 3"
    )
  )

  population <- list(
    species = "in vitro (hollow fiber system, Mycobacterium avium ATCC 700898 in THP-1 monocytes)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = "Mycobacterium avium reference strain ATCC 700898 in human THP-1 monocytes (ATCC TIB-202); tigecycline MIC 2 mg/L with 3-tube-dilution trailing effect (Table 1)",
    system = paste(
      "Eight HFS-MAC cellulosic cartridges (FiberCell): seven once-daily",
      "tigecycline regimens (R1-R7, two-fold descending doses, target AUCs",
      "0-480 mg*h/L) and non-treated growth controls. 20 mL of infected THP-1",
      "cells inoculated into the peripheral compartment at B0 = 6.8 log10 CFU/mL",
      "(cavitary disease burden). Programmed half-life 30 h (measured kel =",
      "0.023 +/- 0.003 1/h, V = 364 +/- 33 mL, t1/2 = 29.9 +/- 3.7 h). Central",
      "compartment PK sampled on the last day at 0, 1, 6, 12 and 24 h; peripheral",
      "compartment bacterial burden (Middlebrook 7H10 agar CFU/mL and MGIT TTP)",
      "sampled on days 2, 7, 14, 21 and 26."
    ),
    disease_state = "in vitro intracellular Mycobacterium avium-complex lung disease model",
    dose_range = "Seven once-daily tigecycline exposures: AUC0-24/MIC = 3.3, 8.2, 18.1, 34.2, 62.3, 127.9 and 240.8 plus non-treated control (0), for 26 days",
    regions = "USA (Baylor University Medical Center, Dallas, TX)",
    notes = paste(
      "Day-0 burden B0 = 6.8 log10 CFU/mL (TTP ~ 2.3 days, Figure 2A-2B). Highest",
      "exposure killed 4.9 log10 CFU/mL below B0; all lower exposures killed below",
      "B0 initially and then rebounded. EC50 and H differed significantly across",
      "sampling days (p < 0.0001). Pooled across all 10 day-by-readout fits,",
      "mean EC50 = 49.90 +/- 54.4 and mean EC80 = 126.4 (95% CI 30.45-222.3)."
    )
  )

  ini({
    # Tigecycline MIC of reference strain ATCC 700898; design constant, not estimated.
    mic <- fixed(2)
    label("Tigecycline MIC of M. avium ATCC 700898 (mg/L)") # Table 1, ATCC#700898 = 2 mg/L

    # ----- Deshpande 2025 Table 3, CFU/mL readout ------------------------
    # log_cfu = e0_cfu - emax_cfu * X^hill_cfu / (X^hill_cfu + ec50_cfu^hill_cfu),
    # X = AUC0-24/MIC.
    le0_cfu_d2 <- log(7.03)
    label("Day 2 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 3, CFU/ML READOUT, Econ, Day 2 = 7.03 +/- 0.08
    lemax_cfu_d2 <- log(1.08)
    label("Day 2 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 3, CFU/ML READOUT, Emax, Day 2 = 1.08 +/- 0.22
    hill_cfu_d2 <- 0.65
    label("Day 2 Hill coefficient H, CFU readout (unitless)") # Table 3, CFU/ML READOUT, H, Day 2 = 0.65 +/- 0.32
    lec50_cfu_d2 <- log(7.58)
    label("Day 2 AUC0-24/MIC at half-maximal effect EC50, CFU readout (h)") # Table 3, CFU/ML READOUT, EC50, Day 2 = 7.58 +/- 5.45

    le0_cfu_d7 <- log(7.31)
    label("Day 7 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 3, CFU/ML READOUT, Econ, Day 7 = 7.31 +/- 0.14
    lemax_cfu_d7 <- log(3.87)
    label("Day 7 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 3, CFU/ML READOUT, Emax, Day 7 = 3.87 +/- 0.24
    hill_cfu_d7 <- 0.92
    label("Day 7 Hill coefficient H, CFU readout (unitless)") # Table 3, CFU/ML READOUT, H, Day 7 = 0.92 +/- 0.15
    lec50_cfu_d7 <- log(6.93)
    label("Day 7 AUC0-24/MIC at half-maximal effect EC50, CFU readout (h)") # Table 3, CFU/ML READOUT, EC50, Day 7 = 6.93 +/- 1.16

    le0_cfu_d14 <- log(7.08)
    label("Day 14 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 3, CFU/ML READOUT, Econ, Day 14 = 7.08 +/- 0.18
    lemax_cfu_d14 <- log(4.70)
    label("Day 14 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 3, CFU/ML READOUT, Emax, Day 14 = 4.70 +/- 0.27
    hill_cfu_d14 <- 2.45
    label("Day 14 Hill coefficient H, CFU readout (unitless)") # Table 3, CFU/ML READOUT, H, Day 14 = 2.45 +/- 0.49
    lec50_cfu_d14 <- log(17.85)
    label("Day 14 AUC0-24/MIC at half-maximal effect EC50, CFU readout (h)") # Table 3, CFU/ML READOUT, EC50, Day 14 = 17.85 +/- 1.60

    le0_cfu_d21 <- log(8.1)
    label("Day 21 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 3, CFU/ML READOUT, Econ, Day 21 = 8.1 +/- 0.05
    lemax_cfu_d21 <- log(7.04)
    label("Day 21 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 3, CFU/ML READOUT, Emax, Day 21 = 7.04 +/- 0.23
    hill_cfu_d21 <- 1.61
    label("Day 21 Hill coefficient H, CFU readout (unitless)") # Table 3, CFU/ML READOUT, H, Day 21 = 1.61 +/- 0.10
    lec50_cfu_d21 <- log(72.2)
    label("Day 21 AUC0-24/MIC at half-maximal effect EC50, CFU readout (h)") # Table 3, CFU/ML READOUT, EC50, Day 21 = 72.2 +/- 3.35

    le0_cfu_d26 <- log(7.16)
    label("Day 26 drug-free bacterial burden Econ (log10 CFU/mL)") # Table 3, CFU/ML READOUT, Econ, Day 26 = 7.16 +/- 0.15
    lemax_cfu_d26 <- log(8.84)
    label("Day 26 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 3, CFU/ML READOUT, Emax, Day 26 = 8.84 +/- 3.32
    hill_cfu_d26 <- 1.39
    label("Day 26 Hill coefficient H, CFU readout (unitless)") # Table 3, CFU/ML READOUT, H, Day 26 = 1.39 +/- 0.36
    lec50_cfu_d26 <- log(179.70)
    label("Day 26 AUC0-24/MIC at half-maximal effect EC50, CFU readout (h)") # Table 3, CFU/ML READOUT, EC50, Day 26 = 179.70 +/- 98.63

    # ----- Deshpande 2025 Table 3, TTP readout ---------------------------
    # Longer time-to-positivity means fewer bacilli, so drug effect ADDS:
    # ttp = e0_ttp + emax_ttp * X^hill_ttp / (X^hill_ttp + ec50_ttp^hill_ttp).
    le0_ttp_d2 <- log(2.43)
    label("Day 2 drug-free time-to-positivity Econ (day)") # Table 3, TTP READOUT, Econ, Day 2 = 2.43 +/- 0.24
    lemax_ttp_d2 <- log(2.70)
    label("Day 2 maximal increase in time-to-positivity Emax (day)") # Table 3, TTP READOUT, Emax, Day 2 = 2.70 +/- 0.67
    hill_ttp_d2 <- 0.67
    label("Day 2 Hill coefficient H, TTP readout (unitless)") # Table 3, TTP READOUT, H, Day 2 = 0.67 +/- 0.35
    lec50_ttp_d2 <- log(9.49)
    label("Day 2 AUC0-24/MIC at half-maximal effect EC50, TTP readout (h)") # Table 3, TTP READOUT, EC50, Day 2 = 9.49 +/- 7.59

    le0_ttp_d7 <- log(1.90)
    label("Day 7 drug-free time-to-positivity Econ (day)") # Table 3, TTP READOUT, Econ, Day 7 = 1.90 +/- 0.42
    lemax_ttp_d7 <- log(5.77)
    label("Day 7 maximal increase in time-to-positivity Emax (day)") # Table 3, TTP READOUT, Emax, Day 7 = 5.77 +/- 0.97
    hill_ttp_d7 <- 0.89
    label("Day 7 Hill coefficient H, TTP readout (unitless)") # Table 3, TTP READOUT, H, Day 7 = 0.89 +/- 0.30
    lec50_ttp_d7 <- log(15.10)
    label("Day 7 AUC0-24/MIC at half-maximal effect EC50, TTP readout (h)") # Table 3, TTP READOUT, EC50, Day 7 = 15.10 +/- 6.58

    le0_ttp_d14 <- log(1.81)
    label("Day 14 drug-free time-to-positivity Econ (day)") # Table 3, TTP READOUT, Econ, Day 14 = 1.81 +/- 0.33
    lemax_ttp_d14 <- log(7.95)
    label("Day 14 maximal increase in time-to-positivity Emax (day)") # Table 3, TTP READOUT, Emax, Day 14 = 7.95 +/- 0.77
    hill_ttp_d14 <- 1.80
    label("Day 14 Hill coefficient H, TTP readout (unitless)") # Table 3, TTP READOUT, H, Day 14 = 1.80 +/- 0.43
    lec50_ttp_d14 <- log(38.77)
    label("Day 14 AUC0-24/MIC at half-maximal effect EC50, TTP readout (h)") # Table 3, TTP READOUT, EC50, Day 14 = 38.77 +/- 5.61

    le0_ttp_d21 <- log(1.72)
    label("Day 21 drug-free time-to-positivity Econ (day)") # Table 3, TTP READOUT, Econ, Day 21 = 1.72 +/- 0.27
    lemax_ttp_d21 <- log(10.78)
    label("Day 21 maximal increase in time-to-positivity Emax (day)") # Table 3, TTP READOUT, Emax, Day 21 = 10.78 +/- 0.81
    hill_ttp_d21 <- 2.37
    label("Day 21 Hill coefficient H, TTP readout (unitless)") # Table 3, TTP READOUT, H, Day 21 = 2.37 +/- 0.47
    lec50_ttp_d21 <- log(62.96)
    label("Day 21 AUC0-24/MIC at half-maximal effect EC50, TTP readout (h)") # Table 3, TTP READOUT, EC50, Day 21 = 62.96 +/- 6.16

    le0_ttp_d26 <- log(1.92)
    label("Day 26 drug-free time-to-positivity Econ (day)") # Table 3, TTP READOUT, Econ, Day 26 = 1.92 +/- 0.21
    lemax_ttp_d26 <- log(11.02)
    label("Day 26 maximal increase in time-to-positivity Emax (day)") # Table 3, TTP READOUT, Emax, Day 26 = 11.02 +/- 0.71
    hill_ttp_d26 <- 3.25
    label("Day 26 Hill coefficient H, TTP readout (unitless)") # Table 3, TTP READOUT, H, Day 26 = 3.25 +/- 0.54
    lec50_ttp_d26 <- log(88.40)
    label("Day 26 AUC0-24/MIC at half-maximal effect EC50, TTP readout (h)") # Table 3, TTP READOUT, EC50, Day 26 = 88.40 +/- 6.61

    # ----- Residual error ------------------------------------------------
    # Table 3 reports parameter SEs, r2 and AICc only; no residual SD.
    addSd_log_cfu <- fixed(0)
    label("Additive residual SD, CFU readout; 0; not reported (log10 CFU/mL)") # Table 3 gives SE, r2 and AICc only, no residual SD
    addSd_ttp <- fixed(0)
    label("Additive residual SD, TTP readout; 0; not reported (day)") # Table 3 gives SE, r2 and AICc only, no residual SD
  })

  model({
    # PK/PD exposure index AUC0-24/MIC (h).
    aucmic <- AUC_TIGECYCLINE / mic

    # Each sampling day has its own independent fit. The day is chosen from
    # the simulation time (days) with midpoints between sampling days as cut
    # points; predictions are meaningful only at t = 2, 7, 14, 21 and 26.
    is_d2 <- (t < 4.5)
    is_d7 <- (t >= 4.5) * (t < 10.5)
    is_d14 <- (t >= 10.5) * (t < 17.5)
    is_d21 <- (t >= 17.5) * (t < 23.5)
    is_d26 <- (t >= 23.5)

    e0_cfu <- is_d2 * exp(le0_cfu_d2) + is_d7 * exp(le0_cfu_d7) + is_d14 * exp(le0_cfu_d14) + is_d21 * exp(le0_cfu_d21) + is_d26 * exp(le0_cfu_d26)
    emax_cfu <- is_d2 * exp(lemax_cfu_d2) + is_d7 * exp(lemax_cfu_d7) + is_d14 * exp(lemax_cfu_d14) + is_d21 * exp(lemax_cfu_d21) + is_d26 * exp(lemax_cfu_d26)
    hill_cfu <- is_d2 * hill_cfu_d2 + is_d7 * hill_cfu_d7 + is_d14 * hill_cfu_d14 + is_d21 * hill_cfu_d21 + is_d26 * hill_cfu_d26
    ec50_cfu <- is_d2 * exp(lec50_cfu_d2) + is_d7 * exp(lec50_cfu_d7) + is_d14 * exp(lec50_cfu_d14) + is_d21 * exp(lec50_cfu_d21) + is_d26 * exp(lec50_cfu_d26)

    e0_ttp <- is_d2 * exp(le0_ttp_d2) + is_d7 * exp(le0_ttp_d7) + is_d14 * exp(le0_ttp_d14) + is_d21 * exp(le0_ttp_d21) + is_d26 * exp(le0_ttp_d26)
    emax_ttp <- is_d2 * exp(lemax_ttp_d2) + is_d7 * exp(lemax_ttp_d7) + is_d14 * exp(lemax_ttp_d14) + is_d21 * exp(lemax_ttp_d21) + is_d26 * exp(lemax_ttp_d26)
    hill_ttp <- is_d2 * hill_ttp_d2 + is_d7 * hill_ttp_d7 + is_d14 * hill_ttp_d14 + is_d21 * hill_ttp_d21 + is_d26 * hill_ttp_d26
    ec50_ttp <- is_d2 * exp(lec50_ttp_d2) + is_d7 * exp(lec50_ttp_d7) + is_d14 * exp(lec50_ttp_d14) + is_d21 * exp(lec50_ttp_d21) + is_d26 * exp(lec50_ttp_d26)

    # Inhibitory sigmoid Emax on bacterial burden (Figure 2D).
    log_cfu <- e0_cfu - emax_cfu * aucmic^hill_cfu / (aucmic^hill_cfu + ec50_cfu^hill_cfu)
    # Time-to-positivity rises as bacterial burden falls (Figure 2C).
    ttp <- e0_ttp + emax_ttp * aucmic^hill_ttp / (aucmic^hill_ttp + ec50_ttp^hill_ttp)

    log_cfu ~ add(addSd_log_cfu)
    ttp ~ add(addSd_ttp)
  })
}
