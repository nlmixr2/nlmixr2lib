Ferro_2025_ceftaroline_hfs <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of Mycobacterium abscessus lung",
    "disease, HFS-MAB; reference strain ATCC 19977). Exposure-response model",
    "for ceftaroline-avibactam against M. abscessus (Ferro 2025): on each",
    "sampling day (1, 2, 3, 5, 7, 10, 14 and 21) the total bacterial burden",
    "is an inhibitory sigmoid Emax function of the ceftaroline AUC0-24/MIC",
    "exposure, fitted separately per day (Supplementary Data Table S3).",
    "AUC0-24/MIC was the pharmacokinetic-pharmacodynamic index linked to",
    "microbial kill (lower corrected AIC than %TMIC on every sampling day,",
    "Table S2). The model is algebraic: it has no ODE, the day-specific",
    "parameter set is selected from the simulation time in days, and",
    "predictions are meaningful only at the eight sampling days. Exposure",
    "enters as the absolute daily ceftaroline AUC0-24 covariate",
    "AUC_CEFTAROLINE divided by the strain MIC (16 mg/L). The",
    "ceftaroline-resistant subpopulation (Figure 3B, a quadratic of",
    "AUC0-24/MIC) is not packaged: its per-day coefficients are not",
    "tabulated and the eight overlapping curves cannot be separated for",
    "faithful digitisation (see the vignette). No residual error was",
    "reported, so the residual SD is fixed at 0."
  )
  reference <- paste(
    "Ferro BE, Boorgula GD, Thomas TA, Dartois V, Gumbo T, Srivastava S.",
    "Ceftaroline pharmacokinetics/pharmacodynamics in the hollow-fibre model",
    "of Mycobacterium abscessus lung disease. IJTLD Open. 2025;2(9):528-534.",
    "doi:10.5588/ijtldopen.25.0173. PMID 40959792. PMCID PMC12435454.",
    "Per-day inhibitory sigmoid Emax parameters from Supplementary Data",
    "Table S3; strain MIC from Supplementary Data Table S1 and Methods."
  )
  vignette <- "Ferro_2025_ceftaroline"
  units <- list(
    time = "day",
    dosing = "mg*h/L (ceftaroline AUC0-24, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("AUC_CEFTAROLINE")

  covariateData <- list(
    AUC_CEFTAROLINE = list(
      description = "Ceftaroline area under the concentration-time curve over one 24 h period (AUC0-24) in the hollow-fiber central compartment",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Ferro 2025 expresses exposure as ceftaroline AUC0-24/MIC. The ratio",
        "is split into the absolute AUC0-24 and the model parameter",
        "mic = 16 mg/L (the ceftaroline-avibactam MIC of ATCC 19977,",
        "Supplementary Data Table S1; the Methods confirm 3x MIC = 48 mg/L",
        "resistance plates). Figure 3A plots burden against AUC0-24/MIC over",
        "0 to 15. Set to 0 for non-treated controls."
      ),
      source_name = "AUC0-24 (AUC0-24/MIC x MIC); Figure 3A x-axis, Supplementary Data Table S3"
    )
  )

  population <- list(
    species = "in vitro (hollow fiber system, M. abscessus ATCC 19977)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = paste(
      "Mycobacterium abscessus subsp. abscessus reference strain ATCC 19977,",
      "logarithmic-phase growth in Middlebrook 7H9 broth with 10% OADC;",
      "ceftaroline-avibactam MIC 16 mg/L and ceftaroline MIC 32 mg/L by broth",
      "microdilution in cation-adjusted Mueller-Hinton broth; mutation",
      "frequency 8.83 +/- 2.365 x 10^-7 on 3x MIC agar"
    ),
    system = paste(
      "Eight HFS-MAB units (cellulosic cartridges, FiberCell Systems",
      "C8008): eight ceftaroline target exposures achieving 0, 10, 20, 40,",
      "60, 80 and 100 %TMIC, each infused over 1 h every 12 h with a 3 h",
      "half-life for 28 days, with 1 mg/L equivalent avibactam co-infused.",
      "Inflow rate 0.4 mL/min; ceftaroline equilibrates between the central",
      "and peripheral compartments in under 5 min. Central-compartment PK",
      "sampled over 48 h to validate the profile; peripheral-compartment",
      "bacterial burden (total and ceftaroline-resistant on 3x MIC = 48 mg/L",
      "agar with 4 mg/L avibactam) cultured on days 0, 1, 2, 3, 5, 7, 10,",
      "14, 21 and 28."
    ),
    disease_state = "in vitro M. abscessus lung disease infection model",
    dose_range = "Eight once-/twice-daily ceftaroline exposures spanning AUC0-24/MIC 0 to 15 (0 to 100 %TMIC)",
    regions = "USA (Baylor University Medical Center / Hugh R.K. Barber laboratory)",
    notes = paste(
      "Day-0 bacterial burden (B0, stasis) was about 8.85 log10 CFU/mL",
      "(blue reference line in Figure 3A). The maximal kill was 0.72 log10",
      "CFU/mL below stasis (highest exposure). AUC0-24/MIC had a lower",
      "corrected AIC than %TMIC for microbial kill on every sampling day",
      "(Table S2). The per-day EC50s were similar (coefficient of variation",
      "38.2%), so Ferro aggregated them: EC50 AUC0-24/MIC 4.55 +/- 0.61",
      "(%TMIC 39.75 +/- 7.64) and EC80 AUC0-24/MIC 9.84 +/- 1.32 (%TMIC",
      "66.50 +/- 12.78); these are the target exposures used for clinical",
      "translation. The ceftaroline-resistant subpopulation was also linked",
      "to AUC0-24/MIC, with the nadir (lowest resistant %) at AUC0-24/MIC",
      "2.569 +/- 0.651 (%TMIC 18.76 +/- 2.94); its per-day quadratic",
      "coefficients are reported only graphically (Figure 3B) and are not",
      "packaged here (see the vignette)."
    )
  )

  ini({
    # Ceftaroline-avibactam MIC of the HFS-MAB strain; design constant, not
    # estimated.
    mic <- fixed(16)
    label("Ceftaroline-avibactam MIC of M. abscessus ATCC 19977 (mg/L)") # Supplementary Data Table S1, 'Ceftaroline/avibactam' = 16 mg/L; Methods '3x ceftaroline MIC (48 mg/L)'

    # ----- Ferro 2025 Table S3, microbial kill (log10 CFU/mL) ----------
    # log_cfu = e0 - emax * X^hill / (X^hill + ec50^hill), X = AUC0-24/MIC
    le0_cfu_d1 <- log(7.727)
    label("Day 1 drug-free bacterial burden Econ (log10 CFU/mL)") # Table S3, microbial kill, Econ, Day 1 = 7.727 +/- 0.099
    lemax_cfu_d1 <- log(1.859)
    label("Day 1 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table S3, microbial kill, Emax, Day 1 = 1.859 +/- 0.478
    lhill_cfu_d1 <- log(0.721)
    label("Day 1 Hill coefficient H (unitless)") # Table S3, microbial kill, H, Day 1 = 0.721 +/- 0.229
    lec50_cfu_d1 <- log(4.644)
    label("Day 1 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table S3, microbial kill, EC50 AUC/MIC, Day 1 = 4.644 +/- 3.511

    le0_cfu_d2 <- log(8.314)
    label("Day 2 drug-free bacterial burden Econ (log10 CFU/mL)") # Table S3, microbial kill, Econ, Day 2 = 8.314 +/- 0.192
    lemax_cfu_d2 <- log(3.280)
    label("Day 2 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table S3, microbial kill, Emax, Day 2 = 3.280 +/- 1.200
    lhill_cfu_d2 <- log(0.804)
    label("Day 2 Hill coefficient H (unitless)") # Table S3, microbial kill, H, Day 2 = 0.804 +/- 0.314
    lec50_cfu_d2 <- log(7.713)
    label("Day 2 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table S3, microbial kill, EC50 AUC/MIC, Day 2 = 7.713 +/- 7.171

    le0_cfu_d3 <- log(9.019)
    label("Day 3 drug-free bacterial burden Econ (log10 CFU/mL)") # Table S3, microbial kill, Econ, Day 3 = 9.019 +/- 0.357
    lemax_cfu_d3 <- log(4.694)
    label("Day 3 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table S3, microbial kill, Emax, Day 3 = 4.694 +/- 1.579
    lhill_cfu_d3 <- log(0.965)
    label("Day 3 Hill coefficient H (unitless)") # Table S3, microbial kill, H, Day 3 = 0.965 +/- 0.433
    lec50_cfu_d3 <- log(6.079)
    label("Day 3 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table S3, microbial kill, EC50 AUC/MIC, Day 3 = 6.079 +/- 4.371

    le0_cfu_d5 <- log(8.774)
    label("Day 5 drug-free bacterial burden Econ (log10 CFU/mL)") # Table S3, microbial kill, Econ, Day 5 = 8.774 +/- 0.3765
    lemax_cfu_d5 <- log(4.080)
    label("Day 5 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table S3, microbial kill, Emax, Day 5 = 4.080 +/- 0.7336
    lhill_cfu_d5 <- log(0.940)
    label("Day 5 Hill coefficient H (unitless)") # Table S3, microbial kill, H, Day 5 = 0.940 +/- 0.360
    lec50_cfu_d5 <- log(5.234)
    label("Day 5 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table S3, microbial kill, EC50 AUC/MIC, Day 5 = 5.234 +/- 3.593

    le0_cfu_d7 <- log(9.622)
    label("Day 7 drug-free bacterial burden Econ (log10 CFU/mL)") # Table S3, microbial kill, Econ, Day 7 = 9.622 +/- 0.042
    lemax_cfu_d7 <- log(3.805)
    label("Day 7 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table S3, microbial kill, Emax, Day 7 = 3.805 +/- 0.063
    lhill_cfu_d7 <- log(2.802)
    label("Day 7 Hill coefficient H (unitless)") # Table S3, microbial kill, H, Day 7 = 2.802 +/- 0.197
    lec50_cfu_d7 <- log(2.787)
    label("Day 7 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table S3, microbial kill, EC50 AUC/MIC, Day 7 = 2.787 +/- 0.071

    le0_cfu_d10 <- log(9.439)
    label("Day 10 drug-free bacterial burden Econ (log10 CFU/mL)") # Table S3, microbial kill, Econ, Day 10 = 9.439 +/- 0.076
    lemax_cfu_d10 <- log(2.770)
    label("Day 10 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table S3, microbial kill, Emax, Day 10 = 2.770 +/- 0.134
    lhill_cfu_d10 <- log(5.693)
    label("Day 10 Hill coefficient H (unitless)") # Table S3, microbial kill, H, Day 10 = 5.693 +/- 1.235
    lec50_cfu_d10 <- log(3.759)
    label("Day 10 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table S3, microbial kill, EC50 AUC/MIC, Day 10 = 3.759 +/- 0.161

    le0_cfu_d14 <- log(10.330)
    label("Day 14 drug-free bacterial burden Econ (log10 CFU/mL)") # Table S3, microbial kill, Econ, Day 14 = 10.330 +/- 0.404
    lemax_cfu_d14 <- log(5.052)
    label("Day 14 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table S3, microbial kill, Emax, Day 14 = 5.052 +/- 1.162
    lhill_cfu_d14 <- log(0.969)
    label("Day 14 Hill coefficient H (unitless)") # Table S3, microbial kill, H, Day 14 = 0.969 +/- 0.368
    lec50_cfu_d14 <- log(3.460)
    label("Day 14 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table S3, microbial kill, EC50 AUC/MIC, Day 14 = 3.460 +/- 1.770

    le0_cfu_d21 <- log(9.166)
    label("Day 21 drug-free bacterial burden Econ (log10 CFU/mL)") # Table S3, microbial kill, Econ, Day 21 = 9.166 +/- 0.033
    lemax_cfu_d21 <- log(1.582)
    label("Day 21 maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table S3, microbial kill, Emax, Day 21 = 1.582 +/- 0.065
    lhill_cfu_d21 <- log(2.050)
    label("Day 21 Hill coefficient H (unitless)") # Table S3, microbial kill, H, Day 21 = 2.050 +/- 0.236
    lec50_cfu_d21 <- log(2.709)
    label("Day 21 AUC0-24/MIC at half-maximal effect EC50 (h)") # Table S3, microbial kill, EC50 AUC/MIC, Day 21 = 2.709 +/- 0.153

    # ----- Residual error ----------------------------------------------
    # Table S3 reports standard errors of the estimates and r2 only; no
    # residual SD, so the endpoint is deterministic.
    addSd_log_cfu <- fixed(0)
    label("Additive residual SD; 0; not reported (log10 CFU/mL)") # Table S3 gives per-estimate SE and r2 only, no residual SD
  })

  model({
    # PK/PD exposure index AUC0-24/MIC (h).
    aucmic <- AUC_CEFTAROLINE / mic

    # Each sampling day has its own independent fit. The day is chosen from
    # the simulation time (days) with midpoints between sampling days as
    # cut points; predictions are meaningful only at t = 1, 2, 3, 5, 7, 10,
    # 14 and 21.
    is_d1 <- (t < 1.5)
    is_d2 <- (t >= 1.5) * (t < 2.5)
    is_d3 <- (t >= 2.5) * (t < 4)
    is_d5 <- (t >= 4) * (t < 6)
    is_d7 <- (t >= 6) * (t < 8.5)
    is_d10 <- (t >= 8.5) * (t < 12)
    is_d14 <- (t >= 12) * (t < 17.5)
    is_d21 <- (t >= 17.5)

    e0_cfu <- is_d1 * exp(le0_cfu_d1) + is_d2 * exp(le0_cfu_d2) + is_d3 * exp(le0_cfu_d3) + is_d5 * exp(le0_cfu_d5) + is_d7 * exp(le0_cfu_d7) + is_d10 * exp(le0_cfu_d10) + is_d14 * exp(le0_cfu_d14) + is_d21 * exp(le0_cfu_d21)
    emax_cfu <- is_d1 * exp(lemax_cfu_d1) + is_d2 * exp(lemax_cfu_d2) + is_d3 * exp(lemax_cfu_d3) + is_d5 * exp(lemax_cfu_d5) + is_d7 * exp(lemax_cfu_d7) + is_d10 * exp(lemax_cfu_d10) + is_d14 * exp(lemax_cfu_d14) + is_d21 * exp(lemax_cfu_d21)
    hill_cfu <- is_d1 * exp(lhill_cfu_d1) + is_d2 * exp(lhill_cfu_d2) + is_d3 * exp(lhill_cfu_d3) + is_d5 * exp(lhill_cfu_d5) + is_d7 * exp(lhill_cfu_d7) + is_d10 * exp(lhill_cfu_d10) + is_d14 * exp(lhill_cfu_d14) + is_d21 * exp(lhill_cfu_d21)
    ec50_cfu <- is_d1 * exp(lec50_cfu_d1) + is_d2 * exp(lec50_cfu_d2) + is_d3 * exp(lec50_cfu_d3) + is_d5 * exp(lec50_cfu_d5) + is_d7 * exp(lec50_cfu_d7) + is_d10 * exp(lec50_cfu_d10) + is_d14 * exp(lec50_cfu_d14) + is_d21 * exp(lec50_cfu_d21)

    # Inhibitory sigmoid Emax on total burden (Ferro 2025 Table S3,
    # Figure 3A).
    log_cfu <- e0_cfu - emax_cfu * aucmic^hill_cfu / (aucmic^hill_cfu + ec50_cfu^hill_cfu)

    log_cfu ~ add(addSd_log_cfu)
  })
}
