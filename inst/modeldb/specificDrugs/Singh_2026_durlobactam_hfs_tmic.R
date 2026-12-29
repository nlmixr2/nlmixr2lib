Singh_2026_durlobactam_hfs_tmic <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of Mycobacterium abscessus,",
    "HFS-MAB, reference strain ATCC 19977).",
    "Exposure-response model for the durlobactam component of sulbactam-",
    "durlobactam (1:1) monotherapy (Singh 2026): on each sampling day",
    "(1, 2, 3, 4, 7, 10 and 14) the total bacterial burden is an inhibitory",
    "sigmoid Emax function of the durlobactam %T>MIC exposure (the",
    "percentage of the dosing interval the durlobactam concentration",
    "persisted above the MIC), fitted independently per day (Table 1). The",
    "model is algebraic: it has no ODE, the day-specific parameter set is",
    "selected from the simulation time in days, and predictions are defined",
    "only at the seven sampling days. Exposure enters as the covariate",
    "FTMIC_DURLOBACTAM, the durlobactam %T>MIC against the ATCC 19977",
    "sulbactam-durlobactam MIC of 4 mg/L. The mean target exposure (EC80)",
    "across the seven days was a %T>MIC of about 10.5 percent. No residual",
    "error was reported, so the residual SD is fixed at 0."
  )
  reference <- paste(
    "Singh S, Shrivastava A, Boorgula GD, Long MC, Robbins B, McShane PJ,",
    "Gumbo T, Srivastava S. Sulbactam-durlobactam plus ceftriaxone dosing",
    "and novel treatment regimens for Mycobacterium abscessus lung disease.",
    "Antimicrob Agents Chemother. 2026;70(5):e01437-25.",
    "doi:10.1128/aac.01437-25.",
    "Inhibitory sigmoid Emax parameters from Table 1 (durlobactam);",
    "strain MIC of 4 mg/L from Results and Supplementary Results."
  )
  vignette <- "Singh_2026_sulbactam_durlobactam"
  units <- list(
    time = "day",
    dosing = "none (durlobactam %T>MIC is supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("FTMIC_DURLOBACTAM")

  paper_specific_compartments <- c("log_cfu")

  covariateData <- list(
    FTMIC_DURLOBACTAM = list(
      description = "Percentage of the dosing interval during which the durlobactam concentration in the HFS-MAB central compartment exceeds the sulbactam-durlobactam MIC of the challenge strain (%T>MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Singh 2026 identified %T>MIC as the PK/PD driver of durlobactam",
        "microbial kill (Table S3; the exception is day 2, where AUC0-24/MIC",
        "was the driver). The threshold MIC is 4 mg/L, the sulbactam-",
        "durlobactam (1:1) MIC of ATCC 19977. On the percent scale (0-100),",
        "matching the fitted EC50 values in Table 1. Set to 0 for non-treated",
        "control records. See also the paired sulbactam index",
        "FTMIC_SULBACTAM. Units: 0-100."
      ),
      source_name = "%TMIC / durlobactam %T>MIC (Singh 2026 Results; Table 1 EC50; Table S2, S3)"
    )
  )

  population <- list(
    species = "in vitro (hollow fiber system, M. abscessus ATCC 19977)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Mycobacterium abscessus reference strain ATCC 19977; sulbactam-durlobactam (1:1) MIC 4 mg/L (broth microdilution, 7H9 + 10% OADC, read at 72 h, 30 C)",
    system = paste(
      "Hollow fiber system model of M. abscessus (HFS-MAB): one unit per",
      "dose. Sulbactam-durlobactam (commercial 1:1 combination) was infused",
      "over 3 h to mimic intrapulmonary PK across a dose-fractionation",
      "design of human-equivalent doses (0, 3G q24h, 1.5G q12h, 1G q8h,",
      "4.5G q24h, 3G q12h, 1.5G q8h, 6G q24h, 3G q12h, 2G q8h, 3G q8h).",
      "Central-compartment sampling for drug concentration pre-dose and at",
      "3, 5, 8, 11, 16, 19 and 23.5 h; peripheral-compartment bacterial",
      "burden on days 0, 1, 2, 3, 4, 7, 10 and 14."
    ),
    disease_state = "in vitro model of M. abscessus lung disease",
    dose_range = "Durlobactam exposures spanning %T>MIC 0 to 100 percent (AUC0-24 0 to 780 mg*h/L; Table S2)",
    regions = "USA (University of Texas at Tyler)",
    notes = paste(
      "Day-0 bacterial burden (B0) was 4.88 log10 CFU/mL; non-treated",
      "controls grew to 8.46 log10 CFU/mL by day 14. Microbial kill was",
      "biphasic, deepest around day 3-4 with later regrowth, which is why",
      "each sampling day has its own sigmoid fit. The durlobactam mean",
      "target exposure (EC80 averaged over the seven days) was a %T>MIC of",
      "10.5 +/- 3.8 percent; the steep portion of the curve lay between 0",
      "and 10 percent exposure. This target was used in the Monte Carlo",
      "experiments for clinical dose selection."
    )
  )

  ini({
    # ----- Singh 2026 Table 1, durlobactam ----------------------------
    # log_cfu = Econ - Emax * X^H / (X^H + EC50^H), X = durlobactam %T>MIC.
    # Econ is the drug-free control burden; Emax the maximal reduction.
    le0_d1 <- log(5.21)
    label("Day 1 non-treated control burden Econ (log10 CFU/mL)") # Table 1, durlobactam, Day 1, Econ = 5.21
    lemax_d1 <- log(1.26)
    label("Day 1 maximal reduction in burden Emax (log10 CFU/mL)") # Table 1, durlobactam, Day 1, Emax = 1.26
    lhill_d1 <- log(6.04)
    label("Day 1 Hill coefficient H (unitless)") # Table 1, durlobactam, Day 1, H = 6.04
    lec50_d1 <- log(5.23)
    label("Day 1 %T>MIC at half-maximal effect EC50 (%)") # Table 1, durlobactam, Day 1, EC50 = 5.23

    le0_d2 <- log(5.43)
    label("Day 2 non-treated control burden Econ (log10 CFU/mL)") # Table 1, durlobactam, Day 2, Econ = 5.43
    lemax_d2 <- log(2.23)
    label("Day 2 maximal reduction in burden Emax (log10 CFU/mL)") # Table 1, durlobactam, Day 2, Emax = 2.23
    lhill_d2 <- log(7.17)
    label("Day 2 Hill coefficient H (unitless)") # Table 1, durlobactam, Day 2, H = 7.17
    lec50_d2 <- log(5.18)
    label("Day 2 %T>MIC at half-maximal effect EC50 (%)") # Table 1, durlobactam, Day 2, EC50 = 5.18

    le0_d3 <- log(6.59)
    label("Day 3 non-treated control burden Econ (log10 CFU/mL)") # Table 1, durlobactam, Day 3, Econ = 6.59
    lemax_d3 <- log(3.47)
    label("Day 3 maximal reduction in burden Emax (log10 CFU/mL)") # Table 1, durlobactam, Day 3, Emax = 3.47
    lhill_d3 <- log(7.32)
    label("Day 3 Hill coefficient H (unitless)") # Table 1, durlobactam, Day 3, H = 7.32
    lec50_d3 <- log(5.82)
    label("Day 3 %T>MIC at half-maximal effect EC50 (%)") # Table 1, durlobactam, Day 3, EC50 = 5.82

    le0_d4 <- log(7.12)
    label("Day 4 non-treated control burden Econ (log10 CFU/mL)") # Table 1, durlobactam, Day 4, Econ = 7.12
    lemax_d4 <- log(4.40)
    label("Day 4 maximal reduction in burden Emax (log10 CFU/mL)") # Table 1, durlobactam, Day 4, Emax = 4.40
    lhill_d4 <- log(1.41)
    label("Day 4 Hill coefficient H (unitless)") # Table 1, durlobactam, Day 4, H = 1.41
    lec50_d4 <- log(12.44)
    label("Day 4 %T>MIC at half-maximal effect EC50 (%)") # Table 1, durlobactam, Day 4, EC50 = 12.44

    le0_d7 <- log(7.88)
    label("Day 7 non-treated control burden Econ (log10 CFU/mL)") # Table 1, durlobactam, Day 7, Econ = 7.88
    lemax_d7 <- log(3.82)
    label("Day 7 maximal reduction in burden Emax (log10 CFU/mL)") # Table 1, durlobactam, Day 7, Emax = 3.82
    lhill_d7 <- log(8.56)
    label("Day 7 Hill coefficient H (unitless)") # Table 1, durlobactam, Day 7, H = 8.56
    lec50_d7 <- log(6.15)
    label("Day 7 %T>MIC at half-maximal effect EC50 (%)") # Table 1, durlobactam, Day 7, EC50 = 6.15

    le0_d10 <- log(8.46)
    label("Day 10 non-treated control burden Econ (log10 CFU/mL)") # Table 1, durlobactam, Day 10, Econ = 8.46
    lemax_d10 <- log(3.27)
    label("Day 10 maximal reduction in burden Emax (log10 CFU/mL)") # Table 1, durlobactam, Day 10, Emax = 3.27
    lhill_d10 <- log(9.82)
    label("Day 10 Hill coefficient H (unitless)") # Table 1, durlobactam, Day 10, H = 9.82
    lec50_d10 <- log(6.00)
    label("Day 10 %T>MIC at half-maximal effect EC50 (%)") # Table 1, durlobactam, Day 10, EC50 = 6.00

    le0_d14 <- log(8.46)
    label("Day 14 non-treated control burden Econ (log10 CFU/mL)") # Table 1, durlobactam, Day 14, Econ = 8.46
    lemax_d14 <- log(1.81)
    label("Day 14 maximal reduction in burden Emax (log10 CFU/mL)") # Table 1, durlobactam, Day 14, Emax = 1.81
    lhill_d14 <- log(8.05)
    label("Day 14 Hill coefficient H (unitless)") # Table 1, durlobactam, Day 14, H = 8.05
    lec50_d14 <- log(5.31)
    label("Day 14 %T>MIC at half-maximal effect EC50 (%)") # Table 1, durlobactam, Day 14, EC50 = 5.31

    # ----- Residual error ---------------------------------------------
    # Table 1 reports r2 only (0.63-0.93), no residual SD, so the endpoint
    # is deterministic.
    addSd_log_cfu <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0, not reported (log10 CFU/mL)") # Singh 2026 Table 1 gives r2 only, no residual SD
  })

  model({
    # PK/PD index: durlobactam %T>MIC, supplied in percent (0-100).
    pkpd_index <- FTMIC_DURLOBACTAM

    # Each sampling day has its own independent fit. The day is chosen from
    # the simulation time (days) with midpoints between sampling days as
    # cut points; predictions are meaningful only at t = 1, 2, 3, 4, 7,
    # 10 and 14.
    is_d1 <- (t < 1.5)
    is_d2 <- (t >= 1.5) * (t < 2.5)
    is_d3 <- (t >= 2.5) * (t < 3.5)
    is_d4 <- (t >= 3.5) * (t < 5.5)
    is_d7 <- (t >= 5.5) * (t < 8.5)
    is_d10 <- (t >= 8.5) * (t < 12)
    is_d14 <- (t >= 12)

    e0 <- is_d1 * exp(le0_d1) + is_d2 * exp(le0_d2) + is_d3 * exp(le0_d3) + is_d4 * exp(le0_d4) + is_d7 * exp(le0_d7) + is_d10 * exp(le0_d10) + is_d14 * exp(le0_d14)
    emax <- is_d1 * exp(lemax_d1) + is_d2 * exp(lemax_d2) + is_d3 * exp(lemax_d3) + is_d4 * exp(lemax_d4) + is_d7 * exp(lemax_d7) + is_d10 * exp(lemax_d10) + is_d14 * exp(lemax_d14)
    hill <- is_d1 * exp(lhill_d1) + is_d2 * exp(lhill_d2) + is_d3 * exp(lhill_d3) + is_d4 * exp(lhill_d4) + is_d7 * exp(lhill_d7) + is_d10 * exp(lhill_d10) + is_d14 * exp(lhill_d14)
    ec50 <- is_d1 * exp(lec50_d1) + is_d2 * exp(lec50_d2) + is_d3 * exp(lec50_d3) + is_d4 * exp(lec50_d4) + is_d7 * exp(lec50_d7) + is_d10 * exp(lec50_d10) + is_d14 * exp(lec50_d14)

    # Inhibitory sigmoid Emax on total burden (Singh 2026 Table 1): the
    # burden equals Econ at zero exposure and falls to Econ - Emax at
    # saturating exposure.
    log_cfu <- e0 - emax * pkpd_index^hill / (pkpd_index^hill + ec50^hill)

    log_cfu ~ add(addSd_log_cfu)
  })
}
