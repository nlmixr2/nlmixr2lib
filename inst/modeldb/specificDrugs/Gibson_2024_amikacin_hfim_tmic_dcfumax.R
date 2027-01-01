Gibson_2024_amikacin_hfim_tmic_dcfumax <- function() {
  description <- paste(
    "In vitro (hollow fiber infection model, HFIM; Mycobacterium abscessus",
    "ATCC 19977). Inhibitory sigmoid Emax exposure-response model of amikacin",
    "driven by %T>MIC, the percentage of the dosing interval during which the",
    "HFIM concentration exceeds the MIC of 8 ug/mL (Gibson 2024 Figure 3A; the",
    "best-fitting index, R^2 = 0.78, EC50 = 36 %T>MIC). The output is",
    "DeltaCFUmax, the maximum decrease in log10 CFU/mL against the time-matched",
    "untreated control over 14 days of amikacin monotherapy (a signed, negative",
    "number). The paper prints only EC50; the drug-free value, Emax and the Hill",
    "coefficient were digitised from the curve drawn in Figure 3A with EC50",
    "held at 36, and reproduce the printed R^2 (0.78) and AIC (24.2) against",
    "the Table 1 data. Algebraic model with no ODE and no time dependence:",
    "exposure enters as the covariate FTMIC_AMIKACIN. No residual error was",
    "reported, so addSd is fixed at 0. Siblings:",
    "Gibson_2024_amikacin_hfim_aucmic_dcfumax,",
    "Gibson_2024_amikacin_hfim_tmic_dgr, Gibson_2024_amikacin_hfim_aucmic_dgr."
  )
  reference <- paste(
    "Gibson JE, Nandanwar N, Neely MN. Time-dependent pharmacodynamics of",
    "amikacin on Mycobacterium abscessus growth and resistance emergence.",
    "Microbiol Spectr. 2024;12(2):e03222-23. doi:10.1128/spectrum.03222-23.",
    "PMCID: PMC10846206. EC50, R^2 and AIC in Results; data in Table 1; curve",
    "in Figure 3A; per-timepoint AIC in supplementary Table S1."
  )
  vignette <- "Gibson_2024_amikacin"
  units <- list(
    time = "day (14-day experiment summary; the model has no time dependence)",
    dosing = "percent (amikacin %T>MIC, supplied as a covariate)",
    concentration = "log10 CFU/mL (nadir_log_cfu_change)"
  )

  depends <- c("FTMIC_AMIKACIN")

  covariateData <- list(
    FTMIC_AMIKACIN = list(
      description = "Percentage of the dosing interval during which the amikacin concentration exceeds the MIC (%T>MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "Gibson 2024 computed %T>MIC as the time within one dosing interval that the HFIM concentrations exceeded the MIC of M. abscessus ATCC 19977 (8 ug/mL), divided by the interval (Methods, PK-PD modeling; Table 1 values 6.5 to 100). For the thrice-weekly schedule the interval is one week. On the percent scale (0-100), the scale of the fitted EC50. Set to 0 for untreated controls.",
      source_name = "%Time > MIC / %T > MIC (Table 1; Figure 3A x-axis)"
    )
  )

  population <- list(
    species = "in vitro (hollow fiber infection model, HFIM; Mycobacterium abscessus ATCC 19977)",
    n_subjects = 12L,
    n_studies = 1L,
    organism = "Mycobacterium abscessus ATCC 19977, log-phase growth; amikacin MIC 8 ug/mL by CLSI broth microdilution; baseline amikacin resistance frequency 1.9 (SD 2.4) x 10^-7 on 3x MIC agar",
    system = paste(
      "Polysulfone hollow-fiber cartridges (C2011, FiberCell Systems) inoculated",
      "with 1e6 CFU/mL in cation-adjusted Mueller-Hinton II broth in the",
      "extracapillary space. Amikacin was infused over 30-60 min (or",
      "continuously) by syringe pump, with a 3 h half-life set by the dilution",
      "pumps, to target free Cmax values chosen to approximate human pediatric",
      "doses. Total and resistant (3x MIC agar) CFU sampled on days 1, 2, 3, 5,",
      "7, 10 and 14."
    ),
    disease_state = "in vitro model of Mycobacterium abscessus pulmonary infection",
    dose_range = "12 amikacin arms: continuous infusion (15 ug/mL), q12h, q24h, thrice weekly and every 7 days, with target end-of-infusion Cmax 12.6-149.6 ug/mL (approximate human pediatric doses 3.5-40 mg/kg); plus untreated controls",
    notes = paste(
      "n_subjects counts the 12 treated HFIM arms of Table 1, each contributing",
      "one DeltaCFUmax. The fit is a naive-pooled non-linear least-squares",
      "regression (R minpack.lm) of the 12 arm summaries. Amikacin monotherapy;",
      "resistance emerged in every arm."
    )
  )

  paper_specific_compartments <- c("nadir_log_cfu_change")

  ini({
    # Gibson 2024 Methods equation: DeltaCFUmax = y0 - Emax * x^h / (EC50^h + x^h), x = %T>MIC.
    # Only EC50 is printed. y0, Emax and h were digitised from the curve drawn in Figure 3A
    # (186 traced pixel columns) by least squares with EC50 fixed at the printed 36; with EC50
    # left free the same trace returns 35.75. Scored against the 12 Table 1 points the curve
    # gives R^2 = 0.780 and AIC = 24.2 (Results print R^2 = 0.78 and AIC 24.8; Table S1 prints 24.2).
    e0 <- -2.17
    label("DeltaCFUmax at zero exposure, y0 (log10 CFU/mL)") # Figure 3A, digitised drug-free plateau (fit -2.167)
    lemax <- log(2.11)
    label("Maximal additional decrease in DeltaCFUmax, Emax (log10 CFU/mL)") # Figure 3A, digitised (fit 2.113)
    lec50 <- log(36)
    label("%T>MIC at half-maximal effect, EC50 (%)") # Results: 'an EC50 of 36%T > MIC' for DeltaCFUmax
    lhill <- log(10.1)
    label("Hill coefficient h (unitless)") # Figure 3A, digitised (fit 10.05)

    # No residual SD was reported (only R^2 and AIC), so the model is for typical-value prediction.
    addSd <- fixed(0)
    label("Additive residual SD on DeltaCFUmax; not reported (log10 CFU/mL)") # Results report R^2 and AIC only
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index %T>MIC (percent, 0-100).
    tmic <- FTMIC_AMIKACIN

    # Inhibitory sigmoid Emax model; e0 - emax is the value at saturating exposure.
    nadir_log_cfu_change <- e0 - emax * tmic^hill / (ec50^hill + tmic^hill)
    nadir_log_cfu_change ~ add(addSd)
  })
}
