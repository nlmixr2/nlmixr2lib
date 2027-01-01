Gibson_2024_amikacin_hfim_aucmic_dgr <- function() {
  description <- paste(
    "In vitro (hollow fiber infection model, HFIM; Mycobacterium abscessus",
    "ATCC 19977). Sigmoid Emax exposure-response model of amikacin driven by",
    "the AUC24:MIC ratio (Gibson 2024 Figure 3E; R^2 = 0.36, AIC 51.9, a",
    "worse fit than %T>MIC). The output is the day of growth recovery (DGR),",
    "the day on which CFU had rebounded by 1 log10 above its minimum in a",
    "treated arm, the paper's marker of amikacin resistance emergence; it",
    "rises with exposure. The paper prints no parameter of this fit; all four",
    "were digitised from the curve drawn in Figure 3E and reproduce the",
    "printed R^2 (0.36) and AIC (51.9) against the Table 1 data. Algebraic",
    "model with no ODE and no time dependence: exposure enters as the",
    "covariate AUC_AMIKACIN, divided by the MIC (8 ug/mL). No residual error",
    "was reported, so addSd is fixed at 0. Siblings:",
    "Gibson_2024_amikacin_hfim_tmic_dcfumax,",
    "Gibson_2024_amikacin_hfim_aucmic_dcfumax,",
    "Gibson_2024_amikacin_hfim_tmic_dgr."
  )
  reference <- paste(
    "Gibson JE, Nandanwar N, Neely MN. Time-dependent pharmacodynamics of",
    "amikacin on Mycobacterium abscessus growth and resistance emergence.",
    "Microbiol Spectr. 2024;12(2):e03222-23. doi:10.1128/spectrum.03222-23.",
    "PMCID: PMC10846206. R^2 and AIC in Results; data in Table 1; curve in",
    "Figure 3E."
  )
  vignette <- "Gibson_2024_amikacin"
  units <- list(
    time = "day (growth_recovery_day, days after inoculation)",
    dosing = "mg*h/L (amikacin average daily AUC, supplied as a covariate)",
    concentration = "day (growth_recovery_day)"
  )

  depends <- c("AUC_AMIKACIN")

  covariateData <- list(
    AUC_AMIKACIN = list(
      description = "Amikacin area under the HFIM concentration-time curve per 24 h (AUC24), numerator of the AUC24:MIC PK/PD index",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Gibson 2024 computed AUC24 by trapezoidal approximation of the HFIM concentrations (Methods, PK-PD modeling) and reports it only as AUC24:MIC (Table 1, 7.2 to 54). For the thrice-weekly and once-weekly schedules it is the average AUC per 24 h over the week (weekly AUC / 7), which is how the Table 1 values reproduce from a 3 h half-life. The ratio is split into the absolute AUC24 and the model parameter mic = 8 ug/mL. Set to 0 for untreated controls.",
      source_name = "AUC24:MIC (Table 1; Figure 3E x-axis) x MIC"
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
      "one day of growth recovery, linearly interpolated between the sampling",
      "days. The fit is a naive-pooled non-linear least-squares regression",
      "(R minpack.lm) of the 12 arm summaries. Amikacin monotherapy; resistance",
      "emerged in every arm."
    )
  )

  paper_specific_compartments <- c("growth_recovery_day")

  ini({
    # Amikacin MIC of the challenge strain; a measured design constant, not estimated.
    mic <- fixed(8)
    label("Amikacin MIC of M. abscessus ATCC 19977 (ug/mL)") # Results: 'For the ATCC strain of Mab used, amikacin MIC was 8 ug/mL'; Table 1 footnote d

    # Gibson 2024 Methods equation: DGR = y0 + Emax * x^h / (EC50^h + x^h), x = AUC24:MIC.
    # No parameter of this fit is printed. All four were digitised from the curve drawn in
    # Figure 3E (184 traced pixel columns) by least squares. Scored against the 12 Table 1
    # points the curve gives R^2 = 0.360 and AIC = 51.9 (Results print R^2 = 0.36 and AIC 51.9).
    e0 <- 3.01
    label("Day of growth recovery at zero exposure, y0 (day)") # Figure 3E, digitised drug-free plateau (fit 3.008)
    lemax <- log(2.69)
    label("Maximal delay of growth recovery, Emax (day)") # Figure 3E, digitised (fit 2.689)
    lec50 <- log(21.4)
    label("AUC24:MIC at half-maximal effect, EC50 (h)") # Figure 3E, digitised (fit 21.44)
    lhill <- log(15.1)
    label("Hill coefficient h (unitless)") # Figure 3E, digitised (fit 15.10)

    # No residual SD was reported (only R^2 and AIC), so the model is for typical-value prediction.
    addSd <- fixed(0)
    label("Additive residual SD on the day of growth recovery; not reported (day)") # Results report R^2 and AIC only
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC24:MIC (h).
    aucmic <- AUC_AMIKACIN / mic

    # Sigmoid Emax model; growth recovery is delayed from e0 towards e0 + emax.
    growth_recovery_day <- e0 + emax * aucmic^hill / (ec50^hill + aucmic^hill)
    growth_recovery_day ~ add(addSd)
  })
}
