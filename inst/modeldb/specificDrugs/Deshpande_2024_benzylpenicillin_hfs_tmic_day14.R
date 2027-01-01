Deshpande_2024_benzylpenicillin_hfs_tmic_day14 <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of intracellular Mycobacterium avium",
    "complex, HFS-MAC). Inhibitory sigmoid Emax exposure-response model of the",
    "day-14 bacterial burden against the percentage of the dosing interval the",
    "benzylpenicillin concentration stays above the MIC, %T>MIC (Deshpande 2024",
    "Figure 1D and Supplementary Table S2; AICc -2.62, r^2 = 0.98). Emax was",
    "constrained to the observed day-14 span between control and highest",
    "exposure (4.786 log10 CFU/mL). Algebraic model with no ODE and no time",
    "dependence: exposure enters as the covariate FTMIC_BENZYLPENICILLIN and",
    "predictions refer to day 14 of benzylpenicillin treatment. No residual",
    "error was reported, so addSd is fixed at 0. Siblings for the other",
    "converged sampling days: Deshpande_2024_benzylpenicillin_hfs_tmic_day2,",
    "Deshpande_2024_benzylpenicillin_hfs_tmic_day7,",
    "Deshpande_2024_benzylpenicillin_hfs_tmic_day21; kill-rate fit:",
    "Deshpande_2024_benzylpenicillin_hfs_tmic; two-population ODE:",
    "Deshpande_2024_benzylpenicillin_hfs."
  )
  reference <- paste(
    "Deshpande D, Magombedze G, Srivastava S, Gumbo T.",
    "Antibacterial action of penicillin against Mycobacterium avium complex.",
    "IJTLD Open. 2024;1(8):362-368. doi:10.5588/ijtldopen.24.0238.",
    "PMID 39131587. PMCID PMC11308404.",
    "Equation from Methods Eq. 1 (and Supplementary Methods Eq. 1); estimates",
    "from Supplementary Table S2 (Day 14 column) and Figure 1D."
  )
  vignette <- "Deshpande_2024_benzylpenicillin"
  units <- list(
    time = "day (day-14 readout; the model has no time dependence)",
    dosing = "percent (benzylpenicillin %T>MIC, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("FTMIC_BENZYLPENICILLIN")

  covariateData <- list(
    FTMIC_BENZYLPENICILLIN = list(
      description = "Percentage of the dosing interval during which the benzylpenicillin concentration exceeds the MIC (%T>MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "Target exposures of the seven HFS-MAC regimens against the M. avium ATCC 700898 MIC of 2 mg/L: R2 20, R3 40, R4 50, R5 60, R6 66, R7 75 and R8 100% (continuous infusion). On the percent scale (0-100), the scale of the fitted EC50. Set to 0 for the non-treated control (R1).",
      source_name = "%TMIC (Methods; Figure 1D x-axis '% of dosing interval concentration persists above MIC'; Supplementary Table S2)"
    )
  )

  population <- list(
    species = "in vitro (hollow fiber system model of intracellular Mycobacterium avium complex, HFS-MAC)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = paste(
      "Mycobacterium avium ATCC 700898 (benzylpenicillin MIC 2 mg/L);",
      "intracellular in THP-1 monocytes"
    ),
    system = paste(
      "Eight HFS-MAC units: non-treated control R1 and seven benzylpenicillin",
      "regimens, once daily (R2), twice daily (R3-R7) or continuous infusion",
      "(R8), for 28 days. Peripheral-compartment bacterial burden was measured",
      "on Middlebrook 7H10 agar on days 0, 2, 7, 14, 21 and 28; Day-0 burden",
      "was 5.85 log10 CFU/mL."
    ),
    disease_state = "in vitro model of intracellular Mycobacterium avium complex lung disease",
    dose_range = "%T>MIC 0 (control), 20, 40, 50, 60, 66, 75 and 100%",
    regions = "USA",
    notes = paste(
      "Day-14 inhibitory sigmoid Emax fit with Emax constrained to the observed",
      "day-14 span (4.786 log10 CFU/mL; Supplementary Table S2, r^2 = 0.98).",
      "%T>MIC had the lowest corrected AIC (-2.62) on day 14 compared with",
      "Cmax/MIC (15.37) and AUC/MIC (16.10) (Supplementary Table S1). The",
      "paper noted that per-day sigmoid Emax parameters shifted across sampling",
      "days and adopted the kill-rate exposure-response",
      "Deshpande_2024_benzylpenicillin_hfs_tmic for dose selection."
    )
  )

  ini({
    # Supplementary Table S2, Day 14 column (r^2 = 0.98):
    #   Econ = 8.28 (95% CI 7.98 to 8.59) log10 CFU/mL
    #   Emax = 4.786 (Fixed) log10 CFU/mL
    #   H = 14.63 (95% CI 4.66 to 24.61)
    #   EC50 %TMIC = 82.24 (95% CI 75.03 to 89.45) %
    le0 <- log(8.28)
    label("Day-14 bacterial burden in non-treated control, Econ (log10 CFU/mL)") # Supplementary Table S2, Day 14, 'Econ [log10 CFU/mL]' = 8.28 (7.98 to 8.59)
    lemax <- fixed(log(4.786))
    label("Maximal reduction in day-14 bacterial burden, constrained to observed span, Emax (log10 CFU/mL)") # Supplementary Table S2, Day 14, 'Emax [log10 CFU/mL]' = 4.786 (Fixed)
    lec50 <- log(82.24)
    label("%T>MIC giving half the maximal day-14 reduction, EC50 (%)") # Supplementary Table S2, Day 14, 'EC50 %TMIC' = 82.24 (75.03 to 89.45)
    hill <- 14.63
    label("Hill coefficient H (unitless)") # Supplementary Table S2, Day 14, 'H' = 14.63 (4.66 to 24.61)

    # No residual error was reported (only r^2), so the model is for typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported (log10 CFU/mL)") # not reported in the source (Supplementary Table S2 gives r^2 only)
  })
  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # PK/PD index %T>MIC (percent, 0-100).
    tmic <- FTMIC_BENZYLPENICILLIN

    # Inhibitory sigmoid Emax (Methods Eq. 1). Written in normalized ratio form
    # (equivalent to e0 - emax * tmic^hill / (tmic^hill + ec50^hill)); the
    # printed equation omits brackets around the Emax term.
    ratio <- tmic / ec50
    log_cfu <- e0 - emax * ratio^hill / (1 + ratio^hill)
    log_cfu ~ add(addSd)
  })
}
