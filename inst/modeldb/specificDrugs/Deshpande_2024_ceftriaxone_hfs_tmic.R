Deshpande_2024_ceftriaxone_hfs_tmic <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of intracellular Mycobacterium avium",
    "complex, HFS-MAC; M. avium subsp. hominissuis ATCC 700898 in THP-1",
    "monocytes). Inhibitory sigmoid Emax exposure-response model of the day-7",
    "bacterial burden against the percentage of the 24 h dosing interval the",
    "ceftriaxone concentration stays above the MIC, %T>MIC (Deshpande 2024",
    "Results; r^2 = 0.86), fitted to the hollow fiber units with and without",
    "avibactam combined. Day 7 had the best AIC of the sampling days, and its",
    "EC80, %T>MIC 100%, is the target the paper used for Monte Carlo dose",
    "selection. Algebraic model with no ODE and no time dependence: exposure",
    "enters as the covariate FTMIC_CEFTRIAXONE and predictions refer to day 7",
    "of once-daily ceftriaxone. No residual error was reported, so addSd is",
    "fixed at 0."
  )
  reference <- paste(
    "Deshpande D, Magombedze G, Boorgula GD, Chapagain M, Srivastava S, Gumbo T.",
    "Ceftriaxone efficacy for Mycobacterium avium complex lung disease in the",
    "hollow fiber and translation to sustained sputum culture conversion in",
    "patients. J Infect Dis. 2024;230(2):e230-e240. doi:10.1093/infdis/jiad545.",
    "PMID 38036299. PMCID PMC11326821.",
    "Equation and estimates from the Results, 'Ceftriaxone Exposure-Effect",
    "HFS-MAC Study With and Without Avibactam'."
  )
  vignette <- "Deshpande_2024_ceftriaxone"
  units <- list(
    time = "day (day-7 readout; the model has no time dependence)",
    dosing = "percent (ceftriaxone %T>MIC, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("FTMIC_CEFTRIAXONE")

  covariateData <- list(
    FTMIC_CEFTRIAXONE = list(
      description = "Percentage of the 24 h dosing interval during which the ceftriaxone concentration exceeds the MIC (%T>MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "Deshpande 2024 calculated %T>MIC from the measured hollow-fiber central-compartment concentrations against the ATCC 700898 MIC of 4 mg/L (Figure 2A and 2B). On the percent scale (0-100), the scale of the fitted EC50. Set to 0 for non-treated controls.",
      source_name = "%TMIC (Methods; Figure 3 x-axis '% of dosing interval concentration persists above MIC')"
    )
  )

  population <- list(
    species = "in vitro (hollow fiber system model of intracellular Mycobacterium avium complex, HFS-MAC)",
    n_subjects = 14L,
    n_studies = 1L,
    organism = paste(
      "Mycobacterium avium subsp. hominissuis ATCC 700898 (ceftriaxone MIC",
      "4 mg/L) in THP-1 monocytes"
    ),
    system = paste(
      "HFS-MAC units without avibactam (the Supplementary Methods count eight",
      "including two non-treated controls; Figure 2A shows seven ceftriaxone",
      "regimens, R1-R7) and six units with avibactam 15 mg/L as a continuous",
      "infusion (the highest and lowest ceftriaxone doses omitted). n_subjects",
      "counts the 14 units of Supplementary Methods. Ceftriaxone was infused once daily for 28 days with an",
      "8 h half-life; peripheral-compartment bacterial burden on days 0, 2, 7,",
      "14, 21 and 28."
    ),
    disease_state = "in vitro model of intracellular Mycobacterium avium complex lung disease",
    dose_range = "%T>MIC from 0% (non-treated control) to 100%",
    regions = "USA",
    notes = paste(
      "Avibactam did not change EC50 or Emax on any sampling day",
      "(Supplementary Table S1), so the authors pooled the units with and",
      "without avibactam in one regression per day (Figure 3C). Only the day-7",
      "pooled estimates are printed; the day 14, 21 and 28 pooled fits and the",
      "Hill coefficients of the per-arm fits in Supplementary Table S1 are not."
    )
  )

  ini({
    # Results: 'Effect(log10CFU/mL) = [7.38 - 3.23*%TMIC^1.55]/[41.86^1.55 +
    # %TMIC^1.55], r2 = 0.86, where the EC50 was %TMIC of 41.86%, Econ was 7.38
    # log10 CFU/mL, Emax was 3.23 log10 CFU/mL, and Hill factor was 1.55.'
    le0 <- log(7.38); label("Day-7 bacterial burden with no drug, Econ (log10 CFU/mL)") # Results: 'Econ was 7.38 log10 CFU/mL'
    lemax <- log(3.23); label("Maximal reduction in day-7 bacterial burden, Emax (log10 CFU/mL)") # Results: 'Emax was 3.23 log10 CFU/mL'
    lec50 <- log(41.86); label("%T>MIC giving half the maximal reduction, EC50 (%)") # Results: 'the EC50 was %TMIC of 41.86%'
    hill <- 1.55; label("Hill coefficient H (unitless)") # Results: 'Hill factor was 1.55'

    # No residual error was reported (only r^2), so the model is for typical-value simulation.
    addSd <- fixed(0); label("Additive residual SD on log10 CFU/mL; not reported (log10 CFU/mL)") # not reported in the source
  })
  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # PK/PD index %T>MIC (percent, 0-100).
    tmic <- FTMIC_CEFTRIAXONE

    # Inhibitory sigmoid Emax. The printed equation drops the brackets around
    # the Emax term; the standard form Econ - Emax * X^H / (EC50^H + X^H) is the
    # one that gives the stated EC80 of 100%.
    log_cfu <- e0 - emax * tmic^hill / (ec50^hill + tmic^hill)
    log_cfu ~ add(addSd)
  })
}
