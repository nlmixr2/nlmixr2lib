Deshpande_2024_benzylpenicillin_hfs_tmic <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of intracellular Mycobacterium avium",
    "complex, HFS-MAC). Sigmoid Emax exposure-response model of the",
    "benzylpenicillin kill rate gamma_s against the percentage of the dosing",
    "interval the concentration stays above the MIC, %T>MIC (Deshpande 2024",
    "Figure 3; r^2 = 0.97): a single equation over the per-regimen kill rates",
    "estimated with the two-population model Deshpande_2024_benzylpenicillin_hfs.",
    "The kill rate rises from Econ = 0 with no drug to Emax at saturating",
    "exposure. The exposure giving 80% of Emax, %T>MIC 84.6%, is the target the",
    "paper used for Monte Carlo dose finding. The curve drawn in Figure 3 does",
    "not follow the printed EC50; this file encodes the printed estimates (see",
    "the vignette). Algebraic model with no ODE and no time dependence: exposure",
    "enters as the covariate FTMIC_BENZYLPENICILLIN. No residual error was",
    "reported, so addSd is fixed at 0."
  )
  reference <- paste(
    "Deshpande D, Magombedze G, Srivastava S, Gumbo T.",
    "Antibacterial action of penicillin against Mycobacterium avium complex.",
    "IJTLD Open. 2024;1(8):362-368. doi:10.5588/ijtldopen.24.0238.",
    "PMID 39131587. PMCID PMC11308404.",
    "Estimates from the Results text describing Figure 3."
  )
  vignette <- "Deshpande_2024_benzylpenicillin"
  units <- list(
    time = "day (the model has no time dependence)",
    dosing = "percent (benzylpenicillin %T>MIC, supplied as a covariate)",
    concentration = "1/day (kill_rate; the paper labels it log10 CFU/mL/day)"
  )

  depends <- c("FTMIC_BENZYLPENICILLIN")

  covariateData <- list(
    FTMIC_BENZYLPENICILLIN = list(
      description = "Percentage of the dosing interval during which the benzylpenicillin concentration exceeds the MIC (%T>MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "Target exposures of the seven HFS-MAC regimens against the M. avium ATCC 700898 MIC of 2 mg/L: R2 20, R3 40, R4 50, R5 60, R6 66, R7 75 and R8 100% (continuous infusion). On the percent scale (0-100), the scale of the fitted EC50. Set to 0 for the non-treated control.",
      source_name = "%TMIC (Methods; Figure 3 x-axis '% of dosing interval concentration persists above MIC')"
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
      "(R8), for 28 days. Each regimen's kill rate gamma_s comes from fitting",
      "the two-population model Deshpande_2024_benzylpenicillin_hfs to that",
      "unit's bacterial burden."
    ),
    disease_state = "in vitro model of intracellular Mycobacterium avium complex lung disease",
    dose_range = "%T>MIC 0 (control), 20, 40, 50, 60, 66, 75 and 100%",
    regions = "USA",
    notes = paste(
      "Fitted to the eight per-regimen kill rates (Table, row 'gamma s'; 0 for",
      "the control); the regression program dropped one point as an outlier",
      "(Figure 3 legend), and Figure 3 plots seven points, without the R6",
      "(%T>MIC 66%) value 0.99. %T>MIC had the best AIC (-38.79) of the PK/PD",
      "indices tested."
    )
  )

  ini({
    # Results: 'The parameter estimates were an gamma Emax of 1.02 (95% CI 0.82-1.22)
    # log10 CFU/mL/day, EC50 %TMIC of 59.40 (95% CI 54.0-58.26), H of 3.92 (95% CI
    # 1.03-6.82), with an gamma Econ of 0 (r2 = 0.97).'
    e0 <- fixed(0); label("Kill rate in the non-treated control, Econ (1/day)") # Results: 'with an gamma Econ of 0'
    lemax <- log(1.02); label("Maximal kill rate Emax (1/day)") # Results: 'gamma Emax of 1.02 (95% CI 0.82-1.22)'
    lec50 <- log(59.40); label("%T>MIC giving the half-maximal kill rate EC50 (%)") # Results: 'EC50 %TMIC of 59.40 (95% CI 54.0-58.26)'
    hill <- 3.92; label("Hill coefficient H (unitless)") # Results: 'H of 3.92 (95% CI 1.03-6.82)'

    # No residual error was reported (only r^2), so the model is for typical-value simulation.
    addSd <- fixed(0); label("Additive residual SD on the kill rate; not reported (1/day)") # not reported in the source
  })
  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # PK/PD index %T>MIC (percent, 0-100).
    tmic <- FTMIC_BENZYLPENICILLIN

    # Methods Eq. 1 with gamma in place of the burden: the kill rate increases
    # with exposure from Econ (0) towards Econ + Emax.
    kill_rate <- e0 + emax * tmic^hill / (tmic^hill + ec50^hill)
    kill_rate ~ add(addSd)
  })
}
