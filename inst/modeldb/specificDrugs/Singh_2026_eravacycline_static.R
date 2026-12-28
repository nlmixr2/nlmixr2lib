Singh_2026_eravacycline_static <- function() {
  description <- paste(
    "In vitro (static concentration-response study, Mycobacterium abscessus",
    "ATCC 19977). Inhibitory sigmoid Emax model of the 72-h bacterial burden",
    "against a static eravacycline concentration in cation-adjusted Mueller",
    "Hinton broth (Singh 2026). Algebraic model with no ODE: the concentration",
    "enters as a covariate. No residual error was reported, so addSd is fixed",
    "at 0. Companion models: Singh_2026_eravacycline_hfs (hollow-fiber",
    "exposure-response) and Singh_2026_eravacycline (human PK prior)."
  )
  reference <- paste(
    "Singh S, Shrivastava A, Boorgula GD, Long MC, Robbins B, Gumbo T, Srivastava S.",
    "Eravacycline pharmacokinetics/pharmacodynamics in the hollow fiber system",
    "model of Mycobacterium abscessus lung disease.",
    "Microbiol Spectr. 2026;14(1):e03432-25. doi:10.1128/spectrum.03432-25.",
    "PMID 41369235. PMCID PMC12772275. Parameters from Results, 'Static",
    "concentrations versus effect'."
  )
  vignette <- "Singh_2026_eravacycline"
  units <- list(
    time = "h (72-h readout; the model has no time dependence)",
    dosing = "mg/L (static eravacycline concentration, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("CONC_ERAVACYCLINE_MGL")

  covariateData <- list(
    CONC_ERAVACYCLINE_MGL = list(
      description = "Static in-vitro eravacycline concentration in the growth medium",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Singh 2026 fitted the 72-h burden against the absolute concentration",
        "(EC50 printed in mg/L, 0.33 x the 0.15 mg/L MIC). Tested",
        "concentrations 0.0075-10 mg/L (Methods). Set to 0 for drug-free",
        "controls."
      ),
      source_name = "eravacycline concentration (Methods, 'Eravacycline MIC and static concentration-response studies')"
    )
  )

  population <- list(
    species = "in vitro (static concentration-response study; Mycobacterium abscessus ATCC 19977)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Mycobacterium abscessus reference strain ATCC 19977; eravacycline MIC 0.15 mg/L (broth microdilution)",
    system = paste(
      "Static cultures in cation-adjusted Mueller Hinton broth, 5 mL at about",
      "10^5 CFU/mL with 50 uL of 100x eravacycline, two replicates per",
      "concentration, incubated 72 h at 30 C with shaking, washed twice and",
      "plated on Middlebrook 7H10 agar for CFU counts."
    ),
    disease_state = "in vitro Mycobacterium abscessus concentration-effect study",
    dose_range = "eravacycline 0.0075 to 10 mg/L, static",
    notes = paste(
      "The number of concentrations in the range is not stated, so",
      "n_subjects is not given. Fit r2 = 0.97."
    )
  )

  ini({
    # Inhibitory sigmoid Emax model, Results 'Static concentrations versus effect'
    le0 <- log(5.31)
    label("72-h bacterial burden in the non-treated control Econ (log10 CFU/mL)") # Results, 'bacterial burden in the nontreated control (Econ) was 5.31 +/- 0.25 log10 CFU/mL'
    lemax <- log(5.58)
    label("Maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Results, 'Emax compared with Econ was 5.58 +/- 0.34 log10 CFU/mL'
    lhill <- log(0.87)
    label("Hill coefficient H (unitless)") # Results, 'H (Hill coefficient) was 0.87 +/- 0.12'
    lec50 <- log(0.05)
    label("Concentration at half-maximal effect EC50 (mg/L)") # Results, 'EC50 ... was 0.05 +/- 0.01 mg/L, which is 0.33x of the MIC'

    # Only r2 = 0.97 is reported, no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported (log10 CFU/mL)") # Results report r2 = 0.97 only
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    hill <- exp(lhill)
    ec50 <- exp(lec50)

    # Inhibitory sigmoid Emax; e0 - emax is the burden at saturating
    # concentration (-0.27 log10 CFU/mL, below the plating floor).
    conc <- CONC_ERAVACYCLINE_MGL
    log_cfu <- e0 - emax * conc^hill / (conc^hill + ec50^hill)
    log_cfu ~ add(addSd)
  })
}
