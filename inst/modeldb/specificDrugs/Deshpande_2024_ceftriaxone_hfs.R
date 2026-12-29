Deshpande_2024_ceftriaxone_hfs <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of intracellular Mycobacterium avium",
    "complex, HFS-MAC; five clinical MAC isolates in THP-1 monocytes).",
    "Bacterial growth-and-kill model for ceftriaxone monotherapy and the",
    "azithromycin-ethambutol-rifabutin standard of care (Deshpande 2024, Eq. 1):",
    "the bacterial burden grows logistically at the rate r towards the carrying",
    "capacity Kmax and is killed at the first-order rate gamma. r and Kmax were",
    "estimated from the non-treated controls and held fixed while gamma was",
    "fitted to each strain and treatment arm (Table 1). The drug exposure is not",
    "an input: the regimens mimicked human lung concentration-time profiles of",
    "ceftriaxone 2 g once daily (%T>MIC 100%) and of the standard-of-care doses.",
    "The ini() defaults are the all-strains ceftriaxone fit; the per-strain and",
    "standard-of-care sets are listed in comments and in the vignette and are",
    "applied through rxSolve(params = ). Kmax is not tabulated and was read from",
    "the plateaus of Supplementary Figure S3. No residual error was reported, so",
    "addSd is fixed at 0."
  )
  reference <- paste(
    "Deshpande D, Magombedze G, Boorgula GD, Chapagain M, Srivastava S, Gumbo T.",
    "Ceftriaxone efficacy for Mycobacterium avium complex lung disease in the",
    "hollow fiber and translation to sustained sputum culture conversion in",
    "patients. J Infect Dis. 2024;230(2):e230-e240. doi:10.1093/infdis/jiad545.",
    "PMID 38036299. PMCID PMC11326821.",
    "Eq. 1 from the Introduction; estimates from Table 1; Kmax digitised from",
    "Supplementary Figure S3."
  )
  vignette <- "Deshpande_2024_ceftriaxone"
  units <- list(
    time = "day",
    dosing = "none (drug effect enters through the arm-specific kill rate)",
    concentration = "log10 CFU/mL (log_cfu); CFU/mL (state cfu)"
  )

  compartmentData <- list(
    cfu = list(
      analyte = "Mycobacterium avium complex, intracellular bacterial burden",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (hollow fiber system model of intracellular Mycobacterium avium complex, HFS-MAC)",
    n_subjects = 30L,
    n_studies = 1L,
    organism = paste(
      "Five clinical MAC isolates (2 M. avium, 3 M. intracellulare) in THP-1",
      "monocytes; ceftriaxone MICs 2, 2, 0.5, 2 and 4 mg/L for strains 1-5",
      "(Supplementary Table S2)"
    ),
    system = paste(
      "Hollow fiber units in duplicate per strain and condition: non-treated",
      "control, ceftriaxone monotherapy and the three-drug standard of care",
      "(azithromycin, ethambutol, rifabutin), each infused once daily to mimic",
      "intrapulmonary concentration-time profiles (ceftriaxone %T>MIC 100% in",
      "every unit). Peripheral-compartment bacterial burden by agar CFU and by",
      "MGIT time-to-positivity converted to CFU/mL, sampled up to day 28."
    ),
    disease_state = "in vitro model of intracellular Mycobacterium avium complex lung disease",
    dose_range = paste(
      "Ceftriaxone at the human 2 g once-daily lung exposure (HFS AUC0-24 not",
      "printed, %T>MIC 100%); standard of care at azithromycin AUC0-24 15.01,",
      "ethambutol 14.14 and rifabutin 5.29 mg*h/L"
    ),
    regions = "USA",
    notes = paste(
      "n_subjects counts the hollow fiber units: five strains x three",
      "conditions x duplicate units. The model was fitted under a Gaussian",
      "likelihood by MCMC (R package FME, 15000 samples, uniform priors);",
      "credible intervals are the 2.5th-97.5th posterior quantiles. The paper",
      "translated the fitted trajectories to sputum culture conversion in",
      "patients with nonlinear translation factors from earlier work; that",
      "translation is not part of this model."
    )
  )

  ini({
    # Table 1 parameter sets (95% CI in the paper). gamma is per arm; B0 and r
    # are per strain. Kmax digitised from the Supplementary Figure S3 plateaus.
    #   strain  B0    r     gamma_SOC  gamma_ceftriaxone  Kmax
    #   1       5.58  0.26  0.37       0.30               8.9
    #   2       5.30  0.35  0.49       0.46               8.5
    #   3       5.53  0.30  0.53       0.54               8.5
    #   4       6.04  0.22  0.24       0.52               8.5
    #   5       5.71  0.25  0.14       0.48               8.5
    #   All     5.51  0.30  0.38       0.49               8.5
    # Defaults = the 'All' row, ceftriaxone arm.

    # Growth rate: estimated from the non-treated controls and held fixed when
    # gamma was fitted (Methods, 'Model Parameter Estimation').
    lkgrow <- fixed(log(0.30)); label("Bacterial growth rate r (1/day)") # Table 1, row 'All', 'Growth Rate' = 0.30 (.27-.33)

    # Carrying capacity: estimated with r from the controls (Methods) but not
    # tabulated; read by the maintainers from the plateau of the model curve in
    # Supplementary Figure S3F (all strains), 8.5 log10 CFU/mL.
    log10_cfumax <- fixed(8.5); label("Carrying capacity Kmax (log10 CFU/mL)") # Digitised by the maintainers from Supplementary Figure S3F plateau (all strains)

    # Kill rate of the arm (ceftriaxone monotherapy, all strains).
    lkkill <- log(0.49); label("Kill rate gamma (1/day)") # Table 1, row 'All', 'Ceftriaxone gamma' = 0.49 (.47-.52)

    # Baseline inoculum (the fitted B0).
    log10_cfu0 <- 5.51; label("Baseline inoculum B0 (log10 CFU/mL)") # Table 1, row 'All', 'Baseline Inoculum' = 5.51 (5.38-5.66)

    # Residual error: Gaussian likelihood, variance not printed.
    addSd <- fixed(0); label("Additive residual error on log10 CFU/mL; not reported (log10 CFU/mL)") # not reported in the source
  })
  model({
    kgrow <- exp(lkgrow)
    kkill <- exp(lkkill)
    cfumax <- 10^log10_cfumax

    # Eq. 1: dB/dt = r * B * (1 - B / Kmax) - gamma * B. The rates are first-order
    # on the linear CFU/mL scale although Table 1 labels them 'log10 CFU/mL/d'.
    cfu(0) <- 10^log10_cfu0
    d/dt(cfu) <- kgrow * cfu * (1 - cfu / cfumax) - kkill * cfu

    log_cfu <- log10(cfu)
    log_cfu ~ add(addSd)
  })
}
