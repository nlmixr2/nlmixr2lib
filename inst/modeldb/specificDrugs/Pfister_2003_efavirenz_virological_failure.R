Pfister_2003_efavirenz_virological_failure <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-response model for time to",
    "virological failure on efavirenz-containing salvage therapy in 139",
    "protease-inhibitor-experienced adults with HIV-1 infection from AACTG",
    "study 398 (Pfister 2003). Prior NNRTI exposure multiplies the hazard by",
    "8; in NNRTI-naive patients the hazard rises 2.65-fold per 100% increase",
    "in individual efavirenz CL/F (scaled to the population mean 10.8 L/h),",
    "while in NNRTI-experienced patients it does not depend on CL/F. Exposure",
    "enters through CLI, the individual posthoc CL/F from the companion",
    "population PK model Pfister_2003_efavirenz. The model returns the",
    "RELATIVE hazard only: a Cox regression leaves the baseline hazard",
    "unspecified."
  )
  reference <- paste(
    "Pfister M, Labbe L, Hammer SM, Mellors J, Bennett KK, Rosenkranz S,",
    "Sheiner LB; AIDS Clinical Trial Group Protocol 398 Investigators.",
    "Population pharmacokinetics and pharmacodynamics of efavirenz,",
    "nelfinavir, and indinavir: Adult AIDS Clinical Trial Group Study 398.",
    "Antimicrob Agents Chemother. 2003;47(1):130-137.",
    "doi:10.1128/aac.47.1.130-137.2003"
  )
  vignette <- "Pfister_2003_efavirenz_nelfinavir_indinavir"
  units <- list(
    time = "day (the source analysis time scale; the model itself has no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CLI covariate column)",
    concentration = "hr (relative hazard of virological failure, unitless; also lhr)"
  )

  covariateData <- list(
    PRIOR_NNRTI = list(
      description = "Prior NNRTI exposure (1 = NNRTI-experienced, 0 = NNRTI-naive)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NNRTI-naive)",
      notes = "Pfister 2003 Table 1 'NNRTI experienced': 61 yes (44%), 78 no (56%).",
      source_name = "NNRTI experienced"
    ),
    CLI = list(
      description = "Individual efavirenz apparent oral clearance CL/F",
      units = "L/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Pfister 2003 Results p. 133: 'Individual MAP Bayes estimates of EFV CL/F obtained from the baseline PK model' (the covariate-free version of Pfister_2003_efavirenz). Scaled to the population average CL/F of 10.8 L/h (Table 2; Figure 3 x-axis 'CL/F (% mean)'). To simulate, draw individual CL/F from Pfister_2003_efavirenz (CL/F = clint / fgut) or set CLI = 10.8 for the typical patient.",
      source_name = "CL/F (MAP Bayes estimate)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 139L,
    n_studies = 1L,
    n_observations = "139 time-to-virological-failure records (event count not reported)",
    age_range = "mean 40.2 years (SD 7.4)",
    weight_range = "mean 77.5 kg (SD 21.9)",
    sex_female_pct = 9,
    race_ethnicity = c(
      `White non-Hispanic` = 68,
      `Black non-Hispanic` = 16,
      Hispanic = 11,
      `Asian/Pacific Islander` = 3,
      `American Indian/Alaska Native` = 1,
      `Other/unknown` = 1
    ),
    disease_state = "HIV-1 infection with virological failure on prior protease-inhibitor therapy; 61 of 139 NNRTI-experienced",
    dose_range = "Efavirenz 600 mg orally once daily with amprenavir, abacavir, adefovir dipivoxil and nelfinavir, indinavir, saquinavir or placebo",
    regions = "United States (AACTG study 398)",
    notes = "Pfister 2003 Table 1, Results p. 133, Figure 3 and Appendix (virological-failure definition per the AACTG 398 protocol). Only two patients were censored before 300 days (Figure 3 legend)."
  )

  ini({
    # Pfister 2003 Results p. 133. No Cox coefficient table, standard
    # errors, baseline hazard or equation is printed; the hazard ratios are
    # quoted in prose and the covariate scale is the maintainers' reading
    # (see vignette Errata).
    cov_prior_nnrti_haz <- log(8); label("Log hazard ratio, NNRTI-experienced vs NNRTI-naive at the mean CL/F (unitless)") # Results p. 133: 'the hazard of virological failure was eightfold greater for subjects exposed to NNRTIs than for subjects unexposed'
    cov_cli_haz <- log(2.65); label("Log hazard ratio per 100% of the mean CL/F, NNRTI-naive patients (unitless)") # Results p. 133: 'In patients not previously exposed to NNRTIs ... 2.65-fold greater per 100% increase in CL/F (P < 0.0003)'
  })

  model({
    # Relative hazard against an NNRTI-naive patient at the population
    # average CL/F (10.8 L/h, Table 2). The CL/F slope applies only to
    # NNRTI-naive patients: 'Among the exposed subjects, the hazard of
    # virological failure was relatively uncorrelated with CL/F' (p. 133).
    isNnrtiNaive <- 1 - PRIOR_NNRTI
    cli_rel <- CLI / 10.8

    lhr <- cov_prior_nnrti_haz * PRIOR_NNRTI +
      cov_cli_haz * isNnrtiNaive * (cli_rel - 1)

    hr <- exp(lhr)
  })
}
