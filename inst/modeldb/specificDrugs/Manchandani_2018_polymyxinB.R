Manchandani_2018_polymyxinB <- function() {
  description <- paste(
    "One-compartment intravenous population PK model for total polymyxin B",
    "(sum of polymyxin B1, B2, B3, and isoleucine B1 components) in adult",
    "patients with suspected or documented Gram-negative bacterial infections",
    "across four clinical sites in Thailand, Singapore, and the United States",
    "(Manchandani 2018). Fitted in ADAPT 5 (MLEM) with correlated log-normal",
    "inter-individual variability on clearance and volume of distribution",
    "(converted from the published natural-scale covariance matrix). No",
    "demographic or renal-function covariates were retained in the final",
    "model; residual-error magnitude was not reported by the source and is",
    "encoded as zero."
  )
  reference <- paste(
    "Manchandani P, Thamlikitkul V, Dubrovskaya Y, Babic JT, Lye DC,",
    "Lee LS, Tam VH. Population Pharmacokinetics of Polymyxin B.",
    "Clin Pharmacol Ther. 2018;104(3):534-538.",
    "doi:10.1002/cpt.981.",
    sep = " "
  )
  vignette <- "Manchandani_2018_polymyxinB"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # Verified against Manchandani 2018 Methods (p. 537): plasma concentrations
  # of polymyxin B1, B2, B3, and isoleucine B1 assayed by LC-MS/MS and summed
  # to total polymyxin B; intermittent IV infusion into the central compartment.
  compartmentData <- list(
    central = list(analyte = "polymyxinB", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  # Screened as candidate covariates by post-hoc linear regression / t-test /
  # Fisher's exact test (Methods p. 537; Results p. 535) and NOT retained in
  # the final model, so documented here for provenance only.
  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Baseline creatinine clearance (Cockcroft-Gault equation or urine collection by site)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 mean 66.8 +/- 42.4 mL/min (range 15-175; text p. 534 rounds to 67 +/- 42 mL/min). Statistically significant in linear regression against individual CL (r^2 < 0.3, Figure S2), but deemed clinically insignificant because a >120 mL/min decline would be required for a 2-fold AUC change; not retained in the final model (Results p. 535; Discussion p. 537).",
      source_name = "Creatinine clearance"
    ),
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 mean 57.7 +/- 15.6 kg (range 36-112). Poorly predicted volume of distribution (Figure S2); not retained in the final model (Results p. 535; Discussion p. 537).",
      source_name = "Actual body weight (ABW)"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 mean 58.7 +/- 15.1 years (range 25-89; eligibility >= 18 years). Not a statistically significant covariate of CL or Vd; not retained (Results p. 535).",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Table 1: 23/35 male (65.7%), 12/35 female (34.3%). Not found to have a major effect on CL or Vd (data not shown); not retained (Results p. 535).",
      source_name = "Gender"
    ),
    RACE_WHITE = list(
      description = "Caucasian / White race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "non-White",
      notes = "Results p. 534: 4/35 patients (11.4%) were Caucasian across four sites in Thailand, Singapore, and the United States. Evaluated as a candidate covariate (Methods p. 537) and not retained in the final model.",
      source_name = "Ethnicity"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    n_sites = 4L,
    n_observations = 139L,
    age_range = "25-89 years (mean 58.7 +/- 15.1 years; eligibility >= 18 years; Table 1)",
    weight_range = "36-112 kg (actual body weight mean 57.7 +/- 15.6 kg; Table 1)",
    sex_female_pct = 34.3,
    race_ethnicity = "4 Caucasians (11.4%) and 31 non-Caucasians (88.6%) across clinical sites in Thailand, Singapore, and the United States (Results p. 534)",
    disease_state = "Adult hospitalized patients with suspected or documented Gram-negative bacterial infections (A. baumannii n = 14, P. aeruginosa n = 6, Klebsiella spp. n = 3, E. coli n = 2, Enterobacter spp. n = 1, others n = 9; infection sites: sputum n = 10, blood n = 7, urine n = 4, abdomen n = 2, others n = 12; Table 1). Patients on any form of renal replacement therapy or with >50% serum creatinine fluctuation from day 1 were excluded (Methods p. 537).",
    dose_range = "Total daily IV dose 65-240 mg (mean 119.0 +/- 36.3 mg; 1.3-2.8 mg/kg, mean 2.1 +/- 0.4 mg/kg; Table 1), given as intermittent IV infusion over 60-180 min every 12 h to 24 h for at least 48 h (Methods p. 537)",
    renal_function = "Baseline creatinine clearance (Cockcroft-Gault or urine collection) 15-175 mL/min (mean 66.8 +/- 42.4 mL/min in Table 1; rounded as 67 +/- 42 mL/min in Results text, pp. 534-535)",
    regions = "Thailand (Siriraj Hospital, Bangkok), Singapore (Tan Tock Seng Hospital), and United States (NYU Langone Medical Center, New York, NY; Baylor St. Luke's Medical Center, Houston, TX)",
    notes = "Prospective multicenter observational study. Four serial steady-state plasma samples per patient collected over the 4th or greater dosing interval (139 total observations; LC-MS/MS sum of polymyxin B1, B2, B3, and isoleucine B1). Fitted in ADAPT 5 (MLEM) with log-normal parameter distributions. Nephrotoxicity (RIFLE criteria) tracked in 26 patients (duration 12.0 +/- 4.9 days; prevalence 26.9%, 7/26; AUC 52.3 +/- 14.8 vs 45.1 +/- 17.3 mg*h/L, P = 0.31). Baseline demographics from Table 1 (p. 535); parameter estimates from Tables 2-3 (pp. 535-536)."
  )

  ini({
    # Structural PK parameters -- Manchandani 2018 Table 2 (p. 535), ADAPT 5
    # MLEM best-fit population mean estimates (which reproduce Figure 2 and
    # Tables 4-5 typical-value simulations directly).
    lcl <- log(2.5);  label("Total body clearance (L/h)")       # Table 2 (p. 535): Mean CL = 2.5 L/h (Median 2.6, SD 1.1, CV 43.8%, RSE 9.0%)
    lvc <- log(34.3); label("Volume of distribution (L)")       # Table 2 (p. 535): Mean Vd = 34.3 L (Median 35.2, SD 16.4, CV 47.8%, RSE 11.3%)

    # Inter-individual variability -- Manchandani 2018 Tables 2-3 (pp. 535-536).
    # Methods (p. 537) specifies log-normal parameter distributions in ADAPT 5.
    # Table 3 reports the natural-scale covariance matrix: Var(CL) = 1.2 (L/h)^2,
    # Cov(CL, Vd) = 12.8 (L/h)*L, Var(Vd) = 269.8 L^2 (linear r = 0.7114).
    # Converted to log-scale omega via omega_ij = log(1 + Cov_ij / (mean_i * mean_j)):
    #   omega_cl^2  = log(1 + 1.2 / 2.5^2)          = 0.175633 (CV = 43.82%)
    #   omega_cl_vc = log(1 + 12.8 / (2.5 * 34.3))  = 0.139128 (log-scale r = 0.7306)
    #   omega_vc^2  = log(1 + 269.8 / 34.3^2)       = 0.206466 (CV = 47.89%)
    etalcl + etalvc ~ c(0.175633, 0.139128, 0.206466) # Tables 2-3 (pp. 535-536): bivariate log-normal covariance from Var(CL) = 1.2, Cov(CL, Vd) = 12.8, Var(Vd) = 269.8

    # Residual variability -- Manchandani 2018 does not report the residual
    # error model form or parameter estimate (Figure 1 plots relative error
    # '(Pred - Obs) / Pred (%)' vs predicted concentration without stating sigma).
    # Carried as zero per package policy rather than invented.
    propSd <- fixed(0); label("Proportional residual SD; not reported in source (fraction)") # Not reported in Manchandani 2018; encoded as zero
  })

  model({
    # Individual parameters (log-normal IIV; Methods p. 537)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    # Micro-constant
    kel <- cl / vc

    # One-compartment IV infusion model with first-order elimination
    # (Results p. 535; Methods p. 537)
    d/dt(central) <- -kel * central

    # Dose in mg, volume in L -> Cc in mg/L == ug/mL (Figure 2, Tables 4-5)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
