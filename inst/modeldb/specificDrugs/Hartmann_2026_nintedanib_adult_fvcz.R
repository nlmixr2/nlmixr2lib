Hartmann_2026_nintedanib_adult_fvcz <- function() {
  description <- paste0(
    "Adult exposure-response meta-model for FVC Z-score under nintedanib ",
    "in chronic fibrosing interstitial lung disease (Hartmann 2026; pooled ",
    "TOMORROW, INPULSIS-1, INPULSIS-2, SENSCIS and INBUILD). The FVC ",
    "Z-score starts at an individual baseline (age, SENSCIS, and Korean, ",
    "Indian and Japanese ethnicity) and changes at a constant annual rate: ",
    "a linear placebo disease-progression slope (SENSCIS and Japanese ",
    "effects) plus an additive Emax disease-modifying drug effect driven by ",
    "the individual steady-state nintedanib trough concentration. Additive ",
    "correlated IIV on baseline and slope, exponential IIV on the residual ",
    "magnitude, additive residual error. This is the adult model that ",
    "served as the prior of the pediatric ",
    "modellib('Hartmann_2026_nintedanib_fvcz'). The exposure enters as the ",
    "CTROUGH column, the individual prediction of ",
    "modellib('Hartmann_2026_nintedanib_adult')."
  )
  reference <- paste(
    "Hartmann S, Janssen J, Ribbing J, Stowasser S, Korell J.",
    "Exposure-Efficacy Meta-Model of Nintedanib in Adult Patients With",
    "Chronic Fibrosing Interstitial Lung Diseases.",
    "CPT Pharmacometrics Syst Pharmacol. 2026;15(1):e70132.",
    "doi:10.1002/psp4.70132. PMCID PMC12823292.",
    "Parameter values are the final estimates in Table 5; the covariate",
    "equations are the FVC Z-score model equations of Data S1.",
    sep = " "
  )
  vignette <- "Hartmann_2026_nintedanib_adult"
  paper_specific_etas <- "etaRUV"

  units <- list(
    time = "year",
    dosing = "(no dose events; nintedanib exposure enters through the CTROUGH covariate column, in nM)",
    concentration = "Z-score (FVC in standard deviations from the reference mean; the modelled state is a dimensionless score, not a drug concentration, so the dosing string is parenthesised to skip the dimensional check)"
  )

  compartmentData <- list(
    fvcz = list(
      analyte = "forced vital capacity Z-score",
      units = "Z-score",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual model-predicted steady-state nintedanib plasma trough concentration, the exposure driver of the Emax disease-modifying effect.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma concentration at STEADY STATE, an empirical-Bayes",
        "prediction from modellib('Hartmann_2026_nintedanib_adult'). The",
        "column is TIME-VARYING: the dose-normalised value is scaled by the",
        "single dose actually taken and is 0 before treatment, during",
        "interruptions, after discontinuation and for placebo patients",
        "(Data S1). Units nM. Enters through emax * CTROUGH / (ec50 + CTROUGH)."
      ),
      source_name = "CPREPRED"
    ),
    AGE = list(
      description = "Baseline age. Linear fractional effect on baseline FVC Z-score centred at 65.44 years.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Data S1: Baseline = -1.86 * (1 - 0.0217 * (AGE - 65.44)) * ...;",
        "Table 5 footnote: the typical baseline is for a 65.44-year-old.",
        "Older age makes the (negative) baseline less negative. The linear",
        "form changes sign above about 111 years, far outside the data."
      ),
      source_name = "AGEYBL"
    ),
    STUDY_SENSCIS = list(
      description = "SENSCIS trial indicator (1 = enrolled in SENSCIS). Study effects on baseline and on the placebo slope.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (TOMORROW, INPULSIS-1/2 or INBUILD).",
      notes = "Data S1: Baseline * (1 - 0.104) and Slope * (1 - 0.45) if SENSCIS. Study membership (STUDYN214 in the sibling control stream), not diagnosis.",
      source_name = "STUDYN214"
    ),
    RACE_KOREAN = list(
      description = "Korean ethnicity indicator (1 = Korean). Fractional effect on baseline.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Korean).",
      notes = "Data S1: Baseline * (1 + 0.344) if Korean, i.e. a more negative baseline; Table 5 prints the coefficient as -0.344 'fraction increase'.",
      source_name = "RACEREG (Korean level)"
    ),
    RACE_INDIAN = list(
      description = "Indian ethnicity indicator (1 = Indian). Fractional effect on baseline.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Indian).",
      notes = "Data S1: Baseline * (1 + 0.319) if Indian; Table 5 coefficient -0.319 'fraction increase'.",
      source_name = "RACEREG (Indian level)"
    ),
    RACE_JAPANESE = list(
      description = "Japanese ethnicity indicator (1 = Japanese). Fractional effects on baseline and on the placebo slope.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Japanese).",
      notes = "Data S1: Baseline * (1 - 0.146) and Slope * (1 + 0.463) if Japanese.",
      source_name = "RACEREG (Japanese level)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2642L,
    n_studies = 5L,
    n_observations = "20,136 FVC Z-score measurements",
    age_range = "adults; cohort mean 64.0 years (SD 10.9)",
    weight_range = "cohort mean 76.2 kg (SD 16.7)",
    sex_female_pct = 40,
    race_ethnicity = c(
      Caucasian = 66,
      Japanese = 12,
      Chinese = 6.4,
      Korean = 4.7,
      Black = 1.8,
      Indian = 1.8,
      OtherAsian = 1.7,
      AmericanIndianAlaskaNative = 0.26,
      Taiwanese = 0.26,
      Missing = 5.1
    ),
    disease_state = "Chronic fibrosing ILD: idiopathic pulmonary fibrosis 53% (TOMORROW, INPULSIS-1/2), systemic-sclerosis-associated ILD (SENSCIS) and other progressive pulmonary fibrosis (INBUILD).",
    dose_range = "Placebo, or oral nintedanib 50, 100 or 150 mg twice daily (TOMORROW) or 150 mg twice daily (INPULSIS-1/2, SENSCIS, INBUILD), over 52 weeks.",
    regions = "Multinational",
    study_breakdown = c(TOMORROW = 342, INPULSIS_1 = 513, INPULSIS_2 = 548, SENSCIS = 576, INBUILD = 663),
    baseline_endpoint = "FVC Z-score -1.86 (SD 1.25) overall; -2.03 (SD 1.34) in SENSCIS (Table 2).",
    notes = "Baseline characteristics are Table 2."
  )

  # Implementation notes (see the vignette 'Assumptions and deviations'):
  # * Time is in YEARS (Table 5 units).
  # * Table 5 prints baseline covariate coefficients as a 'fraction
  #   increase' from a negative baseline toward a less negative one; Data S1
  #   applies each as a multiplier (1 - coefficient) on the negative
  #   typical baseline, which is how they are encoded here. Slope
  #   coefficients multiply as (1 + coefficient), a positive value meaning
  #   a steeper decline (Table 5 note).
  # * The baseline is not log-transformed (it is negative) and its IIV is
  #   additive (Table 5 'SD', Data S1 '+ eta'); IIV on slope is additive.
  #   Table 5 gives the baseline-slope correlation 0.122, so the
  #   covariance is 0.122 * 1.16 * 0.380 = 0.0537776.
  paper_specific_compartments <- c("fvcz")

  ini({
    rbase <- -1.86; label("Typical baseline FVC Z-score, 65.44-year-old non-SENSCIS, not Korean, Indian or Japanese; Z-score (unitless)") # Table 5 'Baseline' = -1.86 Z-score (RSE 1.52%), footnote a
    slope_placebo <- -0.309; label("Typical annual rate of change in FVC Z-score under placebo, non-SENSCIS; Z-score per year (1/year)") # Table 5 'Slope' = -0.309 Z-score/year (RSE 4.59%)
    cov_study_senscis_slope_placebo <- -0.450; label("Fractional change in the placebo slope for SENSCIS (unitless)") # Table 5 'SENSCIS on slope' = -0.450 (RSE 13.0%)

    emax <- 0.324; label("Maximum improvement in the annual rate of change in FVC Z-score; Z-score per year (1/year)") # Table 5 'Z-score at maximum drug effect (Emax)' = 0.324 Z-score/year (RSE 16.7%)
    ec50 <- 10.4; label("Steady-state trough concentration producing half of Emax (nM)") # Table 5 'EC50' = 10.4 nM (RSE 45.1%)

    cov_age_rbase <- 0.0217; label("Fractional increase of baseline toward zero per year of (AGE - 65.44) (1/year)") # Table 5 'Age on Baseline' = 0.0217 Fract. Increase/year (RSE 6.35%); Data S1 (1 - 0.0217*(AGE - 65.44))
    cov_korean_rbase <- -0.344; label("Fractional increase of baseline toward zero for Korean ethnicity (unitless)") # Table 5 'Korean on Baseline' = -0.344 Fraction increase (RSE 16.9%); Data S1 (1 + 0.344)
    cov_indian_rbase <- -0.319; label("Fractional increase of baseline toward zero for Indian ethnicity (unitless)") # Table 5 'Indian on Baseline' = -0.319 Fraction increase (RSE 24.0%); Data S1 (1 + 0.319)
    cov_japanese_rbase <- 0.146; label("Fractional increase of baseline toward zero for Japanese ethnicity (unitless)") # Table 5 'Japanese on Baseline' = 0.146 Fraction increase (RSE 27.0%); Data S1 (1 - 0.146)
    cov_study_senscis_rbase <- 0.104; label("Fractional increase of baseline toward zero for SENSCIS (unitless)") # Table 5 'SENSCIS on Baseline' = 0.104 Fraction increase (RSE 26.2%); Data S1 (1 - 0.104)
    cov_japanese_slope_placebo <- 0.463; label("Fractional change in the placebo slope for Japanese ethnicity (unitless)") # Table 5 'Japanese on slope' = 0.463 (RSE 23.4%); Data S1 (1 + 0.463)

    etaRUV ~ 0.173056 # Table 5 'IIV RUV' CV = 0.416 (RSE 2.22%, shrinkage 5.65%); 0.416^2
    etarbase + etaslope_placebo ~ c(1.3456, 0.0537776, 0.1444) # Table 5 'IIV Baseline' SD = 1.16 (shrinkage 0.168%), 'IIV Slope' SD = 0.380 (shrinkage 8.98%), 'COR' = 0.122; 1.16^2, 0.122*1.16*0.380, 0.380^2

    addSd_fvcz <- 0.176; label("Additive residual SD on FVC Z-score (unitless)") # Table 5 'Add. RUV' = 0.176 Z-score (RSE 1.04%)
  })
  model({
    # Data S1 FVC Z-score baseline equation.
    base_fvcz <- rbase *
      (1 - cov_age_rbase * (AGE - 65.44)) *
      (1 - cov_study_senscis_rbase * STUDY_SENSCIS) *
      (1 - cov_korean_rbase * RACE_KOREAN) *
      (1 - cov_indian_rbase * RACE_INDIAN) *
      (1 - cov_japanese_rbase * RACE_JAPANESE) + etarbase

    slope_i <- slope_placebo *
      (1 + cov_study_senscis_slope_placebo * STUDY_SENSCIS) *
      (1 + cov_japanese_slope_placebo * RACE_JAPANESE) + etaslope_placebo

    dreff <- emax * CTROUGH / (ec50 + CTROUGH)

    fvcz(0) <- base_fvcz
    d/dt(fvcz) <- slope_i + dreff

    addSd_fvcz_i <- addSd_fvcz * exp(etaRUV)
    fvcz ~ add(addSd_fvcz_i)
  })
}
