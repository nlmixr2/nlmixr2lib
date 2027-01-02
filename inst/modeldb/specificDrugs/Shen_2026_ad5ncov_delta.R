Shen_2026_ad5ncov_delta <- function() {
  description <- paste(
    "Power-law linear mixed-effects model of the waning of live-virus",
    "neutralizing-antibody titers against the SARS-CoV-2 Delta (B.1.617.2)",
    "variant after a booster dose in adults primed with two doses of",
    "CoronaVac: intramuscular Ad5-nCoV (reference arm) or a third dose of",
    "CoronaVac. The aerosolized Ad5-nCoV arm had no Delta titers, so the model",
    "does not cover it. log10(titer) is linear in log10(t + 1) with t in days",
    "after the booster; the arm shifts both the intercept and the slope, and",
    "age, log10 pre-existing Ad5 neutralizing-antibody titer and",
    "log10(prime-boost interval + 1) shift the intercept. Algebraic (no ODE).",
    "Typical-value (fixed-effects) model only: the random intercept and the",
    "residual variance were estimated but not reported.",
    sep = " "
  )
  reference <- paste(
    "Shen R, Jin L, Peng X, Zhou Y, Jin P, Li J. (2026). Modeling of antibody",
    "waning after heterologous boosting with Ad5-nCoV in individuals primed",
    "with two-dose CoronaVac previously. Hum Vaccin Immunother 22(1):2614833.",
    "doi:10.1080/21645515.2026.2614833.",
    sep = " "
  )
  vignette <- "Shen_2026_ad5ncov"
  units <- list(
    time = "day",
    dosing = "none",
    concentration = "reciprocal dilution (live-virus neutralizing-antibody titer)"
  )

  covariateData <- list(
    TRT_CORONAVAC = list(
      description = "Booster arm indicator: 1 = three doses of CoronaVac (homologous booster; the paper's Vaccine 3), 0 = two-dose CoronaVac prime + one intramuscular Ad5-nCoV booster (Vaccine 2)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "In this model the reference arm is intramuscular Ad5-nCoV (Supplementary Table 1, Delta block, 'Vaccine 2 (beta2) Ref'); aerosolized Ad5-nCoV subjects are outside the model. Table 2 dummy coding.",
      source_name = "vaccine = 3"
    ),
    AGE = list(
      description = "Age at enrolment",
      units = "years",
      type = "continuous",
      notes = "Enters linearly and uncentred (the intercept rbase is at age 0).",
      source_name = "age"
    ),
    AD5_NEUTRALIZING_TITER_BL = list(
      description = "Pre-existing (pre-booster) serum Ad5 neutralizing-antibody titer",
      units = "(reciprocal dilution)",
      type = "continuous",
      notes = "Enters as log10(AD5_NEUTRALIZING_TITER_BL), uncentred; must be strictly positive. Table 1 geometric mean titers 1051.65 (intramuscular), 697.01 (CoronaVac).",
      source_name = "ad5"
    ),
    DUR_PRIME_BOOST_MO = list(
      description = "Interval between the two-dose CoronaVac prime and the booster dose",
      units = "months",
      type = "continuous",
      notes = "Enters as log10(DUR_PRIME_BOOST_MO + 1) per the power-law equation of the Methods ('log10(interval + c)', c = 1), uncentred. Table 1 means 4.22 (intramuscular) and 4.48 (CoronaVac) months.",
      source_name = "interval"
    )
  )

  paper_specific_parameters <- c("pow_time", "toffset")

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 3L,
    age_range = "adults 18 years and older; mean 57.77 (intramuscular Ad5-nCoV), 52.64 (three-dose CoronaVac) years across the pooled cohort",
    weight_range = NA_character_,
    sex_female_pct = 42.7,
    race_ethnicity = "not reported (trials conducted in China)",
    disease_state = "Healthy adults primed with two doses of the inactivated SARS-CoV-2 vaccine CoronaVac, SARS-CoV-2 uninfected during follow-up",
    dose_range = "Booster 3-6 months after the prime: intramuscular Ad5-nCoV or a third dose of CoronaVac",
    regions = "Jiangsu Province, China",
    notes = paste(
      "Cohort of 485 adults pooled from three randomized trials",
      "(NCT04892459, NCT04952727, NCT05043259; Table 1 of Shen 2026); Delta",
      "live-virus titers exist only for the intramuscular Ad5-nCoV and",
      "three-dose CoronaVac arms, and the number of subjects in this fit is",
      "not reported. Sex-female percent is that of the whole pooled cohort."
    )
  )

  ini({
    # Supplementary Table 1, power-law model, Delta variant. log10 titer scale.
    toffset <- fixed(1)
    label("Offset constant c added to time after the booster and to the prime-boost interval before the log10 transform (day)") # Methods 'Model formulation': 'c, time offset constant (set to 1)'
    rbase <- 2.5296
    label("Intercept of log10 titer, intramuscular Ad5-nCoV arm, at t = 0 and all covariates 0 (unitless)") # Supp Table 1 Delta Power Law 'Intercept (beta0)' = 2.5296 (SE 0.2332)
    pow_time <- -0.5823
    label("Power-law decay exponent: slope of log10 titer on log10(t + 1), intramuscular Ad5-nCoV arm (unitless)") # Supp Table 1 Delta Power Law 'Time (beta1)' = -0.5823 (SE 0.0301)
    cov_trt_coronavac_rbase <- -1.1752
    label("Three-dose CoronaVac shift in the log10 titer intercept, paper beta3 (unitless)") # Supp Table 1 Delta Power Law 'Vaccine 3 (beta3)' = -1.1752 (SE 0.0856)
    cov_trt_coronavac_pow_time <- 0.3178
    label("Three-dose CoronaVac shift in the power-law decay exponent, paper beta5 (unitless)") # Supp Table 1 Delta Power Law 'Time x Vaccine 3 (beta5)' = 0.3178 (SE 0.0426)
    cov_age_rbase <- -0.0107
    label("Age effect on the log10 titer intercept, paper beta7 (1/year)") # Supp Table 1 Delta Power Law 'Age (beta7)' = -0.0107 (SE 0.0017)
    cov_ad5_neutralizing_titer_bl_rbase <- -0.0567
    label("Effect of log10 pre-existing Ad5 neutralizing-antibody titer on the log10 titer intercept, paper beta8 (unitless)") # Supp Table 1 Delta Power Law 'Pre-existing Ad5 antibody (beta8)' = -0.0567 (SE 0.0220)
    cov_dur_prime_boost_mo_rbase <- 0.7400
    label("Effect of log10(prime-boost interval + 1) on the log10 titer intercept, paper beta9 (unitless)") # Supp Table 1 Delta Power Law 'Interval (beta9)' = 0.7400 (SE 0.3341)

    # The random intercept b0i and residual error were estimated (Supp Table 1
    # footnote: random-intercept model) but no variance is reported; only the
    # conditional R^2 = 0.77 (Table 3). Placeholder, see the article.
    expSd <- fixed(0)
    label("Residual error SD on the natural-log titer scale; not reported, placeholder (unitless)") # Not reported; Table 3 gives only conditional R^2 = 0.77
  })

  model({
    # Methods 'Model formulation', power-law model (sex dropped by backward
    # elimination, Supp Table 1). t is days after the booster dose.
    log10_titer <- rbase +
      cov_trt_coronavac_rbase * TRT_CORONAVAC +
      cov_age_rbase * AGE +
      cov_ad5_neutralizing_titer_bl_rbase * log10(AD5_NEUTRALIZING_TITER_BL) +
      cov_dur_prime_boost_mo_rbase * log10(DUR_PRIME_BOOST_MO + toffset) +
      (pow_time + cov_trt_coronavac_pow_time * TRT_CORONAVAC) * log10(t + toffset)

    nab_activity <- 10^log10_titer
    nab_activity ~ lnorm(expSd)
  })
}
