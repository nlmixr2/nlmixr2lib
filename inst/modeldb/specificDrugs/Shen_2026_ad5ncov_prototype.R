Shen_2026_ad5ncov_prototype <- function() {
  description <- paste(
    "Power-law linear mixed-effects model of the waning of live-virus",
    "neutralizing-antibody titers against the prototype (wild-type) SARS-CoV-2",
    "strain after a booster dose in adults primed with two doses of CoronaVac:",
    "aerosolized Ad5-nCoV (reference arm), intramuscular Ad5-nCoV, or a third",
    "dose of CoronaVac. log10(titer) is linear in log10(t + 1) with t in days",
    "after the booster; the arm shifts both the intercept and the slope, and",
    "age, log10 pre-existing Ad5 neutralizing-antibody titer and",
    "log10(prime-boost interval + 1) shift the intercept. Algebraic (no ODE).",
    "Typical-value (fixed-effects) model only: the random intercept and random",
    "slope and the residual variance were estimated but not reported.",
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
    TRT_AD5NCOV_IM = list(
      description = "Booster arm indicator: 1 = two-dose CoronaVac prime + one intramuscular Ad5-nCoV booster (the paper's Vaccine 2), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Reference arm (both indicators 0) is two-dose CoronaVac + one aerosolized Ad5-nCoV booster (Vaccine 1). Table 2 dummy coding; Supplementary Table 1 'Vaccine 1 Ref'.",
      source_name = "vaccine = 2"
    ),
    TRT_CORONAVAC = list(
      description = "Booster arm indicator: 1 = three doses of CoronaVac (homologous booster; the paper's Vaccine 3), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Mutually exclusive with TRT_AD5NCOV_IM. Table 2 dummy coding.",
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
      notes = "Enters as log10(AD5_NEUTRALIZING_TITER_BL), uncentred; must be strictly positive. Table 1 geometric mean titers 1328.88 (aerosolized), 1051.65 (intramuscular), 697.01 (CoronaVac).",
      source_name = "ad5"
    ),
    DUR_PRIME_BOOST_MO = list(
      description = "Interval between the two-dose CoronaVac prime and the booster dose",
      units = "months",
      type = "continuous",
      notes = "Enters as log10(DUR_PRIME_BOOST_MO + 1) per the power-law equation of the Methods ('log10(interval + c)', c = 1), uncentred. Table 1 means 5.27, 4.22 and 4.48 months.",
      source_name = "interval"
    )
  )

  paper_specific_parameters <- c("pow_time", "toffset")

  population <- list(
    species = "human",
    n_subjects = 485L,
    n_studies = 3L,
    age_range = "adults 18 years and older; mean 39.34 (aerosolized Ad5-nCoV), 57.77 (intramuscular Ad5-nCoV), 52.64 (three-dose CoronaVac) years",
    weight_range = NA_character_,
    sex_female_pct = 42.7,
    race_ethnicity = "not reported (trials conducted in China)",
    disease_state = "Healthy adults primed with two doses of the inactivated SARS-CoV-2 vaccine CoronaVac, SARS-CoV-2 uninfected during follow-up",
    dose_range = "Booster 3-6 months after the prime: aerosolized Ad5-nCoV (n = 77), intramuscular Ad5-nCoV (n = 182) or a third dose of CoronaVac (n = 226)",
    regions = "Jiangsu Province, China",
    notes = paste(
      "Pooled from three randomized trials (NCT04892459, NCT04952727,",
      "NCT05043259); Table 1 of Shen 2026. Sex-female percent is",
      "(41 + 69 + 97) / 485. Prototype live-virus titers measured by micro",
      "cytopathic-effect assay in all three arms."
    )
  )

  ini({
    # Supplementary Table 1, power-law model, prototype strain. log10 titer scale.
    toffset <- fixed(1)
    label("Offset constant c added to time after the booster and to the prime-boost interval before the log10 transform (day)") # Methods 'Model formulation': 'c, time offset constant (set to 1)'
    rbase <- 3.6729
    label("Intercept of log10 titer, aerosolized Ad5-nCoV arm, at t = 0 and all covariates 0 (unitless)") # Supp Table 1 prototype Power Law 'Intercept (beta0)' = 3.6729 (SE 0.2042)
    pow_time <- -0.8977
    label("Power-law decay exponent: slope of log10 titer on log10(t + 1), aerosolized Ad5-nCoV arm (unitless)") # Supp Table 1 prototype Power Law 'Time (beta1)' = -0.8977 (SE 0.0410); Table 3 decay rate -0.8977
    cov_trt_ad5ncov_im_rbase <- -1.0405
    label("Intramuscular Ad5-nCoV shift in the log10 titer intercept, paper beta2 (unitless)") # Supp Table 1 prototype Power Law 'Vaccine 2 (beta2)' = -1.0405 (SE 0.1034)
    cov_trt_coronavac_rbase <- -1.8146
    label("Three-dose CoronaVac shift in the log10 titer intercept, paper beta3 (unitless)") # Supp Table 1 prototype Power Law 'Vaccine 3 (beta3)' = -1.8146 (SE 0.1004)
    cov_trt_ad5ncov_im_pow_time <- 0.1459
    label("Intramuscular Ad5-nCoV shift in the power-law decay exponent, paper beta4 (unitless)") # Back-calculated: Table 3 IM decay rate -0.7518 minus beta1 -0.8977 = 0.1459; Supp Table 1 prints -1.0405, a copy of beta2
    cov_trt_coronavac_pow_time <- 0.1611
    label("Three-dose CoronaVac shift in the power-law decay exponent, paper beta5 (unitless)") # Back-calculated: Table 3 CoronaVac decay rate -0.7366 minus beta1 -0.8977 = 0.1611; Supp Table 1 prints -1.8146, a copy of beta3
    cov_age_rbase <- -0.0039
    label("Age effect on the log10 titer intercept, paper beta7 (1/year)") # Supp Table 1 prototype Power Law 'Age (beta7)' = -0.0039 (SE 0.0013)
    cov_ad5_neutralizing_titer_bl_rbase <- -0.0683
    label("Effect of log10 pre-existing Ad5 neutralizing-antibody titer on the log10 titer intercept, paper beta8 (unitless)") # Supp Table 1 prototype Power Law 'Pre-existing Ad5 antibody (beta8)' = -0.0683 (SE 0.0179)
    cov_dur_prime_boost_mo_rbase <- 1.4609
    label("Effect of log10(prime-boost interval + 1) on the log10 titer intercept, paper beta9 (unitless)") # Supp Table 1 prototype Power Law 'Interval (beta9)' = 1.4609 (SE 0.2287)

    # The random intercept b0i, random slope b1i and residual error were
    # estimated (Methods 'Model variables') but no variance is reported; only
    # the conditional R^2 = 0.93 (Table 3). Placeholder, see the article.
    expSd <- fixed(0)
    label("Residual error SD on the natural-log titer scale; not reported, placeholder (unitless)") # Not reported; Table 3 gives only conditional R^2 = 0.93
  })

  model({
    # Methods 'Model formulation', power-law model (sex dropped by backward
    # elimination, Supp Table 1). t is days after the booster dose.
    log10_titer <- rbase +
      cov_trt_ad5ncov_im_rbase * TRT_AD5NCOV_IM +
      cov_trt_coronavac_rbase * TRT_CORONAVAC +
      cov_age_rbase * AGE +
      cov_ad5_neutralizing_titer_bl_rbase * log10(AD5_NEUTRALIZING_TITER_BL) +
      cov_dur_prime_boost_mo_rbase * log10(DUR_PRIME_BOOST_MO + toffset) +
      (pow_time +
        cov_trt_ad5ncov_im_pow_time * TRT_AD5NCOV_IM +
        cov_trt_coronavac_pow_time * TRT_CORONAVAC) *
        log10(t + toffset)

    nab_activity <- 10^log10_titer
    nab_activity ~ lnorm(expSd)
  })
}
