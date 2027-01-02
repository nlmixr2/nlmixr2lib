Shen_2026_ad5ncov_ba45 <- function() {
  description <- paste(
    "Power-law linear mixed-effects model of the waning of pseudovirus",
    "neutralizing-antibody titers against the SARS-CoV-2 Omicron BA.4/5",
    "variant after a booster dose in adults primed with two doses of",
    "CoronaVac: aerosolized Ad5-nCoV (reference arm) or a third dose of",
    "CoronaVac (trial NCT05043259; no intramuscular Ad5-nCoV arm).",
    "log10(titer) is linear in log10(t + 1) with t in days after the booster;",
    "the arm shifts both the intercept and the slope, and age and log10",
    "pre-existing Ad5 neutralizing-antibody titer shift the intercept (the",
    "prime-boost interval was not retained). Algebraic (no ODE).",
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
    concentration = "reciprocal dilution (pseudovirus neutralizing-antibody titer)"
  )

  covariateData <- list(
    TRT_CORONAVAC = list(
      description = "Booster arm indicator: 1 = three doses of CoronaVac (homologous booster; the paper's Vaccine 3), 0 = two-dose CoronaVac prime + one aerosolized Ad5-nCoV booster (Vaccine 1)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Reference arm is aerosolized Ad5-nCoV (Supplementary Table 1, BA.4/5 block, 'Vaccine 1 Ref'); trial NCT05043259 had no intramuscular Ad5-nCoV arm, so those subjects are outside the model. Table 2 dummy coding.",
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
      notes = "Enters as log10(AD5_NEUTRALIZING_TITER_BL), uncentred; must be strictly positive. Table 1 geometric mean titers 1328.88 (aerosolized) and 697.01 (CoronaVac, pooled over trials).",
      source_name = "ad5"
    )
  )

  covariatesDataExcluded <- list(
    DUR_PRIME_BOOST_MO = list(
      description = "Interval between the two-dose CoronaVac prime and the booster dose",
      units = "months",
      type = "continuous",
      notes = "Tested in the BA.4/5 model and removed by stepwise backward elimination (Results 'Determinants of neutralizing antibody waning'; no Interval row in the BA.4/5 block of Supplementary Table 1).",
      source_name = "interval"
    )
  )

  paper_specific_parameters <- c("pow_time", "toffset")

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "adults 18 years and older; mean 39.34 years in the aerosolized Ad5-nCoV arm (Table 1)",
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported (trial conducted in China)",
    disease_state = "Healthy adults primed with two doses of the inactivated SARS-CoV-2 vaccine CoronaVac, SARS-CoV-2 uninfected during follow-up",
    dose_range = "Booster 3-6 months after the prime: aerosolized Ad5-nCoV (n = 77) or a third dose of CoronaVac",
    regions = "Jiangsu Province, China",
    notes = paste(
      "BA.4/5 pseudovirus titers were measured only in trial NCT05043259",
      "(aerosolized Ad5-nCoV versus three-dose CoronaVac), one of the three",
      "trials of the pooled 485-subject cohort of Table 1 of Shen 2026. The",
      "size of the CoronaVac arm of this trial and its demographics are not",
      "reported separately."
    )
  )

  ini({
    # Supplementary Table 1, power-law model, Omicron BA.4/5 pseudovirus.
    # log10 titer scale.
    toffset <- fixed(1)
    label("Offset constant c added to time after the booster before the log10 transform (day)") # Methods 'Model formulation': 'c, time offset constant (set to 1)'
    rbase <- 3.5671
    label("Intercept of log10 titer, aerosolized Ad5-nCoV arm, at t = 0 and all covariates 0 (unitless)") # Supp Table 1 Omicron BA.4/5 Power Law 'Intercept (beta0)' = 3.5671 (SE 0.1498)
    pow_time <- -0.5769
    label("Power-law decay exponent: slope of log10 titer on log10(t + 1), aerosolized Ad5-nCoV arm (unitless)") # Supp Table 1 Omicron BA.4/5 Power Law 'Time (beta1)' = -0.5769 (SE 0.0293); Table 3 decay rate -0.5770
    cov_trt_coronavac_rbase <- -1.3826
    label("Three-dose CoronaVac shift in the log10 titer intercept, paper beta3 (unitless)") # Supp Table 1 Omicron BA.4/5 Power Law 'Vaccine 3 (beta3)' = -1.3826 (SE 0.1319)
    cov_trt_coronavac_pow_time <- 0.3744
    label("Three-dose CoronaVac shift in the power-law decay exponent, paper beta5 (unitless)") # Supp Table 1 Omicron BA.4/5 Power Law 'Time x Vaccine 3 (beta5)' = 0.3744 (SE 0.0582)
    cov_age_rbase <- -0.0073
    label("Age effect on the log10 titer intercept, paper beta7 (1/year)") # Supp Table 1 Omicron BA.4/5 Power Law 'Age (beta7)' = -0.0073 (SE 0.0028)
    cov_ad5_neutralizing_titer_bl_rbase <- -0.0797
    label("Effect of log10 pre-existing Ad5 neutralizing-antibody titer on the log10 titer intercept, paper beta8 (unitless)") # Supp Table 1 Omicron BA.4/5 Power Law 'Pre-existing Ad5 antibody (beta8)' = -0.0797 (SE 0.0299)

    # The random intercept b0i and residual error were estimated (Supp Table 1
    # footnote: random-intercept model) but no variance is reported; only the
    # conditional R^2 = 0.84 (Table 3). Placeholder, see the article.
    expSd <- fixed(0)
    label("Residual error SD on the natural-log titer scale; not reported, placeholder (unitless)") # Not reported; Table 3 gives only conditional R^2 = 0.84
  })

  model({
    # Methods 'Model formulation', power-law model (sex and the prime-boost
    # interval dropped by backward elimination, Supp Table 1). t is days
    # after the booster dose.
    log10_titer <- rbase +
      cov_trt_coronavac_rbase * TRT_CORONAVAC +
      cov_age_rbase * AGE +
      cov_ad5_neutralizing_titer_bl_rbase * log10(AD5_NEUTRALIZING_TITER_BL) +
      (pow_time + cov_trt_coronavac_pow_time * TRT_CORONAVAC) * log10(t + toffset)

    nab_activity <- 10^log10_titer
    nab_activity ~ lnorm(expSd)
  })
}
