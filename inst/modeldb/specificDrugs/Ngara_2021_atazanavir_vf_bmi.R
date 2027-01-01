Ngara_2021_atazanavir_vf_bmi <- function() {
  description <- paste(
    "BMI-for-age-adjusted logistic exposure-response model for the probability",
    "of virologic failure (HIV-1 RNA >= 1000 copies/mL) in HIV-infected",
    "Zimbabwean adolescents failing ritonavir-boosted atazanavir second-line",
    "therapy, driven by the simulated steady-state atazanavir concentration in",
    "hair (ng/mg; Ngara_2020_atazanavir). The logit is linear in the hair",
    "concentration with one slope (-0.76 per ng/mg, digitised from the",
    "normal-BMI-for-age curve) and a BMI-for-age-specific EC50: 3.8 ng/mg for",
    "normal, 5.5 for underweight and 3.5 for overweight participants (Table 1).",
    "The BMI-for-age term was not statistically significant (p = 0.927). One of",
    "the covariate-adjusted logistic regressions of Ngara 2021; the exposure-only",
    "base model is Ngara_2021_atazanavir_vf. No PK layer and no ODE: the hair",
    "concentration is supplied as data.",
    sep = " "
  )
  reference <- paste(
    "Ngara B, Zvada S, Chawana TD, Nhachi CFB, Rusakaniko S (2021).",
    "Pharmacokinetic-pharmacodynamic modelling of atazanavir in hair among",
    "adolescents on antiretroviral treatment in Zimbabwe.",
    "BMC Pharmacol Toxicol 22:29. doi:10.1186/s40360-021-00497-8",
    sep = " "
  )
  vignette <- "Ngara_2021_atazanavir_hair_vf"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CONC_ATAZANAVIR_HAIR_NGMG covariate column)",
    concentration = "prob_hivrna_ge1000 (probability of HIV-1 RNA >= 1000 copies/mL, 0-1)"
  )

  covariateData <- list(
    CONC_ATAZANAVIR_HAIR_NGMG = list(
      description = "Steady-state atazanavir concentration in hair (proximal ~1 cm segment)",
      units = "ng/mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Simulated from the Ngara 2020 hair population PK model",
        "(Ngara_2020_atazanavir), not measured; means 1.2 ng/mg at enrolment and",
        "2.2 ng/mg at the 3-month follow-up (Ngara 2021 Results). See",
        "Ngara_2021_atazanavir_vf."
      ),
      source_name = "X1 (simulated atazanavir concentration in hair)"
    ),
    BMI_FOR_AGE_THIN = list(
      description = "BMI-for-age underweight category (1 = underweight, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal BMI-for-age, when BMI_FOR_AGE_OVERWEIGHT is also 0)",
      notes = paste(
        "Ngara 2021 Methods define underweight as BMI-for-age < 5th percentile",
        "(a percentile cut-off, not the WHO -2 SD z-score the register",
        "describes); 30% of participants. Table 1 EC50 for underweight",
        "participants 5.5 (95% CI 3.5 to not reached) ng/mg."
      ),
      source_name = "X3 (BMI-for-age, underweight level)"
    ),
    BMI_FOR_AGE_OVERWEIGHT = list(
      description = "BMI-for-age overweight category (1 = overweight, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal BMI-for-age, when BMI_FOR_AGE_THIN is also 0)",
      notes = paste(
        "Ngara 2021 Methods define overweight as BMI-for-age >= 95th percentile",
        "(the Methods sentence mislabels this level 'underweight' a second time);",
        "15% of participants. Table 1 EC50 for overweight participants 3.5",
        "(95% CI 1.8-7.5) ng/mg."
      ),
      source_name = "X3 (BMI-for-age, overweight level)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "adolescents (10-18 years in the primary trial)",
    age_mean = "15.8 years (SD 1.8)",
    weight_range = "not reported",
    sex_female_pct = 54,
    race_ethnicity = "Zimbabwean (Black African); not tabulated",
    disease_state = paste(
      "HIV-infected adolescents with virologic failure on ritonavir-boosted",
      "atazanavir-based second-line antiretroviral therapy, in a randomised",
      "adherence-intervention trial; all failing at enrolment, about 40%",
      "suppressed at 3 months."
    ),
    dose_range = "Atazanavir 300 mg once daily boosted with ritonavir 100 mg",
    regions = "Zimbabwe (Harare Central Hospital)",
    notes = paste(
      "BMI-for-age: 54% normal, 15% overweight, 30% underweight (Ngara 2021",
      "Results, 'Description of study data'). See Ngara_2021_atazanavir_vf for",
      "the full cohort description."
    )
  )

  ini({
    # Ngara 2021 Eq. 2 with the BMI-for-age term only: logit P(failure) =
    # b0 + b1 * X1 + b3 * BMI-for-age. Coefficients are not printed. Because a
    # categorical shift on the intercept leaves the exposure slope unchanged,
    # each BMI-for-age level has its own EC50 = -(b0 + b3_level) / b1 and they
    # share one slope; the model is carried in the centred form
    # expit(logit_slope * (X1 - tc50_level)). The three printed EC50s are not
    # equally spaced in any ordering, so BMI-for-age entered as a factor, not
    # as a linear 1-2-3 score as the single 'b3 * X3' of Eq. 2 suggests.
    tc50 <- 3.8
    label("Hair atazanavir concentration at a 50% probability of virologic failure, normal BMI-for-age, EC50 (ng/mg)") # Results 'Effect of BMI-for-age on EC50 value' and Table 1: normal BMI-for-age EC50 3.8 (95% CI 2.7-6.8) ng/mg
    cov_bmi_for_age_thin_tc50 <- 1.7
    label("Additive shift in EC50 for underweight vs normal BMI-for-age (ng/mg)") # Table 1: underweight EC50 5.5 ng/mg; 5.5 - 3.8 = 1.7
    cov_bmi_for_age_overweight_tc50 <- -0.3
    label("Additive shift in EC50 for overweight vs normal BMI-for-age (ng/mg)") # Table 1: overweight EC50 3.5 ng/mg; 3.5 - 3.8 = -0.3
    # Slope digitised from the dotted normal-BMI-for-age curve of the BMI
    # panel (Figure 3 by its caption; 214 pixel columns away from the
    # overlapping base curve, logit-linear least squares with the printed
    # EC50 3.8 held: -0.759 to -0.763). Fitted freely the same pixels give
    # slope -0.764 and EC50 3.86.
    logit_slope <- -0.76
    label("Logistic slope of virologic-failure log-odds on hair atazanavir concentration (1/(ng/mg))") # digitised from Figure 3 (normal BMI-for-age curve); not printed in the source

    # The source likelihood is Bernoulli; this placeholder lets the model be used
    # with the nlmixr2 machinery and is not from the source.
    addSd_prob_hivrna_ge1000 <- fixed(0.001)
    label("Placeholder additive residual SD on the virologic-failure probability; not from the source (fraction)") # not from source
  })

  model({
    tc50_i <- tc50 +
      cov_bmi_for_age_thin_tc50 * BMI_FOR_AGE_THIN +
      cov_bmi_for_age_overweight_tc50 * BMI_FOR_AGE_OVERWEIGHT
    logit_hivrna_ge1000 <- logit_slope * (CONC_ATAZANAVIR_HAIR_NGMG - tc50_i)
    prob_hivrna_ge1000 <- expit(logit_hivrna_ge1000)
    prob_hivrna_ge1000 ~ add(addSd_prob_hivrna_ge1000)
  })
}
