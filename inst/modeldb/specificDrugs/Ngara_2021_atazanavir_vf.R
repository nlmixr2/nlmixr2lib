Ngara_2021_atazanavir_vf <- function() {
  description <- paste(
    "Logistic exposure-response (base) model for the probability of virologic",
    "failure (HIV-1 RNA >= 1000 copies/mL) in HIV-infected Zimbabwean",
    "adolescents failing ritonavir-boosted atazanavir second-line therapy,",
    "driven by the steady-state atazanavir concentration in hair (ng/mg)",
    "simulated from the companion hair population PK model",
    "(Ngara_2020_atazanavir). The logit is linear in the hair concentration and",
    "crosses zero at the published EC50 of 4.5 ng/mg; the slope (-0.69 per",
    "ng/mg) was digitised from Figure 1 and reproduces the printed EC80 (6.5)",
    "and EC90 (7.8) to within 0.12 ng/mg. Exposure-only model; covariate-adjusted",
    "siblings are Ngara_2021_atazanavir_vf_adherence and",
    "Ngara_2021_atazanavir_vf_bmi. No PK layer and no ODE: the hair",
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
        "Ngara 2021 used individual steady-state hair concentrations SIMULATED",
        "(NONMEM 7.3, ADVAN13) from the Ngara 2020 hair population PK model",
        "(Ngara_2020_atazanavir), keeping that model's significant covariates,",
        "not the measured hair levels. Simulated means (95% CI of the mean):",
        "1.2 (0.8-1.6) ng/mg at enrolment and 2.2 (1.5-2.8) ng/mg at the",
        "3-month follow-up (Results, 'Description of study data'). Figures",
        "draw the fitted curves over 0.1-10.5 ng/mg."
      ),
      source_name = "X1 (simulated atazanavir concentration in hair)"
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
      "HIV-infected adolescents with virologic failure (viral load >= 1000",
      "copies/mL) on ritonavir-boosted-atazanavir-based second-line",
      "antiretroviral therapy for at least 6 months, enrolled in a randomised",
      "trial of a modified directly administered therapy intervention versus",
      "standard of care (PACTR201502001028169, NCT02689895). All 50 were",
      "failing at enrolment; about 40% were suppressed (< 1000 copies/mL) at",
      "the 3-month follow-up."
    ),
    dose_range = "Atazanavir 300 mg once daily boosted with ritonavir 100 mg",
    regions = "Zimbabwe (Harare Central Hospital)",
    notes = paste(
      "Secondary analysis of data collected 2015-2016 (Ngara 2021 Methods,",
      "'Data source'; Results, 'Description of study data'). Viral load and",
      "hair were sampled at enrolment and at 3 months. BMI-for-age: 54%",
      "normal, 15% overweight, 30% underweight; caregivers 20% parents, 40%",
      "grandparents, 30% aunt or uncle, 10% siblings; mean self-reported",
      "adherence 84.2% (SD 18.1). Logistic regression in R (glm, predict);",
      "EC values were read off the plotted curves by graphical interpolation."
    )
  )

  ini({
    # Ngara 2021 Eq. 1: P(failure | X1) = expit(b0 + b1 * X1). The paper prints
    # neither coefficient; it reports the EC50 (P = 0.5), EC80 (P = 0.2) and
    # EC90 (P = 0.1), read graphically off Figure 1. The model is carried in the
    # centred form expit(logit_slope * (X1 - tc50)), which is Eq. 1 with
    # b1 = logit_slope and b0 = -logit_slope * tc50.
    tc50 <- 4.5
    label("Hair atazanavir concentration at a 50% probability of virologic failure, EC50 (ng/mg)") # Results 'Baseline EC50, EC80 and EC90 values' and Table 1: EC50 4.5 (95% CI 3.5-7.6) ng/mg
    # Slope digitised from the Figure 1 dashed curve (400 pixel columns,
    # logit-linear least squares with the printed EC50 held: -0.689 to -0.691).
    # Fitted freely the same pixels give slope -0.691 and EC50 4.54. Check
    # against the printed values: EC80 = 4.5 + 1.386/0.69 = 6.51 (printed 6.5),
    # EC90 = 4.5 + 2.197/0.69 = 7.68 (printed 7.8).
    logit_slope <- -0.69
    label("Logistic slope of virologic-failure log-odds on hair atazanavir concentration (1/(ng/mg))") # digitised from Figure 1; not printed in the source

    # The source likelihood is Bernoulli; this placeholder lets the model be used
    # with the nlmixr2 machinery and is not from the source.
    addSd_prob_hivrna_ge1000 <- fixed(0.001)
    label("Placeholder additive residual SD on the virologic-failure probability; not from the source (fraction)") # not from source
  })

  model({
    logit_hivrna_ge1000 <- logit_slope * (CONC_ATAZANAVIR_HAIR_NGMG - tc50)
    prob_hivrna_ge1000 <- expit(logit_hivrna_ge1000)
    prob_hivrna_ge1000 ~ add(addSd_prob_hivrna_ge1000)
  })
}
