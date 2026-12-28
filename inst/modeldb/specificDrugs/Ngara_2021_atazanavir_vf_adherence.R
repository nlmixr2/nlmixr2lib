Ngara_2021_atazanavir_vf_adherence <- function() {
  description <- paste(
    "Self-reported-adherence-adjusted logistic exposure-response model for the",
    "probability of virologic failure (HIV-1 RNA >= 1000 copies/mL) in",
    "HIV-infected Zimbabwean adolescents failing ritonavir-boosted atazanavir",
    "second-line therapy, driven by the simulated steady-state atazanavir",
    "concentration in hair (ng/mg; Ngara_2020_atazanavir). The logit is linear",
    "in the hair concentration (slope -0.69 per ng/mg, digitised from the",
    "50%-adherence curve); the EC50 is 4.5 ng/mg at both 100% and 50%",
    "self-reported adherence (Table 1), so the adherence shift on EC50",
    "recovered from the printed values is zero and the model reproduces the",
    "exposure-only base model Ngara_2021_atazanavir_vf. The adherence term was",
    "not statistically significant (p = 0.304). No PK layer and no ODE: the",
    "hair concentration is supplied as data.",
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
    ADHERENCE_VAS = list(
      description = "Self-reported adherence on a 0-100% visual analogue scale",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear term X2 in Ngara 2021 Eq. 2. Centred here on 100%, the level",
        "whose EC50 Table 1 prints with the base model's value and CI; with a",
        "zero shift the centring is immaterial. Cohort mean 84.2% (SD 18.1)."
      ),
      source_name = "X2 (self-reported adherence, VAS)"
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
      "Mean self-reported adherence 84.2% (SD 18.1) (Ngara 2021 Results,",
      "'Description of study data'). See Ngara_2021_atazanavir_vf for the full",
      "cohort description."
    )
  )

  ini({
    # Ngara 2021 Eq. 2 with the adherence term only: logit P(failure) =
    # b0 + b1 * X1 + b2 * VAS. Coefficients are not printed. For a linear
    # covariate, EC50(VAS) = -(b0 + b2 * VAS) / b1 is linear in VAS with the
    # exposure slope unchanged, so the model is carried as
    # expit(logit_slope * (X1 - tc50 - e * (VAS - 100))).
    tc50 <- 4.5
    label("Hair atazanavir concentration at a 50% probability of virologic failure, 100% self-reported adherence, EC50 (ng/mg)") # Results 'Effect of self-reported adherence on EC50 value' and Table 1: 100% adherence EC50 4.5 (95% CI 3.5-7.6) ng/mg
    # Table 1 and the arrow in Figure 2 put the 50%-adherence EC50 at 4.5 ng/mg,
    # the same as at 100%, giving a zero shift. The Results text says 4.4
    # ng/mg, which would give (4.5 - 4.4) / 50 = 0.002 ng/mg per %.
    cov_adherence_vas_tc50 <- 0
    label("Linear shift in EC50 per percentage point of self-reported adherence above 100% (ng/mg/%)") # Table 1: EC50 4.5 at 100% and 4.5 at 50% adherence; (4.5 - 4.5) / 50 = 0
    # Slope digitised from the dotted 50%-adherence curve (Figure 2 by its
    # caption; 526 pixel columns, logit-linear least squares with the printed
    # EC50 4.5 held: -0.686 to -0.688). Fitted freely the same pixels give
    # slope -0.687 and EC50 4.51; the curve lies on top of the base curve.
    logit_slope <- -0.69
    label("Logistic slope of virologic-failure log-odds on hair atazanavir concentration (1/(ng/mg))") # digitised from Figure 2 (50% adherence curve); not printed in the source

    # The source likelihood is Bernoulli; this placeholder lets the model be used
    # with the nlmixr2 machinery and is not from the source.
    addSd_prob_hivrna_ge1000 <- fixed(0.001)
    label("Placeholder additive residual SD on the virologic-failure probability; not from the source (fraction)") # not from source
  })

  model({
    tc50_i <- tc50 + cov_adherence_vas_tc50 * (ADHERENCE_VAS - 100)
    logit_hivrna_ge1000 <- logit_slope * (CONC_ATAZANAVIR_HAIR_NGMG - tc50_i)
    prob_hivrna_ge1000 <- expit(logit_hivrna_ge1000)
    prob_hivrna_ge1000 ~ add(addSd_prob_hivrna_ge1000)
  })
}
