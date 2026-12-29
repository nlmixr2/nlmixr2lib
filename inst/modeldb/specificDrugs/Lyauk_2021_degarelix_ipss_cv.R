Lyauk_2021_degarelix_ipss_cv <- function() {
  description <- paste(
    "Continuous-variable longitudinal model of the total International",
    "Prostate Symptom Score (IPSS, 0-35) in men with moderate-to-severe lower",
    "urinary tract symptoms secondary to benign prostatic hyperplasia after a",
    "single subcutaneous dose of degarelix or placebo (Lyauk 2021, model",
    "IPSS-A). IPSS = baseline + an exponential placebo effect (maximum pmax,",
    "half-life Tprog) + a subject-level linear drift (typical value zero) + a",
    "dose-independent offset degarelix effect from day 0, with a combined",
    "proportional and additive residual error. The integer, bounded nature of",
    "the score is not modelled."
  )
  reference <- paste(
    "Lyauk YK, Jonker DM, Hooker AC, Lund TM, Karlsson MO. Bounded integer",
    "modeling of symptom scales specific to lower urinary tract symptoms",
    "secondary to benign prostatic hyperplasia. AAPS J. 2021;23(2):33.",
    "doi:10.1208/s12248-021-00568-y.",
    "Structure: Lyauk 2021 Methods equation for the CV IPSS model.",
    sep = " "
  )
  vignette <- "Lyauk_2021_degarelix_bph_symptom_scales"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; treatment enters as the covariate ON_TREATMENT)",
    concentration = "ipss (IPSS score points, 0-35)"
  )

  paper_specific_etas <- c("etapmax")
  depends <- c("ON_TREATMENT")

  covariateData <- list(
    ON_TREATMENT = list(
      description = "Randomized to any degarelix dose (10, 20 or 30 mg) rather than placebo",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo arm)",
      notes = "Switches on the offset drug effect from the first post-dose record (Lyauk 2021 Methods: 'Drug = 0 if Dose = 0 or Time = 0; Drug = theta if Dose > 0 & Time > 0'). Dose- and exposure-response models were not significant, so the three degarelix arms share one effect. Time-fixed per subject.",
      source_name = "GRP"
    )
  )

  paper_specific_parameters <- c("lthalf_placebo")

  population <- list(
    species = "human",
    n_subjects = 403L,
    n_studies = 1L,
    n_observations = 3117L,
    age_range = "50-87 years (median 65-66 by arm)",
    weight_range = "54.1-183.8 kg (median 84-87 by arm)",
    sex_female_pct = 0,
    disease_state = "Moderate-to-severe lower urinary tract symptoms secondary to benign prostatic hyperplasia (IPSS >= 13 and IPSS quality-of-life score >= 3 at screening)",
    dose_range = "Single subcutaneous injection of placebo or degarelix 10, 20 or 30 mg (40 mg/mL); followed 182 days",
    regions = "Not reported in this paper",
    notes = "Ferring phase II trial CS36 (NCT00947882): placebo n = 98, 10 mg n = 101, 20 mg n = 99, 30 mg n = 105. IPSS recorded at baseline and days 14, 30, 61, 91, 121, 152 and 182. Demographics are from Lyauk 2020 (AAPS J 22:115, Table I), which analysed the same data set."
  )

  ini({
    lrbase <- log(19)
    label("Baseline IPSS (unitless)") # Table I IPSS-A 'Baseline' = 19 (RSE 1.2%)
    pmax <- -3.82
    label("Maximal placebo effect (unitless)") # Table I IPSS-A 'Asymptote' = -3.82 (RSE 11.7%)
    lthalf_placebo <- log(13.6)
    label("Half-life to reach the maximal placebo effect, Tprog (day)") # Table I IPSS-A 'Progression half-life' = 13.6 (RSE 22.4%)
    slope_placebo <- fixed(0)
    label("Typical linear drift of the IPSS; IPSS points per day (1/day)") # Table I IPSS-A has no Drift fixed effect, only its IIV; the BI code of the same model family has 'SLPREL=ETA(3)'
    cov_on_treatment_ipss <- -2.08
    label("Offset degarelix effect from day 0 (unitless)") # Table I IPSS-A 'Drug effect' = -2.08 (RSE 22.5%)
    propSd <- 0.117
    label("Proportional residual error (fraction)") # Table I IPSS-A residual 'Proportional' = 11.7%
    addSd <- 1.876
    label("Additive residual error (unitless)") # Table I IPSS-A residual 'Additive' = 187.6% -> SD 1.876

    # Table I reports IIV as 100 x SD (sqrt(omega)). Baseline and Tprog are
    # log-normal (SD on the log scale); Pmax is a proportional normal random
    # effect, pmax * (1 + eta), with SD 1.192 on that fraction; the drift has
    # no typical value and is an additive normal random effect with SD 0.026
    # score points/day.
    etalrbase ~ 0.0361 # Table I IPSS-A IIV 'Baseline' = 19% -> 0.19^2
    etapmax + etaslope_placebo ~ c(1.420864, 0.012180, 0.000676) # Table I IPSS-A IIV 'Asymptote' = 119.2% (1.192^2), 'Drift' = 2.6% (0.026^2), 'Asymptote-Drift correlation' = 39.3% (0.393 * 1.192 * 0.026)
    etalthalf_placebo ~ 0.226576 # Table I IPSS-A IIV 'Progression half-life' = 47.6% -> 0.476^2
  })

  model({
    # Individual parameters. The asymptote eta is proportional to the
    # negative typical value, so a positive etapmax deepens the placebo
    # effect; with the positive eta covariance this gives an asymptote-drift
    # correlation of -39.3% on the score scale, the sign the BI model IPSS-B
    # reports (-39.0%).
    rbase_i <- exp(lrbase + etalrbase)
    pmax_i <- pmax * (1 + etapmax)
    thalf_placebo <- exp(lthalf_placebo + etalthalf_placebo)
    drift <- slope_placebo + etaslope_placebo

    # Offset drug effect for every post-dose record of a degarelix-arm subject
    drug <- 0
    if (ON_TREATMENT == 1 && t > 0) drug <- cov_on_treatment_ipss

    # Time in days since the dose
    ipss <- rbase_i + pmax_i * (1 - exp(-log(2) / thalf_placebo * t)) + drift * t + drug
    ipss ~ add(addSd) + prop(propSd)
  })
}
