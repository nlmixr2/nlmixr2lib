Chen_2021_ropinirole_updrs_total <- function() {
  description <- "Longitudinal total-score model (TSM) of the original 44-item Unified Parkinson's Disease Rating Scale (UPDRS, Parts I-III, 0-176 points) in advanced Parkinson's disease under placebo or adjunctive ropinirole prolonged release (individually titrated, on top of levodopa) over 24 weeks. The total score is modelled on the logit scale of score / 176: a baseline plus a placebo shift and an exposure-independent symptomatic ropinirole shift that develop with a common first-order onset rate (Chen 2021 Eqs 2 and 4); no disease-progression slope could be estimated over 24 weeks. One exponential eta, shared by the placebo and drug shifts, is correlated with an exponential eta on the logit baseline. The residual error is additive plus proportional on the logit scale, so the observation is updrs_total_logit = log(score / (176 - score)); the 0-176 score is the back-transformed output updrs_total. Companion item-level model from the same paper: modellib('Chen_2021_ropinirole_updrs_irt')."

  reference <- paste(
    "Chen C, Jonsson S, Yang S, Plan EL, Karlsson MO. Detecting placebo and",
    "drug effects on Parkinson's disease symptoms by longitudinal item-score",
    "models. CPT Pharmacometrics Syst Pharmacol. 2021;10(4):309-317.",
    "doi:10.1002/psp4.12601.",
    sep = " "
  )
  vignette <- "Chen_2021_ropinirole_updrs"

  paper_specific_parameters <- c(
    "logit_drug"
  )

  units <- list(
    time = "week",
    dosing = "(none; ropinirole enters as the ON_TREATMENT arm indicator, not as dosing events)",
    concentration = "(UPDRS total score; the observation updrs_total_logit is the logit of score / 176 (unitless) and the output updrs_total is the score in points, 0-176)"
  )

  covariateData <- list(
    ON_TREATMENT = list(
      description = "Randomized treatment arm: 1 = ropinirole prolonged release, 0 = placebo.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Time-fixed per subject. The symptomatic drug shift logit_drug is added to the placebo shift for ON_TREATMENT = 1. The NONMEM code gates it on the post-baseline period (TMT = 1 and PRD > 1); the shift is multiplied by (1 - exp(-kplacebo * t)), which is 0 at t = 0, so the period gate is implicit when baseline is at t = 0.",
      source_name = "TMT"
    ),
    STUDY_EASE_PD_MONO = list(
      description = "Early-stage Parkinson's disease study indicator: 1 = the EASE-PD Monotherapy cross-over formulation-comparison study (NONMEM STID 168; Stocchi 2008), 0 = the EASE-PD Adjunct placebo-controlled study in advanced Parkinson's disease (STID 169; Pahwa 2007).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects the fixed early-stage logit baseline logite0_early in place of logite0. Only BASELINE data of the early-stage study entered the analysis (Chen 2021 Methods, Studies analyzed), so for STUDY_EASE_PD_MONO = 1 only the t = 0 prediction is informed by data. The NONMEM code applies the same placebo / drug time course to every post-baseline record regardless of study; it is kept as written.",
      source_name = "STID"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 389L,
    n_studies = 2L,
    age_range = "advanced-PD study: mean 66 years (range 34-87)",
    weight_range = "advanced-PD study: mean 74 kg (range 42-144)",
    sex_female_pct = 37.1,
    race_ethnicity = "not reported",
    disease_state = "advanced idiopathic Parkinson's disease on levodopa (EASE-PD Adjunct); baseline-only data from early-stage Parkinson's disease without levodopa (EASE-PD Monotherapy)",
    dose_range = "ropinirole 24-hour prolonged release, individually titrated (6-24 mg/day per Chen 2021 Methods) as adjunct to levodopa, or placebo, for 24 weeks",
    regions = "multinational (not detailed in Chen 2021)",
    notes = "Total-score data (Chen 2021 Table 1): advanced-PD study 389 patients (179 placebo and 185 ropinirole at baseline; 187 placebo and 199 ropinirole with longitudinal data; 1390 records per Table S1); early-PD study 144 patients, baseline only. Advanced-PD demographics are from the 391 patients of Table 1 (145 female, 246 male; 89 on selegiline, 91 on amantadine, 10 on anticholinergics, all 391 on levodopa). The early-PD baseline logit is fixed and only that study's baseline records were used."
  )

  ini({
    # Supplement Table S1 (final estimates; the control stream that follows
    # it carries the initial values). Equations: Supplement TSM code $PRED;
    # Chen 2021 Eqs 2 and 4.
    logite0 <- -1.14
    label("Logit of the baseline UPDRS total score / 176, advanced-PD study (unitless)") # Table S1 THETA 4 'Shift in baseline for advanced-stage patients' = -1.14 (RSE 3.2%); code TVBA = THETA(4) for STID 169
    logite0_early <- fixed(-1.62568)
    label("Logit of the baseline UPDRS total score / 176, early-PD study (unitless)") # Supplement TSM code $THETA 1 'Base study 168' = -1.62568 FIX
    logit_placebo <- -0.117
    label("Placebo shift of the logit total score at full onset (unitless)") # Table S1 THETA 6 'Placebo effect' = -0.117 (RSE 18%)
    logit_drug <- -0.229
    label("Additional symptomatic ropinirole shift of the logit total score at full onset (unitless)") # Table S1 THETA 7 'Symptomatic drug effect' = -0.229 (RSE 17%)
    lkplacebo <- log(0.133)
    label("Log first-order onset rate of the placebo and drug shifts (1/week)") # Table S1 THETA 5 'Onset rate for placebo effect' = 0.133 (RSE 16%)

    # Table S1 OMEGA block: OMEGA(2,2) 'Coefficient of variation for
    # placebo/drug effect' = 1.00 (RSE 5.8%), OMEGA(2,3) correlation 0.266,
    # OMEGA(3,3) 'Standard deviation of baseline' = 0.561 (RSE 8.1%).
    # Variances: 1.00^2 = 1.00 and 0.561^2 = 0.314721; covariance
    # 0.266 * 1.00 * 0.561 = 0.149226. The code's OMEGA(1) on the onset rate
    # is '0 FIX' and is omitted.
    etalogit_placebo + etalogite0 ~ c(1.00, 0.149226, 0.314721)

    # Residual error on the logit scale (code: W = SQRT((THETA(2)*IPRE)**2 +
    # THETA(3)**2) with $SIGMA 1 FIX, so the thetas are SDs).
    propSd <- 0.103
    label("Proportional residual SD on the logit-scale total score (fraction)") # Table S1 THETA 2 'Proportional residual error' = 0.103 (RSE 15%)
    addSd <- 0.196
    label("Additive residual SD on the logit-scale total score (unitless)") # Table S1 THETA 3 'Additive residual error' = 0.196 (RSE 10%)
  })

  model({
    kplacebo <- exp(lkplacebo)

    # Code: TVBA = THETA(1); IF(STID.EQ.169) TVBA = THETA(4);
    # BASE = TVBA*EXP(ETA(3)).
    base <- (logite0 * (1 - STUDY_EASE_PD_MONO) + logite0_early * STUDY_EASE_PD_MONO) * exp(etalogite0)

    # Code: SHIFT = TVSH*EXP(ETA(2)); EFF = TVDE*EXP(ETA(2)) for ropinirole
    # post-baseline records; one eta scales both shifts.
    shift <- logit_placebo * exp(etalogit_placebo)
    eff <- logit_drug * exp(etalogit_placebo) * ON_TREATMENT

    # Code: IPRE = BASE + (SHIFT+EFF)*(1 - EXP(-SLOP*TIME)) (Chen 2021 Eq 4).
    updrs_total_logit <- base + (shift + eff) * (1 - exp(-kplacebo * t))

    # Code: IPRED = 176*EXP(IPRE)/(1+EXP(IPRE)).
    updrs_total <- 176 * expit(updrs_total_logit)

    # Code: Y = 176*LOGIT(IPRE + W*EPS(1)) + EPS(2). The logit-scale error
    # W is combined additive + proportional on IPRE itself; the fixed
    # natural-scale EPS(2) (variance 0.1 FIX) is not encoded (see vignette).
    updrs_total_logit ~ add(addSd) + prop(propSd) + combined2()
  })
}
