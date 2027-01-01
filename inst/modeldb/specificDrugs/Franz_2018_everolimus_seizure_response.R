Franz_2018_everolimus_seizure_response <- function() {
  description <- paste(
    "Relative-odds layer of the conditional logistic exposure-efficacy",
    "regression for seizure RESPONSE (>= 50% reduction from baseline in",
    "average weekly partial-onset seizure frequency over the 12-week",
    "maintenance period of the core phase) in patients with tuberous",
    "sclerosis complex (TSC)-associated refractory seizures on everolimus",
    "in EXIST-3 (Franz 2018). The odds of response rise 2.17-fold per",
    "twofold increase in the time-normalised everolimus trough (TN-Cmin)",
    "and fall 0.978-fold per unit of baseline seizure frequency (seizures",
    "per day). The fit is stratified by age subgroup, so its",
    "stratum-specific intercepts are conditioned out and never estimated:",
    "NO INTERCEPT IS ENCODED and only ratios of odds are meaningful. The",
    "model returns lor (log odds ratio) and odds_ratio against a reference",
    "patient with TN-Cmin = 1 ng/mL and zero baseline seizures. Exposure",
    "enters as the CTROUGH data column; there is no PK layer. Sister",
    "models: Franz_2018_everolimus_seizure_frequency,",
    "Franz_2018_everolimus_stomatitis and Franz_2018_everolimus_infection."
  )
  reference <- paste(
    "Franz DN, Lawson JA, Yapici Z, Brandt C, Kohrman MH, Wong M, Milh M,",
    "Wiemer-Kruel A, Voi M, Coello N, Cheung W, Grosch K, French JA.",
    "Everolimus dosing recommendations for tuberous sclerosis",
    "complex-associated refractory seizures. Epilepsia. 2018;59(6):1188-1197.",
    "doi:10.1111/epi.14085. Odds ratios from Results, 'Cmin-efficacy",
    "relationship analysis'."
  )
  vignette <- "Franz_2018_everolimus"
  units <- list(
    time = "n/a (landmark regression over the 12-week maintenance period; no time course is modelled)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH data column)",
    concentration = "odds_ratio (odds of seizure response relative to the reference patient, unitless; also lor, its natural log)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Time-normalised everolimus trough (TN-Cmin): the patient's model-predicted daily predose whole-blood everolimus concentration averaged over the maintenance period of the core phase. Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL whole-blood everolimus at steady state. Franz 2018 Methods",
        "('PK analysis'): daily Cmin was predicted from a linear mixed-effect",
        "power model (log Cmin on log leading daily dose and age subgroup,",
        "random patient effect; coefficients not printed) fitted to the",
        "observed troughs, and TN-Cmin is its average over the 12-week",
        "maintenance period. Enters as log2(CTROUGH), because the paper",
        "states the odds ratio per twofold increase; uncentred here, so the",
        "reference is 1 ng/mL. Must be strictly positive: placebo patients",
        "(no exposure) are outside the model. Observed exposure bands in the",
        "everolimus arms (Results): < 3 ng/mL n = 15, 3-7 ng/mL n = 147,",
        "> 7 to < 9 ng/mL n = 52, 9-15 ng/mL n = 30."
      ),
      source_name = "TN-Cmin"
    ),
    LSR28_BL = list(
      description = "Natural log of the observed baseline seizure rate per 28 days, log(28 * seizures / baseline days), from the 8-week baseline phase.",
      units = "log(seizures per 28 days)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The paper's covariate is the untransformed baseline seizure",
        "frequency (SF), defined in Methods as 'the ratio between the number",
        "of seizures and the number of days on which seizure information",
        "was known', i.e. seizures per day. The model converts the",
        "canonical column back to that scale with exp(LSR28_BL) / 28 and",
        "applies the printed odds ratio 0.978 per seizure per day linearly.",
        "The paper does not state the unit of that odds ratio explicitly;",
        "seizures per day follows its own SF definition (see the vignette).",
        "Partial-onset seizures, as counted for the EXIST-3 primary end",
        "point."
      ),
      source_name = "baseline SF"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 244L,
    n_studies = 1L,
    age_range = "2.2-56.3 years; median 9.7 years (low-exposure arm) and 10.1 years (high-exposure arm); 82% younger than 18 years",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    disease_state = "Tuberous sclerosis complex with treatment-refractory partial-onset seizures on a stable antiepileptic-drug regimen (EXIST-3)",
    dose_range = "Everolimus orally once daily, titrated to a trough of 3-7 ng/mL (low exposure, LE) or 9-15 ng/mL (high exposure, HE); median 5.2 (LE) and 7.5 (HE) mg/m^2/day",
    regions = "multinational",
    notes = paste(
      "366 patients randomised (placebo 119, LE 117, HE 130). The exposure",
      "analysis uses the everolimus-treated patients with a maintenance-",
      "period TN-Cmin (244 across the four exposure bands of the Results).",
      "Randomisation and every regression were stratified by age subgroup",
      "(< 6, 6 to < 12, 12 to < 18, >= 18 years). Many patients took a",
      "CYP3A4/P-gp-inducing antiepileptic drug (Table S1)."
    )
  )

  ini({
    # Franz 2018 Results, 'Cmin-efficacy relationship analysis'. Conditional
    # logistic regression stratified by age subgroup; only odds ratios with
    # 95% CIs are printed, so each coefficient is the natural log of the
    # printed odds ratio and carries its rounding. No intercept exists to
    # encode: the stratum intercepts are conditioned out of the likelihood.
    cov_ctrough_logit <- log(2.17); label("Log odds ratio of seizure response per twofold increase in TN-Cmin (unitless)") # Results: 'a twofold increase in TN-Cmin was associated with a 2.17-fold increase (95% CI = 1.339-3.524) in the odds of a response'
    cov_sf_bl_logit <- log(0.978); label("Log odds ratio of seizure response per seizure per day of baseline seizure frequency (day)") # Results: 'baseline SF was also a significant factor (with an odds ratio of 0.978, 95% CI = 0.959-0.998)'
  })

  model({
    # Baseline seizure frequency on the paper's scale (seizures per day)
    sf_bl <- exp(LSR28_BL) / 28

    # Linear predictor of the conditional logistic model, less the
    # age-stratum intercept, which the conditional likelihood never
    # estimates. Reference: TN-Cmin = 1 ng/mL, zero baseline seizures.
    lor <- cov_ctrough_logit * log2(CTROUGH) + cov_sf_bl_logit * sf_bl
    odds_ratio <- exp(lor)
  })
}
