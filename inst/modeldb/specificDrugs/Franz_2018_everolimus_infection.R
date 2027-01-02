Franz_2018_everolimus_infection <- function() {
  description <- paste(
    "Relative-hazard layer of the extended Cox proportional-hazards",
    "exposure-safety model for the time to first infection or infestation event during",
    "the core phase in patients with tuberous sclerosis complex",
    "(TSC)-associated refractory seizures on everolimus in EXIST-3 (Franz",
    "2018). The hazard rises 1.060-fold per twofold increase in the",
    "time-normalised everolimus trough (TN-Cmin), which enters as a",
    "time-varying covariate; the effect is not statistically significant",
    "(95% CI 0.85-1.33). The fit is stratified by age subgroup. NO BASELINE",
    "HAZARD IS ENCODED: a Cox regression leaves h0(t) unspecified, so only",
    "ratios of hr are meaningful. The model returns lhr and hr against a",
    "reference TN-Cmin of 1 ng/mL. Exposure enters as the CTROUGH data",
    "column; there is no PK layer. Sister models:",
    "Franz_2018_everolimus_seizure_response,",
    "Franz_2018_everolimus_seizure_frequency and",
    "Franz_2018_everolimus_stomatitis."
  )
  reference <- paste(
    "Franz DN, Lawson JA, Yapici Z, Brandt C, Kohrman MH, Wong M, Milh M,",
    "Wiemer-Kruel A, Voi M, Coello N, Cheung W, Grosch K, French JA.",
    "Everolimus dosing recommendations for tuberous sclerosis",
    "complex-associated refractory seizures. Epilepsia. 2018;59(6):1188-1197.",
    "doi:10.1111/epi.14085. Hazard ratio from Results, 'Cmin-safety",
    "relationship' (per twofold increase, Abstract)."
  )
  vignette <- "Franz_2018_everolimus"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH data column)",
    concentration = "hr (relative hazard of a first infection or infestation, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Time-normalised everolimus trough (TN-Cmin): the patient's model-predicted daily predose whole-blood everolimus concentration averaged over each of four study intervals (titration and maintenance periods of the core and extension phases), so it changes stepwise over time. Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL whole-blood everolimus at steady state. Franz 2018 Methods",
        "('PK analysis'): daily Cmin was predicted from a linear mixed-effect",
        "power model (log Cmin on log leading daily dose and age subgroup,",
        "random patient effect; coefficients not printed) fitted to the",
        "observed troughs, and TN-Cmin is its average over each analysis",
        "interval. The extended Cox model (Methods) uses it as a TIME-VARYING",
        "covariate over four intervals: the titration and maintenance",
        "periods of the core phase and of the extension phase. Enters as",
        "log2(CTROUGH), because the abstract states the hazard ratio per",
        "twofold increase; uncentred here, so the",
        "reference is 1 ng/mL. Must be strictly positive: placebo patients",
        "(no exposure) are outside the model. Observed exposure bands in the",
        "core phase (Table 1): < 3 ng/mL n = 15, 3 to < 5 ng/mL n = 89,",
        "5-15 ng/mL n = 139, > 15 ng/mL n = 2."
      ),
      source_name = "TN-Cmin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 245L,
    n_studies = 1L,
    age_range = "2.2-56.3 years; median 9.7 years (low-exposure arm) and 10.1 years (high-exposure arm); 82% younger than 18 years",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    disease_state = "Tuberous sclerosis complex with treatment-refractory partial-onset seizures on a stable antiepileptic-drug regimen (EXIST-3)",
    dose_range = "Everolimus orally once daily, titrated to a trough of 3-7 ng/mL (low exposure, LE) or 9-15 ng/mL (high exposure, HE); median 5.2 (LE) and 7.5 (HE) mg/m^2/day",
    regions = "multinational",
    notes = paste(
      "366 patients randomised (placebo 119, LE 117, HE 130). The exposure",
      "safety analysis uses the everolimus-treated patients with a",
      "core-phase TN-Cmin (245 across the four bands of Table 1).",
      "Randomisation and every regression were stratified by age subgroup",
      "(< 6, 6 to < 12, 12 to < 18, >= 18 years). Many patients took a",
      "CYP3A4/P-gp-inducing antiepileptic drug (Table S1)."
    )
  )

  ini({
    # Franz 2018 Results, 'Cmin-safety relationship'. Extended Cox model,
    # stratified by age subgroup, TN-Cmin time-varying over four intervals.
    # Only the hazard ratio with its 95% CI is printed; the Abstract states
    # it is per twofold increase in TN-Cmin. The coefficient is the natural
    # log of the printed hazard ratio. NO BASELINE HAZARD IS ENCODED.
    cov_ctrough_haz <- log(1.060); label("Log hazard ratio of a first infection or infestation per twofold increase in TN-Cmin (unitless)") # Results: 'infections and infestations: HR = 1.060, 95% CI = 0.85-1.33'
  })

  model({
    # Linear predictor against a reference TN-Cmin of 1 ng/mL;
    # h(t) = h0(t) * hr for an unspecified, age-stratum-specific h0(t).
    lhr <- cov_ctrough_haz * log2(CTROUGH)
    hr <- exp(lhr)
  })
}
