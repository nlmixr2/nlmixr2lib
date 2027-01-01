Franz_2018_everolimus_seizure_frequency <- function() {
  description <- paste(
    "Multiplicative (log-log) linear exposure-efficacy regression for the",
    "partial-onset seizure frequency (SF) over the 12-week maintenance",
    "period of the core phase, relative to baseline, in patients with",
    "tuberous sclerosis complex (TSC)-associated refractory seizures on",
    "everolimus in EXIST-3 (Franz 2018). Each twofold increase in the",
    "time-normalised everolimus trough (TN-Cmin) lowers postbaseline SF by",
    "28%, and at TN-Cmin = 5.3 ng/mL the predicted fold change from",
    "baseline is 0.611 (geometric centre of the printed 95% CI",
    "0.537-0.695). The model returns dlsr28, the change from baseline in",
    "log seizure frequency (unitless, so the same for any counting",
    "window), and sf_ratio = exp(dlsr28). The paper's intercept and",
    "baseline-SF coefficient are not printed, so the prediction holds for",
    "the typical baseline SF of the published figure and has no",
    "baseline-SF dependence. Exposure enters as the CTROUGH data column;",
    "there is no PK layer. Sister models:",
    "Franz_2018_everolimus_seizure_response, Franz_2018_everolimus_stomatitis",
    "and Franz_2018_everolimus_infection."
  )
  reference <- paste(
    "Franz DN, Lawson JA, Yapici Z, Brandt C, Kohrman MH, Wong M, Milh M,",
    "Wiemer-Kruel A, Voi M, Coello N, Cheung W, Grosch K, French JA.",
    "Everolimus dosing recommendations for tuberous sclerosis",
    "complex-associated refractory seizures. Epilepsia. 2018;59(6):1188-1197.",
    "doi:10.1111/epi.14085. Slope from Results, 'Minimum efficacious",
    "concentration'; reference prediction from the same section and Figure 3D."
  )
  vignette <- "Franz_2018_everolimus"
  units <- list(
    time = "n/a (landmark regression over the 12-week maintenance period; no time course is modelled)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH data column)",
    concentration = "dlsr28 (change from baseline in natural-log seizure frequency, unitless; also sf_ratio, the postbaseline-to-baseline seizure-frequency ratio)"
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
        "maintenance period. Enters as log2(CTROUGH / 5.3), because the",
        "paper states the effect per twofold increase and prints its",
        "prediction at 5.3 ng/mL. Must be strictly positive: placebo patients",
        "(no exposure) are outside the model. Observed exposure bands in the",
        "everolimus arms (Results): < 3 ng/mL n = 15, 3-7 ng/mL n = 147,",
        "> 7 to < 9 ng/mL n = 52, 9-15 ng/mL n = 30."
      ),
      source_name = "TN-Cmin"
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
    # Franz 2018 Results, 'Minimum efficacious concentration': linear
    # regression of log postbaseline SF on log TN-Cmin and baseline SF.
    # The 28% reduction per twofold increase is the printed slope. The
    # intercept and the baseline-SF coefficient are not printed; the model
    # is anchored instead on the printed prediction at 5.3 ng/mL, whose 95%
    # CI is symmetric on the log scale (the placebo CI 0.696-0.879 has
    # geometric centre 0.782 = exp(-0.246), the '-0.25' line of Figure 3D).
    e0 <- log(sqrt(0.537 * 0.695)); label("Change from baseline in log seizure frequency at TN-Cmin = 5.3 ng/mL (unitless)") # Results and Figure 3D: 'TN-Cmin of 5.3 ng/mL ... 95% CI of predicted change from baseline SF in patients treated with everolimus (0.537-0.695)'; geometric centre 0.611
    cov_ctrough_sf <- log(1 - 0.28); label("Change in log postbaseline seizure frequency per twofold increase in TN-Cmin (unitless)") # Results: 'for a twofold increase in TN-Cmin there was a statistically significant 28% reduction (95% CI = 12%-42%) in postbaseline SF'
  })

  model({
    # Multiplicative model: SF_post / SF_base = 0.611 * 0.72^log2(TN-Cmin / 5.3)
    dlsr28 <- e0 + cov_ctrough_sf * log2(CTROUGH / 5.3)
    sf_ratio <- exp(dlsr28)
  })
}
