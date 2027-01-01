Papathanasiou_2026_belantamab_bcva_2050_both_eyes <- function() {
  description <- paste(
    "Logistic-regression exposure-response model for the probability",
    "of BCVA WORSENING TO 20/50 OR WORSE IN BOTH EYES in adults with",
    "relapsed/refractory multiple myeloma treated with belantamab",
    "mafodotin, bortezomib and dexamethasone; fitted to the BVd arm of",
    "DREAMM-7 (n = 242, 2.5 mg/kg Q3W) (Papathanasiou 2026).",
    "logit(prob_bcva_2050_both_eyes) = logite0 +",
    "cov_bcva_logmar_better_eye_logit * BCVA_LOGMAR_BETTER_EYE. No",
    "exposure measure was retained. Supplementary Table 7 prints only",
    "the odds ratio (5.02 per logMAR unit; no delta is listed for",
    "BCVA, so the default Delta = 1 applies). The intercept is the",
    "logit of the Table 2 prediction (37.9%) for a patient whose",
    "better eye has BCVA 0 logMAR. There is no PK layer: exposure,",
    "when present, is supplied as data (Cycle 1 post hoc exposures",
    "from the population PK model). No random effect; the Bernoulli",
    "likelihood has no residual error, so the output carries a fixed",
    "placeholder residual.",
    sep = " "
  )
  reference <- paste(
    "Papathanasiou T, Chen X, Carreno F, McKeown A, Roy-Ghanta S,",
    "Eccersley L, Kasinathan R, Patel N, Ferron-Brady G.",
    "Exposure-response analyses for belantamab mafodotin in",
    "combination with bortezomib and dexamethasone in patients with",
    "relapsed/refractory multiple myeloma from DREAMM-6 Arm B and",
    "DREAMM-7. Br J Cancer. 2026;135(1):60-68.",
    "doi:10.1038/s41416-026-03437-7. Exposures derive from the",
    "population PK model of Papathanasiou 2025",
    "(doi:10.1007/s40262-025-01508-1); see",
    "modellib('Papathanasiou_2025_belantamab').",
    sep = " "
  )
  vignette <- "Papathanasiou_2026_belantamab_exposure_response"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure and baseline covariates enter as data columns)",
    concentration = "prob_bcva_2050_both_eyes (probability, 0-1)"
  )

  covariateData <- list(
    BCVA_LOGMAR_BETTER_EYE = list(
      description = "Baseline best-corrected visual acuity of the better-seeing eye in logMAR (higher = worse vision; 0 = 20/20)",
      units = "logMAR",
      type = "continuous",
      reference_category = NULL,
      notes = "DREAMM-7 mean 0.051 (SD 0.175), median 0 (range -0.20 to 2.00) (Table 1). Enters uncentred on the logit; no delta is listed for it, so the printed odds ratio is per 1 logMAR unit (Supplementary Methods, Delta = 1 unless otherwise stated).",
      source_name = "Baseline BCVA (best eye)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 242L,
    n_studies = 1L,
    age_range = "34-86 years (median 64.5)",
    weight_range = "43.7-133 kg (median 73.6)",
    sex_female_pct = 47.1,
    race_ethnicity = c(White = 85.1, Black = 3.3, Asian = 11.6),
    disease_state = "Relapsed/refractory multiple myeloma after at least one prior line of therapy; 5.4% extramedullary disease, 1.2% prior anti-CD38 therapy",
    dose_range = "Belantamab mafodotin 2.5 mg/kg IV every 3 weeks with bortezomib and dexamethasone",
    regions = "Europe 52.1%, North America 4.1%, North East Asia 10.7%, rest of world 33.1%",
    notes = "BVd arm of the phase III DREAMM-7 study only (Papathanasiou 2026 Table 1, DREAMM-7 column)."
  )

  ini({
    # Papathanasiou 2026 logistic regression, logit(p) = b0 + sum(bk * Xk)
    # (Supplementary Methods, binary endpoints); continuous covariates
    # uncentred. Odds ratios are exp(b * delta) with the deltas of the
    # Supplementary Methods (2 ug/mL for Cavg, 3 g/L IgG, 25 x 10^9/L
    # platelets, 0.22 ng/mL cys-mcMMAF Cmax; 1 otherwise).
    logite0 <- log(0.379 / (1 - 0.379)); label("Logit of the probability with every covariate at zero (unitless)") # back-solved from Table 2 'BCVA worsening in both eyes to 20/50 or worse' 37.9% at better-eye BCVA = 0 logMAR (the same at both doses because the model has no exposure term); not printed
    cov_bcva_logmar_better_eye_logit <- log(5.02); label("Log-odds change per logMAR unit of baseline better-eye BCVA (unitless)") # Supplementary Table 7 'Probability of worsening of BCVA in both eyes to 20/50 or worse' 'Baseline BCVA (best eye)' OR 5.02 (2.21, 12.8) per logMAR unit (Delta = 1 default)

    # The source likelihood is Bernoulli with no residual error; this
    # placeholder only lets the nlmixr2 observation machinery accept the
    # model. Not from the source.
    addSd_prob_bcva_2050_both_eyes <- fixed(0.001); label("Placeholder additive residual SD on the probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_p <- logite0 +
      cov_bcva_logmar_better_eye_logit * BCVA_LOGMAR_BETTER_EYE
    prob_bcva_2050_both_eyes <- expit(logit_p)
    prob_bcva_2050_both_eyes ~ add(addSd_prob_bcva_2050_both_eyes)
  })
}
