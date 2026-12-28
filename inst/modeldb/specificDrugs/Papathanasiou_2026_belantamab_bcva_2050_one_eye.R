Papathanasiou_2026_belantamab_bcva_2050_one_eye <- function() {
  description <- paste(
    "Logistic-regression exposure-response model for the probability",
    "of BCVA WORSENING TO 20/50 OR WORSE IN AT LEAST ONE EYE in adults",
    "with relapsed/refractory multiple myeloma treated with belantamab",
    "mafodotin, bortezomib and dexamethasone; fitted to the BVd arm of",
    "DREAMM-7 (n = 242, 2.5 mg/kg Q3W) (Papathanasiou 2026).",
    "logit(prob_bcva_2050_one_eye) = logite0 +",
    "cov_bcva_logmar_worse_eye_logit * BCVA_LOGMAR_WORSE_EYE +",
    "cov_cmax_cysmcmmaf_logit * CMAX_CYSMCMMAF. Supplementary Table 7",
    "prints only the odds ratios (2.49 per logMAR unit of worse-eye",
    "BCVA; 0.785 per 0.22 ng/mL of Cycle 1 cys-mcMMAF Cmax). SIGN",
    "CONFLICT: the printed payload odds ratio and its interval lie",
    "below 1 (a higher Cmax LOWERS the risk) while the Results text",
    "says Cmax was associated with a HIGHER probability; the model",
    "follows the table. The intercept is NOT printed and the payload",
    "Cmax distribution is not reported, so it was back-solved at the",
    "mean covariate values (DREAMM-7 incidence 155/242, mean worse-eye",
    "BCVA 0.123 logMAR, payload Cmax 0.917 ng/mL); plausible covariate",
    "spreads move it by less than 0.03 logit units. There is no PK",
    "layer: exposure, when present, is supplied as data (Cycle 1 post",
    "hoc exposures from the population PK model). No random effect;",
    "the Bernoulli likelihood has no residual error, so the output",
    "carries a fixed placeholder residual.",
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
    concentration = "prob_bcva_2050_one_eye (probability, 0-1)"
  )

  covariateData <- list(
    BCVA_LOGMAR_WORSE_EYE = list(
      description = "Baseline best-corrected visual acuity of the worse-seeing eye in logMAR (higher = worse vision; 0 = 20/20)",
      units = "logMAR",
      type = "continuous",
      reference_category = NULL,
      notes = "DREAMM-7 mean 0.123 (SD 0.244), median 0 (range -0.20 to 2.00) (Table 1). Enters uncentred on the logit; the printed odds ratio is per 1 logMAR unit (Delta = 1 default).",
      source_name = "Baseline BCVA (worst eye)"
    ),
    CMAX_CYSMCMMAF = list(
      description = "Cycle 1 maximum plasma concentration of the cys-mcMMAF payload after the first belantamab mafodotin dose, from individual post hoc PK estimates",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "The printed odds ratio is per 0.22 ng/mL, the predicted difference in cys-mcMMAF Cmax between 2.5 and 1.9 mg/kg (Supplementary Methods, Deltas); under dose proportionality that places the 2.5 mg/kg typical value at 0.22 * 2.5 / 0.6 = 0.917 ng/mL. The paper does not print the distribution of this exposure.",
      source_name = "Cycle 1 cys-mcMMAF Cmax"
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
    logite0 <- 1.4739; label("Logit of the probability with every covariate at zero (unitless)") # back-solved: logit(155/242) - slope_worse * 0.123 - slope_cmax * 0.917, the Table S6 incidence (64.0%) at the Table 1 DREAMM-7 mean worse-eye BCVA and the 2.5 mg/kg typical payload Cmax; not printed
    cov_bcva_logmar_worse_eye_logit <- log(2.49); label("Log-odds change per logMAR unit of baseline worse-eye BCVA (unitless)") # Supplementary Table 7 'Probability of BCVA worsening in one eye to 20/50 or worse' 'Baseline BCVA (worst eye)' OR 2.49 (1.48, 4.65) per logMAR unit (Delta = 1 default)
    cov_cmax_cysmcmmaf_logit <- log(0.785) / 0.22; label("Log-odds change per unit of Cycle 1 cys-mcMMAF Cmax (1/(ng/mL))") # Supplementary Table 7 same endpoint 'Cycle 1 cys-mcMMAF Cmax' OR 0.785 (0.669, 0.903) per 0.22 ng/mL; sign as printed, see vignette

    # The source likelihood is Bernoulli with no residual error; this
    # placeholder only lets the nlmixr2 observation machinery accept the
    # model. Not from the source.
    addSd_prob_bcva_2050_one_eye <- fixed(0.001); label("Placeholder additive residual SD on the probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_p <- logite0 +
      cov_bcva_logmar_worse_eye_logit * BCVA_LOGMAR_WORSE_EYE +
      cov_cmax_cysmcmmaf_logit * CMAX_CYSMCMMAF
    prob_bcva_2050_one_eye <- expit(logit_p)
    prob_bcva_2050_one_eye ~ add(addSd_prob_bcva_2050_one_eye)
  })
}
