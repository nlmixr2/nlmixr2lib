Papathanasiou_2026_belantamab_cr <- function() {
  description <- paste(
    "Logistic-regression exposure-response model for the probability",
    "of COMPLETE RESPONSE OR BETTER (IMWG) in adults with",
    "relapsed/refractory multiple myeloma treated with belantamab",
    "mafodotin, bortezomib and dexamethasone; fitted to the pooled",
    "belantamab mafodotin + bortezomib + dexamethasone (BVd) arms of",
    "DREAMM-6 Arm B and DREAMM-7 (n = 349) (Papathanasiou 2026).",
    "logit(prob_cr) = logite0 + cov_prior_anticd38_logit *",
    "PRIOR_ANTICD38 + cov_immunoglobulin_g_logit * IMMUNOGLOBULIN_G. No exposure measure was",
    "retained: belantamab mafodotin exposure was not significantly",
    "associated with complete response in the combined analysis. There",
    "is no PK layer: exposure, when present, is supplied as data",
    "(Cycle 1 post hoc exposures from the population PK model). No",
    "random effect; the Bernoulli likelihood has no residual error, so",
    "the output carries a fixed placeholder residual.",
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
    concentration = "prob_cr (probability, 0-1)"
  )

  covariateData <- list(
    PRIOR_ANTICD38 = list(
      description = "Any prior anti-CD38 antibody therapy, in any earlier line (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "18.3% of the pooled population, almost all from DREAMM-6 Arm B (57.0% vs 1.2% in DREAMM-7; Table 1); the authors caution that the effect is confounded with study. Any prior line, not only the last regimen (contrast LAST_PRIOR_ANTICD38).",
      source_name = "Prior anti-CD38 treatment"
    ),
    IMMUNOGLOBULIN_G = list(
      description = "Baseline total serum immunoglobulin G",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 15.6 g/L (range 1.1-81.5) pooled (Table 1). Total IgG, not specific to IgG-type myeloma (Discussion). Enters uncentred on the logit; the printed odds ratio is per 3 g/L.",
      source_name = "Baseline IgG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 349L,
    n_studies = 2L,
    age_range = "32-86 years (median 65)",
    weight_range = "43.7-170 kg (median 75.7)",
    sex_female_pct = 43.6,
    race_ethnicity = c(White = 85.7, Black = 4.9, Asian = 9.2, `Native Hawaiian or other Pacific islander` = 0.3),
    disease_state = "Relapsed/refractory multiple myeloma after at least one prior line of therapy; 10.0% extramedullary disease, 18.3% prior anti-CD38 therapy, 87.7% prior bortezomib",
    dose_range = "Belantamab mafodotin 1.9-3.4 mg/kg IV (Q3W, split Q3W, Q6W or Q6W with step-down to 1.9 mg/kg) with bortezomib and dexamethasone; 82.5% on the standard Q3W schedule",
    regions = "Europe 45.6%, North America 9.2%, North East Asia 7.4%, rest of world 38.0%",
    notes = "Belantamab mafodotin + bortezomib + dexamethasone (BVd) arms of DREAMM-6 Arm B (n = 107, eight dose/schedule cohorts) and DREAMM-7 (n = 242, 2.5 mg/kg Q3W) pooled (Papathanasiou 2026 Table 1). Efficacy analyses additionally required measurable disease at baseline; Figure 1 shows 349 patients at risk."
  )

  ini({
    # Papathanasiou 2026 logistic regression, logit(p) = b0 + sum(bk * Xk)
    # (Supplementary Methods, binary endpoints); continuous covariates
    # uncentred. Odds ratios are exp(b * delta) with the deltas of the
    # Supplementary Methods (2 ug/mL for Cavg, 3 g/L IgG, 25 x 10^9/L
    # platelets, 0.22 ng/mL cys-mcMMAF Cmax; 1 otherwise).
    logite0 <- 0.007; label("Logit of the probability with every covariate at zero (unitless)") # Supplementary Table 3 '>=CR' Intercept = 0.007 (RSE 2,802.6%)
    cov_prior_anticd38_logit <- -2.28; label("Log-odds shift for prior anti-CD38 therapy (unitless)") # Supplementary Table 3 'Prior anti-CD38 treatment' = -2.280 (RSE 23.6%); OR 0.102
    cov_immunoglobulin_g_logit <- -0.034; label("Log-odds change per unit of baseline IgG (1/(g/L))") # Supplementary Table 3 'Baseline IgG' = -0.034 per g/L (RSE 26.7%); OR 0.903 per 3 g/L

    # The source likelihood is Bernoulli with no residual error; this
    # placeholder only lets the nlmixr2 observation machinery accept the
    # model. Not from the source.
    addSd_prob_cr <- fixed(0.001); label("Placeholder additive residual SD on the probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_p <- logite0 +
      cov_prior_anticd38_logit * PRIOR_ANTICD38 +
      cov_immunoglobulin_g_logit * IMMUNOGLOBULIN_G
    prob_cr <- expit(logit_p)
    prob_cr ~ add(addSd_prob_cr)
  })
}
