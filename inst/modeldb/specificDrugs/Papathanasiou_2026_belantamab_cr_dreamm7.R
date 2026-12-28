Papathanasiou_2026_belantamab_cr_dreamm7 <- function() {
  description <- paste(
    "Logistic-regression exposure-response model for the probability",
    "of COMPLETE RESPONSE OR BETTER (IMWG) in adults with",
    "relapsed/refractory multiple myeloma treated with belantamab",
    "mafodotin, bortezomib and dexamethasone; fitted to the BVd arm of",
    "DREAMM-7 (n = 242, 2.5 mg/kg Q3W) (Papathanasiou 2026).",
    "logit(prob_cr) = logite0 + cov_immunoglobulin_g_logit * IMMUNOGLOBULIN_G. No exposure measure",
    "was retained. There is no PK layer: exposure, when present, is",
    "supplied as data (Cycle 1 post hoc exposures from the population",
    "PK model). No random effect; the Bernoulli likelihood has no",
    "residual error, so the output carries a fixed placeholder",
    "residual.",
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
    IMMUNOGLOBULIN_G = list(
      description = "Baseline total serum immunoglobulin G",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 18.2 g/L (range 1.1-81.5) in DREAMM-7 (Table 1). Total IgG, not specific to IgG-type myeloma (Discussion). Enters uncentred on the logit; the printed odds ratio is per 3 g/L.",
      source_name = "Baseline IgG"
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
    logite0 <- 0.054; label("Logit of the probability with every covariate at zero (unitless)") # Supplementary Table 5 '>=CR' Intercept = 0.054 (RSE 413.1%)
    cov_immunoglobulin_g_logit <- -0.036; label("Log-odds change per unit of baseline IgG (1/(g/L))") # Supplementary Table 5 'Baseline IgG' = -0.036 per g/L (RSE 28.0%); OR 0.896 per 3 g/L

    # The source likelihood is Bernoulli with no residual error; this
    # placeholder only lets the nlmixr2 observation machinery accept the
    # model. Not from the source.
    addSd_prob_cr <- fixed(0.001); label("Placeholder additive residual SD on the probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_p <- logite0 +
      cov_immunoglobulin_g_logit * IMMUNOGLOBULIN_G
    prob_cr <- expit(logit_p)
    prob_cr ~ add(addSd_prob_cr)
  })
}
