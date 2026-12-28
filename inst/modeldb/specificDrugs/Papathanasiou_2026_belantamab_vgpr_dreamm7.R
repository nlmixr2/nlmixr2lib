Papathanasiou_2026_belantamab_vgpr_dreamm7 <- function() {
  description <- paste(
    "Logistic-regression exposure-response model for the probability",
    "of VERY GOOD PARTIAL RESPONSE OR BETTER (IMWG) in adults with",
    "relapsed/refractory multiple myeloma treated with belantamab",
    "mafodotin, bortezomib and dexamethasone; fitted to the BVd arm of",
    "DREAMM-7 (n = 242, 2.5 mg/kg Q3W) (Papathanasiou 2026).",
    "logit(prob_vgpr) = logite0 + cov_dis_emd_logit * DIS_EMD +",
    "cov_cav_logit * CAV. These are the coefficients of the paper's",
    "alternative model, which replaced the concentration at Day 21",
    "selected by the stepwise search with Cavg (Supplementary Table 5",
    "footnote). There is no PK layer: exposure, when present, is",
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
    concentration = "prob_vgpr (probability, 0-1)"
  )

  covariateData <- list(
    DIS_EMD = list(
      description = "Extramedullary disease at baseline (1 = present, 0 = absent)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "5.4% of the DREAMM-7 population (Table 1).",
      source_name = "Extramedullary disease"
    ),
    CAV = list(
      description = "Cycle 1 average belantamab mafodotin (antibody-drug conjugate) plasma concentration over the first 21 days after the first dose, from individual post hoc PK estimates",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Derived in the source from the individual post hoc estimates of the DREAMM-6 Arm B and DREAMM-7 population PK analyses (Papathanasiou_2025_belantamab). Figure 1 quartile medians 6.1 / 7.63 / 9.11 / 11.3 ug/mL (range 2.98-15.7); typical values 7.8318 ug/mL at 2.5 mg/kg and 5.9522 ug/mL at 1.9 mg/kg (Table 2 footnote). The printed odds or hazard ratio is per 2 ug/mL (Supplementary Methods, Deltas). Enters uncentred on the logit.",
      source_name = "Cavg over 21 days post-dose"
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
    logite0 <- -1.5; label("Logit of the probability with every covariate at zero (unitless)") # Supplementary Table 5 '>=VGPR*' Intercept = -1.500 (RSE 42.7%)
    cov_dis_emd_logit <- -2.31; label("Log-odds shift for extramedullary disease (unitless)") # Supplementary Table 5 'Extramedullary disease' = -2.310 (RSE 34.2%); OR 0.0992
    cov_cav_logit <- 0.285; label("Log-odds change per unit of Cycle 1 belantamab mafodotin Cavg (1/(ug/mL))") # Supplementary Table 5 'Cavg over 21 days post-dose' = 0.285 per ug/mL (RSE 27.8%); OR 1.77 per 2 ug/mL

    # The source likelihood is Bernoulli with no residual error; this
    # placeholder only lets the nlmixr2 observation machinery accept the
    # model. Not from the source.
    addSd_prob_vgpr <- fixed(0.001); label("Placeholder additive residual SD on the probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_p <- logite0 +
      cov_dis_emd_logit * DIS_EMD +
      cov_cav_logit * CAV
    prob_vgpr <- expit(logit_p)
    prob_vgpr ~ add(addSd_prob_vgpr)
  })
}
