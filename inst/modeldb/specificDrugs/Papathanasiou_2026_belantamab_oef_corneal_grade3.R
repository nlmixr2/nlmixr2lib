Papathanasiou_2026_belantamab_oef_corneal_grade3 <- function() {
  description <- paste(
    "Logistic-regression exposure-response model for the probability",
    "of a GRADE >=3 CORNEAL EXAM FINDING on the KVA scale in adults",
    "with relapsed/refractory multiple myeloma treated with belantamab",
    "mafodotin, bortezomib and dexamethasone; fitted to the pooled",
    "belantamab mafodotin + bortezomib + dexamethasone (BVd) arms of",
    "DREAMM-6 Arm B and DREAMM-7 (n = 349) (Papathanasiou 2026).",
    "logit(prob_oef_corneal_grade3) = logite0 + cov_cav_logit * CAV.",
    "Supplementary Table 7 prints only the odds ratio for this",
    "endpoint ( 1.78 per 2 ug/mL of Cavg); the slope is log(OR)/2. The",
    "intercept is NOT printed: it was back-solved from the logistic",
    "score equation (the mean fitted probability of a",
    "maximum-likelihood logistic fit equals the observed incidence)",
    "over a 349-patient reconstruction of the Cavg distribution from",
    "the Figure 1 quartile medians and ranges. The same procedure",
    "applied to the grade >=3 OEF endpoint lands 0.019 logit units",
    "from the intercept implied by Table 2. Cmax was the strongest",
    "exposure in the univariate screen; Supplementary Table 7 lists",
    "Cavg as the final-model exposure. There is no PK layer: exposure,",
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
    concentration = "prob_oef_corneal_grade3 (probability, 0-1)"
  )

  covariateData <- list(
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
    logite0 <- -1.3645; label("Logit of the probability with every covariate at zero (unitless)") # back-solved: the logistic score equation (mean fitted probability = observed incidence, 254/349 = 72.8% in Supplementary Table 6) over the Figure 1 Cavg reconstruction; not printed
    cov_cav_logit <- log(1.78) / 2; label("Log-odds change per unit of Cycle 1 belantamab mafodotin Cavg (1/(ug/mL))") # Supplementary Table 7 'Probability of grade >=3 corneal exam finding (KVA scale)' Cavg OR 1.78 (1.4, 2.29) per 2 ug/mL

    # The source likelihood is Bernoulli with no residual error; this
    # placeholder only lets the nlmixr2 observation machinery accept the
    # model. Not from the source.
    addSd_prob_oef_corneal_grade3 <- fixed(0.001); label("Placeholder additive residual SD on the probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_p <- logite0 +
      cov_cav_logit * CAV
    prob_oef_corneal_grade3 <- expit(logit_p)
    prob_oef_corneal_grade3 ~ add(addSd_prob_oef_corneal_grade3)
  })
}
