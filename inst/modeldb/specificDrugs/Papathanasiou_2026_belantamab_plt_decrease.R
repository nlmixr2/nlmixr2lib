Papathanasiou_2026_belantamab_plt_decrease <- function() {
  description <- paste(
    "Logistic-regression exposure-response model for the probability",
    "of GRADE >=3 THROMBOCYTOPENIA (from laboratory platelet counts)",
    "in adults with relapsed/refractory multiple myeloma treated with",
    "belantamab mafodotin, bortezomib and dexamethasone; fitted to the",
    "pooled belantamab mafodotin + bortezomib + dexamethasone (BVd)",
    "arms of DREAMM-6 Arm B and DREAMM-7 (n = 349) (Papathanasiou",
    "2026). logit(prob_plt_decrease) = logite0 + cov_plt_logit * PLT. No",
    "exposure measure was retained. Supplementary Table 7 prints only",
    "the odds ratio (0.684 per 25 x 10^9/L); the slope is log(OR)/25.",
    "The intercept is NOT printed: it was back-solved from the",
    "logistic score equation over a lognormal reconstruction of the",
    "baseline platelet distribution (Table 1 mean 183, SD 69.9 x",
    "10^9/L); using the observed median 175 x 10^9/L instead moves it",
    "by 0.07 logit units. There is no PK layer: exposure, when",
    "present, is supplied as data (Cycle 1 post hoc exposures from the",
    "population PK model). No random effect; the Bernoulli likelihood",
    "has no residual error, so the output carries a fixed placeholder",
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
    concentration = "prob_plt_decrease (probability, 0-1)"
  )

  covariateData <- list(
    PLT = list(
      description = "Baseline platelet count",
      units = "10^9/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Mean 183 (SD 69.9), median 175 (range 45-620) x 10^9/L pooled (Table 1). Enters uncentred on the logit; the printed odds ratio is per 25 x 10^9/L (one thrombocytopenia grade).",
      source_name = "Baseline platelet count"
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
    logite0 <- 4.1262; label("Logit of the probability with every covariate at zero (unitless)") # back-solved: logistic score equation (mean fitted probability = 264/348 = 75.9%, Supplementary Table 6) over a lognormal baseline platelet distribution with the Table 1 mean 183 and SD 69.9 x 10^9/L; not printed
    cov_plt_logit <- log(0.684) / 25; label("Log-odds change per unit of baseline platelet count (1/(10^9/L))") # Supplementary Table 7 'Probability of occurrence of grade >=3 thrombocytopenia' baseline platelet count OR 0.684 (0.607, 0.763) per 25 x 10^9/L

    # The source likelihood is Bernoulli with no residual error; this
    # placeholder only lets the nlmixr2 observation machinery accept the
    # model. Not from the source.
    addSd_prob_plt_decrease <- fixed(0.001); label("Placeholder additive residual SD on the probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_p <- logite0 +
      cov_plt_logit * PLT
    prob_plt_decrease <- expit(logit_p)
    prob_plt_decrease ~ add(addSd_prob_plt_decrease)
  })
}
