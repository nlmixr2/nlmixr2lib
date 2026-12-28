Konishi_2026_ustekinumab_pasi75_w12 <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-response model for the probability",
    "of PASI-75 (at least 75% improvement from baseline in the Psoriasis Area",
    "and Severity Index) at Week 12 as a linear function of the serum Cmax of",
    "DMB-3115 or its originator ustekinumab (Stelara), pooled, in adults with",
    "moderate-to-severe chronic plaque psoriasis given 45 mg (<= 100 kg) or",
    "90 mg (> 100 kg) SC at Weeks 0 and 4 (Konishi 2026; DMB-3115-2 phase 3",
    "study, n = 581). The Cmax odds ratio 1.000071 per ng/mL is published and",
    "not significant (P = 0.232). The intercept is NOT published: it was",
    "digitised from the fitted curve of Figure 2 and agrees with the value",
    "implied by the 465 of 581 responders. No PK layer: CMAX is a data",
    "column. No covariates, random effect or residual error are estimated.",
    sep = " "
  )
  reference <- paste(
    "Konishi H, Shindo T, Ishiwata K, Morita J. Association Between Efficacy",
    "and Pharmacokinetics of DMB-3115 and its Originator Ustekinumab in",
    "Patients with Chronic Plaque Psoriasis: An Exposure-Response Analysis.",
    "Adv Ther. 2026;43(11):5523-5534. doi:10.1007/s12325-026-03756-4.",
    "Odds ratio from the Results (Regression Analysis); intercept digitised",
    "from Figure 2 (upper panel).",
    sep = " "
  )
  vignette <- "Konishi_2026_ustekinumab"
  units <- list(
    time = "n/a (static landmark exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX covariate column)",
    concentration = "prob_pasi75 (probability of PASI-75 at Week 12, 0-1; also logit_pasi75)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Individual maximum serum concentration of DMB-3115 or ustekinumab in the DMB-3115-2 study.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL serum concentration measured by electrochemiluminescence immunoassay; an OBSERVED (sampled) Cmax, not a model prediction, pooled across the DMB-3115 and Stelara arms. The paper does not state the interval over which it was taken; the regimen through Week 12 was 45 mg (<= 100 kg) or 90 mg (> 100 kg) SC at Weeks 0 and 4. Observed range 498.3-11,953 ng/mL; mean (SD) 3104 (1836) ng/mL in responders and 2871 (2005) ng/mL in non-responders. Enters LINEARLY and UNCENTRED.",
      source_name = "Cmax"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 581L,
    n_studies = 1L,
    n_events = 465L,
    n_observations = "581 binary records, one per participant",
    age_range = "18-75 years",
    age_median = "45 years",
    weight_range = "44.5-139.5 kg",
    weight_median = "88.0 kg",
    sex_female_pct = 30.6,
    race_ethnicity = "Mainly white (DMB-3115-2 study; Table 2 counts 3 of 295 Asian among the DMB-3115 arm)",
    disease_state = "Moderate-to-severe chronic plaque psoriasis; baseline PASI mean (SD) 21.4 (8.1), median 18.9 (range 12.0-65.4).",
    dose_range = "DMB-3115 or Stelara 45 mg SC (body weight <= 100 kg) or 90 mg SC (> 100 kg) at Weeks 0 and 4 (the regimen through Week 12).",
    notes = "Intention-to-treat participants of DMB-3115-2 with evaluable Cmax and PASI data (Table 1): DMB-3115 n = 289, Stelara n = 292. PASI-75 at Week 12 in 465 of 581 (80.0%). Participants without PASI-50 by Week 12 discontinued."
  )

  ini({
    # logit(P) = intercept + slope * Cmax (Methods: logistic regression with
    # Cmax as the only explanatory variable). Digitised by the maintainers
    # from Figure 2 (upper panel): with the slope free the curve gives
    # 6.94e-5 per ng/mL (printed log(1.000071) = 7.10e-5), and with the
    # slope held at the printed value the intercept is 1.175 (logit residual
    # SD 0.007). The logistic-regression score equation (mean fitted
    # probability = 465/581) gives 1.171-1.177 from the printed Cmax means.
    logit_ref <- 1.175; label("Logit of the probability of PASI-75 at Week 12 at Cmax = 0 (unitless)") # figure-derived: digitised from Figure 2 upper panel with the slope held at the printed value; not printed in the paper
    cov_cmax_logit <- log(1.000071); label("Log-odds of PASI-75 at Week 12 per ng/mL of Cmax (1/(ng/mL))") # Results, Regression Analysis: odds ratio 1.000071 (95% CI 0.999959-1.000194), P = 0.232

    # Bernoulli likelihood in the source; the additive residual below is a
    # placeholder so rxode2 has an error model to attach to the probability.
    addSd_prob_pasi75 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_pasi75 <- logit_ref + cov_cmax_logit * CMAX
    prob_pasi75 <- expit(logit_pasi75)
    prob_pasi75 ~ add(addSd_prob_pasi75)
  })
}
