Konishi_2026_ustekinumab_pasicfb_w12 <- function() {
  description <- paste(
    "Linear-regression exposure-response model for the percent change from",
    "baseline in the Psoriasis Area and Severity Index (PASI) at Week 12 as a",
    "linear function of the serum Cmax of DMB-3115 or its originator",
    "ustekinumab (Stelara), pooled, in adults with moderate-to-severe chronic",
    "plaque psoriasis given 45 mg (<= 100 kg) or 90 mg (> 100 kg) SC at",
    "Weeks 0 and 4 (Konishi 2026; DMB-3115-2 phase 3 study, n = 581). The",
    "slope -0.00015 percentage points per ng/mL is published and not",
    "significant (P = 0.624, R2 = 0.00041). The intercept is NOT published:",
    "it was digitised from the fitted line of Figure 1. The residual SD is",
    "back-calculated from the printed slope standard error and R2. No PK",
    "layer: CMAX is a data column.",
    sep = " "
  )
  reference <- paste(
    "Konishi H, Shindo T, Ishiwata K, Morita J. Association Between Efficacy",
    "and Pharmacokinetics of DMB-3115 and its Originator Ustekinumab in",
    "Patients with Chronic Plaque Psoriasis: An Exposure-Response Analysis.",
    "Adv Ther. 2026;43(11):5523-5534. doi:10.1007/s12325-026-03756-4.",
    "Slope, standard error and R2 from the Results (Regression Analysis);",
    "intercept digitised from Figure 1 (upper panel).",
    sep = " "
  )
  vignette <- "Konishi_2026_ustekinumab"
  units <- list(
    time = "n/a (static landmark exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX covariate column)",
    concentration = "pasicfb (percent change from baseline in PASI at Week 12, %; negative = improvement)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Individual maximum serum concentration of DMB-3115 or ustekinumab in the DMB-3115-2 study.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL serum concentration measured by electrochemiluminescence immunoassay; an OBSERVED (sampled) Cmax, not a model prediction, pooled across the DMB-3115 and Stelara arms. The paper does not state the interval over which it was taken; the regimen through Week 12 was 45 mg (<= 100 kg) or 90 mg (> 100 kg) SC at Weeks 0 and 4. Observed range 498.3-11,953 ng/mL. Enters LINEARLY and UNCENTRED.",
      source_name = "Cmax"
    )
  )

  paper_specific_parameters <- c("pasicfb_int")

  population <- list(
    species = "human",
    n_subjects = 581L,
    n_studies = 1L,
    n_observations = "581 Week-12 percent changes, one per participant",
    age_range = "18-75 years",
    age_median = "45 years",
    weight_range = "44.5-139.5 kg",
    weight_median = "88.0 kg",
    sex_female_pct = 30.6,
    race_ethnicity = "Mainly white (DMB-3115-2 study; Table 2 counts 3 of 295 Asian among the DMB-3115 arm)",
    disease_state = "Moderate-to-severe chronic plaque psoriasis; baseline PASI mean (SD) 21.4 (8.1), median 18.9 (range 12.0-65.4).",
    dose_range = "DMB-3115 or Stelara 45 mg SC (body weight <= 100 kg) or 90 mg SC (> 100 kg) at Weeks 0 and 4 (the regimen through Week 12).",
    notes = "Intention-to-treat participants of DMB-3115-2 with evaluable Cmax and PASI data (Table 1): DMB-3115 n = 289, Stelara n = 292. Participants without PASI-50 by Week 12 discontinued."
  )

  paper_specific_compartments <- c("pasicfb")

  ini({
    # pasicfb = intercept + slope * Cmax (Methods: linear regression with
    # Cmax as the only explanatory variable). Digitised by the maintainers
    # from Figure 1 (upper panel): with the slope free the line gives
    # -1.53e-4 per ng/mL (printed -0.00015), and with the slope held at the
    # printed value the intercept is -85.6 (residual SD 0.02 points).
    pasicfb_int <- -85.6; label("Percent change from baseline in PASI at Week 12 at Cmax = 0 (%)") # figure-derived: digitised from Figure 1 upper panel with the slope held at the printed value; not printed in the paper
    cov_cmax_pasicfb <- -0.00015; label("Slope of the Week-12 percent change in PASI per ng/mL of Cmax (%/(ng/mL))") # Results, Regression Analysis: slope -0.00015 (SE 0.00031), P = 0.624, R2 = 0.00041

    # The residual SD is not printed. SE(slope) = s / (sqrt(n - 1) * SD(Cmax))
    # with n = 581 and SD(Cmax) = 1871 ng/mL (pooled from the responder /
    # non-responder means and SDs) gives s = 13.97; R2 = slope^2 * var(Cmax) /
    # var(y) gives 13.87. Both agree.
    addSd_pasicfb <- 13.9; label("Residual SD of the Week-12 percent change in PASI (%)") # back-calculated from the Results slope SE 0.00031 and R2 0.00041; not printed in the paper
  })

  model({
    pasicfb <- pasicfb_int + cov_cmax_pasicfb * CMAX
    pasicfb ~ add(addSd_pasicfb)
  })
}
