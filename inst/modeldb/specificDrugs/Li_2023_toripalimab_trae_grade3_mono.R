Li_2023_toripalimab_trae_grade3_mono <- function() {
  description <- paste0(
    "Univariate binomial logistic-regression exposure-SAFETY model for the ",
    "probability of treatment-related grade >= 3 adverse events as a function ",
    "of average toripalimab serum concentration (CAV) in adults with advanced ",
    "solid tumors or lymphoma receiving toripalimab monotherapy across 12 ",
    "pooled clinical studies (Li 2023, n = 862, 217 patients with events, ",
    "incidence 25%). Published only as a fitted curve (Supplementary Figure ",
    "S2, middle panel); intercept and slope were recovered by digitising that ",
    "curve (R^2 = 0.99997). No PK layer and no ODE."
  )
  reference <- paste(
    "Li L, Qu J, Song M, Zhao Q, Yang Y, Tan X, Hu Y, Li J, Lin Y, Feng H,",
    "Yao S, Keegan P, Chen M. Flat dose regimen of toripalimab based on",
    "model-informed drug development approach. Front Pharmacol. 2023 Jan",
    "13;13:1069818 (eCollection 2022). doi:10.3389/fphar.2022.1069818.",
    "PMID: 36712659. PMCID: PMC9880172.",
    "Event counts from Supplementary Table S2; coefficients digitised from",
    "Supplementary Figure S2 (middle panel).",
    sep = " "
  )
  vignette <- "Li_2023_toripalimab"
  units <- list(
    time = "n/a (static landmark exposure-safety regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_trae_grade3 (probability of treatment-related grade >= 3 AE, 0-1; also logit_trae_grade3)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average serum toripalimab concentration (Cave) predicted from the companion PopPK model Li_2023_toripalimab. Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred; slope is per 1 ug/mL. Supplementary Figure S2 plots Cave from 0 to ~571 ug/mL.",
      source_name = "Cave"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 862L,
    n_studies = 12L,
    n_events = 217L,
    n_observations = "862 binary treatment-related grade >= 3 AE records (217 with AEs, 645 without AEs, incidence 0.25; Supplementary Table S2)",
    disease_state = "Advanced solid tumors and lymphoma across 12 pooled monotherapy studies (7 phase I, 1 phase Ib/II, 4 phase II)",
    dose_range = "0.3-10 mg/kg IV Q2W; 80-480 mg flat IV Q2W; 240 mg flat IV Q3W (monotherapy)",
    regions = "Predominantly China (11 studies) plus United States (TAB001-01)",
    notes = "Monotherapy safety exposure-response cohort (Discussion, Supplementary Table S2, Supplementary Figure S2)."
  )

  ini({
    # Li 2023 Supplementary Figure S2 (middle panel): fitted probability of
    # treatment-related grade >= 3 AEs vs Cave in pooled monotherapy. Digitised
    # by the maintainers from the Supplementary Figure S2 TIFF raster (240
    # pixel columns over Cave 0-570.6 ug/mL; linear logit regression
    # R^2 = 0.99997, max |residual| = 0.0067 logit).
    logit_ref   <- -0.8527;   label("Logit of treatment-related grade >= 3 AE probability at CAV = 0 in monotherapy (unitless)") # Supplementary Figure S2 middle panel, digitised; intercept -0.85273 (not printed)
    cov_cav_logit <- -0.002549; label("Log-odds of treatment-related grade >= 3 AE per 1 ug/mL increase in toripalimab CAV (1/(ug/mL))") # Supplementary Figure S2 middle panel, digitised; slope -0.002549 per ug/mL (not printed)

    addSd_prob_trae_grade3 <- fixed(0.001); label("Placeholder additive residual SD on typical-value event probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_trae_grade3 <- logit_ref + cov_cav_logit * CAV
    prob_trae_grade3 <- expit(logit_trae_grade3)
    prob_trae_grade3 ~ add(addSd_prob_trae_grade3)
  })
}
