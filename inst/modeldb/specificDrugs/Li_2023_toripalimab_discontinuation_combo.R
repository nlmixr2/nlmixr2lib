Li_2023_toripalimab_discontinuation_combo <- function() {
  description <- paste0(
    "Univariate binomial logistic-regression exposure-SAFETY model for the ",
    "probability of adverse events leading to study drug discontinuation as a ",
    "function of average toripalimab serum concentration (CAV) in adults with ",
    "recurrent or metastatic nasopharyngeal carcinoma receiving toripalimab ",
    "240 mg IV Q3W plus gemcitabine and cisplatin in the phase III JUPITER-02 ",
    "study (Li 2023, n = 152, 81 patients with events, incidence 53%). ",
    "Published only as a fitted curve (Figure 3C); intercept and slope were ",
    "recovered by digitising that curve (R^2 = 0.99990). No PK layer and no ODE."
  )
  reference <- paste(
    "Li L, Qu J, Song M, Zhao Q, Yang Y, Tan X, Hu Y, Li J, Lin Y, Feng H,",
    "Yao S, Keegan P, Chen M. Flat dose regimen of toripalimab based on",
    "model-informed drug development approach. Front Pharmacol. 2023 Jan",
    "13;13:1069818 (eCollection 2022). doi:10.3389/fphar.2022.1069818.",
    "PMID: 36712659. PMCID: PMC9880172.",
    "Event counts from Table 3; coefficients digitised from Figure 3C.",
    sep = " "
  )
  vignette <- "Li_2023_toripalimab"
  units <- list(
    time = "n/a (static landmark exposure-safety regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_treatment_discontinuation (probability of AE leading to study drug discontinuation, 0-1; also logit_discontinuation)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average serum toripalimab concentration (Cave) predicted from the companion PopPK model Li_2023_toripalimab. Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred; slope is per 1 ug/mL. Figure 3C plots Cave from 0 to ~135.5 ug/mL.",
      source_name = "Cave"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 152L,
    n_studies = 1L,
    n_events = 81L,
    n_observations = "152 binary AE-leading-to-discontinuation records (81 with AEs, 71 without AEs, incidence 0.53; Table 3)",
    disease_state = "Recurrent or metastatic nasopharyngeal carcinoma (JUPITER-02, NCT03581786)",
    dose_range = "Toripalimab 240 mg IV Q3W in combination with gemcitabine and cisplatin",
    regions = "Asia (multicenter phase III study JUPITER-02)",
    notes = "Safety exposure-response cohort of JUPITER-02 (Table 3, Figure 3C)."
  )

  ini({
    # Li 2023 Figure 3C: fitted probability of AEs leading to study drug
    # discontinuation vs Cave in JUPITER-02 combination therapy. Digitised by
    # the maintainers from the Figure 3C raster (291 pixel columns over Cave
    # 0.0-135.5 ug/mL; linear logit regression R^2 = 0.99990,
    # max |residual| = 0.049 logit).
    logit_ref   <- 1.929;    label("Logit of AE-discontinuation probability at CAV = 0 in combination therapy (unitless)") # Figure 3C fitted curve, digitised; intercept 1.92903 (not printed)
    cov_cav_logit <- -0.04135; label("Log-odds of AE discontinuation per 1 ug/mL increase in toripalimab CAV (1/(ug/mL))") # Figure 3C fitted curve, digitised; slope -0.041345 per ug/mL (not printed)

    addSd_prob_treatment_discontinuation <- fixed(0.001); label("Placeholder additive residual SD on typical-value event probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_discontinuation <- logit_ref + cov_cav_logit * CAV
    prob_treatment_discontinuation <- expit(logit_discontinuation)
    prob_treatment_discontinuation ~ add(addSd_prob_treatment_discontinuation)
  })
}
