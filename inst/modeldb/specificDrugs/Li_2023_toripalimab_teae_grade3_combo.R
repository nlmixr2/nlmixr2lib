Li_2023_toripalimab_teae_grade3_combo <- function() {
  description <- paste0(
    "Univariate binomial logistic-regression exposure-SAFETY model for the ",
    "probability of any grade >= 3 adverse event as a function of average ",
    "toripalimab serum concentration (CAV) in adults with recurrent or ",
    "metastatic nasopharyngeal carcinoma receiving toripalimab 240 mg IV Q3W ",
    "plus gemcitabine and cisplatin in the phase III JUPITER-02 study ",
    "(Li 2023, n = 152, 118 patients with events, incidence 78%). The slope ",
    "is negative (no increase in risk with increasing exposure; discussed by ",
    "the authors as reflecting longer treatment duration and accumulation in ",
    "patients without early toxicity or progression). Published only as a ",
    "fitted curve (Figure 3A); intercept and slope were recovered by ",
    "digitising that curve (R^2 = 0.99993). No PK layer and no ODE."
  )
  reference <- paste(
    "Li L, Qu J, Song M, Zhao Q, Yang Y, Tan X, Hu Y, Li J, Lin Y, Feng H,",
    "Yao S, Keegan P, Chen M. Flat dose regimen of toripalimab based on",
    "model-informed drug development approach. Front Pharmacol. 2023 Jan",
    "13;13:1069818 (eCollection 2022). doi:10.3389/fphar.2022.1069818.",
    "PMID: 36712659. PMCID: PMC9880172.",
    "Event counts from Table 3; coefficients digitised from Figure 3A.",
    sep = " "
  )
  vignette <- "Li_2023_toripalimab"
  units <- list(
    time = "n/a (static landmark exposure-safety regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_teae_grade3 (probability of any grade >= 3 adverse event, 0-1; also logit_teae_grade3)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average serum toripalimab concentration (Cave) predicted from the companion PopPK model Li_2023_toripalimab. Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred; slope is per 1 ug/mL. Figure 3A plots Cave from 0 to ~136 ug/mL (observed JUPITER-02 exposure range ~9.9-110 ug/mL per Discussion).",
      source_name = "Cave"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 152L,
    n_studies = 1L,
    n_events = 118L,
    n_observations = "152 binary grade >= 3 AE records (118 with AEs, 34 without AEs, incidence 0.78; Table 3)",
    disease_state = "Recurrent or metastatic nasopharyngeal carcinoma (JUPITER-02, NCT03581786)",
    dose_range = "Toripalimab 240 mg IV Q3W in combination with gemcitabine and cisplatin",
    regions = "Asia (multicenter phase III study JUPITER-02)",
    notes = "Safety exposure-response cohort of JUPITER-02 (Table 3, Figure 3A)."
  )

  ini({
    # Li 2023 Figure 3A: fitted probability of grade >= 3 AEs vs Cave in
    # JUPITER-02 combination therapy. Neither coefficient is printed. Digitised
    # by the maintainers from the Figure 3A raster (291 pixel columns over
    # Cave 0.5-136.0 ug/mL; linear logit regression R^2 = 0.99993,
    # max |residual| = 0.055 logit).
    logit_ref   <- 3.576;    label("Logit of grade >= 3 AE probability at CAV = 0 in combination therapy (unitless)") # Figure 3A fitted curve, digitised; intercept 3.57603 (not printed)
    cov_cav_logit <- -0.03770; label("Log-odds of grade >= 3 AE per 1 ug/mL increase in toripalimab CAV (1/(ug/mL))") # Figure 3A fitted curve, digitised; slope -0.037695 per ug/mL (not printed)

    addSd_prob_teae_grade3 <- fixed(0.001); label("Placeholder additive residual SD on typical-value event probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_teae_grade3 <- logit_ref + cov_cav_logit * CAV
    prob_teae_grade3 <- expit(logit_teae_grade3)
    prob_teae_grade3 ~ add(addSd_prob_teae_grade3)
  })
}
