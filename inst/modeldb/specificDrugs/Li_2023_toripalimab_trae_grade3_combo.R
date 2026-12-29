Li_2023_toripalimab_trae_grade3_combo <- function() {
  description <- paste0(
    "Univariate binomial logistic-regression exposure-SAFETY model for the ",
    "probability of treatment-related grade >= 3 adverse events as a function ",
    "of average toripalimab serum concentration (CAV) in adults with ",
    "recurrent or metastatic nasopharyngeal carcinoma receiving toripalimab ",
    "240 mg IV Q3W plus gemcitabine and cisplatin in the phase III JUPITER-02 ",
    "study (Li 2023, n = 152, 103 patients with events, incidence 68%). ",
    "Published only as a fitted curve (Figure 3B); intercept and slope were ",
    "recovered by digitising that curve (R^2 = 0.99985). No PK layer and no ODE."
  )
  reference <- paste(
    "Li L, Qu J, Song M, Zhao Q, Yang Y, Tan X, Hu Y, Li J, Lin Y, Feng H,",
    "Yao S, Keegan P, Chen M. Flat dose regimen of toripalimab based on",
    "model-informed drug development approach. Front Pharmacol. 2023 Jan",
    "13;13:1069818 (eCollection 2022). doi:10.3389/fphar.2022.1069818.",
    "PMID: 36712659. PMCID: PMC9880172.",
    "Event counts from Table 3; coefficients digitised from Figure 3B.",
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
      notes = "Enters linearly and uncentred; slope is per 1 ug/mL. Figure 3B plots Cave from 0 to ~190 ug/mL (digitised over 0.7-132.2 ug/mL where 0.02 < p < 0.98).",
      source_name = "Cave"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 152L,
    n_studies = 1L,
    n_events = 103L,
    n_observations = "152 binary treatment-related grade >= 3 AE records (103 with AEs, 49 without AEs, incidence 0.68; Table 3)",
    disease_state = "Recurrent or metastatic nasopharyngeal carcinoma (JUPITER-02, NCT03581786)",
    dose_range = "Toripalimab 240 mg IV Q3W in combination with gemcitabine and cisplatin",
    regions = "Asia (multicenter phase III study JUPITER-02)",
    notes = "Safety exposure-response cohort of JUPITER-02 (Table 3, Figure 3B)."
  )

  ini({
    # Li 2023 Figure 3B: fitted probability of treatment-related grade >= 3 AEs
    # vs Cave in JUPITER-02 combination therapy. Digitised by the maintainers
    # from the Figure 3B raster (201 pixel columns over Cave 0.7-132.2 ug/mL
    # where 0.02 < p < 0.98; linear logit regression R^2 = 0.99985,
    # max |residual| = 0.085 logit).
    logit_ref   <- 3.725;    label("Logit of treatment-related grade >= 3 AE probability at CAV = 0 in combination therapy (unitless)") # Figure 3B fitted curve, digitised; intercept 3.72482 (not printed)
    cov_cav_logit <- -0.05748; label("Log-odds of treatment-related grade >= 3 AE per 1 ug/mL increase in toripalimab CAV (1/(ug/mL))") # Figure 3B fitted curve, digitised; slope -0.057475 per ug/mL (not printed)

    addSd_prob_trae_grade3 <- fixed(0.001); label("Placeholder additive residual SD on typical-value event probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_trae_grade3 <- logit_ref + cov_cav_logit * CAV
    prob_trae_grade3 <- expit(logit_trae_grade3)
    prob_trae_grade3 ~ add(addSd_prob_trae_grade3)
  })
}
