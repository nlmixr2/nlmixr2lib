Jia_2020_posaconazole_prophylaxis_success <- function() {
  description <- paste0(
    "Static landmark logistic exposure-response model for successful ",
    "antifungal prophylaxis (no proven or probable breakthrough invasive ",
    "fungal infection) with posaconazole oral suspension in Chinese adults ",
    "with hematological disorders (Jia 2020, prophylaxis analysis set of ",
    "36 patients, 30 successes). The probability of success is ",
    "expit(logit_ref + cov_ctrough_logit * CTROUGH), the paper's Eq. 1-2 ",
    "with an untransformed steady-state posaconazole trough in ug/mL. ",
    "There is no PK layer and no ODE: the trough is supplied as the ",
    "CTROUGH data column. The paper prints the equation but not the two ",
    "fitted coefficients; they were digitised from the prophylaxis curve ",
    "of Figure 4 and reproduce the printed result that a trough of ",
    "0.76 ug/mL gives a probability of success above 80%. Fitted ",
    "separately from the treatment-response sibling ",
    "Jia_2020_posaconazole_clinical_success."
  )
  reference <- paste(
    "Jia MM, Zhang QW, Qin ZF, Lu RQ, Tian XK, Yang J, Zhang XJ.",
    "Deciphering the Relationship Between the Trough Concentration of",
    "Posaconazole and Its Efficacy and Safety in Chinese Patients With",
    "Hematological Disorders.",
    "Front Pharmacol. 2020;11:575463.",
    "doi:10.3389/fphar.2020.575463. PMCID PMC7586309.",
    sep = " "
  )
  vignette <- "Jia_2020_posaconazole"

  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "CTROUGH in ug/mL; prob_prophylaxis_success is a probability (0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Steady-state trough (pre-dose) plasma posaconazole concentration. TOTAL, not unbound.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Jia 2020 writes this quantity 'Cmin' (trough plasma concentration). ",
        "(a) TOTAL concentration: UPLC-MS/MS on plasma after protein ",
        "precipitation (Methods, Measurement of PCZ Plasma Concentration). ",
        "(b) Landmark: steady state, defined as at least 7 days of dosing; ",
        "samples were routine therapeutic drug monitoring troughs. ",
        "(c) Derivation: MEASURED troughs, not model predictions. Patients ",
        "contributed a mean of 4.2 samples each; the Table 2 heading calls ",
        "the regressor the 'steady-state average plasma concentration', ",
        "which suggests the per-patient mean of the measured troughs, but ",
        "the paper does not state how repeated troughs were reduced to one ",
        "value per patient. Observed prophylaxis-group troughs: median 1.11 ",
        "(range 0.10-5.78) ug/mL over 190 samples (Table 1)."
      ),
      source_name = "Cmin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 36L,
    n_studies = 1L,
    n_observations = "36 binary outcome records, one per patient (landmark analysis)",
    age_range = "Prophylaxis group of 46: median 34 years (range 16-79; Table 1, although Methods states adults >= 18 years were enrolled)",
    sex_female_pct = 43.5,
    race_ethnicity = "Chinese (single centre)",
    disease_state = paste0(
      "Hematological disorders receiving posaconazole prophylaxis against ",
      "invasive fungal infection. Prophylaxis group (n = 46, Table 1): ",
      "acute myeloid leukaemia 14, acute lymphoblastic leukaemia 11, ",
      "non-Hodgkin lymphoma 6, myelodysplastic syndrome 5, aplastic ",
      "anaemia 4, hemophagocytic syndrome 4, other 8."
    ),
    dose_range = "Posaconazole oral suspension; starting dose 600 mg/day in 22 and 800 mg/day in 20 of the 46 prophylaxis patients",
    regions = "China (The First Affiliated Hospital of Zhengzhou University); June 2018 to December 2019",
    notes = paste0(
      "Retrospective observational TDM study. The sex percentage is that ",
      "of the 46-patient prophylaxis group (26 male); the sex split of the ",
      "36-patient efficacy analysis set is not reported. Ten of the 46 ",
      "were excluded from the efficacy analysis for less than two weeks of ",
      "posaconazole. Success definition (Methods, Diagnostic Criteria): ",
      "'Patients receiving PCZ prophylaxis without breakthrough infection ",
      "were considered to have successful therapy'; 6 of 36 (16.7%) ",
      "developed proven or probable breakthrough invasive fungal ",
      "infection."
    )
  )

  ini({
    # Jia 2020 Methods, Data and Statistical Analysis, Eq. 1-2:
    #   lambda_i = theta1 + theta2 * exposure,  p_i = 1 / (1 + exp(-lambda_i))
    # with exposure the untransformed posaconazole Cmin in ug/mL. The paper
    # does not print theta1 or theta2. Both were digitised from the
    # prophylaxis (blue) curve of Figure 4: the curve centre was traced in
    # every pixel column between Cmin 0.1 and 1.25 ug/mL (109 columns) and
    # Eq. 1-2 fitted by least squares (RMSE 0.005 on the probability
    # scale). Answer key: Results, 'PCZ Cmin values of 0.76 ug/mL was
    # associated with a >80% probability of successful response'; these
    # values give p(0.76) = 0.808 and an 80% crossing at 0.74 ug/mL.
    logit_ref <- -0.64; label("Logit of successful prophylaxis at a posaconazole trough of 0 ug/mL (unitless)")  # theta1 of Eq. 1; digitised from Figure 4 (prophylaxis curve), not printed
    cov_ctrough_logit <- 2.73; label("Log-odds of successful prophylaxis per 1 ug/mL increase in posaconazole trough (1/(ug/mL))")  # theta2 of Eq. 1; digitised from Figure 4 (prophylaxis curve), not printed

    # The source likelihood is Bernoulli, so there is no residual error to
    # transcribe. rxode2 requires an observation declaration, so the
    # deterministic probability carries a tiny placeholder additive residual,
    # as in Komatsu_2016_penicillinG_clinical_success.
    addSd_prob_prophylaxis_success <- fixed(0.001); label("Placeholder additive residual SD on the typical-value prophylaxis-success probability; the source likelihood is Bernoulli; no source residual (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor on the untransformed, uncentred trough (Eq. 1).
    logit_prophylaxis_success <- logit_ref + cov_ctrough_logit * CTROUGH
    prob_prophylaxis_success <- expit(logit_prophylaxis_success)

    # Deterministic probability of prophylaxis without breakthrough
    # invasive fungal infection. Sample outcomes downstream with
    # rbinom(n, 1, prob_prophylaxis_success).
    prob_prophylaxis_success ~ add(addSd_prob_prophylaxis_success)
  })
}
