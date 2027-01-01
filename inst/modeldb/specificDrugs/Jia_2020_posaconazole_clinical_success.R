Jia_2020_posaconazole_clinical_success <- function() {
  description <- paste0(
    "Static landmark logistic exposure-response model for successful ",
    "treatment of proven or probable invasive fungal infection with ",
    "posaconazole oral suspension in Chinese adults with hematological ",
    "disorders (Jia 2020, treatment analysis set of 27 patients, 21 ",
    "successes). The probability of success is ",
    "expit(logit_ref + cov_ctrough_logit * CTROUGH), the paper's Eq. 1-2 ",
    "with an untransformed steady-state posaconazole trough in ug/mL. ",
    "There is no PK layer and no ODE: the trough is supplied as the ",
    "CTROUGH data column. The paper prints the equation but not the two ",
    "fitted coefficients; they were digitised from the treatment curve of ",
    "Figure 4 with the curve constrained through the printed probability ",
    "of 80.5% at a trough of 1.0 ug/mL. Fitted separately from the ",
    "prophylaxis sibling Jia_2020_posaconazole_prophylaxis_success."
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
    concentration = "CTROUGH in ug/mL; prob_clinical_success is a probability (0-1)"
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
        "contributed a mean of 2.7 samples each; the Table 2 heading calls ",
        "the regressor the 'steady-state average plasma concentration', ",
        "which suggests the per-patient mean of the measured troughs, but ",
        "the paper does not state how repeated troughs were reduced to one ",
        "value per patient. Observed treatment-group troughs: median 0.94 ",
        "(range 0.15-2.87) ug/mL over 95 samples (Table 1)."
      ),
      source_name = "Cmin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 27L,
    n_studies = 1L,
    n_observations = "27 binary outcome records, one per patient (landmark analysis at end of posaconazole treatment)",
    age_range = "Treatment group of 35: median 49 years (range 17-81; Table 1, although Methods states adults >= 18 years were enrolled)",
    sex_female_pct = 25.7,
    race_ethnicity = "Chinese (single centre)",
    disease_state = paste0(
      "Hematological disorders with proven or probable invasive fungal ",
      "infection treated with posaconazole. Treatment group (n = 35, ",
      "Table 1): acute myeloid leukaemia 8, acute lymphoblastic leukaemia ",
      "8, myelodysplastic syndrome 4, non-Hodgkin lymphoma 2, ",
      "hemophagocytic syndrome 2, aplastic anaemia 1, other 5."
    ),
    dose_range = "Posaconazole oral suspension; starting dose 800 mg/day in 22 of the 35 treatment patients",
    regions = "China (The First Affiliated Hospital of Zhengzhou University); June 2018 to December 2019",
    notes = paste0(
      "Retrospective observational TDM study. The sex percentage is that ",
      "of the 35-patient treatment group (26 male); the sex split of the ",
      "27-patient efficacy analysis set is not reported. Eight of the 35 ",
      "were excluded from the efficacy analysis for less than two weeks of ",
      "posaconazole. Success definition (Methods, Diagnostic Criteria), ",
      "assessed at the end of posaconazole treatment: partial improvement ",
      "or improvement of clinically significant signs and symptoms, ",
      "improvement or resolution of radiological signs of infection, and ",
      "evidence of microbiological cure; otherwise clinical failure. 21 of ",
      "27 (77.8%) succeeded."
    )
  )

  ini({
    # Jia 2020 Methods, Data and Statistical Analysis, Eq. 1-2:
    #   lambda_i = theta1 + theta2 * exposure,  p_i = 1 / (1 + exp(-lambda_i))
    # with exposure the untransformed posaconazole Cmin in ug/mL. The paper
    # does not print theta1 or theta2. The Discussion does print one model
    # prediction: 'this Cmin [1.0 ug/mL] was associated with a probability
    # of successful response of 80.5%'. The treatment (orange) curve of
    # Figure 4 was traced in every pixel column between Cmin 0.1 and
    # 1.5 ug/mL (134 columns) and Eq. 1-2 fitted by least squares with
    # theta1 = logit(0.805) - theta2 so that the printed prediction holds
    # exactly (RMSE 0.009 on the probability scale; the unconstrained fit
    # gives theta1 = -2.29, theta2 = 3.68 and p(1.0) = 0.800).
    logit_ref <- -2.31; label("Logit of successful treatment at a posaconazole trough of 0 ug/mL (unitless)")  # theta1 of Eq. 1; digitised from Figure 4 (treatment curve) constrained through Discussion 'probability of successful response of 80.5%' at 1.0 ug/mL; not printed
    cov_ctrough_logit <- 3.73; label("Log-odds of successful treatment per 1 ug/mL increase in posaconazole trough (1/(ug/mL))")  # theta2 of Eq. 1; digitised from Figure 4 (treatment curve); not printed

    # The source likelihood is Bernoulli, so there is no residual error to
    # transcribe; placeholder as in Komatsu_2016_penicillinG_clinical_success.
    addSd_prob_clinical_success <- fixed(0.001); label("Placeholder additive residual SD on the typical-value treatment-success probability; the source likelihood is Bernoulli; no source residual (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor on the untransformed, uncentred trough (Eq. 1).
    logit_clinical_success <- logit_ref + cov_ctrough_logit * CTROUGH
    prob_clinical_success <- expit(logit_clinical_success)

    # Deterministic probability of a successful treatment outcome. Sample
    # outcomes downstream with rbinom(n, 1, prob_clinical_success).
    prob_clinical_success ~ add(addSd_prob_clinical_success)
  })
}
