Koomen_2020_dapagliflozin_fpg <- function() {
  description <- paste(
    "Exposure-response (PD-only) model for fasting plasma glucose (FPG) in",
    "adults with type 2 diabetes treated with dapagliflozin or placebo, pooled",
    "from 13 phase II/III trials (Koomen 2020). Log-normal individual baseline",
    "estimated separately for the placebo and dapagliflozin arms and scaled by",
    "log duration of diabetes; a proportional Weibull placebo/disease term",
    "whose amplitude is reduced by an Emax function and whose time scale is",
    "accelerated by a log-linear function of the per-subject steady-state",
    "24 h dapagliflozin AUC (AUC_DAPA); and a persistent additive Emax drop in",
    "FPG. No ODEs and no dosing events."
  )
  reference <- paste(
    "Koomen JV, Stevens J, Heerspink HJL.",
    "Exposure-response relationships of dapagliflozin on cardiorenal risk",
    "markers and adverse events: A pooled analysis of 13 phase II/III trials.",
    "Br J Clin Pharmacol. 2020;86(11):2192. doi:10.1111/bcp.14318."
  )
  vignette <- "Koomen_2020_dapagliflozin"
  units <- list(
    time = "h",
    dosing = "n/a (no drug-dosing events; dapagliflozin exposure enters through the per-subject AUC_DAPA covariate)",
    concentration = "fasting plasma glucose in mg/dL (not a drug concentration)"
  )

  covariateData <- list(
    AUC_DAPA = list(
      description = "Model-predicted steady-state 24 h dapagliflozin AUC of the subject, supplied as a drug-exposure covariate.",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Median of 1000 simulations per subject from the van der Walt 2013",
        "population PK model (modellib('vanderWalt_2013_dapagliflozin')).",
        "Set to 0 on the baseline record and on every placebo record. The",
        "model divides it by 1000 (AUC = AUCMED/1000), so the ec50 values are",
        "in ug*h/mL."
      ),
      source_name = "AUCMED"
    ),
    DOSE_DAPA_MGD = list(
      description = "Randomised once-daily dapagliflozin dose of the subject (0 for placebo).",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only as a treatment-arm switch: Supplement 2 code",
        "'IF(AMT.EQ.0) THEN BASE = THETA(1)*EXP(ETA(1)) ELSE BASE =",
        "THETA(7)*EXP(ETA(3))' (the model is a $PRED model, so AMT is a data",
        "column holding the randomised dose). DOSE_DAPA_MGD = 0 selects the",
        "placebo-arm baseline, any positive value the dapagliflozin-arm",
        "baseline, on every record including the baseline record."
      ),
      source_name = "AMT"
    ),
    T_DIAG_DIAB = list(
      description = "Duration of type 2 diabetes at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline multiplied by 1 + cov_t_diag_diab_rbase * log(T_DIAG_DIAB / 10) when T_DIAG_DIAB > 0, and by 1 when T_DIAG_DIAB = 0 (Supplement 2 code). Cohort mean 8.1 (SD 8.0) years (Table 2).",
      source_name = "DURDIABY"
    )
  )

  paper_specific_parameters <- c(
    "alpha_pbo",
    "ltd_pbo"
  )

  population <- list(
    species = "human",
    n_subjects = 6613L,
    n_subjects_pooled = 7005L,
    n_studies = 13L,
    studies = "MB102008, MB102013, MB102014, MB102028, MB102029, MB102030, MB102032, MB102033, MB102034, MB102047, MB102061, MB102067, MB102080 (Table 1); randomised, double-blind, 12- to 24-week.",
    age_mean_sd = "57.9 (10.4) years (Table 2, all subjects)",
    weight_mean_sd = "89.8 (19.3) kg (Table 2)",
    sex_female_pct = 44.7,
    race_ethnicity = c(Caucasian = 85.4, Asian = 7.6, `African American` = 3.4, Other = 3.6),
    disease_state = "Adults with type 2 diabetes mellitus. Baseline FPG 168.2 (SD 49.4) mg/dL, HbA1c 8.2 (SD 1.0) %.",
    dose_range = "Placebo or dapagliflozin 1-10 mg once daily; FPG data were not available at 20 and 50 mg (Table 2, Figure 2 caption).",
    regions = "Multinational (European and non-European sites).",
    notes = "FPG dataset n = 6613 (Table 3); observations after rescue medication excluded. Model in Supplement 2 (code and Supplemental Table 2), FOCE-I in NONMEM 7.3."
  )

  ini({
    lrbase_placebo <- log(160); label("Baseline FPG, placebo arm (mg/dL)") # Supplemental Table 2 theta1 'Baseline (placebo)' = 160 (RSE 0.55%)
    lrbase_dapa <- log(159); label("Baseline FPG, dapagliflozin arm (mg/dL)") # Supplemental Table 2 theta7 'Baseline (dapagliflozin)' = 159 (RSE 1.77%)
    cov_t_diag_diab_rbase <- 0.0274; label("Proportional baseline change per unit of log(T_DIAG_DIAB/10) (unitless)") # Supplemental Table 2 theta9 'Covariate on baseline' = 0.0274 (RSE 6.21%)
    alpha_pbo <- 0.0386; label("Amplitude of the proportional Weibull placebo/disease term at time zero (fraction)") # Supplemental Table 2 theta2 'Alpha' = 0.0386 (RSE 16.6%)
    lbeta_pbo <- log(0.927); label("Shape exponent of the Weibull placebo/disease term (unitless)") # Supplemental Table 2 theta3 'Beta' = 0.927 (RSE 7.39%)
    ltd_pbo <- log(42.5); label("Time scale of the Weibull placebo/disease term (day)") # Supplemental Table 2 theta4 'Td' = 42.5 (RSE 10.9%)
    emax_alpha <- 0.109; label("Maximum reduction of the Weibull amplitude by dapagliflozin (fraction)") # Supplemental Table 2 theta5 'Emax' = 0.109 (RSE 13.9%)
    lec50_alpha <- log(0.161); label("AUC giving half of emax_alpha, on the AUC_DAPA/1000 scale (ug*h/mL)") # Supplemental Table 2 theta6 'C50' = 0.161 (RSE 46.1%)
    slope_k <- 7.79; label("Log-linear acceleration of the Weibull time scale per unit of log(1 + AUC_DAPA/1000) (unitless)") # Supplemental Table 2 theta8 'Emax 2' = 7.79 (RSE 19.8%)
    emax_add <- 20.7; label("Maximum additive FPG reduction by dapagliflozin (mg/dL)") # Supplemental Table 2 theta10 'Emax 3' = 20.7 (RSE 12.6%)
    lec50_add <- log(0.258); label("AUC giving half of emax_add, on the AUC_DAPA/1000 scale (ug*h/mL)") # Supplemental Table 2 theta11 'C502 (Emax 3)' = 0.258 (RSE 60.9%)

    etalrbase_placebo ~ 0.0459 # Supplemental Table 2 Omega(1,1) 'Baseline (placebo)' = 0.0459 (CV 21.7%), exponential
    etaalpha_pbo ~ 0.0335 # Supplemental Table 2 Omega(2,2) 'Alpha' = 0.0335 (SD 0.183), additive normal (ALPHA = THETA(2) + ETA(2))
    etalrbase_dapa ~ 0.0328 # Supplemental Table 2 Omega(3,3) 'Baseline (dapagliflozin)' = 0.0328 (CV 18.3%), exponential

    propSd <- 0.154919; label("Proportional residual error (fraction)") # Supplemental Table 2 sigma1 'Proportional error' = 0.024 (variance); sqrt(0.024) = 0.1549
  })

  model({
    tday <- time / 24
    auc <- AUC_DAPA / 1000

    cov_dur <- 0
    if (T_DIAG_DIAB > 0) {
      cov_dur <- log(T_DIAG_DIAB / 10) * cov_t_diag_diab_rbase
    }
    base_arm <- exp(lrbase_placebo + etalrbase_placebo)
    if (DOSE_DAPA_MGD > 0) {
      base_arm <- exp(lrbase_dapa + etalrbase_dapa)
    }
    rbase <- base_arm * (1 + cov_dur)

    # Drug effects: Emax on ALPHA, log-linear on K, additive Emax on FPG
    drug_alpha <- emax_alpha * auc / (exp(lec50_alpha) + auc)
    drug_k <- slope_k * log(1 + auc)
    drug_add <- emax_add * auc / (exp(lec50_add) + auc)

    # Proportional Weibull placebo / disease term
    alpha <- alpha_pbo + etaalpha_pbo
    kweib <- (tday / exp(ltd_pbo)) * (1 + drug_k)
    disease <- (alpha - drug_alpha) * exp(-kweib^exp(lbeta_pbo))

    fpg <- rbase * (1 + disease) - drug_add
    fpg ~ prop(propSd)
  })
}
