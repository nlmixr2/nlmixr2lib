Koomen_2020_dapagliflozin_hct <- function() {
  description <- paste(
    "Exposure-response (PD-only) model for haematocrit in adults with type 2",
    "diabetes treated with dapagliflozin or placebo, pooled from 13 phase",
    "II/III trials (Koomen 2020). A normally distributed individual baseline,",
    "scaled by sex and serum creatinine and shifted by duration of diabetes,",
    "is raised additively by a drug effect that grows as a power of time",
    "(exponent 0.475) with an amplitude that is log-linear in the per-subject",
    "steady-state 24 h dapagliflozin AUC (AUC_DAPA). No placebo effect. The",
    "model is written in haematocrit percent as published and the output hct",
    "is the volume fraction (percent / 100). No ODEs and no dosing events."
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
    concentration = "haematocrit (hct) as a unitless volume FRACTION, 0-1; the structural parameters are in haematocrit percent as published"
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
        "model divides it by 1000 (AUC = AUCMED/1000) and the drug effect is",
        "switched off when it is 0 (Supplement 3 code IF(AUC.GT.0)), which",
        "also avoids log(0)."
      ),
      source_name = "AUCMED"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Source column SEX is coded 1 = male, 2 = female, so SEXF = SEX - 1. Female multiplies the baseline by cov_sexf_rbase.",
      source_name = "SEX"
    ),
    T_DIAG_DIAB = list(
      description = "Duration of type 2 diabetes at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Additive term cov_t_diag_diab_rbase * T_DIAG_DIAB / 10 (haematocrit percent) when T_DIAG_DIAB > 0, else 0 (Supplement 3 code).",
      source_name = "DURDIABY"
    ),
    CREAT = list(
      description = "Baseline serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline multiplied by 1 + cov_creat_rbase * CREAT / 1.5 when CREAT > 0, else by 1 (Supplement 3 code). Cohort mean 0.9 (SD 0.2) mg/dL.",
      source_name = "Creat"
    )
  )

  paper_specific_parameters <- c(
    "alpha_drug",
    "power_drug"
  )

  population <- list(
    species = "human",
    n_subjects = 7005L,
    n_studies = 13L,
    studies = "MB102008, MB102013, MB102014, MB102028, MB102029, MB102030, MB102032, MB102033, MB102034, MB102047, MB102061, MB102067, MB102080 (Table 1); randomised, double-blind, 12- to 24-week.",
    age_mean_sd = "57.9 (10.4) years (Table 2)",
    weight_mean_sd = "89.8 (19.3) kg (Table 2)",
    sex_female_pct = 44.7,
    race_ethnicity = c(Caucasian = 85.4, Asian = 7.6, `African American` = 3.4, Other = 3.6),
    disease_state = "Adults with type 2 diabetes mellitus. Baseline haematocrit 42.3 (SD 4.0) %.",
    dose_range = "Placebo (n = 2426) or dapagliflozin 1 (72), 2.5 (758), 5 (1010), 10 (2624), 20 (59) or 50 (56) mg once daily (Table 2).",
    regions = "Multinational (European and non-European sites).",
    notes = "Haematocrit dataset n = 7005 (Table 3). Model in Supplement 3 (code and Supplemental Table 3), FOCE-I in NONMEM 7.3."
  )

  ini({
    rbase <- 43.0; label("Baseline haematocrit of a male before covariate adjustment, in haematocrit percent (unitless)") # Supplemental Table 3 theta1 'Baseline' = 43.0 (RSE 0.36%)
    cov_sexf_rbase <- 0.926; label("Multiplicative factor on the baseline for a female (unitless)") # Supplemental Table 3 theta5 'Covariate sex' = 0.926 (RSE 19.8%)
    cov_t_diag_diab_rbase <- -1.07; label("Additive baseline shift per unit of T_DIAG_DIAB/10, in haematocrit percent (unitless)") # Supplemental Table 3 theta6 'Covariate duration of diabetes' = -1.07 (RSE 5.35%)
    cov_creat_rbase <- 0.057; label("Proportional baseline change per unit of CREAT/1.5 (unitless)") # Supplemental Table 3 theta7 'Covariate serum creatinine' = 0.057 (RSE 9.29%)
    alpha_drug <- 0.232; label("Drug-effect amplitude at AUC_DAPA/1000 = 1, in haematocrit percent per day^power_drug (unitless)") # Supplemental Table 3 theta2 'Alpha' = 0.232 (RSE 8.83%)
    power_drug <- 0.475; label("Power-of-time exponent of the drug effect (unitless)") # Supplemental Table 3 theta3 'Power' = 0.475 (RSE 3.4%)
    slope_drug <- 0.0193; label("Change in the drug-effect amplitude per unit of log(AUC_DAPA/1000) (unitless)") # Supplemental Table 3 theta4 'Slope' = 0.0193 (RSE 29.1%)

    etarbase ~ 0.00587 # Supplemental Table 3 Omega(1,1) 'Baseline' = 0.00587 (CV 7.67%), proportional normal (BASE = THETA(1) * (1 + ETA(1)))
    etaalpha_drug ~ 0.0277 # Supplemental Table 3 Omega(2,2) 'Alpha' = 0.0277 (SD 0.166), additive normal (ALPHA = THETA(2) + ETA(2))

    propSd <- 0.0152315; label("Proportional residual error (fraction)") # Supplemental Table 3 sigma1 'Proportional' = 0.000232 (variance); sqrt(0.000232) = 0.01523
    addSd <- 0.0128841; label("Additive residual error on the haematocrit fraction (fraction)") # Supplemental Table 3 sigma2 'Additive' = 1.66 (variance, haematocrit percent squared); sqrt(1.66) / 100 = 0.01288
  })

  model({
    tday <- time / 24
    auc <- AUC_DAPA / 1000

    cov_dur <- 0
    if (T_DIAG_DIAB > 0) {
      cov_dur <- cov_t_diag_diab_rbase * (T_DIAG_DIAB / 10)
    }
    cov_creat <- 0
    if (CREAT > 0) {
      cov_creat <- (CREAT / 1.5) * cov_creat_rbase
    }
    # Supplement 3: BASELINE = BASE * COVBASE * (1 + COVBASE3) + COVBASE2
    base_i <- rbase * (1 + etarbase)
    baseline <- base_i * cov_sexf_rbase^SEXF * (1 + cov_creat) + cov_dur

    drug <- 0
    if (auc > 0) {
      drug <- (alpha_drug + etaalpha_drug + slope_drug * log(auc)) * tday^power_drug
    }

    hct <- (baseline + drug) / 100
    hct ~ add(addSd) + prop(propSd)
  })
}
