Koomen_2020_dapagliflozin_sbp <- function() {
  description <- paste(
    "Exposure-response (PD-only) model for systolic blood pressure in adults",
    "with type 2 diabetes treated with dapagliflozin or placebo, pooled from",
    "13 phase II/III trials (Koomen 2020). A log-normally distributed",
    "individual baseline with power effects of age and body weight is lowered",
    "by a time-constant drug effect that is log-linear in the per-subject",
    "steady-state 24 h dapagliflozin AUC (AUC_DAPA). No placebo effect and no",
    "inter-individual variability on the drug effect. No ODEs and no dosing",
    "events."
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
    concentration = "systolic blood pressure in mmHg (not a drug concentration)"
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
        "model divides it by 1000 (AUC = AUCMED/1000). The drug effect has no",
        "time dependence, so it applies in full from the first record that",
        "carries a positive AUC_DAPA."
      ),
      source_name = "AUCMED"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (AGE / 65)^cov_age_rbase on the baseline.",
      source_name = "AGE"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (WT / 70)^cov_wt_rbase on the baseline.",
      source_name = "BW"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6814L,
    n_subjects_pooled = 7005L,
    n_studies = 13L,
    studies = "MB102008, MB102013, MB102014, MB102028, MB102029, MB102030, MB102032, MB102033, MB102034, MB102047, MB102061, MB102067, MB102080 (Table 1); randomised, double-blind, 12- to 24-week.",
    age_mean_sd = "57.9 (10.4) years (Table 2)",
    weight_mean_sd = "89.8 (19.3) kg (Table 2)",
    sex_female_pct = 44.7,
    race_ethnicity = c(Caucasian = 85.4, Asian = 7.6, `African American` = 3.4, Other = 3.6),
    disease_state = "Adults with type 2 diabetes mellitus. Baseline systolic blood pressure 130.8 (SD 16.1) mmHg.",
    dose_range = "Placebo (n = 2426) or dapagliflozin 1 (72), 2.5 (758), 5 (1010), 10 (2624), 20 (59) or 50 (56) mg once daily (Table 2).",
    regions = "Multinational (European and non-European sites).",
    notes = "Systolic blood pressure dataset n = 6814 (Table 3). Model in Supplement 4 (code and Supplemental Table 4), FOCE-I in NONMEM 7.3."
  )

  ini({
    lrbase <- log(128.5); label("Baseline systolic blood pressure at age 65 years and 70 kg (mmHg)") # Supplemental Table 4 theta1 'Baseline' = 128.5 (RSE 0.2%)
    slope_drug <- 4.4; label("Fall in systolic blood pressure per unit of log(AUC_DAPA/1000 + 1) (mmHg)") # Supplemental Table 4 theta2 'Drug effect' = 4.4 (RSE 10.8%)
    cov_age_rbase <- 0.181; label("Power exponent of AGE/65 on the baseline (unitless)") # Supplemental Table 4 theta3 'Covariate age' = 0.181 (RSE 3.2%)
    cov_wt_rbase <- 0.121; label("Power exponent of WT/70 on the baseline (unitless)") # Supplemental Table 4 theta4 'Covariate bodyweight' = 0.121 (RSE 4.6%)

    etalrbase ~ 0.00798 # Supplemental Table 4 Omega(1,1) 'Baseline' = 0.00798 (CV 9.0%), exponential

    propSd <- 0.0688477; label("Proportional residual error (fraction)") # Supplemental Table 4 sigma1 'Proportional' = 0.00474 (variance); sqrt(0.00474) = 0.0688
  })

  model({
    auc <- AUC_DAPA / 1000

    baseline <- exp(lrbase + etalrbase) * (AGE / 65)^cov_age_rbase * (WT / 70)^cov_wt_rbase

    drug <- 0
    if (auc > 0) {
      drug <- slope_drug * log(auc + 1)
    }

    sbp <- baseline - drug
    sbp ~ prop(propSd)
  })
}
