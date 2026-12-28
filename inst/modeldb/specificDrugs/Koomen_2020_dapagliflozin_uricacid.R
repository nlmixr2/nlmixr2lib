Koomen_2020_dapagliflozin_uricacid <- function() {
  description <- paste(
    "Exposure-response (PD-only) model for serum uric acid in adults with",
    "type 2 diabetes treated with dapagliflozin or placebo, pooled from 13",
    "phase II/III trials (Koomen 2020). A log-normally distributed individual",
    "baseline multiplied by (1 + (CREAT/1.5)^theta) and (1 + (WT/70)^theta)",
    "is lowered by a time-constant drug effect that is log-linear in the",
    "per-subject steady-state 24 h dapagliflozin AUC (AUC_DAPA). No placebo",
    "effect and no inter-individual variability on the drug effect. No ODEs",
    "and no dosing events."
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
    concentration = "serum uric acid (Curate) in mg/dL (not a drug concentration)"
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
    CREAT = list(
      description = "Baseline serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline multiplied by 1 + (CREAT / 1.5)^cov_creat_rbase (Supplement 6 code). A value of 0 (missing in the source data) sets COVBASE = 1, i.e. a factor of 2, as coded. Cohort mean 0.9 (SD 0.2) mg/dL.",
      source_name = "Creat"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline multiplied by 1 + (WT / 70)^cov_wt_rbase (Supplement 6 code). A value of 0 (missing in the source data) sets COVBASE2 = 1, i.e. a factor of 2, as coded.",
      source_name = "BW"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6616L,
    n_subjects_pooled = 7005L,
    n_studies = 13L,
    studies = "MB102008, MB102013, MB102014, MB102028, MB102029, MB102030, MB102032, MB102033, MB102034, MB102047, MB102061, MB102067, MB102080 (Table 1); randomised, double-blind, 12- to 24-week.",
    age_mean_sd = "57.9 (10.4) years (Table 2)",
    weight_mean_sd = "89.8 (19.3) kg (Table 2)",
    sex_female_pct = 44.7,
    race_ethnicity = c(Caucasian = 85.4, Asian = 7.6, `African American` = 3.4, Other = 3.6),
    disease_state = "Adults with type 2 diabetes mellitus. Baseline serum uric acid 5.5 (SD 1.6) mg/dL.",
    dose_range = "Placebo or dapagliflozin 1-10 mg once daily; uric acid data were not available at 20 and 50 mg (Table 2, Figure 2 caption).",
    regions = "Multinational (European and non-European sites).",
    notes = "Uric acid dataset n = 6616 (Table 3). Model in Supplement 6 (code and Supplemental Table 6, whose description column is blank; parameters identified by their theta number in the code), FOCE-I in NONMEM 7.3."
  )

  ini({
    lrbase <- log(1.56); label("Baseline serum uric acid before the creatinine and weight factors (mg/dL)") # Supplemental Table 6 theta1 = 1.56 (RSE 0.72%); BASE = THETA(1)*EXP(ETA(1))
    slope_drug <- 0.95; label("Fall in serum uric acid per unit of log(AUC_DAPA/1000 + 1) (mg/dL)") # Supplemental Table 6 theta2 = 0.95 (RSE 6.12%); EMAX = THETA(2), DRUG = EMAX*LOG(AUC+1)
    cov_creat_rbase <- 1.04; label("Power exponent of CREAT/1.5 in the creatinine factor on the baseline (unitless)") # Supplemental Table 6 theta3 = 1.04 (RSE 2.49%); COVBASE = (Creat/1.5)**THETA(3)
    cov_wt_rbase <- 0.50; label("Power exponent of WT/70 in the weight factor on the baseline (unitless)") # Supplemental Table 6 theta4 = 0.50 (RSE 4.65%); COVBASE2 = (BW/70)**THETA(4)

    etalrbase ~ 0.0432 # Supplemental Table 6 Omega(1,1) = 0.0432 (CV 21%), exponential
    # The Supplement 6 code writes EMAX = THETA(2) + ETA(2), but Supplemental
    # Table 6 lists no Omega(2,2) and the Results state that no IIV could be
    # identified on the uric-acid drug response, so ETA(2) is taken as absent.

    propSd <- 0.10198; label("Proportional residual error (fraction)") # Supplemental Table 6 sigma1 = 0.0104 (variance); sqrt(0.0104) = 0.1020
    addSd <- 0.224944; label("Additive residual error (mg/dL)") # Supplemental Table 6 sigma2 = 0.0506 (variance); sqrt(0.0506) = 0.2249
  })

  model({
    auc <- AUC_DAPA / 1000

    cov_creat <- 1
    if (CREAT > 0) {
      cov_creat <- (CREAT / 1.5)^cov_creat_rbase
    }
    cov_wt <- 1
    if (WT > 0) {
      cov_wt <- (WT / 70)^cov_wt_rbase
    }
    # Supplement 6: BASELINE = BASE * (1 + COVBASE) * (1 + COVBASE2)
    baseline <- exp(lrbase + etalrbase) * (1 + cov_creat) * (1 + cov_wt)

    drug <- 0
    if (auc > 0) {
      drug <- slope_drug * log(auc + 1)
    }

    Curate <- baseline - drug
    Curate ~ add(addSd) + prop(propSd)
  })
}
