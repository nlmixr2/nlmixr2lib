Koomen_2020_dapagliflozin_uacr <- function() {
  description <- paste(
    "Exposure-response (PD-only) model for the urinary albumin-creatinine",
    "ratio (UACR) in adults with type 2 diabetes and baseline",
    "microalbuminuria (UACR > 30 mg/g) treated with dapagliflozin or placebo,",
    "pooled from 13 phase II/III trials (Koomen 2020). Fitted on natural-log",
    "UACR: a log-normally distributed baseline log-UACR, scaled by sex and",
    "shifted additively by serum creatinine, changes proportionally by a",
    "power-of-time placebo/disease term whose amplitude is lowered by a",
    "log-linear function of the per-subject steady-state 24 h dapagliflozin",
    "AUC (AUC_DAPA). Full 3 x 3 IIV block on baseline, amplitude and power.",
    "The output uacr is the back-transformed ratio in mg/g with an additive",
    "log-scale (lognormal) residual. No ODEs and no dosing events."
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
    concentration = "urinary albumin-creatinine ratio in mg/g (the structural model is on the natural-log scale)"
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
        "model divides it by 1000 (AUC = AUCMED/1000)."
      ),
      source_name = "AUCMED"
    ),
    CREAT = list(
      description = "Baseline serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Additive term cov_creat_rbase * CREAT / 1.5 on the baseline log-UACR (Supplement 5 code). Cohort mean 0.9 (SD 0.2) mg/dL.",
      source_name = "Creat"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Source column SEX is coded 1 = male, 2 = female, so SEXF = SEX - 1. Female multiplies the log-normal baseline log-UACR by cov_sexf_rbase.",
      source_name = "SEX"
    )
  )

  paper_specific_parameters <- c(
    "alpha_pbo",
    "lpower_pbo"
  )

  population <- list(
    species = "human",
    n_subjects = 1859L,
    n_subjects_pooled = 7005L,
    n_studies = 13L,
    studies = "MB102008, MB102013, MB102014, MB102028, MB102029, MB102030, MB102032, MB102033, MB102034, MB102047, MB102061, MB102067, MB102080 (Table 1); per-study counts in Supplement 5 (33-322 subjects per study).",
    age_mean_sd = "57.9 (10.4) years (Table 2, all 7005 subjects; not reported for the UACR subset)",
    weight_mean_sd = "89.8 (19.3) kg (Table 2, all subjects)",
    sex_female_pct = 44.7,
    race_ethnicity = c(Caucasian = 85.4, Asian = 7.6, `African American` = 3.4, Other = 3.6),
    disease_state = "Adults with type 2 diabetes mellitus and microalbuminuria (baseline UACR > 30 mg/g).",
    dose_range = "Placebo or dapagliflozin 1-50 mg once daily.",
    regions = "Multinational (European and non-European sites).",
    notes = "UACR dataset n = 1859 of the 7005 pooled subjects (Methods, Table 3, Supplement 5). Model in Supplement 5 (code and Supplemental Table 5), FOCE-I in NONMEM 7.3."
  )

  ini({
    lrbase <- log(5.62); label("Baseline natural-log UACR (ln of UACR in mg/g) of a male before the creatinine shift (unitless)") # Supplemental Table 5 theta1 'Baseline' = 5.62 (RSE 1.99%)
    alpha_pbo <- -0.0931; label("Amplitude of the power-of-time placebo/disease term, as the fractional change of log-UACR per day^power with time in days (unitless)") # Supplemental Table 5 theta2 'Alpha' = -0.0931 (RSE 12.6%)
    lpower_pbo <- log(0.0801); label("Power-of-time exponent of the placebo/disease term (unitless)") # Supplemental Table 5 theta3 'Power' = 0.0801 (RSE 11.2%)
    slope_drug <- -0.054; label("Change in the placebo/disease amplitude per unit of log(AUC_DAPA/1000 + 1), on the same per day^power scale (unitless)") # Supplemental Table 5 theta4 'Drug effect' = -0.054 (RSE 31.0%)
    cov_creat_rbase <- -0.869; label("Additive shift of baseline log-UACR (ln of mg/g) per unit of CREAT/1.5 (unitless)") # Supplemental Table 5 theta5 'Covariate serum creatinine' = -0.869 (RSE 13.9%)
    cov_sexf_rbase <- 0.935; label("Multiplicative factor on the log-normal baseline log-UACR for a female (unitless)") # Supplemental Table 5 theta6 'Covariate sex' = 0.935 (RSE 1.15%)

    # Supplemental Table 5 full omega block, order baseline / alpha / power.
    # Baseline and power are exponential; alpha is additive normal
    # (ALPHA = THETA(2) + ETA(2) + DRUG).
    etalrbase + etaalpha_pbo + etalpower_pbo ~ c(
      0.0312,
      0.00254, 0.00989,
      -0.00404, -0.0287, 0.0837
    ) # Omega(1,1) 0.0312, Omega(2,1) 0.00254, Omega(2,2) 0.00989, Omega(3,1) -0.00404, Omega(3,2) -0.0287, Omega(3,3) 0.0837

    expSd <- 0.555878; label("Additive residual error on natural-log UACR (unitless)") # Supplemental Table 5 sigma1 'Additive' = 0.309, read as a variance like every other sigma in Supplemental Tables 1-6; sqrt(0.309) = 0.5559
  })

  model({
    tday <- time / 24
    auc <- AUC_DAPA / 1000

    # Supplement 5: BASELINE = BASE * COVBASE2 + COVBASE
    baseline <- exp(lrbase + etalrbase) * cov_sexf_rbase^SEXF + (CREAT / 1.5) * cov_creat_rbase

    drug <- slope_drug * log(auc + 1)
    alpha <- alpha_pbo + etaalpha_pbo + drug
    power <- exp(lpower_pbo + etalpower_pbo)
    disease <- alpha * tday^power

    lnuacr <- baseline * (1 + disease)
    uacr <- exp(lnuacr)
    uacr ~ lnorm(expSd)
  })
}
