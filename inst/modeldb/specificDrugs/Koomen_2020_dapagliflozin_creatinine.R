Koomen_2020_dapagliflozin_creatinine <- function() {
  description <- paste(
    "Exposure-response (PD-only) model for serum creatinine in adults with",
    "type 2 diabetes treated with dapagliflozin or placebo, pooled from 13",
    "phase II/III trials (Koomen 2020). A log-normally distributed individual",
    "baseline, scaled by sex and shifted additively by age and baseline uric",
    "acid, is raised proportionally by a Bateman-shaped drug effect whose",
    "amplitude is an Emax function of the per-subject steady-state 24 h",
    "dapagliflozin AUC (AUC_DAPA): the rise has a 0.994-day half-life and the",
    "decline a 123-day half-life. No placebo effect. No ODEs and no dosing",
    "events; dapagliflozin exposure enters through AUC_DAPA."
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
    concentration = "serum creatinine in mg/dL (not a drug concentration)"
  )

  covariateData <- list(
    AUC_DAPA = list(
      description = "Model-predicted steady-state 24 h dapagliflozin AUC of the subject, supplied as a drug-exposure covariate.",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Koomen 2020 'Estimation of exposure to dapagliflozin': the median of",
        "1000 simulations per subject from the van der Walt 2013 population PK",
        "model (modellib('vanderWalt_2013_dapagliflozin')). Set to 0 on the",
        "baseline record and on every placebo record; on-treatment records",
        "carry the subject's AUC0-24,ss ('AUC0-24 was assumed to be zero at",
        "baseline and, after baseline, the individual model predicted AUC0-24",
        "was incorporated'). The model divides it by 1000 (AUC = AUCMED/1000),",
        "so ec50 is in ug*h/mL. Reported means: 327 ng*h/mL (95% PI 187-547)",
        "at 5 mg and 638 ng*h/mL (95% PI 354-1061) at 10 mg once daily."
      ),
      source_name = "AUCMED"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Source column SEX is coded 1 = male, 2 = female, so SEXF = SEX - 1. Female multiplies the log-normal baseline component by cov_sexf_rbase.",
      source_name = "SEX"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Additive linear term cov_age_rbase * AGE / 70 on the baseline (mg/dL).",
      source_name = "AGE"
    ),
    URIC_ACID = list(
      description = "Baseline serum uric acid",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Additive linear term cov_uric_acid_rbase * URIC_ACID / 0.9 on the baseline (mg/dL); the 0.9 divisor is printed in Supplement 1 as given. Cohort mean 5.5 mg/dL (SD 1.6; Table 2).",
      source_name = "URIC"
    )
  )

  paper_specific_parameters <- c(
    "lthalfon",
    "lthalf_onset_creatinine"
  )

  population <- list(
    species = "human",
    n_subjects = 7004L,
    n_subjects_pooled = 7005L,
    n_studies = 13L,
    studies = "MB102008, MB102013, MB102014, MB102028, MB102029, MB102030, MB102032, MB102033, MB102034, MB102047, MB102061, MB102067, MB102080 (Table 1); randomised, double-blind, 12- to 24-week.",
    age_mean_sd = "57.9 (10.4) years (Table 2, all subjects)",
    weight_mean_sd = "89.8 (19.3) kg (Table 2)",
    sex_female_pct = 44.7,
    race_ethnicity = c(Caucasian = 85.4, Asian = 7.6, `African American` = 3.4, Other = 3.6),
    disease_state = "Adults with type 2 diabetes mellitus (treatment-naive or inadequately controlled on metformin, glimepiride, thiazolidinedione, insulin, sitagliptin or usual care; one trial with moderate renal impairment). Baseline serum creatinine 0.9 (SD 0.2) mg/dL.",
    dose_range = "Placebo (n = 2426) or dapagliflozin 1 (72), 2.5 (758), 5 (1010), 10 (2624), 20 (59) or 50 (56) mg once daily (Table 2).",
    regions = "Multinational (European and non-European sites).",
    notes = "Serum creatinine dataset n = 7004 (Table 3). Model in Supplement 1 (code and Supplemental Table 1), fitted with FOCE-I in NONMEM 7.3."
  )

  ini({
    lrbase <- log(0.59); label("Baseline serum creatinine, log-normal component for a male (mg/dL)") # Supplemental Table 1 theta1 'Baseline' = 0.59 (RSE 1.49%)
    cov_sexf_rbase <- 0.68; label("Multiplicative factor on the log-normal baseline component for a female (unitless)") # Supplemental Table 1 theta2 'Covariate sex' = 0.68 (RSE 1.02%)
    cov_age_rbase <- 0.23; label("Additive baseline shift per unit of AGE/70 (mg/dL)") # Supplemental Table 1 theta3 'Covariate age' = 0.23 (RSE 4.31%)
    cov_uric_acid_rbase <- 0.032; label("Additive baseline shift per unit of URIC_ACID/0.9 (mg/dL)") # Supplemental Table 1 theta4 'Covariate uric acid' = 0.032 (RSE 2.42%)
    emax <- 0.0797; label("Maximum fractional rise in serum creatinine at the Bateman peak (fraction)") # Supplemental Table 1 theta5 'Emax' = 0.0797 (RSE 6.61%)
    lthalf_onset_creatinine <- log(0.994); label("Half-life of the rising phase of the Bateman drug effect, KREC = log(2)/value (day)") # Supplemental Table 1 theta6 'Krec' = 0.994 (RSE 12.4%); Supplement 1 code KREC = LOG(2)/THETA(6)
    lthalfon <- log(123); label("Half-life of the declining phase of the Bateman drug effect, KON = log(2)/value (day)") # Supplemental Table 1 theta7 'Kon' = 123 (RSE 12.6%); Supplement 1 code KON = LOG(2)/THETA(7)
    lec50 <- log(0.0607); label("AUC giving half of emax, on the AUC_DAPA/1000 scale (ug*h/mL)") # Supplemental Table 1 theta8 'C50' = 0.0607 (RSE 45.4%)

    etalrbase ~ 0.108 # Supplemental Table 1 Omega(1,1) 'Baseline' = 0.108 (CV 33.7%), exponential
    etaemax ~ 0.0035 # Supplemental Table 1 Omega(2,2) 'Emax' = 0.0035 (SD 0.0592), additive normal (EMAX = THETA(5) + ETA(2))

    propSd <- 0.0757628; label("Proportional residual error (fraction)") # Supplemental Table 1 sigma1 'Proportional error' = 0.00574 (variance); sqrt(0.00574) = 0.0758
  })

  model({
    tday <- time / 24
    auc <- AUC_DAPA / 1000

    # Supplement 1: BASELINE = BASE * COVBASE + COVBASE2 + COVBASE3
    rbase <- exp(lrbase + etalrbase) * cov_sexf_rbase^SEXF +
      cov_age_rbase * (AGE / 70) +
      cov_uric_acid_rbase * (URIC_ACID / 0.9)

    # Bateman-shaped drug effect with Emax amplitude (DREC)
    emax_i <- emax + etaemax
    ec50 <- exp(lec50)
    krec <- log(2) / exp(lthalf_onset_creatinine)
    kon <- log(2) / exp(lthalfon)
    drec <- auc * emax_i / (auc + ec50)
    drug <- drec * (krec / (krec - kon)) * (exp(-kon * tday) - exp(-krec * tday))

    serum_creatinine <- rbase * (1 + drug)
    serum_creatinine ~ prop(propSd)
  })
}
