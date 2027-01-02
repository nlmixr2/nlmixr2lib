Sokolov_2019_dapagliflozin <- function() {
  description <- paste(
    "Exposure-response (PD-only) Emax model for day 7 24-hour urinary glucose",
    "excretion (uge, g/24 h) after once-daily dapagliflozin in Japanese and",
    "non-Japanese adults with type 1 diabetes mellitus (Sokolov 2019, N = 84).",
    "uge is the per-subject baseline 24 h UGE (UGE_BL, a data regressor) plus",
    "an Emax function of the observed steady-state 24 h dapagliflozin AUC",
    "(AUC_DAPA). Emax carries exponential centred effects of the day 7 percent",
    "change from baseline in total daily insulin dose (INSDOSE_CFB_PCT) and of",
    "baseline eGFR (CRCL), plus log-normal IIV; EAUC50 carries an exponential",
    "centred effect of the day 7 24 h average self-monitored blood glucose",
    "(GLU_SELF_MONITORED_AVE). Combined additive and proportional residual",
    "error. No ODEs and no dosing events."
  )
  reference <- paste(
    "Sokolov V, Yakovleva T, Ueda S, Parkinson J, Boulton DW, Penland RC,",
    "Tang W. Urinary glucose excretion after dapagliflozin treatment: An",
    "exposure-response modelling comparison between Japanese and non-Japanese",
    "patients diagnosed with type 1 diabetes mellitus. Diabetes Obes Metab.",
    "2019;21(4):829-836. doi:10.1111/dom.13586."
  )
  vignette <- "Sokolov_2019_dapagliflozin"
  units <- list(
    time = "day",
    dosing = "n/a (no drug dosing events; dapagliflozin exposure enters through the per-subject AUC_DAPA covariate)",
    concentration = "n/a (PD-only model; the output uge is 24 h urinary glucose excretion in g/24 h)",
    AUC_DAPA = "ng*h/mL",
    uge = "g/24 h"
  )

  covariateData <- list(
    AUC_DAPA = list(
      description = "Observed steady-state (day 7) 24 h dapagliflozin plasma AUC, per subject and time-fixed",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods: AUC0-24h on day 7 from non-compartmental analysis of a",
        "10-sample profile (Phoenix WinNonlin 6.3 for the Japanese study, Kinetica",
        "for the non-Japanese study); the exposure-response model contains no PK",
        "sub-model. AUC_DAPA = 0 is placebo, for which uge = UGE_BL. Arm medians",
        "(Table S3): 54, 152.3, 304.6 and 612.3 ng*h/mL at 1, 2.5, 5 and 10 mg",
        "(non-Japanese) and 303.4 and 624.9 ng*h/mL at 5 and 10 mg (Japanese)."
      ),
      source_name = "AUC0-24 / AUCss"
    ),
    UGE_BL = list(
      description = "Baseline (day 0) 24 h urinary glucose excretion, per subject and time-fixed",
      units = "g/24 h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters additively and uncentred as the intercept of uge (Methods",
        "'Model development': 'a regressor taken directly from the data as the",
        "24-hours UGE at day 0'). Arm medians 1.8-14.8 g/24 h (Table S3)."
      ),
      source_name = "UGE0"
    ),
    INSDOSE_CFB_PCT = list(
      description = "Day 7 percent change from baseline in total daily insulin dose (percentage points; a reduction is negative)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters Emax as exp(cov_insdose_cfb_pct_emax * (INSDOSE_CFB_PCT -",
        "(-21.35))), centred on the pooled median -21.35 % (Appendix S1). With a",
        "negative coefficient a larger insulin reduction raises Emax. Table 1:",
        "mean -6.8 % (non-Japanese) and -23.1 % (Japanese); range -57.4 to 120 %."
      ),
      source_name = "TotIns%CFB"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate (eGFR), per subject and time-fixed",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Abbreviated MDRD equation (non-Japanese study) or abbreviated Japanese",
        "Society of Nephrology formula (Japanese study); Methods. Enters Emax as",
        "exp(cov_crcl_emax * (CRCL - 91.2)), centred on the pooled median 91.2",
        "mL/min/1.73 m^2 (Appendix S1). Table 1 range 49.8-133.8."
      ),
      source_name = "eGFRbl"
    ),
    GLU_SELF_MONITORED_AVE = list(
      description = "Day 7 average 24 h self-monitored capillary blood glucose, per subject and time-fixed",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Average of the patient's own glucose-meter readings through the day at",
        "day 7 of treatment (Methods). Enters EAUC50 as",
        "exp(cov_glu_self_monitored_ave_auc50 * (GLU_SELF_MONITORED_AVE - 155.5)),",
        "centred on the pooled median 155.5 mg/dL (Appendix S1). Higher glucose",
        "lowers EAUC50. Table 1: mean 144.2 (non-Japanese) and 178.4 (Japanese)",
        "mg/dL; range 79.2-236.1 mg/dL."
      ),
      source_name = "SMBG"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    ),
    RACE_JAPANESE = list(
      description = "Japanese (1) vs non-Japanese (0) population",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Tested as a categorical covariate; RSE > 70 % and OFV 660-663 vs 641",
        "for the final model (Discussion), so not retained. The final model has",
        "no race term: population differences are carried by the three",
        "retained covariates."
      )
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Baseline value screened in the stepwise covariate search (Methods); not retained."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Baseline value screened in the stepwise covariate search (Methods); not retained."
    ),
    FPG = list(
      description = "Fasting plasma glucose",
      units = "mmol/L (printed in mg/dL in Table 1; divide by 18.016)",
      type = "continuous",
      notes = "Baseline and day 7 values screened in the stepwise covariate search (Methods); not retained."
    ),
    HBA1C = list(
      description = "Baseline HbA1c",
      units = "%",
      type = "continuous",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    ),
    INSDOSE_BL = list(
      description = "Baseline total daily insulin dose",
      units = "IU/day (not body-weight normalised in this paper)",
      type = "continuous",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 84L,
    n_studies = 2L,
    studies = paste(
      "NCT01498185 (non-Japanese; randomised, double-blind, placebo-controlled,",
      "dapagliflozin 1, 2.5, 5 or 10 mg once daily for 14 days; n = 50 in Table 1)",
      "and NCT02582840 (Japanese; randomised, single-blind, placebo-controlled,",
      "dapagliflozin 5 or 10 mg once daily for 7 days; n = 34 in Table 1)."
    ),
    age_range = "18-65 years (mean 37.3, SD 12.1)",
    weight_range = "44.1-115.6 kg (mean 68.9, SD 15.2)",
    bmi_range = "19.2-33.1 kg/m^2 (mean 24.0)",
    sex_female_pct = 54,
    race_ethnicity = "Japanese (34 patients) and non-Japanese (50 patients); Table 1.",
    renal_function = "Baseline eGFR 49.8-133.8 mL/min/1.73 m^2 (mean 92.5)",
    disease_state = paste(
      "Adults with type 1 diabetes mellitus on insulin; baseline HbA1c 7-10.1 %",
      "(mean 8.2 %). Insulin dose changes were at the discretion of patient and",
      "physician (Discussion)."
    ),
    dose_range = "Placebo or dapagliflozin 1, 2.5, 5 or 10 mg orally once daily; day 7 data analysed.",
    regions = "Non-Japanese multinational study and a Japanese study.",
    notes = paste(
      "84 patients with paired day 7 24 h UGE and steady-state AUC0-24h",
      "(Methods); placebo patients were included (AUC = 0). Demographics are",
      "Table 1 means for the two studies combined. NONMEM 7.3, FOCE-I."
    )
  )

  ini({
    lemax <- log(88.1); label("Maximum dapagliflozin-induced increase in 24 h UGE at steady state, Emax (g/24 h)") # Table S1, row 'TV_Emax' = 88.1 g/24 h (RSE 11 %); Results text 88.1 g/24 h
    lauc50 <- log(45.8); label("Steady-state 24 h dapagliflozin AUC giving half-maximal UGE increase, EAUC50 (ng*h/mL)") # Table S1, row 'TV_EAUC50' = 45.8 ng/mL*h (RSE 40 %); Results text 45.8 ng/mL*h

    cov_insdose_cfb_pct_emax <- -0.00442; label("Exponential effect of day 7 percent change in total insulin dose (centred on -21.35 %) on Emax (1/%)") # Table S1, row 'Cov Insulin' = -0.00442 (RSE 41 %)
    cov_crcl_emax <- 0.00511; label("Exponential effect of baseline eGFR (centred on 91.2 mL/min/1.73 m^2) on Emax (1/(mL/min/1.73 m^2))") # Table S1, row 'Cov eGFR' = 0.00511 (RSE 59 %)
    cov_glu_self_monitored_ave_auc50 <- -0.0273; label("Exponential effect of day 7 average self-monitored blood glucose (centred on 155.5 mg/dL) on EAUC50 (dL/mg)") # Table S1, row 'Cov SMBG' = -0.0273 (RSE 25 %)

    etalemax ~ 0.0506 # Table S1, row 'omega^2 Emax' = 0.0506 (RSE 106 %), printed CV 22.8 % = sqrt(exp(0.0506) - 1); shrinkage 54.4 %

    addSd <- 11.3; label("Additive residual error SD on 24 h UGE (g/24 h)") # Table S1, row 'a' = 11.3 (RSE 37 %)
    propSd <- 0.322; label("Proportional residual error SD on 24 h UGE (fraction)") # Table S1, row 'b' = 0.322 (RSE 16 %)
  })

  model({
    # Appendix S1, final model. Covariates are median-normalised as (Cov - median)
    # with the pooled medians 91.2 mL/min/1.73 m^2 (baseline eGFR), 155.5 mg/dL
    # (day 7 SMBG) and -21.35 % (day 7 percent change in total insulin dose).
    #   log(Emax)   = log(TV_Emax) + Cov_Insulin * TotIns%CFB + Cov_eGFR * eGFRbl + eta
    #   log(EAUC50) = log(TV_EAUC50) + Cov_SMBG * SMBG
    emax <- exp(lemax + cov_insdose_cfb_pct_emax * (INSDOSE_CFB_PCT - (-21.35)) +
      cov_crcl_emax * (CRCL - 91.2) + etalemax)
    auc50 <- exp(lauc50 + cov_glu_self_monitored_ave_auc50 * (GLU_SELF_MONITORED_AVE - 155.5))

    # UGE = UGE0 + Emax * AUC0-24 / (EAUC50 + AUC0-24), UGE0 a data regressor
    uge <- UGE_BL + emax * AUC_DAPA / (auc50 + AUC_DAPA)

    # Residual(UGE) = sqrt(a^2 + b^2 * UGE^2) * eps, eps ~ N(0, 1)
    uge ~ add(addSd) + prop(propSd) + combined2()
  })
}
