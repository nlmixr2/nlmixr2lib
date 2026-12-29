Peng_2025_polymyxinB_mortality <- function() {
  description <- paste0(
    "Multivariable Cox proportional-hazards exposure-response model for ",
    "28-DAY MORTALITY in critically ill adults receiving intravenous ",
    "polymyxin B for carbapenem-resistant Gram-negative bacterial infections ",
    "(Peng 2025, n = 146 ICU patients, 63 deaths). The exposure driver ",
    "AUC_POLYMYXINB is the initial steady-state 24-h polymyxin B plasma AUC ",
    "(ug*h/mL, numerically identical to mg*h/L; HR 0.993 per ug*h/mL). Other ",
    "retained predictors: male versus female sex (HR 0.503, applied as ",
    "1 - SEXF), presence of comorbidities (DIS_COMORBIDITY, HR 2.556), ",
    "admission day-1 SOFA score (SOFA, HR 1.097 per point), and polymyxin B ",
    "treatment duration (T_TRT, HR 0.896 per day; note confounding by early ",
    "death truncating treatment). Outputs lhr and hr. NO BASELINE HAZARD IS ",
    "ENCODED: a semiparametric Cox regression leaves h0(t) unspecified and ",
    "the paper does not print it, so only RATIOS of hr between patients are ",
    "interpretable without a user-supplied baseline hazard. Continuous ",
    "covariates enter linearly and uncentred. Algebraic and deterministic: ",
    "no PK layer, no ODE, no dose events, no between-subject variability, ",
    "and no residual error."
  )
  reference <- paste(
    "Peng Q, Li Q, Xiong M, Bi M, Hu L, He J, Zhong S, Liu S, Wang H,",
    "Zhang C, Xie J, Huang Y. Optimizing Polymyxin B Therapy in Critical",
    "Care: Pharmacokinetic Insights and Clinical Outcomes in a Retrospective",
    "Cohort Study. Infect Dis Ther. 2025;14(11):2565-2582.",
    "doi:10.1007/s40121-025-01213-3. PMID 40974395. PMCID PMC12511467.",
    "Multivariate adjusted hazard ratios from Table 2 and Figure 2.",
    sep = " "
  )
  vignette <- "Peng_2025_polymyxinB"
  units <- list(
    time = "n/a (semiparametric Cox regression; baseline hazard unspecified; 28-day mortality follow-up from polymyxin B initiation)",
    dosing = "n/a (no dose events; polymyxin B exposure enters as the AUC_POLYMYXINB covariate column)",
    concentration = "hr (relative hazard of 28-day mortality, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    AUC_POLYMYXINB = list(
      description = "Initial steady-state 24-h area under the polymyxin B plasma concentration-time curve (AUCss,24h). Supplied as data: this model has no PK layer.",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Numerically identical to mg*h/L (main text and Table 1 print mg*h/L;",
        "Table S2 prints ug*h/mL). Enters the log hazard LINEARLY and UNCENTRED",
        "(Table 2 multivariate adjusted HR 0.993 per ug*h/mL, 95% CI 0.987-0.999,",
        "p = 0.023). In Peng 2025, AUCss,24h was computed per patient by",
        "non-compartmental analysis in Phoenix WinNonlin 6.4 from three initial",
        "steady-state TDM samples collected around the 5th dose (Cmin immediately",
        "before the 5th dose, Cmax at 1 h, and C6h at 6 h after start of infusion;",
        "LC-MS/MS linear range 0.25-15 ug/mL). Cohort median 78.3 (IQR 52.0-110.0)",
        "ug*h/mL; survivors 87.2 (65.0-123.2) vs non-survivors 68.2 (46.0-97.4)",
        "(Table S1). For forward simulation from dosing regimens, generate",
        "steady-state AUC0-24 with a companion Chinese ICU polymyxin B popPK",
        "model such as modellib('Liang_2023_polymyxinB') or",
        "modellib('Wang_2020_polymyxinB') (cited as Ref. 6 in Peng 2025)."
      ),
      source_name = "AUCss, 24 h"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the paper's reference; the canonical 0 = male carries the coefficient",
      notes = paste(
        "Table 2 and Figure 2 row 'Gender (male vs. female)' estimates male",
        "against female (adjusted HR 0.503, 95% CI 0.292-0.865, p = 0.013), so",
        "the model applies it as cov_sexm_haz * (1 - SEXF) without inverting the",
        "printed coefficient. Direction verified from Table S1: 28-day mortality",
        "was 44/119 (37.0%) in males versus 19/27 (70.4%) in females."
      ),
      source_name = "Gender (male vs. female)"
    ),
    DIS_COMORBIDITY = list(
      description = "Presence of any baseline comorbidity (1 = at least one comorbidity present, 0 = no comorbidities).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no baseline comorbidities)",
      notes = paste(
        "Table 2 and Figure 2 row 'Comorbidity diseases' (Results text: 'presence",
        "of comorbidities', adjusted HR 2.556, 95% CI 1.155-5.654, p = 0.021).",
        "Tables 1 and S1 itemise individual comorbidities (hypertension 54.1%,",
        "diabetes mellitus 26.7%, CNS disease 12.3%, chronic heart disease 12.3%,",
        "chronic lung disease 11.6%, chronic kidney disease 10.3%, chronic liver",
        "disease 5.5%, tumor 3.4%, immune disease 3.4%, hematological disease",
        "3.4%, endocrine disease 2.0%) without printing the composite count of",
        "patients with at least one comorbidity."
      ),
      source_name = "Comorbidity diseases"
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment (SOFA) score at day 1 (ICU admission / polymyxin B initiation).",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline score at day 1 of polymyxin B therapy (Table 2 row",
        "'SOFA at day 1'; Results text: 'SOFA score at admission'). Enters",
        "LINEARLY and UNCENTRED (adjusted HR 1.097 per 1-point increase, 95% CI",
        "1.035-1.161, p = 0.002). Cohort median 9 (IQR 6-11): survivors 8 (5-10)",
        "vs non-survivors 10 (8-13) (Table S1). Day-3 and day-7 SOFA scores were",
        "also tested univariately (Table 2) and not retained in the final model."
      ),
      source_name = "SOFA at day 1"
    ),
    T_TRT = list(
      description = "Total duration of intravenous polymyxin B treatment received.",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reported in days in Peng 2025 (Table 2 row 'PMB treatment duration';",
        "Table S1 'Treatment duration (days)'). Enters LINEARLY and UNCENTRED",
        "(adjusted HR 0.896 per day, 95% CI 0.850-0.945, p < 0.001). Cohort",
        "median 11 (IQR 7-15) days: survivors 13 (9-18) vs non-survivors 9 (7-13)",
        "(Table S1). IMPORTANT CONFOUNDING CAVEAT: treatment duration is",
        "confounded by immortal-time / reverse-causality bias ('death during",
        "therapy'): 25 of 63 non-survivors (39.7%) stopped polymyxin B on the",
        "day of death. Peng 2025 ran a sensitivity Cox analysis excluding those",
        "25 patients and reported a similar duration HR of 0.901 (95% CI",
        "0.845-0.960, p = 0.001) without printing the remaining coefficients."
      ),
      source_name = "PMB treatment duration"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      notes = "Screened in Table 2 univariate Cox analysis (HR 1.014, 95% CI 0.995-1.033, p = 0.142) and not retained in the final multivariable model. Cohort median 68 (IQR 58-75) years (Table S1)."
    ),
    APACHE_II = list(
      description = "Acute Physiology and Chronic Health Evaluation II score at day 1",
      units = "(score)",
      type = "continuous",
      notes = "Screened in Table 2 univariate Cox analysis (HR 1.063, 95% CI 1.025-1.103, p = 0.001) and not retained in the final Table 2 multivariable model. Included as an adjustment covariate in supplementary Table S2 Model 2 (coefficients not printed). Cohort median 24 (IQR 19-29) (Table S1)."
    ),
    SOFA_DAY3 = list(
      description = "SOFA score at day 3 of polymyxin B therapy",
      units = "(score)",
      type = "continuous",
      notes = "Screened in Table 2 univariate Cox analysis (HR 1.142, 95% CI 1.072-1.216, p < 0.001) and not retained in the final multivariable model. Documentation-only name."
    ),
    SOFA_DAY7 = list(
      description = "SOFA score at day 7 of polymyxin B therapy",
      units = "(score)",
      type = "continuous",
      notes = "Screened in Table 2 univariate Cox analysis (HR 1.169, 95% CI 1.104-1.239, p < 0.001) and not retained in the final multivariable model. Documentation-only name."
    ),
    EGFR = list(
      description = "Baseline estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Screened in Table 2 univariate Cox analysis (HR 0.991, 95% CI 0.984-0.998, p = 0.013) and not retained in the final Table 2 multivariable model. Included as an adjustment covariate in Table S2 Model 2 (coefficients not printed) and retained in the Table S6 AKI logistic model (OR 0.979, no intercept printed). Cohort median 85.3 (IQR 42.8-103.2) mL/min/1.73 m^2 (Table S1)."
    ),
    LYMPH_ABS = list(
      description = "Baseline lymphocyte count",
      units = "not stated",
      type = "continuous",
      notes = "Screened in Table 2 univariate Cox analysis (HR 1.007, 95% CI 0.983-1.032, p = 0.565) and not retained in the final multivariable model."
    ),
    TBILI = list(
      description = "Baseline total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened in Table 2 univariate Cox analysis (HR 1.007, 95% CI 1.003-1.011, p = 0.001) and not retained in the final Table 2 multivariable model. Included as an adjustment covariate in Table S2 Model 2 (coefficients not printed). Cohort median 15.7 (IQR 9.2-31.7) umol/L (Table S1)."
    ),
    DIS_MULTISITE_INFECTION = list(
      description = "Multiple infection sites indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in Table 2 univariate Cox analysis (HR 1.142, 95% CI 0.564-2.312, p = 0.713) and not retained in the final multivariable model. Present in 20/146 (13.7%) patients (Table S1)."
    ),
    CONMED_CARBAPENEM = list(
      description = "Concomitant carbapenem combination therapy (PMB + CPM)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in Table 2 univariate Cox analysis (HR 0.539, 95% CI 0.281-1.032, p = 0.062) and not retained in the final multivariable model. Present in 38/146 (26.0%) patients (Table S1)."
    ),
    CONMED_TIGECYCLINE = list(
      description = "Concomitant tigecycline combination therapy (PMB + TIC)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in Table 2 univariate Cox analysis (HR 2.258, 95% CI 1.366-3.733, p = 0.002) and not retained in the final multivariable model. Present in 65/146 (44.5%) patients (Table S1)."
    ),
    CTROUGH = list(
      description = "Steady-state polymyxin B trough concentration (Cmin,ss)",
      units = "ug/mL",
      type = "continuous",
      notes = "Screened in Table 2 univariate Cox analysis (HR 0.699, 95% CI 0.548-0.893, p = 0.004) and excluded from the Table 2 multivariable model in favour of AUCss,24h (collinearity). Adjusted HRs reported in Table S2 Model 1 (0.767) and Model 2 (0.75) without adjustment covariate coefficients. Cohort median 1.4 (IQR 0.7-2.4) ug/mL (Table S1)."
    ),
    CMID_INTERVAL = list(
      description = "Steady-state polymyxin B 6-h post-infusion concentration (C6h,ss)",
      units = "ug/mL",
      type = "continuous",
      notes = "Screened in Table 2 univariate Cox analysis (HR 0.748, 95% CI 0.633-0.884, p = 0.001) and excluded from the Table 2 multivariable model in favour of AUCss,24h. Adjusted HRs reported in Table S2 Model 1 (0.791) and Model 2 (0.80) without adjustment covariate coefficients. Cohort median 2.7 (IQR 1.4-4.0) ug/mL (Table S1)."
    ),
    CMAX = list(
      description = "Steady-state polymyxin B peak concentration at 1 h (Cmax,ss)",
      units = "ug/mL",
      type = "continuous",
      notes = "Screened in Table 2 univariate Cox analysis (HR 0.922, 95% CI 0.859-0.991, p = 0.027) and excluded from the Table 2 multivariable model in favour of AUCss,24h. Adjusted HRs reported in Table S2 Model 1 (0.922) and Model 2 (0.939) without adjustment covariate coefficients. Cohort median 6.6 (IQR 4.9-9.9) ug/mL (Table S1)."
    ),
    DOSE_ADJUSTMENT = list(
      description = "Polymyxin B TDM-guided dose adjustment indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in Table 2 univariate Cox analysis (HR 0.825, 95% CI 0.462-1.474, p = 0.517) and not retained in the final multivariable model. Occurred in 37/146 (25.3%) patients (Table S1). Documentation-only name."
    ),
    RRT_CRRT_STATUS = list(
      description = "Continuous renal replacement therapy (CRRT) status",
      units = "(binary)",
      type = "binary",
      notes = "Screened in Table 2 univariate Cox analysis (HR 2.179, 95% CI 1.324-3.587, p = 0.002) and not retained in the final Table 2 multivariable model. Included as an adjustment covariate in Table S2 Models 1 and 2 (coefficients not printed). Present in 60/146 (41.1%) patients (Table S1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 146L,
    n_studies = 1L,
    n_events = 63L,
    n_observations = "146 right-censored 28-day survival times (one per patient; 63 deaths, 43.2% 28-day mortality)",
    age_range = "Adults >= 18 years; median 68 years (IQR 58-75; Table S1)",
    weight_range = "Median 70 kg (IQR 60-75); BMI median 23.7 kg/m^2 (IQR 21.6-25.8; Table S1)",
    sex_female_pct = 18.5,
    race_ethnicity = "Chinese (single-center cohort, Zhongda Hospital, Southeast University, Nanjing, China)",
    disease_state = paste(
      "Critically ill ICU adults with carbapenem-resistant Gram-negative",
      "bacterial infections (98.6% CRO, 90.4% MDR; Acinetobacter baumannii",
      "58.9%, Klebsiella pneumoniae 24.7%, Pseudomonas aeruginosa 12.3%; 89%",
      "of CRO isolates with polymyxin B MIC <= 1 mg/L). Predominantly pulmonary",
      "infections (85.6%; bloodstream 13.0%, abdominal 7.6%). Baseline APACHE II",
      "median 24 (IQR 19-29), SOFA day 1 median 9 (IQR 6-11); mechanical",
      "ventilation 91.8%, CRRT 41.1%, ECMO 8.9% (Table S1)."
    ),
    dose_range = paste(
      "Recommended IV polymyxin B loading dose 2.0-2.5 mg/kg (received by",
      "20.6%, median 100 mg, IQR 100-150 mg) followed by maintenance 1.25-1.5",
      "mg/kg every 12 h infused over >= 1 h; observed daily dose median 2.1",
      "(IQR 1.7-2.5) mg/kg/day; median treatment duration 11 (IQR 7-15) days",
      "(Table S1). TDM-guided 25-50% maintenance adjustments targeting AUCss,24h",
      "50-100 mg*h/L occurred in 25.3% of patients."
    ),
    regions = "China (Nanjing, Jiangsu Province)",
    renal_function = "Baseline serum creatinine median 81 (IQR 54-125) umol/L; baseline eGFR median 85.3 (IQR 42.8-103.2) mL/min/1.73 m^2; 41.1% on CRRT (Table S1).",
    notes = paste(
      "Single-center retrospective cohort, January 2020 to July 2023 (178",
      "screened, 32 excluded, 146 analysed; Fig. S1). Baseline demographics in",
      "Table 1 and Table S1. Fitted in SPSS 25.0 / R 4.3. 28-day mortality was",
      "27.7% (13/47) in high AUCss,24h (> 100 mg*h/L), 45.6% (31/68) in",
      "moderate (50-100 mg*h/L), and 61.3% (19/31) in low (< 50 mg*h/L;",
      "log-rank p = 0.0081, Fig. 1). ROC mortality cut-offs (Table S3, Fig. 3):",
      "AUCss,24h 81.6 mg*h/L, Cmin 1.4 ug/mL, Cmax 7.7 ug/mL, C6h 2.5 ug/mL."
    )
  )

  ini({
    # ==================================================================
    # Peng 2025 Table 2 (Multivariate column) and Figure 2: multivariable
    # Cox proportional-hazards model for 28-day mortality (n = 146, 63
    # deaths). Only adjusted hazard ratios and 95% CIs are printed, so
    # each log-hazard coefficient is encoded as log(HR). Every printed CI
    # is symmetric on the log scale (midpoints agree with log(HR) to the
    # printed precision).
    #
    # NO BASELINE HAZARD IS ENCODED: a semiparametric Cox regression
    # leaves h0(t) unspecified and Peng 2025 does not print it. No IIV
    # and no residual error are estimated.
    # ==================================================================
    cov_auc_polymyxinb_haz <- log(0.993); label("Log hazard ratio for 28-day mortality per 1 ug*h/mL increase in steady-state polymyxin B AUC0-24; HR 0.993 (1/(ug*h/mL))") # Table 2 & Fig. 2 'AUCss, 24 h': Adjusted HR 0.993 (95% CI 0.987-0.999), p = 0.023
    cov_sexm_haz <- log(0.503); label("Log hazard ratio for 28-day mortality, male versus female; log scale; HR 0.503 (unitless)") # Table 2 & Fig. 2 'Gender (male vs. female)': Adjusted HR 0.503 (95% CI 0.292-0.865), p = 0.013
    cov_comorbidity_haz <- log(2.556); label("Log hazard ratio for 28-day mortality, presence versus absence of baseline comorbidities; log scale; HR 2.556 (unitless)") # Table 2 & Fig. 2 'Comorbidity diseases': Adjusted HR 2.556 (95% CI 1.155-5.654), p = 0.021
    cov_sofa_haz <- log(1.097); label("Log hazard ratio for 28-day mortality per 1-point increase in baseline day-1 SOFA score; HR 1.097 (unitless)") # Table 2 & Fig. 2 'SOFA at day 1': Adjusted HR 1.097 (95% CI 1.035-1.161), p = 0.002
    cov_t_trt_haz <- log(0.896); label("Log hazard ratio for 28-day mortality per 1-day increase in polymyxin B treatment duration; HR 0.896 (1/day)") # Table 2 & Fig. 2 'PMB treatment duration': Adjusted HR 0.896 (95% CI 0.850-0.945), p < 0.001
  })

  model({
    # ------------------------------------------------------------------
    # Linear predictor of the Peng 2025 Table 2 multivariable Cox model.
    # Under proportional hazards, h(t) = h0(t) * hr for an unspecified
    # baseline hazard h0(t). Continuous covariates enter linearly and
    # uncentred; only ratios of hr between two covariate profiles are
    # meaningful without a user-supplied baseline hazard.
    #
    # Sex is reported as male vs female (female = reference), so the
    # canonical SEXF (1 = female, 0 = male) enters as (1 - SEXF).
    # ------------------------------------------------------------------
    lhr <- cov_auc_polymyxinb_haz * AUC_POLYMYXINB +
      cov_sexm_haz * (1 - SEXF) +
      cov_comorbidity_haz * DIS_COMORBIDITY +
      cov_sofa_haz * SOFA +
      cov_t_trt_haz * T_TRT

    hr <- exp(lhr)
  })
}
