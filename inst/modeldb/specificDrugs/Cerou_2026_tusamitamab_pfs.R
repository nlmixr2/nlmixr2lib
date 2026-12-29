Cerou_2026_tusamitamab_pfs <- function() {
  description <- "Exposure-PFS model for tusamitamab ravtansine (SAR408701, anti-CEACAM5 antibody-drug conjugate) in adults with advanced solid tumours (Cerou 2026 Appendix S1 Table S3, Phase I, N = 254): log-logistic proportional hazard of progression or death, lowered by the previous-cycle ADC Ctrough, the non-squamous NSCLC cohort and a longer time since diagnosis, and raised by normalized alkaline phosphatase, baseline tumour size and three or more prior regimens. The authors used it as the progression dropout model when simulating the safety model."
  reference <- paste(
    "Cerou M, Veyrat-Follet C, Fliscounakis-Huynh S, Pouzin C, Fagniez N,",
    "Mihaljevic F, Chadjaa M, Comets E, Thai HT. Novel Drug-Disease Modeling",
    "Framework for Oncology Benefit-Risk Evaluation: Application to",
    "Tusamitamab Ravtansine. CPT Pharmacometrics Syst Pharmacol.",
    "2026;15(2):e70190. doi:10.1002/psp4.70190.",
    sep = " "
  )
  vignette <- "Cerou_2026_tusamitamab"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; exposure enters through the CTROUGH covariate)",
    concentration = "CTROUGH in uM; hazard in 1/day; sur = progression-free probability"
  )

  paper_specific_parameters <- c("lscale_haz", "lshape_haz")

  compartmentData <- list(
    cumhaz = list(
      analyte = "Cumulative hazard of progression or death",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Model-predicted trough conjugated-ADC plasma concentration of tusamitamab ravtansine over the PREVIOUS dosing interval (the concentration just before the current administration), as a time-varying step function updated at each dose. Lowers the progression hazard.",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL conjugated ADC (DAR >= 1). Individual empirical-Bayes predictions from the Pouzin 2022 semi-mechanistic population PK model (modellib('Pouzin_2022_tusamitamab')), computed for the interval between the previous and the current administration and held until the next dose (Cerou 2026 Results 'Pop-PK'; Appendix S1). Enters linearly and uncentred. The text states 'a 0.05 mM ... increase reduced progression risk by 1.4' (exp(6.51 * 0.05) = 1.38), which is consistent with uM, the ADC exposure unit of the authors' joint-model code ('CM_ADC = C_ADC/MW_ADC*1000'); 'mM' is read as a misprint. Set to 0 before the second dose.",
      source_name = "Ctrough_ADC"
    ),
    TUMTP_NSCLC = list(
      description = "Non-squamous NSCLC expansion-cohort indicator, 1 = patient in a non-squamous NSCLC cohort, 0 = other tumour type.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Cerou 2026 Table S3 'betaLungCohort (Yes) = -0.63'; Results: 'nsq NSCLC tumor type tended to have lower progression risk'. Table 2's Phase I 'Lung cohort' Yes/No rows appear swapped (the 92 nsq NSCLC patients are listed under 'No' while the Phase III all-NSCLC arm is 'Yes'); the indicator follows the text. Small-cell lung cancer patients are 0.",
      source_name = "LungCohort"
    ),
    ALPR = list(
      description = "Baseline serum alkaline phosphatase divided by the laboratory upper limit of normal. Log-transformed and centred on 0.863.",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table S3 'betalogtALKN = 0.32'. Centring from the Phase I Data S2 project 'logtALKN = log(ALKN/0.863)' (same N = 254 population).",
      source_name = "ALKN"
    ),
    T_DIAG_CANCER = list(
      description = "Time from cancer diagnosis to the first dose. Log-transformed and centred on 2.333 months (71.0 days).",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table S3 'betalogtDURATION = -0.27'; Table 2 'Time from diagnosis to 1st dose (months)', Phase I median 2.33; Data S2 'logtDURATION = log(DURATION/2.333)'. The model converts days to months by dividing by 30.4375.",
      source_name = "DURATION"
    ),
    TUM_SLD = list(
      description = "Baseline sum of the longest diameters of the target lesions. Log-transformed and centred on 84 mm.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table S3 'betalogtTSBASE = 0.32'; Table 2 Phase I median 84 mm; Data S2 'logtTSBASE = log(TSBASE/84)'.",
      source_name = "TSBASE"
    ),
    N_PRIOR_LINES_GE3 = list(
      description = "Indicator of three or more prior anticancer regimens, 1 = >= 3, 0 = < 3 (reference).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Cerou 2026 Table S3 'beta NPRIOR (3 or 4) = 0.75'; Table 2 splits 'Nprior' as < 3 vs >= 3 (94.5% of Phase I patients had >= 3).",
      source_name = "NPRIOR"
    )
  )

  population <- list(
    n_subjects = 254,
    n_studies = 1,
    age_range = "31-91 years (median 62)",
    weight_range = "not reported; body mass index 14.6-40.8 kg/m^2 (median 24.1)",
    sex_female_pct = 38.6,
    race_ethnicity = "82.3% Caucasian, 17.7% Asian",
    disease_state = "Advanced solid tumours expressing CEACAM5: non-squamous NSCLC (high or moderate CEACAM5), colorectal, gastric and small-cell lung cancer, plus a mixed-tumour dose-escalation phase.",
    dose_range = "5-190 mg/m^2 IV (Q2W, Q3W, or a loading dose then 100 mg/m^2 Q2W); 100 mg/m^2 Q2W in the expansion cohorts.",
    regions = "Multinational (TED13751 / NCT02187848).",
    notes = "Cerou 2026 Tables 1-2. Time-since-diagnosis median 2.33 months (range 0.33-16.99); number of prior regimens median 3 (range 1-10)."
  )

  ini({
    lscale_haz <- log(69.84); label("Scale of the log-logistic baseline hazard of progression (day)") # Cerou 2026 Table S3: Te = 69.84 day (RSE 2.89%)
    lshape_haz <- log(2.4); label("Shape of the log-logistic baseline hazard of progression (unitless)") # Cerou 2026 Table S3: s = 2.4 (RSE NaN)
    cov_ctrough_haz <- -6.51; label("Log-hazard change per uM of previous-cycle ADC Ctrough (1/uM)") # Cerou 2026 Table S3: beta Ctrough = -6.51 (RSE 29.9%)
    cov_tumtp_nsclc_haz <- -0.63; label("Log hazard ratio for the non-squamous NSCLC cohort (unitless)") # Cerou 2026 Table S3: betaLungCohort (Yes) = -0.63 (RSE 24.7%)
    cov_alpr_haz <- 0.32; label("Power exponent of normalized alkaline phosphatase on the hazard (unitless)") # Cerou 2026 Table S3: betalogtALKN = 0.32 (RSE 36.8%)
    cov_t_diag_cancer_haz <- -0.27; label("Power exponent of time since diagnosis on the hazard (unitless)") # Cerou 2026 Table S3: betalogtDURATION = -0.27 (RSE 36.8%)
    cov_tum_sld_haz <- 0.32; label("Power exponent of baseline sum of target-lesion diameters on the hazard (unitless)") # Cerou 2026 Table S3: betalogtTSBASE = 0.32 (RSE 34.9%)
    cov_n_prior_lines_ge3_haz <- 0.75; label("Log hazard ratio for >= 3 vs < 3 prior regimens (unitless)") # Cerou 2026 Table S3: beta NPRIOR (3 or 4) = 0.75 (RSE 21.1%)
  })

  model({
    scale_haz <- exp(lscale_haz)
    shape_haz <- exp(lshape_haz)

    # Log-logistic baseline hazard in time since the first dose (t = 0);
    # Table S3 'h (-) 1.0' is a hazard multiplier fixed to 1.
    haz0 <- (shape_haz / scale_haz) * (t / scale_haz)^(shape_haz - 1) / (1 + (t / scale_haz)^shape_haz)
    lhr <- cov_ctrough_haz * CTROUGH +
      cov_tumtp_nsclc_haz * TUMTP_NSCLC +
      cov_alpr_haz * log(ALPR / 0.863) +
      cov_t_diag_cancer_haz * log((T_DIAG_CANCER / 30.4375) / 2.333) +
      cov_tum_sld_haz * log(TUM_SLD / 84) +
      cov_n_prior_lines_ge3_haz * N_PRIOR_LINES_GE3
    haz <- haz0 * exp(lhr)

    d/dt(cumhaz) <- haz
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)
  })
}
