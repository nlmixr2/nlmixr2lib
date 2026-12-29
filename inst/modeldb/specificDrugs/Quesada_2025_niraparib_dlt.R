Quesada_2025_niraparib_dlt <- function() {
  description <- paste(
    "Multivariable Cox proportional-hazards exposure-safety model for the",
    "time to first dose-limiting toxicity (DLT: any toxicity leading to dose",
    "reduction or to temporary or permanent discontinuation) in women with",
    "platinum-sensitive recurrent ovarian cancer on niraparib maintenance",
    "(Quesada 2025, NiQoLe ancillary PK-PD analysis, n = 44). The exposure",
    "driver CTROUGH is the model-predicted niraparib steady-state trough",
    "(Cmin,ss) at day 8 from the companion population PK model",
    "Quesada_2025_niraparib, and it enters only through the fourth-quartile",
    "threshold of 686 ng/mL: patients at or above it have an 8.74-fold",
    "hazard of DLT, adjusted for BMI >= 25 kg/m^2 (HR 0.26) and for the",
    "200 mg versus 300 mg starting dose (HR 0.89). A Cox regression is",
    "semiparametric, so the baseline hazard is unspecified by construction:",
    "the model returns the RELATIVE hazard hr against the reference patient",
    "(Cmin,ss below 686 ng/mL, BMI below 25 kg/m^2, 300 mg starting dose),",
    "not an absolute survivor function. Algebraic and deterministic (no ODE",
    "state, no dose input, no IIV, no residual error).",
    sep = " "
  )
  reference <- paste(
    "Quesada S, Puszkiel A, Jouinot A, Thomas R, Kalbacher E, Follana P,",
    "Hardy-Bessard AC, Brachet PE, Combe P, Selle F, Lebreton C, Fournel P,",
    "Mille D, Alexandre J, Grellety T, Emambux S, Le Roux D, Spaeth D,",
    "Fabbro M, Joly F, Blanchet B. Exposure-response relationship of",
    "niraparib in maintenance therapy for recurrent ovarian cancer:",
    "ancillary analysis of the French GINECO-NiQoLe study.",
    "ESMO Open. 2025;10(5):105054. doi:10.1016/j.esmoop.2025.105054.",
    "Hazard ratios from Supplementary Table S3 (multivariate analysis);",
    "the CTROUGH covariate comes from modellib('Quesada_2025_niraparib').",
    sep = " "
  )
  vignette <- "Quesada_2025_niraparib"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are unspecified by the method; the source analysis measured time in days from the start of niraparib)",
    dosing = "n/a (exposure-response model; niraparib exposure enters as the CTROUGH covariate, not as a dose record)",
    concentration = "hr (hazard of a first dose-limiting toxicity relative to the reference patient, unitless); not a drug concentration"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Model-predicted niraparib steady-state trough plasma concentration (Cmin,ss) at day 8 after the start of treatment",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "(a) TOTAL niraparib plasma concentration.",
        "(b) Landmark: day 8 after the first dose, at the starting dose;",
        "one time-fixed value per patient over the whole follow-up.",
        "(c) Computed in Simulx from the individual post hoc CL/F and V/F",
        "of the population PK model in the same paper",
        "(modellib('Quesada_2025_niraparib')), because the plasma samples",
        "were drawn at random times in the dosing interval (Methods,",
        "Population PK analysis).",
        "The model consumes this column ONLY through the indicator",
        "(CTROUGH >= ctrough_cut), with ctrough_cut = 686 ng/mL, the lower",
        "bound of the fourth quartile of the day-8 Cmin,ss distribution",
        "(median 438, IQR 365-686 ng/mL, n = 49)."
      ),
      source_name = "Cmin,ss at day 8 (D8)"
    ),
    BMI = list(
      description = "Baseline body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Consumed only through the indicator (BMI >= bmi_cut), bmi_cut = 25 kg/m^2, as Supplementary Table S3 categorises it ('< 25' reference, '>= 25'). The Results text describes the same adjustment as 'BMI >25 kg/m2'; the table form is used.",
      source_name = "Body mass index (kg/m2)"
    ),
    DOSE_LOW = list(
      description = "1 = niraparib starting dose 200 mg once daily (individualised starting dose); 0 = 300 mg once daily",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (300 mg starting dose), the reference row of Supplementary Table S3",
      notes = "The starting dose, not the dose received at the time of the event: later DLT-related reductions in 100 mg steps are not represented. The 200 mg starting dose was assigned when body weight was < 77 kg and/or platelets < 150 G/L.",
      source_name = "Starting dose (mg/day)"
    )
  )

  paper_specific_parameters <- c("bmi_cut")

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 1L,
    n_events = 22L,
    age_range = "median 70.5 years (IQR 65.2-74.8) in the 49-patient PK-PD cohort",
    sex_female_pct = 100,
    disease_state = "Platinum-sensitive recurrent high-grade epithelial ovarian cancer on niraparib maintenance in routine care",
    dose_range = "Niraparib 200 mg (n = 35) or 300 mg (n = 9) orally once daily as the starting dose in the 44-patient DLT analysis set (Table 2)",
    regions = "France (27 sites)",
    notes = "Five of the 49 PK-PD patients were excluded from the DLT analyses because they were followed for less than 3 months without an early DLT. Over the whole follow-up 22 of 44 patients (50%) had a DLT, median onset 128 days; 19 were early DLTs within 3 months, 16 of them haematological (14 thrombocytopenia). Median DLT-free survival was 45 days with Cmin,ss >= 686 ng/mL versus 198 days below it (log-rank P < 0.001, Figure 2A)."
  )

  ini({
    # Supplementary Table S3 'Univariate and multivariate Cox models for
    # risk factor of survival without toxicity (n=44 patients)',
    # multivariate columns. The Results quote the exposure term as
    # 'OR 8.74, 95% CI 3.25-23.47, P < 0.0001' although the table and
    # the method are Cox hazard ratios.
    ctrough_cut <- fixed(686); label("Day-8 niraparib Cmin,ss threshold separating the fourth quartile from Q1-Q3 (ng/mL)") # Results, Exposure-DLT relationship: 'fourth quartile of Cmin,ss (>=686 ng/ml)'
    bmi_cut <- fixed(25); label("Body mass index threshold (kg/m^2)") # Table S3: BMI categories '< 25' (reference) and '>= 25'

    cov_ctrough_cut_haz <- log(8.74); label("Log hazard ratio for a first DLT, day-8 Cmin,ss >= 686 ng/mL versus Q1-Q3 (unitless)") # Table S3 multivariate: Cmin,ss at day 8 Q4 vs Q1-Q3, HR 8.74 (95% CI 3.25-23.47), P < 0.0001
    cov_bmi_cut_haz <- log(0.26); label("Log hazard ratio for a first DLT, BMI >= 25 versus < 25 kg/m^2 (unitless)") # Table S3 multivariate: BMI >= 25, HR 0.26 (95% CI 0.11-0.64), P = 0.003
    cov_dose_low_haz <- log(0.89); label("Log hazard ratio for a first DLT, 200 mg versus 300 mg starting dose (unitless)") # Table S3 multivariate: starting dose 200 vs 300 mg, HR 0.89 (95% CI 0.32-2.50), P = 0.82
  })

  model({
    aboveCut <- (CTROUGH >= ctrough_cut)
    highBmi <- (BMI >= bmi_cut)

    lhr <- cov_ctrough_cut_haz * aboveCut + cov_bmi_cut_haz * highBmi + cov_dose_low_haz * DOSE_LOW
    hr <- exp(lhr)
  })
}
