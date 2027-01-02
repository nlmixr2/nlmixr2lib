See_2024_headNeckSarcoma_os <- function() {
  description <- paste(
    "Parametric log-logistic time-to-event (TTE) model for overall survival",
    "(OS) in patients with head and neck sarcoma (Head and Neck Sarcoma",
    "Assessor, HaNSA), developed in NONMEM 7.5.1 from a retrospective",
    "real-world cohort at the National Cancer Centre Singapore (N = 275,",
    "1985-2023, right-censored at 7 years). The log-logistic baseline hazard",
    "h0(t) = lam * gamma * (lam * t)^(gamma - 1) / (1 + (lam * t)^gamma) is",
    "modulated proportionally by seven baseline patient, disease, and",
    "treatment factors: age centred at 58 years, radiotherapy-associated",
    "disease, surgical resection margins (R0 or R1 vs R2 or no resection),",
    "disease extent (locally advanced or metastatic vs localised), sarcoma",
    "histology (angiosarcoma, rhabdomyosarcoma, or undifferentiated",
    "pleomorphic sarcoma vs other subtypes), radiotherapy dose (high or low",
    "vs none), and chemotherapy use. Time is in years with no drug-dosing",
    "events; the model integrates the instantaneous hazard into the ODE state",
    "cumhaz and exposes overall survival probability sur = exp(-cumhaz).",
    "IMPORTANT -- the published Table 2 parameters combined with",
    "Supplementary Equations S1-S2 yield shorter median OS and lower 7-year",
    "survival than the paper's Figure 3 clinical scenarios and Supplementary",
    "eFigure 1a stratified VPC (for example, 30-year-old localised",
    "angiosarcoma with R1 resection gives median OS 2.86 yr vs 4.20 yr",
    "reported in Results, and high-dose radiotherapy benefit in 58-year-old",
    "locally advanced angiosarcoma with R1 resection gives +0.59 yr vs",
    "+1.23 yr reported). All parameter values are transcribed verbatim from",
    "Table 2 without tuning; see the validation vignette's Assumptions and",
    "deviations section for the full comparison.",
    sep = " "
  )

  reference <- paste(
    "See MYS, Goh JJN, Low CE, Yau CE, Ong WS, Wong RX, Mohamed Noor NF,",
    "Mohamed MHBH, Suha JT, Sairi ANH, Goh WL, Woo XY, Yang VS.",
    "Head and Neck Sarcoma Assessor (HaNSA) for treatment decisions using",
    "real-world data. ESMO Real World Data and Digital Oncology.",
    "2024;5:100069. doi:10.1016/j.esmorw.2024.100069.",
    "PMID: 41648653; PMCID: PMC12836604.",
    "Structural equations are Supplementary Material Equations S1-S6;",
    "final parameter estimates are Table 2; cohort demographics are Table 1;",
    "stratified VPC and calibration plot are Supplementary eFigure 1.",
    sep = " "
  )

  vignette <- "See_2024_headNeckSarcoma_os"

  units <- list(
    time = "year",
    dosing = "n/a (no drug-dosing events; surgical resection, radiotherapy dose, and chemotherapy enter as binary treatment indicators)",
    concentration = "n/a (outputs are instantaneous hazard in 1/year, unitless cumulative hazard cumhaz, and unitless overall survival probability sur)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "overall survival cumulative hazard",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE = list(
      description = "Patient age at sarcoma diagnosis.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. Centred at the cohort median of 58 years (IQR 38.5-71.5 years, See 2024 Table 1) inside the proportional-hazards linear predictor: cov_age_haz * (AGE - 58) (Supplementary Equation S1). HR = exp(0.016) = 1.02 per year (Table 2).",
      source_name = "Age"
    ),
    DIS_RT_INDUCED = list(
      description = "Indicator of radiotherapy-associated (radiotherapy-induced) head and neck sarcoma: 1 = yes (most commonly following prior radiotherapy for nasopharyngeal carcinoma or head and neck lymphoma), 0 = no.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not radiotherapy-associated sarcoma)",
      notes = "Time-fixed per subject. Prevalence in the 275-patient cohort: 31/275 (11.3 percent; Table 1). HR = exp(0.786) = 2.19 (Table 2).",
      source_name = "XRTI"
    ),
    TRT_RESECTION_R0 = list(
      description = "Indicator of microscopically negative surgical resection margins (R0) following wide excision surgery: 1 = R0 resection, 0 = not R0.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (R2 or no resection when TRT_RESECTION_R1 is also 0)",
      notes = "Time-fixed per subject. Mutually exclusive with TRT_RESECTION_R1; reference category is R2 or no resection (48.0 percent of cohort). Prevalence of R0: 98/275 (35.6 percent; Table 1). HR = exp(-0.680) = 0.51 (Table 2).",
      source_name = "XRM (R0 resection)"
    ),
    TRT_RESECTION_R1 = list(
      description = "Indicator of microscopically positive surgical resection margins (R1) following wide excision surgery: 1 = R1 resection, 0 = not R1.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (R2 or no resection when TRT_RESECTION_R0 is also 0)",
      notes = "Time-fixed per subject. Mutually exclusive with TRT_RESECTION_R0; reference category is R2 or no resection (48.0 percent of cohort). Prevalence of R1: 45/275 (16.4 percent; Table 1). HR = exp(-0.286) = 0.75 (Table 2).",
      source_name = "XRM (R1 resection)"
    ),
    DIS_LOCALLY_ADVANCED = list(
      description = "Indicator of locally advanced disease extent at diagnosis (attending clinician assessment from staging scans): 1 = locally advanced, 0 = not locally advanced.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (localised disease when MET_GE1 is also 0)",
      notes = "Time-fixed per subject. Mutually exclusive with MET_GE1; reference category is localised disease (195/275 = 70.9 percent). Prevalence of locally advanced disease: 39/275 (14.2 percent; Table 1). HR = exp(0.211) = 1.23 (Table 2).",
      source_name = "XDE (Locally advanced)"
    ),
    MET_GE1 = list(
      description = "Indicator of metastatic disease at diagnosis: 1 = metastatic disease present at diagnosis, 0 = no metastatic disease at diagnosis.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (localised disease when DIS_LOCALLY_ADVANCED is also 0)",
      notes = "Time-fixed per subject. Mutually exclusive with DIS_LOCALLY_ADVANCED; reference category is localised disease (70.9 percent). Prevalence of metastatic disease: 41/275 (14.9 percent; Table 1). HR = exp(2.50) = 12.18 (Table 2; multivariable Cox HR 4.49).",
      source_name = "XDE (Metastasis)"
    ),
    TUMTP_ANGIOSARCOMA = list(
      description = "Indicator of angiosarcoma histology (including epithelioid hemangioendothelioma per Supplementary eTable 1): 1 = angiosarcoma, 0 = other sarcoma subtype.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pooled other low-frequency sarcoma histologies when TUMTP_RHABDOMYOSARCOMA and TUMTP_UPS are also 0)",
      notes = "Time-fixed per subject. Mutually exclusive with TUMTP_RHABDOMYOSARCOMA and TUMTP_UPS. Prevalence: 91/275 (33.1 percent; Table 1). HR = exp(0.758) = 2.13 (Table 2).",
      source_name = "XHisto (Angiosarcoma)"
    ),
    TUMTP_RHABDOMYOSARCOMA = list(
      description = "Indicator of rhabdomyosarcoma histology (alveolar, embryonal, pleomorphic, spindle cell, or unspecified per Supplementary eTable 1): 1 = rhabdomyosarcoma, 0 = other sarcoma subtype.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pooled other low-frequency sarcoma histologies when TUMTP_ANGIOSARCOMA and TUMTP_UPS are also 0)",
      notes = "Time-fixed per subject. Mutually exclusive with TUMTP_ANGIOSARCOMA and TUMTP_UPS. Prevalence: 33/275 (12.0 percent; Table 1). HR = exp(0.590) = 1.80 (Table 2).",
      source_name = "XHisto (Rhabdomyosarcoma)"
    ),
    TUMTP_UPS = list(
      description = "Indicator of undifferentiated pleomorphic sarcoma (UPS, formerly malignant fibrous histiocytoma, MFH) histology: 1 = UPS, 0 = other sarcoma subtype.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pooled other low-frequency sarcoma histologies when TUMTP_ANGIOSARCOMA and TUMTP_RHABDOMYOSARCOMA are also 0)",
      notes = "Time-fixed per subject. Mutually exclusive with TUMTP_ANGIOSARCOMA and TUMTP_RHABDOMYOSARCOMA. Prevalence: 24/275 (8.7 percent; Table 1). HR = exp(1.484) = 4.41 (Table 2).",
      source_name = "XHisto (UPS/MFH)"
    ),
    TRT_RADIOTHERAPY_HIGH = list(
      description = "Indicator of high-dose radiotherapy (50-66 Gy in 25-33 fractions per Supplementary eTable 1): 1 = high-dose radiotherapy received, 0 = not high-dose.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no radiotherapy when TRT_RADIOTHERAPY_LOW is also 0)",
      notes = "Time-fixed per subject. Mutually exclusive with TRT_RADIOTHERAPY_LOW; reference category is no radiotherapy (166/275; Table 1 prints 60.8 percent). Prevalence of high-dose radiotherapy: 48/275 (17.5 percent; Table 1). HR = exp(-0.390) = 0.68 (Table 2).",
      source_name = "XRTDose (High)"
    ),
    TRT_RADIOTHERAPY_LOW = list(
      description = "Indicator of low-dose radiotherapy (8-30 Gy in 1-10 fractions per Supplementary eTable 1): 1 = low-dose radiotherapy received, 0 = not low-dose.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no radiotherapy when TRT_RADIOTHERAPY_HIGH is also 0)",
      notes = "Time-fixed per subject. Mutually exclusive with TRT_RADIOTHERAPY_HIGH; reference category is no radiotherapy. Prevalence of low-dose radiotherapy: 61/275 (22.2 percent; Table 1). HR = exp(-0.075) = 0.93 (Table 2).",
      source_name = "XRTDose (Low)"
    ),
    TRT_CHEMOTHERAPY = list(
      description = "Indicator of systemic chemotherapy administered for head and neck sarcoma: 1 = chemotherapy given, 0 = no chemotherapy given.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no chemotherapy given)",
      notes = "Time-fixed per subject. Prevalence: 90/275 (32.7 percent; Table 1). Retained in the final model regardless of statistical significance on univariable Cox analysis per study design (Methods). HR = exp(-0.223) = 0.80 (Table 2).",
      source_name = "XChemo"
    )
  )

  # Baseline and treatment covariates collected in Supplementary eTable 1 and
  # screened in univariable Cox / collinearity selection (eTable 2, eFigure 3)
  # but excluded from the final OS parametric TTE model.
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex (122/275 = 44.4 percent; Table 1).",
      units = "(binary)",
      type = "binary",
      notes = "Screened in Supplementary eTable 1; not retained in the final multivariable OS model."
    ),
    RACE = list(
      description = "Self-reported ethnicity (Chinese 73.5 percent, Indian 5.8 percent, Malay 5.8 percent, Others 14.9 percent; Table 1).",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened in Supplementary eTable 1; not retained in the final multivariable OS model."
    ),
    ECOG = list(
      description = "Eastern Cooperative Oncology Group performance status (grades 0-4; eTable 1).",
      units = "(score)",
      type = "categorical",
      notes = "Screened in Supplementary eTable 1; excluded during feature selection (missingness >= 50 percent or non-significance)."
    ),
    PRIMARY_SITE = list(
      description = "Anatomical site of primary head and neck sarcoma (bone, upper aerodigestive tract, skin, scalp, face/parotids/jaw, neck; eTable 1).",
      units = "(categorical)",
      type = "categorical",
      notes = "Correlated with histology and resection margins (eTable 2); no longer significant after adjusting for resection margins in multivariable Cox regression (eFigure 3), so excluded in favour of histology and resection margins."
    ),
    MET_LOCATION = list(
      description = "Location of metastasis at diagnosis (none, lymph nodes, distant sites; eTable 1).",
      units = "(categorical)",
      type = "categorical",
      notes = "Excluded for collinearity with disease extent (eTable 2)."
    ),
    GRADE = list(
      description = "FNCLCC histological grade (G1 low, G2 moderate, G3 high; eTable 1).",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened in Supplementary eTable 1; not retained in the final OS model."
    ),
    TUMSZ = list(
      description = "Tumour size dichotomised at 5 cm (< 5 cm vs >= 5 cm; eTable 1).",
      units = "(binary)",
      type = "binary",
      notes = "Excluded for collinearity with disease extent (eTable 2)."
    ),
    WIDE_EXCISION = list(
      description = "Wide excision surgery received (yes vs no/biopsy only; eTable 1).",
      units = "(binary)",
      type = "binary",
      notes = "Excluded in favour of resection margins (R0/R1/R2), which provide greater granularity (eTable 2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 275L,
    n_studies = 1L,
    age_range = "median 58 years (IQR 38.5-71.5 years; full min-max not reported; See 2024 Table 1)",
    age_median = "58 years",
    weight_range = "not reported",
    sex_female_pct = 44.4,
    race_ethnicity = c(Chinese = 73.5, Indian = 5.8, Malay = 5.8, Others = 14.9),
    disease_state = paste(
      "Histologically confirmed head and neck sarcoma (HNS; primary lesion",
      "above the clavicles, excluding cranial vault and spinal column)",
      "treated at the National Cancer Centre Singapore (1985-2023).",
      "Disease extent: localised 70.9 percent, locally advanced 14.2 percent,",
      "metastatic 14.9 percent. Radiotherapy-associated sarcoma: 11.3 percent.",
      "Histology: angiosarcoma 33.1 percent, rhabdomyosarcoma 12.0 percent,",
      "UPS 8.7 percent, others 46.2 percent (Table 1).",
      sep = " "
    ),
    dose_range = paste(
      "Multimodal clinical care (Table 1; Supplementary eTable 1): surgical",
      "resection margins R0 35.6 percent, R1 16.4 percent, R2 or no resection",
      "48.0 percent; chemotherapy given 32.7 percent; radiotherapy high dose",
      "(50-66 Gy in 25-33 fractions) 17.5 percent, low dose (8-30 Gy in",
      "1-10 fractions) 22.2 percent, none 60.8 percent (Table 1 prints 60.8",
      "percent for 166/275 = 60.4 percent).",
      sep = " "
    ),
    regions = "Singapore (National Cancer Centre Singapore; regional Southeast Asian quaternary referral centre)",
    notes = paste(
      "286 HNS patients screened in the NCCS database; 275 met eligibility",
      "criteria. Median follow-up 3.42 years (95 percent CI 2.16-4.29 years);",
      "OS right-censored at last follow-up or 7 years, whichever occurred",
      "earlier. Observed median OS 3.49 years (95 percent CI 2.7-5.3 years);",
      "5-year OS 43.2 percent (95 percent CI 36.2-51.6 percent). Fitted in",
      "NONMEM 7.5.1 via PsN 5.3.0; log-logistic baseline hazard (OFV 595.7)",
      "selected over Weibull (618.9), exponential (624.9), and Gompertz",
      "(626.6). Note: Results prose reports 11.5 percent for Others race",
      "while Table 1 reports n = 41 (14.9 percent), which sums with Chinese,",
      "Indian, and Malay to 275 (100.0 percent).",
      sep = " "
    )
  )

  ini({
    # ========================================================================
    # Final parameter estimates from See 2024 Table 2, 'Parametric time-to-
    # event (TTE) model parameters'. All 12 covariate hazard ratios in Table 2
    # reproduce exp(beta) to two decimal places (1.02, 2.19, 0.51, 0.75,
    # 1.23, 12.18, 2.13, 1.80, 4.41, 0.68, 0.93, 0.80).
    #
    # KNOWN REPRODUCIBILITY DISCREPANCY -- NOT TUNED.
    # Combining Table 2 verbatim with Supplementary Equations S1-S2 yields
    # shorter median OS than the clinical scenarios reported in Results /
    # Figure 3 (e.g., 30-year-old localised angiosarcoma with R1 resection:
    # 2.86 yr vs 4.20 yr; high-dose RT gain in 58-year-old locally advanced
    # angiosarcoma with R1 resection: +0.59 yr vs +1.23 yr) and lower 7-year
    # survival in the R0 and Others strata than Supplementary eFigure 1a.
    # Values are transcribed verbatim without tuning; see vignette Errata.
    # ========================================================================

    # Log-logistic baseline hazard parameters (Supplementary Equation S2)
    lhaz_rate  <- log(0.342); label("Log-logistic baseline-hazard scale parameter lambda (1/year)")  # Table 2, row 'Baseline hazard lambda' = 0.342 (RSE 0.329)
    lhaz_shape <- log(1.61);  label("Log-logistic baseline-hazard shape parameter gamma (unitless)") # Table 2, row 'Baseline hazard gamma' = 1.61 (RSE 0.067)

    # Proportional-hazards covariate log-hazard coefficients (Supplementary Equation S1)
    cov_age_haz                    <-  0.016; label("Log-hazard coefficient per year of age centred at 58 years (1/year)")                                # Table 2, row 'Age' = 0.016 (RSE 0.160; pTTE HR 1.02)
    cov_dis_rt_induced_haz         <-  0.786; label("Log-hazard coefficient for radiotherapy-associated sarcoma (unitless)")                                # Table 2, row 'Radiotherapy-associated Yes' = 0.786 (RSE 0.561; pTTE HR 2.19)
    cov_trt_resection_r0_haz       <- -0.680; label("Log-hazard coefficient for R0 surgical resection vs R2 or no resection (unitless)")                    # Table 2, row 'Resection margins R0 resection' = -0.680 (RSE 0.138; pTTE HR 0.51)
    cov_trt_resection_r1_haz       <- -0.286; label("Log-hazard coefficient for R1 surgical resection vs R2 or no resection (unitless)")                    # Table 2, row 'Resection margins R1 resection' = -0.286 (RSE 0.840; pTTE HR 0.75)
    cov_dis_locally_advanced_haz   <-  0.211; label("Log-hazard coefficient for locally advanced vs localised disease (unitless)")                          # Table 2, row 'Disease extent Locally advanced' = 0.211 (RSE 1.56; pTTE HR 1.23)
    cov_met_ge1_haz                <-  2.50;  label("Log-hazard coefficient for metastatic vs localised disease (unitless)")                                # Table 2, row 'Disease extent Metastatic' = 2.50 (RSE 0.410; pTTE HR 12.18)
    cov_tumtp_angiosarcoma_haz     <-  0.758; label("Log-hazard coefficient for angiosarcoma vs other histologies (unitless)")                              # Table 2, row 'Histology Angiosarcoma' = 0.758 (RSE 0.608; pTTE HR 2.13)
    cov_tumtp_rhabdomyosarcoma_haz <-  0.590; label("Log-hazard coefficient for rhabdomyosarcoma vs other histologies (unitless)")                          # Table 2, row 'Histology Rhabdomyosarcoma' = 0.590 (RSE 0.865; pTTE HR 1.80)
    cov_tumtp_ups_haz              <-  1.484; label("Log-hazard coefficient for undifferentiated pleomorphic sarcoma vs other histologies (unitless)")      # Table 2, row 'Histology Undifferentiated pleiomorphic sarcoma' = 1.484 (RSE 0.517; pTTE HR 4.41)
    cov_trt_radiotherapy_high_haz  <- -0.390; label("Log-hazard coefficient for high-dose radiotherapy vs none (unitless)")                                 # Table 2, row 'Radiotherapy dose High' = -0.390 (RSE 0.464; pTTE HR 0.68)
    cov_trt_radiotherapy_low_haz   <- -0.075; label("Log-hazard coefficient for low-dose radiotherapy vs none (unitless)")                                  # Table 2, row 'Radiotherapy dose Low' = -0.075 (RSE 2.93; pTTE HR 0.93)
    cov_trt_chemotherapy_haz       <- -0.223; label("Log-hazard coefficient for chemotherapy given vs not given (unitless)")                                # Table 2, row 'Chemotherapy given Yes' = -0.223 (RSE 0.771; pTTE HR 0.80)

    # No IIV and no residual error: parametric TTE model fit via exact
    # event-density / survivor likelihood in NONMEM without random effects
    # (Table 2 reports no OMEGA or SIGMA parameters).
  })

  model({
    haz_rate  <- exp(lhaz_rate)
    haz_shape <- exp(lhaz_shape)

    # Log-logistic baseline hazard (Supplementary Material Equation S2).
    # With alfa_haz = 1.61 > 1, (lam_haz * t)^(alfa_haz - 1) is finite and
    # equals 0 at t = 0 without a small-time offset.
    haz0 <- (haz_rate * haz_shape * (haz_rate * t)^(haz_shape - 1)) /
      (1 + (haz_rate * t)^haz_shape)

    # Proportional-hazards covariate linear predictor (Supplementary
    # Material Equation S1; age centred at cohort median 58 years, Table 1).
    lhr <- cov_age_haz * (AGE - 58) +
      cov_dis_rt_induced_haz * DIS_RT_INDUCED +
      cov_trt_resection_r0_haz * TRT_RESECTION_R0 +
      cov_trt_resection_r1_haz * TRT_RESECTION_R1 +
      cov_dis_locally_advanced_haz * DIS_LOCALLY_ADVANCED +
      cov_met_ge1_haz * MET_GE1 +
      cov_tumtp_angiosarcoma_haz * TUMTP_ANGIOSARCOMA +
      cov_tumtp_rhabdomyosarcoma_haz * TUMTP_RHABDOMYOSARCOMA +
      cov_tumtp_ups_haz * TUMTP_UPS +
      cov_trt_radiotherapy_high_haz * TRT_RADIOTHERAPY_HIGH +
      cov_trt_radiotherapy_low_haz * TRT_RADIOTHERAPY_LOW +
      cov_trt_chemotherapy_haz * TRT_CHEMOTHERAPY

    hazard <- haz0 * exp(lhr)

    # Cumulative hazard and overall survival probability (Supplementary
    # Equation S6, with the minus sign restored: S(t) = exp(-cumhaz)).
    d/dt(cumhaz) <- hazard
    cumhaz(0)    <- 0
    sur          <- exp(-cumhaz)
  })
}
