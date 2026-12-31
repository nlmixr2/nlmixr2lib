Bei_2020_nivolumab_ae_dcd <- function() {
  description <- paste0(
    "Logistic-regression exposure-response model (Bei 2020) for the ",
    "probability of an adverse event leading to discontinuation (excluding ",
    "disease progression) or death (AE-DC/D) with nivolumab monotherapy, ",
    "refitted after adding Japanese patients to the global BMS exposure- ",
    "response data. Exposure enters as the nivolumab average concentration ",
    "over the first 28 days (Cavgd28; CAV, ug/mL, natural log). NO INTERCEPT ",
    "IS PRINTED anywhere in the paper or its supplement, so the model returns ",
    "the RELATIVE log-odds lor and the odds ratio odds_ratio = exp(lor) ",
    "against a reference patient with every covariate term at zero; only ",
    "ratios between two covariate settings (for example 240 mg versus 3 mg/kg ",
    "every 2 weeks in the same patient) are meaningful, and an absolute ",
    "probability needs an intercept the user supplies. No ODE, no PK layer ",
    "(exposure and baseline clearance are data from ",
    "modellib('Bajaj_2017_nivolumab')), no random effect and no residual ",
    "error."
  )
  reference <- paste0(
    "Bei D, Osawa M, Uemura S, Ohno T, Gobburu J, Roy A, Hasegawa M. Benefit- ",
    "risk assessment of nivolumab 240 mg flat dose relative to 3 mg/kg Q2W ",
    "regimen in Japanese patients with advanced cancers. Cancer Sci. ",
    "2020;111(2):528-535. doi:10.1111/cas.14252. PMCID PMC7004547. ",
    "Correction: Cancer Sci. 2021;112(5):2063. doi:10.1111/cas.14893 ",
    "(corrects the patient count of the ORR model only; no coefficient ",
    "changes). Coefficients are transcribed from Supplementary Table S3. The ",
    "Cavgd28 exposures and baseline clearances came from the nivolumab ",
    "population PK model packaged as modellib('Bajaj_2017_nivolumab')."
  )
  vignette <- "Bei_2020_nivolumab_japanese_flat_dose"
  units <- list(
    time = "n/a (logistic regression of a binary outcome over the study; no time axis)",
    dosing = "n/a (no dose events; exposure enters as the CAV data column)",
    concentration = "odds_ratio (odds ratio of the event against the all-zero reference patient, unitless; also lor, the log odds ratio)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted nivolumab average serum concentration over the first 28 days (Cavgd28)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Cavgd28 = AUC(0-28 days) / 28, i.e. the time-averaged concentration over the first two every-2-weeks doses, from the maximum a posteriori individual parameters of the nivolumab population PK model (Bajaj 2017 lineage; Methods). Enters on the NATURAL-LOG scale, uncentred (Methods: 'The E-R analyses used log-transformed Cavgd28'). Japanese geometric means 32.5 ug/mL at 3 mg/kg every 2 weeks and 44.6 ug/mL at 240 mg every 2 weeks (Table 1).",
      source_name = "Cavgd28"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the logit / log-hazard, per kg, uncentred.",
      source_name = "Body weight"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the logit / log-hazard, per year, uncentred.",
      source_name = "Age"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG 0)",
      notes = "Printed as 'Performance score (>0:0)', 'ECOG PS (>0:0)' or 'ECOG (>0:0)'.",
      source_name = "Performance status"
    ),
    LINE_1L = list(
      description = "First-line-therapy indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (first line) is the paper's reference; the canonical 0 = second line or later carries the coefficient",
      notes = "Table S3 row 'Line of therapy (>1:1)', applied as the coefficient times (1 - LINE_1L).",
      source_name = "Line of therapy"
    ),
    TUMTP_NSCLC_SQUAM = list(
      description = "Squamous non-small-cell lung cancer indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S3 row 'Tumor type (SQ-NSCLC vs. MEL)'. The seven tumour-type indicators are mutually exclusive; all 0 selects melanoma, the reference.",
      source_name = "Tumor type"
    ),
    TUMTP_NSCLC_NONSQUAM = list(
      description = "Non-squamous non-small-cell lung cancer indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S3 row 'Tumor type (NSQ-NSCLC vs. MEL)'. The seven tumour-type indicators are mutually exclusive; all 0 selects melanoma, the reference.",
      source_name = "Tumor type"
    ),
    TUMTP_RCC = list(
      description = "Renal cell carcinoma indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S3 row 'Tumor type (RCC vs. MEL)'. The seven tumour-type indicators are mutually exclusive; all 0 selects melanoma, the reference.",
      source_name = "Tumor type"
    ),
    TUMTP_SCCHN = list(
      description = "Squamous cell carcinoma of the head and neck indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S3 row 'Tumor type (SCCHN vs. MEL)'. The seven tumour-type indicators are mutually exclusive; all 0 selects melanoma, the reference.",
      source_name = "Tumor type"
    ),
    TUMTP_BLADDER = list(
      description = "Urothelial carcinoma indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S3 row 'Tumor type (UC vs. MEL)'. The seven tumour-type indicators are mutually exclusive; all 0 selects melanoma, the reference.",
      source_name = "Tumor type"
    ),
    TUMTP_HODGKIN_CLASSICAL = list(
      description = "Classical Hodgkin lymphoma indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S3 row 'Tumor type (cHL vs. MEL)'. The seven tumour-type indicators are mutually exclusive; all 0 selects melanoma, the reference.",
      source_name = "Tumor type"
    ),
    TUMTP_OTHER = list(
      description = "Other tumour types indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S3 row 'Tumor type (other vs. MEL)'. The seven tumour-type indicators are mutually exclusive; all 0 selects melanoma, the reference.",
      source_name = "Tumor type"
    ),
    CLI = list(
      description = "Baseline (first-dose) posthoc nivolumab clearance from the nivolumab population PK model",
      units = "L/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply in the canonical L/h; the model multiplies by 1000 because the coefficient is printed per mL/h ('Clearance (mL/h)' / 'Baseline clearance (mL/h)'). Linear and uncentred. The Bajaj 2017 reference-patient baseline clearance is about 9.4 mL/h (0.0094 L/h).",
      source_name = "Baseline clearance"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2833L,
    n_studies = NA_integer_,
    age_range = "not reported for the pooled safety set",
    weight_range = "Japanese subset 33-105 kg (median 57.3; Figure S1); not reported for the global subset",
    disease_state = "Pooled advanced solid tumours and classical Hodgkin lymphoma treated with nivolumab monotherapy: melanoma (reference), squamous and non-squamous NSCLC, RCC, SCCHN, urothelial carcinoma, cHL and other tumours",
    dose_range = "Nivolumab 0.1-10 mg/kg IV every 2 weeks (20 mg/kg in ONO-4538-01; 2 mg/kg every 3 weeks in ONO-4538-02)",
    regions = "Global CheckMate studies plus five Japanese regional studies (ONO-4538-01, -02, -05, -06, -08)",
    notes = "The global safety model (2560 patients) was refitted with 273 Japanese patients from 9 studies (Table S1; Methods). The paper gives no demographic table for the pooled set; tumour-type counts are not printed."
  )

  ini({
    # ==================================================================
    # Bei 2020 Supplementary Table S3 'Variable estimates for safety'.
    # Each row prints the estimate (log-odds scale), its SE, the RSE
    # and the odds ratio exp(estimate); the estimates are
    # transcribed as printed. No intercept (beta0 of the Methods
    # equation) is printed, so none is encoded; see the vignette.
    # No IIV, no residual error and no observation endpoint.
    # ==================================================================
    cov_cav_logit <- 0.211; label("Log odds ratio per unit natural-log Cavgd28 (unitless)") # Table S3, log(Cavgd28) (ug/mL): 0.211 (SE 0.133; OR 1.23)
    cov_wt_logit <- -0.024; label("Log odds ratio per kg of baseline body weight (1/kg)") # Table S3, Body weight (kg): -0.024 (SE 0.003; OR 0.98)
    cov_age_logit <- 0.01; label("Log odds ratio per year of age (1/year)") # Table S3, Age (year): 0.010 (SE 0.004; OR 1.01)
    cov_ecog_ge1_logit <- 0.55; label("Log odds ratio for ECOG performance status >= 1 versus 0 (unitless)") # Table S3, Performance score (>0:0): 0.550 (SE 0.109; OR 1.73)
    cov_line_2l_plus_logit <- 0.495; label("Log odds ratio for second-or-later line versus first line (unitless)") # Table S3, Line of therapy (>1:1): 0.495 (SE 0.245; OR 1.64)
    cov_tumtp_nsclc_squam_logit <- 0.289; label("Log odds ratio for squamous NSCLC versus melanoma (unitless)") # Table S3, Tumor type (SQ-NSCLC vs. MEL): 0.289 (SE 0.188; OR 1.33)
    cov_tumtp_nsclc_nonsquam_logit <- 0.213; label("Log odds ratio for non-squamous NSCLC versus melanoma (unitless)") # Table S3, Tumor type (NSQ-NSCLC vs. MEL): 0.213 (SE 0.183; OR 1.24)
    cov_tumtp_rcc_logit <- -0.302; label("Log odds ratio for renal cell carcinoma versus melanoma (unitless)") # Table S3, Tumor type (RCC vs MEL): -0.302 (SE 0.179; OR 0.74)
    cov_tumtp_scchn_logit <- 0.107; label("Log odds ratio for SCCHN versus melanoma (unitless)") # Table S3, Tumor type (SCCHN vs. MEL): 0.107 (SE 0.218; OR 1.11)
    cov_tumtp_bladder_logit <- 0.636; label("Log odds ratio for urothelial carcinoma versus melanoma (unitless)") # Table S3, Tumor type (UC vs. MEL): 0.636 (SE 0.183; OR 1.89)
    cov_tumtp_hodgkin_classical_logit <- -1.369; label("Log odds ratio for classical Hodgkin lymphoma versus melanoma (unitless)") # Table S3, Tumor type (cHL vs. MEL): -1.369 (SE 0.328; OR 0.25)
    cov_tumtp_other_logit <- 0.485; label("Log odds ratio for other tumour types versus melanoma (unitless)") # Table S3, Tumor type (other vs. MEL): 0.485 (SE 0.264; OR 1.62)
    cov_cli_logit <- 0.157; label("Log odds ratio per mL/h of baseline nivolumab clearance (1/(mL/h))") # Table S3, Clearance (mL/h): 0.157 (SE 0.016; OR 1.17)
  })

  model({
    # Unit conversions and derived indicators: canonical covariate
    # columns -> the units and levels the table prints.
    cli_mlh <- CLI * 1000

    # Linear predictor against the all-zero reference patient. Only
    # differences in lor between two covariate settings are meaningful.
    lor <- cov_cav_logit * log(CAV) +
      cov_wt_logit * WT +
      cov_age_logit * AGE +
      cov_ecog_ge1_logit * ECOG_GE1 +
      cov_line_2l_plus_logit * (1 - LINE_1L) +
      cov_tumtp_nsclc_squam_logit * TUMTP_NSCLC_SQUAM +
      cov_tumtp_nsclc_nonsquam_logit * TUMTP_NSCLC_NONSQUAM +
      cov_tumtp_rcc_logit * TUMTP_RCC +
      cov_tumtp_scchn_logit * TUMTP_SCCHN +
      cov_tumtp_bladder_logit * TUMTP_BLADDER +
      cov_tumtp_hodgkin_classical_logit * TUMTP_HODGKIN_CLASSICAL +
      cov_tumtp_other_logit * TUMTP_OTHER +
      cov_cli_logit * cli_mlh

    odds_ratio <- exp(lor)
  })
}
