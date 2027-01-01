Bei_2020_nivolumab_imae_grade2 <- function() {
  description <- paste0(
    "Logistic-regression exposure-response model (Bei 2020) for the ",
    "probability of an immune-mediated adverse event of grade 2 or higher ",
    "(AE-IM Grade 2+) with nivolumab monotherapy, refitted after adding ",
    "Japanese patients to the global BMS exposure-response data. Exposure ",
    "enters as the nivolumab average concentration over the first 28 days ",
    "(Cavgd28; CAV, ug/mL, LINEAR). NO INTERCEPT IS PRINTED anywhere in the ",
    "paper or its supplement, so the model returns the RELATIVE log-odds lor ",
    "and the odds ratio odds_ratio = exp(lor) against a reference patient ",
    "with every covariate term at zero; only ratios between two covariate ",
    "settings (for example 240 mg versus 3 mg/kg every 2 weeks in the same ",
    "patient) are meaningful, and an absolute probability needs an intercept ",
    "the user supplies. No ODE, no PK layer (exposure and baseline clearance ",
    "are data from modellib('Bajaj_2017_nivolumab')), no random effect and no ",
    "residual error."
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
      notes = "Cavgd28 = AUC(0-28 days) / 28 from the nivolumab population PK model (Methods). Enters LINEARLY, uncentred, per ug/mL. Table S3 labels this row 'log(Cavgd28)', but the coefficient (0.006, odds ratio 1.01 per unit) reproduces the Figure 1C shift from 3 mg/kg to 240 mg (+0.01 to +0.02 in every tumour type) only on the linear scale; on the log scale the shift would be +0.0005. See the vignette.",
      source_name = "Cavgd28"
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
    cov_cav_logit <- 0.006; label("Log odds ratio per ug/mL of Cavgd28, linear scale (1/(ug/mL))") # Table S3, row printed 'log(Cavgd28) (ug/mL)': 0.006 (SE 0.002; OR 1.01); applied linearly, see covariateData$CAV
    cov_tumtp_nsclc_squam_logit <- -0.188; label("Log odds ratio for squamous NSCLC versus melanoma (unitless)") # Table S3, Tumor type (SQ-NSCLC vs. MEL): -0.188 (SE 0.17; OR 0.83)
    cov_tumtp_nsclc_nonsquam_logit <- -0.16; label("Log odds ratio for non-squamous NSCLC versus melanoma (unitless)") # Table S3, Tumor type (NSQ-NSCLC vs. MEL): -0.16 (SE 0.16; OR 0.85)
    cov_tumtp_rcc_logit <- 0.533; label("Log odds ratio for renal cell carcinoma versus melanoma (unitless)") # Table S3, Tumor type (RCC vs MEL): 0.533 (SE 0.141; OR 1.7)
    cov_tumtp_scchn_logit <- -0.622; label("Log odds ratio for SCCHN versus melanoma (unitless)") # Table S3, Tumor type (SCCHN vs. MEL): -0.622 (SE 0.228; OR 0.54)
    cov_tumtp_bladder_logit <- 0.205; label("Log odds ratio for urothelial carcinoma versus melanoma (unitless)") # Table S3, Tumor type (UC vs. MEL): 0.205 (SE 0.159; OR 1.23)
    cov_tumtp_hodgkin_classical_logit <- 0.104; label("Log odds ratio for classical Hodgkin lymphoma versus melanoma (unitless)") # Table S3, Tumor type (cHL vs. MEL): 0.104 (SE 0.17; OR 1.11)
    cov_tumtp_other_logit <- -0.149; label("Log odds ratio for other tumour types versus melanoma (unitless)") # Table S3, Tumor type (other vs. MEL): -0.149 (SE 0.259; OR 0.86)
  })

  model({
    # Linear predictor against the all-zero reference patient. Only
    # differences in lor between two covariate settings are meaningful.
    lor <- cov_cav_logit * CAV +
      cov_tumtp_nsclc_squam_logit * TUMTP_NSCLC_SQUAM +
      cov_tumtp_nsclc_nonsquam_logit * TUMTP_NSCLC_NONSQUAM +
      cov_tumtp_rcc_logit * TUMTP_RCC +
      cov_tumtp_scchn_logit * TUMTP_SCCHN +
      cov_tumtp_bladder_logit * TUMTP_BLADDER +
      cov_tumtp_hodgkin_classical_logit * TUMTP_HODGKIN_CLASSICAL +
      cov_tumtp_other_logit * TUMTP_OTHER

    odds_ratio <- exp(lor)
  })
}
