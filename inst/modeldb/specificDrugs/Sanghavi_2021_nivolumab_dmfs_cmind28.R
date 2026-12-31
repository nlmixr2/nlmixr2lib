Sanghavi_2021_nivolumab_dmfs_cmind28 <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-response model for DISTANT-METASTASIS-FREE SURVIVAL (DMFS; event = distant metastasis or death) ",
    "with adjuvant nivolumab 3 mg/kg every 2 weeks after resection of ",
    "melanoma (Sanghavi 2021, CheckMate 238 nivolumab arm, n = 448). ",
    "Exposure enters as Cmind28 (the predicted nivolumab concentration at day 28 (minimum over the first 28 days), i.e. the trough after two doses of 3 mg/kg q2w or after one dose of 480 mg q4w; CTROUGH, ug/mL, linear) and is not a ",
    "significant predictor. Baseline covariates: sex, ECOG performance status, ",
    "tumour PD-L1 >= 5%, prior systemic therapy (line of therapy), melanoma ",
    "M-stage (M1a/M1b and M1c vs M0), age, body weight and natural-log LDH/ULN. ",
    "The model returns the RELATIVE hazard of a DMFS event against the paper's ",
    "forest-plot reference patient. NO BASELINE HAZARD IS ENCODED: the ",
    "semiparametric Cox fit leaves h0(t) unspecified. No ODE, no PK layer, no ",
    "random effect and no residual error. Sibling model with the other ",
    "exposure metric: Sanghavi_2021_nivolumab_dmfs_cmind14."
  )
  reference <- paste(
    "Sanghavi K, Vuppala P, Ivaturi V, Hamuro L, Roy A, Suryawanshi S.",
    "Nivolumab exposure-response analysis for adjuvant treatment of melanoma",
    "supporting a change in posology.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(7):748-758.",
    "doi:10.1002/psp4.12642.",
    "Coefficients are transcribed from Supplementary Table S3; the reference",
    "patient is the one of Figure 2b. Exposures were predicted with the",
    "adjuvant-melanoma nivolumab population PK model with time-invariant",
    "clearance of Hamuro 2019 (Clin Pharmacol Ther 106:1018-1027).",
    sep = " "
  )
  vignette <- "Sanghavi_2021_nivolumab_adjuvant_melanoma"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH data column)",
    concentration = "hr (relative hazard of a DMFS event, unitless; also lhr, the linear predictor)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Predicted nivolumab Cmind28: the predicted nivolumab concentration at day 28 (minimum over the first 28 days), i.e. the trough after two doses of 3 mg/kg q2w or after one dose of 480 mg q4w",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters LINEARLY, centred here at the Figure 2b reference of 42.8 ug/mL (P05-P95 32.6-56.3 ug/mL). Per-patient Cmind28 came from the Hamuro 2019 adjuvant-melanoma population PK model (Sanghavi 2021 Supplemental Methods). Supplementary Table S1 geometric means: Cmind28 42.8 ug/mL (3 mg/kg q2w), 43.3 (240 mg q2w), 36.6 (480 mg q4w); Cmin1 (= Cmind14 for q2w) 24.7 and 25.0 ug/mL for 3 mg/kg q2w and 240 mg q2w.",
      source_name = "Cmind28"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the paper's reference; the canonical 0 = male carries the coefficient",
      notes = "Table S3 row 'Sex (Male:Female)' estimates male against female, so the model applies it as cov_sexm_haz * (1 - SEXF). CheckMate 238 nivolumab arm: 254 male, 194 female (Table 1).",
      source_name = "SEX"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG 0)",
      notes = "Table S3 row 'ECOG PS (> 0:0)'; ECOG 1 in 40 of 448 patients and no patient above 1 (Table 1).",
      source_name = "ECOG PS"
    ),
    PDL1_TUM_POS = list(
      description = "Tumour PD-L1 expression >= 5% indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tumour PD-L1 < 5% or unknown)",
      notes = "Table S3 row 'PD-L1 expression level >= 5% (Positive:Negative/Unknown)': unknown PD-L1 is pooled with negative, so set PDL1_TUM_POS = 0 when the result is missing. Positivity threshold 5% of tumour cells (Table 1 footnote); 150 positive vs 298 negative (Table 1).",
      source_name = "PD-L1"
    ),
    LINE_1L = list(
      description = "First-line-therapy indicator (no prior systemic therapy)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (first line, no prior treatment) is the paper's reference; the canonical 0 = prior treatment carries the coefficient",
      notes = "Table S3 row 'Prior treatment (Yes:No)'; the forest plot labels the same factor 'Line of therapy (2+:1)' and Table 1 counts 434 first-line vs 14 second-line-or-later patients. Applied as cov_line_2l_haz * (1 - LINE_1L).",
      source_name = "Prior treatment"
    ),
    TNM_M1AB = list(
      description = "Melanoma distant-metastasis category M1a or M1b at baseline (AJCC melanoma staging), versus M0",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (M0 when TNM_M1C is also 0)",
      notes = "Table S3 row 'M-stage (M1A/M1B:M0)'; 62 of 448 patients (Table 1). Melanoma M1a = distant skin, subcutaneous or nodal metastasis; M1b = lung metastasis. All patients were treated after surgical resection, so M0 here means resected loco-regional disease and M1 resected distant disease; the paper does not state the AJCC edition. Mutually exclusive with TNM_M1C.",
      source_name = "M-stage"
    ),
    TNM_M1C = list(
      description = "Melanoma distant-metastasis category M1c at baseline (AJCC melanoma staging), versus M0",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (M0 when TNM_M1AB is also 0)",
      notes = "Table S3 row 'M-stage (M1C:M0)'; 20 of 448 patients (Table 1). Melanoma M1c = visceral metastasis other than lung, or any distant metastasis with raised serum LDH. Mutually exclusive with TNM_M1AB.",
      source_name = "M-stage"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the log-hazard, centred here at the Figure 2b reference of 55 years (P05-P95 31-74). Cox coefficients do not depend on centring; the centring only fixes what hr = 1 means.",
      source_name = "Age"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the log-hazard, centred here at the Figure 2b reference of 80 kg (P05-P95 54.4-112).",
      source_name = "Baseline body weight"
    ),
    LDHR = list(
      description = "Baseline lactate dehydrogenase divided by the laboratory upper limit of normal",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as the NATURAL log, Table S3 row 'log(LDH/LDH_ULN)'. Centred at the Figure 2b reference of log(LDHR) = -0.32 (LDHR = 0.7261); the Figure 2 caption gives the untransformed median as 0.73. The natural log is pinned by the forest plot: the printed P05 and P95 effects reproduce only with ln (see the vignette). LDH was missing for 7 of 448 patients (Table 1); the paper does not say how they were handled.",
      source_name = "LDH/LDH_ULN"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 448L,
    n_studies = 1L,
    age_range = "19-83 years (median 55, mean 54.3)",
    weight_range = "39.0-183.4 kg (median 80.0, mean 81.15)",
    sex_female_pct = 43.3,
    race_ethnicity = c(White = 93.97, Asian = 5.36, Other = 0.67),
    disease_state = "Resected melanoma, adjuvant setting (M0 81.7%, M1a/M1b 13.8%, M1c 4.5%); ECOG 0 in 91.1%; tumour PD-L1 >= 5% in 33.5%; first line 96.9%",
    dose_range = "Nivolumab 3 mg/kg IV every 2 weeks (CheckMate 238 nivolumab arm)",
    regions = "Multinational (CheckMate 238)",
    notes = "Baseline characteristics from Sanghavi 2021 Table 1 (nivolumab-treated patients with exposure data, 448 of 452). 169 patients (37.7%) had an RFS event and 151 (33.7%) a DMFS event. Baseline eGFR median 92.21 mL/min/1.73 m^2."
  )

  ini({
    # ==================================================================
    # Sanghavi 2021 Supplementary Table S3, Cmind28 block. Estimates are
    # log-hazard coefficients from a semiparametric Cox model fitted by
    # maximum partial likelihood (Methods, Equation 1); the Hazard ratio
    # column is exp(Estimate). This is the full prespecified-covariate
    # model, which the paper reports and applies without a
    # backward-elimination step. NO BASELINE HAZARD IS ENCODED.
    # ==================================================================
    cov_ctrough_haz <- -0.0016; label("Log hazard ratio per 1 ug/mL of nivolumab Cmind28 (1/(ug/mL))") # Table S3 (Cmind28 model), 'Cmind28 (ug/mL)': -0.0016 (SE 0.0108), HR 0.998 (0.978-1.02)
    cov_sexm_haz <- 0.3611; label("Log hazard ratio for male versus female; log scale (unitless)") # Table S3 (Cmind28 model), 'Sex (Male:Female)': 0.3611 (SE 0.1970), HR 1.435 (0.975-2.111)
    cov_ecog_ge1_haz <- -0.0230; label("Log hazard ratio for ECOG performance status >= 1 versus 0; log scale (unitless)") # Table S3 (Cmind28 model), 'ECOG PS (> 0:0)': -0.0230 (SE 0.2824), HR 0.977 (0.562-1.7)
    cov_pdl1_pos_haz <- -0.6174; label("Log hazard ratio for tumour PD-L1 >= 5% versus < 5% or unknown; log scale (unitless)") # Table S3 (Cmind28 model), 'PD-L1 expression level >= 5% (Positive:Negative/Unknown)': -0.6174 (SE 0.1929), HR 0.539 (0.37-0.787)
    cov_line_2l_haz <- -1.8984; label("Log hazard ratio for prior systemic therapy versus none; log scale (unitless)") # Table S3 (Cmind28 model), 'Prior treatment (Yes:No)': -1.8984 (SE 1.0104), HR 0.15 (0.021-1.085)
    cov_tnm_m1ab_haz <- 0.1585; label("Log hazard ratio for M-stage M1a/M1b versus M0; log scale (unitless)") # Table S3 (Cmind28 model), 'M-stage (M1A/M1B:M0)': 0.1585 (SE 0.2505), HR 1.172 (0.717-1.914)
    cov_tnm_m1c_haz <- 0.4332; label("Log hazard ratio for M-stage M1c versus M0; log scale (unitless)") # Table S3 (Cmind28 model), 'M-stage (M1C:M0)': 0.4332 (SE 0.3478), HR 1.542 (0.78-3.049)
    cov_age_haz <- 0.0151; label("Log hazard ratio per year of age (1/year)") # Table S3 (Cmind28 model), 'Age (years)': 0.0151 (SE 0.0064), HR 1.015 (1.003-1.028)
    cov_wt_haz <- -0.0048; label("Log hazard ratio per kg of baseline body weight (1/kg)") # Table S3 (Cmind28 model), 'Baseline body weight (kg)': -0.0048 (SE 0.0054), HR 0.995 (0.985-1.006)
    cov_log_ldhr_haz <- -0.7204; label("Log hazard ratio per natural-log unit of baseline LDH / ULN (unitless)") # Table S3 (Cmind28 model), 'log(LDH/LDH_ULN)': -0.7204 (SE 0.3691), HR 0.487 (0.236-1.003)
  })

  model({
    # ------------------------------------------------------------------
    # Linear predictor against the Figure 2b reference patient: female,
    # ECOG 0, tumour PD-L1 < 5% or unknown, no prior therapy, M0, 55
    # years, 80 kg, log(LDH/ULN) = -0.32 and Cmind28 = 42.8 ug/mL.
    # The subject hazard is h(t) = h0(t) * hr, with h0 unspecified by the
    # Cox fit.
    # ------------------------------------------------------------------
    lhr <- cov_ctrough_haz * (CTROUGH - 42.8) +
      cov_sexm_haz * (1 - SEXF) +
      cov_ecog_ge1_haz * ECOG_GE1 +
      cov_pdl1_pos_haz * PDL1_TUM_POS +
      cov_line_2l_haz * (1 - LINE_1L) +
      cov_tnm_m1ab_haz * TNM_M1AB +
      cov_tnm_m1c_haz * TNM_M1C +
      cov_age_haz * (AGE - 55) +
      cov_wt_haz * (WT - 80) +
      cov_log_ldhr_haz * (log(LDHR) - (-0.32))

    hr <- exp(lhr)
  })
}
