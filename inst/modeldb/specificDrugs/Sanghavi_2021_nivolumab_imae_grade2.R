Sanghavi_2021_nivolumab_imae_grade2 <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-SAFETY model for the TIME TO FIRST GRADE 2 OR HIGHER IMMUNE-MEDIATED ADVERSE EVENT (gr2+ IMAE) ",
    "with nivolumab monotherapy, fitted to a pooled 14-study development ",
    "cohort (Sanghavi 2021, n = 2858: 298 patients with resected melanoma on ",
    "adjuvant nivolumab 3 mg/kg every 2 weeks from CheckMate 238 and 2560 ",
    "patients with advanced tumours on 1-10 mg/kg every 2 or 3 weeks). ",
    "Exposure enters as the natural log of the predicted maximum ",
    "concentration after the first dose (Cmax1; CMAX, ug/mL); higher Cmax1 is a significant predictor (HR 1.179 per natural-log unit, about +19% from the median 58 to the P95 169 ug/mL). ",
    "Baseline covariates: body weight, age, sex, ECOG performance status, ",
    "line of therapy and tumour type (adjuvant melanoma, RCC, squamous and ",
    "non-squamous NSCLC, urothelial carcinoma, classical Hodgkin lymphoma, ",
    "SCCHN and other tumours, against advanced melanoma). The model returns ",
    "the RELATIVE hazard of a first grade 2 or higher immune-mediated adverse event against the paper's ",
    "forest-plot reference patient. NO BASELINE HAZARD IS ENCODED: the ",
    "semiparametric Cox fit leaves h0(t) unspecified. No ODE, no PK layer, no ",
    "random effect and no residual error. Sibling safety model: Sanghavi_2021_nivolumab_ae_grade3."
  )
  reference <- paste(
    "Sanghavi K, Vuppala P, Ivaturi V, Hamuro L, Roy A, Suryawanshi S.",
    "Nivolumab exposure-response analysis for adjuvant treatment of melanoma",
    "supporting a change in posology.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(7):748-758.",
    "doi:10.1002/psp4.12642.",
    "Coefficients are transcribed from Supplementary Table S6; the reference",
    "patient is the one of Figure 3b. Cmax1 was predicted with the",
    "time-invariant-clearance population PK model of Hamuro 2019 (Clin",
    "Pharmacol Ther 106:1018-1027) for adjuvant melanoma and the",
    "time-varying-clearance model of Bajaj 2017 / Zhao 2020 for the other",
    "tumour types (Supplemental Methods; see modellib('Bajaj_2017_nivolumab')).",
    sep = " "
  )
  vignette <- "Sanghavi_2021_nivolumab_adjuvant_melanoma"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method)",
    dosing = "n/a (no dose events; exposure enters as the CMAX data column)",
    concentration = "hr (relative hazard of a first grade 2 or higher immune-mediated adverse event, unitless; also lhr, the linear predictor)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Predicted nivolumab maximum serum concentration after the first dose (Cmax1)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as the NATURAL log, Table S6 row 'Log(Cmax1) (ug/mL)', centred here at the Figure 3b reference of 58 ug/mL (P05-P95 23.7-169 ug/mL). The natural log is pinned by the forest plot (see the vignette). The log form was chosen over linear Cmax1 by BIC (Results). Supplementary Table S1 geometric means in adjuvant melanoma: 69.5 ug/mL (3 mg/kg q2w), 70.6 (240 mg q2w), 141 (480 mg q4w).",
      source_name = "Cmax1"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the log-hazard, centred here at the Figure 3b reference of 80 kg (P05-P95 50.4-114). Cox coefficients do not depend on centring; the centring only fixes what hr = 1 means.",
      source_name = "Baseline body weight"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the log-hazard, centred here at the Figure 3b reference of 61 years (P05-P95 31-78).",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Table S6 row 'Sex (Female:Male)'; 916 female vs 1942 male in the development cohort (Figure 3).",
      source_name = "Sex"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG 0)",
      notes = "Table S6 row 'ECOG PS (> 0:0)'; 1529 vs 1329 patients (Figure 3).",
      source_name = "ECOG PS"
    ),
    LINE_1L = list(
      description = "First-line-therapy indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (first line) is the paper's reference; the canonical 0 = second line or later carries the coefficient",
      notes = "Table S6 row 'Line of therapy (> 1:1)', applied as cov_line_2l_haz * (1 - LINE_1L); 2390 second-line-or-later vs 468 first-line patients (Figure 3). Adjuvant therapy after resection counts as first line (Table 1).",
      source_name = "Line of therapy"
    ),
    TUMTP_MEL_ADJUVANT = list(
      description = "Adjuvant (resected) melanoma indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (advanced melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S6 row 'Tumor type (adjuvant MEL:MEL)'; n = 298 in the model-development cohort (Figure 3b counts). The CheckMate 238 patients in the development cohort, a random two-thirds of the 448 (the other 150 were held out for external validation). The eight tumour-type indicators are mutually exclusive; all 0 selects advanced melanoma (n = 481).",
      source_name = "Tumor type"
    ),
    TUMTP_RCC = list(
      description = "Renal cell carcinoma indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (advanced melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S6 row 'Tumor type (RCC:MEL)'; n = 604 in the model-development cohort (Figure 3b counts). The eight tumour-type indicators are mutually exclusive; all 0 selects advanced melanoma (n = 481).",
      source_name = "Tumor type"
    ),
    TUMTP_NSCLC_NONSQUAM = list(
      description = "Non-squamous non-small-cell lung cancer indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (advanced melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S6 row 'Tumor type (NSQ NSCLC:MEL)'; n = 354 in the model-development cohort (Figure 3b counts). The eight tumour-type indicators are mutually exclusive; all 0 selects advanced melanoma (n = 481).",
      source_name = "Tumor type"
    ),
    TUMTP_NSCLC_SQUAM = list(
      description = "Squamous non-small-cell lung cancer indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (advanced melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S6 row 'Tumor type (SQ NSCLC:MEL)'; n = 293 in the model-development cohort (Figure 3b counts). The eight tumour-type indicators are mutually exclusive; all 0 selects advanced melanoma (n = 481).",
      source_name = "Tumor type"
    ),
    TUMTP_BLADDER = list(
      description = "Urothelial carcinoma indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (advanced melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S6 row 'Tumor type (UC:MEL)'; n = 308 in the model-development cohort (Figure 3b counts). The eight tumour-type indicators are mutually exclusive; all 0 selects advanced melanoma (n = 481).",
      source_name = "Tumor type"
    ),
    TUMTP_HODGKIN_CLASSICAL = list(
      description = "Classical Hodgkin lymphoma indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (advanced melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S6 row 'Tumor type (cHL:MEL)'; n = 253 in the model-development cohort (Figure 3b counts). The eight tumour-type indicators are mutually exclusive; all 0 selects advanced melanoma (n = 481).",
      source_name = "Tumor type"
    ),
    TUMTP_SCCHN = list(
      description = "Squamous cell carcinoma of the head and neck indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (advanced melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S6 row 'Tumor type (SCCHN:MEL)'; n = 172 in the model-development cohort (Figure 3b counts). Figure 3a prints 308 for this row, which double-counts against the 2858 total; Figure 3b's 172 sums correctly. The eight tumour-type indicators are mutually exclusive; all 0 selects advanced melanoma (n = 481).",
      source_name = "Tumor type"
    ),
    TUMTP_OTHER = list(
      description = "Other tumour types indicator within the tumour-type factor",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (advanced melanoma when every other TUMTP_ indicator is also 0)",
      notes = "Table S6 row 'Tumor type (Other:MEL)'; n = 95 in the model-development cohort (Figure 3b counts). Figure 3a prints 253 for this row, which double-counts against the 2858 total; Figure 3b's 95 sums correctly. The paper does not itemise the other histologies. The eight tumour-type indicators are mutually exclusive; all 0 selects advanced melanoma (n = 481).",
      source_name = "Tumor type"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2858L,
    n_studies = 14L,
    age_range = "P05-P95 31-78 years (median 61)",
    weight_range = "P05-P95 50.4-114 kg (median 80)",
    sex_female_pct = 32.1,
    disease_state = "Pooled nivolumab monotherapy development cohort: advanced melanoma 481, resected melanoma on adjuvant therapy 298, RCC 604, non-squamous NSCLC 354, squamous NSCLC 293, urothelial carcinoma 308, classical Hodgkin lymphoma 253, SCCHN 172, other 95; ECOG >= 1 in 53.5%; second line or later in 83.6%",
    dose_range = "Nivolumab 1-10 mg/kg IV every 2 or 3 weeks (adjuvant melanoma: 3 mg/kg every 2 weeks)",
    regions = "Multinational (14 CheckMate studies)",
    notes = "Counts are the Figure 3 forest-plot labels (development cohort, n = 2858); the paper gives no demographic table for the pooled safety set. A further 150 CheckMate 238 patients formed the external validation cohort (14 studies, 3008 patients in total). Incidence of gr3+ AEs: 30.5% in adjuvant melanoma vs 59.6% in the other tumour types; gr2+ IMAEs: 32.5% vs 29.6% (Results)."
  )

  ini({
    # ==================================================================
    # Sanghavi 2021 Supplementary Table S6 (full model). Estimates are
    # log-hazard coefficients from a semiparametric Cox model (Methods,
    # Equation 1); the Hazard ratio column is exp(Estimate). Log(Cmax1)
    # was preferred to linear Cmax1 by BIC. The full model is reported and
    # applied without a backward-elimination step. NO BASELINE HAZARD IS
    # ENCODED.
    # ==================================================================
    cov_log_cmax_haz <- 0.1651; label("Log hazard ratio per natural-log unit of nivolumab Cmax1 (unitless)") # Table S6, 'Log(Cmax1) (ug/mL)': 0.1651 (SE 0.06163), HR 1.179 (1.045-1.331)
    cov_wt_haz <- 0.00139; label("Log hazard ratio per kg of baseline body weight (1/kg)") # Table S6, 'Baseline body weight (kg)': 0.00139 (SE 0.001943), HR 1.001 (0.9976-1.005)
    cov_age_haz <- 0.004353; label("Log hazard ratio per year of age (1/year)") # Table S6, 'Age (years)': 0.004353 (SE 0.003126), HR 1.004 (0.9982-1.011)
    cov_sexf_haz <- 0.1862; label("Log hazard ratio for female versus male; log scale (unitless)") # Table S6, 'Sex (Female:Male)': 0.1862 (SE 0.08183), HR 1.205 (1.026-1.414)
    cov_ecog_ge1_haz <- 0.2823; label("Log hazard ratio for ECOG performance status >= 1 versus 0; log scale (unitless)") # Table S6, 'ECOG PS (> 0:0)': 0.2823 (SE 0.07758), HR 1.326 (1.139-1.544)
    cov_line_2l_haz <- -0.1628; label("Log hazard ratio for second-or-later line versus first line; log scale (unitless)") # Table S6, 'Line of therapy (> 1:1)': -0.1628 (SE 0.1697), HR 0.8497 (0.6093-1.185)
    cov_tumtp_mel_adjuvant_haz <- -0.1329; label("Log hazard ratio for adjuvant versus advanced melanoma; log scale (unitless)") # Table S6, 'Tumor type (adjuvant MEL:MEL)': -0.1329 (SE 0.1691), HR 0.8756 (0.6285-1.22)
    cov_tumtp_rcc_haz <- 0.2043; label("Log hazard ratio for renal cell carcinoma versus advanced melanoma; log scale (unitless)") # Table S6, 'Tumor type (RCC:MEL)': 0.2043 (SE 0.1313), HR 1.227 (0.9483-1.587)
    cov_tumtp_nsclc_nonsquam_haz <- -0.08151; label("Log hazard ratio for non-squamous NSCLC versus advanced melanoma; log scale (unitless)") # Table S6, 'Tumor type (NSQ NSCLC:MEL)': -0.08151 (SE 0.1552), HR 0.9217 (0.68-1.249)
    cov_tumtp_nsclc_squam_haz <- -0.113; label("Log hazard ratio for squamous NSCLC versus advanced melanoma; log scale (unitless)") # Table S6, 'Tumor type (SQ NSCLC:MEL)': -0.113 (SE 0.1646), HR 0.8932 (0.6468-1.233)
    cov_tumtp_bladder_haz <- 0.35; label("Log hazard ratio for urothelial carcinoma versus advanced melanoma; log scale (unitless)") # Table S6, 'Tumor type (UC:MEL)': 0.35 (SE 0.1502), HR 1.419 (1.057-1.905)
    cov_tumtp_hodgkin_classical_haz <- 0.5008; label("Log hazard ratio for classical Hodgkin lymphoma versus advanced melanoma; log scale (unitless)") # Table S6, 'Tumor type (cHL:MEL)': 0.5008 (SE 0.174), HR 1.65 (1.173-2.321)
    cov_tumtp_scchn_haz <- -0.3586; label("Log hazard ratio for SCCHN versus advanced melanoma; log scale (unitless)") # Table S6, 'Tumor type (SCCHN:MEL)': -0.3586 (SE 0.2215), HR 0.6987 (0.4526-1.078)
    cov_tumtp_other_haz <- 0.2443; label("Log hazard ratio for other tumour types versus advanced melanoma; log scale (unitless)") # Table S6, 'Tumor type (Other:MEL)': 0.2443 (SE 0.224), HR 1.277 (0.8231-1.98)
  })

  model({
    # ------------------------------------------------------------------
    # Linear predictor against the Figure 3b reference patient: male,
    # ECOG 0, first line, advanced melanoma, 61 years, 80 kg and
    # Cmax1 = 58 ug/mL. The subject hazard is h(t) = h0(t) * hr, with h0
    # unspecified by the Cox fit.
    # ------------------------------------------------------------------
    lhr <- cov_log_cmax_haz * log(CMAX / 58) +
      cov_wt_haz * (WT - 80) +
      cov_age_haz * (AGE - 61) +
      cov_sexf_haz * SEXF +
      cov_ecog_ge1_haz * ECOG_GE1 +
      cov_line_2l_haz * (1 - LINE_1L) +
      cov_tumtp_mel_adjuvant_haz * TUMTP_MEL_ADJUVANT +
      cov_tumtp_rcc_haz * TUMTP_RCC +
      cov_tumtp_nsclc_nonsquam_haz * TUMTP_NSCLC_NONSQUAM +
      cov_tumtp_nsclc_squam_haz * TUMTP_NSCLC_SQUAM +
      cov_tumtp_bladder_haz * TUMTP_BLADDER +
      cov_tumtp_hodgkin_classical_haz * TUMTP_HODGKIN_CLASSICAL +
      cov_tumtp_scchn_haz * TUMTP_SCCHN +
      cov_tumtp_other_haz * TUMTP_OTHER

    hr <- exp(lhr)
  })
}
