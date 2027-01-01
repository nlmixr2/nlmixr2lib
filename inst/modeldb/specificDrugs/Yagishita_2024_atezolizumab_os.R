Yagishita_2024_atezolizumab_os <- function() {
  description <- paste(
    "Multivariable Cox proportional-hazards model for OVERALL SURVIVAL",
    "in Japanese patients with previously treated unresectable advanced",
    "or recurrent non-small cell lung cancer receiving atezolizumab 1200",
    "mg IV every 3 weeks in routine practice (Yagishita 2024, J-TAIL",
    "pharmacokinetic substudy, n = 175, Table 3 multivariate columns).",
    "The exposure term is the OBSERVED plasma atezolizumab trough before",
    "the third infusion (CTROUGH) DICHOTOMISED at its first quartile,",
    "95.90 ug/mL: quartiles 2-4 versus quartile 1 HR 0.37 (95 percent",
    "CI 0.19-0.71, P = 0.0030). The other eight terms are baseline",
    "prognostic factors (sex, age >= 75 years, ECOG PS >= 2, histology,",
    "PD-L1 tumour proportion score category, treatment line, smoking",
    "history, albumin >= 3.9 g/dL). Every term is categorical and enters",
    "as exp(log HR) times its indicator. NO BASELINE HAZARD IS ENCODED:",
    "a Cox regression leaves h0(t) unspecified, so the model returns",
    "only the RELATIVE hazard hr (and its linear predictor lhr) against a",
    "patient in every reference category. The paper discusses the",
    "trough-survival association as a marker of patient condition",
    "(cachexia, low albumin, high CRP) rather than as a causal exposure",
    "effect. One of three companion models in the",
    "Yagishita_2024_atezolizumab_* family."
  )
  reference <- paste(
    "Yagishita S, Goto Y, Nishio M, Akamatsu H, Hayashi H, Miura S,",
    "Tamada K, Kagamu H, Hamada A, Ohuchi M, Gemma A, Yoshino I, Misumi T,",
    "Hata A, Hara S, Kijima T, Masaki F, Iwasawa S, Nakagawa S, Tatsuno M,",
    "Mitsudomi T.",
    "Real-World Pharmacokinetics, Effectiveness, and Safety of",
    "Atezolizumab in Patients With Unresectable Advanced or Recurrent",
    "NSCLC: An Exploratory Study of J-TAIL. JTO Clin Res Rep.",
    "2024;5(7):100683. doi:10.1016/j.jtocrr.2024.100683.",
    "Hazard ratios from Table 3 (multivariate columns); the quartile-1",
    "cut point from Supplementary Figure 2."
  )
  vignette <- "Yagishita_2024_atezolizumab_jtail"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH data column)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the linear predictor)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Observed plasma atezolizumab trough concentration before the third infusion (end of cycle 2)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL atezolizumab, MEASURED (not model-predicted) by LC-MS/MS",
        "in plasma collected before the cycle-3 infusion, i.e. the",
        "trough after two 1200 mg doses ('C2trough'; samples more than",
        "3 days before the third infusion were excluded). The model uses",
        "only the indicator CTROUGH >= 95.90 ug/mL (quartiles 2-4); 95.90",
        "is the first quartile printed under Supplementary Figure 2, and",
        "the quartile-1 group holds 43 of 175 patients, so the boundary",
        "value itself belongs to quartile 2. Distribution (Supplementary",
        "Figure 2, N = 175): mean 160.89 (SD 90.03), median 143.87,",
        "quartiles 95.90 and 206.20, range 25.82-616.58 ug/mL."
      ),
      source_name = "C2trough (cycle 3 atezolizumab concentration)"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Table 3: male (reference), female HR 1.39 (0.68-2.83), P = 0.3625. 33.7 percent female (Table 1).",
      source_name = "Sex"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only through the indicator AGE >= 75 years computed in",
        "model(). Table 3: < 75 y (reference), >= 75 y HR 1.19",
        "(0.66-2.14), P = 0.5661. Median age 71 (41-90) years; 29.1",
        "percent aged >= 75 (Table 1)."
      ),
      source_name = "Age"
    ),
    ECOG_GE2 = list(
      description = "ECOG performance status >= 2 indicator (1 = PS 2-4, 0 = PS 0-1)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS 0-1)",
      notes = "Table 3: 0-1 (reference), >= 2 HR 4.15 (1.52-11.35), P = 0.0056. 6.3 percent of patients had PS >= 2 (Table 1).",
      source_name = "ECOG PS"
    ),
    TUMTP_NSCLC_SQUAM = list(
      description = "Squamous-histology NSCLC indicator (1 = squamous, 0 = non-squamous or other histology)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (squamous) is the Table 3 reference; the effect applies when TUMTP_NSCLC_SQUAM = 0",
      notes = paste(
        "Table 3: squamous (reference), non-squamous/other HR 0.79",
        "(0.42-1.49), P = 0.4690. The coefficient therefore multiplies",
        "(1 - TUMTP_NSCLC_SQUAM). Histology in Table 1: squamous 21.1,",
        "non-squamous 77.1, other 1.7 percent; every patient has NSCLC."
      ),
      source_name = "Histology"
    ),
    PDL1_TUM = list(
      description = "Tumour PD-L1 tumour proportion score (22C3 assay)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only through the three TPS categories of Table 3, computed",
        "in model(): >= 50 percent (reference), 1-49 percent HR 1.00",
        "(0.48-2.10), < 1 percent HR 0.84 (0.41-1.72), overall P =",
        "0.8287. Assay: PD-L1 IHC 22C3, available for 138 of 175 patients",
        "(Table 1: TPS >= 50 percent 21.0, 1-49 percent 34.1, < 1 percent",
        "44.9 percent). The paper used no imputation, so the",
        "multivariate model was presumably fitted to patients with a",
        "22C3 result."
      ),
      source_name = "PD-L1 TPS"
    ),
    LINE_3L = list(
      description = "Third-line-therapy indicator (1 = atezolizumab is the third line of therapy)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (both LINE_3L and LINE_4L_PLUS 0 = second-line therapy)",
      notes = paste(
        "Table 3 pools third line and later into one level: second-line",
        "(reference), third-line or later HR 1.17 (0.67-2.05), P =",
        "0.5851. The coefficient multiplies (LINE_3L + LINE_4L_PLUS),",
        "which is 1 for any line >= 3. Table 1: second line 44.6, third",
        "line 14.9, fourth or later 40.6 percent."
      ),
      source_name = "Atezolizumab treatment line"
    ),
    LINE_4L_PLUS = list(
      description = "Fourth-line-or-later-therapy indicator (1 = atezolizumab is the fourth or later line of therapy)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (both LINE_3L and LINE_4L_PLUS 0 = second-line therapy)",
      notes = "Shares the single third-line-or-later coefficient with LINE_3L; see the LINE_3L note.",
      source_name = "Atezolizumab treatment line"
    ),
    SMOKE_NEVER = list(
      description = "Never-smoker indicator (1 = never smoked, 0 = former or current smoker)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (no smoking history) is the Table 3 reference; the effect applies when SMOKE_NEVER = 0",
      notes = paste(
        "Table 3: smoking history no (reference), yes HR 0.59",
        "(0.28-1.25), P = 0.1714. The coefficient multiplies",
        "(1 - SMOKE_NEVER). 72.6 percent had a smoking history (Table 1)."
      ),
      source_name = "Smoking history"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only through the indicator ALB >= 39 g/L computed in",
        "model(). Table 3 dichotomises at the cohort median, 3.9 g/dL =",
        "39 g/L: < median (reference), >= median HR 0.86 (0.49-1.51), P =",
        "0.6017. The source reports albumin in g/dL; multiply by 10 for",
        "the canonical g/L. Median 3.9 g/dL, IQR 3.6-4.1 (Table 1)."
      ),
      source_name = "Alb"
    )
  )

  paper_specific_parameters <- c("ctrough_q1_upper")

  population <- list(
    species = "human",
    n_subjects = 175,
    n_studies = 1,
    age_range = "41-90 years (median 71)",
    weight_range = "IQR 49.4-66.0 kg (median 58.6)",
    sex_female_pct = 33.7,
    race_ethnicity = "Japanese (100 percent)",
    disease_state = "Unresectable advanced or recurrent non-small cell lung cancer previously treated with systemic therapy (77.1 percent non-squamous)",
    dose_range = "Atezolizumab 1200 mg IV every 3 weeks (monotherapy)",
    regions = "Japan (73 institutions)",
    notes = paste(
      "Pharmacokinetic ancillary study of J-TAIL (UMIN000035567), a",
      "prospective observational study of atezolizumab monotherapy (1039",
      "patients, August 2018 - October 2019); 262 consented, 175 were",
      "evaluable (Supplementary Figure 1). Median OS 10.3 months (95",
      "percent CI 8.0-18.9) in trough quartile 1 and not reached",
      "(19.1-NE) in quartiles 2-4 (Figure 2B). Explanatory variables were",
      "chosen from the OAK multivariate analysis of OS (Methods,",
      "'Statistical Analyses'). Stage, height, adrenal metastasis, tumour",
      "size and CRP were screened univariately only."
    )
  )

  ini({
    # ==================================================================
    # Yagishita 2024 Table 3, 'Association Between OS and Atezolizumab
    # Concentration at Cycle 3', MULTIVARIATE columns. Each term is a
    # printed hazard ratio for a category against its reference, so the
    # log-hazard coefficient is log(HR). Nothing is back-solved or
    # digitised.
    #
    #   Sex: female vs male                       1.39 (0.68-2.83)  P 0.3625
    #   Age: >= 75 y vs < 75 y                    1.19 (0.66-2.14)  P 0.5661
    #   ECOG PS: >= 2 vs 0-1                      4.15 (1.52-11.35) P 0.0056
    #   Histology: non-squamous/other vs squamous 0.79 (0.42-1.49)  P 0.4690
    #   PD-L1 TPS: 1-49% vs >= 50%                1.00 (0.48-2.10)  P 0.8287
    #   PD-L1 TPS: < 1% vs >= 50%                 0.84 (0.41-1.72)
    #   Treatment line: >= third vs second        1.17 (0.67-2.05)  P 0.5851
    #   Concentration: Q2-Q4 vs Q1                0.37 (0.19-0.71)  P 0.0030
    #   Smoking history: yes vs no                0.59 (0.28-1.25)  P 0.1714
    #   Alb: >= median (3.9 g/dL) vs < median     0.86 (0.49-1.51)  P 0.6017
    #
    # The concentration quartile boundary (95.90 ug/mL) is the first
    # quartile printed under Supplementary Figure 2.
    #
    # NO BASELINE HAZARD IS ENCODED. A Cox regression leaves h0(t)
    # unspecified, so the model returns the RELATIVE hazard only, as in
    # Chan_2025_atezolizumab_os.R. The HRs carry two decimals, so each
    # coefficient is known to about +/- 0.005 / HR on the log scale.
    # There is no IIV and no residual error, and no observation endpoint
    # is declared.
    # ==================================================================
    cov_sexf_haz <- log(1.39); label("Log hazard ratio for death, female versus male (unitless)")  # Table 3 multivariate, Sex female HR 1.39 (0.68-2.83)
    cov_age_ge75_haz <- log(1.19); label("Log hazard ratio for death, age >= 75 versus < 75 years (unitless)")  # Table 3 multivariate, Age >= 75 y HR 1.19 (0.66-2.14)
    cov_ecog_ge2_haz <- log(4.15); label("Log hazard ratio for death, ECOG PS >= 2 versus 0-1 (unitless)")  # Table 3 multivariate, ECOG PS >= 2 HR 4.15 (1.52-11.35)
    cov_nonsquam_haz <- log(0.79); label("Log hazard ratio for death, non-squamous or other histology versus squamous (unitless)")  # Table 3 multivariate, Nonsquamous/other HR 0.79 (0.42-1.49)
    cov_pdl1_1to49_haz <- log(1.00); label("Log hazard ratio for death, PD-L1 TPS 1-49 percent versus >= 50 percent (unitless)")  # Table 3 multivariate, PD-L1 TPS 1%-49% HR 1.00 (0.48-2.10)
    cov_pdl1_lt1_haz <- log(0.84); label("Log hazard ratio for death, PD-L1 TPS < 1 percent versus >= 50 percent (unitless)")  # Table 3 multivariate, PD-L1 TPS <1% HR 0.84 (0.41-1.72)
    cov_line_ge3_haz <- log(1.17); label("Log hazard ratio for death, third-line or later versus second-line atezolizumab (unitless)")  # Table 3 multivariate, Third-line or later HR 1.17 (0.67-2.05)
    cov_ctrough_q2to4_haz <- log(0.37); label("Log hazard ratio for death, pre-cycle-3 trough in quartiles 2-4 (>= 95.90 ug/mL) versus quartile 1 (unitless)")  # Table 3 multivariate, Atezolizumab concentration Q2-Q4 HR 0.37 (0.19-0.71)
    cov_smoke_haz <- log(0.59); label("Log hazard ratio for death, smoking history versus never smoked (unitless)")  # Table 3 multivariate, Smoking history yes HR 0.59 (0.28-1.25)
    cov_alb_ge39_haz <- log(0.86); label("Log hazard ratio for death, albumin >= 39 g/L (3.9 g/dL, cohort median) versus below (unitless)")  # Table 3 multivariate, Alb >= Median (3.9 g/dL) HR 0.86 (0.49-1.51)

    ctrough_q1_upper <- fixed(95.90); label("First-quartile cut point of the observed pre-cycle-3 trough concentration (ug/mL)")  # Supplementary Figure 2, 'Q1, Q3 95.90, 206.20'
  })

  model({
    # ------------------------------------------------------------------
    # Category indicators. Comparisons evaluate to 1 or 0. AGE, ALB and
    # PDL1_TUM are the canonical continuous columns; the Table 3 cut
    # points (75 years, 39 g/L, TPS 1 and 50 percent) are applied here.
    # Histology and smoking enter through the complement of the canonical
    # indicator because the Table 3 reference is squamous histology and
    # no smoking history.
    # ------------------------------------------------------------------
    age_ge75 <- AGE >= 75
    alb_ge39 <- ALB >= 39
    pdl1_1to49 <- (PDL1_TUM >= 1) * (PDL1_TUM < 50)
    pdl1_lt1 <- PDL1_TUM < 1
    ctrough_q2to4 <- CTROUGH >= ctrough_q1_upper

    lhr <- cov_sexf_haz * SEXF +
      cov_age_ge75_haz * age_ge75 +
      cov_ecog_ge2_haz * ECOG_GE2 +
      cov_nonsquam_haz * (1 - TUMTP_NSCLC_SQUAM) +
      cov_pdl1_1to49_haz * pdl1_1to49 +
      cov_pdl1_lt1_haz * pdl1_lt1 +
      cov_line_ge3_haz * (LINE_3L + LINE_4L_PLUS) +
      cov_ctrough_q2to4_haz * ctrough_q2to4 +
      cov_smoke_haz * (1 - SMOKE_NEVER) +
      cov_alb_ge39_haz * alb_ge39

    # Relative hazard against a male patient < 75 years with ECOG PS 0-1,
    # squamous histology, PD-L1 TPS >= 50 percent, second-line therapy,
    # trough < 95.90 ug/mL, no smoking history and albumin < 39 g/L.
    hr <- exp(lhr)
  })
}
