Turner_2023_nsclc_os_mbma <- function() {
  description <- paste(
    "MBMA.",
    "Stage 2 of the sequential two-stage model-based meta-analysis (MBMA)",
    "of overall survival (OS) in metastatic non-small cell lung cancer",
    "(mNSCLC) treated with standard-of-care PD-1 inhibitors (pembrolizumab",
    "and nivolumab, pooled as a class) with or without chemotherapy, or",
    "chemotherapy alone (Turner 2023 final Model 120f; Table 1 OS block",
    "and Supporting Information Table S5). Mixed-effects semiparametric",
    "proportional-hazards survival model fitted in NONMEM 7.5.0 (Laplacian",
    "method) to digitized aggregate Kaplan-Meier OS curves from 13",
    "published trials (6,255 patients; 7 KEYNOTE trials and 6 CheckMate",
    "trials). The nonparametric reference survival curve S0(t) is",
    "parameterized as a monotone random walk on the logit scale across 28",
    "knots (months 1-24, then 27, 30, 33, and 36), representing a",
    "hypothetical 1L chemotherapy arm with 0% squamous histology and 0%",
    "ORR. Each study arm rescales S0(t) proportionally via",
    "S(t) = S0(t)^exp(logHR), where logHR depends on study-arm ORR",
    "percentage (with separate slopes for chemotherapy alone and any PD-1",
    "inhibitor regimen), durability-boost intercepts for PD-1 monotherapy",
    "and PD-1 plus chemotherapy, line of therapy (>=2L vs 1L), percent",
    "squamous histology, and a between-trial random effect (SD 0.123;",
    "variance 0.015129). Random effects are between-trial and NOT",
    "between-subject. Simulation scope: per-arm OS probability curves over",
    "1-36 months (either chained from Turner_2023_nsclc_orr_mbma predicted",
    "ORR or driven by an observed phase I/II ORR); NOT suitable for",
    "individual-patient time-to-event simulation. No residual error is",
    "encoded because the source maximizes a conditional-death binomial",
    "likelihood without a $SIGMA block."
  )

  reference <- paste(
    "Turner DC, Wada R, Zhou H, Wang X, de Greef R, Valiathan C, Zhang L,",
    "Zhang N, Kuchimanchi M, Chen TT, Ballas M, Visser SAG.",
    "Model-based meta-analysis of non-small cell lung cancer with standard",
    "of care PD-1 inhibitors and chemotherapy for early development decision",
    "making. CPT Pharmacometrics Syst Pharmacol. 2023;12(11):1751-1763.",
    "doi:10.1002/psp4.12917. PMID:36642813. PMCID:PMC10681483.",
    "OS structural model: Methods 'Overall survival model'; final Model",
    "120f estimates: Table 1 (OS block) and Supporting Information Table",
    "S5 (all 28 reference-curve knots and covariate effects); model",
    "selection: Tables S3 and S4.",
    sep = " "
  )

  vignette <- "Turner_2023_nsclc_mbma"

  # eta_study is an MBMA between-trial random effect on log(HR), matching the
  # Chen_2026_nsclc_os_mbma convention for logit-random-walk survival MBMAs.
  paper_specific_etas <- c("eta_study")

  # Algebraic study-arm-level survival MBMA with no dosing compartment or drug
  # concentration; dosing/concentration placeholders satisfy dimensional checks
  # as in Chen_2026_nsclc_os_mbma.
  units <- list(
    time = "month",
    dosing = "probability",
    concentration = "probability/probability"
  )

  covariateData <- list(
    RESP_ORR_PCT = list(
      description = "Study-arm overall response rate (RECIST 1.1 CR + PR), on the 0-100 percent scale.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      source_name = "ORR Percentage (Turner 2023 Table 1); ORR (Tables S3-S5)",
      notes = "Reference value: 0% (hypothetical baseline reference curve S0(t)). MBMA study-arm-level covariate scaled in PERCENT (0-100), not as a fraction: the slopes are -0.0231 per percentage point for chemotherapy alone and -0.0123 per percentage point for any PD-1 inhibitor arm. Can be supplied either from Stage 1 predictions (100 * prob_orr from Turner_2023_nsclc_orr_mbma, as in Figure 5) or as an observed phase I/II ORR (as in Table 2, Figure 6, and Figure S5)."
    ),
    TRT_ANTIPD1 = list(
      description = "Study-arm indicator for any anti-PD-1 inhibitor regimen (pembrolizumab or nivolumab, alone or combined with chemotherapy).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (chemotherapy alone)",
      source_name = "any IO (Turner 2023 Table 1); ANYIO (Tables S3-S5)",
      notes = "MBMA study-arm-level indicator. When TRT_ANTIPD1 = 0, the chemotherapy-alone ORR slope (-0.0231 per %) applies. When TRT_ANTIPD1 = 1, the any-IO ORR slope (-0.0123 per %) applies alongside either the IO-alone (-0.410) or IO-chemo (-0.33128) durability boost depending on CONMED_CHEMO."
    ),
    CONMED_CHEMO = list(
      description = "Study-arm indicator that the PD-1 inhibitor is combined with chemotherapy.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (PD-1 inhibitor monotherapy when TRT_ANTIPD1 = 1, or chemotherapy alone when TRT_ANTIPD1 = 0)",
      source_name = "IO chemo (Turner 2023 Table 1); IOCHEMO (Tables S3-S5)",
      notes = "MBMA study-arm-level indicator. Inside model(), is_io_alone = TRT_ANTIPD1 * (1 - CONMED_CHEMO) selects the -0.410 durability shift and is_io_chemo = TRT_ANTIPD1 * CONMED_CHEMO selects the -0.33128 durability shift. Ignored when TRT_ANTIPD1 = 0."
    ),
    LINE_1L = list(
      description = "Study-arm indicator for first-line (1L) therapy versus second-line-or-greater (>=2L) therapy.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 in this model's parameterization (first-line); the source covariate is the opposite-polarity >=2L indicator, formed inside model() as (1 - LINE_1L)",
      source_name = "(1 if >=2L, 0 if 1L) (Turner 2023 Table 1); line factor (Table S5)",
      notes = "MBMA study-arm-level indicator. Turner 2023 encodes (1 if >=2L, 0 if 1L) with coefficient +0.223 on log(HR) (~25% higher hazard, exp(0.223) = 1.250; text glosses as '~22% greater hazard'). Forming line2plus <- 1 - LINE_1L preserves the 1L reference survival curve S0(t) and the exact published sign (+0.223)."
    ),
    TUMTP_SQUAM_PCT = list(
      description = "Study-arm-level percentage (0-100) of enrolled patients with squamous NSCLC histology.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      source_name = "% Squamous histology (Turner 2023 Table 1); squamous factor (Table S5)",
      notes = "Reference value: 0% (all non-squamous histology). MBMA study-arm-level covariate scaled in PERCENT (0-100), not divided by 100: Table 1 and Table S5 report +0.00426 per percentage point (~4.35% higher hazard per 10-percentage-point increase, exp(0.0426) = 1.0435, reported in text as '~4%')."
    )
  )

  covariatesDataExcluded <- list(
    PDL1_TUM = list(
      description = "Study-arm continuous PD-L1 tumor proportion score (0-100%).",
      units = "%",
      type = "continuous",
      notes = "Screened in the OS model and not statistically significant after accounting for ORR (Results 'Overall survival model', Discussion, Appendix S1). Enters OS indirectly through its effect on ORR in Stage 1 (Turner_2023_nsclc_orr_mbma)."
    ),
    AGE = list(
      description = "Study-arm patient age.",
      units = "years",
      type = "continuous",
      notes = "Screened and not retained in the final OS model (Methods 'Covariates')."
    ),
    SEXM_PCT = list(
      description = "Study-arm percentage of male patients (0-100%).",
      units = "%",
      type = "continuous",
      notes = "Screened and not retained in the final OS model (Appendix S1 'Overall survival model')."
    ),
    SMOKE_PCT = list(
      description = "Study-arm percentage of current or former smokers (0-100%).",
      units = "%",
      type = "continuous",
      notes = "Screened and not retained in the final OS model (Appendix S1 'Overall survival model')."
    ),
    PS_ECOG_0_PCT = list(
      description = "Study-arm percentage of patients with ECOG performance status 0 (0-100%).",
      units = "%",
      type = "continuous",
      notes = "Screened and not retained in the final OS model (Appendix S1 'Overall survival model')."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6255L,
    n_studies = 13L,
    age_range = "Adult patients with metastatic NSCLC; arm-level age not tabulated in Table S2.",
    weight_range = "Not reported; body weight was not a covariate.",
    sex_female_pct = 42.0,
    disease_state = "Metastatic non-small cell lung cancer (mNSCLC), 1L and >=2L settings, with digitized aggregate Kaplan-Meier OS curves aligned to a common monthly/3-monthly grid up to 36 months.",
    dose_range = "Standard clinical trial regimens of pembrolizumab, nivolumab, PD-1 inhibitor + chemotherapy, and chemotherapy alone; dose was not modeled.",
    regions = "Multinational phase I-III clinical trials published 2012 to December 2019 (Certara Clinical Outcomes Database).",
    treatments = "7 KEYNOTE pembrolizumab trials (KEYNOTE-001, -010, -021, -024, -042, -189, -407) and 6 CheckMate nivolumab trials (CheckMate 003, 012, 017, 026, 057, 063) with chemotherapy control arms; CheckMate 227 and Aguilar 2019 contributed ORR only and had no OS curves in Table S1.",
    notes = paste(
      "Study-arm/subgroup-level MBMA (13 studies, 6,255 patients with OS curves in Table S1).",
      "Each 'subject' in nlmixr2 represents a trial arm or subgroup stratum, not an individual patient.",
      "The random effect eta_study is between-trial variability on log(HR) (SD 0.123), NOT between-subject variability.",
      "Supported time window is 1 to 36 months (knots at months 1-24, 27, 30, 33, and 36); surv0 is 1 before month 1 and held piecewise constant between knots.",
      "Fitted by the Laplacian method in NONMEM 7.5.0 using conditional death probabilities over intervals.",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # NONPARAMETRIC REFERENCE SURVIVAL CURVE (Turner 2023 Table 1 & Table S5)
    # Monotone logit random walk over 28 knots (months 1-24, 27, 30, 33, 36):
    #   logit(S0(1 mo)) = lgtsurv_01
    #   logit(S0(t_i))  = lgtsurv_01 - sum_{j <= i} dlgtsurv_j
    #   S0(t_i)         = expit(logit(S0(t_i)))
    # All 28 knots are estimated parameters with SEs in Table S5 (Model 120f).
    # =========================================================================
    lgtsurv_01  <- 2.753 ; label("Logit of reference OS probability at 1 month (unitless)")                           # Table 1 and Table S5 'logit (Pr at 1-mo)' = 2.753 (SE 0.171)
    dlgtsurv_02 <- 0.831 ; label("Decrement in logit reference OS from month 1 to month 2 (unitless)")                # Table S5 'logit(Pr at 1-mo) - logit(Pr at 2-mo)' = 0.831 (SE 0.052)
    dlgtsurv_03 <- 0.497 ; label("Decrement in logit reference OS from month 2 to month 3 (unitless)")                # Table S5 'logit(Pr at 2-mo) - logit(Pr at 3-mo)' = 0.497 (SE 0.018)
    dlgtsurv_04 <- 0.330 ; label("Decrement in logit reference OS from month 3 to month 4 (unitless)")                # Table S5 'logit(Pr at 3-mo) - logit(Pr at 4-mo)' = 0.33 (SE 0.022)
    dlgtsurv_05 <- 0.296 ; label("Decrement in logit reference OS from month 4 to month 5 (unitless)")                # Table S5 'logit(Pr at 4-mo) - logit(Pr at 5-mo)' = 0.296 (SE 0.018)
    dlgtsurv_06 <- 0.254 ; label("Decrement in logit reference OS from month 5 to month 6 (unitless)")                # Table S5 'logit(Pr at 5-mo) - logit(Pr at 6-mo)' = 0.254 (SE 0.013)
    dlgtsurv_07 <- 0.209 ; label("Decrement in logit reference OS from month 6 to month 7 (unitless)")                # Table S5 'logit(Pr at 6-mo) - logit(Pr at 7-mo)' = 0.209 (SE 0.01)
    dlgtsurv_08 <- 0.179 ; label("Decrement in logit reference OS from month 7 to month 8 (unitless)")                # Table S5 'logit(Pr at 7-mo) - logit(Pr at 8-mo)' = 0.179 (SE 0.011)
    dlgtsurv_09 <- 0.207 ; label("Decrement in logit reference OS from month 8 to month 9 (unitless)")                # Table S5 'logit(Pr at 8-mo) - logit(Pr at 9-mo)' = 0.207 (SE 0.016)
    dlgtsurv_10 <- 0.161 ; label("Decrement in logit reference OS from month 9 to month 10 (unitless)")               # Table S5 'logit(Pr at 9-mo) - logit(Pr at 10-mo)' = 0.161 (SE 0.021)
    dlgtsurv_11 <- 0.144 ; label("Decrement in logit reference OS from month 10 to month 11 (unitless)")              # Table S5 'logit(Pr at 10-mo) - logit(Pr at 11-mo)' = 0.144 (SE 0.011)
    dlgtsurv_12 <- 0.122 ; label("Decrement in logit reference OS from month 11 to month 12 (unitless)")              # Table S5 'logit(Pr at 11-mo) - logit(Pr at 12-mo)' = 0.122 (SE 0.011)
    dlgtsurv_13 <- 0.110 ; label("Decrement in logit reference OS from month 12 to month 13 (unitless)")              # Table S5 'logit(Pr at 12-mo) - logit(Pr at 13-mo)' = 0.11 (SE 0.011)
    dlgtsurv_14 <- 0.111 ; label("Decrement in logit reference OS from month 13 to month 14 (unitless)")              # Table S5 'logit(Pr at 13-mo) - logit(Pr at 14-mo)' = 0.111 (SE 0.019)
    dlgtsurv_15 <- 0.100 ; label("Decrement in logit reference OS from month 14 to month 15 (unitless)")              # Table S5 'logit(Pr at 14-mo) - logit(Pr at 15-mo)' = 0.1 (SE 0.012)
    dlgtsurv_16 <- 0.124 ; label("Decrement in logit reference OS from month 15 to month 16 (unitless)")              # Table S5 'logit(Pr at 15-mo) - logit(Pr at 16-mo)' = 0.124 (SE 0.024)
    dlgtsurv_17 <- 0.078 ; label("Decrement in logit reference OS from month 16 to month 17 (unitless)")              # Table S5 'logit(Pr at 16-mo) - logit(Pr at 17-mo)' = 0.078 (SE 0.01)
    dlgtsurv_18 <- 0.065 ; label("Decrement in logit reference OS from month 17 to month 18 (unitless)")              # Table S5 'logit(Pr at 17-mo) - logit(Pr at 18-mo)' = 0.065 (SE 0.013)
    dlgtsurv_19 <- 0.068 ; label("Decrement in logit reference OS from month 18 to month 19 (unitless)")              # Table S5 'logit(Pr at 18-mo) - logit(Pr at 19-mo)' = 0.068 (SE 0.015)
    dlgtsurv_20 <- 0.065 ; label("Decrement in logit reference OS from month 19 to month 20 (unitless)")              # Table S5 'logit(Pr at 19-mo) - logit(Pr at 20-mo)' = 0.065 (SE 0.02)
    dlgtsurv_21 <- 0.076 ; label("Decrement in logit reference OS from month 20 to month 21 (unitless)")              # Table S5 'logit(Pr at 20-mo) - logit(Pr at 21-mo)' = 0.076 (SE 0.02)
    dlgtsurv_22 <- 0.067 ; label("Decrement in logit reference OS from month 21 to month 22 (unitless)")              # Table S5 'logit(Pr at 21-mo) - logit(Pr at 22-mo)' = 0.067 (SE 0.011)
    dlgtsurv_23 <- 0.054 ; label("Decrement in logit reference OS from month 22 to month 23 (unitless)")              # Table S5 'logit(Pr at 22-mo) - logit(Pr at 23-mo)' = 0.054 (SE 0.011)
    dlgtsurv_24 <- 0.090 ; label("Decrement in logit reference OS from month 23 to month 24 (unitless)")              # Table S5 'logit(Pr at 23-mo) - logit(Pr at 24-mo)' = 0.09 (SE 0.03)
    dlgtsurv_27 <- 0.315 ; label("Decrement in logit reference OS from month 24 to month 27 (unitless)")              # Table S5 'logit(Pr at 24-mo) - logit(Pr at 27-mo)' = 0.315 (SE 0.067)
    dlgtsurv_30 <- 0.210 ; label("Decrement in logit reference OS from month 27 to month 30 (unitless)")              # Table S5 'logit(Pr at 27-mo) - logit(Pr at 30-mo)' = 0.21 (SE 0.033)
    dlgtsurv_33 <- 0.168 ; label("Decrement in logit reference OS from month 30 to month 33 (unitless)")              # Table S5 'logit(Pr at 30-mo) - logit(Pr at 33-mo)' = 0.168 (SE 0.021)
    dlgtsurv_36 <- 0.009 ; label("Decrement in logit reference OS from month 33 to month 36 (unitless)")              # Table S5 'logit(Pr at 33-mo) - logit(Pr at 36-mo)' = 0.009 (SE 0.011)

    # =========================================================================
    # COVARIATE AND TREATMENT EFFECTS ON log(HR) (Table 1 & Table S5, Model 120f)
    # =========================================================================
    cov_orr_chemo_lhr <- -0.0231  ; label("Change in OS log(HR) per 1% increase in ORR on chemotherapy-alone arms (1/%)")           # Table 1 and Table S5 'ORR x chemo alone' = -0.0231 (SE 0.0068, CV 30%)
    cov_orr_io_lhr    <- -0.0123  ; label("Change in OS log(HR) per 1% increase in ORR on any PD-1 inhibitor arm (1/%)")            # Table 1 and Table S5 'ORR x any IO' = -0.0123 (SE 0.0026, CV 21%)
    cov_io_alone_lhr  <- -0.410   ; label("Durability shift in OS log(HR) for PD-1 monotherapy versus chemotherapy alone (unitless)") # Table 1 and Table S5 'IO alone' = -0.41 (SE 0.084, CV 20%)
    cov_io_chemo_lhr  <- -0.33128 ; label("Durability shift in OS log(HR) for PD-1 plus chemotherapy versus chemotherapy alone (unitless)") # Table S5 'IO chemo' = -0.33128 (SE 0.20172, CV 61%); Table 1 rounds to -0.331 (SE 0.202)
    cov_line2_lhr     <-  0.223   ; label("Change in OS log(HR) for second-line-or-greater therapy versus 1L (unitless)")           # Table 1 '>=2L' and Table S5 'line factor' = 0.223 (SE 0.101, CV 45%)
    cov_squam_lhr     <-  0.00426 ; label("Change in OS log(HR) per 1% increase in squamous histology (1/%)")                       # Table 1 '% Squamous histology' and Table S5 'squamous factor' = 0.00426 (SE 0.00097, CV 23%)

    # =========================================================================
    # BETWEEN-TRIAL RANDOM EFFECT (Table 1 OS block & Table S5 'trial sd')
    # MBMA between-trial variance on log(HR), NOT between-subject BSV.
    # Table S5 reports trial SD = 0.123 (SE 0.032, CV 26%); variance = 0.015129.
    # =========================================================================
    eta_study ~ 0.015129 # Table 1 OS 'Random effect' and Table S5 'trial sd' = 0.123 (SE 0.032, CV 26%); variance 0.123^2 = 0.015129
  })

  model({
    # Monotone logit random walk for the nonparametric reference survival curve
    # S0(t) over the 28 knots of Table S5 (months 1-24, 27, 30, 33, 36).
    # Piecewise constant between knots (step-function Kaplan-Meier representation).
    dlgtsurv_cum <-
      (t >=  2) * dlgtsurv_02 + (t >=  3) * dlgtsurv_03 +
      (t >=  4) * dlgtsurv_04 + (t >=  5) * dlgtsurv_05 +
      (t >=  6) * dlgtsurv_06 + (t >=  7) * dlgtsurv_07 +
      (t >=  8) * dlgtsurv_08 + (t >=  9) * dlgtsurv_09 +
      (t >= 10) * dlgtsurv_10 + (t >= 11) * dlgtsurv_11 +
      (t >= 12) * dlgtsurv_12 + (t >= 13) * dlgtsurv_13 +
      (t >= 14) * dlgtsurv_14 + (t >= 15) * dlgtsurv_15 +
      (t >= 16) * dlgtsurv_16 + (t >= 17) * dlgtsurv_17 +
      (t >= 18) * dlgtsurv_18 + (t >= 19) * dlgtsurv_19 +
      (t >= 20) * dlgtsurv_20 + (t >= 21) * dlgtsurv_21 +
      (t >= 22) * dlgtsurv_22 + (t >= 23) * dlgtsurv_23 +
      (t >= 24) * dlgtsurv_24 + (t >= 27) * dlgtsurv_27 +
      (t >= 30) * dlgtsurv_30 + (t >= 33) * dlgtsurv_33 +
      (t >= 36) * dlgtsurv_36

    lgtsurv0 <- lgtsurv_01 - dlgtsurv_cum

    # Survival probability is 1 prior to the first knot at month 1
    surv0 <- (t < 1) * 1 + (t >= 1) * exp(lgtsurv0) / (1 + exp(lgtsurv0))

    # Treatment modality indicators and line-of-therapy complement
    is_chemo_alone <- 1 - TRT_ANTIPD1
    is_io_alone <- TRT_ANTIPD1 * (1 - CONMED_CHEMO)
    is_io_chemo <- TRT_ANTIPD1 * CONMED_CHEMO
    line2plus <- 1 - LINE_1L

    # Proportional-hazards linear predictor (Turner 2023 Table 1 & Table S5, Model 120f)
    lhr <-
      cov_orr_chemo_lhr * RESP_ORR_PCT * is_chemo_alone +
      cov_orr_io_lhr * RESP_ORR_PCT * TRT_ANTIPD1 +
      cov_io_alone_lhr * is_io_alone +
      cov_io_chemo_lhr * is_io_chemo +
      cov_line2_lhr * line2plus +
      cov_squam_lhr * TUMTP_SQUAM_PCT +
      eta_study

    hr <- exp(lhr)

    # Study-arm overall-survival curve S(t) = S0(t)^exp(logHR)
    surv <- surv0^hr
  })
}
attr(Turner_2023_nsclc_os_mbma, "message") <-
  paste(
    "MBMA Stage 2: Overall survival (OS) in metastatic NSCLC for PD-1 inhibitors",
    "(pembrolizumab, nivolumab) and chemotherapy (Turner 2023 Model 120f; 13 studies,",
    "6,255 patients). Semiparametric proportional hazards with a 28-knot logit",
    "random-walk reference survival curve over 1-36 months.",
    "Inputs: RESP_ORR_PCT (%), TRT_ANTIPD1 (binary), CONMED_CHEMO (binary),",
    "LINE_1L (binary), TUMTP_SQUAM_PCT (%).",
    "Outputs: surv0 = reference curve (1L chemo, 0% squamous, 0% ORR); lhr = log(HR);",
    "hr = hazard ratio; surv = study-arm OS curve.",
    "Random effect eta_study is between-trial (SD 0.123), NOT between-subject.",
    "Companion Stage 1 ORR model: Turner_2023_nsclc_orr_mbma.",
    sep = " "
  )
Turner_2023_nsclc_os_mbma
