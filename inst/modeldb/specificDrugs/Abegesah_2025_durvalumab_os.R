Abegesah_2025_durvalumab_os <- function() {
  description <- paste0(
    "Cox proportional-hazards model for OVERALL SURVIVAL (OS) in adults ",
    "with advanced biliary tract cancer (BTC) treated with durvalumab ",
    "1500 mg Q3W plus gemcitabine and cisplatin in the phase III TOPAZ-1 ",
    "study (Abegesah 2025, n = 314 durvalumab-arm patients; 312 with ",
    "non-missing baseline albumin and NLR). None of the model-predicted ",
    "durvalumab exposure metrics from the companion population PK model ",
    "Abegesah_2025_durvalumab (Cmax, Cmax,ss, Cmin1, Cmin,ss, AUC0-21d, ",
    "AUCss) was significant for OS hazard after adjusting for baseline ",
    "prognostic factors; the final model retains only natural-log baseline ",
    "neutrophil-to-lymphocyte ratio (NLR, beta = 0.6782577, HR 1.9704), ",
    "natural-log baseline serum albumin (ALB, beta = -2.2582823, HR ",
    "0.1045), and recurrent versus initially unresectable disease status ",
    "(DIS_RECURRENT, beta = -0.9000316, HR 0.4066). Outputs lhr and hr ",
    "relative to the TOPAZ-1 median reference patient (NLR 3.42, ALB ",
    "39.0 g/L, initially unresectable BTC). NO BASELINE HAZARD IS ENCODED: ",
    "a Cox regression leaves h0(t) unspecified and the paper does not ",
    "print it, so only RATIOS of hr between patients are meaningful. ",
    "Algebraic and deterministic (no PK layer, no ODE, no dose, no ",
    "between-subject variability, and no residual error). Companion ",
    "population PK model: Abegesah_2025_durvalumab."
  )
  reference <- paste(
    "Abegesah A, Oh D-Y, Lim K, Fan C, Chen C, Kim C, Wang J, Xynos I,",
    "Zotkiewicz M, Ren S, Phipps A, Gibbs M, Zhou D. Population",
    "pharmacokinetics and exposure-response analysis of durvalumab in",
    "combination with gemcitabine and cisplatin in patients with advanced",
    "biliary tract cancer. Cancer Chemother Pharmacol. 2025;95:23.",
    "doi:10.1007/s00280-024-04743-8.",
    "Coefficients from Table 3 (Final Cox proportional hazard model for",
    "overall survival); TOPAZ-1 baseline medians from Table 2; quartile",
    "covariate summaries from Supplementary Table S1.",
    sep = " "
  )
  vignette <- "Abegesah_2025_durvalumab"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and therefore the time scale are left unspecified by the fit)",
    dosing = "n/a (no dose events; durvalumab exposure metrics from Abegesah_2025_durvalumab were screened and not retained in the final OS Cox model)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the linear predictor)"
  )

  covariateData <- list(
    NLR = list(
      description = "Baseline neutrophil-to-lymphocyte ratio",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as the NATURAL logarithm centred at the TOPAZ-1 median of",
        "3.42 (Table 2, TOPAZ-1 column: median 3.42, range 0.189-23.6;",
        "2 of 314 patients missing per Supplementary Table S1 and Fig. S2c).",
        "Natural-log scaling matches R's survival::coxph log() convention",
        "(Methods: ER analyses performed in R >= 4.0.2) and is corroborated",
        "by the Supplementary Fig. S2c Kaplan-Meier separation (median OS",
        "550 days in NLR Q1 vs 168 days in NLR Q4). Centring at log(3.42)",
        "follows the Methods Cox equation theta_phi * (phi_i - phi_med) and",
        "sets hr = 1 at the typical TOPAZ-1 patient without changing any",
        "hazard ratio between patients."
      ),
      source_name = "NLR"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as the NATURAL logarithm centred at the TOPAZ-1 median of",
        "39.0 g/L (Table 2, TOPAZ-1 column: median 39.0 g/L, range",
        "21.8-52.0 g/L; 2 of 314 patients missing per Supplementary Table S1",
        "and Fig. S2b). Natural-log scaling matches R's survival::coxph",
        "log() convention and is corroborated by Supplementary Fig. S2b",
        "(median OS 264 days in ALB Q1 vs 573 days in Q3 and 450 days in",
        "Q4). Because log(ALB) - log(39.0) = log(ALB / 39.0) is a",
        "dimensionless ratio, SI g/L vs US g/dL shifts log(ALB) by a",
        "constant that cancels identically."
      ),
      source_name = "ALB"
    ),
    DIS_RECURRENT = list(
      description = "Recurrent biliary tract cancer at baseline (1 = recurrent, 0 = initially unresectable)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (initially unresectable biliary tract cancer)",
      notes = paste(
        "Table 3 row 'Disease status' (footnote: 'initially unresectable or",
        "recurrent'): beta = -0.9000316, HR = 0.4065568. Coding direction",
        "(1 = recurrent, 0 = initially unresectable) is pinned by",
        "Supplementary Table S1 and Fig. 2: across durvalumab dose-1 trough",
        "quartiles Q1 (worst OS, median 264 d) to Q4 (best OS, median 499 d),",
        "the recurrent proportion rises monotonically from 5.06% (4/79) to",
        "30.4% (24/79) alongside higher albumin (35.0 to 40.0 g/L) and lower",
        "NLR (4.56 to 2.90). Consistent with the Results conclusion that",
        "these three unbalanced prognostic factors confound the apparent",
        "exposure-OS trend, recurrent disease carries the lower mortality",
        "hazard (HR 0.41 vs initially unresectable, which is also the",
        "majority stratum at 254/314 = 80.9% and R's alphabetical reference",
        "level 'Initially Unresectable')."
      ),
      source_name = "Disease status"
    )
  )

  covariatesDataExcluded <- list(
    CTROUGH = list(
      description = "Model-predicted durvalumab trough concentration (Cmin1 at day 21 and steady-state Cmin,ss) from Abegesah_2025_durvalumab",
      units = "ug/mL",
      type = "continuous",
      notes = "Evaluated as a candidate exposure driver in the TOPAZ-1 OS Cox model using individual empirical Bayes estimates from Abegesah_2025_durvalumab (Methods; Fig. 2a; Table S1). Not significant after adjusting for baseline prognostic factors; no coefficient reported."
    ),
    AUC_DURVALUMAB = list(
      description = "Model-predicted durvalumab AUC (cycle-1 AUC0-21d and steady-state AUCss) from Abegesah_2025_durvalumab",
      units = "ug*day/mL",
      type = "continuous",
      notes = "Evaluated as a candidate exposure driver in the TOPAZ-1 OS Cox model (Methods; Fig. 2b-c). Not significant after adjusting for baseline prognostic factors; no coefficient reported."
    ),
    CMAX = list(
      description = "Model-predicted durvalumab peak concentration (single-dose Cmax and steady-state Cmax,ss) from Abegesah_2025_durvalumab",
      units = "ug/mL",
      type = "continuous",
      notes = "Evaluated as a candidate exposure driver in the TOPAZ-1 OS Cox model (Methods). Not significant; no coefficient reported."
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 (1 = ECOG 1 or worse, 0 = ECOG 0)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the OS Cox covariate testing (Methods, forward p < 0.01 / backward p < 0.001) and not retained in Table 3."
    ),
    LDH = list(
      description = "Baseline lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in the OS Cox covariate testing (Methods) and not retained in Table 3."
    ),
    TUMSZ = list(
      description = "Baseline tumor size per investigator (sum of longest diameters of target lesions)",
      units = "mm",
      type = "continuous",
      notes = "Screened in the OS Cox covariate testing (Methods) and not retained in Table 3."
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Summarized across exposure quartiles in Supplementary Table S1 (means 74.5 to 56.8 kg from Q1 to Q4) and plotted for PFS in Fig. S3d; not retained in the final OS Cox model (Table 3)."
    ),
    CONMED_CHEMO = list(
      description = "Concomitant chemotherapy indicator",
      units = "(binary)",
      type = "binary",
      notes = "Named in the Methods list of PopPK covariates considered for ER testing; constant (= 1, durvalumab + gemcitabine/cisplatin) across all 314 TOPAZ-1 durvalumab-arm patients and not retained in Table 3."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 314L,
    n_studies = 1L,
    n_observations = "314 TOPAZ-1 durvalumab-arm patients (312 with non-missing baseline ALB and NLR per Supplementary Table S1 and Fig. S2b-c)",
    age_range = "20-84 years (median 64, Table 2 TOPAZ-1 column)",
    weight_range = "36.5-127 kg (median 63.0, Table 2 TOPAZ-1 column)",
    sex_female_pct = 50.64,
    race_ethnicity = c(Asian = 53.05, White = 40.89, Black = 2.25, Other = 4.83),
    disease_state = "Advanced biliary tract cancer (TOPAZ-1, D933AC00001): 254 initially unresectable (80.9%) and 60 recurrent (19.1%) in the durvalumab arm (Supplementary Table S1)",
    dose_range = "Durvalumab 1500 mg IV every 3 weeks in combination with gemcitabine and cisplatin (followed by durvalumab 1500 mg every 4 weeks as monotherapy after up to 8 cycles)",
    regions = "Global",
    notes = paste(
      "TOPAZ-1 durvalumab-arm exposure-response analysis population",
      "(Table 2 TOPAZ-1 column and Supplementary Table S1; the 342 placebo",
      "patients were plotted for reference in Fig. 2 but only the",
      "durvalumab-arm patients entered the CPH model per Methods and",
      "Results). Baseline medians: NLR 3.42 (0.189-23.6), ALB 39.0 g/L",
      "(21.8-52.0), LDH 217 U/L (71.0-2200), CrCL 87.9 mL/min (36.6-363),",
      "ECOG 0 in 161 (49.8%) and ECOG 1 in 153 (47.3%)."
    )
  )

  ini({
    # ==================================================================
    # Abegesah 2025 Table 3, 'Final Cox proportional hazard model for
    # overall survival'. Coefficients are on the log-hazard scale (beta),
    # fitted in R (>= 4.0.2); exp(beta) is the hazard ratio.
    #
    # NO BASELINE HAZARD IS ENCODED. A semiparametric Cox regression
    # leaves h0(t) unspecified and Abegesah 2025 does not report it.
    # This model returns the RELATIVE hazard hr (and lhr) against the
    # TOPAZ-1 reference patient (NLR 3.42, ALB 39.0 g/L, initially
    # unresectable BTC). No BSV and no residual error are estimated.
    # ==================================================================
    cov_log_nlr_haz <- 0.6782577; label("Log hazard ratio for death per unit of natural-log baseline NLR; HR 1.9704 (unitless)") # Table 3 'logNLR': beta 0.6782577, SE 0.1291445, exp(beta) 1.9704416, 95% CI [0.425; 0.931], Wald p < 0.001
    cov_log_alb_haz <- -2.2582823; label("Log hazard ratio for death per unit of natural-log baseline serum albumin; HR 0.1045 (unitless)") # Table 3 'logALB': beta -2.2582823, SE 0.5472329, exp(beta) 0.1045299, 95% CI [-3.33; -1.19], Wald p < 0.001
    cov_dis_recurrent_haz <- -0.9000316; label("Log hazard ratio for death for recurrent versus initially unresectable BTC; HR 0.4066 (unitless)") # Table 3 'Disease status': beta -0.9000316, SE 0.2456981, exp(beta) 0.4065568, 95% CI [-1.38; -0.418], Wald p < 0.001
  })

  model({
    # Linear predictor centred at the TOPAZ-1 median reference patient:
    # NLR = 3.42, ALB = 39.0 g/L (Table 2 TOPAZ-1 column), and initially
    # unresectable disease (DIS_RECURRENT = 0). Centring shifts lhr by a
    # constant absorbed into the unspecified baseline hazard h0(t) and
    # leaves every pairwise hazard ratio and per-unit exp(beta) unchanged.
    # Under proportional hazards hr is constant in time: h(t) = h0(t) * hr.
    lhr <- cov_log_nlr_haz * (log(NLR) - log(3.42)) +
      cov_log_alb_haz * (log(ALB) - log(39.0)) +
      cov_dis_recurrent_haz * DIS_RECURRENT
    hr <- exp(lhr)
  })
}
