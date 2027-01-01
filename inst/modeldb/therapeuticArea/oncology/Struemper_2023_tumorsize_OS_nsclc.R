Struemper_2023_tumorsize_OS_nsclc <- function() {
  description <- paste(
    "Joint tumor-size (TS) / overall-survival (OS) framework model for",
    "second-line or higher (>=2L) non-small cell lung cancer (NSCLC),",
    "developed by Struemper et al. (GSK / LAP&P; PAGE 2023 Abstr 10482)",
    "on pooled individual-level data from 254 participants (1163 TS",
    "observations) across four GSK-sponsored clinical trials (INDUCE-1,",
    "INDUCE-2, ENTREE Lung Part 2, GARNET) spanning five treatment",
    "categories (FELAD, CHEMO, FELAD+CHEMO, DOSTAR, IO-COMBO). The TS",
    "sub-model is the bi-exponential Stein model with per-treatment-arm",
    "typical tumor-growth (kge) and tumor-shrinkage (kse) rates selected",
    "via the TRT categorical covariate (1-5 integer coding), with",
    "baseline target lesion count and hemoglobin on baseline TS (TSb)",
    "and baseline alkaline phosphatase on kge. The OS sub-model is an",
    "accelerated failure time (AFT) log-normal survival model with a",
    "treatment-agnostic linear link to individual log(kge), TSb, and",
    "log(kse) plus baseline albumin, neutrophil-to-lymphocyte ratio,",
    "line of therapy (>=2L vs 1L), and log(age). Survival parameters are",
    "estimated on the log-day scale and converted to log-weeks inside",
    "model() so both sub-models share a single week time axis."
  )
  reference <- paste(
    "Struemper H, Rathi C, Muliaditan M, Goulooze SC, Mantero A,",
    "Post TM, Visser SAG.",
    "Development of a joint tumor size (TS)-overall survival (OS)",
    "modelling and simulation (M&S) framework supporting oncology",
    "development decision making.",
    "PAGE 31 (2023) Abstr 10482 [www.page-meeting.org/?abstract=10482].",
    sep = " "
  )
  vignette <- "Struemper_2023_tumorsize_OS_nsclc"

  units <- list(
    time = "week",
    dosing = "none",
    concentration = "mm"
  )

  compartmentData <- list(
    growth = list(analyte = "tumor size", units = "mm", specimen = "not applicable", verified = TRUE),
    shrink = list(analyte = "tumor size", units = "mm", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    TRT = list(
      description = "Per-subject treatment-arm integer indicator selecting per-arm typical TS parameters (kge, kse).",
      units = "(categorical)",
      type = "categorical",
      reference_category = "1 (FELAD)",
      source_name = "Treatment Arm",
      notes = paste(
        "Integer coding (PAGE 2023 poster Table 1 + Table 2):",
        "  1 = FELAD (feladilimab monotherapy; INDUCE-1 NCT02723955; n = 52, 161 TS obs)",
        "  2 = CHEMO (docetaxel; ENTREE Lung Part 2 NCT03739710; n = 34, 118 TS obs)",
        "  3 = FELAD+CHEMO (feladilimab + docetaxel; INDUCE-1 n = 8 + ENTREE Lung Part 2 n = 70; total n = 78, 344 TS obs)",
        "  4 = DOSTAR (dostarlimab monotherapy; GARNET NCT02715284; n = 67, 460 TS obs)",
        "  5 = IO-COMBO (feladilimab + IO [bintrafusp alfa, cobolimab, tremelimumab, dostarlimab, or GSK3174998]; INDUCE-1 n = 14 + INDUCE-2 NCT03693612 n = 9; total n = 23, 80 TS obs)",
        "No TS-independent treatment effect enters OS; all treatment differences in OS flow through arm-specific kge and kse.",
        sep = "\n"
      )
    ),
    NTARGET = list(
      description = "Baseline number of target lesions per RECIST 1.1.",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      source_name = "number of target lesions",
      notes = "Time-fixed per subject. Linear fractional effect on TSb: TSb multiplied by (1 + cov_ntarget_rbase * (NTARGET - 2)). The poster reports the linear slope 0.195 /lesion (Table 2) without printing the centering value; NTARGET = 2 is used as a typical adult NSCLC population median (consistent with exp(4.30) = 73.7 mm baseline TS). Valid for RECIST 1.1 counts >= 1 (factor is 0.805 at NTARGET = 1). See vignette Assumptions and deviations."
    ),
    HGB = list(
      description = "Baseline blood hemoglobin concentration.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      source_name = "hemoglobin",
      notes = "Time-fixed per subject. Power scaling on TSb: (HGB / 120)^cov_hgb_rbase. The poster reports the power exponent -0.645 (Table 2) without printing the reference value or unit; 120 g/L (12.0 g/dL, SI units matching ALB in g/L) is used as a typical >=2L NSCLC median. Because the term is a dimensionless ratio, any consistent hemoglobin unit yields the same multiplier if the reference is scaled correspondingly. See vignette Assumptions and deviations."
    ),
    ALP = list(
      description = "Baseline serum alkaline phosphatase activity.",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      source_name = "alkaline phosphatase",
      notes = "Time-fixed per subject. Power scaling on kge: (ALP / 100)^cov_alp_kge. The poster reports the power exponent 0.576 (Table 2) without printing the reference value or unit; 100 U/L is used as a typical >=2L NSCLC median. Because the term is a dimensionless ratio, IU/L and U/L are interchangeable. See vignette Assumptions and deviations."
    ),
    ALB = list(
      description = "Baseline serum albumin concentration.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      source_name = "Albumin",
      notes = "Time-fixed per subject. Uncentered linear effect on log(OS) in days: + 0.0315 * ALB (Table 2 prints unit [L/g] = 1/(g/L), confirming SI g/L units). Uncentered parameterization is verified against both the Table 2 intercept SE (25.3% RSE) and the five Figure 2 Kaplan-Meier VPC panels."
    ),
    NLR = list(
      description = "Baseline neutrophil-to-lymphocyte ratio.",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      source_name = "Neutrophil-to-Lymphocyte ratio",
      notes = "Time-fixed per subject. Uncentered linear effect on log(OS) in days: -0.00936 * NLR (Table 2)."
    ),
    LINE_1L = list(
      description = "First-line therapy indicator: 1 = first-line (1L), 0 = second-line or higher (>=2L).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (2L+, second-line or higher)",
      source_name = "second or higher line of therapy",
      notes = "Time-fixed per subject. Enters OS as cov_line_1l_mu_os * (1 - LINE_1L) so the poster's fixed coefficient -0.109 (Table 2, no RSE/CI reported) reduces log(OS) for >=2L patients (LINE_1L = 0) relative to 1L patients (LINE_1L = 1), preserving the sign and magnitude reported in Table 2. All 254 patients in the PAGE 2023 training dataset were >=2L (LINE_1L = 0); set LINE_1L = 1 when extrapolating to first-line NSCLC (e.g., PERLA)."
    ),
    AGE = list(
      description = "Baseline subject age.",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      source_name = "age",
      notes = "Time-fixed per subject. Uncentered log-linear effect on log(OS) in days: -0.942 * log(AGE) with AGE in years (Table 2)."
    )
  )

  population <- list(
    species = "human (adults with >=second-line NSCLC)",
    n_subjects = 254L,
    n_observations = 1163L,
    n_studies = 4L,
    age_range = "not reported in abstract or poster",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract or poster",
    disease_state = "second-line or higher (>=2L) non-small cell lung cancer (NSCLC)",
    dose_range = "none (no PK input; treatment effects encoded via per-arm typical kge and kse)",
    regions = "multiregional across four GSK-sponsored clinical trials (INDUCE-1 NCT02723955, INDUCE-2 NCT03693612, ENTREE Lung Part 2 NCT03739710, GARNET NCT02715284)",
    notes = paste(
      "Pooled >=2L NSCLC cohort: 187 participants from feladilimab studies (INDUCE-1, INDUCE-2, ENTREE Lung Part 2) and 67 from dostarlimab study GARNET, contributing 1163 longitudinal TS observations across five treatment categories (poster Table 1):",
      "  FELAD: n = 52 (161 TS obs); CHEMO: n = 34 (118 TS obs); FELAD+CHEMO: n = 78 (344 TS obs); DOSTAR: n = 67 (460 TS obs); IO-COMBO: n = 23 (80 TS obs).",
      "Baseline covariate distributions and centering medians are not printed in the abstract or poster; typical >=2L NSCLC medians (NTARGET = 2, HGB = 120 g/L, ALP = 100 U/L) are used to normalize the three TS covariate terms.",
      "Precursor to the expanded 786-patient / 12-arm model in Struemper_2025_tumorsize_OS_nsclc (CPT:PSP 2025), which uses different TS/OS covariates and an Emax kge-OS link.",
      sep = "\n"
    )
  )

  paper_specific_parameters <- c("mean_log_time_os_int_logdays")

  ini({
    # ----- Baseline TS (TSb) typical value, printed on natural log scale (poster Table 2) -----
    lrbase <- 4.30 ; label("Log baseline tumor size TSb at reference NTARGET = 2 and HGB = 120 g/L (mm)")  # Poster Table 2: Log(TSb) = 4.30 (RSE 0.967%, 95% CI 4.22 - 4.38)

    # ----- Per-arm typical tumor growth rate constants kge (1/week), printed on natural log scale -----
    lkge_felad      <- -4.78 ; label("Log typical tumor growth rate kge for FELAD; TRT = 1 (1/week)")       # Poster Table 2: Log(kg) FELAD = -4.78 (RSE 4.52%, 95% CI -5.20 - -4.35)
    lkge_chemo      <- -4.06 ; label("Log typical tumor growth rate kge for CHEMO; TRT = 2 (1/week)")       # Poster Table 2: Log(kg) CHEMO = -4.06 (RSE 5.81%, 95% CI -4.52 - -3.60)
    lkge_feladchemo <- -4.21 ; label("Log typical tumor growth rate kge for FELAD+CHEMO; TRT = 3 (1/week)") # Poster Table 2: Log(kg) FELAD+CHEMO = -4.21 (RSE 3.46%, 95% CI -4.50 - -3.93)
    lkge_dostar     <- -5.03 ; label("Log typical tumor growth rate kge for DOSTAR; TRT = 4 (1/week)")      # Poster Table 2: Log(kg) DOSTAR = -5.03 (RSE 3.49%, 95% CI -5.37 - -4.68)
    lkge_iocombo    <- -4.43 ; label("Log typical tumor growth rate kge for IO-COMBO; TRT = 5 (1/week)")    # Poster Table 2: Log(kg) IO-COMBO = -4.43 (RSE 5.72%, 95% CI -4.92 - -3.93)

    # ----- Per-arm typical tumor shrinkage rate constants kse (1/week), printed on natural log scale -----
    lkse_felad      <- -7.84 ; label("Log typical tumor shrinkage rate kse for FELAD; TRT = 1 (1/week)")       # Poster Table 2: Log(ks) FELAD = -7.84 (RSE 16.2%, 95% CI -10.3 - -5.35)
    lkse_chemo      <- -3.62 ; label("Log typical tumor shrinkage rate kse for CHEMO; TRT = 2 (1/week)")       # Poster Table 2: Log(ks) CHEMO = -3.62 (RSE 10.4%, 95% CI -4.36 - -2.88)
    lkse_feladchemo <- -3.79 ; label("Log typical tumor shrinkage rate kse for FELAD+CHEMO; TRT = 3 (1/week)") # Poster Table 2: Log(ks) FELAD+CHEMO = -3.79 (RSE 6.79%, 95% CI -4.29 - -3.28)
    lkse_dostar     <- -4.22 ; label("Log typical tumor shrinkage rate kse for DOSTAR; TRT = 4 (1/week)")      # Poster Table 2: Log(ks) DOSTAR = -4.22 (RSE 5.90%, 95% CI -4.70 - -3.73)
    lkse_iocombo    <- -5.21 ; label("Log typical tumor shrinkage rate kse for IO-COMBO; TRT = 5 (1/week)")    # Poster Table 2: Log(ks) IO-COMBO = -5.21 (RSE 12.3%, 95% CI -6.48 - -3.95)

    # ----- TS covariate effects (poster Table 2) -----
    cov_ntarget_rbase <-  0.195 ; label("Linear fractional slope of NTARGET on TSb; centred at NTARGET = 2 (unitless)") # Poster Table 2: Effect number of target lesions on TSb [/lesion]* = 0.195 (RSE 12.7%, 95% CI 0.147 - 0.243); centering at 2 not printed
    cov_hgb_rbase     <- -0.645 ; label("Power exponent of (HGB / 120 g/L) on TSb (unitless)")                          # Poster Table 2: Effect hemoglobin on TSb = -0.645 (RSE 41.3%, 95% CI -1.17 - -0.123); reference 120 g/L not printed
    cov_alp_kge       <-  0.576 ; label("Power exponent of (ALP / 100 U/L) on kge (unitless)")                          # Poster Table 2: Effect alkaline phosphatase on kg = 0.576 (RSE 30.2%, 95% CI 0.235 - 0.917); reference 100 U/L not printed

    # ----- OS AFT log-normal sub-model parameters (poster Table 2; log-day scale) -----
    mean_log_time_os_int_logdays <-  5.65     ; label("Scale (intercept) parameter of log-normal survival distribution; log scale (day)")      # Poster Table 2: Scale parameter of log-normal survival distribution = 5.65 (RSE 25.3%, 95% CI 2.85 - 8.46)
    lsd_log_time_os      <- -0.479    ; label("Log shape (SD) parameter of log-normal survival distribution (unitless)")               # Poster Table 2: Shape parameter of log-normal survival distribution = -0.479 (RSE 20.6%, 95% CI -0.672 - -0.286)
    cov_kge_mu_os       <- -0.800    ; label("Linear slope of log(kge) on mu_OS (unitless)")                                          # Poster Table 2: Effect log(kg) on log(OS)* = -0.800 (RSE 7.84%, 95% CI -0.923 - -0.677)
    cov_tsb_mu_os       <- -0.00303  ; label("Linear slope of TSb on mu_OS (1/mm)")                                                   # Poster Table 2: Effect TSb on log(OS) [/mm]* = -0.00303 (RSE 43.8%, 95% CI -0.00563 - -0.000430)
    cov_kse_mu_os       <-  0.0858   ; label("Linear slope of log(kse) on mu_OS (unitless)")                                          # Poster Table 2: Effect log(ks) on log(OS)* = 0.0858 (RSE 43.5%, 95% CI 0.0126 - 0.159)
    cov_alb_mu_os       <-  0.0315   ; label("Linear slope of ALB on mu_OS (1/(g/L))")                                                # Poster Table 2: Effect Albumin on log(OS) [L/g]* = 0.0315 (RSE 28.0%, 95% CI 0.0143 - 0.0488)
    cov_nlr_mu_os       <- -0.00936  ; label("Linear slope of NLR on mu_OS (unitless)")                                               # Poster Table 2: Effect Neutrophil-to-Lymphocyte ratio on log(OS)* = -0.00936 (RSE 44.3%, 95% CI -0.0175 - -0.00124)
    cov_line_1l_mu_os   <- fixed(-0.109) ; label("Shift on mu_OS for >=2L therapy (1 - LINE_1L); no RSE/CI in Table 2 (unitless)")    # Poster Table 2: Effect second or higher line of therapy on log(OS)* = -0.109 (RSE '-', 95% CI '-'; held constant because all 254 patients were >=2L)
    cov_age_mu_os       <- -0.942    ; label("Linear slope of log(AGE) on mu_OS (unitless)")                                          # Poster Table 2: Effect log(age) on log(OS)* = -0.942 (RSE 35.4%, 95% CI -1.60 - -0.289)

    # ----- Inter-individual variability TS model (poster Table 2; correlated 3x3 omega^2 block) -----
    # Lower-triangular packing:
    #   omega^2 TSb           =  0.337   (RSE 9.50%)
    #   cov(TSb, kg)          = -0.0144  (RSE 376%)
    #   omega^2 kg            =  1.14    (RSE 15.2%)
    #   cov(TSb, ks)          = -0.0827  (RSE 100%)
    #   cov(kg, ks)           =  0.510   (RSE 38.3%)
    #   omega^2 ks            =  1.71    (RSE 22.3%)
    etalrbase + etalkge + etalkse ~ c(
       0.337,
      -0.0144, 1.14,
      -0.0827, 0.510, 1.71
    )

    # ----- Residual error TS model (poster Table 2; printed as sigma^2 variances) -----
    addSd  <- sqrt(13.2)   ; label("Additive residual SD on TS (mm)")           # Poster Table 2: sigma^2 additive = 13.2 (RSE 17.3%, 95% CI 8.75 - 17.7) -> SD = sqrt(13.2)
    propSd <- sqrt(0.0106) ; label("Proportional residual SD on TS (fraction)") # Poster Table 2: sigma^2 proportional = 0.0106 (RSE 13.0%, 95% CI 0.00791 - 0.0133) -> SD = sqrt(0.0106)
  })

  model({
    # 1. Per-arm typical TS rate constants selected by TRT (arithmetic indicator form)
    lkge_arm <- (TRT == 1) * lkge_felad      +
                (TRT == 2) * lkge_chemo      +
                (TRT == 3) * lkge_feladchemo +
                (TRT == 4) * lkge_dostar     +
                (TRT == 5) * lkge_iocombo

    lkse_arm <- (TRT == 1) * lkse_felad      +
                (TRT == 2) * lkse_chemo      +
                (TRT == 3) * lkse_feladchemo +
                (TRT == 4) * lkse_dostar     +
                (TRT == 5) * lkse_iocombo

    # 2. Individual TS parameters (centering medians not printed in source: NTARGET = 2, HGB = 120 g/L, ALP = 100 U/L)
    TSb <- exp(lrbase + etalrbase) * (1 + cov_ntarget_rbase * (NTARGET - 2)) * (HGB / 120)^cov_hgb_rbase
    kge <- exp(lkge_arm + etalkge) * (ALP / 100)^cov_alp_kge
    kse <- exp(lkse_arm + etalkse)

    # 3. TS sub-model: Stein bi-exponential, TS(t) = TSb * (exp(kge*t) + exp(-kse*t) - 1)
    # Encoded as two parallel ODE states so growth(t) + shrink(t) - TSb equals the Stein closed form.
    d/dt(growth) <-  kge * growth
    d/dt(shrink) <- -kse * shrink
    growth(0)    <- TSb
    shrink(0)    <- TSb
    TS           <- growth + shrink - TSb

    # 4. OS sub-model: AFT log-normal on log-day scale (uncentered covariates verified vs poster Figure 2)
    is_2l_plus    <- 1 - LINE_1L
    mu_os_logdays <- mean_log_time_os_int_logdays +
                     cov_kge_mu_os     * log(kge) +
                     cov_tsb_mu_os     * TSb +
                     cov_kse_mu_os     * log(kse) +
                     cov_alb_mu_os     * ALB +
                     cov_nlr_mu_os     * NLR +
                     cov_line_1l_mu_os * is_2l_plus +
                     cov_age_mu_os     * log(AGE)

    # Convert log-days to log-weeks so both sub-models share the week time axis.
    mu_os_logwks <- mu_os_logdays - log(7)
    sigma_os     <- exp(lsd_log_time_os)

    # Log-normal AFT survival probability S(t) and hazard h(t) (1/week).
    del_t  <- 1e-6
    t_pos  <- t + del_t
    z_os   <- (log(t_pos) - mu_os_logwks) / sigma_os
    sur    <- 1 - pnorm(z_os)
    pdf_lt <- exp(-0.5 * z_os * z_os) / (t_pos * sigma_os * sqrt(2 * pi))
    hazard <- pdf_lt / (sur + 1e-30)

    # 5. TS observable + combined residual error
    TS ~ add(addSd) + prop(propSd)
  })
}
attr(Struemper_2023_tumorsize_OS_nsclc, "message") <-
  "Joint TS-OS framework model for >=2L NSCLC (Struemper 2023 PAGE 31 Abstr 10482, n=254, 4 GSK trials). TS = Stein bi-exponential with per-arm kge/kse (TRT 1-5: FELAD, CHEMO, FELAD+CHEMO, DOSTAR, IO-COMBO), NTARGET and HGB on TSb, ALP on kge. OS = AFT log-normal with treatment-agnostic link (log(kge), TSb, log(kse)) plus baseline ALB, NLR, 2L+ line (1 - LINE_1L), log(AGE). Outputs: TS (mm), mu_os_logdays, mu_os_logwks, sigma_os, sur (S(t)), hazard (1/week). TS covariate centering medians (NTARGET=2, HGB=120 g/L, ALP=100 U/L) were not printed in the source and are documented in vignette Errata."
Struemper_2023_tumorsize_OS_nsclc
