Mishina_2025_erlotinib_lexp <- function() {
  description <- "Empirical linear-exponential (LExp) tumor-size model (sum of longest diameters of target lesions, cm) for adults with locally advanced or metastatic non-small cell lung cancer after failure of one or two prior chemotherapy regimens, receiving erlotinib 150 mg once daily (erlotinib control arm of the phase III ZEST trial, NCT00364351). Closed-form profile SLD(t) = Base * exp(-kd * t) + kg * t with t in months: exponential shrinkage of the baseline tumor plus linear (zero-order) growth. Log-normal IIV on Base, kd and kg with a Base-kg correlation; baseline LDH and AST on Base, baseline NLR, baseline SLD and smoking status on kd, baseline SLD on kg. Residual error is additive on the log(SLD + 1) scale. One of three final models (BiExp, LExp, TGI) compared in the paper."
  reference <- paste(
    "Mishina A, Zhudenkov K, Helmlinger G, Peskov K.",
    "A Systematic Comparative Analysis of Tumor Size Models Based on Erlotinib",
    "Clinical Data in Advanced NSCLC.",
    "CPT Pharmacometrics Syst Pharmacol. 2025;14:1970-1981.",
    "doi:10.1002/psp4.70095",
    sep = " "
  )
  vignette <- "Mishina_2025_erlotinib_tumor_size"
  units <- list(time = "month", dosing = "mg", concentration = "cm (tumor size)")
  paper_specific_residual_sds <- c("yeojohnson_resid_tumor_size")

  covariateData <- list(
    LDH = list(
      description = "Baseline serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value. Enters as a power effect (LDH / 177)^e on Base (Monolix log-transformed covariate normalised to the dataset median; median 177 U/L from Supplement Table S1, overall column).",
      source_name = "LDHb"
    ),
    AST = list(
      description = "Baseline serum aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value. Enters as a power effect (AST / 19)^e on Base (median 19.0 U/L from Supplement Table S1, overall column).",
      source_name = "ASTb"
    ),
    NLR = list(
      description = "Baseline neutrophil-to-lymphocyte ratio",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value. Enters as a power effect (NLR / 3.72)^e on kd (median 3.72 from Supplement Table S1, overall column).",
      source_name = "NLRb"
    ),
    TUM_SLD = list(
      description = "Observed baseline sum of longest diameters of target lesions",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Observed baseline SLD (paper covariate SLDb, reported in cm). Enters as power effects (TUM_SLD / 72)^e on kd and kg; the reference 72 mm is the Supplement Table S1 overall median 7.20 cm converted to the canonical mm. Distinct from the estimated individual Base parameter.",
      source_name = "SLDb"
    ),
    SMOKE = list(
      description = "Current smoker at baseline (1 = current smoker, 0 = never smoker)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Paper column SMKSTAT, effect coded on category 2 (smoker) relative to never smokers; no former smokers were in the modelling dataset (Supplement Table S1: 71 never, 0 former, 310 current smokers), so SMOKE = 1 is SMKSTAT category 2. The paper states that being a smoker lowered kd.",
      source_name = "SMKSTAT"
    )
  )

  paper_specific_parameters <- c("yeojohnson_resid_tumor_size")

  population <- list(
    species = "human",
    n_subjects = 381L,
    n_studies = 1L,
    disease_state = "Locally advanced or metastatic non-small cell lung cancer after failure of one or two prior cytotoxic chemotherapy regimens.",
    dose_range = "Erlotinib 150 mg orally once daily (fixed dose; erlotinib exposure was not modelled).",
    regions = "Multicenter randomised double-blind phase III trial NCT00364351 (vandetanib vs erlotinib), erlotinib control arm; individual data from Project Data Sphere.",
    baseline_sld = "Median 7.20 cm (range 1.00-36.8); mean 8.64 cm (SD 5.58).",
    smoking = "18.6% never smokers, 81.4% current smokers.",
    who_performance_status = "WHO 0: 27.6%, WHO 1: 59.3%, WHO 2: 13.1%.",
    notes = "617 erlotinib-arm patients, 416 with SLD measurements; 35 without a post-baseline SLD were excluded, leaving 381 subjects (median 2 SLD measurements, range 1-14). Demographics in Supplement Table S1; age, sex and body weight were not reported. Parameters are the final-model fit to the full 381-subject dataset (Supplement S4)."
  )

  ini({
    # Final LExp model fit to the full dataset: Supplement S4, 'Summary of fit
    # for LExp model'. Monolix log-normal parameters; omega values are SDs of
    # the random effects, so variances are omega^2.
    lrbase <- log(6.79)
    label("Typical baseline tumor size Base (cm)") # S4 LExp table: Base_pop = 6.79 (RSE 3.35%)
    lkse <- log(0.0497)
    label("Typical tumor shrinkage rate constant kd (1/month)") # S4 LExp table: k_d_pop = 0.0497 (RSE 30.1%)
    lkgrow_linear <- log(0.241)
    label("Typical linear tumor growth rate kg (cm/month)") # S4 LExp table: k_g_pop = 0.241 (RSE 14.3%)

    # Covariate effects: log(P_i) = log(P_pop) + beta * log(COV / median) for
    # continuous covariates and + beta * [SMKSTAT = 2] for smoking.
    cov_ast_rbase <- -0.409
    label("Exponent of baseline AST / 19 U/L on Base (unitless)") # S4 LExp table: beta_Base_ASTb = -0.409 (RSE 21.5%)
    cov_ldh_rbase <- 0.641
    label("Exponent of baseline LDH / 177 U/L on Base (unitless)") # S4 LExp table: beta_Base_LDHb = 0.641 (RSE 13.2%)
    cov_nlr_kse <- -0.799
    label("Exponent of baseline NLR / 3.72 on kd (unitless)") # S4 LExp table: beta_k_d_NLRb = -0.799 (RSE 32.9%)
    cov_tum_sld_kse <- -1.06
    label("Exponent of observed baseline SLD / 72 mm on kd (unitless)") # S4 LExp table: beta_k_d_SLDb = -1.06 (RSE 23.1%)
    cov_smoke_kse <- -1.7
    label("Log-scale shift in kd for current smokers vs never smokers (unitless)") # S4 LExp table: beta_k_d_SMKSTAT_2 = -1.7 (RSE 20.5%)
    cov_tum_sld_kgrow_linear <- 2.83
    label("Exponent of observed baseline SLD / 72 mm on kg (unitless)") # S4 LExp table: beta_k_g_SLDb = 2.83 (RSE 16.1%)

    # IIV. cov(Base, kg) = corr * omega_Base * omega_kg = -0.676 * 0.64 * 1.92 = -0.8306688
    etalrbase + etalkgrow_linear ~ c(0.4096, -0.8306688, 3.6864) # S4 LExp table: omega_Base = 0.64, omega_k_g = 1.92, corr_k_g_Base = -0.676
    etalkse ~ 3.9204 # S4 LExp table: omega_k_d = 1.98 -> 1.98^2

    # Residual error: additive on LN_DV = log(SLD + 1) (Model_Code/explin_LN_DV_fit.txt),
    # i.e. a Yeo-Johnson transform with lambda = 0 for SLD >= 0.
    addSd <- 0.105
    label("Additive residual SD on the log(SLD + 1) scale (unitless)") # S4 LExp table: a = 0.105 (RSE 2.31%)
    yeojohnson_resid_tumor_size <- fixed(0)
    label("Yeo-Johnson transform parameter for tumor size; 0 gives log(SLD + 1) (unitless)") # Model_Code/explin_LN_DV_fit.txt: LN_DV = log(SLD + 1); Results: log transformation of SLD
  })

  model({
    rbase <- exp(lrbase + cov_ldh_rbase * log(LDH / 177) + cov_ast_rbase * log(AST / 19) + etalrbase)
    kse <- exp(lkse + cov_nlr_kse * log(NLR / 3.72) + cov_tum_sld_kse * log(TUM_SLD / 72) +
      cov_smoke_kse * SMOKE + etalkse)
    kgrow_linear <- exp(lkgrow_linear + cov_tum_sld_kgrow_linear * log(TUM_SLD / 72) + etalkgrow_linear)

    # Model_Code/explin_LN_DV_fit.txt: SLD = Base * exp(-k_d * t) + k_g * t, t in
    # months from the start of erlotinib (the growth term is not multiplied by Base).
    tumor_size <- rbase * exp(-kse * t) + kgrow_linear * t
    tumor_size ~ add(addSd) + yeoJohnson(yeojohnson_resid_tumor_size)
  })
}
