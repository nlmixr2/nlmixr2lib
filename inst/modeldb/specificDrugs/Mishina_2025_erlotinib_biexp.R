Mishina_2025_erlotinib_biexp <- function() {
  description <- "Empirical bi-exponential (BiExp) tumor-size model (sum of longest diameters of target lesions, cm) for adults with locally advanced or metastatic non-small cell lung cancer after failure of one or two prior chemotherapy regimens, receiving erlotinib 150 mg once daily (erlotinib control arm of the phase III ZEST trial, NCT00364351). Closed-form profile SLD(t) = Base * (exp(kg * t) + exp(-kd * t) - 1) with t in months. Log-normal IIV on Base, kd and kg with a Base-kd correlation; baseline LDH on Base and kg, baseline NLR and smoking status on kd. Residual error is additive on the log(SLD + 1) scale. One of three final models (BiExp, LExp, TGI) compared in the paper."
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
      notes = "Baseline value. Enters as a power effect (LDH / 177)^e on Base and on kg (Monolix log-transformed covariate normalised to the dataset median; median 177 U/L from Supplement Table S1, overall column).",
      source_name = "LDHb"
    ),
    NLR = list(
      description = "Baseline neutrophil-to-lymphocyte ratio",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value. Enters as a power effect (NLR / 3.72)^e on kd (median 3.72 from Supplement Table S1, overall column).",
      source_name = "NLRb"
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
    # Final BiExp model fit to the full dataset: Supplement S4, 'Summary of fit
    # for BiExp model'. Monolix log-normal parameters; omega values are SDs of
    # the random effects, so variances are omega^2.
    lrbase <- log(6.79)
    label("Typical baseline tumor size Base (cm)") # S4 BiExp table: Base_pop = 6.79 (RSE 3.46%)
    lkse <- log(0.0419)
    label("Typical tumor shrinkage rate constant kd (1/month)") # S4 BiExp table: k_d_pop = 0.0419 (RSE 30.8%)
    lkge <- log(0.0235)
    label("Typical tumor growth rate constant kg (1/month)") # S4 BiExp table: k_g_pop = 0.0235 (RSE 13.9%)

    # Covariate effects: log(P_i) = log(P_pop) + beta * log(COV / median) for
    # continuous covariates and + beta * [SMKSTAT = 2] for smoking.
    cov_ldh_rbase <- 0.456
    label("Exponent of baseline LDH / 177 U/L on Base (unitless)") # S4 BiExp table: beta_Base_LDHb = 0.456 (RSE 18.5%)
    cov_nlr_kse <- -0.685
    label("Exponent of baseline NLR / 3.72 on kd (unitless)") # S4 BiExp table: beta_k_d_NLRb = -0.685 (RSE 38.5%)
    cov_smoke_kse <- -1.54
    label("Log-scale shift in kd for current smokers vs never smokers (unitless)") # S4 BiExp table: beta_k_d_SMKSTAT_2 = -1.54 (RSE 22.8%)
    cov_ldh_kge <- 0.945
    label("Exponent of baseline LDH / 177 U/L on kg (unitless)") # S4 BiExp table: beta_k_g_LDHb = 0.945 (RSE 27.8%)

    # IIV. cov(Base, kd) = corr * omega_Base * omega_kd = -0.273 * 0.66 * 2.01 = -0.3621618
    etalrbase + etalkse ~ c(0.4356, -0.3621618, 4.0401) # S4 BiExp table: omega_Base = 0.66, omega_k_d = 2.01, corr_k_d_Base = -0.273
    etalkge ~ 1.9881 # S4 BiExp table: omega_k_g = 1.41 -> 1.41^2

    # Residual error: additive on LN_DV = log(SLD + 1) (Model_Code/biexp_LN_DV_fit.txt),
    # i.e. a Yeo-Johnson transform with lambda = 0 for SLD >= 0.
    addSd <- 0.106
    label("Additive residual SD on the log(SLD + 1) scale (unitless)") # S4 BiExp table: a = 0.106 (RSE 2.32%)
    yeojohnson_resid_tumor_size <- fixed(0)
    label("Yeo-Johnson transform parameter for tumor size; 0 gives log(SLD + 1) (unitless)") # Model_Code/biexp_LN_DV_fit.txt: LN_DV = log(SLD + 1); Results: log transformation of SLD
  })

  model({
    rbase <- exp(lrbase + cov_ldh_rbase * log(LDH / 177) + etalrbase)
    kse <- exp(lkse + cov_nlr_kse * log(NLR / 3.72) + cov_smoke_kse * SMOKE + etalkse)
    kge <- exp(lkge + cov_ldh_kge * log(LDH / 177) + etalkge)

    # Paper Table 1 BiExp and Model_Code/biexp_LN_DV_fit.txt:
    # SLD = Base * (exp(k_g * t) + exp(-k_d * t) - 1), t in months from the start of erlotinib.
    tumor_size <- rbase * (exp(kge * t) + exp(-kse * t) - 1)
    tumor_size ~ add(addSd) + yeoJohnson(yeojohnson_resid_tumor_size)
  })
}
