Karatza_2022_bevacizumab_pfs_weibull_lrt <- function() {
  description <- paste(
    "Parametric time-to-event model (Weibull hazard) for progression-free",
    "survival in adults with metastatic colorectal cancer treated with",
    "bevacizumab plus fluoropyrimidine-based chemotherapy (Karatza 2022,",
    "n = 46 real-world patients from one Greek centre). Covariate model from",
    "the stepwise likelihood-ratio-test (LRT) search: body weight and an",
    "ICAM1 rs1799969 variant allele on the Weibull characteristic time Te.",
    "The authors judged this model overparameterised (condition number",
    "1200) and preferred the LASSO-guided model",
    "Karatza_2022_bevacizumab_pfs_weibull_lasso. Body weight enters log Te",
    "linearly and UNCENTRED (Te = Te_pop * exp(0.0115 * WT)): this is the",
    "only reading under which the printed Te of 139 days reproduces the",
    "base-model and LASSO-model Te at the median weight of 73 kg; see the",
    "vignette. Log-normal between-subject variability on Te and on the shape",
    "p. No PK layer, no dose events and no ODE.",
    sep = " "
  )
  reference <- paste(
    "Karatza E, Papachristos A, Sivolapenko GB, Gonzalez D. Machine",
    "learning-guided covariate selection for time-to-event models developed",
    "from a small sample of real-world patients receiving bevacizumab",
    "treatment. CPT Pharmacometrics Syst Pharmacol. 2022;11(10):1328-1340.",
    "doi:10.1002/psp4.12848. Estimates from Table 3 (PFS, 'Covariate model",
    "based on LRT'); structure from the Supplementary Material Mlxtran code",
    "'Monolix (Mlxtran) structural model for the PFS model'.",
    sep = " "
  )
  vignette <- "Karatza_2022_bevacizumab"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events)",
    concentration = "n/a (outputs are the hazard of progression or death in 1/day, the cumulative hazard and the progression-free survival probability surv)"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters log Te linearly and uncentred, exp(cov_wt_haz_time * WT).",
        "The Methods say continuous covariates were 'tested normalized to",
        "the sample median and using a power model', which would be",
        "(WT/73)^0.0115 and leaves Te at 139-146 days at the median weight,",
        "far below the base-model Te of 366 days (Table S4) and the",
        "LASSO-model Te of 321 days (Table 3). The uncentred form gives",
        "139 * exp(0.0115 * 73) = 321.8 days, and the condition number of",
        "1200 (against 6.5 and 5.2 for the other PFS models) is what an",
        "uncentred covariate collinear with the intercept produces. Median",
        "73 kg, range 50-110 kg (Table S1)."
      ),
      source_name = "wt"
    ),
    SNP_ICAM1_RS1799969 = list(
      description = "ICAM1 rs1799969 variant-allele carrier indicator: 1 = G/A or A/A, 0 = G/G (homozygous wild type)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (homozygous wild type, G/G)",
      notes = "Dominant coding (WV + VV vs WW), Karatza 2022 Methods 'Data' and Table S1. 9 of 46 patients (20%) carried the variant allele (Table S1). Time-fixed.",
      source_name = "ICAM241"
    )
  )

  covariatesDataExcluded <- list(
    SNP_VEGFA_RS699947 = list(
      description = "VEGFA rs699947 variant-allele carrier indicator",
      units = "(binary)",
      type = "binary",
      notes = "Not significant by LRT for PFS (p = 0.088, Table 2); the covariate of the LASSO-guided model Karatza_2022_bevacizumab_pfs_weibull_lasso."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (Table 2, LRT p = 0.493); not retained."
    ),
    SEXF = list(
      description = "Female sex",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Table 2, LRT p = 0.708); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 1L,
    n_events = "37 progression or death events (80%)",
    age_range = "32-82 years (median 63)",
    weight_range = "50-110 kg (median 73)",
    sex_female_pct = 39,
    race_ethnicity = "Not reported (single centre in Greece)",
    disease_state = "Metastatic colorectal cancer, real-world observational prospective cohort with 5-year follow-up",
    dose_range = "Bevacizumab 5 mg/kg every 2 weeks with 5-fluorouracil/leucovorin (35 patients, 76%) or 7.5 mg/kg every 3 weeks with capecitabine (11 patients, 24%), each with irinotecan (24, 52%) or oxaliplatin (22, 48%)",
    regions = "Greece (Department of Oncology, University Hospital of Patras)",
    notes = "The same cohort as Papachristos 2020 (bevacizumab PK / VEGF). Median observed PFS 285 days (Figure S1). Genotype carrier rates (Table S1): VEGFA rs699947 52%, VEGFA rs1570360 33%, VEGFA rs2010963 43%, ICAM1 rs5498 70%, ICAM1 rs1799969 20%."
  )

  ini({
    # Karatza 2022 Table 3, PFS 'Covariate model based on LRT'
    # (OFV 516.41, condition number 1200). Monolix 2019R2, SAEM.
    lhaz_shape <- log(13.9); label("Weibull shape p of the PFS hazard (unitless)") # Table 3: p = 13.9 (RSE 66.4%)
    lhaz_time <- log(139); label("Weibull Te intercept of the PFS hazard at WT = 0 and ICAM1 rs1799969 wild type (day)") # Table 3: Te = 139 days (RSE 67.2%)
    cov_icam1_rs1799969_haz_time <- 0.492; label("Effect of an ICAM1 rs1799969 variant allele on log Te (unitless)") # Table 3: 'ICAM241 on Te' = 0.492 (RSE 77.4%)
    cov_wt_haz_time <- 0.0115; label("Effect of body weight on log Te, uncentred (1/kg)") # Table 3: 'Weight on Te' = 0.0115 (RSE 66.4%)

    # 'IIV (CV%)' converted to log-normal variance: omega^2 = log(CV^2 + 1)
    etalhaz_shape ~ 1.96000 # Table 3: IIV p = 246.97 CV% (RSE 17.8%)
    etalhaz_time ~ 0.56553 # Table 3: IIV Te = 87.20 CV% (RSE 29.6%)
  })
  model({
    # Monolix individual model: log(Te) = log(Te_pop) + beta_WT * WT +
    # beta_ICAM241_1 * [ICAM241 = 1] + eta_Te; log(p) = log(p_pop) + eta_p
    haz_shape <- exp(lhaz_shape + etalhaz_shape)
    haz_time <- exp(lhaz_time + cov_wt_haz_time * WT + cov_icam1_rs1799969_haz_time * SNP_ICAM1_RS1799969 + etalhaz_time)

    # Mlxtran: h = p/Te * (t/Te)^(p-1). The cumulative hazard (t/Te)^p is
    # closed form, so no ODE is needed.
    hazard <- haz_shape / haz_time * (t / haz_time)^(haz_shape - 1)
    cumhaz <- (t / haz_time)^haz_shape
    surv <- exp(-cumhaz)
  })
}
