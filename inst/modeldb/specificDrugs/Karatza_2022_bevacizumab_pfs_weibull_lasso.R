Karatza_2022_bevacizumab_pfs_weibull_lasso <- function() {
  description <- paste(
    "Parametric time-to-event model (Weibull hazard) for progression-free",
    "survival in adults with metastatic colorectal cancer treated with",
    "bevacizumab plus fluoropyrimidine-based chemotherapy (Karatza 2022,",
    "n = 46 real-world patients from one Greek centre). LASSO-guided",
    "covariate model, the paper's preferred PFS model: carrying a variant",
    "VEGFA rs699947 (-2578 C>A) allele lengthens the Weibull characteristic",
    "time Te by exp(0.561) = 1.75-fold. Log-normal between-subject",
    "variability on Te and on the shape p. The model has no PK layer, no",
    "dose events and no ODE: the hazard, cumulative hazard and survival are",
    "closed-form functions of time. Sister models: the likelihood-ratio-test",
    "covariate model Karatza_2022_bevacizumab_pfs_weibull_lrt, the OS",
    "models Karatza_2022_bevacizumab_os_uniform_lasso and _os_uniform_lrt,",
    "and the LASSO Cox relative-hazard models",
    "Karatza_2022_bevacizumab_pfs_cox_lasso and _os_cox_lasso.",
    sep = " "
  )
  reference <- paste(
    "Karatza E, Papachristos A, Sivolapenko GB, Gonzalez D. Machine",
    "learning-guided covariate selection for time-to-event models developed",
    "from a small sample of real-world patients receiving bevacizumab",
    "treatment. CPT Pharmacometrics Syst Pharmacol. 2022;11(10):1328-1340.",
    "doi:10.1002/psp4.12848. Estimates from Table 3 (PFS, 'Covariate model",
    "LASSO guided'); structure from the Supplementary Material Mlxtran code",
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
    SNP_VEGFA_RS699947 = list(
      description = "VEGFA rs699947 (-2578 C>A) variant-allele carrier indicator: 1 = A/A or C/A, 0 = C/C (homozygous wild type)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (homozygous wild type, C/C)",
      notes = "Dominant coding (WV + VV vs WW), Karatza 2022 Methods 'Data' and Table S1. 24 of 46 patients (52%) carried the variant allele (Table S1). Time-fixed.",
      source_name = "V2578"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in the stepwise search (Table 2) and retained in the LRT model Karatza_2022_bevacizumab_pfs_weibull_lrt; not selected by the LASSO (Table 1), so not in this model."
    ),
    SNP_ICAM1_RS1799969 = list(
      description = "ICAM1 rs1799969 variant-allele carrier indicator",
      units = "(binary)",
      type = "binary",
      notes = "Retained in the LRT model Karatza_2022_bevacizumab_pfs_weibull_lrt; coefficient zero in the PFS LASSO (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (Tables 1 and 2); not retained."
    ),
    SEXF = list(
      description = "Female sex",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Tables 1 and 2); not retained."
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
    # Karatza 2022 Table 3, PFS 'Covariate model LASSO guided'
    # (OFV 521.67, condition number 6.5). Monolix 2019R2, SAEM.
    lhaz_shape <- log(2.33); label("Weibull shape p of the PFS hazard (unitless)") # Table 3: p = 2.33 (RSE 29.3%)
    lhaz_time <- log(321); label("Weibull characteristic time Te of the PFS hazard, VEGFA rs699947 wild type (day)") # Table 3: Te = 321 days (RSE 18.1%)
    cov_vegfa_rs699947_haz_time <- 0.561; label("Effect of a VEGFA rs699947 variant allele on log Te (unitless)") # Table 3: 'V2578 on Te' = 0.561 (RSE 44.9%); Mlxtran 'beta_Te_V2578_1*[V2578 = 1]'

    # 'IIV (CV%)' converted to log-normal variance: omega^2 = log(CV^2 + 1)
    etalhaz_shape ~ 0.19270 # Table 3: IIV p = 46.10 CV% (RSE 39.1%)
    etalhaz_time ~ 0.24508 # Table 3: IIV Te = 52.70 CV% (RSE 23.6%)
  })
  model({
    # Mlxtran: log(Te) = log(Te_pop) + beta_Te_V2578_1*[V2578 = 1] + eta_Te;
    # log(p) = log(p_pop) + eta_p
    haz_shape <- exp(lhaz_shape + etalhaz_shape)
    haz_time <- exp(lhaz_time + cov_vegfa_rs699947_haz_time * SNP_VEGFA_RS699947 + etalhaz_time)

    # Mlxtran: h = p/Te * (t/Te)^(p-1). The cumulative hazard (t/Te)^p is
    # closed form, so no ODE is needed.
    hazard <- haz_shape / haz_time * (t / haz_time)^(haz_shape - 1)
    cumhaz <- (t / haz_time)^haz_shape
    surv <- exp(-cumhaz)
  })
}
