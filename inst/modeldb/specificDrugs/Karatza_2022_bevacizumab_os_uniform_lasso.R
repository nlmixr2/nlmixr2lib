Karatza_2022_bevacizumab_os_uniform_lasso <- function() {
  description <- paste(
    "Parametric time-to-event model (uniform event-time distribution) for",
    "overall survival in adults with metastatic colorectal cancer treated",
    "with bevacizumab plus fluoropyrimidine-based chemotherapy (Karatza",
    "2022, n = 46 real-world patients from one Greek centre). LASSO-guided",
    "covariate model, the paper's preferred OS model: the event time is",
    "uniform on (0, Te), so the hazard is 1 / (Te - t) and survival falls",
    "linearly to zero at Te. Variant alleles of ICAM1 rs1799969 and VEGFA",
    "rs1570360 (-1154 G>A) lengthen Te by exp(1.11) = 3.03-fold and",
    "exp(0.909) = 2.48-fold. Log-normal between-subject variability on Te.",
    "No PK layer, no dose events and no ODE. Sister models: the",
    "likelihood-ratio-test covariate model",
    "Karatza_2022_bevacizumab_os_uniform_lrt, the PFS models",
    "Karatza_2022_bevacizumab_pfs_weibull_lasso and _pfs_weibull_lrt, and",
    "the LASSO Cox relative-hazard models",
    "Karatza_2022_bevacizumab_pfs_cox_lasso and _os_cox_lasso.",
    sep = " "
  )
  reference <- paste(
    "Karatza E, Papachristos A, Sivolapenko GB, Gonzalez D. Machine",
    "learning-guided covariate selection for time-to-event models developed",
    "from a small sample of real-world patients receiving bevacizumab",
    "treatment. CPT Pharmacometrics Syst Pharmacol. 2022;11(10):1328-1340.",
    "doi:10.1002/psp4.12848. Estimates from Table 3 (OS, 'Covariate model",
    "based on the LASSO'); structure from the Supplementary Material Mlxtran",
    "code 'Monolix (Mlxtran) structural model for the OS model'.",
    sep = " "
  )
  vignette <- "Karatza_2022_bevacizumab"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events)",
    concentration = "n/a (outputs are the hazard of death in 1/day, the cumulative hazard and the overall survival probability surv)"
  )

  covariateData <- list(
    SNP_ICAM1_RS1799969 = list(
      description = "ICAM1 rs1799969 variant-allele carrier indicator: 1 = G/A or A/A, 0 = G/G (homozygous wild type)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (homozygous wild type, G/G)",
      notes = "Dominant coding (WV + VV vs WW), Karatza 2022 Methods 'Data' and Table S1. 9 of 46 patients (20%) carried the variant allele (Table S1). Time-fixed.",
      source_name = "ICAM241"
    ),
    SNP_VEGFA_RS1570360 = list(
      description = "VEGFA rs1570360 (-1154 G>A) variant-allele carrier indicator: 1 = G/A or A/A, 0 = G/G (homozygous wild type)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (homozygous wild type, G/G)",
      notes = "Dominant coding (WV + VV vs WW), Karatza 2022 Methods 'Data' and Table S1. 15 of 46 patients (33%) carried the variant allele (Table S1). Time-fixed.",
      source_name = "V1154"
    )
  )

  covariatesDataExcluded <- list(
    SNP_VEGFA_RS699947 = list(
      description = "VEGFA rs699947 variant-allele carrier indicator",
      units = "(binary)",
      type = "binary",
      notes = "Retained in the LRT model Karatza_2022_bevacizumab_os_uniform_lrt; coefficient zero in the OS LASSO (Table 1)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened (Tables 1 and 2); not retained."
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
    n_events = "26 deaths (57%)",
    age_range = "32-82 years (median 63)",
    weight_range = "50-110 kg (median 73)",
    sex_female_pct = 39,
    race_ethnicity = "Not reported (single centre in Greece)",
    disease_state = "Metastatic colorectal cancer, real-world observational prospective cohort with 5-year follow-up",
    dose_range = "Bevacizumab 5 mg/kg every 2 weeks with 5-fluorouracil/leucovorin (35 patients, 76%) or 7.5 mg/kg every 3 weeks with capecitabine (11 patients, 24%), each with irinotecan (24, 52%) or oxaliplatin (22, 48%)",
    regions = "Greece (Department of Oncology, University Hospital of Patras)",
    notes = "The same cohort as Papachristos 2020 (bevacizumab PK / VEGF). Median observed OS 1016 days (Figure S1). Genotype carrier rates (Table S1): VEGFA rs699947 52%, VEGFA rs1570360 33%, VEGFA rs2010963 43%, ICAM1 rs5498 70%, ICAM1 rs1799969 20%."
  )

  ini({
    # Karatza 2022 Table 3, OS 'Covariate model based on the LASSO'
    # (OFV 414.65, condition number 3.6). Monolix 2019R2, SAEM.
    lhaz_time <- log(1320); label("Uniform-distribution end time Te of OS (survival reaches 0), both variants wild type (day)") # Table 3: Te = 1320 days (RSE 20.2%)
    cov_icam1_rs1799969_haz_time <- 1.11; label("Effect of an ICAM1 rs1799969 variant allele on log Te (unitless)") # Table 3: 'ICAM241 on Te' = 1.11 (RSE 42.3%); Mlxtran 'beta_Te_ICAM241_1*[ICAM241 = 1]'
    cov_vegfa_rs1570360_haz_time <- 0.909; label("Effect of a VEGFA rs1570360 variant allele on log Te (unitless)") # Table 3: 'V1154 on Te' = 0.909 (RSE 46.2%); Mlxtran 'beta_Te_V1154_1*[V1154 = 1]'

    # 'IIV (CV%)' converted to log-normal variance: omega^2 = log(CV^2 + 1)
    etalhaz_time ~ 0.15841 # Table 3: IIV Te = 41.43 CV% (RSE 34.6%)
  })
  model({
    # Mlxtran: log(Te) = log(Te_pop) + beta_Te_ICAM241_1*[ICAM241 = 1] +
    # beta_Te_V1154_1*[V1154 = 1] + eta_Te
    haz_time <- exp(lhaz_time + cov_icam1_rs1799969_haz_time * SNP_ICAM1_RS1799969 +
      cov_vegfa_rs1570360_haz_time * SNP_VEGFA_RS1570360 + etalhaz_time)

    # Mlxtran: t_sat = min(t, Te - 1e-5); h = 1/(Te - t_sat). The saturation
    # keeps the hazard finite at and after Te. Integrating h gives the
    # cumulative hazard -log(1 - t_sat/Te), so survival is 1 - t/Te until Te
    # (about 1e-5/Te at Te) and the Monolix hazard keeps it there, at zero
    # for practical purposes, afterwards.
    t_sat <- min(t, haz_time - 1e-5)
    hazard <- 1 / (haz_time - t_sat)
    cumhaz <- -log(1 - t_sat / haz_time)
    surv <- max(1 - t / haz_time, 0)
  })
}
