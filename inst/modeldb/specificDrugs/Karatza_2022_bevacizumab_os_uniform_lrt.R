Karatza_2022_bevacizumab_os_uniform_lrt <- function() {
  description <- paste(
    "Parametric time-to-event model (uniform event-time distribution) for",
    "overall survival in adults with metastatic colorectal cancer treated",
    "with bevacizumab plus fluoropyrimidine-based chemotherapy (Karatza",
    "2022, n = 46 real-world patients from one Greek centre). Covariate",
    "model from the stepwise likelihood-ratio-test (LRT) search: variant",
    "alleles of ICAM1 rs1799969, VEGFA rs1570360 and VEGFA rs699947 each",
    "lengthen the end time Te of the uniform distribution (hazard",
    "1 / (Te - t), survival 1 - t/Te). The authors preferred the",
    "LASSO-guided model Karatza_2022_bevacizumab_os_uniform_lasso.",
    "Log-normal between-subject variability on Te. No PK layer, no dose",
    "events and no ODE.",
    sep = " "
  )
  reference <- paste(
    "Karatza E, Papachristos A, Sivolapenko GB, Gonzalez D. Machine",
    "learning-guided covariate selection for time-to-event models developed",
    "from a small sample of real-world patients receiving bevacizumab",
    "treatment. CPT Pharmacometrics Syst Pharmacol. 2022;11(10):1328-1340.",
    "doi:10.1002/psp4.12848. Estimates from Table 3 (OS, 'Covariate model",
    "based on the LRT'); structure from the Supplementary Material Mlxtran",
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
    ),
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
      notes = "Screened (Table 2, LRT p = 0.729); not retained."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (Table 2, LRT p = 0.647); not retained."
    ),
    SEXF = list(
      description = "Female sex",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Table 2, LRT p = 0.729); not retained."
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
    # Karatza 2022 Table 3, OS 'Covariate model based on the LRT'
    # (OFV 414.5, condition number 9.8). Monolix 2019R2, SAEM.
    ltime_haz <- log(1163); label("Uniform-distribution end time Te of OS (survival reaches 0), all three variants wild type (day)") # Table 3: Te = 1163 days (RSE 22.9%)
    cov_icam1_rs1799969_time_haz <- 0.778; label("Effect of an ICAM1 rs1799969 variant allele on log Te (unitless)") # Table 3: 'ICAM241 on Te' = 0.778 (RSE 95.5%)
    cov_vegfa_rs1570360_time_haz <- 0.71; label("Effect of a VEGFA rs1570360 variant allele on log Te (unitless)") # Table 3: 'V1154 on Te' = 0.71 (RSE 62.4%)
    cov_vegfa_rs699947_time_haz <- 0.476; label("Effect of a VEGFA rs699947 variant allele on log Te (unitless)") # Table 3: 'V2578 on Te' = 0.476 (RSE 63.1%)

    # 'IIV (CV%)' converted to log-normal variance: omega^2 = log(CV^2 + 1)
    etaltime_haz ~ 0.20524 # Table 3: IIV Te = 47.73 CV% (RSE 61.8%)
  })
  model({
    time_haz <- exp(ltime_haz + cov_icam1_rs1799969_time_haz * SNP_ICAM1_RS1799969 +
      cov_vegfa_rs1570360_time_haz * SNP_VEGFA_RS1570360 +
      cov_vegfa_rs699947_time_haz * SNP_VEGFA_RS699947 + etaltime_haz)

    # Mlxtran: t_sat = min(t, Te - 1e-5); h = 1/(Te - t_sat). Survival is
    # 1 - t/Te until Te and zero afterwards.
    t_sat <- min(t, time_haz - 1e-5)
    hazard <- 1 / (time_haz - t_sat)
    cumhaz <- -log(1 - t_sat / time_haz)
    surv <- max(1 - t / time_haz, 0)
  })
}
