Cento_2017_hcv_alt_normalization_pegifn <- function() {
  description <- paste0(
    "Multivariable Cox proportional-hazards model for ACHIEVING NORMAL ALT during ",
    "treatment (ALT < 55 IU/L in men, < 45 IU/L in women) in adults with genotype-1 ",
    "HCV and cirrhosis on all-oral DAA regimens or telaprevir + pegylated interferon ",
    "alfa + ribavirin (Cento 2017 Table 3, 'Adjusted a', n = 111): the interferon ",
    "version, with pegylated-interferon administration, HCV subtype, baseline ALT, ",
    "HCV RNA decline from baseline to week 2, baseline HCV RNA and ribavirin ",
    "co-administration. Outputs lhr and hr, the (log) hazard ratio of reaching ",
    "normal ALT relative to the all-zero reference patient. NO BASELINE HAZARD IS ",
    "ENCODED: the Cox fit leaves it nonparametric and the paper does not print it. ",
    "Sister model with the NS5A-inhibitor indicator in place of interferon: ",
    "Cento_2017_hcv_alt_normalization_ns5a."
  )

  reference <- paste(
    "Cento V, Nguyen THT, Di Carlo D, Biliotti E, Gianserra L, Lenci I,",
    "Di Paolo D, Calvaruso V, Teti E, Cerrone M, Romagnoli D, Melis M,",
    "Danieli E, Menzaghi B, Polilli E, Siciliano M, Nicolini LA, Di Biagio A,",
    "Magni CF, Bolis M, Antonucci FP, Di Maio VC, Alfieri R, Sarmati L,",
    "Casalino P, Bernardini S, Micheli V, Rizzardini G, Parruti G, Quirino T,",
    "Puoti M, Babudieri S, D'Arminio Monforte A, Andreoni M, Craxi A,",
    "Angelico M, Pasquazzi C, Taliani G, Guedj J, Perno CF,",
    "Ceccherini-Silberstein F.",
    "Improvement of ALT decay kinetics by all-oral HCV treatment: Role of",
    "NS5A inhibitors and differences with IFN-based regimens.",
    "PLoS One. 2017;12(5):e0177352. doi:10.1371/journal.pone.0177352.",
    "Hazard ratios from Table 3, column 'Adjusted a'.",
    sep = " "
  )

  vignette <- "Cento_2017_hcv_alt_viral_kinetics"

  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; the regimen enters through covariates)",
    concentration = "hr (relative hazard of achieving normal ALT, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    TRT_PEGINTERFERON_ALFA = list(
      description = "Regimen contains pegylated interferon alfa (1 = telaprevir + pegylated interferon alfa + ribavirin, 0 = all-oral DAA regimen)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all-oral, interferon-free DAA regimen)",
      notes = "Table 3 row 'pegIFN administration (0 vs. 1)', reference 0. 30 of 111 patients.",
      source_name = "pegIFN administration"
    ),
    HCV_GT1B = list(
      description = "HCV genotype-1 subtype: 1 = genotype 1b, 0 = genotype 1a",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (genotype 1a)",
      notes = "Table 3 row 'HCV subtype (1a vs. 1b)', reference 1a.",
      source_name = "HCV subtype"
    ),
    ALT = list(
      description = "Baseline (pre-treatment) serum alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 3 row 'Baseline ALT', entered linearly and uncentred, per 1 IU/L (the unit step is not printed; HR 0.99 reads as per IU/L given the group medians of 74-118 IU/L in Table 1).",
      source_name = "Baseline ALT"
    ),
    HCV_VLOAD = list(
      description = "Baseline (pre-treatment) serum HCV RNA",
      units = "IU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 3 row 'Baseline HCV-RNA (per 1 log10 increase)'; enters as log10(HCV_VLOAD), uncentred. Group medians 5.5-6.0 log10 IU/mL (Table 1).",
      source_name = "Baseline HCV-RNA"
    ),
    HCV_VLOAD_DECLINE_WEEK2 = list(
      description = "Decline in serum HCV RNA from baseline to treatment week 2, log10(baseline HCV RNA) - log10(week-2 HCV RNA)",
      units = "log10 IU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 3 row 'HCV-RNA decay BL-2 weeks (per 1 log10 increase)'. Positive for a decline. The paper does not say how week-2 values below the quantification limit (12 or 15 IU/mL) were handled.",
      source_name = "HCV-RNA decay BL-2 weeks"
    ),
    CONMED_RIBAVIRIN = list(
      description = "Ribavirin co-administered with the antiviral regimen (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ribavirin)",
      notes = "Table 3 row 'Ribavirin co-administration'; the reference level is not marked, taken as no ribavirin. Given to 86 of 111 patients (all on paritaprevir/ritonavir + ombitasvir + dasabuvir and on telaprevir + pegylated interferon alfa, 60 percent of those on daclatasvir + sofosbuvir or sofosbuvir + simeprevir; Table 1).",
      source_name = "Ribavirin co-administration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 111L,
    n_studies = 1L,
    age_range = "group medians 53-65 years (IQR 50-68 across groups, Table 1)",
    weight_range = "not reported",
    sex_female_pct = 28.8,
    race_ethnicity = "not reported (Italian clinical cohort)",
    disease_state = "Chronic HCV genotype 1 with cirrhosis and raised baseline ALT (> 55 IU/L in men, > 45 IU/L in women)",
    dose_range = "Approved regimens: paritaprevir/ritonavir + ombitasvir + dasabuvir with ribavirin (n = 32), daclatasvir + asunaprevir (n = 9), daclatasvir + sofosbuvir (n = 5), sofosbuvir + simeprevir (n = 35), telaprevir + pegylated interferon alfa + ribavirin (n = 30)",
    regions = "Italy",
    notes = "Event: first normal ALT value during treatment (ALT < 55 IU/L in men, < 45 IU/L in women). Variables with univariate p < 0.10 entered the multivariable model; interferon and NS5A-inhibitor administration were analysed in separate models to avoid collinearity. Screened and not retained (univariate p >= 0.10): previous treatment experience, previous protease-inhibitor experience, IL28B genotype."
  )

  ini({
    cov_trt_peginterferon_alfa_haz <- log(0.29)
    label("Log hazard ratio of achieving normal ALT, pegIFN regimen vs all-oral DAA (unitless)") # Table 3 'pegIFN administration' Adjusted a HR 0.29 (0.17-0.50), p < 0.0001
    cov_hcv_gt1b_haz <- log(1.32)
    label("Log hazard ratio of achieving normal ALT, genotype 1b vs 1a (unitless)") # Table 3 'HCV subtype' Adjusted a HR 1.32 (0.88-1.98), p = 0.176
    cov_alt_haz <- log(0.99)
    label("Log hazard ratio of achieving normal ALT per 1 IU/L baseline ALT (L/IU)") # Table 3 'Baseline ALT' Adjusted a HR 0.99 (0.99-0.99), p < 0.0001
    cov_hcv_vload_decline_week2_haz <- log(1.04)
    label("Log hazard ratio of achieving normal ALT per 1-log10 decline in HCV RNA from baseline to week 2 (unitless)") # Table 3 'HCV-RNA decay BL-2 weeks' Adjusted a HR 1.04 (0.76-1.44), p = 0.796
    cov_hcv_vload_haz <- log(0.76)
    label("Log hazard ratio of achieving normal ALT per 1-log10 increase in baseline HCV RNA (unitless)") # Table 3 'Baseline HCV-RNA' Adjusted a HR 0.76 (0.54-1.07), p = 0.115
    cov_conmed_ribavirin_haz <- log(1.06)
    label("Log hazard ratio of achieving normal ALT with ribavirin (unitless)") # Table 3 'Ribavirin co-administration' Adjusted a HR 1.06 (0.65-1.74), p = 0.822
  })

  model({
    lhr <- cov_trt_peginterferon_alfa_haz * TRT_PEGINTERFERON_ALFA +
      cov_hcv_gt1b_haz * HCV_GT1B +
      cov_alt_haz * ALT +
      cov_hcv_vload_decline_week2_haz * HCV_VLOAD_DECLINE_WEEK2 +
      cov_hcv_vload_haz * log10(HCV_VLOAD) +
      cov_conmed_ribavirin_haz * CONMED_RIBAVIRIN
    hr <- exp(lhr)
  })
}
