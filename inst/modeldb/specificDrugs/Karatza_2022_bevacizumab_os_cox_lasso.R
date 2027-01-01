Karatza_2022_bevacizumab_os_cox_lasso <- function() {
  description <- paste(
    "LASSO-penalised Cox proportional-hazards model for overall survival in",
    "adults with metastatic colorectal cancer treated with bevacizumab plus",
    "fluoropyrimidine-based chemotherapy (Karatza 2022, n = 46 real-world",
    "patients; glmnet alpha = 1 at lambda.1se). The best performing of the",
    "paper's machine-learning survival models. Of the 10 candidate",
    "covariates only variant alleles of ICAM1 rs1799969 (log relative",
    "hazard -0.159, about 15% lower) and VEGFA rs1570360 (-0.065, about 6%",
    "lower) kept non-zero coefficients. Outputs lhr and hr. NO BASELINE",
    "HAZARD IS ENCODED: the Cox fit leaves it nonparametric and the paper",
    "does not print it. No PK layer and no ODE. The parametric counterpart",
    "is Karatza_2022_bevacizumab_os_uniform_lasso.",
    sep = " "
  )
  reference <- paste(
    "Karatza E, Papachristos A, Sivolapenko GB, Gonzalez D. Machine",
    "learning-guided covariate selection for time-to-event models developed",
    "from a small sample of real-world patients receiving bevacizumab",
    "treatment. CPT Pharmacometrics Syst Pharmacol. 2022;11(10):1328-1340.",
    "doi:10.1002/psp4.12848. Coefficients from Table 1 (OS, LASSO column);",
    "method from the Supplementary Material 'Cox regression and penalized",
    "Cox regression'.",
    sep = " "
  )
  vignette <- "Karatza_2022_bevacizumab"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    SNP_ICAM1_RS1799969 = list(
      description = "ICAM1 rs1799969 variant-allele carrier indicator: 1 = G/A or A/A, 0 = G/G (homozygous wild type)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (homozygous wild type, G/G)",
      notes = "Dominant coding, 0/1 as in the glmnet model matrix (Supplementary 'Dummy data for R code'). 9 of 46 patients (20%) carriers (Table S1).",
      source_name = "ICAM241"
    ),
    SNP_VEGFA_RS1570360 = list(
      description = "VEGFA rs1570360 (-1154 G>A) variant-allele carrier indicator: 1 = G/A or A/A, 0 = G/G (homozygous wild type)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (homozygous wild type, G/G)",
      notes = "Dominant coding, 0/1 as in the glmnet model matrix (Supplementary 'Dummy data for R code'). 15 of 46 patients (33%) carriers (Table S1).",
      source_name = "V1154"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Candidate in the LASSO; coefficient shrunk to zero (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Candidate in the LASSO; coefficient shrunk to zero (Table 1)."
    ),
    SNP_VEGFA_RS699947 = list(
      description = "VEGFA rs699947 variant-allele carrier indicator",
      units = "(binary)",
      type = "binary",
      notes = "Candidate in the OS LASSO; coefficient shrunk to zero (Table 1). Retained in the PFS LASSO."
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
    notes = "Candidate covariates: age, weight, sex, co-treatment, dosing scheme, VEGFA rs699947 / rs1570360 / rs2010963 and ICAM1 rs5498 / rs1799969. Harrell C-index 0.699 (Table 1)."
  )

  ini({
    # Karatza 2022 Table 1, OS 'LASSO' column (Coeff), C-index 0.699. Only
    # V1154 and ICAM241 have non-zero coefficients.
    cov_icam1_rs1799969_haz <- -0.159; label("Log hazard ratio of death for an ICAM1 rs1799969 variant allele (unitless)") # Table 1 OS LASSO 'ICAM241' = -0.159; Results 'about a 15% reduced risk of death'
    cov_vegfa_rs1570360_haz <- -0.065; label("Log hazard ratio of death for a VEGFA rs1570360 variant allele (unitless)") # Table 1 OS LASSO 'V1154' = -0.065; Results 'a 6% reduced risk of death'
  })
  model({
    # Linear predictor; h(t) = h0(t) * hr for the unreported baseline h0(t)
    # of a patient wild type at both loci.
    lhr <- cov_icam1_rs1799969_haz * SNP_ICAM1_RS1799969 + cov_vegfa_rs1570360_haz * SNP_VEGFA_RS1570360
    hr <- exp(lhr)
  })
}
