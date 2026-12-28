Karatza_2022_bevacizumab_pfs_cox_lasso <- function() {
  description <- paste(
    "LASSO-penalised Cox proportional-hazards model for progression-free",
    "survival in adults with metastatic colorectal cancer treated with",
    "bevacizumab plus fluoropyrimidine-based chemotherapy (Karatza 2022,",
    "n = 46 real-world patients; glmnet alpha = 1 at lambda.1se). The best",
    "performing of the paper's machine-learning survival models. Of the 10",
    "candidate covariates only a VEGFA rs699947 variant allele kept a",
    "non-zero coefficient: log relative hazard -0.139, about a 13% lower",
    "hazard of progression. Outputs lhr and hr. NO BASELINE HAZARD IS",
    "ENCODED: the Cox fit leaves it nonparametric and the paper does not",
    "print it. No PK layer and no ODE. The parametric counterpart is",
    "Karatza_2022_bevacizumab_pfs_weibull_lasso.",
    sep = " "
  )
  reference <- paste(
    "Karatza E, Papachristos A, Sivolapenko GB, Gonzalez D. Machine",
    "learning-guided covariate selection for time-to-event models developed",
    "from a small sample of real-world patients receiving bevacizumab",
    "treatment. CPT Pharmacometrics Syst Pharmacol. 2022;11(10):1328-1340.",
    "doi:10.1002/psp4.12848. Coefficient from Table 1 (PFS, LASSO column);",
    "method from the Supplementary Material 'Cox regression and penalized",
    "Cox regression'.",
    sep = " "
  )
  vignette <- "Karatza_2022_bevacizumab"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events)",
    concentration = "hr (relative hazard of progression or death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    SNP_VEGFA_RS699947 = list(
      description = "VEGFA rs699947 (-2578 C>A) variant-allele carrier indicator: 1 = A/A or C/A, 0 = C/C (homozygous wild type)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (homozygous wild type, C/C)",
      notes = "Dominant coding, 0/1 as in the glmnet model matrix (Supplementary 'Dummy data for R code': 0 for wild type, 1 for presence of a variant). 24 of 46 patients (52%) carriers (Table S1).",
      source_name = "V2578"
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
    SNP_ICAM1_RS1799969 = list(
      description = "ICAM1 rs1799969 variant-allele carrier indicator",
      units = "(binary)",
      type = "binary",
      notes = "Candidate in the PFS LASSO; coefficient shrunk to zero (Table 1). Retained in the OS LASSO."
    ),
    SNP_VEGFA_RS1570360 = list(
      description = "VEGFA rs1570360 variant-allele carrier indicator",
      units = "(binary)",
      type = "binary",
      notes = "Candidate in the PFS LASSO; coefficient shrunk to zero (Table 1). Retained in the OS LASSO."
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
    notes = "Candidate covariates: age, weight, sex, co-treatment, dosing scheme, VEGFA rs699947 / rs1570360 / rs2010963 and ICAM1 rs5498 / rs1799969. Harrell C-index 0.632 (Table 1)."
  )

  ini({
    # Karatza 2022 Table 1, PFS 'LASSO' column (Coeff), C-index 0.632. Only
    # V2578 has a non-zero coefficient; every other candidate is shrunk to 0.
    cov_vegfa_rs699947_haz <- -0.139; label("Log hazard ratio of progression or death for a VEGFA rs699947 variant allele (unitless)") # Table 1 PFS LASSO 'V2578' = -0.139; Results 'about a 13% reduced risk'
  })
  model({
    # Linear predictor; h(t) = h0(t) * hr for the unreported baseline h0(t)
    # of a VEGFA rs699947 wild-type patient.
    lhr <- cov_vegfa_rs699947_haz * SNP_VEGFA_RS699947
    hr <- exp(lhr)
  })
}
