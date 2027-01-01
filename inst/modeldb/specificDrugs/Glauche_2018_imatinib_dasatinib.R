Glauche_2018_imatinib_dasatinib <- function() {
  description <- paste(
    "Population non-linear mixed-effects (NLME) bi-exponential molecular-response",
    "model of peripheral-blood BCR-ABL/ABL transcript levels (% on the",
    "International Scale, modelled on the base-10 log scale as",
    "log10_bcr_abl = log10(A * exp(-alpha * t) + B * exp(-beta * t)))",
    "in treatment-naive chronic-phase chronic myeloid leukemia (CP-CML)",
    "patients randomized to daily imatinib or dasatinib in the phase III",
    "DASISION trial (Glauche 2018, Monolix 2018R1). No explicit PK dosing",
    "layer is modelled; randomized treatment arm enters via the binary",
    "covariate TRT (0 = imatinib reference, 1 = dasatinib), shifting the",
    "log initial decline rate ln(alpha) by +0.55 and the long-term",
    "secondary decline slope beta by +0.009 /month. Diagonal inter-individual",
    "variability is placed on ln(alpha), ln(B), and untransformed beta",
    "(allowing negative beta / relapse), with no IIV on the first-phase",
    "intercept A and additive residual error on log10_bcr_abl. Left-censored",
    "RT-PCR observations below individual quantification limits were handled",
    "by maximum likelihood in the original Monolix fit; the packaged model",
    "simulates the uncensored continuous log10(% IS) trajectory. The",
    "companion discrete-time single-cell stochastic agent-based model of",
    "stem-cell clonal competition (Roeder 2006 / Horn 2008) is not encoded."
  )
  reference <- paste(
    "Glauche I, Kuhn M, Baldow C, Schulze P, Rothe T, Liebscher H, Roy A,",
    "Wang X, Roeder I.",
    "Quantitative prediction of long-term molecular response in TKI-treated",
    "CML - Lessons from an imatinib versus dasatinib comparison.",
    "Sci Rep. 2018;8:12330. doi:10.1038/s41598-018-29923-4.",
    "PMID: 30120281. PMCID: PMC6098052.",
    "Source clinical trial: DASISION (CA180-056, NCT00481247;",
    "Cortes JE et al., J Clin Oncol. 2016;34(20):2333-2340).",
    sep = " "
  )
  vignette <- "Glauche_2018_imatinib_dasatinib"

  paper_specific_parameters <- c(
    "lkfast",
    "kslow"
  )

  units <- list(
    time = "month",
    dosing = paste(
      "n/a (longitudinal molecular-response model with no explicit PK input;",
      "daily oral imatinib vs dasatinib treatment arm is encoded via TRT)"
    ),
    concentration = paste(
      "log10(% IS) -- base-10 logarithm of peripheral-blood BCR-ABL/ABL",
      "transcript ratio in percent on the International Scale (log10_bcr_abl)"
    )
  )

  covariateData <- list(
    TRT = list(
      description = paste(
        "Randomized tyrosine kinase inhibitor (TKI) treatment-arm indicator",
        "in the DASISION trial (0 = imatinib, 1 = dasatinib)."
      ),
      units = "(categorical)",
      type = "categorical",
      reference_category = "0 (imatinib)",
      notes = paste(
        "Time-fixed per-subject randomized arm (0 = imatinib, n = 190;",
        "1 = dasatinib, n = 193 in the N = 383 NLME statistics-filter cohort).",
        "Enters additively on ln(alpha) (cov_trt_kfast = +0.55, Wald p < 0.0001)",
        "and on untransformed beta (cov_trt_kslow = +0.009 /month, Wald p = 0.0323);",
        "Glauche 2018 Table 1 and Supplementary Table S1."
      ),
      source_name = "dasatinib vs imatinib treatment group"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 383L,
    n_studies = 1L,
    age_range = "not reported in Glauche 2018 (see Cortes 2016 DASISION primary report)",
    age_median = NA_character_,
    weight_range = "not reported in Glauche 2018",
    weight_median = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Glauche 2018",
    disease_state = "treatment-naive chronic-phase chronic myeloid leukemia (CP-CML)",
    dose_range = paste(
      "Daily oral imatinib (median 400 mg, range 125-741 mg; n = 190 in NLME",
      "cohort) or daily oral dasatinib (median 99 mg, range 21-139 mg;",
      "n = 193 in NLME cohort); dosing is implicit in TRT"
    ),
    regions = "multicenter international randomized trial (DASISION, CA180-056, NCT00481247)",
    notes = paste(
      "From 547 patients assessed for eligibility and 519 randomized (260 imatinib,",
      "259 dasatinib; >= 5-year minimum follow-up), 383 patients (190 imatinib [73%],",
      "193 dasatinib [75%]) passed the 'statistics filter' for the Monolix 2018R1",
      "NLME analysis (Glauche 2018 Methods 'Clinical Data' and Fig. 1): >= 5 time",
      "points, >= 2 measurements within 4.5 months, first measurement <= 15 days",
      "from start, >= 18 months follow-up, and no measurement gap > 24 months.",
      "Centralized RQ-PCR BCR-ABL/ABL measurements were converted to the International",
      "Scale (IS, factor 0.81), taken at baseline, every 3 months through month 24,",
      "and at least every 6 months thereafter. Left-censored observations below",
      "individual quantification limits (QL = 3/ABL * 100) were handled by ML in Monolix."
    )
  )

  paper_specific_compartments <- c("log10_bcr_abl")

  ini({
    # Structural fixed effects from Glauche 2018 Supplementary Table S1
    # (final selected Monolix 2018R1 NLME model, AIC = 8358.07; back-transformed
    # typical values in Main Table 1: A = 37.375%, alpha = 0.674 /month imatinib
    # and 1.168 /month dasatinib, B = 0.196%, beta = 0.039 /month imatinib and
    # 0.048 /month dasatinib).
    lamp_fast <- 3.62
    label("First-phase BCR-ABL/ABL intercept A (%)") # Suppl. Table S1 row 'ln(A)' = 3.62 (SE 0.044); Table 1 A = 37.375%
    lkfast <- -0.395
    label("Initial BCR-ABL/ABL decline rate alpha for imatinib (1/month)") # Suppl. Table S1 row 'ln(alpha) imatinib' = -0.395 (SE 0.050); Table 1 alpha = 0.674 /month
    cov_trt_kfast <- 0.55
    label("Additive shift on log initial decline rate alpha for dasatinib versus imatinib (unitless)") # Suppl. Table S1 row 'ln(alpha) change dasatinib' = 0.55 (SE 0.069, p < 0.0001)
    lamp_slow <- -1.63
    label("Second-phase BCR-ABL/ABL intercept B (%)") # Suppl. Table S1 row 'ln(B)' = -1.63 (SE 0.103); Table 1 B = 0.196%
    kslow <- 0.0392
    label("Long-term BCR-ABL/ABL decline slope beta for imatinib (1/month)") # Suppl. Table S1 row 'beta imatinib' = 0.0392 (SE 0.003); Table 1 beta = 0.039 /month
    cov_trt_kslow <- 0.009
    label("Additive shift on long-term decline slope beta for dasatinib versus imatinib (1/month)") # Suppl. Table S1 row 'beta change dasatinib' = 0.009 (SE 0.004, p = 0.0323)

    # Diagonal inter-individual variability (Suppl. Table S1 reports Monolix
    # standard deviations omega; converted here to variances omega^2).
    # No IIV was included on A ('negligible patient to patient variability',
    # Suppl. Methods p. i).
    etalkfast ~ 0.330625 # Suppl. Table S1 row 'omega_ln(alpha)' = 0.575 SD (SE 0.0292); variance 0.575^2 = 0.330625
    etalamp_slow ~ 3.5344 # Suppl. Table S1 row 'omega_ln(B)' = 1.88 SD (SE 0.081); variance 1.88^2 = 3.5344
    etakslow ~ 0.00158404 # Suppl. Table S1 row 'omega_beta' = 0.0398 SD (SE 0.002); variance 0.0398^2 = 0.00158404

    # Additive residual error on LRATIO = log10(BCR-ABL / ABL * 100)
    addSd <- 0.405
    label("Additive residual SD on log10 BCR-ABL/ABL % IS (unitless)") # Suppl. Table S1 row 'residual std. deviation sigma' = 0.405 (SE 0.004)
  })

  model({
    # 1. Individual bi-exponential parameters (Suppl. Methods p. i, Suppl. Table S1)
    amp_fast <- exp(lamp_fast)
    kfast <- exp(lkfast + cov_trt_kfast * TRT + etalkfast)
    amp_slow <- exp(lamp_slow + etalamp_slow)
    kslow_i <- kslow + cov_trt_kslow * TRT + etakslow

    # 2. Bi-exponential peripheral-blood BCR-ABL/ABL transcript ratio (% IS)
    #    LRATIO(t) = log10(A * exp(-alpha * t) + B * exp(-beta * t)),
    #    with time in months from TKI initiation.
    bcr_abl_pct <- amp_fast * exp(-kfast * time) + amp_slow * exp(-kslow_i * time)
    log10_bcr_abl <- log10(bcr_abl_pct)

    # 3. Residual error on the log10(% IS) scale
    log10_bcr_abl ~ add(addSd)
  })
}
