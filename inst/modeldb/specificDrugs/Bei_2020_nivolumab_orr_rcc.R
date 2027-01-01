Bei_2020_nivolumab_orr_rcc <- function() {
  description <- paste0(
    "Logistic-regression exposure-response model (Bei 2020) for the ",
    "probability of objective response in previously treated advanced clear- ",
    "cell renal cell carcinoma with nivolumab monotherapy, refitted after ",
    "adding Japanese patients to the global BMS exposure-response data. ",
    "Exposure enters as the nivolumab average concentration over the first 28 ",
    "days (Cavgd28; CAV, ug/mL, natural log). NO INTERCEPT IS PRINTED ",
    "anywhere in the paper or its supplement, so the model returns the ",
    "RELATIVE log-odds lor and the odds ratio odds_ratio = exp(lor) against a ",
    "reference patient with every covariate term at zero; only ratios between ",
    "two covariate settings (for example 240 mg versus 3 mg/kg every 2 weeks ",
    "in the same patient) are meaningful, and an absolute probability needs ",
    "an intercept the user supplies. No ODE, no PK layer (exposure and ",
    "baseline clearance are data from modellib('Bajaj_2017_nivolumab')), no ",
    "random effect and no residual error."
  )
  reference <- paste0(
    "Bei D, Osawa M, Uemura S, Ohno T, Gobburu J, Roy A, Hasegawa M. Benefit- ",
    "risk assessment of nivolumab 240 mg flat dose relative to 3 mg/kg Q2W ",
    "regimen in Japanese patients with advanced cancers. Cancer Sci. ",
    "2020;111(2):528-535. doi:10.1111/cas.14252. PMCID PMC7004547. ",
    "Correction: Cancer Sci. 2021;112(5):2063. doi:10.1111/cas.14893 ",
    "(corrects the patient count of the ORR model only; no coefficient ",
    "changes). Coefficients are transcribed from Supplementary Table S5. The ",
    "Cavgd28 exposures and baseline clearances came from the nivolumab ",
    "population PK model packaged as modellib('Bajaj_2017_nivolumab')."
  )
  vignette <- "Bei_2020_nivolumab_japanese_flat_dose"
  units <- list(
    time = "n/a (logistic regression of a binary outcome over the study; no time axis)",
    dosing = "n/a (no dose events; exposure enters as the CAV data column)",
    concentration = "odds_ratio (odds ratio of the event against the all-zero reference patient, unitless; also lor, the log odds ratio)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted nivolumab average serum concentration over the first 28 days (Cavgd28)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Cavgd28 = AUC(0-28 days) / 28, i.e. the time-averaged concentration over the first two every-2-weeks doses, from the maximum a posteriori individual parameters of the nivolumab population PK model (Bajaj 2017 lineage; Methods). Enters on the NATURAL-LOG scale, uncentred (Methods: 'The E-R analyses used log-transformed Cavgd28'). Japanese geometric means 32.5 ug/mL at 3 mg/kg every 2 weeks and 44.6 ug/mL at 240 mg every 2 weeks (Table 1).",
      source_name = "Cavgd28"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Printed as 'Sex (female:male)'; applied as the coefficient times SEXF.",
      source_name = "Sex"
    ),
    MSKCC_INTERMEDIATE = list(
      description = "MSKCC prognostic risk group intermediate indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (favourable when MSKCC_POOR is also 0)",
      notes = "Printed as 'MSKCC risk group (intermediate:favorable)'.",
      source_name = "MSKCC risk group"
    ),
    MSKCC_POOR = list(
      description = "MSKCC prognostic risk group poor indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (favourable when MSKCC_INTERMEDIATE is also 0)",
      notes = "Printed as 'MSKCC risk group (poor:favorable)'.",
      source_name = "MSKCC risk group"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the logit / log-hazard, per year, uncentred.",
      source_name = "Age"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the logit / log-hazard, per kg, uncentred.",
      source_name = "Body weight"
    ),
    PLT = list(
      description = "Baseline platelet count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "10^9/L equals the printed 10^3/uL, so no conversion ('Baseline platelets').",
      source_name = "Baseline platelets"
    ),
    NEUT = list(
      description = "Baseline absolute neutrophil count",
      units = "cells/mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply in the canonical cells/mm^3 (= cells/uL); the model divides by 1000 because the coefficient is printed per 10^3/uL ('Baseline ANC').",
      source_name = "Baseline ANC"
    ),
    N_PRIOR_LINES = list(
      description = "Number of prior systemic cancer therapies",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = "Printed as 'Number of prior cancer therapies (2:<2)': the model applies the coefficient to the indicator N_PRIOR_LINES >= 2. CheckMate 025 enrolled patients after one or two prior antiangiogenic regimens.",
      source_name = "Number of prior cancer therapies"
    ),
    CLI = list(
      description = "Baseline (first-dose) posthoc nivolumab clearance from the nivolumab population PK model",
      units = "L/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply in the canonical L/h; the model multiplies by 1000 because the coefficient is printed per mL/h ('Clearance (mL/h)' / 'Baseline clearance (mL/h)'). Linear and uncentred. The Bajaj 2017 reference-patient baseline clearance is about 9.4 mL/h (0.0094 L/h).",
      source_name = "Baseline clearance"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "not reported",
    weight_range = "not reported",
    disease_state = "Advanced or metastatic clear-cell renal cell carcinoma after antiangiogenic therapy (CheckMate 003 and 025)",
    dose_range = "Nivolumab 0.1-10 mg/kg IV every 2 weeks (dose-ranging CA209-003) and 3 mg/kg every 2 weeks (phase 2/3 studies)",
    regions = "Global CheckMate studies",
    notes = "RCC ORR logistic model; not refitted with Japanese regional data (Discussion). The overall-survival and ORR models together drew on 1749 patients, 134 of them Japanese (Methods, as corrected by the 2021 correction); the per-tumour count is not printed."
  )

  ini({
    # ==================================================================
    # Bei 2020 Supplementary Table S5 'Variable estimates for ORR'.
    # Each row prints the estimate (log-odds scale), its SE, the RSE
    # and the odds ratio exp(estimate); the estimates are
    # transcribed as printed. No intercept (beta0 of the Methods
    # equation) is printed, so none is encoded; see the vignette.
    # No IIV, no residual error and no observation endpoint.
    # ==================================================================
    cov_cav_logit <- -0.25; label("Log odds ratio per unit natural-log Cavgd28 (unitless)") # Table S5, log(Cavgd28) (ug/mL): -0.250 (SE 0.373; OR 0.78)
    cov_sexf_logit <- -0.852; label("Log odds ratio for female versus male (unitless)") # Table S5, Sex (female:male): -0.852 (SE 0.324; OR 0.43)
    cov_mskcc_intermediate_logit <- -0.04; label("Log odds ratio for MSKCC intermediate versus favourable risk (unitless)") # Table S5, MSKCC risk group (intermediate:favorable): -0.040 (SE 0.266; OR 0.96)
    cov_mskcc_poor_logit <- 0.349; label("Log odds ratio for MSKCC poor versus favourable risk (unitless)") # Table S5, MSKCC risk group (poor:favorable): 0.349 (SE 0.357; OR 1.42)
    cov_age_logit <- 0.016; label("Log odds ratio per year of age (1/year)") # Table S5, Age (years): 0.016 (SE 0.011; OR 1.02)
    cov_wt_logit <- 0.006; label("Log odds ratio per kg of baseline body weight (1/kg)") # Table S5, Body weight (kg): 0.006 (SE 0.007; OR 1.01)
    cov_plt_logit <- 0.001; label("Log odds ratio per 10^9/L of baseline platelet count (L/10^9)") # Table S5, Baseline platelets (x10^3/uL): 0.001 (SE 0.001; OR 1.00)
    cov_neut_logit <- 0.038; label("Log odds ratio per 10^9/L of baseline neutrophil count (L/10^9)") # Table S5, Baseline ANC (x10^3/uL): 0.038 (SE 0.065; OR 1.04)
    cov_n_prior_lines_logit <- -0.007; label("Log odds ratio for two versus fewer than two prior cancer therapies (unitless)") # Table S5, Number of prior cancer therapies (2:<2): -0.007 (SE 0.248; OR 0.99)
    cov_cli_logit <- -0.128; label("Log odds ratio per mL/h of baseline nivolumab clearance (1/(mL/h))") # Table S5, Baseline clearance (mL/hr): -0.128 (SE 0.042; OR 0.88)
  })

  model({
    # Unit conversions and derived indicators: canonical covariate
    # columns -> the units and levels the table prints.
    cli_mlh <- CLI * 1000
    neut_e3 <- NEUT / 1000
    prior_ge2 <- 0
    if (N_PRIOR_LINES >= 2) prior_ge2 <- 1

    # Linear predictor against the all-zero reference patient. Only
    # differences in lor between two covariate settings are meaningful.
    lor <- cov_cav_logit * log(CAV) +
      cov_sexf_logit * SEXF +
      cov_mskcc_intermediate_logit * MSKCC_INTERMEDIATE +
      cov_mskcc_poor_logit * MSKCC_POOR +
      cov_age_logit * AGE +
      cov_wt_logit * WT +
      cov_plt_logit * PLT +
      cov_neut_logit * neut_e3 +
      cov_n_prior_lines_logit * prior_ge2 +
      cov_cli_logit * cli_mlh

    odds_ratio <- exp(lor)
  })
}
