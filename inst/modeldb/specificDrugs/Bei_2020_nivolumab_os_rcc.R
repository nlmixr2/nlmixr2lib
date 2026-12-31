Bei_2020_nivolumab_os_rcc <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-response model (Bei 2020) for death ",
    "(overall survival) in previously treated advanced clear-cell renal cell ",
    "carcinoma with nivolumab monotherapy, refitted after adding Japanese ",
    "patients to the global BMS exposure-response data. Exposure enters as ",
    "the natural log of the nivolumab average concentration over the first 28 ",
    "days (Cavgd28; CAV, ug/mL). The model returns the RELATIVE hazard hr = ",
    "exp(lhr) against a reference patient with every covariate term at zero. ",
    "NO BASELINE HAZARD IS ENCODED: the semiparametric Cox fit leaves h0(t) ",
    "unspecified, so only ratios of hr between two covariate settings are ",
    "meaningful. No ODE, no PK layer (exposure and baseline clearance are ",
    "data from modellib('Bajaj_2017_nivolumab')), no random effect and no ",
    "residual error."
  )
  reference <- paste0(
    "Bei D, Osawa M, Uemura S, Ohno T, Gobburu J, Roy A, Hasegawa M. Benefit- ",
    "risk assessment of nivolumab 240 mg flat dose relative to 3 mg/kg Q2W ",
    "regimen in Japanese patients with advanced cancers. Cancer Sci. ",
    "2020;111(2):528-535. doi:10.1111/cas.14252. PMCID PMC7004547. ",
    "Correction: Cancer Sci. 2021;112(5):2063. doi:10.1111/cas.14893 ",
    "(corrects the patient count of the ORR model only; no coefficient ",
    "changes). Coefficients are transcribed from Supplementary Table S4. The ",
    "Cavgd28 exposures and baseline clearances came from the nivolumab ",
    "population PK model packaged as modellib('Bajaj_2017_nivolumab')."
  )
  vignette <- "Bei_2020_nivolumab_japanese_flat_dose"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method)",
    dosing = "n/a (no dose events; exposure enters as the CAV data column)",
    concentration = "hr (relative hazard of death against the all-zero reference patient, unitless; also lhr, the linear predictor)"
  )

  covariateData <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the paper's reference; the male level (SEXF = 0) carries the coefficient",
      notes = "Printed as 'Sex (male:female)'; applied as the coefficient times (1 - SEXF).",
      source_name = "Sex"
    ),
    REGION_ROW = list(
      description = "Study region rest of world indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (USA / Canada when REGION_WESTERNEUROPE is also 0)",
      notes = "Table S4 row 'Region (rest of world:USA/Canada)'. Mutually exclusive with REGION_WESTERNEUROPE.",
      source_name = "Region"
    ),
    REGION_WESTERNEUROPE = list(
      description = "Study region Western Europe indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (USA / Canada when REGION_ROW is also 0)",
      notes = "Table S4 row 'Region (Western Europe:USA/Canada)'.",
      source_name = "Region"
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
    NEUT = list(
      description = "Baseline absolute neutrophil count",
      units = "cells/mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply in the canonical cells/mm^3 (= cells/uL); the model divides by 1000 because the coefficient is printed per 10^3/uL ('Baseline ANC').",
      source_name = "Baseline ANC"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the logit / log-hazard, per year, uncentred.",
      source_name = "Age"
    ),
    CAV = list(
      description = "Model-predicted nivolumab average serum concentration over the first 28 days (Cavgd28)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Cavgd28 = AUC(0-28 days) / 28, i.e. the time-averaged concentration over the first two every-2-weeks doses, from the maximum a posteriori individual parameters of the nivolumab population PK model (Bajaj 2017 lineage; Methods). Enters on the NATURAL-LOG scale, uncentred (Methods: 'The E-R analyses used log-transformed Cavgd28'). Japanese geometric means 32.5 ug/mL at 3 mg/kg every 2 weeks and 44.6 ug/mL at 240 mg every 2 weeks (Table 1).",
      source_name = "Cavgd28"
    ),
    CLI = list(
      description = "Baseline (first-dose) posthoc nivolumab clearance from the nivolumab population PK model",
      units = "L/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply in the canonical L/h; the model multiplies by 1000 because the coefficient is printed per mL/h ('Clearance (mL/h)' / 'Baseline clearance (mL/h)'). Linear and uncentred. The Bajaj 2017 reference-patient baseline clearance is about 9.4 mL/h (0.0094 L/h).",
      source_name = "Baseline clearance"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the logit / log-hazard, per kg, uncentred.",
      source_name = "Body weight"
    ),
    TUMSZ = list(
      description = "Baseline tumour size (sum of target-lesion diameters)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply in mm; the model divides by 10 because the coefficient is printed per cm ('Baseline tumor size (cm)').",
      source_name = "Baseline tumor size"
    ),
    PLT = list(
      description = "Baseline platelet count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "10^9/L equals the printed 10^3/uL, so no conversion ('Baseline platelets').",
      source_name = "Baseline platelets"
    ),
    N_PRIOR_LINES = list(
      description = "Number of prior systemic cancer therapies",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = "Printed as 'Number of prior cancer therapies (2:<2)': the model applies the coefficient to the indicator N_PRIOR_LINES >= 2. CheckMate 025 enrolled patients after one or two prior antiangiogenic regimens.",
      source_name = "Number of prior cancer therapies"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "not reported",
    weight_range = "not reported",
    disease_state = "Advanced or metastatic clear-cell renal cell carcinoma after antiangiogenic therapy (CheckMate 003 and 025; CheckMate 025 enrolled 37 Japanese patients)",
    dose_range = "Nivolumab 0.1-10 mg/kg IV every 2 weeks (dose-ranging CA209-003) and 3 mg/kg every 2 weeks (phase 2/3 studies)",
    regions = "Global CheckMate studies",
    notes = "RCC overall-survival Cox model; there was no Japanese regional RCC study, so the RCC models were not refitted with additional Japanese data (Discussion). The overall-survival and ORR models together drew on 1749 patients, 134 of them Japanese (Methods, as corrected by the 2021 correction); the per-tumour count is not printed."
  )

  ini({
    # ==================================================================
    # Bei 2020 Supplementary Table S4 'Variable estimates for overall survival'.
    # Each row prints the estimate (log-hazard scale), its SE, the RSE
    # and the hazard ratio exp(estimate); the estimates are
    # transcribed as printed. A Cox regression has no intercept and
    # no baseline hazard is encoded; see the vignette.
    # No IIV, no residual error and no observation endpoint.
    # ==================================================================
    cov_sex_male_haz <- -0.491; label("Log hazard ratio for male versus female (unitless)") # Table S4, Sex (male:female): -0.491 (SE 0.197; HR 0.61)
    cov_region_row_haz <- 0.036; label("Log hazard ratio for rest of world versus USA/Canada (unitless)") # Table S4, Region (rest of world:USA/Canada): 0.036 (SE 0.223; HR 1.04)
    cov_region_westerneurope_haz <- 0.51; label("Log hazard ratio for Western Europe versus USA/Canada (unitless)") # Table S4, Region (Western Europe:USA/Canada): 0.510 (SE 0.177; HR 1.67)
    cov_mskcc_intermediate_haz <- 0.635; label("Log hazard ratio for MSKCC intermediate versus favourable risk (unitless)") # Table S4, MSKCC risk group (intermediate:favorable): 0.635 (SE 0.193; HR 1.89)
    cov_mskcc_poor_haz <- 0.461; label("Log hazard ratio for MSKCC poor versus favourable risk (unitless)") # Table S4, MSKCC risk group (poor:favorable): 0.461 (SE 0.249; HR 1.59)
    cov_neut_haz <- 0.009; label("Log hazard ratio per 10^9/L of baseline neutrophil count (L/10^9)") # Table S4, Baseline ANC (x 10^3/uL): 0.009 (SE 0.042; HR 1.01)
    cov_age_haz <- 0.001; label("Log hazard ratio per year of age (1/year)") # Table S4, Age (year): 0.001 (SE 0.007; HR 1.00)
    cov_cav_haz <- -0.005; label("Log hazard ratio per unit natural-log Cavgd28 (unitless)") # Table S4, log(Cavgd28) (ug/mL): -0.005 (SE 0.208; HR 0.99)
    cov_cli_haz <- 0.146; label("Log hazard ratio per mL/h of baseline nivolumab clearance (1/(mL/h))") # Table S4, Baseline clearance (mL/h): 0.146 (SE 0.016; HR 1.16)
    cov_wt_haz <- -0.022; label("Log hazard ratio per kg of baseline body weight (1/kg)") # Table S4, Body weight (kg): -0.022 (SE 0.005; HR 0.98)
    cov_tumsz_haz <- 0.001; label("Log hazard ratio per cm of baseline tumour size (1/cm)") # Table S4, Baseline tumor size (cm): 0.001 (SE 0.001; HR 1.00)
    cov_plt_haz <- 0.000714; label("Log hazard ratio per 10^9/L of baseline platelet count (L/10^9)") # Table S4, Baseline platelets (x 10^3/uL): printed '<0.001' (SE 0.001; RSE 140.0%; HR 1.00); value = SE / RSE = 0.001 / 1.400, see vignette
    cov_n_prior_lines_haz <- 0.162; label("Log hazard ratio for two versus fewer than two prior cancer therapies (unitless)") # Table S4, Number of prior cancer therapies (2:<2): 0.162 (SE 0.164; HR 1.18)
  })

  model({
    # Unit conversions and derived indicators: canonical covariate
    # columns -> the units and levels the table prints.
    cli_mlh <- CLI * 1000
    tumsz_cm <- TUMSZ / 10
    neut_e3 <- NEUT / 1000
    prior_ge2 <- 0
    if (N_PRIOR_LINES >= 2) prior_ge2 <- 1

    # Linear predictor against the all-zero reference patient. Only
    # differences in lhr between two covariate settings are meaningful.
    lhr <- cov_sex_male_haz * (1 - SEXF) +
      cov_region_row_haz * REGION_ROW +
      cov_region_westerneurope_haz * REGION_WESTERNEUROPE +
      cov_mskcc_intermediate_haz * MSKCC_INTERMEDIATE +
      cov_mskcc_poor_haz * MSKCC_POOR +
      cov_neut_haz * neut_e3 +
      cov_age_haz * AGE +
      cov_cav_haz * log(CAV) +
      cov_cli_haz * cli_mlh +
      cov_wt_haz * WT +
      cov_tumsz_haz * tumsz_cm +
      cov_plt_haz * PLT +
      cov_n_prior_lines_haz * prior_ge2

    hr <- exp(lhr)
  })
}
