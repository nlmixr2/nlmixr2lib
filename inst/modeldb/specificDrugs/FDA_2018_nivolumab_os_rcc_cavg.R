FDA_2018_nivolumab_os_rcc_cavg <- function() {
  description <- "Cox proportional-hazards exposure-response model for OVERALL SURVIVAL in advanced renal cell carcinoma on nivolumab monotherapy (FDA reviewer analysis in BLA 125554/S-048, 2018; N = 604), with first-month Cavg (natural log) as the exposure metric. Outputs the log relative hazard lhr and the relative hazard hr. NO BASELINE HAZARD IS ENCODED: the Cox fit leaves it unspecified and the review does not print it. Exposure enters as a data column; there is no PK layer (the exposures came from the population PK model, see FDA_2018_nivolumab)."
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-048 (Opdivo, nivolumab; 480 mg every 4 weeks dosing regimen) Multi-disciplinary Review, Office of Clinical Pharmacology Review, Appendix 4.3 Exposure Response Analyses (analyses conducted by the FDA reviewer). Reference ID 4228283; approval date March 5, 2018. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/125554Orig1s048.pdf Coefficients from Table 11, PDF p. 185 (review p. 48)."
  vignette <- "FDA_2018_nivolumab"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as a covariate column)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted nivolumab time-averaged serum concentration over the first month of treatment ('Cavg in first month'; Cavg1st in the efficacy analyses)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL nivolumab serum concentration averaged over the first 28 days of treatment (Table 1 'Cavg28'). Empirical-Bayes prediction from a population PK model refitted to PK data from the first two doses only (review Sections 4.1.2 and 4.3.1); supply it as data -- this model has no PK layer. Enters on the NATURAL-LOG scale (row 'Log CAVG (ug/mL)').",
      source_name = "Cavg1st / CAVG"
    ),
    N_PRIOR_LINES_GE2 = list(
      description = "More than one prior systemic anticancer therapy (>= 2 prior regimens)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (one prior regimen or none)",
      notes = "Row 'More than 1 prior cancer therapy'.",
      source_name = "number of prior cancer therapies"
    ),
    TUMSZ = list(
      description = "Baseline tumor burden (sum of target-lesion diameters)",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Row 'Baseline Tumor Burden', linear and uncentred. The review prints no unit. Centimetres are assumed: per millimetre, HR 1.02 would give a 7-fold hazard across a 100 mm range, larger than any other effect in the model, whereas per centimetre it gives 1.22 per 10 cm. See the vignette Assumptions.",
      source_name = "Baseline Tumor Burden"
    ),
    MSKCC_INTERMEDIATE = list(
      description = "MSKCC prognostic risk group intermediate at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (favorable risk when MSKCC_POOR is also 0)",
      notes = "Row 'MSKCC: Intermediate'; reference group favorable.",
      source_name = "MSKCC"
    ),
    MSKCC_POOR = list(
      description = "MSKCC prognostic risk group poor at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (favorable risk when MSKCC_INTERMEDIATE is also 0)",
      notes = "Row 'MSKCC: Poor'; reference group favorable.",
      source_name = "MSKCC"
    ),
    REGION_ROW = list(
      description = "Study region Rest of World (not US/Canada and not Western Europe)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (US/Canada when REGION_WESTERNEUROPE is also 0)",
      notes = "Row 'Region: Rest of World'. Reference region not printed: the RCC data come from CA209003, CA209010 and CA209025, whose regions are US/Canada, Western Europe and Rest of World, so US/Canada is the reference.",
      source_name = "Region"
    ),
    REGION_WESTERNEUROPE = list(
      description = "Study region Western Europe",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (US/Canada when REGION_ROW is also 0)",
      notes = "Row 'Region: Western Europe'; see REGION_ROW for the reference.",
      source_name = "Region"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 604L,
    n_studies = 3L,
    age_range = "Adults; demographics of the exposure-response analysis population are not printed in the review",
    weight_range = "not printed in the review",
    sex_female_pct = NA_real_,
    disease_state = "Advanced or metastatic renal cell carcinoma (CA209003, CA209010, CA209025)",
    dose_range = "Nivolumab IV 0.3 mg/kg Q3W to 10 mg/kg; 67% (N = 403) received 3 mg/kg every 2 weeks",
    regions = "Global",
    notes = "Section 4.3.1.2. Full covariate set (Section 4.2.1.1): sex, age, weight, MSKCC risk group, number of prior cancer therapies, region, platelets, ANC, tumor size. The review regards the positive E-R as confounded, because the randomized dose-ranging trial CA209010 showed a flat dose response."
  )

  ini({
    # Table 11, PDF p. 185 (review p. 48): hazard ratios as printed; each coefficient is
    # log(HR). Natural logarithm for the log-transformed covariates.
    cov_n_prior_lines_ge2_haz <- log(1.29)
    label("Log hazard ratio for more than one prior cancer therapy (unitless)") # Table 11, PDF p. 185 (review p. 48), 'More than 1 prior cancer therapy': HR 1.29 (95% CI 1.01, 1.65), p = 0.0411; log(HR)
    cov_tumsz_haz <- log(1.02)
    label("Log hazard ratio per cm of baseline tumor burden (1/cm)") # Table 11, PDF p. 185 (review p. 48), 'Baseline Tumor Burden': HR 1.02 (95% CI 1.01, 1.04), p = 0.007; log(HR)
    cov_mskcc_intermediate_haz <- log(1.87)
    label("Log hazard ratio for MSKCC intermediate versus favorable risk (unitless)") # Table 11, PDF p. 185 (review p. 48), 'MSKCC: Intermediate': HR 1.87 (95% CI 1.4, 2.49), p = 1.81E-05; log(HR)
    cov_mskcc_poor_haz <- log(2.51)
    label("Log hazard ratio for MSKCC poor versus favorable risk (unitless)") # Table 11, PDF p. 185 (review p. 48), 'MSKCC: Poor': HR 2.51 (95% CI 1.79, 3.51), p = 7.93E-08; log(HR)
    cov_log_cav_haz <- log(0.911)
    label("Log hazard ratio per natural-log unit of first-month Cavg (unitless)") # Table 11, PDF p. 185 (review p. 48), 'Log CAVG (ug/mL)': HR 0.911 (95% CI 0.82, 1.01), p = 0.0805; log(HR)
    cov_region_row_haz <- log(1.03)
    label("Log hazard ratio for Rest of World versus US/Canada (unitless)") # Table 11, PDF p. 185 (review p. 48), 'Region: Rest of World': HR 1.03 (95% CI 0.713, 1.5), p = 0.861; log(HR)
    cov_region_westerneurope_haz <- log(1.54)
    label("Log hazard ratio for Western Europe versus US/Canada (unitless)") # Table 11, PDF p. 185 (review p. 48), 'Region: Western Europe': HR 1.54 (95% CI 1.16, 2.05), p = 0.00303; log(HR)
  })

  model({
    # Linear predictor of the Cox model, uncentred: hr is relative to a
    # patient with every covariate term equal to zero. Under proportional
    # hazards h(t) = h0(t) * hr for the unreported baseline h0(t), so only
    # ratios of hr between patients are interpretable.
    lhr <- cov_n_prior_lines_ge2_haz * N_PRIOR_LINES_GE2 +
      cov_tumsz_haz * TUMSZ +
      cov_mskcc_intermediate_haz * MSKCC_INTERMEDIATE +
      cov_mskcc_poor_haz * MSKCC_POOR +
      cov_log_cav_haz * log(CAV) +
      cov_region_row_haz * REGION_ROW +
      cov_region_westerneurope_haz * REGION_WESTERNEUROPE
    hr <- exp(lhr)
  })
}
