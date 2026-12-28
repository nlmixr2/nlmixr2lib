Gibiansky_2019_obinutuzumab_os <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-efficacy model for OVERALL ",
    "SURVIVAL in adults with rituximab-refractory follicular lymphoma in ",
    "the phase III GADOLIN study (Gibiansky 2019, n = 295: 129 on ",
    "obinutuzumab plus bendamustine who received at least 5 obinutuzumab ",
    "doses and 166 on bendamustine alone). The log relative hazard is ",
    "-0.1645 * log(CAV + 1) + 0.05785 * AGE + 0.8759 * ",
    "DIS_BONE_MARROW_INVOLVEMENT, where CAV is the individual mean ",
    "obinutuzumab serum concentration over the induction period (Cmean, ",
    "ug/mL; 0 for the bendamustine-only arm) and AGE is in years. The ",
    "paper prints 'Log Cmean'; the + 1 keeps the bendamustine-only arm at ",
    "the reference and changes the hazard ratio by under 0.2% across the ",
    "analysed Cmean range. Outputs lhr and hr. NO BASELINE HAZARD IS ",
    "ENCODED: the Cox fit leaves it nonparametric and the paper does not ",
    "print it. There is no PK layer and no ODE; CAV derives from the ",
    "companion population PK model Gibiansky_2019_obinutuzumab. Sister ",
    "models: Gibiansky_2019_obinutuzumab_pfs and ",
    "Gibiansky_2019_obinutuzumab_pfs_tertile."
  )
  reference <- paste(
    "Gibiansky E, Gibiansky L, Buchheit V, Frey N, Brewster M,",
    "Fingerle-Rowson G, Jamois C. Pharmacokinetics, exposure, efficacy and",
    "safety of obinutuzumab in rituximab-refractory follicular lymphoma",
    "patients in the GADOLIN phase III study. Br J Clin Pharmacol.",
    "2019;85(9):1935-1945. doi:10.1111/bcp.13974. Coefficients from",
    "Table 2 (OS).",
    sep = " "
  )
  vignette <- "Gibiansky_2019_obinutuzumab"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual mean obinutuzumab serum concentration over the induction period (Cmean). Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Cumulative AUC from the first dose to 28 days after the last induction dose, divided by the length of that interval (Gibiansky 2019 Supplementary Methods), from the individual post hoc parameters of modellib('Gibiansky_2019_obinutuzumab'). Set to 0 for the bendamustine-only arm. Enters as log(CAV + 1) with the natural logarithm: Table 2 prints 'Log Cmean' without saying how the control arm (Cmean = 0) was coded, and the final model has no treatment-arm term, so the control arm must sit at a log-exposure of 0; log(CAV + 1) does that and differs from log(CAV) by less than 0.0071 (a 0.12% change in hr) for CAV of 141 ug/mL and above. The natural logarithm follows the paper's other log covariate (Table S4 'Log(BSIZ)' mean 7.98 log(mm^2) for tumour sizes of a few thousand mm^2). Range 141-794 ug/mL in the obinutuzumab patients (Table 2 footnote).",
      source_name = "Cmean"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters LINEARLY and UNCENTRED (Table 2 'Age (as a continuous covariate), increase of 1 y'); the centring of a Cox covariate only moves the unreported baseline hazard, so only ratios of hr between patients are meaningful.",
      source_name = "Age"
    ),
    DIS_BONE_MARROW_INVOLVEMENT = list(
      description = "Bone-marrow involvement by lymphoma at baseline (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no bone-marrow involvement)",
      notes = "Table 2 OS row 'Bone marrow involvement at baseline, yes vs no'. In the PFS analysis set Figure 2 counts 87 'Yes' and 207 'No/other' patients, so an unknown status was coded 0.",
      source_name = "BMINV"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 295L,
    n_studies = 1L,
    n_observations = "295 right-censored overall-survival times (one per patient)",
    age_range = "not reported for the exposure-response subset; GADOLIN obinutuzumab arm in the PK analysis mean 61.7 years (SD 11.2, Table S4)",
    weight_range = "not reported for the exposure-response subset; GADOLIN PK analysis mean 80.8 kg (SD 17.2, Table S4)",
    sex_female_pct = NA_real_,
    disease_state = "Rituximab-refractory follicular lymphoma (GADOLIN, NCT01059630)",
    dose_range = "Obinutuzumab 1000 mg IV on days 1, 8 and 15 of cycle 1 and day 1 of cycles 2-6 (28-day cycles) with bendamustine, then 1000 mg every 2 months for up to 2 years; control arm bendamustine alone",
    regions = "multinational",
    notes = "Obinutuzumab plus bendamustine patients who received fewer than 5 obinutuzumab doses (3 cycles) were excluded (Table 2 footnote). Data cut-off 1 May 2015 (120-day safety update); the OS data were immature, which is why no tertile model was fitted for OS (Results). Screened covariates as for PFS (Supplementary Methods)."
  )

  ini({
    # Gibiansky 2019 Table 2, 'OS'. Log-hazard scale.
    cov_log_cav_haz <- -0.1645; label("Log hazard ratio for death per unit of natural-log induction-period Cmean (unitless)") # Table 2 OS 'Log Cmean (as a continuous covariate)': beta -0.1645, SE 0.04736, HR 0.8484 (0.7731 to 0.9309)
    cov_age_haz <- 0.05785; label("Log hazard ratio for death per year of age (1/year)") # Table 2 OS 'Age (as a continuous covariate), increase of 1 y': beta 0.05785, SE 0.01257, HR 1.06 (1.034 to 1.086)
    cov_bone_marrow_involvement_haz <- 0.8759; label("Log hazard ratio for death with bone-marrow involvement at baseline (unitless)") # Table 2 OS 'Bone marrow involvement at baseline, yes vs no': beta 0.8759, SE 0.2494, HR 2.401 (1.473 to 3.914)
  })

  model({
    # Natural-log exposure; log(0 + 1) = 0 keeps the bendamustine-only arm
    # at the reference (see covariateData$CAV$notes).
    lhr <- cov_log_cav_haz * log(CAV + 1) + cov_age_haz * AGE +
      cov_bone_marrow_involvement_haz * DIS_BONE_MARROW_INVOLVEMENT
    hr <- exp(lhr)
  })
}
