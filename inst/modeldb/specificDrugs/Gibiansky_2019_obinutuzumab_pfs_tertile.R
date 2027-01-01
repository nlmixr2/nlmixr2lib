Gibiansky_2019_obinutuzumab_pfs_tertile <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-efficacy model for ",
    "PROGRESSION-FREE SURVIVAL with obinutuzumab exposure as a ",
    "CATEGORICAL covariate, in adults with rituximab-refractory follicular ",
    "lymphoma in the phase III GADOLIN study (Gibiansky 2019, n = 294: 128 ",
    "on obinutuzumab plus bendamustine who received at least 5 ",
    "obinutuzumab doses and 166 on bendamustine alone). Each tertile of ",
    "the induction-period mean obinutuzumab concentration (CAV: low below ",
    "313, middle 313 to below 400, high 400 ug/mL and above) has its own log ",
    "hazard ratio against the bendamustine-only arm (CAV = 0): -0.9956, ",
    "-0.8062 and -1.194, plus 0.564 for bone-marrow involvement at ",
    "baseline. Outputs lhr and hr. NO BASELINE HAZARD IS ENCODED: the Cox ",
    "fit leaves it nonparametric and the paper does not print it. There is ",
    "no PK layer and no ODE; CAV derives from the companion population PK ",
    "model Gibiansky_2019_obinutuzumab. Sister models: ",
    "Gibiansky_2019_obinutuzumab_pfs (continuous exposure) and ",
    "Gibiansky_2019_obinutuzumab_os (overall survival)."
  )
  reference <- paste(
    "Gibiansky E, Gibiansky L, Buchheit V, Frey N, Brewster M,",
    "Fingerle-Rowson G, Jamois C. Pharmacokinetics, exposure, efficacy and",
    "safety of obinutuzumab in rituximab-refractory follicular lymphoma",
    "patients in the GADOLIN phase III study. Br J Clin Pharmacol.",
    "2019;85(9):1935-1945. doi:10.1111/bcp.13974. Coefficients from",
    "Table 2 (PFS, with exposure as categorical covariate) and tertile",
    "boundaries from its footnote.",
    sep = " "
  )
  vignette <- "Gibiansky_2019_obinutuzumab"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "hr (relative hazard of progression or death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual mean obinutuzumab serum concentration over the induction period (Cmean). Supplied as data: this model has no PK layer; the model assigns the exposure tertile from it.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Cumulative AUC from the first dose to 28 days after the last induction dose, divided by the length of that interval (Gibiansky 2019 Supplementary Methods), from the individual post hoc parameters of modellib('Gibiansky_2019_obinutuzumab'). Set to 0 for the bendamustine-only arm, the reference category. Tertiles (Table 2 footnote): low 141-313, middle 313-400, high 400-794 ug/mL; a value exactly at 313 or 400 ug/mL is assigned to the higher tertile. Values below 141 or above 794 ug/mL lie outside the analysed range and fall into the low or high tertile.",
      source_name = "Cmean"
    ),
    DIS_BONE_MARROW_INVOLVEMENT = list(
      description = "Bone-marrow involvement by lymphoma at baseline (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no bone-marrow involvement)",
      notes = "Table 2 row 'Bone marrow involvement at baseline, yes vs no' in the tertile model. Figure 2 counts 87 'Yes' and 207 'No/other' patients, so an unknown status was coded 0.",
      source_name = "BMINV"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 294L,
    n_studies = 1L,
    n_observations = "294 right-censored progression-free-survival times (one per patient)",
    age_range = "not reported for the exposure-response subset; GADOLIN obinutuzumab arm in the PK analysis mean 61.7 years (SD 11.2, Table S4)",
    weight_range = "not reported for the exposure-response subset; GADOLIN PK analysis mean 80.8 kg (SD 17.2, Table S4)",
    sex_female_pct = NA_real_,
    disease_state = "Rituximab-refractory follicular lymphoma (GADOLIN, NCT01059630)",
    dose_range = "Obinutuzumab 1000 mg IV on days 1, 8 and 15 of cycle 1 and day 1 of cycles 2-6 (28-day cycles) with bendamustine, then 1000 mg every 2 months for up to 2 years; control arm bendamustine alone",
    regions = "multinational",
    notes = "Same 294 patients as Gibiansky_2019_obinutuzumab_pfs. Figure 3 numbers at risk at time 0: control 166, low tertile 43, middle 42, high 43. The hazard ratios are not ordered across the tertiles and their 95% confidence intervals overlap (Results). Data cut-off 1 May 2015."
  )

  ini({
    # Gibiansky 2019 Table 2, 'PFS, with exposure as categorical covariate
    # (Cmean tertiles)'. Log-hazard scale, reference = bendamustine-only
    # arm without bone-marrow involvement. The same HRs are printed in
    # Figure 3.
    cov_cav_low_haz <- -0.9956; label("Log hazard ratio for progression or death in the low Cmean tertile (141-313 ug/mL) versus bendamustine alone (unitless)") # Table 2 'Low tertile of Cmean': beta -0.9956, SE 0.2603, HR 0.3695 (0.2219 to 0.6154)
    cov_cav_mid_haz <- -0.8062; label("Log hazard ratio for progression or death in the middle Cmean tertile (313-400 ug/mL) versus bendamustine alone (unitless)") # Table 2 'Middle tertile of Cmean': beta -0.8062, SE 0.2565, HR 0.4466 (0.2701 to 0.7383)
    cov_cav_high_haz <- -1.194; label("Log hazard ratio for progression or death in the high Cmean tertile (400-794 ug/mL) versus bendamustine alone (unitless)") # Table 2 'High tertile of Cmean': beta -1.194, SE 0.2711, HR 0.3031 (0.1782 to 0.5156)
    cov_bone_marrow_involvement_haz <- 0.564; label("Log hazard ratio for progression or death with bone-marrow involvement at baseline (unitless)") # Table 2 tertile model 'Bone marrow involvement at baseline, yes vs no': beta 0.564, SE 0.1703, HR 1.758
  })

  model({
    # Exposure-tertile indicators from the Table 2 footnote boundaries;
    # CAV = 0 (bendamustine alone) sets all three to 0.
    cav_low <- (CAV > 0) * (CAV < 313)
    cav_mid <- (CAV >= 313) * (CAV < 400)
    cav_high <- (CAV >= 400)

    lhr <- cov_cav_low_haz * cav_low + cov_cav_mid_haz * cav_mid + cov_cav_high_haz * cav_high +
      cov_bone_marrow_involvement_haz * DIS_BONE_MARROW_INVOLVEMENT
    hr <- exp(lhr)
  })
}
