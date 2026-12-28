Gibiansky_2019_obinutuzumab_pfs <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-efficacy model for ",
    "PROGRESSION-FREE SURVIVAL in adults with rituximab-refractory ",
    "follicular lymphoma in the phase III GADOLIN study (Gibiansky 2019, ",
    "n = 294: 128 on obinutuzumab plus bendamustine who received at least ",
    "5 obinutuzumab doses and 166 on bendamustine alone). The log ",
    "relative hazard is -0.0027 * CAV + 0.5244 * ",
    "DIS_BONE_MARROW_INVOLVEMENT, where CAV is the individual mean ",
    "obinutuzumab serum concentration over the induction period (Cmean, ",
    "ug/mL; 0 for the bendamustine-only arm, which is the reference). ",
    "Outputs lhr and hr. NO BASELINE HAZARD IS ENCODED: the Cox fit ",
    "leaves it nonparametric and the paper does not print it. There is ",
    "no PK layer and no ODE; CAV derives from the companion population PK ",
    "model Gibiansky_2019_obinutuzumab. Sister models: ",
    "Gibiansky_2019_obinutuzumab_pfs_tertile (exposure tertiles) and ",
    "Gibiansky_2019_obinutuzumab_os (overall survival)."
  )
  reference <- paste(
    "Gibiansky E, Gibiansky L, Buchheit V, Frey N, Brewster M,",
    "Fingerle-Rowson G, Jamois C. Pharmacokinetics, exposure, efficacy and",
    "safety of obinutuzumab in rituximab-refractory follicular lymphoma",
    "patients in the GADOLIN phase III study. Br J Clin Pharmacol.",
    "2019;85(9):1935-1945. doi:10.1111/bcp.13974. Coefficients from",
    "Table 2 (PFS, model with exposure as continuous covariate).",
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
      description = "Individual mean obinutuzumab serum concentration over the induction period (Cmean). Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Cumulative AUC from the first dose to 28 days after the last induction dose, divided by the length of that interval (Gibiansky 2019 Supplementary Methods), computed from the patient's actual dosing history and individual post hoc parameters of the population PK model (modellib('Gibiansky_2019_obinutuzumab')). With the nominal GADOLIN induction (1000 mg on days 1, 8 and 15 of cycle 1 and day 1 of cycles 2-6, 28-day cycles) this is AUC(0-168 d) / 168 d. Set to 0 for the bendamustine-only arm, which is the reference of the fit (Figure 2: 'Reference 0'). Enters LINEARLY and UNCENTRED. Range 141-794 ug/mL in the 128 obinutuzumab patients, tertile boundaries 313 and 400 ug/mL (Table 2 footnote), 5th and 95th percentiles 195 and 604 ug/mL (Results).",
      source_name = "Cmean"
    ),
    DIS_BONE_MARROW_INVOLVEMENT = list(
      description = "Bone-marrow involvement by lymphoma at baseline (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no bone-marrow involvement)",
      notes = "Table 2 row 'Bone marrow involvement at baseline, yes vs no'. Figure 2 counts 87 'Yes' and 207 'No/other' patients, so an unknown status was coded 0.",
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
    notes = "Obinutuzumab plus bendamustine patients who received fewer than 5 obinutuzumab doses (3 cycles) were excluded (Table 2 footnote). Data cut-off 1 May 2015 (120-day safety update). Bone-marrow involvement at baseline in 87 of 294 patients (Figure 2). Screened and not retained: body weight, body mass index, age, sex, ECOG performance status, time from diagnosis, baseline tumour size, bulky disease, number of prior therapies, refractory type and status, and baseline white-cell, B-cell and lymphocyte counts (Supplementary Methods)."
  )

  ini({
    # Gibiansky 2019 Table 2, 'PFS, model with exposure as continuous
    # covariate (Cmean)'. Log-hazard scale, reference = bendamustine-only
    # arm (CAV = 0) without bone-marrow involvement.
    cov_cav_haz <- -0.0027; label("Log hazard ratio for progression or death per 1 ug/mL of induction-period Cmean (1/(ug/mL))") # Table 2 'Cmean (as a continuous covariate)': beta -0.0027, SE 0.0005, HR 0.9974 (0.9965 to 0.9983)
    cov_bone_marrow_involvement_haz <- 0.5244; label("Log hazard ratio for progression or death with bone-marrow involvement at baseline (unitless)") # Table 2 'Bone marrow involvement at baseline, yes vs no': beta 0.5244, SE 0.1675, HR 1.689 (1.217 to 2.346)
  })

  model({
    # Linear predictor of the Cox model. Under proportional hazards hr is
    # constant in time: h(t) = h0(t) * hr for the unreported baseline h0(t)
    # of a bendamustine-only patient without bone-marrow involvement.
    lhr <- cov_cav_haz * CAV + cov_bone_marrow_involvement_haz * DIS_BONE_MARROW_INVOLVEMENT
    hr <- exp(lhr)
  })
}
