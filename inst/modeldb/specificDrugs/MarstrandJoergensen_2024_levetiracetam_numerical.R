MarstrandJoergensen_2024_levetiracetam_numerical <- function() {
  description <- paste(
    "Hyperbolic Emax model relating the time-averaged plasma levetiracetam",
    "concentration (AUC over the PET occupancy window divided by its",
    "duration) to brain synaptic vesicle glycoprotein 2A (SV2A) occupancy",
    "measured with [11C]UCB-J PET in healthy adults given a single",
    "intravenous levetiracetam dose of 5-30 mg/kg (Marstrand-Joergensen",
    "2024). Occupancy from the Numerical solution of the single-scan",
    "displacement model; exposure window from the start of the",
    "levetiracetam infusion to the end of the displacement scan (about",
    "60 min). Emax = 102.6% (unconstrained, so slightly above 100%), IC50 = 11.8 ug/mL. Static exposure-occupancy",
    "regression with no PK layer and no ODE: exposure is supplied as the",
    "CAV data column. Typical-value model: the source reports no residual error. The output ro is the occupancy in percent. The sibling",
    "fits are modellib('MarstrandJoergensen_2024_levetiracetam_singlestep')",
    "and modellib('MarstrandJoergensen_2024_levetiracetam_lassen')."
  )
  reference <- paste(
    "Marstrand-Joergensen MR, Laurell GL, Herrmann S, Nasser A, Johansen A,",
    "Lund A, Andersen TL, Knudsen GM, Pinborg LH. Assessment of cerebral",
    "drug occupancy in humans using a single PET-scan: A [11C]UCB-J PET",
    "study. Eur J Nucl Med Mol Imaging. 2024;51(11):3292-3304.",
    "doi:10.1007/s00259-024-06759-x"
  )
  vignette <- "MarstrandJoergensen_2024_levetiracetam"
  units <- list(
    time = "n/a (static exposure-occupancy regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "ug/mL (CAV exposure column; the output ro is brain SV2A occupancy in percent)"
  )

  covariateData <- list(
    CAV = list(
      description = "Time-averaged plasma levetiracetam concentration over the displacement-scan occupancy window: the AUC of plasma levetiracetam from the start of the infusion to the end of the displacement PET scan, divided by that duration. Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Marstrand-Joergensen 2024 Methods 'Binding curves': X is 'the area",
        "under the curve (AUC) of the plasma LEV concentration and",
        "normalized against sample duration (approximately 60 min for",
        "displacement scans ...)'. Table 3 'Displacement scan, Average AUC of",
        "LEV' gives 11-68 ug/mL for doses of 5-30 mg/kg. Total plasma",
        "levetiracetam by HPLC-UV, arterial samples 2.5-60 min after the",
        "4-min infusion. The averaging window is the occupancy-assessment",
        "window, not a dosing interval: with one dose and a window of about",
        "64 min (Table 3 total / average AUC), CAV is far above the",
        "steady-state trough of a twice-daily regimen at the same dose. The",
        "paper's equivalent total-AUC fit has IC50 = 762 ug*min/mL",
        "(= 11.8 ug/mL x about 64.6 min)."
      ),
      source_name = "Average AUC of LEV (displacement scan)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 1L,
    age_range = "25-47 years",
    age_mean = "37.5 years (SD 8.4; Table 1; the abstract prints 35.5)",
    weight_range = "50-109 kg",
    weight_mean = "78 kg (SD 18)",
    sex_female_pct = 45.5,
    disease_state = "healthy adults",
    dose_range = "levetiracetam 5-30 mg/kg as a single 4-min intravenous infusion about 60 min after the [11C]UCB-J bolus (displacement scan)",
    regions = "Denmark (Copenhagen University Hospital Rigshospitalet; NCT05450822)",
    notes = paste(
      "Marstrand-Joergensen 2024 Methods 'PET study design' and Table 1:",
      "11 healthy adults (5 female, 6 male) each underwent a 120-min",
      "[11C]UCB-J displacement scan (levetiracetam given about 63 min after",
      "the tracer) and a 120-min block scan (levetiracetam given before the",
      "tracer). Five were scanned twice on the same day; six on separate",
      "days with an identical second dose. Arterial input function and",
      "plasma levetiracetam from the radial artery. One occupancy and one",
      "exposure per subject (n = 11 points per fit), fitted by nonlinear",
      "least squares (GraphPad Prism / R)."
    )
  )

  ini({
    # Marstrand-Joergensen 2024 Results 'Estimates from the Emax model':
    # two-parameter unconstrained Emax model (Equation 1) for the Numerical
    # solution. Fixing Emax to 100% did not improve the fit (p = 0.81), so the
    # unconstrained estimates are the reported result.
    emax <- 102.6
    label("Maximum brain SV2A occupancy, Emax (%)") # Results 'Estimates from the Emax model': Numerical Emax 102.6% (95% CI 84-131)
    lec50 <- log(11.8)
    label("Time-averaged plasma levetiracetam concentration giving half of Emax; the paper's IC50 (ug/mL)") # Results 'Estimates from the Emax model' and Abstract: Numerical average IC50 11.8 ug/mL (95% CI 4-25)
  })

  model({
    ec50 <- exp(lec50)
    # Marstrand-Joergensen 2024 Methods 'Binding curves', Equation 1:
    # Y = Emax * X / (IC50 + X); the paper's IC50 is ec50 here
    ro <- emax * CAV / (ec50 + CAV)
  })
}
