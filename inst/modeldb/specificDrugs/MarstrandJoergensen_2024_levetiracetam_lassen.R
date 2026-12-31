MarstrandJoergensen_2024_levetiracetam_lassen <- function() {
  description <- paste(
    "Hyperbolic Emax model relating the time-averaged plasma levetiracetam",
    "concentration (AUC over the PET occupancy window divided by its",
    "duration) to brain synaptic vesicle glycoprotein 2A (SV2A) occupancy",
    "measured with [11C]UCB-J PET in healthy adults given a single",
    "intravenous levetiracetam dose of 5-30 mg/kg (Marstrand-Joergensen",
    "2024). Occupancy from the two-scan Lassen plot (baseline VT from the",
    "pre-drug part of the displacement scan, drug VT from the block scan);",
    "exposure window is the whole 120-min block scan, which started about",
    "100 min after the levetiracetam infusion. Emax = 101%, IC50 = 6.3",
    "ug/mL. This is the reference method the single-scan displacement",
    "model was validated against. Static exposure-occupancy",
    "regression with no PK layer and no ODE: exposure is supplied as the",
    "CAV data column. Typical-value model: the source reports no residual error. The output ro is the occupancy in percent. The sibling",
    "fits are modellib('MarstrandJoergensen_2024_levetiracetam_singlestep')",
    "and modellib('MarstrandJoergensen_2024_levetiracetam_numerical')."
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
      description = "Time-averaged plasma levetiracetam concentration over the block-scan occupancy window: the AUC of plasma levetiracetam over the whole 120-min block PET scan, divided by that duration. Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Marstrand-Joergensen 2024 Methods 'Binding curves': X is 'the area",
        "under the curve (AUC) of the plasma LEV concentration and",
        "normalized against sample duration (... 120 min for block scans)'.",
        "Table 3 'Block scan, Average AUC of LEV' gives 7-45 ug/mL for doses",
        "of 5-30 mg/kg. Total plasma levetiracetam by HPLC-UV, arterial",
        "samples 2.5-120 min after the tracer; levetiracetam was given 45-136",
        "min before the block scan started (Table 1). The averaging window is",
        "the occupancy-assessment window, not a dosing interval, and it is",
        "later and longer than the displacement-scan window, so this IC50 is",
        "not interchangeable with the displacement-model IC50s. The paper's",
        "equivalent total-AUC fit has IC50 = 731 ug*min/mL (= 6.3 ug/mL x",
        "about 116 min)."
      ),
      source_name = "Average AUC of LEV (block scan)"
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
    dose_range = "levetiracetam 5-30 mg/kg as a single 4-min intravenous infusion given 45-136 min before the [11C]UCB-J bolus of the block scan",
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
    # two-parameter unconstrained Emax model (Equation 1) for the Lassen plot
    # method. Fixing Emax to 100% did not improve the fit (p = 0.95), so the
    # unconstrained estimates are the reported result.
    emax <- 101
    label("Maximum brain SV2A occupancy, Emax (%)") # Results 'Estimates from the Emax model': Lassen plot Emax 101% (95% CI 71-155)
    lec50 <- log(6.3)
    label("Time-averaged plasma levetiracetam concentration giving half of Emax; the paper's IC50 (ug/mL)") # Results 'Estimates from the Emax model' and Abstract: Lassen plot average IC50 6.3 ug/mL (95% CI 0.08-21)
  })

  model({
    ec50 <- exp(lec50)
    # Marstrand-Joergensen 2024 Methods 'Binding curves', Equation 1:
    # Y = Emax * X / (IC50 + X); the paper's IC50 is ec50 here
    ro <- emax * CAV / (ec50 + CAV)
  })
}
