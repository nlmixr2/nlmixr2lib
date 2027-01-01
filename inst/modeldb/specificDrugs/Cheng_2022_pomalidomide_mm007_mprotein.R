Cheng_2022_pomalidomide_mm007_mprotein <- function() {
  description <- paste(
    "Stein bi-exponential tumor-growth-inhibition (TGI) model of serum",
    "M-protein in relapsed and refractory multiple myeloma, fitted to the",
    "phase III study CC-4047-MM-007 (pomalidomide plus bortezomib plus",
    "low-dose dexamethasone versus bortezomib plus low-dose dexamethasone;",
    "Cheng 2022). M-protein follows y(t) = y0 * (exp(-SR * t) +",
    "exp(PR * t) - 1) with an arm-specific shrinkage rate SR",
    "(TRT_BORTEZOMIB_POMALIDOMIDE = 1 selects the triplet arm), a common",
    "growth rate PR and the observed baseline M-protein y0 (MCPROT). No",
    "drug exposure enters the model. The individual predicted week-4",
    "fractional change from baseline (rcfb4_mprotein) is the input of the",
    "companion PFS model modellib('Cheng_2022_pomalidomide_mm007_pfs').",
    "Time is in days.",
    sep = " "
  )
  reference <- paste(
    "Cheng Y, Hong K, Chen N, Yu X, Peluso T, Zhou S, Li Y.",
    "Aiding early clinical drug development by elucidation of the",
    "relationship between tumor growth inhibition and survival in",
    "relapsed/refractory multiple myeloma patients.",
    "EJHaem. 2022;3(3):815-827. doi:10.1002/jha2.494.",
    "Structural model Equation 1; parameter estimates Table 2.",
    sep = " "
  )
  vignette <- "Cheng_2022_myeloma_mprotein_pfs"

  units <- list(
    time = "day",
    dosing = "n/a (no dose events; treatment enters only through the arm-specific shrinkage rate)",
    concentration = "g/L (serum M-protein)"
  )

  compartmentData <- list(
    growth = list(
      analyte = "M-protein, treatment-resistant (growing) component",
      units = "g/L",
      specimen = "serum",
      verified = TRUE
    ),
    shrink = list(
      analyte = "M-protein, treatment-sensitive (shrinking) component",
      units = "g/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    MCPROT = list(
      description = "Observed baseline serum M-protein concentration at the cycle 1 day 1 visit, the Stein baseline y0.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. Cheng 2022 Methods: y0 is 'the M-protein level at the cycle 1 day 1 visit; fixed to the observed values'. Initialises both Stein sub-states, so mprotein(0) = MCPROT. Units g/L as on the Figure 2 y-axis (the register default is g/dL; 1 g/dL = 10 g/L).",
      source_name = "y0"
    ),
    TRT_BORTEZOMIB_POMALIDOMIDE = list(
      description = "Randomised arm of CC-4047-MM-007: 1 = pomalidomide 4 mg on days 1-14 plus bortezomib 1.3 mg/m^2 plus low-dose dexamethasone, 0 = bortezomib plus low-dose dexamethasone.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (bortezomib + low-dose dexamethasone arm, i.e. TRT_BORTEZOMIB = 1)",
      notes = "Time-fixed per subject. Selects SR1 (treatment arm) when 1 and SR2 (control arm) when 0 (Cheng 2022 Table 2 note). Both arms receive bortezomib and dexamethasone; the indicator flags the pomalidomide-containing triplet.",
      source_name = "treatment arm (SR1 vs SR2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 559L,
    n_studies = 1L,
    age_range = "27-89 years (median 68)",
    sex_female_pct = 46.0,
    race_ethnicity = "White 84.3%, Black or African American 3.8%, Asian 3.9%, other 7.0%, not collected 1.1%",
    disease_state = "relapsed and refractory multiple myeloma, earlier line (median 2 prior anti-myeloma therapies, range 1-5), lenalidomide-exposed",
    dose_range = "pomalidomide 4 mg days 1-14 + bortezomib 1.3 mg/m^2 (days 1, 4, 8, 11 in cycles 1-8; days 1, 8 thereafter) + dexamethasone 20 mg (10 mg if > 75 years) (n = 281), versus the same bortezomib and dexamethasone without pomalidomide (n = 278)",
    notes = "Phase III CC-4047-MM-007 (NCT01734928). Baseline ECOG 0/1/2 in 51.2/42.9/5.9% (Cheng 2022 Table 1). The TGI fit used subjects with a baseline M-protein at the first dose; the per-study count is not reported. Estimation in Monolix 2019R2 (SAEM)."
  )

  ini({
    # Cheng 2022 Table 2, CC-4047-MM-007 columns. Omega rows are random-effect
    # standard deviations (Table 2 footnote a); nlmixr2 variance = omega^2.
    lkse_bortezomib_pomalidomide <- log(0.03000); label("Shrinkage rate SR1 of the pomalidomide + bortezomib + low-dose dexamethasone arm (1/day)") # Table 2: SR1 = 0.03000 /day (RSE 4.3%)
    lkse_bortezomib <- log(0.01500); label("Shrinkage rate SR2 of the bortezomib + low-dose dexamethasone arm (1/day)") # Table 2: SR2 = 0.01500 /day (RSE 6.5%)
    lkge <- log(0.00095); label("Growth rate PR (1/day)") # Table 2: PR = 0.00095 /day (RSE 8.6%)

    etalkse_bortezomib_pomalidomide ~ 0.4225 # Table 2: Omega(SR1) = 0.65 (RSE 5.4%); 0.65^2
    etalkse_bortezomib ~ 0.7569 # Table 2: Omega(SR2) = 0.87 (RSE 6.7%); 0.87^2
    etalkge ~ 2.4649 # Table 2: Omega(PR) = 1.57 (RSE 4.6%); 1.57^2

    addSd <- 0.55; label("Additive part A of the combined1 residual error (g/L)") # Table 2: A = 0.55 (RSE 3.9%)
    propSd <- 0.10; label("Proportional part B of the combined1 residual error (fraction)") # Table 2: B = 0.10 (RSE 3.4%)
  })
  model({
    kse_bortezomib_pomalidomide <- exp(lkse_bortezomib_pomalidomide + etalkse_bortezomib_pomalidomide)
    kse_bortezomib <- exp(lkse_bortezomib + etalkse_bortezomib)
    kse <- kse_bortezomib_pomalidomide * TRT_BORTEZOMIB_POMALIDOMIDE +
      kse_bortezomib * (1 - TRT_BORTEZOMIB_POMALIDOMIDE)
    kge <- exp(lkge + etalkge)

    # Cheng 2022 Equation 1: y(t) = y0 * (exp(-SR * t) + exp(PR * t) - 1).
    d/dt(growth) <- kge * growth
    d/dt(shrink) <- -kse * shrink
    growth(0) <- MCPROT
    shrink(0) <- MCPROT
    mprotein <- growth + shrink - MCPROT

    # Cheng 2022 Equation 2 at week 4 (day 28).
    rcfb4_mprotein <- exp(-kse * 28) + exp(kge * 28) - 2

    # Table 2 footnote b: Monolix combined1 error, y = f + (A + B * f) * e.
    mprotein ~ add(addSd) + prop(propSd) + combined1()
  })
}
