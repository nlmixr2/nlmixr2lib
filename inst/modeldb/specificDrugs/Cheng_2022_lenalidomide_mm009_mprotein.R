Cheng_2022_lenalidomide_mm009_mprotein <- function() {
  description <- paste(
    "Stein bi-exponential tumor-growth-inhibition (TGI) model of serum",
    "M-protein in previously treated multiple myeloma, fitted to the",
    "phase III study CC-5013-MM-009 (lenalidomide plus dexamethasone versus",
    "placebo plus dexamethasone; Cheng 2022). M-protein follows",
    "y(t) = y0 * (exp(-SR * t) + exp(PR * t) - 1) with an arm-specific",
    "shrinkage rate SR (TRT_LENALIDOMIDE = 1 selects the lenalidomide arm),",
    "a common growth rate PR and the observed baseline M-protein y0",
    "(MCPROT). No drug exposure enters the model. The individual predicted",
    "week-4 fractional change from baseline (rcfb4_mprotein) is the input",
    "of the companion PFS model",
    "modellib('Cheng_2022_lenalidomide_mm009_pfs'). Time is in days.",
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
    TRT_LENALIDOMIDE = list(
      description = "Randomised arm of CC-5013-MM-009: 1 = lenalidomide 25 mg once daily on days 1-21 plus dexamethasone, 0 = placebo plus dexamethasone.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo + dexamethasone arm)",
      notes = "Time-fixed per subject. Selects SR1 (treatment arm) when 1 and SR2 (control arm) when 0 (Cheng 2022 Table 2 note). Background dexamethasone is not part of the regimen definition of the TRT_ family.",
      source_name = "treatment arm (SR1 vs SR2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 353L,
    n_studies = 1L,
    age_range = "36-86 years (median 64)",
    sex_female_pct = 40.5,
    race_ethnicity = "White 81.9%, Black or African American 11.9%, Asian 2.0%, other 4.2%",
    disease_state = "previously treated multiple myeloma (median 2 prior anti-myeloma therapies, range 0-8), lenalidomide-naive",
    dose_range = "lenalidomide 25 mg once daily days 1-21 of 28-day cycles (n = 177) or placebo (n = 176); both arms dexamethasone 40 mg on days 1-4, 9-12, 17-20 for cycles 1-4 and days 1-4 from cycle 5",
    notes = "Phase III CC-5013-MM-009 (NCT00056160), double-blind. Baseline ECOG 0/1/2 in 45.0/47.0/5.7% (Cheng 2022 Table 1). The TGI fit used subjects with a baseline M-protein at the first dose; the per-study count is not reported. Estimation in Monolix 2019R2 (SAEM)."
  )

  ini({
    # Cheng 2022 Table 2, CC-5013-MM-009 columns. Omega rows are random-effect
    # standard deviations (Table 2 footnote a); nlmixr2 variance = omega^2.
    lkse_lenalidomide <- log(0.03000); label("Shrinkage rate SR1 of the lenalidomide + dexamethasone arm (1/day)") # Table 2: SR1 = 0.03000 /day (RSE 5.0%)
    lkse_dexamethasone <- log(0.00780); label("Shrinkage rate SR2 of the placebo + dexamethasone arm (1/day)") # Table 2: SR2 = 0.00780 /day (RSE 12.6%)
    lkge <- log(0.00093); label("Growth rate PR (1/day)") # Table 2: PR = 0.00093 /day (RSE 13.1%)

    etalkse_lenalidomide ~ 1.44 # Table 2: Omega(SR1) = 1.2 (RSE 9.7%); 1.2^2
    etalkse_dexamethasone ~ 0.36 # Table 2: Omega(SR2) = 0.6 (RSE 8.8%); 0.6^2
    etalkge ~ 1.44 # Table 2: Omega(PR) = 1.2 (RSE 8.6%); 1.2^2

    addSd <- 1.2; label("Additive part A of the combined1 residual error (g/L)") # Table 2: A = 1.2 (RSE 8.4%)
    propSd <- 0.2; label("Proportional part B of the combined1 residual error (fraction)") # Table 2: B = 0.2 (RSE 6.8%)
  })
  model({
    kse_lenalidomide <- exp(lkse_lenalidomide + etalkse_lenalidomide)
    kse_dexamethasone <- exp(lkse_dexamethasone + etalkse_dexamethasone)
    kse <- kse_lenalidomide * TRT_LENALIDOMIDE + kse_dexamethasone * (1 - TRT_LENALIDOMIDE)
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
