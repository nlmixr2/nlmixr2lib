Cheng_2022_pomalidomide_mm003_mprotein <- function() {
  description <- paste(
    "Stein bi-exponential tumor-growth-inhibition (TGI) model of serum",
    "M-protein in relapsed and refractory multiple myeloma, fitted to the",
    "phase III study CC-4047-MM-003 (pomalidomide plus low-dose",
    "dexamethasone versus high-dose dexamethasone; Cheng 2022). M-protein",
    "follows y(t) = y0 * (exp(-SR * t) + exp(PR * t) - 1) with an",
    "arm-specific shrinkage rate SR (TRT_POMALIDOMIDE = 1 selects the",
    "pomalidomide arm), a common growth rate PR and the observed baseline",
    "M-protein y0 (MCPROT). No drug exposure enters the model. The",
    "individual predicted week-4 fractional change from baseline",
    "(rcfb4_mprotein) is the input of the companion PFS model",
    "modellib('Cheng_2022_pomalidomide_mm003_pfs'). Time is in days.",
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
      notes = "Time-fixed per subject. Cheng 2022 Methods: y0 is 'the M-protein level at the cycle 1 day 1 visit; fixed to the observed values'. Initialises both Stein sub-states, so mprotein(0) = MCPROT. Units g/L as on the Figure 2 y-axis (the register default is g/dL; 1 g/dL = 10 g/L). Subjects without a baseline value were excluded from the fit (1267 of 1367 subjects across the three studies were modelled).",
      source_name = "y0"
    ),
    TRT_POMALIDOMIDE = list(
      description = "Randomised arm of CC-4047-MM-003: 1 = pomalidomide 4 mg/day on days 1-21 plus low-dose dexamethasone, 0 = high-dose dexamethasone alone.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (high-dose dexamethasone arm)",
      notes = "Time-fixed per subject. Selects SR1 (treatment arm) when 1 and SR2 (control arm) when 0 (Cheng 2022 Table 2 note). Background dexamethasone is not part of the regimen definition of the TRT_ family, so the high-dose dexamethasone control arm carries all TRT_ indicators 0.",
      source_name = "treatment arm (SR1 vs SR2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 455L,
    n_studies = 1L,
    age_range = "35-87 years (median 64)",
    sex_female_pct = 41.1,
    race_ethnicity = "White 78.5%, Black or African American 1.5%, Asian 0.9%, other 0.9%, not collected 18.2%",
    disease_state = "relapsed and refractory multiple myeloma, late line (median 5 prior anti-myeloma therapies, range 2-17), including patients refractory to lenalidomide and bortezomib",
    dose_range = "pomalidomide 4 mg/day days 1-21 of 28-day cycles plus dexamethasone 40 mg (20 mg if > 75 years) on days 1, 8, 15, 22 (n = 302), versus dexamethasone 40 mg (20 mg if > 75 years) on days 1-4, 9-12, 17-20 (n = 153)",
    notes = "Phase III CC-4047-MM-003 (NCT01311687). Baseline ECOG 0/1/2/3 in 32.1/49.2/16.9/0.7% (Cheng 2022 Table 1). The TGI fit used subjects with a baseline M-protein at the first dose; the per-study count is not reported (1267 of 1367 across the three studies). Estimation in Monolix 2019R2 (SAEM)."
  )

  ini({
    # Cheng 2022 Table 2, CC-4047-MM-003 columns. Monolix log-normal
    # parameters; the Omega rows are standard deviations of the random effects
    # (Table 2 footnote a: log(SR1_individual) = log(SR1_pop) + omega(SR1)),
    # so the nlmixr2 variance is omega^2.
    lkse_pomalidomide <- log(0.01330); label("Shrinkage rate SR1 of the pomalidomide + low-dose dexamethasone arm (1/day)") # Table 2: SR1 = 0.01330 /day (RSE 18.7%)
    lkse_dexamethasone <- log(0.00373); label("Shrinkage rate SR2 of the high-dose dexamethasone arm (1/day)") # Table 2: SR2 = 0.00373 /day (RSE 7.7%)
    lkge <- log(0.00383); label("Growth rate PR (1/day)") # Table 2: PR = 0.00383 /day (RSE 5.6%)

    etalkse_pomalidomide ~ 2.1316 # Table 2: Omega(SR1) = 1.46 (RSE 10.3%); 1.46^2
    etalkse_dexamethasone ~ 1.1236 # Table 2: Omega(SR2) = 1.06 (RSE 6.4%); 1.06^2
    etalkge ~ 0.5929 # Table 2: Omega(PR) = 0.77 (RSE 5.6%); 0.77^2

    addSd <- 0.35; label("Additive part A of the combined1 residual error (g/L)") # Table 2: A = 0.35 (RSE 5.6%)
    propSd <- 0.06; label("Proportional part B of the combined1 residual error (fraction)") # Table 2: B = 0.06 (RSE 3.7%)
  })
  model({
    # Each subject carries both arm-specific random effects; only the one for
    # the subject's own arm enters the prediction.
    kse_pomalidomide <- exp(lkse_pomalidomide + etalkse_pomalidomide)
    kse_dexamethasone <- exp(lkse_dexamethasone + etalkse_dexamethasone)
    kse <- kse_pomalidomide * TRT_POMALIDOMIDE + kse_dexamethasone * (1 - TRT_POMALIDOMIDE)
    kge <- exp(lkge + etalkge)

    # Cheng 2022 Equation 1: y(t) = y0 * (exp(-SR * t) + exp(PR * t) - 1),
    # written as two exponential sub-states that share the initial value y0.
    d/dt(growth) <- kge * growth
    d/dt(shrink) <- -kse * shrink
    growth(0) <- MCPROT
    shrink(0) <- MCPROT
    mprotein <- growth + shrink - MCPROT

    # Cheng 2022 Equation 2 at week 4 (day 28): individual predicted fractional
    # change from baseline, (y(28) - y0) / y0. Input of the companion PFS model.
    rcfb4_mprotein <- exp(-kse * 28) + exp(kge * 28) - 2

    # Table 2 footnote b: y = f + (A + B * f) * e, the Monolix combined1 model
    # (the footnote's "base of the natural logarithm" is a misprint for the
    # standard-normal residual).
    mprotein ~ add(addSd) + prop(propSd) + combined1()
  })
}
