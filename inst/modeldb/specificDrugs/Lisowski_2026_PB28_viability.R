Lisowski_2026_PB28_viability <- function() {
  description <- paste(
    "In vitro (A549-ACE2 cells). Static three-parameter Hill",
    "concentration-response model of A549-ACE2 cell viability at 72 h",
    "versus the applied sigma-1 receptor antagonist PB28 concentration",
    "(Lisowski 2026, Equation 13, Table 1). Relative viability (normalized",
    "to the untreated control, %) falls sigmoidally from an upper plateau",
    "amax toward zero (amin fixed to 0, complete loss as PB28 -> infinity)",
    "with half-cytotoxic concentration CC50 and Hill coefficient NA,",
    "driven by the static covariate CONC_PB28_UM. No dynamics: the output",
    "is the predicted relative viability. Deterministic typical-value model",
    "(no between-subject variability, no residual error). The Hill",
    "coefficient NA is poorly identified (95% CI [2.83, 438.71]); viability",
    "stays at or above control across all tested concentrations, so the",
    "companion viral-dynamics model modellib(",
    "'Lisowski_2026_PB28_viraldynamics') assumes PB28 does not affect",
    "viability. The end-point viral-load concentration-response is",
    "modellib('Lisowski_2026_PB28_inhibition')."
  )
  reference <- paste(
    "Lisowski B, Bernhauerova V, et al. In Vitro Analysis and Dynamic",
    "Modeling of SARS-CoV-2 Infection Inhibition by Sigma-1 Receptor",
    "Antagonist PB28. Bull Math Biol. 2026. doi:10.1007/s11538-026-01642-2;",
    "PMID 42176142; PMCID PMC13198474.",
    "Cell-viability equation is Equation (13); parameter values are Table 1."
  )
  vignette <- "Lisowski_2026_PB28"
  units <- list(
    time = "h (nominal; the model is static at the 72 h read-out)",
    dosing = "(no dosing; CONC_PB28_UM is the applied in-vitro concentration in uM)",
    concentration = "% relative viability (normalized to untreated control)"
  )

  covariateData <- list(
    CONC_PB28_UM = list(
      description = paste(
        "Static (time-invariant) PB28 concentration applied to the",
        "A549-ACE2 culture medium (uM). Drives the sigmoidal",
        "concentration-response of relative cell viability; set to 0 for",
        "the untreated control (predicted viability = amax)."
      ),
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cell-viability (Alamar blue) assays were read 48 h after",
        "treatment across the tested PB28 concentrations (Figure 2)."
      ),
      source_name = "C"
    )
  )

  paper_specific_parameters <- c(
    "viability_min",
    "lcc50",
    "lviability_max"
  )

  population <- list(
    species = "in vitro (A549-ACE2 cells)",
    n_subjects = NA_integer_,
    disease_state = "n/a (in-vitro cell-viability assay; uninfected cells)",
    dose_range = "PB28 up to ~10 uM",
    notes = paste(
      "A549-ACE2 cell viability measured with Alamar blue 48 h after PB28",
      "treatment, expressed as a percentage relative to untreated cells",
      "(100%) and ethanol-lysed cells (0%). Equation 13 fitted to relative",
      "viability with the emcee MCMC sampler; parameters are the",
      "maximum-likelihood estimates of Table 1."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Cell-viability Hill concentration-response (Equation 13), Table 1
    # maximum-likelihood estimates. amin fixed to 0 (viability -> 0 as
    # PB28 -> infinity). Deterministic typical-value model (no IIV, no
    # residual error: the authors' sigma is a mean SD of the data, not a
    # tabulated model parameter).
    # -------------------------------------------------------------------
    viability_min <- fixed(0)
    label("Lower viability plateau Amin, at high PB28 (%)") # Table 1 Amin = 0 (fixed)
    lviability_max <- log(109.25)
    label("Upper viability plateau Amax, untreated (%)") # Table 1 Amax = 109.25; 95% CI [107.40, 110.99]
    lcc50 <- log(11.305)
    label("PB28 half-maximum cytotoxic/cytostatic concentration CC50 (uM)") # Table 1 CC50 = 11.305; 95% CI [10.030, 16.023]
    hill <- 10.73
    label("Hill coefficient NA (unitless)") # Table 1 NA = 10.73; 95% CI [2.83, 438.71] (poorly identified)
  })

  model({
    viability_max <- exp(lviability_max)
    cc50 <- exp(lcc50)

    # Static applied PB28 concentration (0 for the untreated control).
    pb28 <- CONC_PB28_UM

    # Equation 13, written in the algebraically equivalent ratio form
    #   A = Amin + (Amax - Amin) / (1 + (C/CC50)^NA)
    # (= Amin + (Amax - Amin)/(1 + 10^(NA*(log10 C - log10 CC50)))) so that
    # the untreated control C = 0 returns the upper plateau Amax without an
    # undefined log10(0).
    ratio <- (pb28 / cc50)^hill
    viability <- viability_min + (viability_max - viability_min) / (1 + ratio)
  })
}
