Lisowski_2026_PB28_inhibition <- function() {
  description <- paste(
    "In vitro (A549-ACE2 cells). Static four-parameter Hill",
    "concentration-response model of the SARS-CoV-2 end-point viral load",
    "at 73 h post-infection versus the applied sigma-1 receptor antagonist",
    "PB28 concentration (Lisowski 2026, Equation 11, Table 3). Viral load",
    "falls sigmoidally from an upper plateau vtop (untreated) to a lower",
    "plateau vbot (high PB28) with half-inhibition concentration IC50 and",
    "Hill coefficient N, driven by the static covariate CONC_PB28_UM. No",
    "dynamics: the output is the predicted end-point viral load (and its",
    "log10). Deterministic typical-value model (no between-subject",
    "variability, no residual error). The mechanistic stage-structured",
    "viral dynamics model is modellib(",
    "'Lisowski_2026_PB28_viraldynamics'); its inhibition IC50,eps of 0.257",
    "uM is ~1.7-fold higher than this end-point IC50 of 0.151 uM, the",
    "time-resolved-versus-end-point difference the paper highlights."
  )
  reference <- paste(
    "Lisowski B, Bernhauerova V, et al. In Vitro Analysis and Dynamic",
    "Modeling of SARS-CoV-2 Infection Inhibition by Sigma-1 Receptor",
    "Antagonist PB28. Bull Math Biol. 2026. doi:10.1007/s11538-026-01642-2;",
    "PMID 42176142; PMCID PMC13198474.",
    "Concentration-response equation is Equation (11); parameter values are",
    "Table 3."
  )
  vignette <- "Lisowski_2026_PB28"
  units <- list(
    time = "h (nominal; the model is static at the 73 h end point)",
    dosing = "(no dosing; CONC_PB28_UM is the applied in-vitro concentration in uM)",
    concentration = "PFUe/mL (viral load)"
  )

  covariateData <- list(
    CONC_PB28_UM = list(
      description = paste(
        "Static (time-invariant) PB28 concentration applied to the",
        "A549-ACE2 culture medium (uM). Drives the sigmoidal",
        "concentration-response of end-point viral load; set to 0 for the",
        "untreated control (predicted viral load = vtop)."
      ),
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "End-point (96-well) infections tested 0, 0.01, 0.1, 0.2, 0.5, 2",
        "and 10 uM PB28 (Figure 1A)."
      ),
      source_name = "C"
    )
  )

  paper_specific_parameters <- c(
    "lviral_load_min",
    "lviral_load_max"
  )

  population <- list(
    species = "in vitro (A549-ACE2 cells)",
    n_subjects = NA_integer_,
    disease_state = "n/a (in-vitro SARS-CoV-2 end-point infection assay)",
    dose_range = "PB28 0-10 uM; MOI 0.1 PFU/cell; viral load read at 73 h",
    notes = paste(
      "A549-ACE2 cells infected with SARS-CoV-2 at MOI 0.1 PFU/cell in",
      "96-well plates; viral load (RT-qPCR, N gene; PFUe/mL) measured at 73",
      "h from triplicate wells. Equation 11 fitted to log10 viral load with",
      "the emcee MCMC sampler; parameters are the maximum-likelihood",
      "estimates of Table 3."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # End-point viral-load Hill concentration-response (Equation 11),
    # Table 3 maximum-likelihood estimates. Deterministic typical-value
    # model (no IIV, no residual error: the authors' sigma is a
    # per-concentration SD of the data, not a tabulated model parameter).
    # vbot/vtop are the lower (high PB28) and upper (untreated) viral-load
    # plateaus Vmin/Vmax.
    # -------------------------------------------------------------------
    lviral_load_min <- log(6.68e3)
    label("Lower viral-load plateau Vmin, at high PB28 (PFUe/mL)") # Table 3 Vmin = 6.68e3; 95% CI [2.13, 11.61]e3
    lviral_load_max <- log(6.61e5)
    label("Upper viral-load plateau Vmax, untreated (PFUe/mL)") # Table 3 Vmax = 6.61e5; 95% CI [4.51, 9.88]e5
    lic50 <- log(0.151)
    label("PB28 half-inhibition concentration IC50 (uM)") # Table 3 IC50 = 0.151; 95% CI [0.073, 0.299]
    hill <- 1.41
    label("Hill coefficient N (unitless)") # Table 3 N = 1.41; 95% CI [1.06, 2.01]
  })

  model({
    viral_load_min <- exp(lviral_load_min)
    viral_load_max <- exp(lviral_load_max)
    ic50 <- exp(lic50)

    # Static applied PB28 concentration (0 for the untreated control).
    pb28 <- CONC_PB28_UM

    # Equation 11, written in the algebraically equivalent ratio form
    #   V = Vmin + (Vmax - Vmin) / (1 + (C/IC50)^N)
    # (= Vmin + (Vmax - Vmin)/(1 + 10^(N*(log10 C - log10 IC50)))) so that
    # the untreated control C = 0 returns the upper plateau Vmax without an
    # undefined log10(0).
    ratio <- (pb28 / ic50)^hill
    viral_load <- viral_load_min + (viral_load_max - viral_load_min) / (1 + ratio)
    log10_viral_load <- log10(viral_load)
  })
}
