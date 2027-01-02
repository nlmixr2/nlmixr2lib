Porcari_2026_pyruvate_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Simplified one-compartment kinetic model of hyperpolarized",
    "[1-13C]pyruvate to [1-13C]lactate conversion in the mouse brain, measured by slab-dynamic",
    "13C MR spectroscopy after 15, 60, 90 or 120 s IV infusions of 300 uL hyperpolarized",
    "[1-13C]pyruvate dissolved in D2O. The measured pyruvate signal is an error-free forcing",
    "function (MAGNETIZATION_PYRUVATE) that feeds lactate at rate kPL; lactate magnetization is",
    "lost at the effective rate R1eff (T1 relaxation, RF flip-angle losses and other metabolism",
    "or export). Backward conversion kLP is fixed to zero. Pooled least-squares fit across 12",
    "mice; deterministic typical-value model with no between-subject or residual variability",
    "reported.",
    sep = " "
  )
  reference <- paste(
    "Porcari P, Miloushev V, Patel S, Peyear T, Berishaj M, Keshari KR (2026). Increasing",
    "Infusion Times of Hyperpolarized [1-13C]Pyruvate in a Mouse Brain Maintain Lactate",
    "Generation and Approach Pseudo-Steady State Metabolism. Magn Reson Med 95(4):2254-2265.",
    "doi:10.1002/mrm.70175.",
    sep = " "
  )
  vignette <- "Porcari_2026_pyruvate_mouse"

  units <- list(
    time = "s",
    dosing = "n/a (no dosing event; lactate formation is driven by the MAGNETIZATION_PYRUVATE forcing function)",
    concentration = "unitless (hyperpolarized 13C magnetization normalized to total carbon)"
  )

  compartmentData <- list(
    lactate = list(
      analyte = "[1-13C]lactate (hyperpolarized)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    MAGNETIZATION_PYRUVATE = list(
      description = paste(
        "Time-varying hyperpolarized [1-13C]pyruvate 13C MRS magnetization signal in the mouse",
        "brain slab, normalized to total carbon (forcing function)"
      ),
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Error-free regressor declared as linear(MAGNETIZATION_PYRUVATE) so rxode2 interpolates",
        "linearly between rows, as the authors interpolated the continuous pyruvate signal",
        "(Porcari 2026, Methods 2.4.2). It is a hyperpolarized magnetization (arbitrary units made dimensionless by the normalization),",
        "not a chemical concentration: it decays by T1 relaxation and RF excitation even without",
        "metabolism. The authors normalized pyruvate and lactate signals to total carbon,",
        "M = M / (M_Pyr + M_Lac), before fitting; supply pyruvate and compare lactate on the same",
        "normalization. The per-mouse pyruvate curves (Figure 2, Figure 5A) are not tabulated, so",
        "users supply an observed or assumed pyruvate profile. Single-paper column, defined here",
        "and not registered.",
        sep = " "
      ),
      source_name = "M_Pyr"
    )
  )

  population <- list(
    species = "mouse (BALB/cJ)",
    n_subjects = 12,
    n_studies = 1,
    age_range = "12-16 weeks",
    weight_range = "21.07-26.17 g",
    sex_female_pct = 100,
    disease_state = "healthy",
    dose_range = paste(
      "300 uL hyperpolarized [1-13C]pyruvate (about 95 mM, polarization about 30%) infused IV",
      "over 15, 60, 90 or 120 s by syringe pump (n = 3 per infusion time)"
    ),
    regions = "United States (Memorial Sloan Kettering Cancer Center)",
    notes = paste(
      "Eighteen female BALB/cJ mice were studied: 12 in the slab-dynamic 13C MRS arm that this",
      "model was fitted to, and 6 in a 2D dynamic EPSI arm (15 vs 60 s infusion) whose voxel-wise",
      "kPL maps used R1eff fixed from the acquisition settings and are not packaged. Isoflurane",
      "was switched off shortly before the hyperpolarized scan (awake acquisition). Bruker 3 T",
      "scanner, 10 degree flip angle, TR = 3.072 s.",
      sep = " "
    )
  )

  ini({
    # Porcari 2026 Results 3.3 and Figure 5 caption: pooled least-squares fit of the lactate
    # signal across all 12 slab-dynamic datasets; 95% CIs from bootstrapping. The paper reports
    # natural-scale values; the log form is the canonical primary parameter.
    lkmet_pyruvate_lactate <- log(0.047)
    label("Pyruvate-to-lactate conversion rate constant kPL (1/s)") # Results 3.3 / Fig 5 caption 'kPL = 0.047 s-1 (95% CI = 0.038, 0.078)'
    lkdecay <- log(0.092)
    label("Effective lactate magnetization decay rate R1eff (1/s)") # Results 3.3 / Fig 5 caption 'R1,eff = 0.092 s-1 (95% CI = 0.057, 0.11)'

    # The fit was unweighted least squares (Methods 2.4.2), which corresponds to an additive
    # residual, but no residual SD is reported. Fixed to zero rather than invented.
    addSd <- fixed(0)
    label("Additive residual SD on lactate magnetization (unitless)") # not reported; least-squares fit (Methods 2.4.2)
  })

  model({
    # Hyperpolarized pyruvate magnetization measured in the brain slab, interpolated between
    # rows (Methods 2.4.2: 'The continuous pyruvate signal was interpolated').
    linear(MAGNETIZATION_PYRUVATE)

    kmet_pyruvate_lactate <- exp(lkmet_pyruvate_lactate)
    kdecay <- exp(lkdecay)

    # Methods 2.4.2: dM_Lac(t)/dt = kPL * M_Pyr(t) - R1eff * M_Lac(t), with kLP = 0.
    d/dt(lactate) <- kmet_pyruvate_lactate * MAGNETIZATION_PYRUVATE - kdecay * lactate
    lactate(0) <- 0

    lactate ~ add(addSd)
  })
}
