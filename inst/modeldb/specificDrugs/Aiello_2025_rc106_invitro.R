Aiello_2025_rc106_invitro <- function() {
  description <- paste(
    "In vitro (U87 human glioblastoma 3D tumor spheroids).",
    "Simeoni-type tumor growth inhibition (TGI) model for the sigma-receptor",
    "modulator RC-106 based on spheroid cell counts over 35 days at constant",
    "well concentrations (0, 10, 13, 17, 20, and 30 uM). Unperturbed spheroid",
    "growth follows a logistic curve with carrying capacity Zmax and intrinsic",
    "growth rate beta; RC-106 moves proliferating cells into a three-compartment",
    "damaged-cell transit chain (rate k1) at a rate proportional to the well",
    "concentration (k2 * CONC_RC106_UM). Naive pooled fit in Monolix (no IIV;",
    "combined residual error parameters not reported in the PAGE 33 conference",
    "abstract and encoded as fixed(0))."
  )
  reference <- paste(
    "Aiello L, Ceccarelli G, Ronchi D, Fantinato A, Fiorentino G, Collina S,",
    "Tosca EM, Magni P. Quantitative evaluation of RC-106 antitumor activity",
    "in GBM spheroids through tumor growth inhibition modeling based on cell",
    "counts data. PAGE 33 (2025) Abstr 11317",
    "[www.page-meeting.org/?abstract=11317]."
  )
  vignette <- "Aiello_2025_rc106"
  dosing <- character(0)
  units <- list(
    time = "day",
    dosing = "none (in vitro PD-only; constant well concentration supplied via CONC_RC106_UM)",
    concentration = "uM (input CONC_RC106_UM); spheroid cell count in cells"
  )

  covariateData <- list(
    CONC_RC106_UM = list(
      description = "Constant RC-106 well concentration in the ULA spheroid culture medium",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Static well concentration driving the linear cell-damage rate k2 * CONC_RC106_UM.",
        "Model development tested 0 (untreated control), 10, 13, 17, 20, and 30 uM over",
        "35 days; external validation tested 10, 20, and 30 uM over 22 days (Methods and Results)."
      ),
      source_name = "well concentration"
    )
  )

  compartmentData <- list(
    cycling_cells = list(
      analyte = "proliferating U87 GBM spheroid cells (x1)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "RC-106-damaged non-proliferating spheroid cells, transit stage 1 (x2)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "RC-106-damaged non-proliferating spheroid cells, transit stage 2 (x3)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "RC-106-damaged non-proliferating spheroid cells, transit stage 3 (x4)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (U87 human glioblastoma cell line 3D spheroids)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "U87 human glioblastoma (GBM) 3D tumor spheroids seeded in ultra-low attachment (ULA) plates",
    dose_range = "RC-106 constant well concentrations of 0 (control), 10, 13, 17, 20, and 30 uM monitored for 35 days; external validation dataset at 10, 20, and 30 uM for 22 days",
    regions = "University of Pavia, Italy (preclinical in vitro study)",
    notes = paste(
      "Source is a PAGE 33 (2025) conference abstract (Abstr 11317). Spheroid volume",
      "was reconstructed from bright-field microscopy images via neural-network",
      "segmentation and 3D rendering, then normalized by histologically derived",
      "spheroid cell density (exponential density-vs-time model as a function of",
      "RC-106 exposure) to obtain temporal cell-count profiles. Naive pooled fit",
      "performed in Monolix (with R and Python preprocessing); number of spheroids",
      "per concentration arm is not reported in the abstract."
    )
  )

  ini({
    # Structural TGI parameters from PAGE 33 (2025) Abstr 11317 Results.
    # Naive pooled fit (no inter-spheroid variability).
    ltsmax <- log(35176.44); label("Logistic carrying capacity of spheroid cell count Zmax (cells)") # PAGE 33 Abstr 11317 Results: Zmax = 35176.44 [N] (RSE 0.998%)
    ltumor_exp_growth <- log(0.31); label("Logistic intrinsic growth rate beta (1/day)") # PAGE 33 Abstr 11317 Results: beta = 0.31 [day^-1] (RSE 2.97%)
    lrbase <- log(4140); label("Initial proliferating spheroid cell count W0 (cells)") # PAGE 33 Abstr 11317 Results: W0 = 4140 [N] (RSE 3.76%)
    ldamage_transit <- log(0.74); label("Damaged-cell transit rate constant k1 (1/day)") # PAGE 33 Abstr 11317 Results: k1 = 0.74 [day^-1] (RSE 7.32%)
    ldrug_slope <- log(0.014); label("Linear RC-106 cell-kill potency k2 (1/(uM*day))") # PAGE 33 Abstr 11317 Results: k2 = 0.014 [(uM*day)^-1] (RSE 1.03%; printed with 'giorni' for days)

    # Combined residual error applied in Monolix (Methods), but parameter
    # estimates are not reported in the abstract; encoded as fixed(0).
    addSd_cells <- fixed(0); label("Additive residual error on spheroid cell count; not reported in abstract (cells)") # PAGE 33 Abstr 11317 Methods: combined residual error model; value not reported
    propSd_cells <- fixed(0); label("Proportional residual error on spheroid cell count; not reported in abstract (fraction)") # PAGE 33 Abstr 11317 Methods: combined residual error model; value not reported
  })

  model({
    # 1. Structural parameters (naive pooled fit; no inter-spheroid variability)
    tsmax <- exp(ltsmax)
    tumorExpGrowth <- exp(ltumor_exp_growth)
    rbase <- exp(lrbase)
    damageTransit <- exp(ldamage_transit)
    drugSlope <- exp(ldrug_slope)

    # 2. Total spheroid cell count w(t) = x1 + x2 + x3 + x4 (Simeoni 2004)
    cells <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3

    # 3. Linear drug-induced cell-damage rate driven by constant well concentration
    killRate <- drugSlope * CONC_RC106_UM

    # 4. ODE system: logistic unperturbed growth coupled to Simeoni 3-stage
    # damaged-cell transit chain (Simeoni et al. 2004, ref [5] of abstract).
    # Per-capita logistic growth rate f(w)/w = beta * (1 - w / Zmax) acts on
    # proliferating cells x1 so total cell count w = x1 + x2 + x3 + x4 drives
    # crowding saturation (see vignette Assumptions and deviations).
    d/dt(cycling_cells) <- tumorExpGrowth * (1 - cells / tsmax) * cycling_cells - killRate * cycling_cells
    d/dt(damaged_cells1) <- killRate * cycling_cells - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- damageTransit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damageTransit * (damaged_cells2 - damaged_cells3)

    # 5. Initial condition: all cells proliferating at t = 0
    cycling_cells(0) <- rbase

    # 6. Observation and residual error (Monolix combined error; parameters unreported -> fixed(0))
    cells ~ add(addSd_cells) + prop(propSd_cells) + combined1()
  })
}
