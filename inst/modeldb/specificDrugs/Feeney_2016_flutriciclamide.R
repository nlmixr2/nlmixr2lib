Feeney_2016_flutriciclamide <- function() {
  description <- paste(
    "Brain PET tracer-kinetic model of the translocator protein (TSPO) radioligand",
    "[18F]flutriciclamide ([18F]GE-180) in healthy adults (high- and",
    "mixed-affinity TSPO binders). Reversible two-tissue compartment model with a",
    "fixed 5% blood volume (2TC-fix), applied in parallel to seven brain regions",
    "(frontal, parietal, temporal and occipital lobes, thalamus, striatum,",
    "cerebellum), all driven by one measured metabolite-corrected arterial parent",
    "plasma input function and one arterial whole-blood activity curve supplied as",
    "time-varying covariates. In each region a nondisplaceable tissue state",
    "exchanges with plasma (K1, k2) and with a specifically bound state (k3, k4);",
    "the regional PET signal is the tissue activity weighted by (1 - vB) plus the",
    "whole-blood activity weighted by vB. Deterministic typical-value model: rate",
    "constants are the regional medians of per-subject fits; no between-subject",
    "variability or residual-error model was reported.",
    sep = " "
  )
  reference <- paste(
    "Feeney C, Scott G, Raffel J, Roberts S, Coello C, Jolly A, Searle G,",
    "Goldstone AP, Brooks DJ, Nicholas RS, Trigg W, Gunn RN, Sharp DJ. Kinetic",
    "analysis of the translocator protein positron emission tomography ligand",
    "[18F]GE-180 in the human brain. Eur J Nucl Med Mol Imaging.",
    "2016;43(12):2201-2210. doi:10.1007/s00259-016-3444-z.",
    sep = " "
  )
  vignette <- "Feeney_2016_flutriciclamide"

  # In every region `brain_<region>` is the nondisplaceable (free plus
  # nonspecifically bound) tissue state C_ND and `brain_<region>_bound` the
  # specifically TSPO-bound state C_S of the standard PET two-tissue model. They
  # are tissue radioactivity concentrations (kBq/mL), not extracellular fluid.
  paper_specific_compartments <- c(
    "brain_frontal",
    "brain_frontal_bound",
    "brain_parietal",
    "brain_parietal_bound",
    "brain_temporal",
    "brain_temporal_bound",
    "brain_occipital",
    "brain_occipital_bound",
    "brain_thalamus",
    "brain_thalamus_bound",
    "brain_striatum_nd",
    "brain_striatum_bound",
    "brain_cerebellum_nd",
    "brain_cerebellum_bound"
  )
  paper_specific_parameter_pattern <- paste0(
    "^(kinflux|kefflux|kbind|kunbind|vt)_",
    "(frontal|parietal|temporal|occipital|thalamus|striatum|cerebellum)$"
  )

  units <- list(
    time = "min",
    dosing = paste(
      "n/a (no dosing event; brain uptake is driven by the measured arterial",
      "CP_FLUTRICICLAMIDE_KBQML parent plasma input and the",
      "CWHOLEBLOOD_FLUTRICICLAMIDE_KBQML whole-blood curve)",
      sep = " "
    ),
    concentration = "kBq/mL"
  )

  covariateData <- list(
    CP_FLUTRICICLAMIDE_KBQML = list(
      description = paste(
        "Metabolite-corrected arterial plasma [18F]flutriciclamide (parent)",
        "radioactivity concentration (plasma input forcing function)",
        sep = " "
      ),
      units = "kBq/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor declared linear() so rxode2",
        "interpolates linearly between samples; 0 at tracer injection. Feeney",
        "2016 Methods: total plasma activity (whole blood times a constant",
        "plasma-to-blood ratio) multiplied by a fitted 'single exponential plus a",
        "constant' parent fraction, then triexponential-smoothed post peak, with a",
        "delay correction of up to +30 s. The per-subject coefficients are not",
        "printed; supply an observed or assumed curve.",
        sep = " "
      ),
      source_name = "arterial parent plasma input function"
    ),
    CWHOLEBLOOD_FLUTRICICLAMIDE_KBQML = list(
      description = paste(
        "Arterial whole-blood total [18F]flutriciclamide radioactivity",
        "concentration (vascular contribution to the PET signal)",
        sep = " "
      ),
      units = "kBq/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor declared linear(); 0 at tracer",
        "injection. Feeney 2016 Methods: 1-s automated sampling for the first",
        "15 min combined with manual samples at 0, 5, 10, 15, 30, 50, 70 and",
        "90 min. Not metabolite-corrected. Supply in the same unit as",
        "CP_FLUTRICICLAMIDE_KBQML.",
        sep = " "
      ),
      source_name = "whole-blood activity curve"
    )
  )

  compartmentData <- list(
    brain_frontal = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_frontal_bound = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_parietal = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_parietal_bound = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_temporal = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_temporal_bound = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_occipital = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_occipital_bound = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_thalamus = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_thalamus_bound = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_striatum_nd = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_striatum_bound = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_cerebellum_nd = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_cerebellum_bound = list(
      analyte = "flutriciclamide",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariatesDataExcluded <- list(
    SNP_TSPO_RS6971 = list(
      description = paste(
        "TSPO rs6971 (Ala147Thr) binder class: high-affinity (HAB) versus",
        "mixed-affinity (MAB) binders",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Tested but not retained: Feeney 2016 Results report no significant",
        "effect of genetic group on any of K1, k2, k3, k4 or VT, so Table 1 pools",
        "the five HABs and five MABs. Low-affinity binders were not scanned.",
        sep = " "
      ),
      source_name = "Genotype (HAB / MAB)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "28.4-56.2 years",
    weight_range = "65.4-97.9 kg",
    sex_female_pct = 30,
    disease_state = paste(
      "Healthy volunteers; five high-affinity (HAB) and five mixed-affinity (MAB)",
      "TSPO binders by rs6971 genotype",
      sep = " "
    ),
    dose_range = paste(
      "Single intravenous bolus of [18F]GE-180, 182 +/- 3.1 MBq over 10 s, with",
      "a 90-min dynamic PET scan and arterial blood sampling",
      sep = " "
    ),
    regions = "United Kingdom (Hammersmith Hospital, London)",
    notes = paste(
      "Supplementary Table 1 lists the ten subjects (7 male, 3 female). Each",
      "subject and region of interest was fitted individually in MIAKAT; the",
      "packaged rate constants are the Table 1 regional medians across the ten",
      "subjects.",
      sep = " "
    )
  )

  paper_specific_parameters <- c(
    "kinflux_frontal",
    "kefflux_frontal",
    "kbind_frontal",
    "kunbind_frontal",
    "kinflux_parietal",
    "kefflux_parietal",
    "kbind_parietal",
    "kunbind_parietal",
    "kinflux_temporal",
    "kefflux_temporal",
    "kbind_temporal",
    "kunbind_temporal",
    "kinflux_occipital",
    "kefflux_occipital",
    "kbind_occipital",
    "kunbind_occipital",
    "kinflux_thalamus",
    "kefflux_thalamus",
    "kbind_thalamus",
    "kunbind_thalamus",
    "kinflux_striatum",
    "kefflux_striatum",
    "kbind_striatum",
    "kunbind_striatum",
    "kinflux_cerebellum",
    "kefflux_cerebellum",
    "kbind_cerebellum",
    "kunbind_cerebellum"
  )

  ini({
    # Feeney 2016 Table 1, '2TC' rows: medians (interquartile range) across the ten
    # subjects of individual 2TC-fix fits. K1 is in mL cm-3 min-1 (Table 1 header
    # prints 'mL/min'; Methods and Abstract give mL cm-3 min-1), k2-k4 in 1/min.
    kinflux_frontal <- fixed(0.0102)
    label("Plasma-to-tissue delivery K1, frontal lobe (mL/min/mL)") # Table 1 2TC Frontal lobe K1 = 0.0102 (0.0089-0.013)
    kefflux_frontal <- fixed(0.195)
    label("Tissue-to-plasma efflux k2, frontal lobe (1/min)") # Table 1 2TC Frontal lobe k2 = 0.195 (0.15-1.6)
    kbind_frontal <- fixed(0.0301)
    label("Specific-binding association k3, frontal lobe (1/min)") # Table 1 2TC Frontal lobe k3 = 0.0301 (0.024-0.15)
    kunbind_frontal <- fixed(0.00653)
    label("Specific-binding dissociation k4, frontal lobe (1/min)") # Table 1 2TC Frontal lobe k4 = 0.00653 (0.004-0.017)

    kinflux_parietal <- fixed(0.0116)
    label("Plasma-to-tissue delivery K1, parietal lobe (mL/min/mL)") # Table 1 2TC Parietal lobe K1 = 0.0116 (0.011-0.014)
    kefflux_parietal <- fixed(0.192)
    label("Tissue-to-plasma efflux k2, parietal lobe (1/min)") # Table 1 2TC Parietal lobe k2 = 0.192 (0.15-0.25)
    kbind_parietal <- fixed(0.0334)
    label("Specific-binding association k3, parietal lobe (1/min)") # Table 1 2TC Parietal lobe k3 = 0.0334 (0.025-0.039)
    kunbind_parietal <- fixed(0.00873)
    label("Specific-binding dissociation k4, parietal lobe (1/min)") # Table 1 2TC Parietal lobe k4 = 0.00873 (0.0045-0.014)

    kinflux_temporal <- fixed(0.0143)
    label("Plasma-to-tissue delivery K1, temporal lobe (mL/min/mL)") # Table 1 2TC Temporal lobe K1 = 0.0143 (0.012-0.032)
    kefflux_temporal <- fixed(0.217)
    label("Tissue-to-plasma efflux k2, temporal lobe (1/min)") # Table 1 2TC Temporal lobe k2 = 0.217 (0.16-1.3)
    kbind_temporal <- fixed(0.0348)
    label("Specific-binding association k3, temporal lobe (1/min)") # Table 1 2TC Temporal lobe k3 = 0.0348 (0.03-0.15)
    kunbind_temporal <- fixed(0.00927)
    label("Specific-binding dissociation k4, temporal lobe (1/min)") # Table 1 2TC Temporal lobe k4 = 0.00927 (0.0063-0.016)

    kinflux_occipital <- fixed(0.0238)
    label("Plasma-to-tissue delivery K1, occipital lobe (mL/min/mL)") # Table 1 2TC Occipital lobe K1 = 0.0238 (0.019-0.031)
    kefflux_occipital <- fixed(0.385)
    label("Tissue-to-plasma efflux k2, occipital lobe (1/min)") # Table 1 2TC Occipital lobe k2 = 0.385 (0.2-0.62)
    kbind_occipital <- fixed(0.0395)
    label("Specific-binding association k3, occipital lobe (1/min)") # Table 1 2TC Occipital lobe k3 = 0.0395 (0.036-0.054)
    kunbind_occipital <- fixed(0.0101)
    label("Specific-binding dissociation k4, occipital lobe (1/min)") # Table 1 2TC Occipital lobe k4 = 0.0101 (0.0062-0.014)

    kinflux_thalamus <- fixed(0.0118)
    label("Plasma-to-tissue delivery K1, thalamus (mL/min/mL)") # Table 1 2TC Thalamus K1 = 0.0118 (0.011-0.014)
    kefflux_thalamus <- fixed(0.16)
    label("Tissue-to-plasma efflux k2, thalamus (1/min)") # Table 1 2TC Thalamus k2 = 0.16 (0.14-0.2)
    kbind_thalamus <- fixed(0.0315)
    label("Specific-binding association k3, thalamus (1/min)") # Table 1 2TC Thalamus k3 = 0.0315 (0.026-0.042)
    kunbind_thalamus <- fixed(0.00881)
    label("Specific-binding dissociation k4, thalamus (1/min)") # Table 1 2TC Thalamus k4 = 0.00881 (0.0062-0.012)

    kinflux_striatum <- fixed(0.00413)
    label("Plasma-to-tissue delivery K1, striatum (mL/min/mL)") # Table 1 2TC Striatum K1 = 0.00413 (0.0033-0.0088)
    kefflux_striatum <- fixed(1.14)
    label("Tissue-to-plasma efflux k2, striatum (1/min)") # Table 1 2TC Striatum k2 = 1.14 (0.66-1.7)
    kbind_striatum <- fixed(4.89)
    label("Specific-binding association k3, striatum (1/min)") # Table 1 2TC Striatum k3 = 4.89 (0.62-9.1)
    kunbind_striatum <- fixed(0.14)
    label("Specific-binding dissociation k4, striatum (1/min)") # Table 1 2TC Striatum k4 = 0.14 (0.027-0.21)

    kinflux_cerebellum <- fixed(0.0224)
    label("Plasma-to-tissue delivery K1, cerebellum (mL/min/mL)") # Table 1 2TC Cerebellum K1 = 0.0224 (0.016-1.3)
    kefflux_cerebellum <- fixed(0.319)
    label("Tissue-to-plasma efflux k2, cerebellum (1/min)") # Table 1 2TC Cerebellum k2 = 0.319 (0.23-78)
    kbind_cerebellum <- fixed(0.0331)
    label("Specific-binding association k3, cerebellum (1/min)") # Table 1 2TC Cerebellum k3 = 0.0331 (0.029-0.091)
    kunbind_cerebellum <- fixed(0.0113)
    label("Specific-binding dissociation k4, cerebellum (1/min)") # Table 1 2TC Cerebellum k4 = 0.0113 (0.0084-0.018)

    fvasc_brain <- fixed(0.05)
    label("Fractional blood volume vB of every brain region (fraction)") # Methods 'fixed 5 % blood volume correction'; Results '2TC-fix was selected'

    # No statistical residual-error model was reported (MIAKAT weighted
    # least-squares fits). Zero additive SDs keep every regional output a
    # typical-value prediction.
    addSd_Cbrain_frontal <- fixed(0)
    label("Additive residual SD, frontal lobe PET signal; not reported (kBq/mL)") # not reported
    addSd_Cbrain_parietal <- fixed(0)
    label("Additive residual SD, parietal lobe PET signal; not reported (kBq/mL)") # not reported
    addSd_Cbrain_temporal <- fixed(0)
    label("Additive residual SD, temporal lobe PET signal; not reported (kBq/mL)") # not reported
    addSd_Cbrain_occipital <- fixed(0)
    label("Additive residual SD, occipital lobe PET signal; not reported (kBq/mL)") # not reported
    addSd_Cbrain_thalamus <- fixed(0)
    label("Additive residual SD, thalamus PET signal; not reported (kBq/mL)") # not reported
    addSd_Cbrain_striatum <- fixed(0)
    label("Additive residual SD, striatum PET signal; not reported (kBq/mL)") # not reported
    addSd_Cbrain_cerebellum <- fixed(0)
    label("Additive residual SD, cerebellum PET signal; not reported (kBq/mL)") # not reported
  })

  model({
    # Measured arterial curves, linearly interpolated between samples.
    linear(CP_FLUTRICICLAMIDE_KBQML)
    linear(CWHOLEBLOOD_FLUTRICICLAMIDE_KBQML)
    cp_parent <- CP_FLUTRICICLAMIDE_KBQML
    c_wholeblood <- CWHOLEBLOOD_FLUTRICICLAMIDE_KBQML

    # Reversible two-tissue compartment model (2TC, Methods ref 19), one pair of
    # states per region:
    #   dC_ND/dt = K1 * Cp - (k2 + k3) * C_ND + k4 * C_S
    #   dC_S/dt  = k3 * C_ND - k4 * C_S
    d/dt(brain_frontal) <- kinflux_frontal * cp_parent -
      (kefflux_frontal + kbind_frontal) * brain_frontal +
      kunbind_frontal * brain_frontal_bound
    d/dt(brain_frontal_bound) <- kbind_frontal * brain_frontal -
      kunbind_frontal * brain_frontal_bound

    d/dt(brain_parietal) <- kinflux_parietal * cp_parent -
      (kefflux_parietal + kbind_parietal) * brain_parietal +
      kunbind_parietal * brain_parietal_bound
    d/dt(brain_parietal_bound) <- kbind_parietal * brain_parietal -
      kunbind_parietal * brain_parietal_bound

    d/dt(brain_temporal) <- kinflux_temporal * cp_parent -
      (kefflux_temporal + kbind_temporal) * brain_temporal +
      kunbind_temporal * brain_temporal_bound
    d/dt(brain_temporal_bound) <- kbind_temporal * brain_temporal -
      kunbind_temporal * brain_temporal_bound

    d/dt(brain_occipital) <- kinflux_occipital * cp_parent -
      (kefflux_occipital + kbind_occipital) * brain_occipital +
      kunbind_occipital * brain_occipital_bound
    d/dt(brain_occipital_bound) <- kbind_occipital * brain_occipital -
      kunbind_occipital * brain_occipital_bound

    d/dt(brain_thalamus) <- kinflux_thalamus * cp_parent -
      (kefflux_thalamus + kbind_thalamus) * brain_thalamus +
      kunbind_thalamus * brain_thalamus_bound
    d/dt(brain_thalamus_bound) <- kbind_thalamus * brain_thalamus -
      kunbind_thalamus * brain_thalamus_bound

    d/dt(brain_striatum_nd) <- kinflux_striatum * cp_parent -
      (kefflux_striatum + kbind_striatum) * brain_striatum_nd +
      kunbind_striatum * brain_striatum_bound
    d/dt(brain_striatum_bound) <- kbind_striatum * brain_striatum_nd -
      kunbind_striatum * brain_striatum_bound

    d/dt(brain_cerebellum_nd) <- kinflux_cerebellum * cp_parent -
      (kefflux_cerebellum + kbind_cerebellum) * brain_cerebellum_nd +
      kunbind_cerebellum * brain_cerebellum_bound
    d/dt(brain_cerebellum_bound) <- kbind_cerebellum * brain_cerebellum_nd -
      kunbind_cerebellum * brain_cerebellum_bound

    # Total distribution volume VT = K1 / k2 * (1 + k3 / k4) (mL/cm3), the
    # tissue-to-plasma ratio the model reaches at equilibrium.
    vt_frontal <- kinflux_frontal / kefflux_frontal * (1 + kbind_frontal / kunbind_frontal)
    vt_parietal <- kinflux_parietal / kefflux_parietal * (1 + kbind_parietal / kunbind_parietal)
    vt_temporal <- kinflux_temporal / kefflux_temporal * (1 + kbind_temporal / kunbind_temporal)
    vt_occipital <- kinflux_occipital / kefflux_occipital * (1 + kbind_occipital / kunbind_occipital)
    vt_thalamus <- kinflux_thalamus / kefflux_thalamus * (1 + kbind_thalamus / kunbind_thalamus)
    vt_striatum <- kinflux_striatum / kefflux_striatum * (1 + kbind_striatum / kunbind_striatum)
    vt_cerebellum <- kinflux_cerebellum / kefflux_cerebellum * (1 + kbind_cerebellum / kunbind_cerebellum)

    # Regional PET signal: C_PET = (1 - vB) * (C_ND + C_S) + vB * C_wholeblood.
    Cbrain_frontal <- (1 - fvasc_brain) * (brain_frontal + brain_frontal_bound) +
      fvasc_brain * c_wholeblood
    Cbrain_parietal <- (1 - fvasc_brain) * (brain_parietal + brain_parietal_bound) +
      fvasc_brain * c_wholeblood
    Cbrain_temporal <- (1 - fvasc_brain) * (brain_temporal + brain_temporal_bound) +
      fvasc_brain * c_wholeblood
    Cbrain_occipital <- (1 - fvasc_brain) * (brain_occipital + brain_occipital_bound) +
      fvasc_brain * c_wholeblood
    Cbrain_thalamus <- (1 - fvasc_brain) * (brain_thalamus + brain_thalamus_bound) +
      fvasc_brain * c_wholeblood
    Cbrain_striatum <- (1 - fvasc_brain) * (brain_striatum_nd + brain_striatum_bound) +
      fvasc_brain * c_wholeblood
    Cbrain_cerebellum <- (1 - fvasc_brain) * (brain_cerebellum_nd + brain_cerebellum_bound) +
      fvasc_brain * c_wholeblood

    Cbrain_frontal ~ add(addSd_Cbrain_frontal)
    Cbrain_parietal ~ add(addSd_Cbrain_parietal)
    Cbrain_temporal ~ add(addSd_Cbrain_temporal)
    Cbrain_occipital ~ add(addSd_Cbrain_occipital)
    Cbrain_thalamus ~ add(addSd_Cbrain_thalamus)
    Cbrain_striatum ~ add(addSd_Cbrain_striatum)
    Cbrain_cerebellum ~ add(addSd_Cbrain_cerebellum)
  })
}
