Voss_2013_thiopental_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, ex vivo neocortical slice). Effect-compartment PK/PD",
    "diffusion model for thiopental (250 uM perfusate) suppressing no-magnesium",
    "seizure-like event (SLE) frequency in 400 um coronal neocortical brain",
    "slices from adult wild-type 129SV mice (n = 14 slices from 4 mice).",
    "First-order diffusion from the artificial cerebrospinal fluid (aCSF)",
    "perfusion bath (time-varying covariate CP_THIOPENTAL_UM, umol/L) to the",
    "mid-slice tissue effect site (~200 um depth; median t1/2Ke0 = 111.8 min)",
    "drives a nonlinear inhibitory sigmoid Emax reduction in SLE frequency",
    "(events/min). Deterministic two-stage median parameter summary (no",
    "population IIV or residual-error model reported; addSd fixed to 0).",
    "Sibling models from the same paper: Voss_2013_etomidate_mouse and",
    "Voss_2013_magnesium_mouse.",
    sep = " "
  )
  reference <- paste(
    "Voss LJ, van Kan C, Sleigh JW.",
    "Quantification of Neocortical Slice Diffusion Characteristics Using",
    "Pharmacokinetic and Pharmacodynamic Modelling.",
    "ISRN Neurosci. 2013;2013:759640.",
    "doi:10.1155/2013/759640. PMID: 24959565. PMCID: PMC4045546.",
    sep = " "
  )
  vignette <- "Voss_2013_neocortical_slice_diffusion"
  units <- list(
    time = "min",
    dosing = "(none; ex-vivo aCSF bath concentration supplied as time-varying covariate CP_THIOPENTAL_UM in umol/L)",
    concentration = "(observation seizure_frequency is SLE frequency in events/min; effect-site state effect and driving covariate CP_THIOPENTAL_UM are in umol/L)"
  )

  compartmentData <- list(
    effect = list(
      analyte = "thiopental",
      units = "umol/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CP_THIOPENTAL_UM = list(
      description = "Instantaneous thiopental concentration in the aCSF recording bath perfusion solution",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying bath concentration Cp (Methods 2.5 and 2.6 Eq. 1).",
        "Set to 0 during drug-free no-magnesium aCSF baseline and washout;",
        "perfusate top concentration 250 umol/L (250 uM) delivered for 15 min",
        "at 6.0 mL/min. Bath concentration was not assayed directly; Voss 2013",
        "estimated the bath concentration-time profile in a preliminary",
        "experiment from real-time conductivity during perfusion of 0.1 mM NaCl.",
        "Table 1 reports EC50 as a proportion of the 250 uM perfusate (0.247);",
        "here EC50 is expressed in physical umol/L units (0.247 * 250 = 61.75 umol/L)."
      ),
      source_name = "Cp"
    )
  )

  population <- list(
    species = "mouse (129SV, ex vivo neocortical brain slice)",
    n_subjects = 14L,
    n_studies = 1L,
    n_animals = 4L,
    sex = "both female and male (counts not reported)",
    slice_thickness = "400 um coronal sections between Bregma -1 mm and -5 mm",
    recording_depth = "approximately 200 um (middle of slice)",
    perfusion_flow_rate = "6.0 mL/min",
    temperature = "room temperature (approximately 28 C)",
    disease_state = "ex vivo no-magnesium seizure-like event (SLE) neocortical slice preparation",
    dose_range = "250 uM thiopental in carbogenated no-magnesium aCSF for 15 min, followed by drug-free no-magnesium aCSF washout",
    notes = paste(
      "Methods 2.3-2.5, Results 3.1, and Table 1 of Voss 2013.",
      "Thiopental cohort: n = 14 slices from 4 adult wild-type 129SV mice",
      "(note: Results 3.1 states 41 slices from 14 mice overall, whereas",
      "Methods 2.5 lists 14 slices from 4 mice for etomidate, 14 from 4 for",
      "thiopental, and 13 from 2 for magnesium = 41 slices from 10 mice).",
      "Parameters were fitted slice-by-slice in MATLAB (R2006b) by stepping",
      "Ke0 to maximize R^2 of the inhibitory sigmoid Emax fit and summarized",
      "as medians (ranges): t1/2Ke0 = 111.8 (27.8-198.0) min, fractional EC50",
      "= 0.247 (0.017-0.442), gamma = 8.912 (0.89-31.57), baseline SLE",
      "frequency Emax = 3.5 (1.1-6.5) events/min, minimum SLE frequency Emin",
      "= 0.9 (0.4-2.6) events/min. No population IIV or residual-error SD was",
      "estimated."
    )
  )

  ini({
    lke0 <- log(log(2) / 111.8)
    label("Effect-site equilibration rate constant, ln(2) / t1/2Ke0 with median t1/2Ke0 = 111.8 min (1/min)") # Table 1 't1/2Ke0' = 111.8 (range 27.8-198.0) min; Eq. 3 t1/2Ke0 = ln(2)/Ke0
    lec50 <- log(0.247 * 250)
    label("Effect-site concentration producing half-maximal SLE frequency reduction, 0.247 of 250 uM perfusate (umol/L)") # Table 1 'EC50' = 0.247 (range 0.017-0.442) proportion of 250 uM perfusate (Methods 2.5) = 61.75 umol/L
    hill <- 8.912
    label("Hill sigmoidicity coefficient of the inhibitory Emax curve (unitless)") # Table 1 'Gamma' = 8.912 (range 0.89-31.57); natural-scale estimate
    lrbase <- fixed(log(3.5))
    label("Median baseline SLE frequency before drug delivery (events/min)") # Results 3.1 baseline SLE frequency Emax = 3.5 (range 1.1-6.5) events/min; per-slice observed maximum in Eq. 2
    lrmin_seizure_frequency <- fixed(log(0.9))
    label("Median minimum SLE frequency at maximal thiopental effect (events/min)") # Results 3.1 minimum SLE frequency Emin = 0.9 (range 0.4-2.6) events/min; per-slice observed minimum in Eq. 2
    addSd <- fixed(0)
    label("Additive residual SD of SLE frequency, zero because source reports no residual-error model (events/min)") # Deterministic two-stage median summary; no residual error reported
  })

  model({
    ke0 <- exp(lke0)
    ec50 <- exp(lec50)
    rbase <- exp(lrbase)
    rmin_seizure_frequency <- exp(lrmin_seizure_frequency)

    # Eq. 1: first-order diffusion equilibration between aCSF bath (Cp) and
    # tissue recording site at ~200 um depth (Ceff = effect).
    effect(0) <- 0
    d/dt(effect) <- ke0 * (CP_THIOPENTAL_UM - effect)

    # Guard against numerical ODE undershoot below zero before non-integer Hill power.
    ceff <- max(effect, 0)

    # Eq. 2: nonlinear inhibitory sigmoid Emax curve for SLE frequency.
    seizure_frequency <- rbase -
      (rbase - rmin_seizure_frequency) * ceff^hill / (ec50^hill + ceff^hill)
    seizure_frequency ~ add(addSd)
  })
}
