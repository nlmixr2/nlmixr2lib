Schmidl_2012_zirconium_icrp <- function() {
  description <- paste(
    "Biokinetic (linear 11-compartment ODE). Human toxicokinetics of ingested",
    "zirconium, International Commission on Radiological Protection (ICRP)",
    "model. Zirconium enters the stomach and distributes through small",
    "intestine, blood plasma (transfer compartment), cortical and trabecular",
    "bone surfaces, other tissue, the upper and lower large intestine and the",
    "urinary bladder, leaving the body in urine or faeces. The transfer rates",
    "are the ICRP-recommended values (ICRP 1989/1993) as tabulated in Schmidl",
    "2012 Additional file 1 Table 1; Schmidl 2012 used them as the prior for a",
    "Bayesian comparison and found this model inferior to the HMGU model",
    "(Schmidl_2012_zirconium_hmgu), but did not publish a separate posterior",
    "average-subject fit for the ICRP model. Deterministic typical-value model;",
    "all states are percent of the ingested dose; dose 100 into the stomach.",
    sep = " "
  )
  reference <- paste(
    "Schmidl D, Hug S, Li WB, Greiter MB, Theis FJ. Bayesian model selection",
    "validates a biokinetic model for zirconium processing in humans. BMC Syst",
    "Biol. 2012;6:95. doi:10.1186/1752-0509-6-95. PMID: 22863152; PMCID:",
    "PMC3529705. ODE system in Additional file 1 section 1.1; transfer rates in",
    "Additional file 1 Table 1 (ICRP model), from ICRP Publication 56 (1989)",
    "and ICRP Publication 67 (1993).",
    sep = " "
  )
  vignette <- "Schmidl_2012_zirconium"
  units <- list(time = "day", dosing = "%", concentration = "%")

  # Zirconium is ingested into the stomach; the whole dose (100%) starts there.
  dosing <- "stomach"

  covariateData <- list()

  # Paper-mechanistic biokinetic compartments (ICRP radionuclide model).
  # `central` (transfer compartment = blood plasma) and `urine` are canonical.
  paper_specific_compartments <- c(
    "stomach",
    "small_intestine",
    "cortical_bone",
    "trabecular_bone",
    "other",
    "bladder",
    "upper_large_intestine",
    "lower_large_intestine",
    "feces"
  )

  # First-order transfer rate constants between physiological pools, specific to
  # this zirconium biokinetic model.
  paper_specific_parameters <- c(
    "lk_central_cortical_bone",
    "lk_central_other",
    "lk_bladder_urine",
    "lk_upper_large_intestine_lower_large_intestine",
    "lk_lower_large_intestine_feces",
    "lk_stomach_small_intestine",
    "lk_small_intestine_central",
    "lk_small_intestine_upper_large_intestine",
    "lk_central_trabecular_bone",
    "lk_cortical_bone_bladder",
    "lk_cortical_bone_upper_large_intestine",
    "lk_other_bladder",
    "lk_other_upper_large_intestine",
    "lk_trabecular_bone_bladder",
    "lk_trabecular_bone_upper_large_intestine"
  )

  compartmentData <- list(
    stomach = list(analyte = "zirconium", units = "%", specimen = "administration site", verified = TRUE),
    small_intestine = list(analyte = "zirconium", units = "%", specimen = "tissue", verified = TRUE),
    central = list(
      analyte = "zirconium (transfer compartment, blood plasma)",
      units = "%",
      specimen = "plasma",
      verified = TRUE
    ),
    cortical_bone = list(
      analyte = "zirconium (cortical bone surface)",
      units = "%",
      specimen = "tissue",
      verified = TRUE
    ),
    trabecular_bone = list(
      analyte = "zirconium (trabecular bone surface)",
      units = "%",
      specimen = "tissue",
      verified = TRUE
    ),
    other = list(analyte = "zirconium", units = "%", specimen = "tissue", verified = TRUE),
    bladder = list(analyte = "zirconium (urinary bladder contents)", units = "%", specimen = "urine", verified = TRUE),
    upper_large_intestine = list(analyte = "zirconium", units = "%", specimen = "tissue", verified = TRUE),
    lower_large_intestine = list(analyte = "zirconium", units = "%", specimen = "tissue", verified = TRUE),
    urine = list(
      analyte = "zirconium (cumulative urinary excretion)",
      units = "%",
      specimen = "urine",
      verified = TRUE
    ),
    feces = list(analyte = "zirconium (cumulative faecal excretion)", units = "%", specimen = "faeces", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "reference adult (ICRP recommendation)",
    disease_state = "ICRP reference adult",
    dose_range = "Normalised to the ingested amount (100% in the stomach at t = 0).",
    regions = "not applicable (ICRP standard model)",
    notes = paste(
      "The ICRP model structure and its recommended transfer rates are standard",
      "radiation-protection values (ICRP 1989/1993) reproduced in Schmidl 2012",
      "Additional file 1 Table 1. Schmidl 2012 fitted this model to 16",
      "stable-tracer investigations in 12 healthy adults but published a",
      "posterior average-subject estimate only for the HMGU model (Table 6); the",
      "values encoded here are therefore the ICRP-recommended (prior-median)",
      "transfer rates, not a Schmidl 2012 posterior fit. The direct mass",
      "transport from the two bone surfaces to the urinary bladder and the upper",
      "large intestine is the physiologically questionable feature the HMGU",
      "model was designed to replace."
    )
  )

  ini({
    # ICRP-recommended transfer rates, from Schmidl 2012 Additional file 1
    # Table 1 (ICRP model), derived from ICRP 1989/1993. All rates are 1/day and
    # are held fixed (literature recommendation, not fitted here).
    lk_central_cortical_bone <- fixed(log(0.69))
    label("Transfer rate, plasma (transfer compartment) to cortical bone surface (1/day)") # Table 1 ICRP x1 = 0.69
    lk_central_other <- fixed(log(1.39))
    label("Transfer rate, plasma to other tissue (1/day)") # Table 1 ICRP x2 = 1.39
    lk_bladder_urine <- fixed(log(12))
    label("Transfer rate, urinary bladder contents to urine (1/day)") # Table 1 ICRP x3 = 12
    lk_upper_large_intestine_lower_large_intestine <- fixed(log(1.8))
    label("Transfer rate, upper to lower large intestine (1/day)") # Table 1 ICRP x4 = 1.8
    lk_lower_large_intestine_feces <- fixed(log(1))
    label("Transfer rate, lower large intestine to faeces (1/day)") # Table 1 ICRP x5 = 1
    lk_stomach_small_intestine <- fixed(log(24))
    label("Transfer rate, stomach to small intestine (1/day)") # Table 1 ICRP x6 = 24
    lk_small_intestine_central <- fixed(log(0.06))
    label("Transfer rate, small intestine to plasma (1/day)") # Table 1 ICRP x7 = 0.06
    lk_small_intestine_upper_large_intestine <- fixed(log(6))
    label("Transfer rate, small intestine to upper large intestine (1/day)") # Table 1 ICRP x8 = 6
    lk_central_trabecular_bone <- fixed(log(0.69))
    label("Transfer rate, plasma to trabecular bone surface (1/day)") # Table 1 ICRP x13 = 0.69
    lk_cortical_bone_bladder <- fixed(log(5.78e-5))
    label("Transfer rate, cortical bone surface to urinary bladder contents (1/day)") # Table 1 ICRP x14 = 5.78e-5
    lk_cortical_bone_upper_large_intestine <- fixed(log(1.16e-5))
    label("Transfer rate, cortical bone surface to upper large intestine (1/day)") # Table 1 ICRP x15 = 1.16e-5
    lk_other_bladder <- fixed(log(0.083))
    label("Transfer rate, other tissue to urinary bladder contents (1/day)") # Table 1 ICRP x16 = 0.083
    lk_other_upper_large_intestine <- fixed(log(0.0165))
    label("Transfer rate, other tissue to upper large intestine (1/day)") # Table 1 ICRP x17 = 0.0165
    lk_trabecular_bone_bladder <- fixed(log(5.78e-5))
    label("Transfer rate, trabecular bone surface to urinary bladder contents (1/day)") # Table 1 ICRP x18 = 5.78e-5
    lk_trabecular_bone_upper_large_intestine <- fixed(log(1.16e-5))
    label("Transfer rate, trabecular bone surface to upper large intestine (1/day)") # Table 1 ICRP x19 = 1.16e-5
  })
  model({
    k_central_cortical_bone <- exp(lk_central_cortical_bone)
    k_central_other <- exp(lk_central_other)
    k_bladder_urine <- exp(lk_bladder_urine)
    k_upper_large_intestine_lower_large_intestine <- exp(lk_upper_large_intestine_lower_large_intestine)
    k_lower_large_intestine_feces <- exp(lk_lower_large_intestine_feces)
    k_stomach_small_intestine <- exp(lk_stomach_small_intestine)
    k_small_intestine_central <- exp(lk_small_intestine_central)
    k_small_intestine_upper_large_intestine <- exp(lk_small_intestine_upper_large_intestine)
    k_central_trabecular_bone <- exp(lk_central_trabecular_bone)
    k_cortical_bone_bladder <- exp(lk_cortical_bone_bladder)
    k_cortical_bone_upper_large_intestine <- exp(lk_cortical_bone_upper_large_intestine)
    k_other_bladder <- exp(lk_other_bladder)
    k_other_upper_large_intestine <- exp(lk_other_upper_large_intestine)
    k_trabecular_bone_bladder <- exp(lk_trabecular_bone_bladder)
    k_trabecular_bone_upper_large_intestine <- exp(lk_trabecular_bone_upper_large_intestine)

    # ICRP ODE system (Additional file 1 section 1.1). y9 = stomach,
    # y10 = small intestine, y1 = transfer compartment (plasma),
    # y2 = cortical bone surface, y11 = trabecular bone surface, y3 = other,
    # y4 = bladder, y5 = upper large intestine, y6 = lower large intestine,
    # y7 = urine, y8 = feces. Unlike the HMGU model, nothing returns to plasma
    # from bone or other tissue; the bone surfaces drain directly to bladder and
    # upper large intestine.
    d/dt(stomach) <- -k_stomach_small_intestine * stomach
    d/dt(small_intestine) <- k_stomach_small_intestine * stomach -
      (k_small_intestine_central + k_small_intestine_upper_large_intestine) * small_intestine
    d/dt(central) <- k_small_intestine_central * small_intestine -
      (k_central_cortical_bone + k_central_other + k_central_trabecular_bone) * central
    d/dt(cortical_bone) <- k_central_cortical_bone * central -
      (k_cortical_bone_bladder + k_cortical_bone_upper_large_intestine) * cortical_bone
    d/dt(trabecular_bone) <- k_central_trabecular_bone * central -
      (k_trabecular_bone_bladder + k_trabecular_bone_upper_large_intestine) * trabecular_bone
    d/dt(other) <- k_central_other * central -
      (k_other_bladder + k_other_upper_large_intestine) * other
    d/dt(bladder) <- k_cortical_bone_bladder * cortical_bone + k_other_bladder * other +
      k_trabecular_bone_bladder * trabecular_bone - k_bladder_urine * bladder
    d/dt(upper_large_intestine) <- k_cortical_bone_upper_large_intestine * cortical_bone +
      k_other_upper_large_intestine * other + k_small_intestine_upper_large_intestine * small_intestine +
      k_trabecular_bone_upper_large_intestine * trabecular_bone -
      k_upper_large_intestine_lower_large_intestine * upper_large_intestine
    d/dt(lower_large_intestine) <- k_upper_large_intestine_lower_large_intestine * upper_large_intestine -
      k_lower_large_intestine_feces * lower_large_intestine
    d/dt(urine) <- k_bladder_urine * bladder
    d/dt(feces) <- k_lower_large_intestine_feces * lower_large_intestine

    # Observables: plasma content (percent of dose) and urinary excretion rate
    # (percent of dose per day).
    Cc <- central
    urine_rate <- k_bladder_urine * bladder
  })
}
