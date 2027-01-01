Schmidl_2012_zirconium_hmgu <- function() {
  description <- paste(
    "Biokinetic (linear 10-compartment ODE). Human toxicokinetics of ingested",
    "zirconium, Helmholtz Zentrum Muenchen (HMGU) model. Zirconium enters the",
    "stomach and distributes through small intestine, blood plasma (transfer",
    "compartment), a single bone pool, other tissue, the upper and lower large",
    "intestine and the urinary bladder, leaving the body in urine or faeces.",
    "Parameters are the maximum-a-posteriori transfer rates for an average",
    "subject from a Bayesian (MCMC) fit to plasma and urinary-excretion-rate",
    "data from 16 stable-tracer investigations in 12 healthy adults. The fitted",
    "model has no between-subject random effects and no residual-error magnitude",
    "was reported, so it is encoded as a deterministic typical-value model. All",
    "states are percent of the ingested dose; dose 100 into the stomach.",
    sep = " "
  )
  reference <- paste(
    "Schmidl D, Hug S, Li WB, Greiter MB, Theis FJ. Bayesian model selection",
    "validates a biokinetic model for zirconium processing in humans. BMC Syst",
    "Biol. 2012;6:95. doi:10.1186/1752-0509-6-95. PMID: 22863152; PMCID:",
    "PMC3529705. ODE system and MAP estimates in Additional file 1 sections 1.2",
    "and 4.1 (Table 6). HMGU model originally from Greiter et al. 2011.",
    sep = " "
  )
  vignette <- "Schmidl_2012_zirconium"
  units <- list(time = "day", dosing = "%", concentration = "%")

  # Zirconium is ingested into the stomach; the whole dose (100%) starts there.
  dosing <- "stomach"

  covariateData <- list()

  # Paper-mechanistic biokinetic compartments (ICRP-style radionuclide model).
  # `central` (the transfer compartment = blood plasma) and `urine` are
  # canonical and are therefore NOT declared here.
  paper_specific_compartments <- c(
    "stomach",
    "small_intestine",
    "bone",
    "other",
    "bladder",
    "upper_large_intestine",
    "lower_large_intestine",
    "feces"
  )

  # First-order transfer rate constants between physiological pools, specific to
  # this zirconium biokinetic model. Named k_<from>_<to>; declared paper-specific
  # because no other model reuses these routes.
  paper_specific_parameters <- c(
    "lk_central_bone",
    "lk_central_other",
    "lk_bladder_urine",
    "lk_upper_large_intestine_lower_large_intestine",
    "lk_lower_large_intestine_feces",
    "lk_stomach_small_intestine",
    "lk_small_intestine_central",
    "lk_small_intestine_upper_large_intestine",
    "lk_central_bladder",
    "lk_central_upper_large_intestine",
    "lk_bone_central",
    "lk_other_central"
  )

  # What each ODE state holds. Every state is percent of the ingested dose; the
  # transfer compartment (central) is the measured plasma pool and bladder -> urine
  # is the measured urinary-excretion route.
  compartmentData <- list(
    stomach = list(analyte = "zirconium", units = "%", specimen = "administration site", verified = TRUE),
    small_intestine = list(analyte = "zirconium", units = "%", specimen = "tissue", verified = TRUE),
    central = list(
      analyte = "zirconium (transfer compartment, blood plasma)",
      units = "%",
      specimen = "plasma",
      verified = TRUE
    ),
    bone = list(analyte = "zirconium", units = "%", specimen = "tissue", verified = TRUE),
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
    n_subjects = 12L,
    n_studies = 16L,
    age_range = "healthy adults (not further specified)",
    disease_state = "Healthy volunteers",
    dose_range = paste(
      "Single oral stable-tracer dose of isotopically enriched zirconium,",
      "targeting 0.09 mg stable tracer per kg body weight; concentrations",
      "normalised to the ingested amount (100% in the stomach at t = 0)."
    ),
    regions = "Germany (Helmholtz Zentrum Muenchen stable-tracer study)",
    notes = paste(
      "16 investigations of 12 healthy humans. Plasma tracer concentrations",
      "(expressed as percent of dose) and urinary excretion rate (percent of",
      "dose per day) were measured out to 100 days. Each investigation was fit",
      "its own residual standard deviations by simulated annealing; the",
      "parameters here are the maximum-a-posteriori transfer rates from the",
      "concatenated (complete) data, representing an average subject (Additional",
      "file 1 Table 6). Up to a 50-fold difference in peak plasma concentration",
      "was seen between investigations, but no population random-effect variance",
      "was reported."
    )
  )

  ini({
    # HMGU model maximum-a-posteriori transfer rates for an average subject,
    # from the complete (concatenated) data: Additional file 1 section 4.1,
    # Table 6 ('MAP' row). All rates are 1/day. Values are estimated (MCMC MAP),
    # not fixed, but carry no between-subject variability.
    lk_central_bone <- log(0.08)
    label("Transfer rate, plasma (transfer compartment) to bone (1/day)") # Table 6 x1 MAP = 0.08
    lk_central_other <- log(1.48)
    label("Transfer rate, plasma to other tissue (1/day)") # Table 6 x2 MAP = 1.48
    lk_bladder_urine <- log(9.54)
    label("Transfer rate, urinary bladder contents to urine (1/day)") # Table 6 x3 MAP = 9.54
    lk_upper_large_intestine_lower_large_intestine <- log(1.28)
    label("Transfer rate, upper to lower large intestine (1/day)") # Table 6 x4 MAP = 1.28
    lk_lower_large_intestine_feces <- log(1.03)
    label("Transfer rate, lower large intestine to faeces (1/day)") # Table 6 x5 MAP = 1.03
    lk_stomach_small_intestine <- log(37.43)
    label("Transfer rate, stomach to small intestine (1/day)") # Table 6 x6 MAP = 37.43
    lk_small_intestine_central <- log(0.19)
    label("Transfer rate, small intestine to plasma (1/day)") # Table 6 x7 MAP = 0.19
    lk_small_intestine_upper_large_intestine <- log(41.86)
    label("Transfer rate, small intestine to upper large intestine (1/day)") # Table 6 x8 MAP = 41.86
    lk_central_bladder <- log(0.20)
    label("Transfer rate, plasma to urinary bladder contents (1/day)") # Table 6 x9 MAP = 0.20
    lk_central_upper_large_intestine <- log(0.0028)
    label("Transfer rate, plasma to upper large intestine (1/day)") # Table 6 x10 MAP = 0.0028
    lk_bone_central <- log(3.57e-5)
    label("Transfer rate, bone to plasma (1/day)") # Table 6 x11 MAP = 3.57e-5
    lk_other_central <- log(0.27)
    label("Transfer rate, other tissue to plasma (1/day)") # Table 6 x12 MAP = 0.27
  })
  model({
    # Transfer rate constants (1/day)
    k_central_bone <- exp(lk_central_bone)
    k_central_other <- exp(lk_central_other)
    k_bladder_urine <- exp(lk_bladder_urine)
    k_upper_large_intestine_lower_large_intestine <- exp(lk_upper_large_intestine_lower_large_intestine)
    k_lower_large_intestine_feces <- exp(lk_lower_large_intestine_feces)
    k_stomach_small_intestine <- exp(lk_stomach_small_intestine)
    k_small_intestine_central <- exp(lk_small_intestine_central)
    k_small_intestine_upper_large_intestine <- exp(lk_small_intestine_upper_large_intestine)
    k_central_bladder <- exp(lk_central_bladder)
    k_central_upper_large_intestine <- exp(lk_central_upper_large_intestine)
    k_bone_central <- exp(lk_bone_central)
    k_other_central <- exp(lk_other_central)

    # HMGU ODE system (Additional file 1 section 1.2). y9 = stomach, y10 = small
    # intestine, y1 = transfer compartment (plasma), y2 = bone, y3 = other,
    # y4 = bladder, y5 = upper large intestine, y6 = lower large intestine,
    # y7 = urine, y8 = feces.
    d/dt(stomach) <- -k_stomach_small_intestine * stomach
    d/dt(small_intestine) <- k_stomach_small_intestine * stomach -
      (k_small_intestine_central + k_small_intestine_upper_large_intestine) * small_intestine
    d/dt(central) <- k_small_intestine_central * small_intestine +
      k_bone_central * bone + k_other_central * other -
      (k_central_bone + k_central_other + k_central_bladder + k_central_upper_large_intestine) * central
    d/dt(bone) <- k_central_bone * central - k_bone_central * bone
    d/dt(other) <- k_central_other * central - k_other_central * other
    d/dt(bladder) <- k_central_bladder * central - k_bladder_urine * bladder
    d/dt(upper_large_intestine) <- k_small_intestine_upper_large_intestine * small_intestine +
      k_central_upper_large_intestine * central -
      k_upper_large_intestine_lower_large_intestine * upper_large_intestine
    d/dt(lower_large_intestine) <- k_upper_large_intestine_lower_large_intestine * upper_large_intestine -
      k_lower_large_intestine_feces * lower_large_intestine
    d/dt(urine) <- k_bladder_urine * bladder
    d/dt(feces) <- k_lower_large_intestine_feces * lower_large_intestine

    # Observables: plasma content (percent of dose) in the transfer compartment
    # and the urinary excretion rate (percent of dose per day), the two
    # quantities the study measured.
    Cc <- central
    urine_rate <- k_bladder_urine * bladder
  })
}
