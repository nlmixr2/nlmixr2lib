Guenther_2025_gadoquatrane_cyno <- function() {
  description <- paste(
    "Preclinical (female cynomolgus monkey). Three-compartment intravenous",
    "pharmacokinetic model of total gadolinium (Gd) after a single IV bolus",
    "of the tetrameric macrocyclic gadolinium-based MRI contrast agent",
    "gadoquatrane (0.1 mmol Gd/kg) in female cynomolgus monkeys (Guenther",
    "2025). Plasma concentrations declined in three log-linear phases and",
    "were fitted to a 3-compartment model in WinNonlin. The paper reports",
    "only the macro-parameters (clearance, steady-state volume, the three",
    "phase half-lives, AUC and the terminal gamma-phase AUC fraction;",
    "Table 2). Those six quantities uniquely determine a 3-compartment",
    "mammillary model, so the clearances and volumes here were recovered by",
    "closed-form inversion of the reported macro-parameters, not by fitting;",
    "the reconstruction reproduces every Table 2 value exactly (clearance,",
    "Vss, all three half-lives and the gamma-AUC fraction). The model is",
    "expressed per kilogram of body weight (clearances in L/h/kg, volumes",
    "in L/kg), matching the Table 2 units, so no weight covariate is",
    "carried. Concentrations and doses are in lanthanide (Gd) molar units;",
    "gadoquatrane carries four Gd per molecule, so the Gd-molar values are",
    "four times the molecule-molar values. Inter-individual variability on",
    "clearance and central volume is carried from the reported geometric",
    "SDs of those parameters across the three animals; the paper reports no",
    "residual-error model, so propSd is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Guenther C, Frenzel T, Rottmann A, Lohrke J, Janssen W. (2025).",
    "Pharmacokinetics, Excretion, and Organ Distribution of the Novel",
    "Gadolinium-Based MRI Contrast Agent Gadoquatrane in Female Cynomolgus",
    "Monkeys. Invest Radiol 60(12):831-839.",
    "doi:10.1097/RLI.0000000000001211.",
    sep = " "
  )
  vignette <- "Guenther_2025_gadolinium_contrast_agents"
  units <- list(time = "h", dosing = "umol/kg", concentration = "umol/L")

  compartmentData <- list(
    central = list(
      analyte = "gadoquatrane (total Gd)",
      units = "umol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "gadoquatrane (total Gd)",
      units = "umol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "gadoquatrane (total Gd)",
      units = "umol/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # Body weight is implicit in the per-kilogram clearance and volume units
  # (Table 2 reports L/h/kg and L/kg); it is never carried as a covariate.
  covariatesDataExcluded <- list(
    WT = list(
      description = paste(
        "Body weight (3.1-6.2 kg across the eight study animals). The model",
        "is expressed per kilogram, so body weight is built into the",
        "clearance and volume units rather than carried as a covariate",
        "effect."
      ),
      units = "kg",
      type = "continuous",
      notes = "Implicit in the per-kg parameterisation; no weight effect was estimated."
    )
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 3L,
    n_studies = 1L,
    age_range = "7.5-10.5 years",
    weight_range = "3.1-6.2 kg (all 8 study animals)",
    sex_female_pct = 100,
    disease_state = "Healthy, confirmed within normal range for blood, plasma protein, liver and kidney function.",
    dose_range = "Single IV bolus of 0.1 mmol Gd/kg (100 umol Gd/kg).",
    route = "intravenous bolus (<30 s into a superficial limb vein)",
    regions = "Bayer AG, Wuppertal and Berlin, Germany (study conducted 2017).",
    notes = paste(
      "PK group of 3 female cynomolgus monkeys (#3, 4, 5). Gadoquatrane was",
      "co-injected with the comparator analogs Dy-butrol and Tb-DOTA at the",
      "same lanthanide dose (0.1 mmol each per kg) to allow intra-individual",
      "comparison; the three analytes were distinguished by ICP-MS. Plasma",
      "sampled at predose and 0.033, 0.167, 0.333, 0.677, 2, 5, 8, 24, 32,",
      "48 h and 57-58 d post injection. Parameters were derived from",
      "concentrations up to 48 h. The gamma-phase half-life (~25 h) is a",
      "rough estimate given sampling extended only to 48 h, and the",
      "alpha-phase half-life was poorly determined by the sparse early",
      "sampling (reported geometric SD 1.80). Gadoquatrane is almost",
      "exclusively renally excreted (~97% of dose in urine within 24 h) and",
      "metabolically stable (>99% unchanged in plasma)."
    )
  )

  ini({
    # --------------------------------------------------------------------
    # STRUCTURAL PARAMETERS (per kilogram body weight).
    #
    # The paper (Table 2) reports only macro-parameters for the WinNonlin
    # 3-compartment fit: CL = 0.114 L/h/kg, Vss = 0.169 L/kg, phase
    # half-lives alpha = 3.39 min, beta = 61.6 min, gamma = 25.3 h, and the
    # terminal gamma-phase contributing 0.459% of the total AUC. Those six
    # quantities uniquely determine a 3-compartment mammillary model. The
    # clearances and volumes below were recovered by closed-form inversion
    # (solve the sum-of-exponentials coefficients from AUC, AUMC implied by
    # Vss, and the gamma-AUC fraction, then convert to micro-constants and
    # to CL/V/Q); the reconstruction reproduces CL, Vss, all three
    # half-lives and the gamma-AUC fraction exactly. See the vignette for
    # the reconstruction and its verification.
    # --------------------------------------------------------------------

    # Table 2 'CL' = 0.114 L/h/kg (geometric mean). Clearance is unchanged
    # by the reconstruction (CL = k10 * Vc).
    lcl <- log(0.114)
    label("Clearance CL (L/h/kg)")

    # Reconstructed central volume (Vc). Table 2 'Vss' = 0.169 L/kg is the
    # sum Vc + Vp1 + Vp2.
    lvc <- log(0.057205)
    label("Central volume Vc (L/kg)")

    # Reconstructed intercompartmental clearance to peripheral1.
    lq <- log(0.38922)
    label("Intercompartmental clearance to peripheral1, Q2 (L/h/kg)")

    # Reconstructed peripheral1 (fast) volume Vp1.
    lvp <- log(0.094062)
    label("Peripheral1 volume Vp1 (L/kg)")

    # Reconstructed intercompartmental clearance to the deep peripheral2
    # compartment (drives the slow gamma phase).
    lq2 <- log(0.00048800)
    label("Intercompartmental clearance to peripheral2, Q3 (L/h/kg)")

    # Reconstructed deep peripheral2 volume Vp2.
    lvp2 <- log(0.017733)
    label("Peripheral2 volume Vp2 (L/kg)")

    # --------------------------------------------------------------------
    # INTER-INDIVIDUAL VARIABILITY.
    # Carried from the reported geometric SDs of the parameters across the
    # 3 PK-group animals: omega SD on the log scale = ln(geometric SD).
    # --------------------------------------------------------------------

    # Table 2 'CL' Geo.SD = 1.34; var = ln(1.34)^2 = 0.0857.
    etalcl ~ 0.0857
    # Table 2 'Vss' Geo.SD = 1.18 attached to the central volume;
    # var = ln(1.18)^2 = 0.0274.
    etalvc ~ 0.0274

    # The source reports plasma data as geometric means with no residual
    # error model, so the proportional residual SD is fixed at zero rather
    # than invented.
    propSd <- fixed(0)
    label("Proportional residual error SD (fraction)")
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)

    # Micro-constants for the 3-compartment mammillary model.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # ODE system; amounts in umol/kg (dose entered per kg body weight).
    d/dt(central) <- -(kel + k12 + k13) * central +
      k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Total Gd plasma concentration in umol/L (central in umol/kg, vc in
    # L/kg). Values are lanthanide (Gd) molar, as measured by ICP-MS.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
