Guenther_2025_dybutrol_cyno <- function() {
  description <- paste(
    "Preclinical (female cynomolgus monkey). Three-compartment intravenous",
    "pharmacokinetic model of total lanthanide after a single IV bolus of",
    "Dy-butrol, the dysprosium analog of the macrocyclic MRI contrast agent",
    "gadobutrol, co-administered as a comparator with gadoquatrane and",
    "Tb-DOTA (0.1 mmol Dy/kg) in female cynomolgus monkeys (Guenther 2025).",
    "The Gd3+ ion of gadobutrol was replaced by dysprosium so the three",
    "co-injected compounds could be distinguished by ICP-MS; because of the",
    "chemical similarity of the lanthanides, Dy-butrol is expected to behave",
    "pharmacokinetically like gadobutrol. Plasma concentrations declined in",
    "three log-linear phases and were fitted to a 3-compartment model in",
    "WinNonlin. The paper reports only the macro-parameters (clearance,",
    "steady-state volume, the three phase half-lives, AUC and the terminal",
    "gamma-phase AUC fraction; Table 2). Those six quantities uniquely",
    "determine a 3-compartment mammillary model, so the clearances and",
    "volumes here were recovered by closed-form inversion of the reported",
    "macro-parameters, not by fitting; the reconstruction reproduces every",
    "Table 2 value exactly. The model is expressed per kilogram of body",
    "weight (clearances in L/h/kg, volumes in L/kg). Inter-individual",
    "variability on clearance and central volume is carried from the",
    "reported geometric SDs across the three animals; the paper reports no",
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
      analyte = "Dy-butrol (total Dy; gadobutrol analog)",
      units = "umol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "Dy-butrol (total Dy; gadobutrol analog)",
      units = "umol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "Dy-butrol (total Dy; gadobutrol analog)",
      units = "umol/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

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
    dose_range = "Single IV bolus of 0.1 mmol Dy/kg (100 umol Dy/kg).",
    route = "intravenous bolus (<30 s into a superficial limb vein)",
    regions = "Bayer AG, Wuppertal and Berlin, Germany (study conducted 2017).",
    notes = paste(
      "PK group of 3 female cynomolgus monkeys (#3, 4, 5). Dy-butrol was",
      "co-injected with gadoquatrane and Tb-DOTA at the same lanthanide dose",
      "(0.1 mmol each per kg); the three analytes were distinguished by",
      "ICP-MS. Parameters derived from plasma concentrations up to 48 h. The",
      "gamma-phase half-life (~25 h) is a rough estimate given sampling",
      "extended only to 48 h, and the alpha-phase half-life was poorly",
      "determined by the sparse early sampling (reported geometric SD 3.60)."
    )
  )

  ini({
    # --------------------------------------------------------------------
    # STRUCTURAL PARAMETERS (per kilogram body weight), reconstructed by
    # closed-form inversion of the Table 2 macro-parameters for Dy-butrol:
    # CL = 0.110 L/h/kg, Vss = 0.192 L/kg, phase half-lives alpha = 1.97
    # min, beta = 65.2 min, gamma = 25.5 h, gamma-phase = 0.719% of AUC.
    # The reconstruction reproduces CL, Vss, all three half-lives and the
    # gamma-AUC fraction exactly. See the vignette.
    # --------------------------------------------------------------------

    # Table 2 'CL' = 0.110 L/h/kg (geometric mean).
    lcl <- log(0.110)
    label("Clearance CL (L/h/kg)")

    # Reconstructed central volume; Table 2 'Vss' = 0.192 L/kg = Vc+Vp1+Vp2.
    lvc <- log(0.066653)
    label("Central volume Vc (L/kg)")

    lq <- log(0.79878)
    label("Intercompartmental clearance to peripheral1, Q2 (L/h/kg)")

    lvp <- log(0.098575)
    label("Peripheral1 volume Vp1 (L/kg)")

    lq2 <- log(0.00073280)
    label("Intercompartmental clearance to peripheral2, Q3 (L/h/kg)")

    lvp2 <- log(0.026772)
    label("Peripheral2 volume Vp2 (L/kg)")

    # --------------------------------------------------------------------
    # INTER-INDIVIDUAL VARIABILITY from the reported geometric SDs.
    # --------------------------------------------------------------------

    # Table 2 'CL' Geo.SD = 1.30; var = ln(1.30)^2 = 0.0688.
    etalcl ~ 0.0688
    # Table 2 'Vss' Geo.SD = 1.15 attached to the central volume;
    # var = ln(1.15)^2 = 0.0195.
    etalvc ~ 0.0195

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

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -(kel + k12 + k13) * central +
      k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
