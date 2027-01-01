Perkins_1995_methanol_ethanol <- function() {
  description <- paste(
    "Toxicokinetic (semi-physiologic, inhalation; drug-drug interaction).",
    "Human (adult) co-administration model of inhaled methanol with oral",
    "ethanol (Perkins 1995, Environ Health Perspect). Extends the",
    "one-compartment Michaelis-Menten methanol model (Equation 1) with a",
    "second Michaelis-Menten elimination arm for ethanol, dosed directly",
    "into its own central compartment (IV-like, for simplicity per the",
    "paper). Ethanol competitively inhibits alcohol-dehydrogenase-mediated",
    "methanol metabolism: the effective methanol Vmax is reduced by a",
    "piecewise-linear function of the ethanol-to-methanol blood molar",
    "ratio (0% inhibition at ratio 0, 70% at 0.25, 90% at >=1.0).",
    "Deterministic: all parameters are fixed point values and there are no",
    "random effects."
  )
  reference <- paste(
    "Perkins RA, Ward KW, Pollack GM. A pharmacokinetic model of inhaled",
    "methanol in humans and comparison to methanol disposition in mice and",
    "rats. Environ Health Perspect. 1995;103(7-8):726-733.",
    "doi:10.1289/ehp.95103726. Ethanol co-administration model (Methods;",
    "Results/Discussion; Figure 5): ethanol Vmax 230 mg/L/h, Km 82 mg/L,",
    "Vd 0.54 L/kg (ref 19); methanol-Vmax inhibition function from ref 20."
  )
  vignette <- "Perkins_1995_methanol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central", "central_ethanol")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales both volumes of distribution (vc = vd * WT,",
        "vc_ethanol = vd_ethanol * WT). Minute ventilation is not",
        "weight-scaled (see the companion model Perkins_1995_methanol).",
        "Default 70 kg."
      ),
      source_name = "WT"
    )
  )

  paper_specific_parameters <- c(
    "conc_inhaled_methanol",
    "inhib_hi",
    "inhib_lo",
    "inhib_max",
    "inhib_mid",
    "dur_exposure",
    "vvent",
    "f_absorption_lung"
  )

  compartmentData <- list(
    central = list(analyte = "methanol", units = "mg", specimen = "whole blood", verified = TRUE),
    central_ethanol = list(analyte = "ethanol", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "adults",
    weight_range = "70 kg reference",
    disease_state = "occupationally exposed workers (ethanol co-exposure scenario)",
    dose_range = paste(
      "Inhalation 200-5000 ppm methanol vapour for 8 h/day; oral ethanol",
      "30 mL of pure ethanol (~23.7 g) at 0, 4, 8, 12 and 16 h."
    ),
    regions = "literature meta-analysis (human and non-human primate)",
    notes = paste(
      "A hypothesis-testing model developed to see whether co-ingested",
      "ethanol could explain anomalously high blood methanol in",
      "methanol-exposed workers (refs 15-17). Methanol kinetic parameters",
      "are common with the companion model. Ethanol parameters are from",
      "ref 19 (Goodman and Gilman). The inhibition function is from ref 20",
      "(Makar et al.): 90% inhibition of methanol metabolism at equimolar",
      "ethanol, 70% at a 0.25 ethanol:methanol molar ratio."
    )
  )

  ini({
    # Deterministic drug-drug-interaction model: every value is a fixed point
    # estimate from Perkins 1995. Mechanistic constants reported as point
    # values are kept on the natural scale except the Vmax terms, which follow
    # the lvmax log-transform convention.

    # --- Methanol systemic kinetics (common with Perkins_1995_methanol) ---
    lvmax <- fixed(log(115))
    label("Methanol maximum metabolic rate, Michaelis-Menten (mg/L/h)")
    # Results: Vmax = 115 mg/L/h (uninhibited)
    km <- fixed(460)
    label("Methanol Michaelis-Menten constant (mg/L)")
    # Results: Km = 460 mg/L
    vd <- fixed(0.84)
    label("Methanol volume of distribution per body weight (L/kg)")
    # Results: Vd = 0.84 L/kg

    # --- Ethanol systemic kinetics ---
    lvmax_ethanol <- fixed(log(230))
    label("Ethanol maximum metabolic rate, Michaelis-Menten (mg/L/h)")
    # Methods: ethanol Vmax = 230 mg/L/h (ref 19)
    km_ethanol <- fixed(82)
    label("Ethanol Michaelis-Menten constant (mg/L)")
    # Methods: ethanol Km = 82 mg/L (ref 19)
    vd_ethanol <- fixed(0.54)
    label("Ethanol volume of distribution per body weight (L/kg)")
    # Methods: ethanol Vd = 0.54 L/kg (ref 19)

    # --- Inhalation exposure scenario (override per simulation) ---
    f_absorption_lung <- fixed(0.75)
    label("Fraction of inhaled methanol absorbed systemically (fraction)")
    # Discussion: phi = 0.75 used in the ethanol co-administration model
    vvent <- fixed(10.5)
    label("Minute ventilation (L/min)")
    # Discussion: V = 10.5 L/min used in the ethanol co-administration model
    conc_inhaled_methanol <- fixed(0)
    label("Inhaled methanol vapour concentration (ppm)")
    # Exposure-scenario input; set per simulation
    dur_exposure <- fixed(8)
    label("Daily inhalation exposure duration (h)")
    # Methods/Results: 8-h workday exposures
    bl_meoh <- fixed(1)
    label("Background blood methanol concentration (mg/L)")
    # Methods: background blood methanol ~1.0 mg/L (ref 8)

    # --- Inhibition function (ethanol:methanol molar ratio breakpoints) ---
    inhib_lo <- fixed(0.25)
    label("Molar-ratio breakpoint for the lower inhibition segment (unitless)")
    # Methods (ref 20): 70% inhibition reached at a 0.25 molar ratio
    inhib_hi <- fixed(1.0)
    label("Molar-ratio breakpoint for full inhibition (unitless)")
    # Methods (ref 20): 90% inhibition at equimolar (ratio 1.0) and above
    inhib_mid <- fixed(0.70)
    label("Inhibition fraction at the lower breakpoint (fraction)")
    # Methods (ref 20): 70% inhibition at a 0.25 molar ratio
    inhib_max <- fixed(0.90)
    label("Maximum inhibition fraction (fraction)")
    # Methods (ref 20): 90% maximal inhibition

    # Residual-error placeholder: no residual-error model is reported for this
    # deterministic model. FIXED, carries no information. See vignette Errata.
    propSd <- fixed(0.2)
    label("Proportional residual error placeholder (fraction)")
    # not reported in Perkins 1995; placeholder only
  })

  model({
    # --- Back-transforms and derived quantities ---
    vmax <- exp(lvmax)
    vmax_ethanol <- exp(lvmax_ethanol)
    vc <- vd * WT
    vc_ethanol <- vd_ethanol * WT

    # Inhaled vapour ppm -> mg/L air (24.45 L/mol at 25 C; methanol 32.04 g/mol)
    cinhAir <- conc_inhaled_methanol * 32.04 / 24.45 / 1000
    vmin <- vvent * 60
    tDay <- t - 24 * floor(t / 24)
    onExp <- (tDay < dur_exposure)
    rateInh <- f_absorption_lung * vmin * cinhAir * onExp

    Cc <- central / vc
    Cc_ethanol <- central_ethanol / vc_ethanol

    # Blood molar concentrations (mmol/L): methanol 32.04, ethanol 46.07 g/mol.
    # The 1e-6 guard keeps the ratio finite (methanol >= background, so the
    # denominator is already positive; the guard is defensive).
    molMeoh <- Cc / 32.04
    molEthanol <- Cc_ethanol / 46.07
    ratio <- molEthanol / (molMeoh + 1e-6)

    # Piecewise-linear inhibition of methanol Vmax by the molar ratio.
    if (ratio >= inhib_hi) {
      inhib <- inhib_max
    } else if (ratio >= inhib_lo) {
      inhib <- inhib_mid + (inhib_max - inhib_mid) * (ratio - inhib_lo) / (inhib_hi - inhib_lo)
    } else {
      inhib <- inhib_mid * (ratio / inhib_lo)
    }
    vmaxEff <- vmax * (1 - inhib)

    # --- States (amounts, mg) ---
    central(0) <- bl_meoh * vc
    d/dt(central) <- rateInh - vc * vmaxEff * Cc / (km + Cc)
    d/dt(central_ethanol) <- -vc_ethanol * vmax_ethanol * Cc_ethanol / (km_ethanol + Cc_ethanol)

    Cc ~ prop(propSd)
  })
}
