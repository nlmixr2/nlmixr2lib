Perkins_1995_methanol <- function() {
  description <- paste(
    "Toxicokinetic (semi-physiologic, inhalation). Human (adult)",
    "one-compartment model of inhaled methanol with saturable",
    "(Michaelis-Menten) elimination (Perkins 1995, Environ Health",
    "Perspect). Systemic uptake during vapour exposure is the",
    "physiologic product of fractional pulmonary absorption (phi), minute",
    "ventilation and the inhaled vapour concentration; first-order oral",
    "and IV-bolus dosing into the same central compartment are also",
    "supported. Elimination is a single Michaelis-Menten term in",
    "concentration space (Vmax/Km = Kel = 0.25/h at low concentration).",
    "Deterministic: all parameters are fixed point values and there are no",
    "random effects."
  )
  reference <- paste(
    "Perkins RA, Ward KW, Pollack GM. A pharmacokinetic model of inhaled",
    "methanol in humans and comparison to methanol disposition in mice and",
    "rats. Environ Health Perspect. 1995;103(7-8):726-733.",
    "doi:10.1289/ehp.95103726. Equations 1-3 (inhalation, IV, oral) and",
    "Results/Tables 2-3; elimination constants from Results",
    "(Vmax 115 mg/L/h, Km 460 mg/L)."
  )
  vignette <- "Perkins_1995_methanol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central", "depot")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales the volume of distribution only (vc = vd * WT). Minute",
        "ventilation (vvent) is NOT weight-scaled in the human model: the",
        "paper used a measured absolute value of 10.5 L/min for 70-kg",
        "volunteers and absorbed body-size effects into phi instead",
        "(Methods; the 57-kg and 78.5-kg mid-dose subjects differed in phi,",
        "not ventilation). Default 70 kg."
      ),
      source_name = "WT"
    )
  )

  paper_specific_parameters <- c("conc_inhaled_methanol", "dur_exposure", "vvent", "f_absorption_lung")

  compartmentData <- list(
    depot = list(analyte = "methanol", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "methanol", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "adults",
    weight_range = "57-78.5 kg for the mid-dose subjects; 70 kg reference",
    disease_state = "healthy volunteers and occupationally exposed workers",
    dose_range = paste(
      "Inhalation 77-5000 ppm methanol vapour for up to 8 h; oral/IV",
      "literature doses 0.05-2 g/kg (parameterisation only)."
    ),
    regions = "literature meta-analysis (human and non-human primate)",
    notes = paste(
      "Parameters were estimated from published human and non-human",
      "primate blood/urine methanol data after IV, oral and inhalation",
      "methanol (Methods; Tables 1-2). Urine methanol was converted to",
      "blood by a factor of 0.77 (blood = 0.77 * urine). Vmax and Km are",
      "assumed common across primates (Km is enzyme-binding limited);",
      "fractional absorption phi varied 0.64-0.80 across the resting",
      "human studies and fell to ~0.50 with exercise (Table 2)."
    )
  )

  ini({
    # Deterministic semi-physiologic toxicokinetic model: every value is a
    # fixed point estimate from Perkins 1995. Mechanistic constants reported
    # as point values are kept on the natural scale (not log-transformed).

    # --- Systemic kinetics (common across primates) ---
    lvmax <- fixed(log(115))
    label("Maximum metabolic rate, Michaelis-Menten (mg/L/h)")
    # Results: Vmax = 115 mg/L/h, back-calculated from Kel 0.25/h and Km 460
    km <- fixed(460)
    label("Michaelis-Menten constant (mg/L)")
    # Results: Km = 460 mg/L (average of 278, 544, 640 primate estimates)
    vd <- fixed(0.84)
    label("Volume of distribution per body weight (L/kg)")
    # Results: Vd = 0.84 L/kg (Leaf & Zatman reanalysis, Equation 3 fit)
    lka <- fixed(log(2.15))
    label("First-order oral absorption rate constant (1/h)")
    # Results: Ka = 2.15/h (Leaf & Zatman reanalysis, Equation 3 fit)

    # --- Inhalation exposure scenario (override per simulation) ---
    f_absorption_lung <- fixed(0.75)
    label("Fraction of inhaled methanol absorbed systemically (fraction)")
    # Table 2 / Discussion: phi 0.64-0.80 resting, ~0.50 exercise; 0.75 used
    # for all low/medium-dose predictions (Table 3)
    vvent <- fixed(10.5)
    label("Minute ventilation (L/min)")
    # Methods: V = 10.5 L/min for 70-kg non-exercising volunteers (refs 21,22)
    conc_inhaled_methanol <- fixed(0)
    label("Inhaled methanol vapour concentration (ppm)")
    # Exposure-scenario input; 0 = no inhalation (use oral/IV dosing instead)
    dur_exposure <- fixed(8)
    label("Daily inhalation exposure duration (h)")
    # Methods/Results: 8-h workday exposures (Tables 2-3)
    bl_meoh <- fixed(1)
    label("Background blood methanol concentration (mg/L)")
    # Methods: background blood methanol ~1.0 mg/L (endogenous + exogenous, ref 8)

    # Residual-error placeholder: no residual-error model is reported for this
    # deterministic model. FIXED, carries no information. See vignette Errata.
    propSd <- fixed(0.2)
    label("Proportional residual error placeholder (fraction)")
    # not reported in Perkins 1995; placeholder only
  })

  model({
    # --- Derived quantities ---
    vmax <- exp(lvmax)
    ka <- exp(lka)
    vc <- vd * WT # L; central volume of distribution for this body weight

    # Inhaled vapour concentration ppm -> mg/L of air. Ideal-gas molar volume
    # 24.45 L/mol at 25 C, 1 atm; methanol molar mass 32.04 g/mol. Validated
    # against Figure 2 and Table 3 (human column).
    cinhAir <- conc_inhaled_methanol * 32.04 / 24.45 / 1000
    vmin <- vvent * 60 # L/min -> L/h

    # Daily on/off exposure window driven by model time (handles single-day
    # and repeated 'work-week' exposures).
    tDay <- t - 24 * floor(t / 24)
    onExp <- (tDay < dur_exposure)
    rateInh <- f_absorption_lung * vmin * cinhAir * onExp # mg/h absorbed during exposure

    # --- States (methanol amounts, mg) ---
    central(0) <- bl_meoh * vc # start at endogenous background
    Cc <- central / vc

    d/dt(depot) <- -ka * depot
    # Eq 1/2/3: inhalation uptake + oral absorption - saturable elimination.
    # Elimination is Vmax*Cc/(Km+Cc) in concentration space; multiplying by vc
    # converts it to an amount rate (mg/h).
    d/dt(central) <- ka * depot + rateInh - vc * vmax * Cc / (km + Cc)

    Cc ~ prop(propSd)
  })
}
