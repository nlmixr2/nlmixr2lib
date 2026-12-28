Zekan_2023_ethanol <- function() {
  description <- paste(
    "Semi-physiological population PK model for oral ethanol in healthy",
    "adult men (Norberg three-compartment model modified for oral",
    "administration). The dose enters a single gastrointestinal",
    "compartment from which a fraction f2 is absorbed by a first-order",
    "process into a liver compartment; ethanol is eliminated from the",
    "liver by Michaelis-Menten kinetics, the liver exchanges with the",
    "central (blood) compartment at liver blood flow q, and the central",
    "compartment exchanges with a peripheral compartment by the",
    "distribution clearance kCP. Central and peripheral volumes scale",
    "linearly with body weight; liver volume, liver blood flow and KM",
    "are fixed constants. Fit in Monolix 2023R1 (SAEM) with log-normal",
    "between-subject variability on ka and f2 and a proportional",
    "residual error on serum ethanol."
  )
  reference <- paste(
    "Zekan P, Ljubicic N, Blagaic V, Dolanc I, Jonjic A, Coklo M,",
    "Blagaic AB, Zawadzki M, Szpot P.",
    "Pharmacokinetic Analysis of Ethanol in a Human Study: New",
    "Modification of Mathematic Model.",
    "Toxics. 2023;11(9):793.",
    "doi:10.3390/toxics11090793."
  )
  vignette <- "Zekan_2023_ethanol"

  units <- list(time = "min", dosing = "g", concentration = "g/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Central and peripheral volumes are per-kilogram constants (Table 1:",
        "VC/kg = 0.28, VP/kg = 0.42), entered in Monolix as regressors, so",
        "vc = 0.28 * WT and vp = 0.42 * WT (linear, no reference weight).",
        "The dose was also weight-based (0.3 g/kg). Liver volume, liver",
        "blood flow, Vmax and kCP are absolute values and do not scale."
      ),
      source_name = "body weight"
    )
  )

  covariatesDataExcluded <- list(
    BEVERAGE_SWEETENER = list(
      description = "Sweetener in the ethanol beverage (none, sucrose, steviol glycoside)",
      units = "(categorical)",
      type = "categorical",
      reference_category = "unsweetened control (C)",
      notes = paste(
        "Tested as a categorical covariate on ka and f2 (Methods 2.5.3,",
        "Statistical Model; ANOVA in Monolix) and not retained: 'covariate",
        "group ... did not have significant effect on kA and f2' (Results)."
      ),
      source_name = "group"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ethanol", units = "g", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "ethanol", units = "g", specimen = "tissue", verified = TRUE),
    central = list(analyte = "ethanol", units = "g", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "ethanol", units = "g", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "24-25 years",
    age_median = "24 years",
    weight_range = "82-112 kg",
    weight_median = "93 kg",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy male volunteers consuming no more than one alcoholic",
      "beverage weekly, abstinent for 48 h before each session, with no",
      "personal or family history of alcohol-induced metabolic disorder",
      "or substance addiction; dosed 3 h after their last meal."
    ),
    dose_range = paste(
      "Ethanol 0.3 g/kg (0.93 mL/kg of 40% v/v whisky in tea, total",
      "0.3 L) drunk over 2 min, on three occasions at least 3 days apart:",
      "unsweetened, sucrose-sweetened and steviol glycoside-sweetened,",
      "in blinded random order."
    ),
    regions = "Croatia (Zagreb)",
    notes = paste(
      "Demographics from Table 2 (median age 24 years, IQR 1; median",
      "weight 93 kg, IQR 5.25; median height 185 cm). Serum ethanol",
      "sampled at 0 (predose), 15, 30, 60, 90, 120 and 180 min after the",
      "end of drinking (enzymatic ADH assay). All 24 subject-occasion",
      "profiles were fitted together without between-occasion",
      "variability; Table 6 reports the individual estimates of each",
      "beverage group with N = 8."
    )
  )

  ini({
    # Absorption from the gastrointestinal compartment into the liver
    lka <- log(0.081)
    label("First-order absorption rate constant, gastrointestinal -> liver (1/min)") # Table 5: kA = 0.081 1/min (RSE 9.47%)
    lfdepot <- log(0.51)
    label("Fraction of the dose absorbed into the portal circulation, f2 (fraction)") # Table 5: f2 = 0.51 (RSE 3.08%)

    # Hepatic Michaelis-Menten elimination
    lvmax <- log(0.087)
    label("Maximum ethanol elimination rate from the liver (g/min)") # Table 5: vMAX = 0.087 g/min (RSE 0.160%)
    lkm <- fixed(log(0.02))
    label("Michaelis-Menten constant (g/L)") # Table 1: KM = 0.02 g/L (constant)

    # Liver compartment and liver blood flow
    lv_liver <- fixed(log(2.2))
    label("Liver compartment volume (L)") # Table 1: VL = 2.2 L (constant)
    lq_liver <- fixed(log(1.1))
    label("Liver blood flow between liver and central compartment (L/min)") # Table 1: Q = 1.1 L/min (constant)

    # Central and peripheral distribution
    lvc <- fixed(log(0.28))
    label("Central compartment volume per kg body weight (L/kg)") # Table 1: VC/kg = 0.28 L (constant; per kg)
    lvp <- fixed(log(0.42))
    label("Peripheral compartment volume per kg body weight (L/kg)") # Table 1: VP/kg = 0.42 L (constant; per kg)
    lq <- log(0.01)
    label("Central-peripheral distribution clearance kCP (L/min)") # Table 5: kCP = 0.01 L/min (RSE 0.773%)

    # Between-subject variability (Monolix SDs of log-normal random effects)
    etalka ~ 0.008281 # Table 5: SD of random effect on kA = 0.091 -> 0.091^2
    etalfdepot ~ 0.009801 # Table 5: SD of random effect on f2 = 0.099 -> 0.099^2

    # Residual error: C = c + a * c * eps
    propSd <- 0.46
    label("Proportional residual error (fraction)") # Table 5: a = 0.46 (RSE 7.72%)
  })

  model({
    # Individual parameters (Methods 2.5.3, Statistical Model: log-normal
    # IIV on ka and f2 only; vMAX and kCP without random effects).
    ka <- exp(lka + etalka)
    fdepot <- exp(lfdepot + etalfdepot)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    v_liver <- exp(lv_liver)
    q_liver <- exp(lq_liver)
    vc <- exp(lvc) * WT
    vp <- exp(lvp) * WT
    q <- exp(lq)

    Cliver <- liver / v_liver
    Cc <- central / vc
    Cp <- peripheral1 / vp

    # Modified Norberg model (Methods 2.5.3, four-equation system). The
    # paper writes the absorption as dG/dt = -kA * (G - (1 - f2) * G0) with
    # G0 = D, i.e. the gut amount decays toward the unabsorbable (1 - f2) * D.
    # That is identical to a depot holding f2 * D that empties at rate kA,
    # which is the encoding used here (f(depot) = f2). The paper's ODEs are
    # written in concentrations; they are multiplied through by each
    # compartment's volume to give amounts.
    d/dt(depot) <- -ka * depot
    d/dt(liver) <- ka * depot - vmax * Cliver / (km + Cliver) + q_liver * (Cc - Cliver)
    d/dt(central) <- q_liver * (Cliver - Cc) + q * (Cp - Cc)
    d/dt(peripheral1) <- q * (Cc - Cp)

    f(depot) <- fdepot

    # Serum ethanol is the central-compartment concentration (g/L).
    Cc ~ prop(propSd)
  })
}
