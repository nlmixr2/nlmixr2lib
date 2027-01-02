Jones_2023_deferoxamine_nanochelator <- function() {
  description <- paste(
    "Preclinical (rat reference), allometrically scaled to mouse and human.",
    "Mechanistic compartmental PK of a renally cleared deferoxamine-based",
    "nanochelator (DFO-NP, a nanoparticle iron chelator). Intravenous",
    "disposition is a three-compartment mammillary model (central, peripheral,",
    "and a kidney 'tubular' compartment) with capacity-limited (Michaelis-",
    "Menten) reabsorption from the tubular compartment back to central and",
    "first-order elimination from the tubular compartment, so clearance is",
    "effectively renal. Subcutaneous absorption adds a depot and a lymph",
    "compartment: drug leaves the depot by a first-order path into the lymph",
    "(then first-order into central) and in parallel by capacity-limited",
    "(Michaelis-Menten) direct absorption into central. The structural model",
    "and the rat parameters are from Kang et al. 2019 (Nat Commun); this paper",
    "reproduces them in full (Tables 1-3) and applies simple allometric scaling",
    "Y = a * W^b (volumes b = 1, Vmax b = 0.75, rate constants b = -0.25, Km",
    "unscaled) to predict mouse and human PK. Body weight (WT) is the scaling",
    "covariate, centred at the rat reference weight (0.350 kg); set WT to",
    "0.035 kg for the mouse or 70 kg for the human to recover the paper's",
    "species-specific parameter tables. Dose IV into 'central' or SC into",
    "'depot'. Deterministic: the paper reports no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Jones G, Zeng L, Kim J. Application of Allometric Scaling to Nanochelator",
    "Pharmacokinetics. ACS Omega. 2023 Jul 18;8(30):27256-27263.",
    "doi:10.1021/acsomega.3c02570. PMID 37546686; PMCID PMC10399172.",
    "Structural model and rat parameters originally from Kang H et al.,",
    "Renal clearable nanochelators for iron overload therapy,",
    "Nat Commun 2019;10:5134, doi:10.1038/s41467-019-13143-z.",
    sep = " "
  )
  vignette <- "Jones_2023_deferoxamine_nanochelator"
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "uM"
  )
  dosing <- c("depot", "central")
  # The disposition states 'tubular' (renal tubular compartment with saturable
  # reabsorption and first-order elimination) and 'lymph' (lymphatic transit on
  # the SC absorption path) are mechanistic to this model and not canonical.
  paper_specific_compartments <- c("tubular", "lymph")
  # Mechanistic micro-rate constants, kidney/depot volumes, and the two
  # Michaelis-Menten pairs belong to this model's structure only.
  paper_specific_parameters <- c(
    "lv_tubular",
    "lv_depot",
    "lk_central_peripheral1",
    "lk_peripheral1_central",
    "lk_central_tubular",
    "lk_tubular_elimination",
    "lk_depot_lymph",
    "lk_lymph_central",
    "lvmax_recycle",
    "lkm_recycle",
    "lvmax_abs",
    "lkm_abs"
  )
  covariateData <- list(
    WT = list(
      description = paste(
        "Body weight; the allometric scaling covariate. Centred at the rat",
        "reference weight (0.350 kg). Use 0.035 kg (CD-1 mouse) or 70 kg",
        "(human) to reproduce the paper's scaled parameter tables."
      ),
      units = "kg",
      type = "continuous",
      source_name = "body weight (W)"
    )
  )
  compartmentData <- list(
    depot = list(
      analyte = "DFO-NP (deferoxamine-based nanochelator)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    lymph = list(
      analyte = "DFO-NP (deferoxamine-based nanochelator)",
      units = "umol",
      specimen = "lymph",
      verified = TRUE
    ),
    central = list(
      analyte = "DFO-NP (deferoxamine-based nanochelator)",
      units = "umol",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "DFO-NP (deferoxamine-based nanochelator)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    tubular = list(
      analyte = "DFO-NP (deferoxamine-based nanochelator)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    )
  )
  population <- list(
    species = "rat (Sprague-Dawley) reference; allometrically scaled to mouse (CD-1) and human",
    n_subjects = NA_integer_,
    disease_state = "iron overload (secondary); DFO-NP is an iron chelator",
    dose_range = paste(
      "Rodent validation doses 0.3-2 umol/kg IV and 3.3-10 umol/kg SC;",
      "human simulations 2.5-75 umol/kg SC (NP basis)"
    ),
    notes = paste(
      "Not a population fit. The rat parameters are model-based estimates from",
      "Kang et al. 2019 (reproduced in Tables 1-3); mouse and human values are",
      "allometric predictions. SC bioavailability was ~0.90-1.0 in mice (the",
      "model structure loses no drug from the depot/lymph path, so it predicts",
      "~100% SC bioavailability); human simulations in the paper used a",
      "conservative 50% SC bioavailability assumption, applied at the dose, not",
      "a model parameter."
    )
  )

  ini({
    # ---- Reference (rat, WT = 0.350 kg) structural values ----
    # All values are inherited from Kang et al. 2019 and reproduced in
    # Jones 2023 Tables 1-3; none are estimated in this paper (fixed()).
    # Log-transformed only to keep them positive; scaling is applied in model().
    lvc <- fixed(log(0.0169)) # Table 1/3 'V1' rat = 0.0169 L
    label("Central compartment volume at the rat reference weight (L)")
    lvp <- fixed(log(0.0486)) # Table 1/3 'V2' rat = 0.0486 L
    label("Peripheral compartment volume at the rat reference weight (L)")
    lv_tubular <- fixed(log(0.00253)) # Table 1/3 'V3' rat = 2.53e-3 L
    label("Tubular (kidney) compartment volume at the rat reference weight (L)")
    lv_depot <- fixed(log(0.0157)) # Table 2/3 'V4' rat = 0.0157 L
    label("Subcutaneous depot compartment volume at the rat reference weight (L)")
    lk_central_peripheral1 <- fixed(log(1.40)) # Table 1/3 'K12' rat = 1.40 /h
    label("Central-to-peripheral rate constant at the rat reference weight (1/h)")
    lk_peripheral1_central <- fixed(log(0.489)) # Table 1/3 'K21' rat = 0.489 /h
    label("Peripheral-to-central rate constant at the rat reference weight (1/h)")
    lk_central_tubular <- fixed(log(7.33)) # Table 1/3 'K13' rat = 7.33 /h
    label("Central-to-tubular rate constant at the rat reference weight (1/h)")
    lk_tubular_elimination <- fixed(log(2.56)) # Table 1/3 'K30' rat = 2.56 /h
    label("Apparent elimination rate constant from tubular at the rat reference weight (1/h)")
    lk_depot_lymph <- fixed(log(0.0302)) # Table 2/3 'K45_1' rat = 0.0302 /h
    label("Depot-to-lymph rate constant at the rat reference weight (1/h)")
    lk_lymph_central <- fixed(log(1.27e-4)) # Table 2/3 'K51_1' rat = 1.27e-4 /h
    label("Lymph-to-central absorption rate constant at the rat reference weight (1/h)")
    lvmax_recycle <- fixed(log(5.58)) # Table 1/3 'Vmax_recycle' rat = 5.58 umol/h
    label("Maximal rate of tubular-to-central reabsorption at the rat reference weight (umol/h)")
    lkm_recycle <- fixed(log(464)) # Table 1/3 'Km_recycle' = 464 uM (not scaled)
    label("Tubular concentration at half-maximal reabsorption (uM)")
    lvmax_abs <- fixed(log(0.510)) # Table 2/3 'Vmax_abs' rat = 0.510 umol/h
    label("Maximal rate of depot-to-central absorption at the rat reference weight (umol/h)")
    lkm_abs <- fixed(log(174)) # Table 2/3 'Km_abs' = 174 uM (not scaled)
    label("Depot concentration at half-maximal absorption (uM)")
    wt_ref <- fixed(0.350) # Methods: rat body weight used for scaling = 0.350 kg
    label("Reference body weight at which the parameters are centred (kg)")
  })

  model({
    # Allometric scaling of the rat reference parameters to the subject's body
    # weight (Jones 2023 Methods, Eq 1: Y = a * W^b). Exponents are the fixed
    # theoretical values stated in Methods: b = 1 for volumes, b = 0.75 for the
    # capacity terms (Vmax), b = -0.25 for all first-order rate constants; the
    # Michaelis-Menten Km values (concentrations) are not scaled.
    wt_scale <- WT / wt_ref
    vc <- exp(lvc) * wt_scale
    vp <- exp(lvp) * wt_scale
    v_tubular <- exp(lv_tubular) * wt_scale
    v_depot <- exp(lv_depot) * wt_scale
    vmax_recycle <- exp(lvmax_recycle) * wt_scale^0.75
    vmax_abs <- exp(lvmax_abs) * wt_scale^0.75
    km_recycle <- exp(lkm_recycle)
    km_abs <- exp(lkm_abs)
    k_central_peripheral1 <- exp(lk_central_peripheral1) * wt_scale^(-0.25)
    k_peripheral1_central <- exp(lk_peripheral1_central) * wt_scale^(-0.25)
    k_central_tubular <- exp(lk_central_tubular) * wt_scale^(-0.25)
    k_tubular_elimination <- exp(lk_tubular_elimination) * wt_scale^(-0.25)
    k_depot_lymph <- exp(lk_depot_lymph) * wt_scale^(-0.25)
    k_lymph_central <- exp(lk_lymph_central) * wt_scale^(-0.25)

    # Concentrations (uM = umol/L) driving the saturable processes.
    Ctubular <- tubular / v_tubular
    Cdepot <- depot / v_depot

    # Capacity-limited fluxes (umol/h).
    recycle <- vmax_recycle * Ctubular / (km_recycle + Ctubular)
    absorb <- vmax_abs * Cdepot / (km_abs + Cdepot)

    # Subcutaneous absorption path: depot -> lymph -> central, plus the
    # parallel saturable depot -> central direct absorption.
    d/dt(depot) <- -k_depot_lymph * depot - absorb
    d/dt(lymph) <- k_depot_lymph * depot - k_lymph_central * lymph
    # Central: lymphatic + direct SC input, exchange with peripheral, and the
    # tubular loop (filtration out, saturable reabsorption back in).
    d/dt(central) <- k_lymph_central * lymph + absorb +
      k_peripheral1_central * peripheral1 - k_central_peripheral1 * central +
      recycle - k_central_tubular * central
    d/dt(peripheral1) <- k_central_peripheral1 * central -
      k_peripheral1_central * peripheral1
    # Tubular: filtered from central, reabsorbed (saturable) or eliminated.
    d/dt(tubular) <- k_central_tubular * central - recycle -
      k_tubular_elimination * tubular

    # Serum DFO-NP concentration (uM). Deterministic model: no residual error.
    Cc <- central / vc
  })
}
