Stadnicka_2012_organicChemicals_onecompartmentB <- function() {
  description <- paste(
    "Ecotoxicology (fish; rainbow trout, Oncorhynchus mykiss, and fathead",
    "minnow, Pimephales promelas). One-compartment bioconcentration",
    "toxicokinetic model (the 'one-compartment B' model of Hendriks et al.",
    "2001, 'the power of size') for a generic organic chemical taken up from",
    "water, as compared by Stadnicka et al. 2012. dCint/dt = (kin/1000) * Cw -",
    "(kout + kG) * Cint, with the whole-body concentration Cint (ug/g) driven",
    "by a constant waterborne concentration Cw (ug/L). The absorption rate",
    "constant kin is an allometric function of body weight and the octanol-",
    "water partition coefficient through water-layer and lipid-layer diffusion",
    "resistances; the excretion rate kout divides kin by the lipid-weighted",
    "partition term; the growth-dilution rate kG is allometric in body weight.",
    "The chemical is defined entirely by logKow, so one model serves every",
    "chemical and both species. Deterministic structure with no between-animal",
    "variability or residual error; the model is used as calibrated by",
    "Hendriks et al., not refitted."
  )
  reference <- paste(
    "Stadnicka J, Schirmer K, Ashauer R. Predicting concentrations of organic",
    "chemicals in fish by using toxicokinetic models. Environ Sci Technol.",
    "2012;46(6):3273-3280. doi:10.1021/es2043728. One-compartment B model from",
    "Hendriks AJ, van der Linde A, Cornelissen G, Sijm DTHM. The power of",
    "size. 1. Rate constants and equilibrium ratios for accumulation of",
    "organic substances related to octanol-water partition ratio and species",
    "weight. Environ Toxicol Chem. 2001;20(7):1399-1420. Equations S12-S16 and",
    "parameters from the Stadnicka 2012 Supporting Information Table S5.",
    sep = " "
  )
  vignette <- "Stadnicka_2012_fish_toxicokinetics"

  # Time in days: kin, kout and kG are all per-day. Constant waterborne
  # exposure (no discrete dose); central(0) = 0 (clean fish at exposure onset).
  paper_specific_parameters <- c(
    "conc_water",
    "flipid",
    "pow_body_weight_rate",
    "logKow",
    "sf_temperature_correction",
    "resistance_lipid_permeation",
    "resistance_water_diffusion",
    "k_exchange_water",
    "k_biomass_production"
  )
  units <- list(
    time = "day",
    dosing = "none (constant waterborne exposure via the Cw input)",
    concentration = "ug/g"
  )
  dosing <- character(0)

  covariateData <- list(
    WT = list(
      description = "Body wet weight of the fish",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      default_value = 0.25,
      notes = paste(
        "The absorption rate kin scales as WT^-kappa and the growth-dilution",
        "rate kG as WT^-kappa (kappa = 0.25), so body weight affects the",
        "uptake kinetics but not the steady-state concentration.",
        "reference_value 0.25 kg is a rainbow-trout default (Stadnicka 2012",
        "SI Table S2)."
      ),
      source_name = "w_w"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "generic organic chemical",
      units = "ug/g (whole-body wet-weight concentration)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "fish (rainbow trout, Oncorhynchus mykiss, and fathead minnow, Pimephales promelas)",
    n_subjects = NA_integer_,
    n_studies = 23L,
    disease_state = "none (waterborne bioconcentration experiments)",
    dose_range = paste(
      "Constant waterborne exposure 0.000038-26185 ug/L across 39 rainbow",
      "trout and 68 fathead minnow chemical-concentration combinations",
      "(Stadnicka 2012 SI Tables S2-S3)"
    ),
    regions = "literature and TOXRES database data; model developed at Eawag, Switzerland",
    weight_range = "0.00038-0.767 kg across the source studies",
    logkow_range = "1.46-6.8",
    water_temperature_range = "11-25.7 degC",
    notes = paste(
      "No new animal experiment. The one-compartment B model was calibrated",
      "by Hendriks et al. with measured uptake and elimination rates from",
      "laboratory experiments; Stadnicka 2012 used it unchanged. The model is",
      "driven by both species (body weight) and chemical (logKow) properties.",
      "Phenol and 2,4,5-trichlorophenol in fathead minnow were used in the",
      "original Hendriks calibration and were therefore excluded from the",
      "Stadnicka 2012 statistical evaluation."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Chemical and environmental inputs. logKow is log10 of the octanol-water
    # partition coefficient; Cw is the constant waterborne concentration.
    # Defaults are the Stadnicka 2012 Figure 4 (rainbow trout) values.
    # ---------------------------------------------------------------
    logKow <- fixed(4.4)
    label("log10 octanol-water partition coefficient of the chemical (unitless)") # Figure 4 sensitivity-analysis value (log KOW = 4.4)
    conc_water <- fixed(100)
    label("Chemical concentration in water, Cw; constant exposure (ug/L)") # Figure 4 ('chemical concentration in inspired water: 100 ug/L')
    flipid <- fixed(0.12)
    label("Lipid fraction of fish body weight, f_lipid (fraction)") # Figure 4 ('lipid fraction of body weight: 0.12 for rainbow trout')

    # ---------------------------------------------------------------
    # Hendriks et al. 2001 constants (Stadnicka 2012 SI Table S5), for an
    # animal (trophic level i = 2) taking up chemical from water (j = 0).
    # ---------------------------------------------------------------
    resistance_lipid_permeation <- fixed(68)
    label("Lipid-layer permeation resistance, rho_CH2, for animals; kappa=0.25 (day*kg^-0.25)") # Table S5 (rho_CH2,i = 68 for animals)
    resistance_water_diffusion <- fixed(0.0028)
    label("Water-layer diffusion resistance, rho_H2O, uptake from water; kappa=0.25 (day*kg^-0.25)") # Table S5 (rho_H2O,j = 2.8e-3)
    k_exchange_water <- fixed(200)
    label("Water absorption-excretion coefficient, gamma0, water breathing; kappa=0.25 (kg^-0.25/day)") # Table S5 (gamma0 = 200 water breathing)
    k_biomass_production <- fixed(0.0006)
    label("Biomass (re)production coefficient, gamma1; kappa=0.25 (kg^-0.25/day)") # Table S5 (gamma1 = 0.0006)
    pow_body_weight_rate <- fixed(0.25)
    label("Allometric rate exponent, kappa (unitless)") # Table S5 (kappa = 0.25)
    sf_temperature_correction <- fixed(1)
    label("Temperature correction factor, qT:c (cold-blooded) (unitless)") # Table S5 (qT:c = 1 for cold-blooded animals)

    addSd <- fixed(0)
    label("Additive residual SD; deterministic model, no residual error reported (ug/g)") # not reported: deterministic model used as calibrated by Hendriks et al.
  })

  model({
    kow <- 10^logKow
    ww <- WT
    f_lipid <- flipid # eq. S12 (f_lipid = lipid / w_w)

    # Substance absorption rate constant kin (eq. S13, L/kg/d)
    kin <- ww^(-pow_body_weight_rate) / (resistance_water_diffusion + resistance_lipid_permeation / kow + 1 / k_exchange_water)

    # Substance excretion rate constant kout (eq. S14, kg/kg/d)
    kout <- 1 / (f_lipid * (kow - 1) + 1) * kin

    # Growth-dilution rate constant kG (eq. S15, 1/d)
    kg <- sf_temperature_correction * k_biomass_production * ww^(-pow_body_weight_rate)

    # Whole-body internal concentration (eq. S16, ug/g). kin*Cw is ug/kg/d;
    # the /1000 converts to ug/g/d. The fish starts clean at exposure onset.
    central(0) <- 0
    d/dt(central) <- (kin / 1000) * conc_water - (kout + kg) * central

    Cc <- central
    Cc ~ add(addSd)
  })
}
