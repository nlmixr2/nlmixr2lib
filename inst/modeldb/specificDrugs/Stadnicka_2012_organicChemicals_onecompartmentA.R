Stadnicka_2012_organicChemicals_onecompartmentA <- function() {
  description <- paste(
    "Ecotoxicology (fish; rainbow trout, Oncorhynchus mykiss, and fathead",
    "minnow, Pimephales promelas). One-compartment bioconcentration",
    "toxicokinetic model (the 'one-compartment A' model of Arnot and Gobas",
    "2004) for a generic non-ionic organic chemical taken up across the gill",
    "from water, as compared by Stadnicka et al. 2012. dCint/dt =",
    "(kin/1000) * Cw - (kout + kG) * Cint, with the whole-body concentration",
    "Cint (ug/g) driven by a constant waterborne concentration Cw (ug/L).",
    "The aqueous uptake clearance kin and the gill elimination rate kout are",
    "computed from the chemical octanol-water partition coefficient (logKow),",
    "the fish wet weight, dissolved oxygen and water temperature; kout is",
    "kin divided by the fish-water partition coefficient Kbw, which depends",
    "on the lipid, non-lipid-organic-matter and water fractions of the fish.",
    "The chemical is defined entirely by logKow, so one model serves every",
    "chemical and both species. Deterministic structure with no between-animal",
    "variability or residual error; the model is used as calibrated by Arnot",
    "and Gobas, not refitted."
  )
  reference <- paste(
    "Stadnicka J, Schirmer K, Ashauer R. Predicting concentrations of organic",
    "chemicals in fish by using toxicokinetic models. Environ Sci Technol.",
    "2012;46(6):3273-3280. doi:10.1021/es2043728. One-compartment A model from",
    "Arnot JA, Gobas FAPC. A food web bioaccumulation model for organic",
    "chemicals in aquatic ecosystems. Environ Toxicol Chem. 2004;23(10):",
    "2343-2355. Equations S1-S11 and parameters from the Stadnicka 2012",
    "Supporting Information Table S4.",
    sep = " "
  )
  vignette <- "Stadnicka_2012_fish_toxicokinetics"

  # Time in days: kin, kout and kG are all per-day. The exposure is a constant
  # waterborne concentration (no discrete dose), so there is no dosing
  # compartment; central(0) = 0 (clean fish at the start of exposure).
  paper_specific_parameters <- c(
    "conc_dissolved_oxygen_water",
    "conc_water",
    "flipid",
    "logKow",
    "sf_sorption_nonlipid_organic_matter"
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
        "Gill ventilation rate scales as WT^0.65, the aqueous uptake",
        "clearance kin as WT^0.65 / WT and the growth-dilution rate kG as",
        "WT^-0.2, so body weight affects the uptake kinetics (and hence the",
        "time to steady state) but not the steady-state concentration.",
        "reference_value 0.25 kg is a rainbow-trout default (Stadnicka 2012",
        "SI Table S2)."
      ),
      source_name = "w_w"
    ),
    BODYTEMP = list(
      description = "Water temperature, taken as the body temperature of the heterothermic fish",
      units = "degC",
      type = "continuous",
      reference_category = NULL,
      default_value = 12.8,
      notes = paste(
        "Enters only through the growth-dilution rate constant kG (eq. S10),",
        "which Arnot and Gobas give in two forms: kG = 0.0005 * WT^-0.2 for",
        "temperatures around 10 degC and kG = 0.00251 * WT^-0.2 for",
        "temperatures around 25 degC. Here the model switches to the warm",
        "form at BODYTEMP >= 20 degC (rainbow trout ~11-15 degC use the cool",
        "form, fathead minnow ~22-26 degC use the warm form). reference_value",
        "12.8 degC is the rainbow-trout sensitivity-analysis value",
        "(Stadnicka 2012 Figure 4)."
      ),
      source_name = "T"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "generic non-ionic organic chemical",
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
    logkow_range = "1.46-6.8 (23 organic chemicals in rainbow trout, 24 in fathead minnow)",
    water_temperature_range = "11-25.7 degC",
    notes = paste(
      "No new animal experiment. Stadnicka 2012 compared three toxicokinetic",
      "models (this one-compartment A, the one-compartment B of Hendriks 2001",
      "and a PBTK model) against measured internal concentrations of 23",
      "chemicals in rainbow trout and 24 in fathead minnow, taken from the",
      "TOXRES database and the literature. The one-compartment A model was",
      "calibrated by Arnot and Gobas with measured field bioaccumulation",
      "factors; Stadnicka 2012 used it unchanged. Phenol and",
      "2,4,5-trichlorophenol in fathead minnow were excluded from the",
      "statistical evaluation because they were used to calibrate the",
      "one-compartment B model."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Chemical and environmental inputs. These define the scenario; override
    # them to simulate another chemical or exposure. logKow is log10 of the
    # octanol-water partition coefficient; Cw is the constant chemical
    # concentration in water; Cox is the dissolved oxygen concentration.
    # Defaults are the sensitivity-analysis values of Stadnicka 2012 Figure 4
    # (rainbow trout).
    # ---------------------------------------------------------------
    logKow <- fixed(4.4)
    label("log10 octanol-water partition coefficient of the chemical (unitless)") # Figure 4 sensitivity-analysis value (log KOW = 4.4)
    conc_water <- fixed(100)
    label("Chemical concentration in water, Cw; constant exposure (ug/L)") # Figure 4 ('chemical concentration in inspired water: 100 ug/L')
    conc_dissolved_oxygen_water <- fixed(8.87)
    label("Dissolved oxygen concentration in water, Cox (mg/L)") # SI Table S2 typical rainbow-trout value; eq. S5 gives Cox from oxygen saturation S and T
    flipid <- fixed(0.12)
    label("Lipid fraction of fish body weight, f_lipid (fraction)") # Figure 4 ('lipid fraction of body weight: 0.12 for rainbow trout')

    # ---------------------------------------------------------------
    # Model constant (Arnot and Gobas 2004; Stadnicka 2012 SI Table S4).
    # ---------------------------------------------------------------
    sf_sorption_nonlipid_organic_matter <- fixed(0.035)
    label("Sorption capacity of non-lipid organic matter relative to octanol, beta (unitless)") # Table S4 (beta = 0.035; footnote notes later work suggests ~0.05)

    addSd <- fixed(0)
    label("Additive residual SD; deterministic model, no residual error reported (ug/g)") # not reported: deterministic model used as calibrated by Arnot and Gobas
  })

  model({
    # Chemical and fish properties
    kow <- 10^logKow
    ww <- WT

    # Body composition (Stadnicka 2012 SI Table S4 and eqs. S1-S3). Body dry
    # weight is 28% of wet weight; f_lipid is the lipid fraction (input),
    # f_nlom the non-lipid organic matter fraction, f_water the water fraction.
    d_w <- 0.28 * ww # Table S4 (d_w = 28% of w_w)
    f_lipid <- flipid # eq. S1 (f_lipid = lipid / w_w)
    f_nlom <- (d_w - flipid * ww) / ww # eq. S2 (f_NLOM = (d_w - lipid) / w_w)
    f_water <- (ww - d_w) / ww # eq. S3 (f_water = (w_w - d_w) / w_w)

    # Fish-water partition coefficient (eq. S4)
    kbw <- f_lipid * kow + f_nlom * sf_sorption_nonlipid_organic_matter * kow + f_water

    # Gill ventilation rate (eq. S6, L/d). Cox is the dissolved oxygen
    # concentration; eq. S5 derives it from oxygen saturation when needed.
    gv <- 1400 * ww^0.65 / conc_dissolved_oxygen_water

    # Gill chemical uptake efficiency (eq. S7)
    ew <- 1 / (1.85 + 155 / kow)

    # Aqueous uptake clearance rate constant kin (eq. S8, L/kg/d) and gill
    # elimination rate constant kout (eq. S9, kg/kg/d).
    kin <- ew * gv / ww
    kout <- kin / kbw

    # Growth-dilution rate constant (eq. S10, 1/d). Two temperature forms;
    # switch to the warm (25 degC) form at BODYTEMP >= 20 degC.
    kg <- 0.0005 * ww^(-0.2)
    if (BODYTEMP >= 20) {
      kg <- 0.00251 * ww^(-0.2)
    }

    # Whole-body internal concentration (eq. S11, ug/g). kin*Cw is ug/kg/d;
    # the /1000 converts to ug/g/d. The fish starts clean at exposure onset.
    central(0) <- 0
    d/dt(central) <- (kin / 1000) * conc_water - (kout + kg) * central

    Cc <- central
    Cc ~ add(addSd)
  })
}
