Stadnicka_2012_organicChemicals_pbtk_fatheadMinnow <- function() {
  description <- paste(
    "Ecotoxicology (fathead minnow, Pimephales promelas). Physiologically",
    "based toxicokinetic (PBTK) model for a generic organic chemical taken up",
    "across the gill from water, based on Nichols et al. 1990/1991 and refined",
    "by Stadnicka et al. 2012 with an improved treatment of lipids. Four",
    "flow-limited tissue compartments (fat, liver, richly perfused and poorly",
    "perfused / white muscle) hold the chemical amount; the fathead minnow",
    "model has no kidney compartment (unlike the rainbow trout version),",
    "because data to characterise the minnow kidney were lacking. Blood is",
    "treated at quasi-steady state, so the arterial and venous concentrations",
    "are algebraic (gill exchange limited by the smaller of the effective",
    "respiratory volume Qw and the perfusion*partition product Qc*Pbw). Blood",
    "leaving the richly perfused tissue drains through the liver. Tissue:blood",
    "partition coefficients are computed from logKow and tissue lipid / water",
    "content; cardiac output and oxygen consumption are driven by water",
    "temperature. The improved lipid treatment fixes the lipid content of lean",
    "tissue and adjusts the fat-compartment volume to hit the whole-body lipid",
    "fraction (eqs. S21, S22). The chemical is defined entirely by logKow, so",
    "one model serves every chemical. Deterministic structure with no",
    "between-animal variability or residual error."
  )
  reference <- paste(
    "Stadnicka J, Schirmer K, Ashauer R. Predicting concentrations of organic",
    "chemicals in fish by using toxicokinetic models. Environ Sci Technol.",
    "2012;46(6):3273-3280. doi:10.1021/es2043728. PBTK model based on",
    "Nichols JW, McKim JM, Andersen ME, et al. A physiologically based",
    "toxicokinetic model for the uptake and disposition of waterborne organic",
    "chemicals in fish. Toxicol Appl Pharmacol. 1990;106:433-447; minnow",
    "parameters from Lien et al. 1994 Environ Toxicol Chem 13(7):1195-1205.",
    "Equations S17-S32 and S35 and parameters (fathead minnow column) from the",
    "Stadnicka 2012 Supporting Information Table S6.",
    sep = " "
  )
  vignette <- "Stadnicka_2012_fish_toxicokinetics"

  # Time in hours: cardiac output and blood flows are in L/h. Constant
  # waterborne exposure (no discrete dose); all tissue amounts start at 0.
  paper_specific_parameters <- c(
    "conc_dissolved_oxygen_water",
    "conc_water",
    "flipid",
    "logKow",
    "coef_oxygen_consumption",
    "pow_oxygen_consumption_body_weight",
    "pow_oxygen_consumption_temperature"
  )
  units <- list(
    time = "h",
    dosing = "none (constant waterborne exposure via the Cw input)",
    concentration = "ug/g"
  )
  dosing <- character(0)

  paper_specific_compartments <- c(
    "a_fat",
    "a_liver",
    "a_rapidly_perfused",
    "a_slowly_perfused"
  )

  compartmentData <- list(
    a_fat = list(analyte = "generic organic chemical", units = "ug", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "generic organic chemical", units = "ug", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "generic organic chemical", units = "ug", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "generic organic chemical", units = "ug", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body wet weight of the fish",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      default_value = 0.00018,
      notes = paste(
        "Every tissue volume is a fixed fraction of body weight; cardiac",
        "output scales as (1000*WT/500)^-0.1 * WT^0.75, oxygen consumption as",
        "WT^m and the effective respiratory volume as WT^0.75. Body weight",
        "therefore affects the uptake kinetics (time to steady state) but not",
        "the steady-state whole-body concentration. reference_value 0.00018 kg",
        "is the fathead-minnow sensitivity-analysis value (Stadnicka 2012",
        "Figure 4)."
      ),
      source_name = "w_w"
    ),
    BODYTEMP = list(
      description = "Water temperature, taken as the body temperature of the heterothermic fish",
      units = "degC",
      type = "continuous",
      reference_category = NULL,
      default_value = 24.8,
      notes = paste(
        "Drives cardiac output Qc = (0.23*T - 0.78) * (1000*WT/500)^-0.1 *",
        "WT^0.75 (eq. S17) and the oxygen consumption rate VO2 (eq. S18). The",
        "S18 constants K, n, m are the T > 10 degC values, so the model",
        "applies above 10 degC. reference_value 24.8 degC is the",
        "fathead-minnow sensitivity-analysis value (Stadnicka 2012 Figure 4)."
      ),
      source_name = "T"
    )
  )

  population <- list(
    species = "fathead minnow (Pimephales promelas)",
    n_subjects = NA_integer_,
    n_studies = 16L,
    disease_state = "none (waterborne bioconcentration experiments)",
    dose_range = "Constant waterborne exposure 0.003-1100 ug/L (Stadnicka 2012 SI Table S3)",
    regions = "literature and TOXRES database data; model developed at Eawag, Switzerland",
    weight_range = "0.000057-0.000679 kg across the source studies",
    logkow_range = "1.46-6.5 (24 organic chemicals, 68 chemical-concentration combinations)",
    water_temperature_range = "20-25.7 degC",
    notes = paste(
      "No new animal experiment. A four-compartment PBTK model (no kidney) was",
      "created for the fathead minnow because data to characterise the minnow",
      "kidney were lacking. Physiological parameters are from Bertelsen et al.",
      "1998 (tissue lipid and water contents, Table S6) and Lien et al. 1994",
      "(volumes and flows); the improved lipid treatment follows eqs. S21-S22.",
      "Validated against measured internal concentrations of 24 chemicals. The",
      "richly perfused tissue is assigned the liver's lipid and water content",
      "because the paper sets its partition coefficient equal to the liver's",
      "(eq. S27, Pr = Pl); Table S6 lists no separate richly-perfused",
      "composition."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Chemical and environmental inputs. Defaults are the Stadnicka 2012
    # Figure 4 (fathead minnow) values.
    # ---------------------------------------------------------------
    logKow <- fixed(4.4)
    label("log10 octanol-water partition coefficient of the chemical (unitless)") # Figure 4 sensitivity-analysis value (log KOW = 4.4)
    conc_water <- fixed(100)
    label("Chemical concentration in inspired water, Cw; constant exposure (ug/L)") # Figure 4 ('chemical concentration in inspired water: 100 ug/L')
    conc_dissolved_oxygen_water <- fixed(7.4)
    label("Dissolved oxygen concentration in water, Cox (mg/L)") # SI Table S3 typical fathead-minnow value
    flipid <- fixed(0.05)
    label("Lipid content of fish, whole-body lipid fraction (fraction)") # Figure 4 ('lipid fraction of body weight: 0.05 for fathead minnow')

    # ---------------------------------------------------------------
    # Oxygen-consumption allometry constants (eq. S18), for T > 10 degC
    # (Stadnicka 2012 SI Table S6, Soderberg 1994).
    # ---------------------------------------------------------------
    coef_oxygen_consumption <- fixed(3.05e-4)
    label("Oxygen-consumption constant K in eq. S18 (T > 10 degC) (unitless)") # Table S6 (K = 3.05e-4 for T > 10 degC)
    pow_oxygen_consumption_temperature <- fixed(1.855)
    label("Oxygen-consumption exponent n in eq. S18 (T > 10 degC) (unitless)") # Table S6 (n = 1.855 for T > 10 degC)
    pow_oxygen_consumption_body_weight <- fixed(-0.138)
    label("Oxygen-consumption exponent m in eq. S18 (T > 10 degC) (unitless)") # Table S6 (m = -0.138 for T > 10 degC)

    addSd <- fixed(0)
    label("Additive residual SD; deterministic model, no residual error reported (ug/g)") # not reported: deterministic PBTK model
  })

  model({
    kow <- 10^logKow
    ww <- WT
    temp <- BODYTEMP

    # ---------------------------------------------------------------
    # Blood flows and respiration (Table S6, eqs. S17-S19).
    # ---------------------------------------------------------------
    qc <- (0.23 * temp - 0.78) * (1000 * ww / 500)^(-0.1) * ww^0.75 # eq. S17 (L/h)
    vo2 <- coef_oxygen_consumption * (32 + temp * 9 / 5)^pow_oxygen_consumption_temperature * (ww / 0.4536)^pow_oxygen_consumption_body_weight * 10000 / 24 # eq. S18 (mg O2/h)
    qw <- vo2 / (conc_dissolved_oxygen_water - 0.2 * conc_dissolved_oxygen_water) * ww^0.75 # eq. S19 (L/h)

    # Blood flows as fractions of cardiac output (Table S6, fathead minnow)
    ql <- 0.024 * qc # liver
    qf <- 0.010 * qc # fat
    qm <- 0.440 * qc # poorly perfused (mainly white muscle)
    qr <- 0.526 * qc # richly perfused

    # ---------------------------------------------------------------
    # Tissue lipid (a*) and water (g*) contents, fraction of body weight
    # (Table S6, fathead minnow, from Bertelsen et al. 1998). The richly
    # perfused tissue is given the liver's composition (ar = al, gr = gl)
    # because eq. S27 sets its partition coefficient equal to the liver's.
    # ---------------------------------------------------------------
    ab <- 0.019 # lipid, blood
    af <- 1.010 # lipid, fat
    al <- 0.074 # lipid, liver
    am <- 0.025 # lipid, muscle
    gb <- 0.876 # water, blood
    gf <- 0.016 # water, fat
    gl <- 0.766 # water, liver
    gm <- 0.806 # water, muscle
    ar <- al # richly perfused takes liver lipid content (eq. S27, Pr = Pl)
    gr <- gl # richly perfused takes liver water content (eq. S27)

    # ---------------------------------------------------------------
    # Tissue volumes (L). Fixed fractions of body weight for liver and richly
    # perfused; fat and poorly perfused from the improved lipid treatment
    # (eqs. S21, S22, S24).
    # ---------------------------------------------------------------
    vl <- 0.018 * ww # Table S6 (V_l = 0.018 * w_w)
    vr <- 0.072 * ww # Table S6 (V_r = 0.072 * w_w)
    # Lipid content of lean tissue (eq. S21); the poorly perfused volume in
    # this calculation is 0.888*w_w (SI note after eq. S19).
    vm_lean <- 0.888 * ww
    lipid_lean <- (vl * al + vr * ar + vm_lean * am) / (vl + vr + vm_lean)
    # Fat-compartment volume adjusted to hit the whole-body lipid fraction
    # (eq. S22), then poorly perfused volume as the remainder (eq. S24).
    vf <- ww * (flipid - lipid_lean) / (af - lipid_lean)
    vm <- ww - (vl + vf + vr)

    # ---------------------------------------------------------------
    # Partition coefficients (eqs. S25-S27).
    # ---------------------------------------------------------------
    pbw <- 10^(0.72 * logKow + 1.04 * log10(ab) + 0.86) + gb # eq. S25
    pl <- (10^(0.72 * logKow + 1.04 * log10(al) + 0.86) + gl) / pbw # eq. S26 (liver)
    pf <- (10^(0.72 * logKow + 1.04 * log10(af) + 0.86) + gf) / pbw # eq. S26 (fat)
    pm <- (10^(0.72 * logKow + 1.04 * log10(am) + 0.86) + gm) / pbw # eq. S26 (muscle)
    pr <- pl # eq. S27 (richly perfused:blood = liver:blood)

    # ---------------------------------------------------------------
    # Blood concentrations at quasi-steady state (ug/L). Venous blood collects
    # the tissue outflows (eq. S35): all of muscle returns directly, and richly
    # perfused drains through the liver. Arterial blood (eq. S33) adds the gill
    # uptake, limited by min(Qw, Qc*Pbw).
    # ---------------------------------------------------------------
    cven <- (qf * a_fat / (vf * pf) +
      qm * a_slowly_perfused / (vm * pm) +
      (qr + ql) * a_liver / (vl * pl)) / qc
    cart <- min(qw, qc * pbw) * (conc_water - cven / pbw) / qc + cven

    # ---------------------------------------------------------------
    # Tissue amount ODEs (ug/h). Fat, richly and poorly perfused are standard
    # flow-limited compartments (eq. S28); the liver (eq. S29) receives richly
    # perfused outflow plus arterial inflow.
    # ---------------------------------------------------------------
    d/dt(a_fat) <- qf * (cart - a_fat / (vf * pf))
    d/dt(a_rapidly_perfused) <- qr * (cart - a_rapidly_perfused / (vr * pr))
    d/dt(a_slowly_perfused) <- qm * (cart - a_slowly_perfused / (vm * pm))
    d/dt(a_liver) <- qr * a_rapidly_perfused / (vr * pr) + ql * cart -
      (qr + ql) * a_liver / (vl * pl)

    # Whole-body internal concentration (eq. S32, ug/g)
    Cint <- (a_fat + a_slowly_perfused + a_rapidly_perfused + a_liver) /
      (1000 * ww)
    Cc <- Cint
    Cc ~ add(addSd)
  })
}
