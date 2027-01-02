Stadnicka_2012_organicChemicals_pbtk_rainbowTrout <- function() {
  description <- paste(
    "Ecotoxicology (rainbow trout, Oncorhynchus mykiss). Physiologically",
    "based toxicokinetic (PBTK) model for a generic organic chemical taken up",
    "across the gill from water, based on Nichols et al. 1990/1991 and refined",
    "by Stadnicka et al. 2012 with an improved treatment of lipids. Five",
    "flow-limited tissue compartments (fat, liver, kidney, richly perfused and",
    "poorly perfused / white muscle) hold the chemical amount; blood is treated",
    "at quasi-steady state, so the arterial and venous concentrations are",
    "algebraic (gill exchange limited by the smaller of the effective",
    "respiratory volume Qw and the perfusion*partition product Qc*Pbw). Blood",
    "leaving the richly perfused tissue drains through the liver and 60% of the",
    "blood leaving the poorly perfused tissue drains through the kidney. Tissue",
    ":blood partition coefficients are computed from logKow and tissue lipid /",
    "water content; cardiac output and oxygen consumption are driven by water",
    "temperature. The improved lipid treatment fixes the lipid content of lean",
    "tissue and adjusts the fat-compartment volume to hit the whole-body lipid",
    "fraction (eqs. S20, S22). The chemical is defined entirely by logKow, so",
    "one model serves every chemical. Deterministic structure with no",
    "between-animal variability or residual error."
  )
  reference <- paste(
    "Stadnicka J, Schirmer K, Ashauer R. Predicting concentrations of organic",
    "chemicals in fish by using toxicokinetic models. Environ Sci Technol.",
    "2012;46(6):3273-3280. doi:10.1021/es2043728. PBTK model based on",
    "Nichols JW, McKim JM, Andersen ME, et al. A physiologically based",
    "toxicokinetic model for the uptake and disposition of waterborne organic",
    "chemicals in fish. Toxicol Appl Pharmacol. 1990;106:433-447; and Nichols",
    "et al. 1991 Toxicol Appl Pharmacol 110:374-389. Equations S17-S34 and",
    "parameters (rainbow trout column) from the Stadnicka 2012 Supporting",
    "Information Table S6.",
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

  # Flow-limited tissue amount states (ug). Blood is algebraic (quasi-steady
  # state), so it is not an ODE state.
  paper_specific_compartments <- c(
    "a_fat",
    "a_liver",
    "a_kidney",
    "a_rapidly_perfused",
    "a_slowly_perfused"
  )

  compartmentData <- list(
    a_fat = list(analyte = "generic organic chemical", units = "ug", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "generic organic chemical", units = "ug", specimen = "tissue", verified = TRUE),
    a_kidney = list(analyte = "generic organic chemical", units = "ug", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "generic organic chemical", units = "ug", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "generic organic chemical", units = "ug", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body wet weight of the fish",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      default_value = 0.13,
      notes = paste(
        "Every tissue volume is a fixed fraction of body weight; cardiac",
        "output scales as (1000*WT/500)^-0.1 * WT^0.75, oxygen consumption as",
        "WT^m and the effective respiratory volume as WT^0.75. Body weight",
        "therefore affects the uptake kinetics (time to steady state) but not",
        "the steady-state whole-body concentration. reference_value 0.13 kg",
        "is the rainbow-trout sensitivity-analysis value (Stadnicka 2012",
        "Figure 4)."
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
        "Drives cardiac output Qc = (0.23*T - 0.78) * (1000*WT/500)^-0.1 *",
        "WT^0.75 (eq. S17), which is zero at about 3.4 degC, and the oxygen",
        "consumption rate VO2 (eq. S18). The S18 constants K, n, m are the",
        "T > 10 degC values, so the model applies above 10 degC.",
        "reference_value 12.8 degC is the rainbow-trout sensitivity-analysis",
        "value (Stadnicka 2012 Figure 4)."
      ),
      source_name = "T"
    )
  )

  population <- list(
    species = "rainbow trout (Oncorhynchus mykiss)",
    n_subjects = NA_integer_,
    n_studies = 7L,
    disease_state = "none (waterborne bioconcentration experiments)",
    dose_range = "Constant waterborne exposure 0.000038-26185 ug/L (Stadnicka 2012 SI Table S2)",
    regions = "literature and TOXRES database data; model developed at Eawag, Switzerland",
    weight_range = "0.00038-0.767 kg across the source studies",
    logkow_range = "1.67-6.8 (23 organic chemicals, 39 chemical-concentration combinations)",
    water_temperature_range = "11-15 degC",
    notes = paste(
      "No new animal experiment. The PBTK model is based on the Nichols fish",
      "model and is used by Stadnicka 2012 with physiological parameters from",
      "Bertelsen et al. 1998 (tissue lipid and water contents, Table S6) and",
      "an improved lipid treatment (eqs. S20-S22). Validated against measured",
      "internal concentrations of 23 chemicals in rainbow trout. The richly",
      "perfused tissue is assigned the liver's lipid and water content because",
      "the paper sets its partition coefficient equal to the liver's",
      "(eq. S27, Pr = Pl); Table S6 lists no separate richly-perfused",
      "composition."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Chemical and environmental inputs. logKow is log10 of the octanol-water
    # partition coefficient; Cw the constant waterborne concentration; Cox the
    # dissolved oxygen concentration; flipid the whole-body lipid fraction.
    # Defaults are the Stadnicka 2012 Figure 4 (rainbow trout) values.
    # ---------------------------------------------------------------
    logKow <- fixed(4.4)
    label("log10 octanol-water partition coefficient of the chemical (unitless)") # Figure 4 sensitivity-analysis value (log KOW = 4.4)
    conc_water <- fixed(100)
    label("Chemical concentration in inspired water, Cw; constant exposure (ug/L)") # Figure 4 ('chemical concentration in inspired water: 100 ug/L')
    conc_dissolved_oxygen_water <- fixed(8.87)
    label("Dissolved oxygen concentration in water, Cox (mg/L)") # SI Table S2 typical rainbow-trout value
    flipid <- fixed(0.12)
    label("Lipid content of fish, whole-body lipid fraction (fraction)") # Figure 4 ('lipid fraction of body weight: 0.12 for rainbow trout')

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
    # Blood flows and respiration (Stadnicka 2012 SI Table S6, eqs. S17-S19).
    # ---------------------------------------------------------------
    # Cardiac output (eq. S17, L/h)
    qc <- (0.23 * temp - 0.78) * (1000 * ww / 500)^(-0.1) * ww^0.75
    # Oxygen consumption rate for 1 kg fish (eq. S18, mg O2/h)
    vo2 <- coef_oxygen_consumption * (32 + temp * 9 / 5)^pow_oxygen_consumption_temperature * (ww / 0.4536)^pow_oxygen_consumption_body_weight * 10000 / 24
    # Effective respiratory volume (eq. S19, L/h)
    qw <- vo2 / (conc_dissolved_oxygen_water - 0.2 * conc_dissolved_oxygen_water) * ww^0.75

    # Blood flows as fractions of cardiac output (Table S6, rainbow trout)
    ql <- 0.029 * qc # liver
    qf <- 0.085 * qc # fat
    qm <- 0.600 * qc # poorly perfused (mainly white muscle)
    qr <- 0.230 * qc # richly perfused
    qk <- 0.056 * qc # kidney

    # ---------------------------------------------------------------
    # Tissue lipid (a*) and water (g*) contents, fraction of body weight
    # (Table S6, rainbow trout, from Bertelsen et al. 1998). The richly
    # perfused tissue is given the liver's composition (ar = al, gr = gl)
    # because eq. S27 sets its partition coefficient equal to the liver's.
    # ---------------------------------------------------------------
    ab <- 0.014 # lipid, blood
    af <- 0.942 # lipid, fat
    ak <- 0.052 # lipid, kidney
    al <- 0.045 # lipid, liver
    am <- 0.030 # lipid, muscle
    gb <- 0.839 # water, blood
    gf <- 0.050 # water, fat
    gk <- 0.789 # water, kidney
    gl <- 0.746 # water, liver
    gm <- 0.769 # water, muscle
    ar <- al # richly perfused takes liver lipid content (eq. S27, Pr = Pl)
    gr <- gl # richly perfused takes liver water content (eq. S27)

    # ---------------------------------------------------------------
    # Tissue volumes (L). Fixed fractions of body weight for liver, richly
    # perfused and kidney; fat and poorly perfused from the improved lipid
    # treatment (eqs. S20, S22, S23).
    # ---------------------------------------------------------------
    vl <- 0.012 * ww # Table S6 (V_l = 0.012 * w_w)
    vr <- 0.063 * ww # Table S6 (V_r = 0.063 * w_w)
    vk <- 0.009 * ww # Table S6 (V_k = 0.009 * w_w)
    # Lipid content of lean tissue (eq. S20); the poorly perfused volume in
    # this calculation is 0.818*w_w (SI note after eq. S19).
    vm_lean <- 0.818 * ww
    lipid_lean <- (vl * al + vr * ar + vm_lean * am + vk * ak) /
      (vl + vr + vm_lean + vk)
    # Fat-compartment volume adjusted to hit the whole-body lipid fraction
    # (eq. S22), then poorly perfused volume as the remainder (eq. S23).
    vf <- ww * (flipid - lipid_lean) / (af - lipid_lean)
    vm <- ww - (vl + vf + vk + vr)

    # ---------------------------------------------------------------
    # Partition coefficients (eqs. S25-S27). log10 of the lipid content enters
    # the exponent; blood:water Pbw, then tissue:blood Pi = tissue:water/Pbw.
    # ---------------------------------------------------------------
    pbw <- 10^(0.72 * logKow + 1.04 * log10(ab) + 0.86) + gb # eq. S25
    pl <- (10^(0.72 * logKow + 1.04 * log10(al) + 0.86) + gl) / pbw # eq. S26 (liver)
    pf <- (10^(0.72 * logKow + 1.04 * log10(af) + 0.86) + gf) / pbw # eq. S26 (fat)
    pm <- (10^(0.72 * logKow + 1.04 * log10(am) + 0.86) + gm) / pbw # eq. S26 (muscle)
    pk <- (10^(0.72 * logKow + 1.04 * log10(ak) + 0.86) + gk) / pbw # eq. S26 (kidney)
    pr <- pl # eq. S27 (richly perfused:blood = liver:blood)

    # ---------------------------------------------------------------
    # Blood concentrations at quasi-steady state (ug/L). Venous blood collects
    # the tissue outflows (eq. S34): 40% of muscle returns directly, 60% of
    # muscle plus arterial kidney inflow leaves the kidney, and richly
    # perfused drains through the liver. Arterial blood (eq. S33) adds the
    # gill uptake, limited by min(Qw, Qc*Pbw).
    # ---------------------------------------------------------------
    cven <- (qf * a_fat / (vf * pf) +
      0.4 * qm * a_slowly_perfused / (vm * pm) +
      (0.6 * qm + qk) * a_kidney / (vk * pk) +
      (qr + ql) * a_liver / (vl * pl)) / qc
    cart <- min(qw, qc * pbw) * (conc_water - cven / pbw) / qc + cven

    # ---------------------------------------------------------------
    # Tissue amount ODEs (ug/h). Fat, richly and poorly perfused are standard
    # flow-limited compartments (eq. S28). The liver (eq. S29) receives richly
    # perfused outflow plus arterial inflow; the kidney (eq. S30) receives 60%
    # of muscle outflow plus arterial inflow.
    # ---------------------------------------------------------------
    d/dt(a_fat) <- qf * (cart - a_fat / (vf * pf))
    d/dt(a_rapidly_perfused) <- qr * (cart - a_rapidly_perfused / (vr * pr))
    d/dt(a_slowly_perfused) <- qm * (cart - a_slowly_perfused / (vm * pm))
    d/dt(a_liver) <- qr * a_rapidly_perfused / (vr * pr) + ql * cart -
      (qr + ql) * a_liver / (vl * pl)
    d/dt(a_kidney) <- 0.6 * qm * a_slowly_perfused / (vm * pm) + qk * cart -
      (0.6 * qm + qk) * a_kidney / (vk * pk)

    # Whole-body internal concentration (eq. S31, ug/g). 1000*w_w converts kg
    # to g, so ug / g.
    Cint <- (a_fat + a_slowly_perfused + a_rapidly_perfused + a_liver + a_kidney) /
      (1000 * ww)
    Cc <- Cint
    Cc ~ add(addSd)
  })
}
