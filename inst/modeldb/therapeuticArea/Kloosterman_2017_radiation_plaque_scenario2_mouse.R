Kloosterman_2017_radiation_plaque_scenario2_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, ApoE-/-). QSP biophysical model of radiation-promoted",
    "atherosclerotic plaque development in the carotid artery (Kloosterman 2017),",
    "parameter set of Scenario 2 (Table 1; feedback constant epsilon = 1e-5,",
    "influx of macrophage capacity driven mainly by the endothelial response to modified LDL). Two consecutive processes on",
    "one clock (age, days): (a) plaque initiation as a non-homogeneous Poisson",
    "process whose rate lambda(t) = lambda0 * (1 + alpha * D) during the 14 days",
    "after a single irradiation of D Gy and lambda0 otherwise (Eq. 2);",
    "plaque_count integrates lambda(t) and is the expected number of plaques",
    "initiated by age t (Eq. 1); (b) deterministic, dose-independent growth of",
    "one plaque after its initiation (Eqs. 3-5, after Ougrinovskaia 2010):",
    "modified LDL in the intima (ldl_mod), monocyte-derived macrophage capacity",
    "(macrophage_capacity) and internalised lipid (lipid_internalized), with",
    "plaque volume V = kappa * n. Irradiation is a bolus of D Gy into",
    "`radiation` at the irradiation age; the growth of a representative plaque",
    "starts when `plaque_onset` receives a unit bolus at its initiation age.",
    "Deterministic: no between-animal variability or residual error was",
    "modelled (the fit maximised the Poisson-process likelihood, Eq. 6).",
    "Sibling parameter set: Kloosterman_2017_radiation_plaque_scenario1_mouse.",
    sep = " "
  )
  reference <- paste(
    "Kloosterman A, van Dillen T, Bijwaard H, Heeneman S, Hoving S, Stewart FA,",
    "Dekkers F. How radiation influences atherosclerotic plaque development: a",
    "biophysical approach in ApoE-/- mice. Radiat Environ Biophys.",
    "2017;56(4):423-431. doi:10.1007/s00411-017-0709-2. PMID: 28866809;",
    "PMCID: PMC5655690.",
    sep = " "
  )
  vignette <- "Kloosterman_2017_radiation_plaque"

  units <- list(
    time = "day",
    dosing = paste(
      "Gy (single X-ray dose to the carotid arteries, bolus into `radiation`",
      "at the irradiation age) and a unit bolus into `plaque_onset` at the",
      "initiation age of the representative plaque"
    ),
    concentration = "M (mol/L) for ldl_mod, macrophage_capacity and lipid_internalized; mm^3 for plaque_vol"
  )

  # The states are the paper's own quantities: the delivered radiation dose
  # and the time since it (which open the 14-day window of Eq. 2), the
  # integrated initiation rate (Eq. 1), a switch that starts the growth of a
  # plaque, and the three growth concentrations l, m and n of Eqs. 3-5.
  # None is a registered canonical compartment.
  paper_specific_compartments <- c(
    "radiation",
    "time_since_irradiation",
    "plaque_count",
    "plaque_onset",
    "ldl_mod",
    "macrophage_capacity",
    "lipid_internalized"
  )
  paper_specific_parameters <- c(
    "dur_radiation_effect",
    "influx_ldl_mod",
    "uptake_sat",
    "feedback_tcell",
    "lkuptake_ldl_mod",
    "lkrecruit_macrophage_cytokine",
    "lkrecruit_ldl",
    "lratio_v_plaque_lipid"
  )

  dosing <- c("radiation", "plaque_onset")

  compartmentData <- list(
    radiation = list(
      analyte = "delivered single X-ray dose to the carotid arteries (held constant after the bolus)",
      units = "Gy",
      specimen = "tissue",
      verified = TRUE
    ),
    time_since_irradiation = list(
      analyte = "time elapsed since irradiation (accumulates only once radiation > 0)",
      units = "day",
      specimen = "tissue",
      verified = TRUE
    ),
    plaque_count = list(
      analyte = "expected number of plaques initiated per mouse since birth, Lambda(0, t) (Eq. 1)",
      units = "plaques",
      specimen = "tissue",
      verified = TRUE
    ),
    plaque_onset = list(
      analyte = "growth switch of the representative plaque (0 before its initiation, 1 after)",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    ldl_mod = list(
      analyte = "modified LDL particle concentration in the intima, l(s)",
      units = "M",
      specimen = "tissue",
      verified = TRUE
    ),
    macrophage_capacity = list(
      analyte = "monocyte-derived macrophage capacity (vacancy for modified LDL in macrophages), m(s)",
      units = "M",
      specimen = "tissue",
      verified = TRUE
    ),
    lipid_internalized = list(
      analyte = "lipid internalised by macrophages, n(s)",
      units = "M",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (ApoE-/-, female)",
    n_subjects = 30L,
    n_studies = 1L,
    sex_female_pct = 100,
    age_range = "Irradiated at 13-14 weeks of age; sacrificed at 42-44 weeks of age for plaque measurement",
    disease_state = "Atherosclerosis-prone ApoE-/- mice on a standard chow diet (3.7% fat); plaques in the carotid arteries",
    dose_range = "Single local X-ray dose to the carotid arteries of 0 (sham), 8 or 14 Gy; 8 to 12 mice per dose group",
    data_source = "Plaque numbers and longitudinal cross-sectional plaque areas from Hoving et al. 2008 (Int J Radiat Oncol Biol Phys 71:848-857); volumes approximated as area^(3/2)",
    notes = paste(
      "Kloosterman 2017 Methods, 'Experimental data and descriptive analysis'.",
      "Mean (SD) plaques per mouse and plaque areas by dose group are shown in",
      "Fig. 1. Parameters were estimated by maximising the likelihood of the",
      "back-calculated initiation times (Eq. 6) with adaptive simulated",
      "annealing; F0, l_th, epsilon and tau were fixed from the literature."
    )
  )

  ini({
    # Plaque initiation (Eq. 2)
    lhaz_base <- log(0.013); label("Baseline plaque-initiation rate lambda0 (1/day)") # Table 1, Scenario 2: lambda0 = 0.013 d^-1
    slope_radiation <- 0.07; label("Radiation dose slope of the initiation rate alpha (1/Gy)") # Table 1, Scenario 2: alpha = 0.07 Gy^-1
    dur_radiation_effect <- fixed(14); label("Duration of elevated initiation rate after irradiation tau (day)") # Table 1 fixed parameter tau = 14 d; Methods 'Plaque initiation' (Tribble et al. 1999)

    # Plaque growth (Eqs. 3-5); F0 and Fm are printed per second, rho1 and rho2 per day
    influx_ldl_mod <- fixed(4e-13); label("Influx of modified LDL into the intima F0 (M/s)") # Table 1 fixed parameter F0 = 4e-13 M s^-1 (Methods: 3.84e-5 uM/s reduced 100-fold)
    uptake_sat <- fixed(3e-4); label("Uptake threshold of modified LDL by macrophages l_th (M)") # Table 1 fixed parameter l_th = 3e-4 M (0.3 mM, concentration of pure LDL)
    feedback_tcell <- fixed(1e-5); label("T-cell down-regulation feedback constant epsilon (unitless)") # Table 1, Scenario 2: epsilon = 1e-5
    lkuptake_ldl_mod <- log(0.3e-3); label("Modified-LDL uptake parameter rho1 (1/(M*day))") # Table 1, Scenario 2: rho1 = 0.3e-3 M^-1 d^-1
    lkrecruit_macrophage_cytokine <- log(1.9); label("Cytokine response parameter rho2 (1/(M*day))") # Table 1, Scenario 2: rho2 = 1.9 M^-1 d^-1
    lkrecruit_ldl <- log(5.2e-3); label("Modified-LDL-driven macrophage capacity recruitment Fm (1/s)") # Table 1, Scenario 2: Fm = 5.2e-3 s^-1
    lratio_v_plaque_lipid <- log(4.0); label("Plaque volume per unit internalised lipid kappa (L/M)") # Table 1, Scenario 2: kappa = 4.0 l M^-1
  })

  model({
    haz_base <- exp(lhaz_base)
    kuptake_ldl_mod <- exp(lkuptake_ldl_mod)
    krecruit_macrophage_cytokine <- exp(lkrecruit_macrophage_cytokine)
    krecruit_ldl <- exp(lkrecruit_ldl)
    ratio_v_plaque_lipid <- exp(lratio_v_plaque_lipid)

    # Table 1 prints F0 and Fm per second and rho1, rho2 and lambda0 per day;
    # the model clock is days, so the per-second rates are multiplied by
    # 86400 s/day.
    influx_ldl_mod_d <- influx_ldl_mod * 86400
    recruit_ldl_d <- krecruit_ldl * 86400

    # Plaque initiation, Eq. 2: the rate is elevated by alpha * D for tau days
    # after irradiation with D Gy (Heaviside window H(t - tirr) - H(t - tirr - tau)).
    irradiated <- 0
    if (radiation > 0) {
      irradiated <- 1
    }
    rad_window <- 0
    if (radiation > 0 && time_since_irradiation < dur_radiation_effect) {
      rad_window <- 1
    }
    haz_plaque <- haz_base * (1 + slope_radiation * radiation * rad_window)
    d/dt(radiation) <- 0
    d/dt(time_since_irradiation) <- irradiated
    # Eq. 1: integrated event rate Lambda(0, t), the expected plaque count
    d/dt(plaque_count) <- haz_plaque

    # Plaque growth, Eqs. 3-5, running from the initiation of the plaque
    # (growth time s = age - initiation age).
    d/dt(plaque_onset) <- 0
    growing <- 0
    if (plaque_onset > 0) {
      growing <- 1
    }
    # Uptake function U(l) = l / (1 + l / l_th)
    uptake <- ldl_mod / (1 + ldl_mod / uptake_sat)
    # Response function R(l, m) = 1 / (1 + epsilon (m / l)^2); R -> 1 as
    # m / l -> 0, its limit at the initiation of a plaque where l = m = 0.
    resp <- 1
    if (ldl_mod > 0) {
      resp <- 1 / (1 + feedback_tcell * (macrophage_capacity / ldl_mod)^2)
    }
    flux_uptake <- kuptake_ldl_mod * uptake * macrophage_capacity
    d/dt(ldl_mod) <- growing * (influx_ldl_mod_d - flux_uptake)
    d/dt(macrophage_capacity) <- growing * (recruit_ldl_d * ldl_mod + krecruit_macrophage_cytokine * resp * ldl_mod * macrophage_capacity - flux_uptake)
    d/dt(lipid_internalized) <- growing * flux_uptake

    # V(s) = kappa * n(s) in litres; 1 L = 1e6 mm^3 (Fig. 3 plots V in mm^3)
    plaque_vol <- ratio_v_plaque_lipid * lipid_internalized * 1e6
  })
}
