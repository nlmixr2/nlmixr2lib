Rowland_2017_diazinon_fish_1c_pbpk <- function() {
  description <- paste(
    "Preclinical (teleost fish). PBPK/PBTK (1-compartment whole-body",
    "model with gills) of aqueous chemical uptake and elimination from",
    "Rowland et al. (2017), representing the entire fish as a single",
    "well-mixed compartment (central, pmol) exchanging with constant",
    "ambient water exposure (default: 10 uM diazinon, log10 Kow = 3.81)",
    "across the gills with first-order whole-body metabolic elimination.",
    "Physiological parameters (gill ventilation 14.8789577 uL/s, female",
    "mass 1071.7 mg, body density 1 mg/uL, volume-weighted lipid fraction",
    "0.050847 and water fraction 0.628169) are fixed literature values",
    "from Additional file 1 Section 3.3 (p. 16). Deterministic (no fitted",
    "IIV or residual error). Encodes the figure-reproducing tissue:blood",
    "partition coefficient (without the printed +0.72 intercept) and",
    "cl_metabolic (the paper's kmet) in uL/s per the Section 3.3 ODE and Section 6.3 rTK equation;",
    "see the shared vignette for source-trace details and 1,2-dichloroethane",
    "comparison.",
    sep = " "
  )
  reference <- paste(
    "Rowland MA, Perkins EJ, Mayo ML.",
    "Physiological fidelity or model parsimony? The relative performance",
    "of reverse-toxicokinetic modeling approaches.",
    "BMC Syst Biol. 2017;11:35. doi:10.1186/s12918-017-0407-3.",
    "PMID: 28284215; PMCID: PMC5346271.",
    "ODE, parameters, and rTK inversion: Additional file 1 (Supplemental",
    "Information), Section 3.3 (p. 16) and Section 6.3 (p. 28).",
    sep = " "
  )
  vignette <- "Rowland_2017_fish_pbtk"
  paper_specific_parameters <- c(
    "m_body",
    "rho_body",
    "l_body",
    "w_body",
    "log_kow",
    "c_water"
  )

  units <- list(
    time = "s",
    dosing = "none",
    concentration = "umol/L"
  )

  compartmentData <- list(
    central = list(analyte = "diazinon", units = "pmol", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "teleost fish (female zebrafish/fathead minnow reference mass 1071.7 mg)",
    n_subjects = NA_integer_,
    age_range = "adult",
    weight_range = "1071.7 mg female reference mass",
    sex_female_pct = 100,
    disease_state = "healthy teleost fish exposed to constant aqueous chemical concentration",
    dose_range = "10 uM constant ambient water exposure (10.1 uM step perturbation in relaxation study)",
    notes = paste(
      "Deterministic 1-compartment fish PBTK model parameterized in",
      "Additional file 1 Section 3.3 (p. 16) with gill ventilation rate",
      "Fgill = 14.8789577 uL/s (matching the 6C allometric gill flow at",
      "m = 1071.7 mg), female mass mt = 1071.7 mg, whole-body lipid",
      "fraction LCt = 0.050847, and whole-body water fraction WCt = 0.628169.",
      "No experimental PK subjects were fitted.",
      sep = " "
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Whole-body fish physiological parameters (Additional file 1
    # Sec. 3.3 Table p. 16; density rho = 1 mg/uL from Sec. 3.1 p. 10).
    # -----------------------------------------------------------------
    q_gill <- fixed(14.8789577)
    label("Volumetric water flow rate through gills Fgill (uL/s)") # Supplement Sec. 3.3 Table p. 16: Fgill = 14.8789577 uL/s
    m_body <- fixed(1071.7)
    label("Total fish body mass mt (mg)") # Supplement Sec. 3.3 Table p. 16: mt = 1071.7 mg
    rho_body <- fixed(1)
    label("Average fish body density rho (mg/uL)") # Supplement Sec. 3.1 p. 10: rho = 1 mg/uL
    l_body <- fixed(0.050847)
    label("Whole-body lipid content LCt (fraction)") # Supplement Sec. 3.3 Table p. 16: LCt = 0.050847
    w_body <- fixed(0.628169)
    label("Whole-body water content WCt (fraction)") # Supplement Sec. 3.3 Table p. 16: WCt = 0.628169

    # -----------------------------------------------------------------
    # Chemical-specific and exposure parameters (Additional file 1
    # Sec. 3.1 p. 12 and Sec. 3.3 Table p. 16).
    # Note: Sec. 3.3 Table p. 16 prints kmet = 2.679e-6 (unit misprinted
    # as s^-1; Sec. 3.3 ODE and Sec. 6.3 rTK require uL/s). Numerically
    # 2.679e-6 matches 1,2-dichloroethane (9 hr^-1 kg^-1 * 1.0717e-3 kg /
    # 3600), whereas diazinon 0.25 hr^-1 / 3600 = 6.944444e-5 uL/s; both
    # are < 2e-5 of Fgill*Pt/Pbw and give identical 1C trajectories to >5
    # significant figures.
    # -----------------------------------------------------------------
    log_kow <- fixed(3.81)
    label("Base-10 log octanol-water partition coefficient log10(Kow) (unitless)") # Supplement Sec. 3.1 p. 12: diazinon log10 Kow = 3.81
    cl_metabolic <- fixed(2.679e-6)
    label("Whole-body metabolic clearance parameter kmet (uL/s)") # Supplement Sec. 3.3 Table p. 16: kmet = 2.679e-6; ODE and Sec. 6.3 require uL/s
    c_water <- fixed(10)
    label("Constant ambient water exposure concentration CH2O (umol/L)") # Supplement Sec. 3.1 p. 12: CH2O = 10 uM
  })

  model({
    # =================================================================
    # Derived body volume (uL) and partition ratios (Additional file 1
    # Sec. 3.1 p. 12 and Sec. 3.3 p. 16).
    # =================================================================
    v_body <- m_body / rho_body
    pbw <- 10^(0.78 * log_kow - 0.82)
    kp_body <- w_body + 10^(0.74 * log_kow + log10(l_body))

    # =================================================================
    # Whole-body concentration (pmol / uL = umol/L = uM) and ODE
    # (pmol/s; dividing by v_body yields Additional file 1 Sec. 3.3 Eq.).
    # =================================================================
    Cc <- central / v_body
    c_body <- Cc

    d/dt(central) <- q_gill * c_water -
      (q_gill / pbw) * Cc -
      (cl_metabolic / kp_body) * Cc

    # Deterministic PBTK model: no fitted IIV or residual-error model.
  })
}
