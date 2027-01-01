Guo_2025_mucus_spatial_pk <- function() {
  description <- paste(
    "Mechanistic spatial PK (method-of-lines discretised PDE). Diffusion of a",
    "hypothetical intravenously dosed drug across a 500 um layer of cystic",
    "fibrosis airway mucus (Guo 2025). A one-compartment plasma model sets the",
    "free concentration at the blood-mucus interface (instantaneous transfer,",
    "partition 1, no protein binding); within mucus the free drug diffuses by",
    "Fick's second law with a Stokes-Einstein diffusion coefficient computed",
    "from the molecule/particle radius and a mucin-dependent micro-viscosity,",
    "binds reversibly to immobile mucins (kon, koff) and is removed with",
    "muco-ciliary clearance (free and bound alike); the air-mucus interface is",
    "a zero-flux face. The layer is discretised on the authors' 25 um grid",
    "(21 nodes; 19 free and 20 bound drug states). Defaults are the paper's",
    "Table 1 small molecule (r = 1 nm, D = 78.6 um^2/s, t1/2 3 h); the radius,",
    "half-life, mucin, binding and muco-ciliary knobs reproduce the Figure 3-5",
    "sweeps. No inter-individual or residual variability (simulation framework)."
  )
  reference <- paste(
    "Guo Y, Yin J, Yonucu S, Knibbe CAJ, Guo T, van Hasselt JGC. Spatial",
    "Pharmacokinetic and Pharmacodynamic Modeling in Airway Mucus.",
    "Clin Pharmacokinet. 2025;64(12):1869-1883. doi:10.1007/s40262-025-01575-4.",
    "Equations 1-5 and Table 1 of the article, Equation S1 and Table S1 of the",
    "supplement; plasma volume, infusion duration and molecular weight from the",
    "authors' deposited code (https://github.com/vanhasseltlab/spatialPK).",
    sep = " "
  )
  vignette <- "Guo_2025_mucus_spatial_pkpd"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "hypothetical drug", units = "mg", specimen = "plasma", verified = TRUE),
    mucus_slab2_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab3_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab4_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab5_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab6_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab7_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab8_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab9_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab10_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab11_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab12_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab13_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab14_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab15_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab16_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab17_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab18_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab19_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab20_unbound = list(
      analyte = "hypothetical drug (free)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab1_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab2_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab3_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab4_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab5_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab6_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab7_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab8_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab9_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab10_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab11_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab12_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab13_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab14_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab15_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab16_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab17_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab18_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab19_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mucus_slab20_bound = list(
      analyte = "hypothetical drug (mucin-bound)",
      units = "mg/L",
      specimen = "epithelial lining fluid",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "Not applicable (typical adult)",
    weight_range = "Not applicable",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not applicable",
    disease_state = "Cystic fibrosis airway mucus (physiological system parameters from CF sputum and mucus-plug literature)",
    dose_range = "100 mg IV (0.5 h infusion) every 8 h for 72 h; 300 mg/day as q8h, q24h or continuous infusion (Figure 5); 600 mg every 2 weeks for large molecules (Figure 4B)",
    regions = "Not applicable",
    notes = paste(
      "No patients were studied. Hypothetical drugs spanning molecule/particle",
      "radius 1, 5, 20 and 50 nm, plasma half-life 3-24 h (small) or 1-4 weeks",
      "(large), mucin association constant 10-10000 1/M, total mucin 1e-6 to",
      "5e-5 mol/L and muco-ciliary clearance 0-0.36 1/h were simulated against",
      "CF physiological mucus parameters (Table 1, Table S1)."
    )
  )

  paper_specific_parameters <- c("r_hyd", "kboltz", "visc_slope", "visc_int", "thick_mucus", "mucin")

  ini({
    # Plasma PK (Eq. 3). The paper gives the half-life (3 h, Fig. 4 reference)
    # but not the volume; V = 15 L and CL = 0.05775 L/min come from the authors'
    # deposited code (scripts/01 and 02), and reproduce the 3 h half-life.
    lcl <- fixed(log(3.465)); label("Plasma clearance (L/h)") # deposited code CL = 0.05775 L/min x 60; t1/2 = ln(2) x 15 / 3.465 = 3.0 h (Fig. 4 caption reference t1/2 = 3 h)
    lvc <- fixed(log(15)); label("Plasma volume of distribution (L)") # deposited code V1 = 15 L (not printed in the article)

    # Diffusion coefficient (Eq. 2, Eq. S1, Table S1)
    r_hyd <- fixed(1); label("Hydrodynamic radius of the molecule/particle (nm)") # Table 1 title 'small molecule (r = 1 nm)'; Table S1 r = 1, 5, 20, 50 nm
    kboltz <- fixed(1.380649e-23); label("Boltzmann constant (J/K)") # Table S1 kB = 1.380649e-23
    temp_k <- fixed(310); label("Absolute temperature (K)") # Table S1 T = 310
    visc_slope <- fixed(128.87); label("Slope of mucus micro-viscosity on total mucin (Pa*s/(mol/L))") # Eq. S1 mu = 128.87 * Mucin + 0.00176
    visc_int <- fixed(0.00176); label("Intercept of mucus micro-viscosity (Pa*s)") # Eq. S1 mu = 128.87 * Mucin + 0.00176

    # Mucus system and mucin binding (Eqs. 4-5, Table 1)
    thick_mucus <- fixed(500); label("Thickness of the mucus layer (um)") # Table 1 L = 500 um
    mucin <- fixed(2e-5); label("Total mucin concentration in mucus (mol/L)") # Table 1 M = 2E-5 mol/L
    kon <- fixed(100); label("Drug-mucin association rate constant (1/(M*s))") # Table 1 kon = 100 (M*sec)^-1
    koff <- fixed(0.1); label("Drug-mucin dissociation rate constant (1/s)") # Table 1 koff = 0.1 sec^-1
    kel_mcc <- fixed(0.036); label("Muco-ciliary elimination rate constant (1/h)") # Table 1 ke,m = 0.04 h^-1, printed rounded; Fig. 4 caption reference Ke,m = 0.036 h^-1 = Table S1 1e-05 sec^-1
    mw <- fixed(500); label("Molecular weight used to express bound drug in mol/L (g/mol)") # deposited code pde() MW = 500 (not printed in the article)
  })

  model({
    # Plasma PK (Eq. 3; dosed as an IV infusion into central)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc
    d/dt(central) <- -kel * central
    Cc <- central / vc

    # Boundary condition at the blood-mucus interface (x = 0): free mucus
    # concentration equals the plasma concentration (partition 1, fu = 1)
    Cmucus_bc <- Cc

    # Diffusion coefficient: modified Stokes-Einstein equation (Eq. 2) with the
    # mucin-dependent micro-viscosity of Eq. S1; c = 2/3 for r <= 1 nm, else 1.
    # The factor 1e21 converts kB*T/(nm * N*s/m^2) from m^2/s to um^2/s.
    visc <- visc_slope * mucin + visc_int
    c_se <- 1
    if (r_hyd <= 1) {
      c_se <- 2 / 3
    }
    diff_coef <- 1e21 * kboltz * temp_k / (6 * c_se * pi * visc * r_hyd)

    # Method of lines on the authors' 25 um grid: 20 intervals, nodes at
    # x = (n - 1) * dx for n = 1..21. Rates converted to 1/h.
    dx <- thick_mucus / 20
    kdiff <- diff_coef * 3600 / dx^2
    konh <- kon * 3600
    koffh <- koff * 3600

    # Free drug, nodes 2-20 (node 1 = boundary, node 21 = node 20)
    d/dt(mucus_slab2_unbound) <- kdiff * (Cmucus_bc - 2 * mucus_slab2_unbound + mucus_slab3_unbound) - konh * (mucin - mucus_slab2_bound / (1000 * mw)) * mucus_slab2_unbound + koffh * mucus_slab2_bound - kel_mcc * mucus_slab2_unbound
    d/dt(mucus_slab3_unbound) <- kdiff * (mucus_slab2_unbound - 2 * mucus_slab3_unbound + mucus_slab4_unbound) - konh * (mucin - mucus_slab3_bound / (1000 * mw)) * mucus_slab3_unbound + koffh * mucus_slab3_bound - kel_mcc * mucus_slab3_unbound
    d/dt(mucus_slab4_unbound) <- kdiff * (mucus_slab3_unbound - 2 * mucus_slab4_unbound + mucus_slab5_unbound) - konh * (mucin - mucus_slab4_bound / (1000 * mw)) * mucus_slab4_unbound + koffh * mucus_slab4_bound - kel_mcc * mucus_slab4_unbound
    d/dt(mucus_slab5_unbound) <- kdiff * (mucus_slab4_unbound - 2 * mucus_slab5_unbound + mucus_slab6_unbound) - konh * (mucin - mucus_slab5_bound / (1000 * mw)) * mucus_slab5_unbound + koffh * mucus_slab5_bound - kel_mcc * mucus_slab5_unbound
    d/dt(mucus_slab6_unbound) <- kdiff * (mucus_slab5_unbound - 2 * mucus_slab6_unbound + mucus_slab7_unbound) - konh * (mucin - mucus_slab6_bound / (1000 * mw)) * mucus_slab6_unbound + koffh * mucus_slab6_bound - kel_mcc * mucus_slab6_unbound
    d/dt(mucus_slab7_unbound) <- kdiff * (mucus_slab6_unbound - 2 * mucus_slab7_unbound + mucus_slab8_unbound) - konh * (mucin - mucus_slab7_bound / (1000 * mw)) * mucus_slab7_unbound + koffh * mucus_slab7_bound - kel_mcc * mucus_slab7_unbound
    d/dt(mucus_slab8_unbound) <- kdiff * (mucus_slab7_unbound - 2 * mucus_slab8_unbound + mucus_slab9_unbound) - konh * (mucin - mucus_slab8_bound / (1000 * mw)) * mucus_slab8_unbound + koffh * mucus_slab8_bound - kel_mcc * mucus_slab8_unbound
    d/dt(mucus_slab9_unbound) <- kdiff * (mucus_slab8_unbound - 2 * mucus_slab9_unbound + mucus_slab10_unbound) - konh * (mucin - mucus_slab9_bound / (1000 * mw)) * mucus_slab9_unbound + koffh * mucus_slab9_bound - kel_mcc * mucus_slab9_unbound
    d/dt(mucus_slab10_unbound) <- kdiff * (mucus_slab9_unbound - 2 * mucus_slab10_unbound + mucus_slab11_unbound) - konh * (mucin - mucus_slab10_bound / (1000 * mw)) * mucus_slab10_unbound + koffh * mucus_slab10_bound - kel_mcc * mucus_slab10_unbound
    d/dt(mucus_slab11_unbound) <- kdiff * (mucus_slab10_unbound - 2 * mucus_slab11_unbound + mucus_slab12_unbound) - konh * (mucin - mucus_slab11_bound / (1000 * mw)) * mucus_slab11_unbound + koffh * mucus_slab11_bound - kel_mcc * mucus_slab11_unbound
    d/dt(mucus_slab12_unbound) <- kdiff * (mucus_slab11_unbound - 2 * mucus_slab12_unbound + mucus_slab13_unbound) - konh * (mucin - mucus_slab12_bound / (1000 * mw)) * mucus_slab12_unbound + koffh * mucus_slab12_bound - kel_mcc * mucus_slab12_unbound
    d/dt(mucus_slab13_unbound) <- kdiff * (mucus_slab12_unbound - 2 * mucus_slab13_unbound + mucus_slab14_unbound) - konh * (mucin - mucus_slab13_bound / (1000 * mw)) * mucus_slab13_unbound + koffh * mucus_slab13_bound - kel_mcc * mucus_slab13_unbound
    d/dt(mucus_slab14_unbound) <- kdiff * (mucus_slab13_unbound - 2 * mucus_slab14_unbound + mucus_slab15_unbound) - konh * (mucin - mucus_slab14_bound / (1000 * mw)) * mucus_slab14_unbound + koffh * mucus_slab14_bound - kel_mcc * mucus_slab14_unbound
    d/dt(mucus_slab15_unbound) <- kdiff * (mucus_slab14_unbound - 2 * mucus_slab15_unbound + mucus_slab16_unbound) - konh * (mucin - mucus_slab15_bound / (1000 * mw)) * mucus_slab15_unbound + koffh * mucus_slab15_bound - kel_mcc * mucus_slab15_unbound
    d/dt(mucus_slab16_unbound) <- kdiff * (mucus_slab15_unbound - 2 * mucus_slab16_unbound + mucus_slab17_unbound) - konh * (mucin - mucus_slab16_bound / (1000 * mw)) * mucus_slab16_unbound + koffh * mucus_slab16_bound - kel_mcc * mucus_slab16_unbound
    d/dt(mucus_slab17_unbound) <- kdiff * (mucus_slab16_unbound - 2 * mucus_slab17_unbound + mucus_slab18_unbound) - konh * (mucin - mucus_slab17_bound / (1000 * mw)) * mucus_slab17_unbound + koffh * mucus_slab17_bound - kel_mcc * mucus_slab17_unbound
    d/dt(mucus_slab18_unbound) <- kdiff * (mucus_slab17_unbound - 2 * mucus_slab18_unbound + mucus_slab19_unbound) - konh * (mucin - mucus_slab18_bound / (1000 * mw)) * mucus_slab18_unbound + koffh * mucus_slab18_bound - kel_mcc * mucus_slab18_unbound
    d/dt(mucus_slab19_unbound) <- kdiff * (mucus_slab18_unbound - 2 * mucus_slab19_unbound + mucus_slab20_unbound) - konh * (mucin - mucus_slab19_bound / (1000 * mw)) * mucus_slab19_unbound + koffh * mucus_slab19_bound - kel_mcc * mucus_slab19_unbound
    d/dt(mucus_slab20_unbound) <- kdiff * (mucus_slab19_unbound - mucus_slab20_unbound) - konh * (mucin - mucus_slab20_bound / (1000 * mw)) * mucus_slab20_unbound + koffh * mucus_slab20_bound - kel_mcc * mucus_slab20_unbound
    # Mucin-bound drug, nodes 1-20 (immobile)
    d/dt(mucus_slab1_bound) <- konh * (mucin - mucus_slab1_bound / (1000 * mw)) * Cmucus_bc - koffh * mucus_slab1_bound - kel_mcc * mucus_slab1_bound
    d/dt(mucus_slab2_bound) <- konh * (mucin - mucus_slab2_bound / (1000 * mw)) * mucus_slab2_unbound - koffh * mucus_slab2_bound - kel_mcc * mucus_slab2_bound
    d/dt(mucus_slab3_bound) <- konh * (mucin - mucus_slab3_bound / (1000 * mw)) * mucus_slab3_unbound - koffh * mucus_slab3_bound - kel_mcc * mucus_slab3_bound
    d/dt(mucus_slab4_bound) <- konh * (mucin - mucus_slab4_bound / (1000 * mw)) * mucus_slab4_unbound - koffh * mucus_slab4_bound - kel_mcc * mucus_slab4_bound
    d/dt(mucus_slab5_bound) <- konh * (mucin - mucus_slab5_bound / (1000 * mw)) * mucus_slab5_unbound - koffh * mucus_slab5_bound - kel_mcc * mucus_slab5_bound
    d/dt(mucus_slab6_bound) <- konh * (mucin - mucus_slab6_bound / (1000 * mw)) * mucus_slab6_unbound - koffh * mucus_slab6_bound - kel_mcc * mucus_slab6_bound
    d/dt(mucus_slab7_bound) <- konh * (mucin - mucus_slab7_bound / (1000 * mw)) * mucus_slab7_unbound - koffh * mucus_slab7_bound - kel_mcc * mucus_slab7_bound
    d/dt(mucus_slab8_bound) <- konh * (mucin - mucus_slab8_bound / (1000 * mw)) * mucus_slab8_unbound - koffh * mucus_slab8_bound - kel_mcc * mucus_slab8_bound
    d/dt(mucus_slab9_bound) <- konh * (mucin - mucus_slab9_bound / (1000 * mw)) * mucus_slab9_unbound - koffh * mucus_slab9_bound - kel_mcc * mucus_slab9_bound
    d/dt(mucus_slab10_bound) <- konh * (mucin - mucus_slab10_bound / (1000 * mw)) * mucus_slab10_unbound - koffh * mucus_slab10_bound - kel_mcc * mucus_slab10_bound
    d/dt(mucus_slab11_bound) <- konh * (mucin - mucus_slab11_bound / (1000 * mw)) * mucus_slab11_unbound - koffh * mucus_slab11_bound - kel_mcc * mucus_slab11_bound
    d/dt(mucus_slab12_bound) <- konh * (mucin - mucus_slab12_bound / (1000 * mw)) * mucus_slab12_unbound - koffh * mucus_slab12_bound - kel_mcc * mucus_slab12_bound
    d/dt(mucus_slab13_bound) <- konh * (mucin - mucus_slab13_bound / (1000 * mw)) * mucus_slab13_unbound - koffh * mucus_slab13_bound - kel_mcc * mucus_slab13_bound
    d/dt(mucus_slab14_bound) <- konh * (mucin - mucus_slab14_bound / (1000 * mw)) * mucus_slab14_unbound - koffh * mucus_slab14_bound - kel_mcc * mucus_slab14_bound
    d/dt(mucus_slab15_bound) <- konh * (mucin - mucus_slab15_bound / (1000 * mw)) * mucus_slab15_unbound - koffh * mucus_slab15_bound - kel_mcc * mucus_slab15_bound
    d/dt(mucus_slab16_bound) <- konh * (mucin - mucus_slab16_bound / (1000 * mw)) * mucus_slab16_unbound - koffh * mucus_slab16_bound - kel_mcc * mucus_slab16_bound
    d/dt(mucus_slab17_bound) <- konh * (mucin - mucus_slab17_bound / (1000 * mw)) * mucus_slab17_unbound - koffh * mucus_slab17_bound - kel_mcc * mucus_slab17_bound
    d/dt(mucus_slab18_bound) <- konh * (mucin - mucus_slab18_bound / (1000 * mw)) * mucus_slab18_unbound - koffh * mucus_slab18_bound - kel_mcc * mucus_slab18_bound
    d/dt(mucus_slab19_bound) <- konh * (mucin - mucus_slab19_bound / (1000 * mw)) * mucus_slab19_unbound - koffh * mucus_slab19_bound - kel_mcc * mucus_slab19_bound
    d/dt(mucus_slab20_bound) <- konh * (mucin - mucus_slab20_bound / (1000 * mw)) * mucus_slab20_unbound - koffh * mucus_slab20_bound - kel_mcc * mucus_slab20_bound
    
    # Spatial summaries over the 21 grid nodes (node 21 = node 20)
    Cmucus_mean_unbound <- (Cmucus_bc + mucus_slab2_unbound + mucus_slab3_unbound + mucus_slab4_unbound + mucus_slab5_unbound + mucus_slab6_unbound + mucus_slab7_unbound + mucus_slab8_unbound + mucus_slab9_unbound + mucus_slab10_unbound + mucus_slab11_unbound + mucus_slab12_unbound + mucus_slab13_unbound + mucus_slab14_unbound + mucus_slab15_unbound + mucus_slab16_unbound + mucus_slab17_unbound + mucus_slab18_unbound + mucus_slab19_unbound + mucus_slab20_unbound + mucus_slab20_unbound) / 21
    Cmucus_mean_bound <- (mucus_slab1_bound + mucus_slab2_bound + mucus_slab3_bound + mucus_slab4_bound + mucus_slab5_bound + mucus_slab6_bound + mucus_slab7_bound + mucus_slab8_bound + mucus_slab9_bound + mucus_slab10_bound + mucus_slab11_bound + mucus_slab12_bound + mucus_slab13_bound + mucus_slab14_bound + mucus_slab15_bound + mucus_slab16_bound + mucus_slab17_bound + mucus_slab18_bound + mucus_slab19_bound + mucus_slab20_bound + mucus_slab20_bound) / 21
    Cmucus_cv_unbound <- 100 * sqrt(((Cmucus_bc - Cmucus_mean_unbound)^2 + (mucus_slab2_unbound - Cmucus_mean_unbound)^2 + (mucus_slab3_unbound - Cmucus_mean_unbound)^2 + (mucus_slab4_unbound - Cmucus_mean_unbound)^2 + (mucus_slab5_unbound - Cmucus_mean_unbound)^2 + (mucus_slab6_unbound - Cmucus_mean_unbound)^2 + (mucus_slab7_unbound - Cmucus_mean_unbound)^2 + (mucus_slab8_unbound - Cmucus_mean_unbound)^2 + (mucus_slab9_unbound - Cmucus_mean_unbound)^2 + (mucus_slab10_unbound - Cmucus_mean_unbound)^2 + (mucus_slab11_unbound - Cmucus_mean_unbound)^2 + (mucus_slab12_unbound - Cmucus_mean_unbound)^2 + (mucus_slab13_unbound - Cmucus_mean_unbound)^2 + (mucus_slab14_unbound - Cmucus_mean_unbound)^2 + (mucus_slab15_unbound - Cmucus_mean_unbound)^2 + (mucus_slab16_unbound - Cmucus_mean_unbound)^2 + (mucus_slab17_unbound - Cmucus_mean_unbound)^2 + (mucus_slab18_unbound - Cmucus_mean_unbound)^2 + (mucus_slab19_unbound - Cmucus_mean_unbound)^2 + (mucus_slab20_unbound - Cmucus_mean_unbound)^2 + (mucus_slab20_unbound - Cmucus_mean_unbound)^2) / 20) / Cmucus_mean_unbound
  })
}
