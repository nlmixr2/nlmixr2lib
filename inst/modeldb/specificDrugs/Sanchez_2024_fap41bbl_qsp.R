Sanchez_2024_fap41bbl_qsp <- function() {
  description <- paste(
    "QSP (bispecific target engagement). FAP-4-1BBL (RO7122290), a",
    "fibroblast-activation-protein (FAP)-directed 4-1BB (CD137) costimulatory",
    "bispecific antibody. Two-compartment plasma PK with parallel linear and",
    "Michaelis-Menten elimination, a first-order tumor-distribution tracer, and",
    "a sequential-binding target-engagement submodel in the tumor: free",
    "bispecific binds FAP (on fibroblasts) and 4-1BB (on activated T cells) to",
    "form the trimeric complex, whose steady-state abundance per T cell drives a",
    "sigmoidal pharmacological effect. Encodes the authors' rxode2 model",
    "(Supplementary Material, 'Model_constant_41BB', constant 4-1BB expression).",
    "Plasma PK inherited from Micallef 2020; binding, effect and tumor-geometry",
    "parameters fixed as reported. Deterministic simulation model (no data fit);",
    "between-subject variability carried on the PK parameters only.",
    sep = " "
  )
  reference <- paste(
    "Sanchez J, Claus C, McIntyre C, Tanos T, Boehnke A, Friberg LE, Jonsson S,",
    "Frances N. Combining mathematical modeling, in vitro data and clinical",
    "target expression to support bispecific antibody binding affinity",
    "selection: a case example with FAP-4-1BBL. Front Pharmacol.",
    "2024;15:1472662. doi:10.3389/fphar.2024.1472662.",
    "Model equations from Supplementary Material (R / rxode2 code);",
    "parameter values from Supplementary Table S1.",
    "Plasma PK parameters from Micallef S et al. (2020).",
    sep = " "
  )
  vignette <- "Sanchez_2024_fap41bbl"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  covariateData <- list()

  # Tumor-biology inputs that vary per patient / per indication in the paper
  # (FAP expression from digitized H-Scores) but are screened by indication and
  # not retained as covariate columns here; defaults below reproduce the typical
  # colon-cancer scenario. Documented so their provenance is preserved without a
  # "declared but not referenced" warning.
  covariatesDataExcluded <- list(
    FAP_PER_FIBROBLAST = list(
      description = "FAP receptors per fibroblast",
      units = "receptors/cell",
      type = "continuous",
      notes = paste(
        "Set per indication in the paper from digitized FAP H-Scores; default",
        "2960 is the colon-cancer median (main text Simulation 3). Overridden",
        "per virtual patient in the vignette.",
        sep = " "
      )
    ),
    FAP_POS_AREA = list(
      description = "FAP-positive fraction of the tumor area",
      units = "%",
      type = "continuous",
      notes = paste(
        "Simulated per patient in the paper from the H-Score decomposition;",
        "default 100 (fully FAP-positive) for the typical scenario.",
        sep = " "
      )
    )
  )

  # Issue #482: one entry per ODE state. analyte/specimen verified against the
  # authors' published model code (Supplementary Material) and Table S1.
  compartmentData <- list(
    central = list(
      analyte = "FAP-4-1BBL",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "FAP-4-1BBL",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    tumor = list(
      analyte = "FAP-4-1BBL (total, first-order tumor tracer)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    bisp_unbound = list(
      analyte = "free FAP-4-1BBL (bound to neither receptor)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    bisp_fap = list(
      analyte = "FAP-4-1BBL:FAP binary complex",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    bisp_41bb = list(
      analyte = "FAP-4-1BBL:4-1BB binary complex",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    trimer = list(
      analyte = "trimeric complex (FAP-4-1BBL bound to FAP and 4-1BB)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    fap = list(
      analyte = "free FAP receptor",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    r41bb = list(
      analyte = "free 4-1BB receptor",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # Mechanistic, non-canonical tumor-binding states (suppresses the
  # non-canonical-compartment convention warning; these are paper-mechanistic).
  paper_specific_compartments <- c(
    "tumor",
    "bisp_unbound",
    "bisp_fap",
    "bisp_41bb",
    "trimer",
    "fap",
    "r41bb"
  )
  paper_specific_parameters <- c(
    "fap_per_fibroblast",
    "fap_pos_area",
    "four1bb_per_tcell",
    "k_central_tumor",
    "koff_41bb",
    "koff_fap",
    "prop_fibroblasts"
  )

  dosing <- "central"

  population <- list(
    species = "human (virtual clinical simulation; QSP model built from in vitro co-culture data)",
    n_subjects = 0,
    n_studies = 0,
    disease_state = paste(
      "Solid tumors (19 indications screened by FAP expression; colon cancer",
      "used as the intermediate-FAP reference indication).",
      sep = " "
    ),
    dose_range = "1-150 mg IV (2 h infusion), qw / q2w / q3w (virtual dose-schedule sweep)",
    regions = "n/a (model-based simulation; no clinical trial)",
    notes = paste(
      "No clinical data were fit. Virtual patients differ in plasma PK",
      "(Micallef 2020 inter-individual variability) and in tumor FAP",
      "expression. Target engagement and effect parameters are fixed; no",
      "parameter uncertainty was considered (paper Methods section 2.3).",
      sep = " "
    )
  )

  ini({
    # === Plasma PK (2-compartment + Michaelis-Menten), inherited from Micallef 2020 ===
    # Values held fixed here (re-used without re-fitting); IIV variances taken
    # from the supplement's virtual-patient generation code.
    lvc <- fixed(log(3770))
    label("Central volume of distribution, from Micallef 2020 (mL)") # Table S1
    lvp <- fixed(log(830))
    label("Peripheral volume of distribution, from Micallef 2020 (mL)") # Table S1
    lcl <- fixed(log(15.4))
    label("Linear elimination clearance, from Micallef 2020 (mL/h)") # Table S1
    lq <- fixed(log(21.9))
    label("Inter-compartmental clearance, from Micallef 2020 (mL/h)") # Table S1
    lvmax <- fixed(log(0.455))
    label("Michaelis-Menten maximum elimination rate, from Micallef 2020 (ug/h)") # Table S1
    lkm <- fixed(log(5.18))
    label("Michaelis-Menten constant, from Micallef 2020 (ug/mL)") # Table S1

    # IIV on PK (log-normal), variances/covariances fixed from the supplement's
    # MASS::mvrnorm virtual-patient generation. Order within each block matches
    # the parameter order in the ~ line.
    etalvc + etalcl ~ fixed(c(
      0.485,
      0.04, 0.104
    )) # supplement mvrnorm Sigma for 'V1' and 'CL'
    etalvp ~ fixed(1.52) # supplement rnorm variance for 'V2'
    etalvmax + etalkm ~ fixed(c(
      0.306,
      0.365, 0.798
    )) # supplement mvrnorm Sigma for 'Vmax' and 'Km'

    # === Tumor distribution (first-order; gives ~2.2:1 plasma:tumor) ===
    k_central_tumor <- fixed(0.06)
    label("Plasma-to-tumor first-order distribution rate (1/h)") # Table S1 (0.03 * 2)
    kout <- fixed(0.137)
    label("Tumor-to-plasma first-order distribution rate (1/h)") # Table S1

    # === Sequential-binding target-engagement parameters (Table S1) ===
    koff_fap <- fixed(0.1)
    label("FAP-4-1BBL:FAP dissociation rate; assumed (1/h)") # Table S1
    kon_fap <- fixed(0.1 / 0.7)
    label("FAP-4-1BBL:FAP association rate = koff/KD, KD = 0.7 nM (1/(nM*h))") # Table S1
    koff_41bb <- fixed(0.1)
    label("FAP-4-1BBL:4-1BB dissociation rate; assumed (1/h)") # Table S1
    kon_41bb <- fixed(0.5)
    label("FAP-4-1BBL:4-1BB association rate = koff/KD, KD = 0.2 nM (1/(nM*h))") # Table S1

    # === Tumor-system geometry / cell composition (fixed assumptions) ===
    v_tumor <- fixed(0.00727103)
    label("Tumor volume; ellipsoid, 50 mm longest axis (L)") # supplement code
    et_ratio <- fixed(0.1)
    label("Effector (T cell)-to-tumor-cell ratio (%)") # supplement code (E_T_ratio)
    four1bb_per_tcell <- fixed(150)
    label("4-1BB receptors per activated T cell (receptors/cell)") # Table S1
    prop_fibroblasts <- fixed(0.15)
    label("Fraction of tumor cells that are fibroblasts (fraction)") # supplement code
    fap_per_fibroblast <- fixed(2960)
    label("FAP receptors per fibroblast; colon-cancer median (receptors/cell)") # main text Sim 3
    fap_pos_area <- fixed(100)
    label("FAP-positive fraction of tumor area; reference default = whole tumor FAP-positive (%)") # see Errata

    # === Pharmacological-effect relationship (Emax on trimerics per T cell) ===
    emax_eff <- fixed(100)
    label("Maximum pharmacological effect (%)") # Table S1 / Eq 1
    emin_eff <- fixed(0)
    label("Minimum pharmacological effect (%)") # supplement code
    ec50_syn <- fixed(0.003812303)
    label("Trimeric complexes per T cell for half-maximal effect (complexes/cell)") # supplement code (EC50)
    hill_eff <- fixed(1.164655)
    label("Hill coefficient of the effect relationship (unitless)") # supplement code (Hill)

    # Nominal residual error (deterministic QSP; carried so the plasma output
    # has an endpoint).
    propSd <- fixed(0.001)
    label("Proportional residual error; nominal, deterministic model (fraction)")
  })

  model({
    # --- Individual PK parameters (log-normal IIV; Micallef 2020) ---
    vc <- exp(lvc + etalvc) # mL
    vp <- exp(lvp + etalvp) # mL
    cl <- exp(lcl + etalcl) # mL/h
    q <- exp(lq) # mL/h (no IIV)
    vmax <- exp(lvmax + etalvmax) # ug/h
    km <- exp(lkm + etalkm) # ug/mL

    # Plasma concentration: dose in mg, vc in mL -> vc/1000 in L -> mg/L.
    # Conversion to nM uses FAP-4-1BBL MW ~ 177 kDa (1 nM = 0.177 mg/L).
    Cc <- central / (vc / 1000) # mg/L
    Cc_nM <- Cc / 0.177 # nM

    # --- 2-compartment PK with parallel linear + Michaelis-Menten elimination ---
    d/dt(central) <- -cl / vc * central - q / vc * central +
      q / vp * peripheral1 - vmax * Cc / (Cc + km)
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    # --- First-order tumor-distribution tracer (gives ~2.2:1 plasma:tumor) ---
    d/dt(tumor) <- k_central_tumor * Cc - kout * tumor
    Ctumor_nM <- tumor / 0.177 # nM

    # --- Tumor geometry: cell count from volume (1e7 cells/mL of tissue) ---
    tumor_cells_number <- 1e10 * v_tumor

    # --- Receptor initial amounts in the tumor (nM); Avogadro = 6.022e23 ---
    r41bb(0) <- tumor_cells_number * et_ratio / 100 * four1bb_per_tcell *
      1e9 / 6.022e23 / v_tumor
    fap(0) <- tumor_cells_number * fap_per_fibroblast * fap_pos_area / 100 *
      1e9 / 6.022e23 / v_tumor * prop_fibroblasts

    # --- Sequential-binding target-engagement submodel (all species in nM) ---
    # free bispecific enters from plasma (kain * Cc_nM), is cleared (kout), and
    # binds FAP and 4-1BB; binary complexes bind the second receptor to form the
    # trimeric complex.
    d/dt(bisp_unbound) <- koff_fap * bisp_fap + koff_41bb * bisp_41bb -
      kon_fap * fap * bisp_unbound - kon_41bb * r41bb * bisp_unbound +
      k_central_tumor * Cc_nM - kout * bisp_unbound
    d/dt(bisp_fap) <- kon_fap * fap * bisp_unbound + koff_41bb * trimer -
      kon_41bb * r41bb * bisp_fap - koff_fap * bisp_fap
    d/dt(bisp_41bb) <- kon_41bb * r41bb * bisp_unbound + koff_fap * trimer -
      kon_fap * fap * bisp_41bb - koff_41bb * bisp_41bb
    d/dt(trimer) <- kon_41bb * r41bb * bisp_fap + kon_fap * fap * bisp_41bb -
      koff_fap * trimer - koff_41bb * trimer
    d/dt(fap) <- koff_fap * trimer + koff_fap * bisp_fap -
      kon_fap * fap * bisp_unbound - kon_fap * fap * bisp_41bb
    d/dt(r41bb) <- koff_41bb * trimer + koff_41bb * bisp_41bb -
      kon_41bb * r41bb * bisp_unbound - kon_41bb * r41bb * bisp_fap

    # --- Derived pharmacology outputs ---
    r41bb_total <- trimer + r41bb + bisp_41bb
    synapses_41bb <- trimer / r41bb_total * four1bb_per_tcell
    effect_pct <- (emax_eff - emin_eff) *
      synapses_41bb^hill_eff / (synapses_41bb^hill_eff + ec50_syn^hill_eff) +
      emin_eff

    # Receptor occupancies (%)
    ro_fap <- (bisp_fap + trimer) / (bisp_fap + trimer + fap) * 100
    ro_41bb <- (trimer + bisp_41bb) / (trimer + r41bb + bisp_41bb) * 100

    Cc ~ prop(propSd)
  })
}
