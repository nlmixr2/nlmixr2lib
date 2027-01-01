Sharma_2026_mycobacteriophage_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse, C3HeB/FeJ, female, 6-8 weeks, 22-25 g,",
    "dexamethasone-immunosuppressed).",
    "PBPK (whole-body, permeability- and transcytosis-limited, ADAPT5 maximum",
    "likelihood, naive-pooled) for the biodistribution of the lytic",
    "mycobacteriophage BPsDelta (a Siphoviridae phage; 55 nm head, 225 nm tail)",
    "after intravenous (IV) or intratracheal (IT) administration at 4e7, 4e10 or",
    "4e12 PFU/kg. Four organ blocks (lung, spleen, liver and a lumped",
    "'remainder'), each split into vascular, interstitial and cellular",
    "subcompartments, plus a single plasma pool and a lymph node. Lung, spleen",
    "and liver additionally carry a saturable host-response (macrophage /",
    "mononuclear-phagocyte) pool whose capacity is set by the tissue macrophage",
    "count; the remainder carries no host-response pool. Phage crosses the",
    "vascular endothelium by convection (two-pore, reflection coefficients",
    "sigma_vas, sigma_lym) and by transcytosis (endocytosis Clup, exocytosis",
    "Clex), is taken up saturably by tissue macrophages (lung from the",
    "interstitial space, liver and spleen from the vascular space), is degraded",
    "intracellularly (Kdegr) and after macrophage uptake (Kdegr in liver/spleen,",
    "the lower Kdegr_lung in lung), is cleared from plasma (Clp) and is",
    "redistributed from interstitial spaces to plasma via lymph. IT dosing is",
    "the same structural model with plasma clearance, intracellular degradation",
    "and lung host-response degradation each multiplied by a fitted route",
    "scalar (select with ROUTE_INTRATRACHEAL). This is the species the model was FITTED",
    "to; the paper's cross-species projections (rat, monkey, human) rescale the",
    "physiology and allometrically scale Clp. Distinct from the",
    "permeability-limited phage PBPK of",
    "modellib('Echterhof_2026_phage_mouse_pbpk'), which Sharma 2026 contrasts",
    "against as unable to extrapolate across rodent species.",
    sep = " "
  )
  reference <- paste(
    "Sharma R, Mahadevan R, Divyash S, Yeshwante S, Matcha S, Cheng C, Talley",
    "HS, Schmalstig AA, Neupane P, Maloney Norcross SE, Hickey AJ, Hatfull GF,",
    "Braunstein M, Rao GG (2026).",
    "Pharmacokinetics and Physiologically Based Pharmacokinetic Modeling of",
    "Mycobacteriophages: Insights into Pulmonary Distribution and Clearance.",
    "Mol Pharm. doi:10.1021/acs.molpharmaceut.6c00604. PMCID PMC13693667.",
    "Estimated structural parameters: Supplementary Table 4.",
    "Reflection coefficients sigma_vas = 0.99 and sigma_lym = 0.2: Results,",
    "'PBPK Modeling of BPsDelta'.",
    "Mouse physiological constants (plasma and lymph flows, subcompartment",
    "volumes, macrophage counts): Supplementary Table 2, 'Mice (28 g)' column.",
    "Per-compartment differential equations: Supporting Information,",
    "'PBPK Model Equations'.",
    "No erratum or corrigendum was located for this article.",
    sep = " "
  )
  vignette <- "Sharma_2026_mycobacteriophage_pbpk"

  # The IV bolus enters the plasma pool and the IT dose enters the lung
  # interstitial space; neither state is named depot or central, so
  # buildModelDb()'s two-name heuristic cannot infer them.
  dosing <- c("plasma", "is_lung")

  paper_specific_parameters <- c(
    "clex_lung",
    "clph_liver",
    "clph_lung",
    "clph_spleen",
    "kdegr",
    "kdegr_lung",
    "n_macrophages_liver",
    "n_macrophages_lung",
    "n_macrophages_spleen",
    "scalar_clp_it",
    "scalar_kdegr_it",
    "scalar_kdegr_lung_it",
    "vlive",
    "vlivi",
    "vlivv",
    "vlune",
    "vluni",
    "vlunv",
    "vplas",
    "vremc",
    "vreme",
    "vremi",
    "vremv",
    "vsple",
    "vspli",
    "vsplv"
  )
  units <- list(
    time = "h",
    dosing = "PFU",
    concentration = "PFU/mL (plasma); PFU/g (tissue)",
    amount = "PFU",
    weight = "kg"
  )

  # Each organ block is a vascular (vp_), interstitial (is_) and parenchymal
  # cellular (cell_) subcompartment; lung, spleen and liver additionally carry a
  # saturable macrophage / mononuclear-phagocyte host-response pool (int_, the
  # same prefix the Echterhof phage PBPK uses for its MPS pool). All states hold
  # phage amounts in PFU. The cellular and host-response pools are intracellular;
  # their closest member of the package specimen vocabulary is "endosome".
  compartmentData <- list(
    plasma = list(analyte = "BPsDelta phage", units = "PFU", specimen = "plasma", verified = TRUE),
    lymph = list(analyte = "BPsDelta phage", units = "PFU", specimen = "lymph", verified = TRUE),
    vp_lung = list(analyte = "BPsDelta phage", units = "PFU", specimen = "plasma", verified = TRUE),
    is_lung = list(analyte = "BPsDelta phage", units = "PFU", specimen = "tissue", verified = TRUE),
    cell_lung = list(analyte = "BPsDelta phage", units = "PFU", specimen = "endosome", verified = TRUE),
    int_lung = list(analyte = "BPsDelta phage", units = "PFU", specimen = "endosome", verified = TRUE),
    vp_spleen = list(analyte = "BPsDelta phage", units = "PFU", specimen = "plasma", verified = TRUE),
    is_spleen = list(analyte = "BPsDelta phage", units = "PFU", specimen = "tissue", verified = TRUE),
    cell_spleen = list(analyte = "BPsDelta phage", units = "PFU", specimen = "endosome", verified = TRUE),
    int_spleen = list(analyte = "BPsDelta phage", units = "PFU", specimen = "endosome", verified = TRUE),
    vp_liver = list(analyte = "BPsDelta phage", units = "PFU", specimen = "plasma", verified = TRUE),
    is_liver = list(analyte = "BPsDelta phage", units = "PFU", specimen = "tissue", verified = TRUE),
    cell_liver = list(analyte = "BPsDelta phage", units = "PFU", specimen = "endosome", verified = TRUE),
    int_liver = list(analyte = "BPsDelta phage", units = "PFU", specimen = "endosome", verified = TRUE),
    vp_remainder = list(analyte = "BPsDelta phage", units = "PFU", specimen = "plasma", verified = TRUE),
    is_remainder = list(analyte = "BPsDelta phage", units = "PFU", specimen = "tissue", verified = TRUE),
    cell_remainder = list(analyte = "BPsDelta phage", units = "PFU", specimen = "endosome", verified = TRUE)
  )

  covariateData <- list(
    ROUTE_INTRATRACHEAL = list(
      description = "1 = dose record administered by the intratracheal (IT) route; 0 = intravenous (IV)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (IV; the bolus enters the plasma pool)",
      notes = paste(
        "Per-dose-record / per-subject administration-route indicator. Sharma",
        "2026 fit IV and IT BPsDelta data simultaneously with one structural",
        "model, carrying three fitted route scalars so that ParameterIT =",
        "ParameterIV * ScalarIT (Supplementary Table 4, footnote b): plasma",
        "clearance Clp (x ScalarClp,IT = 43.5), intracellular degradation Kdegr",
        "(x ScalarKdegr,IT = 0.075) and lung host-response degradation Kdegr_lung",
        "(x ScalarKdegr_lung,IT = 1.17). ROUTE_INTRATRACHEAL = 1 selects the IT-scaled",
        "values and places the dose in the lung interstitial space (is_lung);",
        "ROUTE_INTRATRACHEAL = 0 selects the IV values and places the dose in plasma.",
        "Intratracheal, NOT intratumoral -- the ROUTE_IT canonical is already",
        "taken for the intratumoral-vs-IV indicator, so this intratracheal",
        "indicator is a distinct ROUTE_* member."
      ),
      source_name = "Route (IV / IT)"
    )
  )

  population <- list(
    species = "mouse (C3HeB/FeJ, female)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6-8 weeks",
    weight_range = "22-25 g (model physiology tabulated for a 28 g mouse, Supplementary Table 2)",
    sex_female_pct = 100,
    disease_state = paste(
      "Healthy, uninfected mice under dexamethasone immunosuppression",
      "(5 mg/kg SC from 7 days before dosing), the standard model for stable",
      "Mycobacterium abscessus infection. Phage PK was unchanged by",
      "dexamethasone and in CF-like beta-ENaC-Tg mice."
    ),
    dose_range = paste(
      "Single dose of BPsDelta at 4e7 (low), 4e10 (medium) or 4e12 (high)",
      "PFU/kg, IV (tail vein) or IT. n = 3 mice euthanised per time point;",
      "sampling over 48-96 h. The PBPK fit pooled all IV and IT dose levels."
    ),
    regions = "USA (University of North Carolina at Chapel Hill; University of Southern California)",
    notes = paste(
      "Naive-pooled maximum-likelihood fit in ADAPT5 to plasma, lung, liver and",
      "spleen phage titres (double agar overlay, LLOQ 1.3 log10 PFU/mL); phage",
      "were also quantified in lymph nodes. Because sampling was terminal (one",
      "time point per animal) the fit carries no inter-animal random effects, so",
      "no IIV is encoded here. The paper's forward simulations assumed 30% CV on",
      "parameters and a residual variability of 0.3 log10 PFU/mL."
    )
  )

  ini({
    # ==================================================================
    # Mouse physiology -- Supplementary Table 2, "Mice (28 g)" column.
    # Every value is a literature-fixed physiologic constant, not an estimate.
    # Plasma flows were sourced from Davies et al. and Shah DK et al.; lymph
    # flow is 2% of plasma flow; macrophage densities from Silva AH et al.
    # ==================================================================
    # Plasma flows (mL/h)
    q_lung <- fixed(373)  ; label("Lung plasma flow (mL/h)")       # Suppl Table 2, Q lun, Mice
    q_spleen <- fixed(8.18) ; label("Spleen plasma flow (mL/h)")     # Suppl Table 2, Q spl, Mice
    q_liver <- fixed(10.3) ; label("Liver (hepatic artery) plasma flow (mL/h)")  # Suppl Table 2, Q liv, Mice
    q_remainder <- fixed(353)  ; label("Remainder plasma flow (mL/h)")  # Suppl Table 2, Q rem, Mice

    # Lymph flows (mL/h), each 2% of the corresponding plasma flow
    q_lymph_lung <- fixed(0.75) ; label("Lung lymph flow (mL/h)")        # Suppl Table 2, L lun, Mice
    q_lymph_spleen <- fixed(0.02) ; label("Spleen lymph flow (mL/h)")      # Suppl Table 2, L spl, Mice
    q_lymph_liver <- fixed(0.02) ; label("Liver lymph flow (mL/h)")       # Suppl Table 2, L liv, Mice
    q_lymph_remainder <- fixed(0.71) ; label("Remainder lymph flow (mL/h)")   # Suppl Table 2, L rem, Mice
    q_lymph_total <- fixed(1.49) ; label("Lymph-node outflow to plasma (mL/h)")  # Suppl Table 2, L lym, Mice

    # Volumes (mL)
    vplas   <- fixed(0.94) ; label("Plasma volume (mL)")            # Suppl Table 2, V p, Mice
    v_lymph_node <- fixed(0.11) ; label("Lymph-node volume (mL)")        # Suppl Table 2, V lym, Mice

    v_lung  <- fixed(0.20)  ; label("Total lung volume (mL)")           # Suppl Table 2, V lun, Mice
    vlunv <- fixed(0.03)  ; label("Lung vascular volume (mL)")        # Suppl Table 2, V lun vas, Mice
    vluni <- fixed(0.04)  ; label("Lung interstitial volume (mL)")    # Suppl Table 2, V lun int, Mice
    vlune <- fixed(0.001) ; label("Lung endothelial volume (mL)")     # Suppl Table 2, V lun endo, Mice
    v_lung_cellular <- fixed(0.11)  ; label("Lung cellular volume (mL)")        # Suppl Table 2, V lun cell, Mice

    v_spleen  <- fixed(0.13)   ; label("Total spleen volume (mL)")        # Suppl Table 2, V spl, Mice
    vsplv <- fixed(0.02)   ; label("Spleen vascular volume (mL)")     # Suppl Table 2, V spl vas, Mice
    vspli <- fixed(0.03)   ; label("Spleen interstitial volume (mL)") # Suppl Table 2, V spl int, Mice
    vsple <- fixed(0.0006) ; label("Spleen endothelial volume (mL)")  # Suppl Table 2, V spl endo, Mice
    v_spleen_cellular <- fixed(0.07)   ; label("Spleen cellular volume (mL)")     # Suppl Table 2, V spl cell, Mice

    v_liver  <- fixed(1.93)   ; label("Total liver volume (mL)")         # Suppl Table 2, V liv, Mice
    vlivv <- fixed(0.16)   ; label("Liver vascular volume (mL)")      # Suppl Table 2, V liv vas, Mice
    vlivi <- fixed(0.38)   ; label("Liver interstitial volume (mL)")  # Suppl Table 2, V liv int, Mice
    vlive <- fixed(0.0096) ; label("Liver endothelial volume (mL)")   # Suppl Table 2, V liv endo, Mice
    v_liver_cellular <- fixed(1.23)   ; label("Liver cellular volume (mL)")      # Suppl Table 2, V liv cell, Mice

    vremv <- fixed(0.61)  ; label("Remainder vascular volume (mL)")      # Suppl Table 2, V rem vas, Mice
    vremi <- fixed(4.46)  ; label("Remainder interstitial volume (mL)")  # Suppl Table 2, V rem int, Mice
    vreme <- fixed(0.12)  ; label("Remainder endothelial volume (mL)")   # Suppl Table 2, V rem endo, Mice
    vremc <- fixed(18.25) ; label("Remainder cellular volume (mL)")      # Suppl Table 2, V rem cell, Mice

    # Number of tissue macrophages (host-response cells). Supplementary Table 2
    # tabulates macrophage DENSITY (cells per gram of tissue); the equations use
    # the host-cell count N, so density is multiplied by the organ mass (total
    # organ volume in mL, tissue density 1 g/mL): lung 3e7 * 0.20, spleen
    # 4.5e6 * 0.13, liver 1e7 * 1.93. See the vignette Assumptions and deviations.
    n_macrophages_lung <- fixed(6.0e6)  ; label("Lung macrophage count (cells)")    # Suppl Table 2, N Lun HR 3e7 cells/g * 0.20 g
    n_macrophages_spleen <- fixed(5.85e5) ; label("Spleen macrophage count (cells)")  # Suppl Table 2, N Spl HR 4.5e6 cells/g * 0.13 g
    n_macrophages_liver <- fixed(1.93e7) ; label("Liver macrophage count (cells)")   # Suppl Table 2, N Liv HR 1e7 cells/g * 1.93 g

    # Two-pore reflection coefficients (unitless) -- Results, PBPK Modeling
    reflection_vascular <- fixed(0.99) ; label("Vascular reflection coefficient (unitless)")    # Results: 'vascular reflection coefficient (sigma_vas = 0.99)'
    reflection_lymph <- fixed(0.2)  ; label("Lymphatic reflection coefficient (unitless)")   # Results: 'lymphatic reflection coefficient (sigma_lym = 0.2)'

    # ==================================================================
    # Estimated structural parameters -- Supplementary Table 4 (final estimates).
    # The fit was naive-pooled, so these are fixed typical values with no IIV.
    # ==================================================================
    cl_endocytosis        <- fixed(2.37) ; label("Endocytosis uptake rate constant, vascular to cellular (mL/h)")  # Suppl Table 4, Cl up, 2.37 (CV 15.3%)
    clph_lung   <- fixed(3.00) ; label("Maximum host-response uptake rate constant, lung (1/h)")          # Suppl Table 4, Cl ph lun, 3.00 (CV 18.2%)
    clph_spleen <- fixed(38.0) ; label("Maximum host-response uptake rate constant, spleen (1/h)")        # Suppl Table 4, Cl ph spl, 38.0 (CV 13.9%)
    clph_liver  <- fixed(5.17) ; label("Maximum host-response uptake rate constant, liver (1/h)")         # Suppl Table 4, Cl ph liv, 5.17 (CV 16.3%)
    cl_exocytosis        <- fixed(4.99) ; label("Exocytosis rate constant, liver/spleen/remainder cellular to vascular (mL/h)")  # Suppl Table 4, Cl ex liv,spl, 4.99 (CV 9.99%)
    clex_lung   <- fixed(1.92) ; label("Exocytosis rate constant, lung cellular to vascular (mL/h)")      # Suppl Table 4, Cl ex lun, 1.92 (CV 7.14%)
    kdegr       <- fixed(1.54) ; label("Phage degradation rate constant (1/h)")                           # Suppl Table 4, K degr, 1.54 (CV 5.91%)
    kdegr_lung  <- fixed(0.071); label("Phage degradation rate constant, lung host response (1/h)")       # Suppl Table 4, K degr lun, 0.071 (CV 4.93%)
    km_hrcap    <- fixed(3.85) ; label("Host-cell phage uptake capacity (log10 PFU/cell)")                # Suppl Table 4, KM HR cap, 3.85 (CV 26.3%)
    cl_plasma         <- fixed(10.9) ; label("Phage plasma clearance (mL/h)")                                   # Suppl Table 4, Cl p, 10.9 (CV 7.19%)

    # Route scalars: ParameterIT = ParameterIV * ScalarIT (Suppl Table 4 fn b)
    scalar_kdegr_it      <- fixed(0.075) ; label("IT scalar on phage degradation rate constant (unitless)")                 # Suppl Table 4, Scalar Kdegr,IT, 0.075 (CV 5.97%)
    scalar_kdegr_lung_it <- fixed(1.17)  ; label("IT scalar on lung host-response degradation rate constant (unitless)")    # Suppl Table 4, Scalar Kdegr lun,IT, 1.17 (CV 7.11%)
    scalar_clp_it        <- fixed(43.5)  ; label("IT scalar on phage plasma clearance (unitless)")                          # Suppl Table 4, Scalar Clp,IT, 43.5 (CV 9.44%)

    # ==================================================================
    # Residual error. The naive-pooled fit reports no sigma (Suppl Table 4 has
    # no error row); the paper's forward simulations assumed a residual
    # unexplained variability of 0.3 log10 PFU/mL (Methods, Model-Based
    # Simulations). Encoded as log-normal: an additive SD of 0.3 on the base-10
    # log scale equals 0.3*ln(10) = 0.6908 on the natural-log scale that lnorm()
    # uses. Fixed, because it is an assumed simulation value, not an estimate.
    # ==================================================================
    expSd         <- fixed(0.690776) ; label("Residual log-scale SD, plasma; 0.3 log10 PFU/mL = 0.3*ln(10) on the natural-log scale (unitless)")   # Methods: 'residual unexplained variability of 0.3 log10 PFU/mL'
    expSd_Clung   <- fixed(0.690776) ; label("Residual log-scale SD, lung; 0.3 log10 PFU/g = 0.3*ln(10) on the natural-log scale (unitless)")       # Methods: 'residual unexplained variability of 0.3 log10 PFU/mL'
    expSd_Cliver  <- fixed(0.690776) ; label("Residual log-scale SD, liver; 0.3 log10 PFU/g = 0.3*ln(10) on the natural-log scale (unitless)")      # Methods: 'residual unexplained variability of 0.3 log10 PFU/mL'
    expSd_Cspleen <- fixed(0.690776) ; label("Residual log-scale SD, spleen; 0.3 log10 PFU/g = 0.3*ln(10) on the natural-log scale (unitless)")     # Methods: 'residual unexplained variability of 0.3 log10 PFU/mL'
  })

  model({
    # Host-cell uptake capacity per cell (PFU); KM HR cap is reported as a log10
    cap <- 10^km_hrcap

    # Route-adjusted parameters: ParameterIT = ParameterIV * ScalarIT. ROUTE_INTRATRACHEAL
    # is 1 for an IT dose and 0 for an IV dose, so each expression collapses to
    # the IV value when ROUTE_INTRATRACHEAL = 0.
    clp_e      <- cl_plasma        * (1 + (scalar_clp_it - 1)        * ROUTE_INTRATRACHEAL)
    kdegr_e    <- kdegr      * (1 + (scalar_kdegr_it - 1)      * ROUTE_INTRATRACHEAL)
    kdegrlun_e <- kdegr_lung * (1 + (scalar_kdegr_lung_it - 1) * ROUTE_INTRATRACHEAL)

    # Subcompartment concentrations (PFU/mL)
    cpl  <- plasma / vplas
    clym <- lymph / v_lymph_node

    clunv <- vp_lung / vlunv
    cluni <- is_lung / vluni
    clunc <- cell_lung / v_lung_cellular

    csplv <- vp_spleen / vsplv
    cspli <- is_spleen / vspli
    csplc <- cell_spleen / v_spleen_cellular

    clivv <- vp_liver / vlivv
    clivi <- is_liver / vlivi
    clivc <- cell_liver / v_liver_cellular

    cremv <- vp_remainder / vremv
    cremi <- is_remainder / vremi
    cremc <- cell_remainder / vremc

    # Saturable host-response capacity fraction (unitless). Written exactly as
    # printed; not clamped at 0 (the relation is self-correcting and the pools
    # do not in fact exceed capacity -- same rationale as the Echterhof phage
    # PBPK).
    satlun <- 1 - int_lung / (cap * n_macrophages_lung)
    satspl <- 1 - int_spleen / (cap * n_macrophages_spleen)
    satliv <- 1 - int_liver / (cap * n_macrophages_liver)

    # ================================================================
    # ODE system (17 states, all amounts in PFU). Supporting Information,
    # 'PBPK Model Equations'. Lung host-response uptake is from the interstitial
    # space; liver and spleen host-response uptake is from the vascular space.
    # ================================================================
    # --- Plasma: fed by liver and remainder venous return and by lymph; drained
    #     to the lung and by plasma clearance. The IV bolus lands here.
    d/dt(plasma) <- ((q_liver - q_lymph_liver) + (q_spleen - q_lymph_spleen)) * clivv +
      (q_remainder - q_lymph_remainder) * cremv - (q_lung + q_lymph_lung) * cpl + q_lymph_total * clym - clp_e * cpl

    # --- Lung (in series, takes the whole cardiac output from plasma)
    d/dt(vp_lung) <- (q_lung + q_lymph_lung) * cpl - q_lung * clunv -
      (1 - reflection_vascular) * q_lymph_lung * clunv - cl_endocytosis * vlune * clunv + clex_lung * vlune * cluni
    # The IT dose lands in the lung interstitial space.
    d/dt(is_lung) <- (1 - reflection_vascular) * q_lymph_lung * clunv - (1 - reflection_lymph) * q_lymph_lung * cluni +
      cl_endocytosis * vlune * clunv - clph_lung * satlun * is_lung -
      cl_endocytosis * v_lung_cellular * cluni + clex_lung * v_lung_cellular * clunc - clex_lung * vlune * cluni
    d/dt(cell_lung) <- cl_endocytosis * v_lung_cellular * cluni - clex_lung * v_lung_cellular * clunc -
      kdegr_e * v_lung_cellular * clunc
    d/dt(int_lung) <- clph_lung * satlun * is_lung - kdegrlun_e * int_lung

    # --- Spleen (arterial inflow from lung; drains to liver via the portal vein)
    d/dt(vp_spleen) <- q_spleen * clunv - (q_spleen - q_lymph_spleen) * csplv -
      (1 - reflection_vascular) * q_lymph_spleen * csplv - clph_spleen * satspl * vp_spleen -
      cl_endocytosis * vsple * csplv + cl_exocytosis * vsple * cspli
    # The Clup * vsple * csplv term is printed with a minus sign in the spleen
    # interstitial equation, which would make that endocytic flux a sink in both
    # the vascular AND interstitial space (not mass-conserving); it is taken as
    # a gain here to match the liver, lung and remainder interstitial equations.
    # See the vignette Assumptions and deviations.
    d/dt(is_spleen) <- (1 - reflection_vascular) * q_lymph_spleen * csplv - (1 - reflection_lymph) * q_lymph_spleen * cspli +
      cl_endocytosis * vsple * csplv - cl_endocytosis * v_spleen_cellular * cspli + cl_exocytosis * v_spleen_cellular * csplc -
      cl_exocytosis * vsple * cspli
    d/dt(cell_spleen) <- cl_endocytosis * v_spleen_cellular * cspli - cl_exocytosis * v_spleen_cellular * csplc -
      kdegr_e * v_spleen_cellular * csplc
    d/dt(int_spleen) <- clph_spleen * satspl * vp_spleen - kdegr_e * int_spleen

    # --- Liver (dual input: hepatic artery from lung and portal vein from spleen)
    d/dt(vp_liver) <- q_liver * clunv + (q_spleen - q_lymph_spleen) * csplv -
      ((q_liver - q_lymph_liver) + (q_spleen - q_lymph_spleen)) * clivv - (1 - reflection_vascular) * q_lymph_liver * clivv -
      clph_liver * satliv * vp_liver - cl_endocytosis * vlive * clivv + cl_exocytosis * vlive * clivi
    d/dt(is_liver) <- (1 - reflection_vascular) * q_lymph_liver * clivv - (1 - reflection_lymph) * q_lymph_liver * clivi +
      cl_endocytosis * vlive * clivv - cl_endocytosis * v_liver_cellular * clivi + cl_exocytosis * v_liver_cellular * clivc -
      cl_exocytosis * vlive * clivi
    d/dt(cell_liver) <- cl_endocytosis * v_liver_cellular * clivi - cl_exocytosis * v_liver_cellular * clivc -
      kdegr_e * v_liver_cellular * clivc
    d/dt(int_liver) <- clph_liver * satliv * vp_liver - kdegr_e * int_liver

    # --- Remainder (lumped other organs; no host-response pool)
    d/dt(vp_remainder) <- q_remainder * clunv - (q_remainder - q_lymph_remainder) * cremv -
      (1 - reflection_vascular) * q_lymph_remainder * cremv - cl_endocytosis * vreme * cremv + cl_exocytosis * vreme * cremi
    d/dt(is_remainder) <- (1 - reflection_vascular) * q_lymph_remainder * cremv - (1 - reflection_lymph) * q_lymph_remainder * cremi +
      cl_endocytosis * vreme * cremv - cl_endocytosis * vremc * cremi + cl_exocytosis * vremc * cremc -
      cl_exocytosis * vreme * cremi
    d/dt(cell_remainder) <- cl_endocytosis * vremc * cremi - cl_exocytosis * vremc * cremc

    # --- Lymph node: collects interstitial drainage, returns to plasma
    d/dt(lymph) <- (1 - reflection_lymph) * q_lymph_lung * cluni + (1 - reflection_lymph) * q_lymph_spleen * cspli +
      (1 - reflection_lymph) * q_lymph_liver * clivi + (1 - reflection_lymph) * q_lymph_remainder * cremi - q_lymph_total * clym

    # ================================================================
    # Observations. Tissue titres are whole-organ homogenates (PFU/g), i.e. the
    # total organ amount -- vascular + interstitial + cellular + host-response --
    # over the whole organ volume (tissue density 1 g/mL). Plasma is PFU/mL.
    # ================================================================
    Cc      <- cpl
    Clung   <- (vp_lung + is_lung + cell_lung + int_lung) / v_lung
    Cliver  <- (vp_liver + is_liver + cell_liver + int_liver) / v_liver
    Cspleen <- (vp_spleen + is_spleen + cell_spleen + int_spleen) / v_spleen

    # Total phage in the system, for the vignette mass-balance check (set clp_e,
    # kdegr_e and kdegrlun_e to zero and this must hold at the administered dose).
    amt_total <- plasma + lymph +
      vp_lung + is_lung + cell_lung + int_lung +
      vp_spleen + is_spleen + cell_spleen + int_spleen +
      vp_liver + is_liver + cell_liver + int_liver +
      vp_remainder + is_remainder + cell_remainder

    Cc      ~ lnorm(expSd)
    Clung   ~ lnorm(expSd_Clung)
    Cliver  ~ lnorm(expSd_Cliver)
    Cspleen ~ lnorm(expSd_Cspleen)
  })
}
