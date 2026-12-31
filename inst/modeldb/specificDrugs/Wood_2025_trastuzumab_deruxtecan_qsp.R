Wood_2025_trastuzumab_deruxtecan_qsp <- function() {
  description <- paste(
    "QSP. Wood 2025 mechanistic model of antibody-drug conjugate (ADC)",
    "efficacy in solid tumors, parametrized for trastuzumab deruxtecan",
    "(T-DXd) with the released payload DXd represented by exatecan PK. A",
    "single flag-switched ODE system (21 states) reproduces the paper's",
    "three related models: the One-Cell Type Model (flag_one_cell = 1,",
    "flag_recruitment = 0; homogeneous antigen-positive tumor), the",
    "Independent Growth Bystander Model (flag_one_cell = 0,",
    "flag_recruitment = 0; cancer-targeting ADC with heterogeneous",
    "expression, antigen-positive and antigen-negative cancer cells growing",
    "independently), and the Recruitment Bystander Model (flag_one_cell = 0,",
    "flag_recruitment = 1; stroma-targeting ADC, antigen-positive stromal",
    "cells recruited by antigen-negative cancer cells). Both ADC and payload",
    "use two-compartment PK (different volumes each); tumor disposition adds",
    "Krogh-cylinder plasma-tumor permeation, bivalent target binding with",
    "avidity (singly- and doubly-bound ADC), internalization, intracellular",
    "degradation / payload release, concentration-gradient payload diffusion",
    "across cell membranes (bystander killing), spontaneous linker",
    "deconjugation with an average-DAR state, and exponential-linear tumor",
    "growth with a four-stage non-proliferative damaged-cell transit chain",
    "(Lobo-Balthasar-type delayed kill). Deterministic: literature-sourced",
    "fixed parameters, no IIV and no residual error. States are amounts",
    "(nanomole for drug species, cell counts for cell states); tumor volume",
    "is derived from total cell number. Structure and every parameter value",
    "are taken from the authors' deposited SimBiology project (S1 Model",
    "File) and S1 Text Table D; see the vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Wood NE, Cengiz A, Gao M, Ratushny AV, Straube R.",
    "Mechanistic modeling suggests stroma-targeting antibody-drug conjugates",
    "as an alternative to cancer-targeting in cases of heterogeneous target",
    "expression. PLoS Comput Biol. 2025;21(8):e1012839.",
    "doi:10.1371/journal.pcbi.1012839"
  )
  vignette <- "Wood_2025_trastuzumab_deruxtecan_qsp"
  units <- list(time = "h", dosing = "nmol", concentration = "nM")
  dosing <- "A_ce"

  # Scenario flags and mechanistic ODE states are paper-specific QSP names,
  # not nlmixr2lib canonical compartments.
  paper_specific_compartments <- c(
    "A_ce",
    "A_pe",
    "P_ce",
    "P_pe",
    "A_tu",
    "T_tu",
    "AT_tu",
    "ATT_tu",
    "A_int_tu",
    "P_tu",
    "P_int_tu",
    "P_int_Ag_neg_tu",
    "cell_tu",
    "cell_2_tu",
    "cell_3_tu",
    "cell_4_tu",
    "cell_Ag_neg_tu",
    "cell_2_Ag_neg_tu",
    "cell_3_Ag_neg_tu",
    "cell_4_Ag_neg_tu",
    "Average_DAR"
  )
  paper_specific_parameters <- c(
    "flag_one_cell",
    "flag_recruitment",
    "k_exp",
    "k_lin",
    "kon2d",
    "kon3d",
    "pmemb",
    "pmemb_agneg",
    "vce_adc",
    "vce_pay",
    "vpe_adc",
    "vpe_pay",
    "her2_per_cell",
    "ratio_agneg_agpos",
    "perm_capillary_adc",
    "perm_capillary_payload"
  )

  covariateData <- list()

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Verified against S1 Text Table A (State variables) and
  # the deposited SimBiology reactions.
  compartmentData <- list(
    A_ce = list(analyte = "T-DXd (ADC)", units = "nmol", specimen = "plasma", verified = TRUE),
    A_pe = list(analyte = "T-DXd (ADC)", units = "nmol", specimen = "tissue", verified = TRUE),
    P_ce = list(analyte = "DXd (payload)", units = "nmol", specimen = "plasma", verified = TRUE),
    P_pe = list(analyte = "DXd (payload)", units = "nmol", specimen = "tissue", verified = TRUE),
    A_tu = list(analyte = "T-DXd (free ADC)", units = "nmol", specimen = "tumor", verified = TRUE),
    T_tu = list(analyte = "HER2 target", units = "nmol", specimen = "tumor", verified = TRUE),
    AT_tu = list(analyte = "ADC-target complex (singly bound)", units = "nmol", specimen = "tumor", verified = TRUE),
    ATT_tu = list(
      analyte = "ADC-target-target complex (doubly bound)",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    A_int_tu = list(analyte = "internalized ADC", units = "nmol", specimen = "tumor", verified = TRUE),
    P_tu = list(analyte = "DXd (extracellular payload)", units = "nmol", specimen = "tumor", verified = TRUE),
    P_int_tu = list(
      analyte = "DXd (intracellular payload, Ag+ cells)",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    P_int_Ag_neg_tu = list(
      analyte = "DXd (intracellular payload, Ag- cells)",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    cell_tu = list(analyte = "cycling Ag+ cells", units = "cell", specimen = "tumor", verified = TRUE),
    cell_2_tu = list(analyte = "damaged Ag+ cells (stage 2)", units = "cell", specimen = "tumor", verified = TRUE),
    cell_3_tu = list(analyte = "damaged Ag+ cells (stage 3)", units = "cell", specimen = "tumor", verified = TRUE),
    cell_4_tu = list(analyte = "damaged Ag+ cells (stage 4)", units = "cell", specimen = "tumor", verified = TRUE),
    cell_Ag_neg_tu = list(analyte = "cycling Ag- cells", units = "cell", specimen = "tumor", verified = TRUE),
    cell_2_Ag_neg_tu = list(
      analyte = "damaged Ag- cells (stage 2)",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    cell_3_Ag_neg_tu = list(
      analyte = "damaged Ag- cells (stage 3)",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    cell_4_Ag_neg_tu = list(
      analyte = "damaged Ag- cells (stage 4)",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    Average_DAR = list(
      analyte = "average drug-to-antibody ratio",
      units = "dimensionless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (in silico; parameters from literature and preclinical data)",
    n_subjects = 1L,
    disease_state = "HER2-expressing solid tumor (model parametrized for trastuzumab deruxtecan)",
    dose_range = "5.4 mg/kg IV Q3W (reference regimen; body mass 80 kg -> ~2811 nmol per dose)",
    notes = paste(
      "Not a fitted population model: a deterministic mechanistic / QSP model",
      "parametrized from literature values for T-DXd (S1 Text Table D). ADC",
      "disposition parameters are trastuzumab-like; the released payload DXd",
      "lacks standalone clinical PK, so exatecan PK is used in its place",
      "(Model parametrization, S1 Text Table D). Tumor killing parameters are",
      "from the T-DXd / NCI-N87 cell line."
    )
  )

  ini({
    # ---- Scenario flags (switch between the paper's three models) ---------
    # One-Cell Type Model is the default (Fig 2A). Override via rxSolve
    # params to obtain the bystander models:
    #   Independent Growth Bystander: flag_one_cell = 0, flag_recruitment = 0
    #   Recruitment Bystander:        flag_one_cell = 0, flag_recruitment = 1
    flag_one_cell <- fixed(1)
    label("One-Cell Type Model selector, 1 = on (unitless)") # S1 Text 1.8
    flag_recruitment <- fixed(0)
    label("Recruitment Bystander Model selector, 1 = on (unitless)") # S1 Text 1.8

    # ---- ADC (trastuzumab-like) two-compartment PK, ref [7] --------------
    vce_adc <- fixed(2.77)
    label("ADC central volume (L)") # Table D 'Vce,A'
    vpe_adc <- fixed(5.16)
    label("ADC peripheral volume (L)") # Table D 'Vpe,A'
    cl_adc <- fixed(0.0175)
    label("ADC clearance (L/h)") # Table D 'CLA' = 0.421 L/day
    q_adc <- fixed(0.0083)
    label("ADC intercompartmental clearance (L/h)") # Table D 'QA' = 0.199 L/day

    # ---- Payload (DXd via exatecan) two-compartment PK, ref [8] -----------
    vce_pay <- fixed(10.9)
    label("Payload central volume (L)") # Table D 'Vce,E'
    vpe_pay <- fixed(29.79)
    label("Payload peripheral volume (L)") # Table D 'Vpe,E'
    cl_pay <- fixed(2.78)
    label("Payload clearance (L/h)") # Table D 'CLE' = 1.39 L/h/m^2
    q_pay <- fixed(7.45)
    label("Payload intercompartmental clearance (L/h)") # Table D 'QE'

    # ---- Binding, internalization, degradation ---------------------------
    kon3d <- fixed(2.556)
    label("ADC 3D target binding rate, first step (1/nM/h)") # Table D 'kon,3d'
    kon2d <- fixed(731.7)
    label("ADC 2D cross-linking (avidity) rate (um^2/molecule/h)") # Table D 'kon,2d', computed from kon,3d
    koff <- fixed(1.26)
    label("ADC-target off rate (1/h)") # Table D 'koff'
    kint <- fixed(0.1188)
    label("HER2 net internalization rate (1/h)") # Table D 'kint'
    kdeg <- fixed(0.4572)
    label("Linker cleavage plus antibody degradation rate (1/h)") # Table D 'kdeg'
    kdec <- fixed(0)
    label("Spontaneous linker deconjugation rate (1/h)") # Table D 'kdc'; 0 except Fig 4

    # ---- Permeability ----------------------------------------------------
    perm_capillary_adc <- fixed(10.8)
    label("ADC permeability across tumor capillary (um/h)") # Table D 'PA'
    perm_capillary_payload <- fixed(3600)
    label("Payload permeability across tumor capillary (um/h)") # Table D 'PE'
    pmemb <- fixed(123.2)
    label("Payload permeability across Ag+ cell membrane (um/h)") # Table D 'PE,c'
    pmemb_agneg <- fixed(123.2)
    label("Payload permeability across Ag- cell membrane (um/h)") # Table D 'PE,c-'

    # ---- Tumor geometry / physiology -------------------------------------
    r_krogh <- fixed(75)
    label("Krogh cylinder radius (um)") # Table D 'RKrogh'
    r_capillary <- fixed(8)
    label("Capillary radius (um)") # Table D 'Rcap'
    v_tumor_cell <- fixed(2e-12)
    label("Tumor cell volume (L/cell)") # Table D 'Vcell'
    her2_per_cell <- fixed(1e6)
    label("HER2 target number per cell (molecule/cell)") # Table D 'rho'
    void_frac_adc <- fixed(0.24)
    label("Tumor void fraction for ADC (fraction)") # Table D 'epsilon_ADC'
    void_frac_payload <- fixed(0.44)
    label("Tumor void fraction for payload (fraction)") # Table D 'epsilon_E'

    # ---- Tumor growth (exponential-linear) -------------------------------
    k_exp <- fixed(0.0012)
    label("Exponential tumor growth rate (1/h)") # Table D 'kd,exp'
    k_lin <- fixed(2.5875e-5)
    label("Linear tumor growth rate (L/h)") # Table D 'kd,lin'; SimBiology value
    pow_growth_switch <- fixed(20)
    label("Exponential-to-linear growth switch sharpness (unitless)") # Table D 'psi'

    # ---- Cell killing (Hill) and damaged-cell transit --------------------
    # Log-transformed per nlmixr2lib convention for a maximum-rate parameter.
    lvmax <- fixed(log(0.01))
    label("Log maximum killing rate, Ag+ cells (1/h)") # Table D 'vmax'; T-DXd N87
    lvmax_Agneg <- fixed(log(0.01))
    label("Log maximum killing rate, Ag- cells (1/h)") # Table D 'vmax,-'
    hill_n <- fixed(2)
    label("Hill coefficient, Ag+ cell killing (unitless)") # Table D 'n'
    hill_n_Agneg <- fixed(2)
    label("Hill coefficient, Ag- cell killing (unitless)") # Table D 'n-'
    ic50 <- fixed(2.7e-11)
    label("Payload amount per Ag+ cell for half-maximal killing (nmol/cell)") # Table D 'IC50'
    ic50_agneg <- fixed(2.7e-11)
    label("Payload amount per Ag- cell for half-maximal killing (nmol/cell)") # Table D 'IC50-'
    ktr <- fixed(0.25)
    label("Damaged-cell transit rate, Ag+ cells (1/h)") # Table D 'kt'
    ktr_agneg <- fixed(0.25)
    label("Damaged-cell transit rate, Ag- cells (1/h)") # Table D 'kt'

    # ---- Average DAR and tumor initial condition -------------------------
    mdar <- fixed(8)
    label("Starting drug-to-antibody ratio (unitless)") # Table D 'gamma0'
    v_tumor_initial <- fixed(0.0016)
    label("Initial tumor volume (L)") # Table D 'Vtu,0'
    ratio_agneg_agpos <- fixed(4)
    label("Initial Ag-:Ag+ ratio, bystander models (unitless)") # Table D 'delta'
  })

  model({
    # --- Physical constants (S1 Text Table D footnotes / unit conversions)
    mol_per_nmol <- 6.023e14 # molecules per nanomole (Avogadro x 1e-9)
    L_per_um3 <- 1e-15 # liters per cubic micrometer
    pi_ <- 3.141592653589793

    # --- Cell geometry (constant): Vcell = (4/3) pi Rcell^3 ---------------
    cell_radius <- (3 * v_tumor_cell / (4 * pi_ * L_per_um3))^(1 / 3) # um
    surf_per_cell <- 4 * pi_ * cell_radius^2 # um^2/cell

    # --- Cell pools and tumor volume -------------------------------------
    Agpos_total <- cell_tu + cell_2_tu + cell_3_tu + cell_4_tu
    Agneg_total <- cell_Ag_neg_tu + cell_2_Ag_neg_tu + cell_3_Ag_neg_tu + cell_4_Ag_neg_tu
    cells_total <- Agpos_total + Agneg_total
    Vtu <- cells_total * v_tumor_cell / (1 - void_frac_payload) # tumor volume (L)
    surf_Agpos_total <- surf_per_cell * Agpos_total

    # --- PK micro-constants ----------------------------------------------
    kel_ADC <- cl_adc / vce_adc
    kel_pay <- cl_pay / vce_pay

    # --- Krogh-cylinder plasma<->tumor permeation ------------------------
    perm_pl_ADC <- 2 * perm_capillary_adc * r_capillary / r_krogh^2 * (Vtu / vce_adc)
    perm_tu_ADC <- 2 * perm_capillary_adc * r_capillary / r_krogh^2 * (1 / void_frac_adc)
    perm_pl_pay <- 2 * perm_capillary_payload * r_capillary / r_krogh^2 * (Vtu / vce_pay)
    perm_tu_pay <- 2 * perm_capillary_payload * r_capillary / r_krogh^2 * (1 / void_frac_payload)

    # --- Intracellular payload per cell and Hill killing -----------------
    # flag_one_cell guard keeps the Ag- denominator nonzero in the One-Cell
    # Type Model, where no Ag- cells exist (S1 Model File).
    vmax <- exp(lvmax)
    vmax_Agneg <- exp(lvmax_Agneg)
    Pint_per_cell <- P_int_tu / Agpos_total
    Pint_Agneg_per_cell <- P_int_Ag_neg_tu / (Agneg_total + flag_one_cell)
    kill <- vmax * Pint_per_cell^hill_n / (Pint_per_cell^hill_n + ic50^hill_n)
    kill_Agneg <- vmax_Agneg * Pint_Agneg_per_cell^hill_n_Agneg /
      (Pint_Agneg_per_cell^hill_n_Agneg + ic50_agneg^hill_n_Agneg)

    # --- Fraction of cells in the terminal damaged stage -----------------
    frac4 <- cell_4_tu / Agpos_total
    frac4_Agneg <- cell_4_Ag_neg_tu / (Agneg_total + flag_one_cell)

    # --- Exponential-linear growth rate ----------------------------------
    k_double <- k_exp / (1 + ((k_exp * Vtu) / k_lin)^pow_growth_switch)^(1 / pow_growth_switch)
    k_double_Agpos <- (1 - flag_recruitment) * k_double +
      flag_recruitment * (k_double / ratio_agneg_agpos)
    # Ag+ growth is driven by its own number (One-Cell / Independent) or by
    # the Ag- cancer-cell number (Recruitment stroma model), S1 Text 1.6.
    growth_drive <- (1 - flag_recruitment) * cell_tu +
      flag_recruitment * cell_Ag_neg_tu

    # --- Reaction fluxes --------------------------------------------------
    # Target binding: first step (3D) and crosslinking (2D avidity).
    bind1 <- 2 * kon3d / (Vtu * void_frac_adc) * A_tu * T_tu - koff * AT_tu
    bind2 <- kon2d * mol_per_nmol / surf_Agpos_total * AT_tu * T_tu - 2 * koff * ATT_tu
    # Plasma<->tumor permeation (net into tumor).
    pADC <- perm_pl_ADC * A_ce - perm_tu_ADC * A_tu
    pPay <- perm_pl_pay * P_ce - perm_tu_pay * P_tu
    # Central<->peripheral distribution (net into peripheral).
    dADC <- q_adc / vce_adc * A_ce - q_adc / vpe_adc * A_pe
    dPay <- q_pay / vce_pay * P_ce - q_pay / vpe_pay * P_pe
    # Payload diffusion across cell membranes (down the concentration gradient).
    memb <- 3 * pmemb / cell_radius *
      ((1 - void_frac_payload) * (Agpos_total / cells_total) * P_tu / void_frac_payload - P_int_tu)
    memb_Agneg <- 3 * pmemb_agneg / cell_radius *
      ((1 - void_frac_payload) * (Agneg_total / cells_total) * P_tu / void_frac_payload - P_int_Ag_neg_tu)

    # --- PK ODEs (S1 Text 1.5.3) -----------------------------------------
    d/dt(A_ce) <- -pADC - dADC - kel_ADC * A_ce
    d/dt(A_pe) <- dADC
    d/dt(P_ce) <- -pPay - dPay + kdec * A_ce * Average_DAR - kel_pay * P_ce
    d/dt(P_pe) <- dPay + kdec * A_pe * Average_DAR

    # --- Tumor ADC / target / payload ODEs (S1 Text 1.5.1, 1.6) ----------
    d/dt(A_tu) <- pADC - bind1 +
      frac4 * ktr * (A_int_tu + AT_tu + ATT_tu)
    d/dt(T_tu) <- -bind1 - bind2 + kint * AT_tu + 2 * kint * ATT_tu -
      frac4 * ktr * T_tu +
      k_double_Agpos * growth_drive * her2_per_cell / mol_per_nmol
    d/dt(AT_tu) <- bind1 - bind2 - kint * AT_tu - frac4 * ktr * AT_tu
    d/dt(ATT_tu) <- bind2 - kint * ATT_tu - frac4 * ktr * ATT_tu
    d/dt(A_int_tu) <- kint * AT_tu + kint * ATT_tu - kdeg * A_int_tu -
      frac4 * ktr * A_int_tu
    d/dt(P_tu) <- pPay + kdec * Average_DAR * (A_tu + AT_tu + ATT_tu) -
      memb + frac4 * ktr * P_int_tu -
      memb_Agneg + frac4_Agneg * ktr_agneg * P_int_Ag_neg_tu
    d/dt(P_int_tu) <- kdeg * A_int_tu * Average_DAR + memb -
      frac4 * ktr * P_int_tu + kdec * A_int_tu * Average_DAR
    d/dt(P_int_Ag_neg_tu) <- memb_Agneg - frac4_Agneg * ktr_agneg * P_int_Ag_neg_tu

    # --- Ag+ cell dynamics: kill transit + exponential-linear growth -----
    d/dt(cell_tu) <- -kill * cell_tu + k_double_Agpos * growth_drive
    d/dt(cell_2_tu) <- kill * cell_tu - ktr * cell_2_tu
    d/dt(cell_3_tu) <- ktr * cell_2_tu - ktr * cell_3_tu
    d/dt(cell_4_tu) <- ktr * cell_3_tu - ktr * cell_4_tu

    # --- Ag- cell dynamics (bystander models; flag_one_cell = 0) ---------
    d/dt(cell_Ag_neg_tu) <- -kill_Agneg * cell_Ag_neg_tu +
      (1 - flag_one_cell) * k_double * cell_Ag_neg_tu
    d/dt(cell_2_Ag_neg_tu) <- kill_Agneg * cell_Ag_neg_tu - ktr * cell_2_Ag_neg_tu
    d/dt(cell_3_Ag_neg_tu) <- ktr * cell_2_Ag_neg_tu - ktr * cell_3_Ag_neg_tu
    d/dt(cell_4_Ag_neg_tu) <- ktr * cell_3_Ag_neg_tu - ktr * cell_4_Ag_neg_tu

    # --- Average DAR decay by linker deconjugation (S1 Text 1.5.2) -------
    # The discrete DAR rise at each dose (S1 Text Eq 13) is a no-op while
    # kdc = 0 (the default), so it is omitted here; see vignette Errata.
    d/dt(Average_DAR) <- -kdec * Average_DAR

    # --- Initial conditions (S1 Text 1.7) --------------------------------
    cell_vol_init <- v_tumor_initial * (1 - void_frac_payload)
    cell_Agpos_init <- (1 - flag_one_cell) * (1 / (ratio_agneg_agpos + 1)) * (cell_vol_init / v_tumor_cell) +
      flag_one_cell * (cell_vol_init / v_tumor_cell)
    cell_Agneg_init <- (1 - flag_one_cell) * (ratio_agneg_agpos / (ratio_agneg_agpos + 1)) * (cell_vol_init / v_tumor_cell)
    cell_tu(0) <- cell_Agpos_init
    cell_Ag_neg_tu(0) <- cell_Agneg_init
    T_tu(0) <- cell_Agpos_init * her2_per_cell / mol_per_nmol
    Average_DAR(0) <- mdar

    # --- Derived outputs (deterministic; no residual-error model) --------
    tumor_volume <- Vtu # tumor volume (L)
    Cadc <- A_ce / vce_adc # ADC plasma concentration (nM)
    Cpay <- P_ce / vce_pay # payload plasma concentration (nM)
    frac_Agpos <- Agpos_total / cells_total # Ag+ fraction of all tumor cells
  })
}
