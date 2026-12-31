OHara_2011_ventricularAP_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic electrophysiological model of the undiseased human",
    "cardiac ventricular myocyte action potential and Ca2+ cycling (O'Hara-",
    "Rudy dynamic, ORd 2011): 41 ODEs covering transmembrane voltage (Vm),",
    "8 intracellular ion concentrations (myoplasmic and subspace Na+, K+,",
    "Ca2+; network and junctional SR Ca2+), 29 ion-channel gating variables",
    "across 15 sarcolemmal currents (fast and late INa, Ito, ICaL/ICaNa/ICaK,",
    "IKr, IKs, IK1, myoplasmic and subspace INaCa, INaK, INab, ICab, IKb,",
    "IpCa), 2 RyR SR Ca2+ release flux states (Jrelnp, Jrelp), and CaMKII",
    "autophosphorylation/trapping (CaMKt). Transmural heterogeneity is",
    "selected via celltype (0 = endocardial, 1 = epicardial, 2 = M cell).",
    "Default initial conditions are the 1 Hz steady-state diastolic",
    "endocardial state (Text S1 p. 5); periodic pacing is driven by a",
    "rectangular K+-carried current stimulus Istim (-80 uA/uF for 0.5 ms",
    "every stim_cl ms; set stim_amp = 0 for quiescence). Deterministic:",
    "no IIV or residual error. Time in ms, voltage in mV, ion concentrations",
    "in mM, currents in uA/uF (= mV/ms).",
    sep = " "
  )
  reference <- paste(
    "O'Hara T, Virag L, Varro A, Rudy Y (2011).",
    "Simulation of the Undiseased Human Cardiac Ventricular Action Potential:",
    "Model Formulation and Experimental Validation.",
    "PLoS Comput Biol 7(5):e1002061. doi:10.1371/journal.pcbi.1002061.",
    "PMID: 21637795. PMCID: PMC3102752.",
    "Equations and parameters are from Supplement Text S1",
    "(10.1371/journal.pcbi.1002061.s001, with PLOS Publisher's Note of",
    "2011-09-14 correcting Text S1 d[K+]i/dt IKb, d[Na+]i/dt INa+INaL, and",
    "GNaCa units) and the authors' official MATLAB (model.m, main.m) and C++",
    "(main.cpp) code distributed via http://rudylab.wustl.edu.",
    sep = " "
  )
  vignette <- "OHara_2011_ventricularAP_qsp"

  units <- list(
    time = "ms",
    dosing = "(no drug dosing; periodic rectangular current stimulus Istim in uA/uF = mV/ms)",
    concentration = "mM"
  )

  # All 41 states are mechanistic cardiac electrophysiology variables
  # (transmembrane voltage, intracellular ion concentrations, ion-channel
  # gating probabilities, RyR release fluxes, and CaMKII trapping fraction);
  # none maps onto a canonical PK compartment role. State names follow the
  # authors' official MATLAB/C++ implementation (with Vm from Text S1 p. 16
  # for membrane potential to avoid colliding with volume notation).
  paper_specific_compartments <- c(
    "Vm",
    "nai",
    "nass",
    "ki",
    "kss",
    "cai",
    "cass",
    "cansr",
    "cajsr",
    "m",
    "hf",
    "hs",
    "j",
    "hsp",
    "jp",
    "mL",
    "hL",
    "hLp",
    "a",
    "iF",
    "iS",
    "ap",
    "iFp",
    "iSp",
    "d",
    "ff",
    "fs",
    "fcaf",
    "fcas",
    "jca",
    "nca",
    "ffp",
    "fcafp",
    "xrf",
    "xrs",
    "xs1",
    "xs2",
    "xk1",
    "Jrelnp",
    "Jrelp",
    "CaMKt"
  )
  paper_specific_parameters <- c(
    "a_camk",
    "a_rel_factor",
    "b_camk",
    "bslmax",
    "bsrmax",
    "bt_rel",
    "camko",
    "conc_calcium_extracellular",
    "cell_len",
    "cell_rad",
    "celltype",
    "cmdnmax",
    "csqnmax",
    "f_electrical_distance_nak",
    "djup_camk",
    "dkm_plb",
    "ep_nak",
    "f_vjsr",
    "f_vmyo",
    "f_vnsr",
    "f_vss",
    "conductance_ik1",
    "conductance_ikb",
    "conductance_ikr",
    "conductance_iks",
    "conductance_ina_fast",
    "conductance_ina_late",
    "conductance_incx",
    "current_max_ipca",
    "conductance_ito",
    "init_a",
    "init_ap",
    "init_cai",
    "init_cajsr",
    "init_camkt",
    "init_cansr",
    "init_cass",
    "init_d",
    "init_fcaf",
    "init_fcafp",
    "init_fcas",
    "init_ff",
    "init_ffp",
    "init_fs",
    "init_hf",
    "init_hl",
    "init_hlp",
    "init_hs",
    "init_hsp",
    "init_if",
    "init_ifp",
    "init_is",
    "init_isp",
    "init_j",
    "init_jca",
    "init_jp",
    "init_jrelnp",
    "init_jrelp",
    "init_ki",
    "init_kss",
    "init_m",
    "init_ml",
    "init_nai",
    "init_nass",
    "init_nca",
    "init_vm",
    "init_xk1",
    "init_xrf",
    "init_xrs",
    "init_xs1",
    "init_xs2",
    "jleak_max",
    "jup_max",
    "k1m_nak",
    "k1p_nak",
    "k2m_nak",
    "k2p_nak",
    "k3m_nak",
    "k3p_nak",
    "k4m_nak",
    "k4p_nak",
    "kasymm",
    "kcaoff",
    "kcaon",
    "khp_nak",
    "kki_nak",
    "kko_nak",
    "kmgatp",
    "knai0",
    "knao0",
    "knap_nak",
    "conc_potassium_extracellular",
    "kxkur_nak",
    "mgadp",
    "mgatp",
    "conc_sodium_extracellular",
    "nsr_bar",
    "permeability_ical",
    "permeability_icab",
    "const_pi",
    "ratio_permeability_na_k",
    "permeability_inab",
    "current_max_inak",
    "charge_ca_incx",
    "charge_na_incx",
    "ratio_area_capacitive_geometric",
    "stim_amp",
    "stim_cl",
    "stim_dur",
    "stim_start",
    "trpnmax",
    "k_translocation_ca_incx",
    "k_translocation_na_incx",
    "wnaca"
  )

  compartmentData <- list(
    Vm = list(analyte = "transmembrane voltage", units = "mV", specimen = "not applicable", verified = TRUE),
    nai = list(analyte = "myoplasmic sodium ion (Na+)", units = "mM", specimen = "tissue", verified = TRUE),
    nass = list(analyte = "subspace sodium ion (Na+)", units = "mM", specimen = "tissue", verified = TRUE),
    ki = list(analyte = "myoplasmic potassium ion (K+)", units = "mM", specimen = "tissue", verified = TRUE),
    kss = list(analyte = "subspace potassium ion (K+)", units = "mM", specimen = "tissue", verified = TRUE),
    cai = list(analyte = "myoplasmic free calcium ion (Ca2+)", units = "mM", specimen = "tissue", verified = TRUE),
    cass = list(analyte = "subspace free calcium ion (Ca2+)", units = "mM", specimen = "tissue", verified = TRUE),
    cansr = list(
      analyte = "network sarcoplasmic reticulum calcium ion (Ca2+)",
      units = "mM",
      specimen = "tissue",
      verified = TRUE
    ),
    cajsr = list(
      analyte = "junctional sarcoplasmic reticulum free calcium ion (Ca2+)",
      units = "mM",
      specimen = "tissue",
      verified = TRUE
    ),
    m = list(analyte = "fast INa activation gate", units = "fraction", specimen = "not applicable", verified = TRUE),
    hf = list(
      analyte = "fast INa fast inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    hs = list(
      analyte = "fast INa slow inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    j = list(
      analyte = "fast INa recovery from inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    hsp = list(
      analyte = "CaMK-phosphorylated fast INa slow inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    jp = list(
      analyte = "CaMK-phosphorylated fast INa recovery gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    mL = list(analyte = "late INa activation gate", units = "fraction", specimen = "not applicable", verified = TRUE),
    hL = list(analyte = "late INa inactivation gate", units = "fraction", specimen = "not applicable", verified = TRUE),
    hLp = list(
      analyte = "CaMK-phosphorylated late INa inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    a = list(analyte = "Ito activation gate", units = "fraction", specimen = "not applicable", verified = TRUE),
    iF = list(analyte = "Ito fast inactivation gate", units = "fraction", specimen = "not applicable", verified = TRUE),
    iS = list(analyte = "Ito slow inactivation gate", units = "fraction", specimen = "not applicable", verified = TRUE),
    ap = list(
      analyte = "CaMK-phosphorylated Ito activation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    iFp = list(
      analyte = "CaMK-phosphorylated Ito fast inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    iSp = list(
      analyte = "CaMK-phosphorylated Ito slow inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    d = list(analyte = "ICaL activation gate", units = "fraction", specimen = "not applicable", verified = TRUE),
    ff = list(
      analyte = "ICaL fast voltage-dependent inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    fs = list(
      analyte = "ICaL slow voltage-dependent inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    fcaf = list(
      analyte = "ICaL fast Ca2+-dependent inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    fcas = list(
      analyte = "ICaL slow Ca2+-dependent inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    jca = list(
      analyte = "ICaL Ca2+-dependent inactivation recovery gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    nca = list(
      analyte = "ICaL Ca2+/calmodulin-bound fraction controlling CDI",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    ffp = list(
      analyte = "CaMK-phosphorylated ICaL fast voltage inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    fcafp = list(
      analyte = "CaMK-phosphorylated ICaL fast Ca2+ inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    xrf = list(analyte = "IKr fast activation gate", units = "fraction", specimen = "not applicable", verified = TRUE),
    xrs = list(analyte = "IKr slow activation gate", units = "fraction", specimen = "not applicable", verified = TRUE),
    xs1 = list(analyte = "IKs activation gate", units = "fraction", specimen = "not applicable", verified = TRUE),
    xs2 = list(analyte = "IKs deactivation gate", units = "fraction", specimen = "not applicable", verified = TRUE),
    xk1 = list(
      analyte = "IK1 time-dependent inactivation gate",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    Jrelnp = list(
      analyte = "non-phosphorylated RyR SR Ca2+ release flux",
      units = "mM/ms",
      specimen = "not applicable",
      verified = TRUE
    ),
    Jrelp = list(
      analyte = "CaMK-phosphorylated RyR SR Ca2+ release flux",
      units = "mM/ms",
      specimen = "not applicable",
      verified = TRUE
    ),
    CaMKt = list(
      analyte = "autophosphorylated (trapped) active CaMKII fraction",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 140,
    age_mean = "41 +/- 12 years",
    sex_female_pct = 44.3,
    disease_state = "Undiseased human donor hearts (healthy ventricular myocardium)",
    dose_range = paste(
      "No systemic drug PK. In vitro channel-block validation experiments",
      "(Figure 8, Methods p. 27) used E-4031 1 uM (70% IKr block), HMR-1556",
      "1 uM (90% IKs block), nisoldipine 1 uM (90% ICaL block), BaCl2 100 uM",
      "(90% IK1 block), ryanodine 5 uM (90% RyR block), mexiletine 10 uM",
      "(90% late INa block), and dofetilide 0.1 uM (85% IKr block, Figure 11).",
      sep = " "
    ),
    regions = "Hungary (University of Szeged donor heart program)",
    notes = paste(
      "Methods 'Characteristics of Human Tissue' (p. 26-27): data from 140",
      "undiseased donor hearts (78 male = 56%, 62 female = 44.3%; mean age",
      "41 +/- 12 years). Individual current patch-clamp datasets used subsets",
      "(N = 8-10 myocytes from 5-7 hearts per current); steady-state APD",
      "rate dependence used N = 140 hearts; S1-S2 restitution used N = 50",
      "hearts; quiescent single-beat AP parameters used N = 32 hearts.",
      "Model is deterministic (calibrated to mean channel kinetics and mRNA/",
      "protein transmural expression ratios); no IIV or residual error.",
      sep = " "
    )
  )

  ini({
    # All parameters are biophysical/calibrated constants from the authors'
    # published MATLAB/C++ code (model.m / main.cpp) and Supplement Text S1.
    # Because rxode2/nlmixr2lib unit-slot validation uses SI base symbols
    # (V, s, m, mol, J, K, Hz, M), electrophysiology units are converted to
    # exact SI equivalents inside the unit slot while preserving the original
    # electrophysiology notation in the label description:
    #   1 uA/uF = 1 mV/ms; 1 mS/uF = 1/ms; 1 uC/uF = 1 V; 1 C/mol = 1 J/(V*mol).

    # --- Protocol and transmural cell-type switches -------------------------
    celltype <- fixed(0); label("Transmural cell type, 0=endo 1=epi 2=M (unitless)") # model.m L3; Text S1 p. 19
    stim_amp <- fixed(-80.0); label("Stimulus current amplitude, uA/uF (mV/ms)") # model.m L448; Text S1 p. 5 (-80.0 uA/uF)
    stim_dur <- fixed(0.5); label("Stimulus pulse duration (ms)") # model.m L449; Text S1 p. 5 (0.5 ms)
    stim_start <- fixed(0.0); label("Start time of first stimulus pulse (ms)") # main.cpp L72 (start = 0 ms)
    stim_cl <- fixed(1000.0); label("Pacing cycle length, <=0 disables stimulus (ms)") # main.m L98; main.cpp L65 (CL = 1000 ms)

    # --- Extracellular ionic concentrations (Text S1 p. 5) ------------------
    conc_sodium_extracellular <- fixed(140.0); label("Extracellular Na+ concentration (mM)") # model.m L6; Text S1 p. 5
    conc_calcium_extracellular <- fixed(1.8); label("Extracellular Ca2+ concentration (mM)") # model.m L7; Text S1 p. 5
    conc_potassium_extracellular <- fixed(5.4); label("Extracellular K+ concentration (mM)") # model.m L8; Text S1 p. 5

    # --- Physical constants (model.m L11-13) --------------------------------
    gas_constant <- fixed(8314.0); label("Universal gas constant, mJ/(mol*K) (J/(kmol*K))") # model.m L11; main.cpp L143
    temp_k <- fixed(310.0); label("Absolute temperature, 37 degC (K)") # model.m L12; main.cpp L144
    faraday <- fixed(96485.0); label("Faraday constant, C/mol (J/(V*mol))") # model.m L13; main.cpp L145

    # --- Cell geometry (model.m L16-24; Text S1 p. 6) -----------------------
    cell_len <- fixed(0.01); label("Cylindrical myocyte length (cm)") # model.m L16 (L = 0.01 cm); Text S1 p. 6
    cell_rad <- fixed(0.0011); label("Cylindrical myocyte radius (cm)") # model.m L17 (rad = 0.0011 cm); Text S1 p. 6
    const_pi <- fixed(3.14); label("Pi approximation used in ORd geometry equations (unitless)") # model.m L18-19; main.cpp L150-151 (literal 3.14)
    ratio_area_capacitive_geometric <- fixed(2.0); label("Capacitive-to-geometric membrane area ratio (unitless)") # model.m L20 (Acap = 2*Ageo); Text S1 p. 6 (RCG = 2)
    f_vmyo <- fixed(0.68); label("Myoplasmic volume fraction of cell volume (fraction)") # model.m L21; Text S1 p. 6
    f_vnsr <- fixed(0.0552); label("Network SR volume fraction of cell volume (fraction)") # model.m L22; Text S1 p. 6
    f_vjsr <- fixed(0.0048); label("Junctional SR volume fraction of cell volume (fraction)") # model.m L23; Text S1 p. 6
    f_vss <- fixed(0.02); label("Subspace volume fraction of cell volume (fraction)") # model.m L24; Text S1 p. 6

    # --- Reversal potential permeability ratio (Text S1 p. 6) ---------------
    ratio_permeability_na_k <- fixed(0.01833); label("Na+/K+ permeability ratio for IKs reversal potential (unitless)") # model.m L90; Text S1 p. 6 (PR_Na,K)

    # --- CaMKII signaling constants (model.m L74-79; Text S1 p. 16) ---------
    km_camk <- fixed(0.15); label("Half-saturation CaMKactive for target phosphorylation (unitless)") # model.m L74 (KmCaMK); Text S1 p. 7-18
    a_camk <- fixed(0.05); label("CaMKII autophosphorylation rate constant (1/ms)") # model.m L76 (aCaMK); Text S1 p. 16
    b_camk <- fixed(0.00068); label("CaMKII dephosphorylation rate constant (1/ms)") # model.m L77 (bCaMK); Text S1 p. 16
    camko <- fixed(0.05); label("Equilibrium fraction of active CaMKII binding sites (fraction)") # model.m L78 (CaMKo); Text S1 p. 16
    km_cam <- fixed(0.0015); label("Half-saturation subspace Ca2+ for CaM binding (mM)") # model.m L79 (KmCaM); Text S1 p. 16

    # --- Maximal conductances, permeabilities, and pump rates (Endo base) ---
    conductance_ina_fast <- fixed(75.0); label("Maximal fast Na+ current conductance, mS/uF (1/ms)") # model.m L120; Text S1 p. 7 (GNa,fast = 75 mS/uF)
    conductance_ina_late <- fixed(0.0075); label("Maximal late Na+ current conductance, endo, mS/uF (1/ms)") # model.m L134; Text S1 p. 8 (GNa,late = 0.0075 mS/uF)
    conductance_ito <- fixed(0.02); label("Maximal transient outward K+ conductance, endo, mS/uF (1/ms)") # model.m L169; Text S1 p. 9 (Gto = 0.02 mS/uF)
    permeability_ical <- fixed(0.0001); label("L-type Ca2+ channel Ca2+ permeability, endo (cm/s)") # model.m L215; Text S1 p. 10 (PCa = 0.0001 cm/s)
    conductance_ikr <- fixed(0.046); label("Maximal rapid delayed rectifier K+ conductance, endo, mS/uF (1/ms)") # model.m L241; Text S1 p. 11 (GKr = 0.046 mS/uF)
    conductance_iks <- fixed(0.0034); label("Maximal slow delayed rectifier K+ conductance, endo, mS/uF (1/ms)") # model.m L257; Text S1 p. 12 (GKs = 0.0034 mS/uF)
    conductance_ik1 <- fixed(0.1908); label("Maximal inward rectifier K+ conductance, endo, mS/uF (1/ms)") # model.m L267; Text S1 p. 12 (GK1 = 0.1908 mS/uF)
    conductance_incx <- fixed(0.0008); label("Maximal Na+/Ca2+ exchanger scaling conductance, endo, uC/uF (V)") # model.m L326; Text S1 p. 14 + 2011-09-14 Publisher Note
    current_max_inak <- fixed(30.0); label("Maximal Na+/K+ ATPase current scaling factor, endo, uA/uF (mV/ms)") # model.m L417; Text S1 p. 15 (30)
    conductance_ikb <- fixed(0.003); label("Background K+ current conductance, endo, mS/uF (1/ms)") # model.m L427; Text S1 p. 16 (GKb = 0.003 mS/uF)
    permeability_inab <- fixed(3.75e-10); label("Background Na+ current permeability (cm/s)") # model.m L434; Text S1 p. 15 (3.75e-10 cm/s)
    permeability_icab <- fixed(2.5e-8); label("Background Ca2+ current permeability (cm/s)") # model.m L438; Text S1 p. 15 (2.5e-8 cm/s)
    current_max_ipca <- fixed(0.0005); label("Maximal sarcolemmal Ca2+ pump current, uA/uF (mV/ms)") # model.m L442; Text S1 p. 16 (GpCa = 0.0005)
    km_pca <- fixed(0.0005); label("Half-saturation myoplasmic Ca2+ for sarcolemmal Ca2+ pump (mM)") # model.m L443; Text S1 p. 16 (0.0005 mM)

    # --- INaCa kinetic constants (model.m L276-286, L321; Text S1 p. 12-14) --
    kd_na_first_incx <- fixed(15.0); label("INaCa intracellular/extracellular Na+ dissociation constant 1 (mM)") # model.m L276; Text S1 p. 12
    kd_na_second_incx <- fixed(5.0); label("INaCa Na+ dissociation constant 2 (mM)") # model.m L277; Text S1 p. 12
    kd_na_third_incx <- fixed(88.12); label("INaCa Na+ dissociation constant 3 (mM)") # model.m L278; Text S1 p. 12
    kasymm <- fixed(12.5); label("INaCa membrane symmetry parameter (unitless)") # model.m L279; Text S1 p. 12
    k_translocation_na_incx <- fixed(6.0e4); label("INaCa Na+ translocation rate constant (Hz)") # model.m L280; Text S1 p. 12
    k_translocation_ca_incx <- fixed(6.0e4); label("INaCa Ca2+ translocation rate constant (Hz)") # model.m L281; Text S1 p. 12
    wnaca <- fixed(5.0e3); label("INaCa coupled Na+/Ca2+ translocation rate constant (Hz)") # model.m L282; Text S1 p. 12
    kcaon <- fixed(1.5e6); label("INaCa Ca2+ binding rate constant (1/(mM*s))") # model.m L283; Text S1 p. 12 (k_Ca,on = 1.5e6)
    kcaoff <- fixed(5.0e3); label("INaCa Ca2+ unbinding rate constant (Hz)") # model.m L284; Text S1 p. 12
    charge_na_incx <- fixed(0.5224); label("INaCa Na+ voltage-dependence charge parameter (unitless)") # model.m L285; Text S1 p. 12
    charge_ca_incx <- fixed(0.1670); label("INaCa Ca2+ voltage-dependence charge parameter (unitless)") # model.m L286; Text S1 p. 12
    km_ca_act <- fixed(150.0e-6); label("INaCa allosteric Ca2+ activation half-saturation (mM)") # model.m L321; Text S1 p. 14

    # --- INaK kinetic constants (model.m L374-396; Text S1 p. 14) ------------
    k1p_nak <- fixed(949.5); label("INaK forward rate constant k1+ (Hz)") # model.m L374; Text S1 p. 14
    k1m_nak <- fixed(182.4); label("INaK reverse rate constant k1- (Hz/mM)") # model.m L375; Text S1 p. 14
    k2p_nak <- fixed(687.2); label("INaK forward rate constant k2+ (Hz)") # model.m L376; Text S1 p. 14
    k2m_nak <- fixed(39.4); label("INaK reverse rate constant k2- (Hz)") # model.m L377; Text S1 p. 14
    k3p_nak <- fixed(1899.0); label("INaK forward rate constant k3+ (Hz)") # model.m L378; Text S1 p. 14
    k3m_nak <- fixed(79300.0); label("INaK reverse rate constant k3- (Hz/mM^2)") # model.m L379; Text S1 p. 14
    k4p_nak <- fixed(639.0); label("INaK forward rate constant k4+ (Hz)") # model.m L380; Text S1 p. 14
    k4m_nak <- fixed(40.0); label("INaK reverse rate constant k4- (Hz)") # model.m L381; Text S1 p. 14
    knai0 <- fixed(9.073); label("INaK zero-voltage intracellular Na+ dissociation constant (mM)") # model.m L382; Text S1 p. 14
    knao0 <- fixed(27.78); label("INaK zero-voltage extracellular Na+ dissociation constant (mM)") # model.m L383; Text S1 p. 14
    f_electrical_distance_nak <- fixed(-0.1550); label("INaK voltage-dependence asymmetry parameter (unitless)") # model.m L384; Text S1 p. 14
    kki_nak <- fixed(0.5); label("INaK intracellular K+ dissociation constant (mM)") # model.m L387; Text S1 p. 14
    kko_nak <- fixed(0.3582); label("INaK extracellular K+ dissociation constant (mM)") # model.m L388; Text S1 p. 14
    mgadp <- fixed(0.05); label("Intracellular MgADP concentration for INaK (mM)") # model.m L389; Text S1 p. 14
    mgatp <- fixed(9.8); label("Intracellular MgATP concentration for INaK (mM)") # model.m L390; Text S1 p. 14
    kmgatp <- fixed(1.698e-7); label("INaK MgATP dissociation constant (mM)") # model.m L391; Text S1 p. 14
    h_nak <- fixed(1.0e-7); label("Proton concentration parameter in published ORd INaK (mM)") # model.m L392; Text S1 p. 14
    ep_nak <- fixed(4.2); label("Total inorganic phosphate concentration for INaK (mM)") # model.m L393; Text S1 p. 14
    khp_nak <- fixed(1.698e-7); label("INaK H+-phosphate dissociation constant (mM)") # model.m L394; Text S1 p. 14
    knap_nak <- fixed(224.0); label("INaK Na+-phosphate dissociation constant (mM)") # model.m L395; Text S1 p. 14
    kxkur_nak <- fixed(292.0); label("INaK K+-phosphate dissociation constant (mM)") # model.m L396; Text S1 p. 14

    # --- Intracellular diffusion, RyR release, SERCA uptake, NSR->JSR -------
    time_constant_diff_na <- fixed(2.0); label("Subspace-to-myoplasm Na+ diffusion time constant (ms)") # model.m L464; Text S1 p. 16
    time_constant_diff_k <- fixed(2.0); label("Subspace-to-myoplasm K+ diffusion time constant (ms)") # model.m L465; Text S1 p. 16
    time_constant_diff_ca <- fixed(0.2); label("Subspace-to-myoplasm Ca2+ diffusion time constant (ms)") # model.m L466; Text S1 p. 16
    bt_rel <- fixed(4.75); label("RyR Ca2+ release basal time constant parameter (ms)") # model.m L469 (bt = 4.75); Text S1 p. 17
    a_rel_factor <- fixed(0.5); label("RyR release amplitude factor relative to bt_rel (mM/(ms*mV))") # model.m L470 (a_rel = 0.5*bt; scale by 0.1 for 90% RyR block); Text S1 p. 17
    jup_max <- fixed(0.004375); label("SERCA maximal Ca2+ uptake rate, non-phosphorylated endo (mM/ms)") # model.m L499; Text S1 p. 17
    km_jup <- fixed(0.00092); label("SERCA Ca2+ half-saturation, non-phosphorylated (mM)") # model.m L499; Text S1 p. 17
    dkm_plb <- fixed(0.00017); label("CaMK-mediated reduction in SERCA Ca2+ Km (mM)") # model.m L500; Text S1 p. 17
    djup_camk <- fixed(1.75); label("CaMK-mediated fractional increase in SERCA Vmax (unitless)") # model.m L500 (2.75 = 1 + 1.75); Text S1 p. 17
    jleak_max <- fixed(0.0039375); label("NSR Ca2+ leak rate numerator constant (mM/ms)") # model.m L506; Text S1 p. 18
    nsr_bar <- fixed(15.0); label("NSR Ca2+ leak reference concentration (mM)") # model.m L506; Text S1 p. 18
    time_constant_nsr_jsr <- fixed(100.0); label("NSR-to-JSR Ca2+ translocation time constant (ms)") # model.m L510; Text S1 p. 18

    # --- Ca2+ buffer parameters (model.m L515-527; Text S1 p. 18) ------------
    cmdnmax <- fixed(0.05); label("Myoplasmic calmodulin total Ca2+ buffer concentration, endo (mM)") # model.m L515; Text S1 p. 18
    km_cmdn <- fixed(0.00238); label("Calmodulin Ca2+ dissociation constant (mM)") # model.m L519; Text S1 p. 18
    trpnmax <- fixed(0.07); label("Myoplasmic troponin total Ca2+ buffer concentration (mM)") # model.m L520; Text S1 p. 18
    km_trpn <- fixed(0.0005); label("Troponin Ca2+ dissociation constant (mM)") # model.m L521; Text S1 p. 18
    bsrmax <- fixed(0.047); label("Subspace anionic SR binding site concentration (mM)") # model.m L522; Text S1 p. 18
    km_bsr <- fixed(0.00087); label("Subspace anionic SR binding site Ca2+ Kd (mM)") # model.m L523; Text S1 p. 18
    bslmax <- fixed(1.124); label("Subspace anionic sarcolemmal binding site concentration (mM)") # model.m L524; Text S1 p. 18
    km_bsl <- fixed(0.0087); label("Subspace anionic sarcolemmal binding site Ca2+ Kd (mM)") # model.m L525; Text S1 p. 18
    csqnmax <- fixed(10.0); label("JSR calsequestrin total Ca2+ buffer concentration (mM)") # model.m L526; Text S1 p. 18
    km_csqn <- fixed(0.8); label("Calsequestrin Ca2+ dissociation constant (mM)") # model.m L527; Text S1 p. 18

    # --- Initial conditions: 1 Hz steady-state endo diastole (Text S1 p. 5) -
    init_vm <- fixed(-87.84); label("Initial transmembrane voltage (mV)") # Text S1 p. 5 (V = -87.84 mV)
    init_nai <- fixed(7.23); label("Initial myoplasmic Na+ concentration (mM)") # Text S1 p. 5
    init_nass <- fixed(7.23); label("Initial subspace Na+ concentration (mM)") # Text S1 p. 5
    init_ki <- fixed(143.79); label("Initial myoplasmic K+ concentration (mM)") # Text S1 p. 5
    init_kss <- fixed(143.79); label("Initial subspace K+ concentration (mM)") # Text S1 p. 5
    init_cai <- fixed(8.54e-5); label("Initial myoplasmic Ca2+ concentration (mM)") # Text S1 p. 5
    init_cass <- fixed(8.43e-5); label("Initial subspace Ca2+ concentration (mM)") # Text S1 p. 5
    init_cansr <- fixed(1.61); label("Initial NSR Ca2+ concentration (mM)") # Text S1 p. 5
    init_cajsr <- fixed(1.56); label("Initial JSR Ca2+ concentration (mM)") # Text S1 p. 5
    init_m <- fixed(0.0074621); label("Initial fast INa m gate (fraction)") # Text S1 p. 5
    init_hf <- fixed(0.692591); label("Initial fast INa hf gate (fraction)") # Text S1 p. 5
    init_hs <- fixed(0.692574); label("Initial fast INa hs gate (fraction)") # Text S1 p. 5
    init_j <- fixed(0.692477); label("Initial fast INa j gate (fraction)") # Text S1 p. 5
    init_hsp <- fixed(0.448501); label("Initial CaMK-phosphorylated fast INa hsp gate (fraction)") # Text S1 p. 5
    init_jp <- fixed(0.692413); label("Initial CaMK-phosphorylated fast INa jp gate (fraction)") # Text S1 p. 5
    init_ml <- fixed(0.000194015); label("Initial late INa mL gate (fraction)") # Text S1 p. 5
    init_hl <- fixed(0.496116); label("Initial late INa hL gate (fraction)") # Text S1 p. 5
    init_hlp <- fixed(0.265885); label("Initial CaMK-phosphorylated late INa hLp gate (fraction)") # Text S1 p. 5
    init_a <- fixed(0.00101185); label("Initial Ito a gate (fraction)") # Text S1 p. 5
    init_if <- fixed(0.999542); label("Initial Ito iF gate (fraction)") # Text S1 p. 5
    init_is <- fixed(0.589579); label("Initial Ito iS gate (fraction)") # Text S1 p. 5
    init_ap <- fixed(0.000515567); label("Initial CaMK-phosphorylated Ito ap gate (fraction)") # Text S1 p. 5
    init_ifp <- fixed(0.999542); label("Initial CaMK-phosphorylated Ito iFp gate (fraction)") # Text S1 p. 5
    init_isp <- fixed(0.641861); label("Initial CaMK-phosphorylated Ito iSp gate (fraction)") # Text S1 p. 5
    init_d <- fixed(2.43015e-9); label("Initial ICaL d gate (fraction)") # Text S1 p. 5
    init_ff <- fixed(1.0); label("Initial ICaL ff gate (fraction)") # Text S1 p. 5
    init_fs <- fixed(0.910671); label("Initial ICaL fs gate (fraction)") # Text S1 p. 5
    init_fcaf <- fixed(1.0); label("Initial ICaL fcaf gate (fraction)") # Text S1 p. 5
    init_fcas <- fixed(0.99982); label("Initial ICaL fcas gate (fraction)") # Text S1 p. 5
    init_jca <- fixed(0.999977); label("Initial ICaL jca gate (fraction)") # Text S1 p. 5
    init_nca <- fixed(0.00267171); label("Initial ICaL nca gate (fraction)") # Text S1 p. 5
    init_ffp <- fixed(1.0); label("Initial CaMK-phosphorylated ICaL ffp gate (fraction)") # Text S1 p. 5
    init_fcafp <- fixed(1.0); label("Initial CaMK-phosphorylated ICaL fcafp gate (fraction)") # Text S1 p. 5
    init_xrf <- fixed(8.26608e-6); label("Initial IKr xrf gate (fraction)") # Text S1 p. 5
    init_xrs <- fixed(0.453268); label("Initial IKr xrs gate (fraction)") # Text S1 p. 5
    init_xs1 <- fixed(0.270492); label("Initial IKs xs1 gate (fraction)") # Text S1 p. 5
    init_xs2 <- fixed(0.0001963); label("Initial IKs xs2 gate (fraction)") # Text S1 p. 5
    init_xk1 <- fixed(0.996801); label("Initial IK1 xk1 gate (fraction)") # Text S1 p. 5
    init_jrelnp <- fixed(2.53943e-5); label("Initial non-phosphorylated RyR release flux (mM/ms)") # Text S1 p. 5
    init_jrelp <- fixed(3.17262e-7); label("Initial CaMK-phosphorylated RyR release flux (mM/ms)") # Text S1 p. 5
    init_camkt <- fixed(0.0124065); label("Initial trapped CaMKII fraction (fraction)") # Text S1 p. 5
  })

  model({
    # --- Cell geometry (model.m L16-24; Text S1 p. 6) -----------------------
    vcell <- 1000.0 * const_pi * cell_rad * cell_rad * cell_len
    Ageo <- 2.0 * const_pi * cell_rad * cell_rad + 2.0 * const_pi * cell_rad * cell_len
    Acap <- ratio_area_capacitive_geometric * Ageo
    vmyo <- f_vmyo * vcell
    vnsr <- f_vnsr * vcell
    vjsr <- f_vjsr * vcell
    vss <- f_vss * vcell

    # --- CaMKII signaling (model.m L81-83; Text S1 p. 16) -------------------
    CaMKb <- camko * (1.0 - CaMKt) / (1.0 + km_cam / cass)
    CaMKa <- CaMKb + CaMKt
    d/dt(CaMKt) <- a_camk * CaMKb * (CaMKb + CaMKt) - b_camk * CaMKt
    f_camk <- 1.0 / (1.0 + km_camk / CaMKa)

    # --- Reversal potentials and GHK shorthands (model.m L88-95) ------------
    rt_over_f <- gas_constant * temp_k / faraday
    ENa <- rt_over_f * log(conc_sodium_extracellular / nai)
    EK <- rt_over_f * log(conc_potassium_extracellular / ki)
    EKs <- rt_over_f * log((conc_potassium_extracellular + ratio_permeability_na_k * conc_sodium_extracellular) / (ki + ratio_permeability_na_k * nai))

    vfrt <- Vm / rt_over_f
    vfrt2 <- 2.0 * vfrt
    # Smooth removable-singularity evaluation of x / (exp(x) - 1) near Vm = 0
    if (abs(vfrt) < 1.0e-5) {
      ghk_1 <- 1.0 - 0.5 * vfrt + vfrt * vfrt / 12.0
    } else {
      ghk_1 <- vfrt / (exp(vfrt) - 1.0)
    }
    if (abs(vfrt2) < 1.0e-5) {
      ghk_2 <- 1.0 - 0.5 * vfrt2 + vfrt2 * vfrt2 / 12.0
    } else {
      ghk_2 <- vfrt2 / (exp(vfrt2) - 1.0)
    }

    # --- Fast Na+ current: INa (model.m L99-122; Text S1 p. 6-7) ------------
    mss <- expit((Vm + 39.57) / 9.871)
    tm <- 1.0 / (6.765 * exp((Vm + 11.64) / 34.77) + 8.552 * exp(-(Vm + 77.42) / 5.955))
    d/dt(m) <- (mss - m) / tm

    hss <- expit(-(Vm + 82.90) / 6.086)
    thf <- 1.0 / (1.432e-5 * exp(-(Vm + 1.196) / 6.285) + 6.149 * exp((Vm + 0.5096) / 20.27))
    # model.m L105 & main.cpp L405 use 0.009794 (Text S1 p. 6 prints 0.009764)
    ths <- 1.0 / (0.009794 * exp(-(Vm + 17.95) / 28.05) + 0.3343 * exp((Vm + 5.730) / 56.66))
    Ahf <- 0.99
    Ahs <- 1.0 - Ahf
    d/dt(hf) <- (hss - hf) / thf
    d/dt(hs) <- (hss - hs) / ths
    h_gate <- Ahf * hf + Ahs * hs

    jss <- hss
    tj <- 2.038 + 1.0 / (0.02136 * exp(-(Vm + 100.6) / 8.281) + 0.3052 * exp((Vm + 0.9941) / 38.45))
    d/dt(j) <- (jss - j) / tj

    hssp <- expit(-(Vm + 89.1) / 6.086)
    thsp <- 3.0 * ths
    d/dt(hsp) <- (hssp - hsp) / thsp
    hp_gate <- Ahf * hf + Ahs * hsp

    tjp <- 1.46 * tj
    d/dt(jp) <- (jss - jp) / tjp

    INa <- conductance_ina_fast * (Vm - ENa) * m^3.0 * ((1.0 - f_camk) * h_gate * j + f_camk * hp_gate * jp)

    # --- Late Na+ current: INaL (model.m L124-139; Text S1 p. 7-8, 19) ------
    mLss <- expit((Vm + 42.85) / 5.264)
    tmL <- tm
    d/dt(mL) <- (mLss - mL) / tmL

    hLss <- expit(-(Vm + 87.61) / 7.488)
    thL <- 200.0
    d/dt(hL) <- (hLss - hL) / thL

    hLssp <- expit(-(Vm + 93.81) / 7.488)
    thLp <- 3.0 * thL
    d/dt(hLp) <- (hLssp - hLp) / thLp

    if (celltype == 1) {
      gnal_eff <- conductance_ina_late * 0.6
    } else {
      gnal_eff <- conductance_ina_late
    }
    INaL <- gnal_eff * (Vm - ENa) * mL * ((1.0 - f_camk) * hL + f_camk * hLp)

    # --- Transient outward K+ current: Ito (model.m L141-176; Text S1 p. 8-9, 19)
    ass <- expit((Vm - 14.34) / 14.82)
    # model.m L143 & main.cpp L445 use 18.4099 and 29.3814 (Text S1 p. 8 rounds to 18.41, 29.38)
    ta <- 1.0515 / (expit((Vm - 18.4099) / 29.3814) / 1.2089 + 3.5 * expit(-(Vm + 100.0) / 29.3814))
    d/dt(a) <- (ass - a) / ta

    iss <- expit(-(Vm + 43.94) / 5.711)
    if (celltype == 1) {
      delta_epi <- 1.0 - 0.95 * expit(-(Vm + 70.0) / 5.0)
    } else {
      delta_epi <- 1.0
    }
    tiF <- (4.562 + 1.0 / (0.3933 * exp(-(Vm + 100.0) / 100.0) + 0.08004 * exp((Vm + 50.0) / 16.59))) * delta_epi
    # model.m L152 & main.cpp L458 use 1.780e-8 (Text S1 p. 8 prints 1.7808e-8)
    tiS <- (23.62 + 1.0 / (0.001416 * exp(-(Vm + 96.52) / 59.05) + 1.780e-8 * exp((Vm + 114.1) / 8.079))) * delta_epi
    AiF <- expit(-(Vm - 213.6) / 151.2)
    AiS <- 1.0 - AiF
    d/dt(iF) <- (iss - iF) / tiF
    d/dt(iS) <- (iss - iS) / tiS
    i_gate <- AiF * iF + AiS * iS

    assp <- expit((Vm - 24.34) / 14.82)
    d/dt(ap) <- (assp - ap) / ta

    dti_develop <- 1.354 + 1.0e-4 / (exp((Vm - 167.4) / 15.89) + exp(-(Vm - 12.23) / 0.2154))
    dti_recover <- 1.0 - 0.5 * expit(-(Vm + 70.0) / 20.0)
    tiFp <- dti_develop * dti_recover * tiF
    tiSp <- dti_develop * dti_recover * tiS
    d/dt(iFp) <- (iss - iFp) / tiFp
    d/dt(iSp) <- (iss - iSp) / tiSp
    ip_gate <- AiF * iFp + AiS * iSp

    if (celltype == 1) {
      gto_eff <- conductance_ito * 4.0
    } else if (celltype == 2) {
      gto_eff <- conductance_ito * 4.0
    } else {
      gto_eff <- conductance_ito
    }
    Ito <- gto_eff * (Vm - EK) * ((1.0 - f_camk) * a * i_gate + f_camk * ap * ip_gate)

    # --- L-type Ca2+ current: ICaL, ICaNa, ICaK (model.m L178-229; Text S1 p. 9-11, 19)
    dss <- expit((Vm + 3.940) / 4.230)
    td <- 0.6 + 1.0 / (exp(-0.05 * (Vm + 6.0)) + exp(0.09 * (Vm + 14.0)))
    d/dt(d) <- (dss - d) / td

    fss <- expit(-(Vm + 19.58) / 3.696)
    tff <- 7.0 + 1.0 / (0.0045 * exp(-(Vm + 20.0) / 10.0) + 0.0045 * exp((Vm + 20.0) / 10.0))
    tfs <- 1000.0 + 1.0 / (0.000035 * exp(-(Vm + 5.0) / 4.0) + 0.000035 * exp((Vm + 5.0) / 6.0))
    Aff <- 0.6
    Afs <- 1.0 - Aff
    d/dt(ff) <- (fss - ff) / tff
    d/dt(fs) <- (fss - fs) / tfs
    f_gate <- Aff * ff + Afs * fs

    fcass <- fss
    tfcaf <- 7.0 + 1.0 / (0.04 * exp(-(Vm - 4.0) / 7.0) + 0.04 * exp((Vm - 4.0) / 7.0))
    tfcas <- 100.0 + 1.0 / (0.00012 * exp(-Vm / 3.0) + 0.00012 * exp(Vm / 7.0))
    Afcaf <- 0.3 + 0.6 * expit(-(Vm - 10.0) / 10.0)
    Afcas <- 1.0 - Afcaf
    d/dt(fcaf) <- (fcass - fcaf) / tfcaf
    d/dt(fcas) <- (fcass - fcas) / tfcas
    fca <- Afcaf * fcaf + Afcas * fcas

    tjca <- 75.0
    d/dt(jca) <- (fcass - jca) / tjca

    tffp <- 2.5 * tff
    d/dt(ffp) <- (fss - ffp) / tffp
    fp_gate <- Aff * ffp + Afs * fs

    tfcafp <- 2.5 * tfcaf
    d/dt(fcafp) <- (fcass - fcafp) / tfcafp
    fcap <- Afcaf * fcafp + Afcas * fcas

    Kmn <- 0.002
    k2n <- 1000.0
    km2n <- jca * 1.0
    anca <- 1.0 / (k2n / km2n + (1.0 + Kmn / cass)^4.0)
    d/dt(nca) <- anca * k2n - nca * km2n

    PhiCaL <- 2.0 * faraday * ghk_2 * (cass * exp(vfrt2) - 0.341 * conc_calcium_extracellular)
    PhiCaNa <- faraday * ghk_1 * (0.75 * nass * exp(vfrt) - 0.75 * conc_sodium_extracellular)
    PhiCaK <- faraday * ghk_1 * (0.75 * kss * exp(vfrt) - 0.75 * conc_potassium_extracellular)

    if (celltype == 1) {
      pca_eff <- permeability_ical * 1.2
    } else if (celltype == 2) {
      pca_eff <- permeability_ical * 2.5
    } else {
      pca_eff <- permeability_ical
    }
    pcap_eff <- 1.1 * pca_eff
    pcana_eff <- 0.00125 * pca_eff
    pcak_eff <- 3.574e-4 * pca_eff
    pcanap_eff <- 0.00125 * pcap_eff
    pcakp_eff <- 3.574e-4 * pcap_eff

    cal_np <- d * (f_gate * (1.0 - nca) + jca * fca * nca)
    cal_p <- d * (fp_gate * (1.0 - nca) + jca * fcap * nca)
    ICaL <- (1.0 - f_camk) * pca_eff * PhiCaL * cal_np + f_camk * pcap_eff * PhiCaL * cal_p
    ICaNa <- (1.0 - f_camk) * pcana_eff * PhiCaNa * cal_np + f_camk * pcanap_eff * PhiCaNa * cal_p
    ICaK <- (1.0 - f_camk) * pcak_eff * PhiCaK * cal_np + f_camk * pcakp_eff * PhiCaK * cal_p

    # --- Rapid delayed rectifier K+ current: IKr (model.m L231-247; Text S1 p. 11, 19)
    xrss <- expit((Vm + 8.337) / 6.789)
    txrf <- 12.98 + 1.0 / (0.3652 * exp((Vm - 31.66) / 3.869) + 4.123e-5 * exp(-(Vm - 47.78) / 20.38))
    txrs <- 1.865 + 1.0 / (0.06629 * exp((Vm - 34.70) / 7.355) + 1.128e-5 * exp(-(Vm - 29.74) / 25.94))
    Axrf <- expit(-(Vm + 54.81) / 38.21)
    Axrs <- 1.0 - Axrf
    d/dt(xrf) <- (xrss - xrf) / txrf
    d/dt(xrs) <- (xrss - xrs) / txrs
    xr <- Axrf * xrf + Axrs * xrs
    rkr <- expit(-(Vm + 55.0) / 75.0) * expit(-(Vm - 10.0) / 30.0)

    if (celltype == 1) {
      gkr_eff <- conductance_ikr * 1.3
    } else if (celltype == 2) {
      gkr_eff <- conductance_ikr * 0.8
    } else {
      gkr_eff <- conductance_ikr
    }
    IKr <- gkr_eff * sqrt(conc_potassium_extracellular / 5.4) * xr * rkr * (Vm - EK)

    # --- Slow delayed rectifier K+ current: IKs (model.m L249-261; Text S1 p. 12, 19)
    xs1ss <- expit((Vm + 11.60) / 8.932)
    txs1 <- 817.3 + 1.0 / (2.326e-4 * exp((Vm + 48.28) / 17.80) + 0.001292 * exp(-(Vm + 210.0) / 230.0))
    d/dt(xs1) <- (xs1ss - xs1) / txs1
    xs2ss <- xs1ss
    txs2 <- 1.0 / (0.01 * exp((Vm - 50.0) / 20.0) + 0.0193 * exp(-(Vm + 66.54) / 31.0))
    d/dt(xs2) <- (xs2ss - xs2) / txs2
    KsCa <- 1.0 + 0.6 / (1.0 + (3.8e-5 / cai)^1.4)

    if (celltype == 1) {
      gks_eff <- conductance_iks * 1.4
    } else {
      gks_eff <- conductance_iks
    }
    IKs <- gks_eff * KsCa * xs1 * xs2 * (Vm - EKs)

    # --- Inward rectifier K+ current: IK1 (model.m L263-273; Text S1 p. 12, 19)
    xk1ss <- expit((Vm + 2.5538 * conc_potassium_extracellular + 144.59) / (1.5692 * conc_potassium_extracellular + 3.8115))
    txk1 <- 122.2 / (exp(-(Vm + 127.2) / 20.36) + exp((Vm + 236.8) / 69.33))
    d/dt(xk1) <- (xk1ss - xk1) / txk1
    rk1 <- expit(-(Vm + 105.8 - 2.6 * conc_potassium_extracellular) / 9.493)

    if (celltype == 1) {
      gk1_eff <- conductance_ik1 * 1.2
    } else if (celltype == 2) {
      gk1_eff <- conductance_ik1 * 1.3
    } else {
      gk1_eff <- conductance_ik1
    }
    IK1 <- gk1_eff * sqrt(conc_potassium_extracellular) * rk1 * xk1 * (Vm - EK)

    # --- Na+/Ca2+ exchange current: INaCa_i & INaCa_ss (model.m L275-371) ---
    hca <- exp(charge_ca_incx * vfrt)
    hna <- exp(charge_na_incx * vfrt)
    h7_ncx <- 1.0 + conc_sodium_extracellular / kd_na_third_incx * (1.0 + 1.0 / hna)
    h8_ncx <- conc_sodium_extracellular / (kd_na_third_incx * hna * h7_ncx)
    h9_ncx <- 1.0 / h7_ncx
    h10_ncx <- kasymm + 1.0 + conc_sodium_extracellular / kd_na_first_incx * (1.0 + conc_sodium_extracellular / kd_na_second_incx)
    h11_ncx <- conc_sodium_extracellular * conc_sodium_extracellular / (h10_ncx * kd_na_first_incx * kd_na_second_incx)
    h12_ncx <- 1.0 / h10_ncx
    k1_ncx <- h12_ncx * conc_calcium_extracellular * kcaon
    k2_ncx <- kcaoff
    k3p_ncx <- h9_ncx * k_translocation_ca_incx
    k3pp_ncx <- h8_ncx * wnaca
    k3_ncx <- k3p_ncx + k3pp_ncx
    k5_ncx <- kcaoff
    k8_ncx <- h8_ncx * h11_ncx * k_translocation_na_incx

    if (celltype == 1) {
      gncx_eff <- conductance_incx * 1.1
    } else if (celltype == 2) {
      gncx_eff <- conductance_incx * 1.4
    } else {
      gncx_eff <- conductance_incx
    }

    # Myoplasmic component INaCa_i (80%)
    h1_i <- 1.0 + nai / kd_na_third_incx * (1.0 + hna)
    h2_i <- (nai * hna) / (kd_na_third_incx * h1_i)
    h3_i <- 1.0 / h1_i
    h4_i <- 1.0 + nai / kd_na_first_incx * (1.0 + nai / kd_na_second_incx)
    h5_i <- nai * nai / (h4_i * kd_na_first_incx * kd_na_second_incx)
    h6_i <- 1.0 / h4_i
    k4p_i <- h3_i * k_translocation_ca_incx / hca
    k4pp_i <- h2_i * wnaca
    k4_i <- k4p_i + k4pp_i
    k6_i <- h6_i * cai * kcaon
    k7_i <- h5_i * h2_i * k_translocation_na_incx
    x1_i <- k2_ncx * k4_i * (k7_i + k6_i) + k5_ncx * k7_i * (k2_ncx + k3_ncx)
    x2_i <- k1_ncx * k7_i * (k4_i + k5_ncx) + k4_i * k6_i * (k1_ncx + k8_ncx)
    x3_i <- k1_ncx * k3_ncx * (k7_i + k6_i) + k8_ncx * k6_i * (k2_ncx + k3_ncx)
    x4_i <- k2_ncx * k8_ncx * (k4_i + k5_ncx) + k3_ncx * k5_ncx * (k1_ncx + k8_ncx)
    xsum_i <- x1_i + x2_i + x3_i + x4_i
    E1_i <- x1_i / xsum_i
    E2_i <- x2_i / xsum_i
    E3_i <- x3_i / xsum_i
    E4_i <- x4_i / xsum_i
    allo_i <- 1.0 / (1.0 + (km_ca_act / cai)^2.0)
    JncxNa_i <- 3.0 * (E4_i * k7_i - E1_i * k8_ncx) + E3_i * k4pp_i - E2_i * k3pp_ncx
    JncxCa_i <- E2_i * k2_ncx - E1_i * k1_ncx
    INaCa_i <- 0.8 * gncx_eff * allo_i * (JncxNa_i + 2.0 * JncxCa_i)

    # Subspace component INaCa_ss (20%)
    h1_ss <- 1.0 + nass / kd_na_third_incx * (1.0 + hna)
    h2_ss <- (nass * hna) / (kd_na_third_incx * h1_ss)
    h3_ss <- 1.0 / h1_ss
    h4_ss <- 1.0 + nass / kd_na_first_incx * (1.0 + nass / kd_na_second_incx)
    h5_ss <- nass * nass / (h4_ss * kd_na_first_incx * kd_na_second_incx)
    h6_ss <- 1.0 / h4_ss
    k4p_ss <- h3_ss * k_translocation_ca_incx / hca
    k4pp_ss <- h2_ss * wnaca
    k4_ss <- k4p_ss + k4pp_ss
    k6_ss <- h6_ss * cass * kcaon
    k7_ss <- h5_ss * h2_ss * k_translocation_na_incx
    x1_ss <- k2_ncx * k4_ss * (k7_ss + k6_ss) + k5_ncx * k7_ss * (k2_ncx + k3_ncx)
    x2_ss <- k1_ncx * k7_ss * (k4_ss + k5_ncx) + k4_ss * k6_ss * (k1_ncx + k8_ncx)
    x3_ss <- k1_ncx * k3_ncx * (k7_ss + k6_ss) + k8_ncx * k6_ss * (k2_ncx + k3_ncx)
    x4_ss <- k2_ncx * k8_ncx * (k4_ss + k5_ncx) + k3_ncx * k5_ncx * (k1_ncx + k8_ncx)
    xsum_ss <- x1_ss + x2_ss + x3_ss + x4_ss
    E1_ss <- x1_ss / xsum_ss
    E2_ss <- x2_ss / xsum_ss
    E3_ss <- x3_ss / xsum_ss
    E4_ss <- x4_ss / xsum_ss
    allo_ss <- 1.0 / (1.0 + (km_ca_act / cass)^2.0)
    JncxNa_ss <- 3.0 * (E4_ss * k7_ss - E1_ss * k8_ncx) + E3_ss * k4pp_ss - E2_ss * k3pp_ncx
    JncxCa_ss <- E2_ss * k2_ncx - E1_ss * k1_ncx
    INaCa_ss <- 0.2 * gncx_eff * allo_ss * (JncxNa_ss + 2.0 * JncxCa_ss)

    # --- Na+/K+ ATPase current: INaK (model.m L373-423; Text S1 p. 14-15, 19)
    Knai <- knai0 * exp(f_electrical_distance_nak * vfrt / 3.0)
    Knao <- knao0 * exp((1.0 - f_electrical_distance_nak) * vfrt / 3.0)
    P_nak <- ep_nak / (1.0 + h_nak / khp_nak + nai / knap_nak + ki / kxkur_nak)
    denom_i_nak <- (1.0 + nai / Knai)^3.0 + (1.0 + ki / kki_nak)^2.0 - 1.0
    denom_o_nak <- (1.0 + conc_sodium_extracellular / Knao)^3.0 + (1.0 + conc_potassium_extracellular / kko_nak)^2.0 - 1.0
    a1_nak <- (k1p_nak * (nai / Knai)^3.0) / denom_i_nak
    b1_nak <- k1m_nak * mgadp
    a2_nak <- k2p_nak
    b2_nak <- (k2m_nak * (conc_sodium_extracellular / Knao)^3.0) / denom_o_nak
    a3_nak <- (k3p_nak * (conc_potassium_extracellular / kko_nak)^2.0) / denom_o_nak
    b3_nak <- (k3m_nak * P_nak * h_nak) / (1.0 + mgatp / kmgatp)
    a4_nak <- (k4p_nak * mgatp / kmgatp) / (1.0 + mgatp / kmgatp)
    b4_nak <- (k4m_nak * (ki / kki_nak)^2.0) / denom_i_nak
    # Exact published x1..x4 (model.m L406-409; Text S1 p. 15)
    x1_nak <- a4_nak * a1_nak * a2_nak + b2_nak * b4_nak * b3_nak + a2_nak * b4_nak * b3_nak + b3_nak * a1_nak * a2_nak
    x2_nak <- b2_nak * b1_nak * b4_nak + a1_nak * a2_nak * a3_nak + a3_nak * b1_nak * b4_nak + a2_nak * a3_nak * b4_nak
    x3_nak <- a2_nak * a3_nak * a4_nak + b3_nak * b2_nak * b1_nak + b2_nak * b1_nak * a4_nak + a3_nak * a4_nak * b1_nak
    x4_nak <- b4_nak * b3_nak * b2_nak + a3_nak * a4_nak * a1_nak + b2_nak * a4_nak * a1_nak + b3_nak * b2_nak * a1_nak
    xsum_nak <- x1_nak + x2_nak + x3_nak + x4_nak
    E1_nak <- x1_nak / xsum_nak
    E2_nak <- x2_nak / xsum_nak
    E3_nak <- x3_nak / xsum_nak
    E4_nak <- x4_nak / xsum_nak
    JnakNa <- 3.0 * (E1_nak * a3_nak - E2_nak * b3_nak)
    JnakK <- 2.0 * (E4_nak * b1_nak - E3_nak * a1_nak)

    if (celltype == 1) {
      pnak_eff <- current_max_inak * 0.9
    } else if (celltype == 2) {
      pnak_eff <- current_max_inak * 0.7
    } else {
      pnak_eff <- current_max_inak
    }
    INaK <- pnak_eff * (JnakNa + JnakK)

    # --- Background currents (IKb, INab, ICab) and IpCa (model.m L425-443) --
    xkb <- expit((Vm - 14.48) / 18.34)
    if (celltype == 1) {
      gkb_eff <- conductance_ikb * 0.6
    } else {
      gkb_eff <- conductance_ikb
    }
    IKb <- gkb_eff * xkb * (Vm - EK)

    INab <- permeability_inab * faraday * ghk_1 * (nai * exp(vfrt) - conc_sodium_extracellular)
    ICab <- permeability_icab * 2.0 * faraday * ghk_2 * (cai * exp(vfrt2) - 0.341 * conc_calcium_extracellular)
    IpCa <- current_max_ipca * cai / (km_pca + cai)

    # --- Periodic rectangular stimulus current Istim (model.m L447-454) -----
    if (stim_cl > 0.0) {
      t_rel <- t - stim_start
      if (t_rel >= 0.0) {
        t_beat <- t_rel - floor((t_rel + 1.0e-9) / stim_cl) * stim_cl
        if (t_beat < stim_dur) {
          Istim <- stim_amp
        } else {
          Istim <- 0.0
        }
      } else {
        Istim <- 0.0
      }
    } else {
      Istim <- 0.0
    }

    # --- Membrane voltage ODE (model.m L459; Text S1 p. 16) -----------------
    Itot <- INa + INaL + Ito + ICaL + ICaNa + ICaK + IKr + IKs + IK1 +
      INaCa_i + INaCa_ss + INaK + INab + IKb + IpCa + ICab + Istim
    d/dt(Vm) <- -Itot

    # --- Intracellular diffusion fluxes (model.m L464-466; Text S1 p. 16) ---
    JdiffNa <- (nass - nai) / time_constant_diff_na
    JdiffK <- (kss - ki) / time_constant_diff_k
    Jdiff <- (cass - cai) / time_constant_diff_ca

    # --- SR Ca2+ release via RyR: Jrel (model.m L468-496; Text S1 p. 17, 19) -
    a_rel <- a_rel_factor * bt_rel
    Jrel_inf_base <- a_rel * (-ICaL) / (1.0 + (1.5 / cajsr)^8.0)
    if (celltype == 2) {
      Jrel_inf <- Jrel_inf_base * 1.7
    } else {
      Jrel_inf <- Jrel_inf_base
    }
    tau_rel_raw <- bt_rel / (1.0 + 0.0123 / cajsr)
    if (tau_rel_raw < 0.001) {
      tau_rel <- 0.001
    } else {
      tau_rel <- tau_rel_raw
    }
    d/dt(Jrelnp) <- (Jrel_inf - Jrelnp) / tau_rel

    btp <- 1.25 * bt_rel
    a_relp <- a_rel_factor * btp
    Jrel_infp_base <- a_relp * (-ICaL) / (1.0 + (1.5 / cajsr)^8.0)
    if (celltype == 2) {
      Jrel_infp <- Jrel_infp_base * 1.7
    } else {
      Jrel_infp <- Jrel_infp_base
    }
    tau_relp_raw <- btp / (1.0 + 0.0123 / cajsr)
    if (tau_relp_raw < 0.001) {
      tau_relp <- 0.001
    } else {
      tau_relp <- tau_relp_raw
    }
    d/dt(Jrelp) <- (Jrel_infp - Jrelp) / tau_relp
    Jrel <- (1.0 - f_camk) * Jrelnp + f_camk * Jrelp

    # --- SR Ca2+ uptake via SERCA: Jup (model.m L498-507; Text S1 p. 17-19) -
    Jupnp_base <- jup_max * cai / (cai + km_jup)
    Jupp_base <- (1.0 + djup_camk) * jup_max * cai / (cai + km_jup - dkm_plb)
    if (celltype == 1) {
      Jupnp <- Jupnp_base * 1.3
      Jupp <- Jupp_base * 1.3
    } else {
      Jupnp <- Jupnp_base
      Jupp <- Jupp_base
    }
    Jleak <- jleak_max * cansr / nsr_bar
    Jup <- (1.0 - f_camk) * Jupnp + f_camk * Jupp - Jleak

    # --- NSR-to-JSR translocation: Jtr (model.m L510; Text S1 p. 18) --------
    Jtr <- (cansr - cajsr) / time_constant_nsr_jsr

    # --- Intracellular ion concentration ODEs with rapid Ca2+ buffering -----
    if (celltype == 1) {
      cmdnmax_eff <- cmdnmax * 1.3
    } else {
      cmdnmax_eff <- cmdnmax
    }

    d/dt(nai) <- -(INa + INaL + 3.0 * INaCa_i + 3.0 * INaK + INab) * Acap / (faraday * vmyo) +
      JdiffNa * vss / vmyo
    d/dt(nass) <- -(ICaNa + 3.0 * INaCa_ss) * Acap / (faraday * vss) - JdiffNa

    d/dt(ki) <- -(Ito + IKr + IKs + IK1 + IKb + Istim - 2.0 * INaK) * Acap / (faraday * vmyo) +
      JdiffK * vss / vmyo
    d/dt(kss) <- -ICaK * Acap / (faraday * vss) - JdiffK

    Bcai <- 1.0 / (1.0 + cmdnmax_eff * km_cmdn / (km_cmdn + cai)^2.0 + trpnmax * km_trpn / (km_trpn + cai)^2.0)
    d/dt(cai) <- Bcai * (-(IpCa + ICab - 2.0 * INaCa_i) * Acap / (2.0 * faraday * vmyo) -
      Jup * vnsr / vmyo + Jdiff * vss / vmyo)

    Bcass <- 1.0 / (1.0 + bsrmax * km_bsr / (km_bsr + cass)^2.0 + bslmax * km_bsl / (km_bsl + cass)^2.0)
    d/dt(cass) <- Bcass * (-(ICaL - 2.0 * INaCa_ss) * Acap / (2.0 * faraday * vss) +
      Jrel * vjsr / vss - Jdiff)

    d/dt(cansr) <- Jup - Jtr * vjsr / vnsr

    Bcajsr <- 1.0 / (1.0 + csqnmax * km_csqn / (km_csqn + cajsr)^2.0)
    d/dt(cajsr) <- Bcajsr * (Jtr - Jrel)

    # --- Initial conditions (Text S1 p. 5) ----------------------------------
    Vm(0) <- init_vm
    nai(0) <- init_nai
    nass(0) <- init_nass
    ki(0) <- init_ki
    kss(0) <- init_kss
    cai(0) <- init_cai
    cass(0) <- init_cass
    cansr(0) <- init_cansr
    cajsr(0) <- init_cajsr
    m(0) <- init_m
    hf(0) <- init_hf
    hs(0) <- init_hs
    j(0) <- init_j
    hsp(0) <- init_hsp
    jp(0) <- init_jp
    mL(0) <- init_ml
    hL(0) <- init_hl
    hLp(0) <- init_hlp
    a(0) <- init_a
    iF(0) <- init_if
    iS(0) <- init_is
    ap(0) <- init_ap
    iFp(0) <- init_ifp
    iSp(0) <- init_isp
    d(0) <- init_d
    ff(0) <- init_ff
    fs(0) <- init_fs
    fcaf(0) <- init_fcaf
    fcas(0) <- init_fcas
    jca(0) <- init_jca
    nca(0) <- init_nca
    ffp(0) <- init_ffp
    fcafp(0) <- init_fcafp
    xrf(0) <- init_xrf
    xrs(0) <- init_xrs
    xs1(0) <- init_xs1
    xs2(0) <- init_xs2
    xk1(0) <- init_xk1
    Jrelnp(0) <- init_jrelnp
    Jrelp(0) <- init_jrelp
    CaMKt(0) <- init_camkt
  })
}
