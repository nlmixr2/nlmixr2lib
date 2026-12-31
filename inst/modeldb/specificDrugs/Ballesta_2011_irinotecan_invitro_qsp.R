Ballesta_2011_irinotecan_invitro_qsp <- function() {
  description <- paste(
    "In vitro (Caco-2 colon-cancer cell monolayer, 1e6 cells in 2.5 mL",
    "medium). QSP. Deterministic molecular PK-PD model of irinotecan (CPT11)",
    "and its circadian pharmacodynamics, time in hours, no between-subject or",
    "residual variability. CPT11 and its active metabolite SN38 (plus the",
    "inactive glucuronide SN38G) move between the extracellular medium and the",
    "cytosol by passive uptake and Michaelis-Menten ABC-transporter efflux;",
    "CPT11 is bioactivated to SN38 by carboxylesterases (CES) and SN38 is",
    "deactivated to SN38G by UDP-glucuronosyltransferases (UGT), both",
    "Michaelis-Menten. SN38 stabilizes reversible DNA/TOP1 cleavage complexes",
    "into ternary DNA/TOP1/SN38 complexes that convert irreversibly on",
    "collision with transcription/replication; the irreversible complexes",
    "(icompl) are the cytotoxicity output. Four enzyme/transporter activities",
    "(CES, UGT, ABC_CPT, ABC_SN) carry a circadian rhythm driven off model",
    "time t (serum shock = CT0): the closed-form steady solution of the",
    "paper's translation-degradation equation. Setting the four circadian",
    "amplitudes to zero gives the non-synchronized ('cancer') cells; the",
    "fitted amplitudes give the synchronized ('healthy') cells. The verapamil",
    "arm lowers CPT11 efflux (covariate CONMED_VERAPAMIL). Values are the",
    "paper's Table 2 (bootstrap means); circadian phases are the Table 1",
    "mRNA phases of the representative gene for each lumped activity."
  )
  reference <- paste(
    "Ballesta A, Dulong S, Abbara C, Cohen B, Okyar A, Clairambault J,",
    "Levi F. A combined experimental and mathematical approach for",
    "molecular-based optimization of irinotecan circadian delivery.",
    "PLoS Comput Biol. 2011;7(9):e1002143.",
    "doi:10.1371/journal.pcbi.1002143.",
    "Model: Equations 1-12 and Tables 1-2; parameter search intervals and the",
    "DNA-capacity derivation are in Text S1 (supplement).",
    sep = " "
  )
  vignette <- "Ballesta_2011_irinotecan_circadian"
  paper_specific_parameters <- c(
    "KeffCPT",
    "KeffSN",
    "Mprot",
    "period_circadian",
    "VeffCPT",
    "VeffCPTvera",
    "VeffSN",
    "ampABCcpt",
    "ampABCsn",
    "ampCES",
    "ampUGT",
    "k_compl_icompl",
    "kdprot",
    "kdtop",
    "kentry",
    "kftop",
    "kupCPT",
    "kupSN",
    "phiABCcpt",
    "phiABCsn",
    "phiCES",
    "phiUGT"
  )
  units <- list(
    time = "h",
    dosing = "uM (initial extracellular CPT11 exposure concentration, added to the cpt11_out state)",
    concentration = "uM (all drug states are intracellular or extracellular concentrations in umol/L)"
  )

  covariateData <- list(
    CONMED_VERAPAMIL = list(
      description = "Verapamil co-exposure (non-specific ABC-transporter inhibitor)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (no verapamil)",
      notes = paste(
        "1 = cells pre-incubated with verapamil 100 uM for 24 h before CPT11.",
        "Switches the CPT11 efflux Vmax from VeffCPT (594.35) to VeffCPTvera",
        "(409.3); all other parameters are unchanged (paper: verapamil acts",
        "only on CPT11 efflux). Methods, 'Cell culture'."
      ),
      source_name = "verapamil pre-incubation (Methods)"
    )
  )

  # 10 mechanistic ODE states with no canonical nlmixr2lib role. The four
  # circadian enzyme/transporter activities (CES, UGT, ABC_CPT, ABC_SN) are
  # algebraic (closed-form steady oscillation), not states, so they are not
  # listed here.
  paper_specific_compartments <- c(
    "cpt11_out",
    "cpt11_in",
    "sn38_out",
    "sn38_in",
    "sn38g_out",
    "sn38g_in",
    "top1",
    "dnatop1",
    "compl",
    "icompl"
  )

  # CPT11 exposure is added to the extracellular medium state.
  dosing <- "cpt11_out"

  compartmentData <- list(
    cpt11_out = list(analyte = "irinotecan (CPT11)", units = "uM", specimen = "culture medium", verified = TRUE),
    cpt11_in = list(analyte = "irinotecan (CPT11)", units = "uM", specimen = "not applicable", verified = TRUE),
    sn38_out = list(analyte = "SN38", units = "uM", specimen = "culture medium", verified = TRUE),
    sn38_in = list(analyte = "SN38", units = "uM", specimen = "not applicable", verified = TRUE),
    sn38g_out = list(
      analyte = "SN38 glucuronide (SN38G)",
      units = "uM",
      specimen = "culture medium",
      verified = TRUE
    ),
    sn38g_in = list(analyte = "SN38 glucuronide (SN38G)", units = "uM", specimen = "not applicable", verified = TRUE),
    top1 = list(analyte = "free topoisomerase 1 (TOP1)", units = "uM", specimen = "not applicable", verified = TRUE),
    dnatop1 = list(analyte = "reversible DNA/TOP1 complex", units = "uM", specimen = "not applicable", verified = TRUE),
    compl = list(
      analyte = "reversible DNA/TOP1/SN38 ternary complex",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    icompl = list(
      analyte = "irreversible DNA/TOP1/SN38 complex (cytotoxicity output)",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Caco-2 human colon-cancer cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Caco-2 colorectal adenocarcinoma cell monolayer (quiescent, 4 days post-confluence)",
    dose_range = "CPT11 115 uM exposure (PK experiments); verapamil 100 uM pre-incubation",
    notes = paste(
      "Not fitted to individual data. The model was fitted by a bootstrap",
      "least-squares (CMAES) approach to pooled Caco-2 experiments: CPT11,",
      "SN38 and SN38G extra- and intracellular concentration time courses",
      "(Figure 2, with and without verapamil) and CPT11-induced DNA-bound",
      "TOP1 at CT14 and CT28 (Figure 4). Circadian mRNA rhythms of ten genes",
      "(Figure 3, Table 1) were fitted separately. One million cells attached",
      "to a Petri dish (intracellular volume 8e-6 L) under 2.5e-3 L of medium.",
      "The model represents the cell-population average; there is no virtual",
      "population."
    )
  )

  ini({
    # --- Passive membrane uptake (Text S1 section 3.1; Table 2) ---
    kupCPT <- 3.64; label("CPT11 passive uptake rate constant (1/h)") # Table 2 'kupCPT' 3.64 +/- 0.53 h-1
    kupSN <- 27.01; label("SN38 (and SN38G) passive uptake rate constant (1/h)") # Table 2 'kupSN' 27.01 +/- 4.73 h-1

    # --- CPT11 ABC efflux, Michaelis-Menten (Table 2) ---
    VeffCPT <- 594.35; label("CPT11 efflux Vmax x ABC_CPT activity (1/h)") # Table 2 'VeffCPT' 594.35 +/- 116.64 h-1
    KeffCPT <- 57.72; label("CPT11 efflux Michaelis constant (uM)") # Table 2 'KeffCPT' 57.72 +/- 17.85 uM
    VeffCPTvera <- 409.3; label("CPT11 efflux Vmax x ABC_CPT with verapamil (1/h)") # Table 2 'VeffCPTvera' 409.3 +/- 66.09 h-1

    # --- CPT11 bioactivation to SN38 by CES, Michaelis-Menten (Table 2) ---
    vmax_activation_cpt11 <- 1.9; label("CPT11 activation Vmax x CES activity (1/h)") # Table 2 'Vces' 1.9 +/- 0.51 h-1
    km_activation_cpt11 <- 147.34; label("CPT11 activation Michaelis constant (uM)") # Table 2 'Kces' 147.34 +/- 34.98 uM

    # --- SN38 ABC efflux, Michaelis-Menten (Table 2) ---
    VeffSN <- 161.18; label("SN38 (and SN38G) efflux Vmax x ABC_SN activity (1/h)") # Table 2 'VeffSN' 161.18 +/- 46.24 h-1
    KeffSN <- 1.28; label("SN38 (and SN38G) efflux Michaelis constant (uM)") # Table 2 'KeffSN' 1.28 +/- 0.57 uM

    # --- SN38 glucuronidation to SN38G by UGT, Michaelis-Menten (Table 2) ---
    vmax_glucuronidation_sn38 <- 65.59; label("SN38 glucuronidation Vmax x UGT activity (1/h)") # Table 2 'Vugt' 65.59 +/- 23.25 h-1
    km_glucuronidation_sn38 <- 2.69; label("SN38 glucuronidation Michaelis constant (uM)") # Table 2 'Kugt' 2.69 +/- 0.9 uM

    # --- DNA / TOP1 / SN38 complex kinetics (Table 2) ---
    kon_dna_top1 <- 0.75; label("DNA/TOP1 complex formation rate constant (1/(uM*h))") # Table 2 'kf1' 0.75 +/- 0.21 uM-1 h-1
    koff_dna_top1 <- 118.33; label("DNA/TOP1 complex dissociation rate constant (1/h)") # Table 2 'kr1' 118.33 +/- 35.12 h-1
    kon_dna_top1_sn38 <- 2432.42; label("DNA/TOP1/SN38 complex formation rate constant (1/(uM*h))") # Table 2 'kf2' 2432.42 +/- 967.28 uM-1 h-1
    koff_dna_top1_sn38 <- 2.56; label("DNA/TOP1/SN38 complex dissociation rate constant (1/h)") # Table 2 'kr2' 2.56 +/- 0.77 h-1
    k_compl_icompl <- 0.0035; label("Irreversible complex formation rate constant (1/h)") # Table 2 'kIrr' 0.0035 +/- 0.0025 h-1
    kentry <- 10.42; label("DNA TOP1-entry-site spacing in base pairs (unitless)") # Table 2 'kentry' 10.42 +/- 3.1 base pairs
    kftop <- 0.018; label("TOP1 protein formation rate (uM/h)") # Table 2 'kftop' 0.018 +/- 0.009 uM h-1

    # --- Circadian amplitudes of enzyme/transporter translation (Table 2) ---
    # Zero for non-synchronized ('cancer') cells; these fitted values for
    # synchronized ('healthy') cells.
    ampCES <- 0.9; label("Amplitude of CES circadian rhythm in CPT11 bioactivation (1/h)") # Table 2 'A CES' 0.9 +/- 0.09
    ampUGT <- 0.45; label("Amplitude of UGT circadian rhythm in SN38 glucuronidation (1/h)") # Table 2 'A UGT' 0.45 +/- 0.31
    ampABCcpt <- 0.37; label("Amplitude of ABC_CPT circadian rhythm in CPT11 efflux (1/h)") # Table 2 'A ABC_CPT' 0.37 +/- 0.32
    ampABCsn <- 0.22; label("Amplitude of ABC_SN circadian rhythm in SN38 efflux (1/h)") # Table 2 'A ABC_SN' 0.22 +/- 0.18

    # --- Set / inherited constants (not estimated in the PK-PD fit) ---
    Mprot <- fixed(1); label("Mean circadian translation rate (1/h)") # Eq. 12 text: M set to 1 so mean protein activity = 1
    kdprot <- fixed(1); label("Enzyme/transporter degradation rate (1/h)") # Eq. 12 text: kd set to 1 so mean protein activity = 1
    kdtop <- fixed(1); label("TOP1 degradation rate (1/h)") # Not tabulated; assumed = kdprot (common protein kd=1), giving TOP1 steady state kftop/kdtop = 0.018 uM (Text S1: TOP1 total ~0.025 uM)
    period_circadian <- fixed(26.833); label("Circadian period (h)") # Table 1 / Results: 26 h 50 min
    phiCES <- fixed(16.667); label("CES circadian phase (h)") # Table 1 CES2 phase 16 h 40 min
    phiUGT <- fixed(14.533); label("UGT circadian phase (h)") # Table 1 UGT1A1 phase 14 h 32 min
    phiABCcpt <- fixed(15.967); label("ABC_CPT circadian phase (h)") # Table 1 ABCB1 phase 15 h 58 min (dominant CPT11 effluxer; matches Figure 7A)
    phiABCsn <- fixed(13.6); label("ABC_SN circadian phase (h)") # Table 1 ABCG2 phase 13 h 36 min (dominant SN38 effluxer; matches Figure 7A)
    v_extracellular <- fixed(2.5e-3); label("Extracellular medium volume (L)") # Model description: Vout = 2.5e-3 L
    v_intracellular <- fixed(8e-6); label("Total intracellular volume (L)") # Model description: 8e-12 L/cell x 1e6 cells = 8e-6 L
  })

  model({
    # --- Verapamil switch on CPT11 efflux Vmax (Results) ---
    veffcpt <- VeffCPT * (1 - CONMED_VERAPAMIL) + VeffCPTvera * CONMED_VERAPAMIL

    # --- Volume scaling: an intracellular-referenced molar flux changes the
    # large extracellular pool by the factor Vin/Vout (Eqs. 1, 3, 6 LHS) ---
    vratio <- v_intracellular / v_extracellular

    # --- DNA TOP1-binding-site capacity (Text S1 section 3.1):
    # entry site every kentry bp; 3.2e9 bp/cell / (Avogadro * kentry * Vcell),
    # Vcell = 8e-12 L, converted to uM ---
    DNA_total <- 3.2e9 / (6.022e23 * kentry * 8e-12) * 1e6

    # --- Circadian enzyme/transporter activities: closed-form steady solution
    # of Eq. 12  d[P]/dt = Mprot + amp*cos(2*pi/Tper*(t - phi)) - kdprot*P.
    # Mean = Mprot/kdprot = 1; amplitude attenuated by 1/sqrt(kd^2+omega^2) and
    # lagged by atan(omega/kd) (~1 h). Equivalent to the authors' steady
    # (second-period-onward) oscillation; driven off model time t (CT0 = t 0). ---
    omega <- 2 * 3.141592653589793 / period_circadian
    atten <- 1 / sqrt(kdprot * kdprot + omega * omega)
    plag <- atan(omega / kdprot)
    CES <- Mprot / kdprot + ampCES * atten * cos(omega * (t - phiCES) - plag)
    UGT <- Mprot / kdprot + ampUGT * atten * cos(omega * (t - phiUGT) - plag)
    ABCcpt <- Mprot / kdprot + ampABCcpt * atten * cos(omega * (t - phiABCcpt) - plag)
    ABCsn <- Mprot / kdprot + ampABCsn * atten * cos(omega * (t - phiABCsn) - plag)

    # --- Michaelis-Menten fluxes (uM/h) ---
    efflux_cpt <- veffcpt * ABCcpt * cpt11_in / (KeffCPT + cpt11_in)
    activ_cpt <- vmax_activation_cpt11 * CES * cpt11_in / (km_activation_cpt11 + cpt11_in)
    efflux_sn <- VeffSN * ABCsn * sn38_in / (KeffSN + sn38_in)
    glucuro_sn <- vmax_glucuronidation_sn38 * UGT * sn38_in / (km_glucuronidation_sn38 + sn38_in)
    # SN38G transport parameters assumed equal to SN38 (Eqs. 6-7 text)
    efflux_sng <- VeffSN * ABCsn * sn38g_in / (KeffSN + sn38g_in)

    # --- Available DNA binding sites (Text S1) ---
    DNA_unbound <- DNA_total - dnatop1 - compl - icompl

    # --- ODE system (Eqs. 1-11) ---
    d/dt(cpt11_out) <- vratio * (-kupCPT * cpt11_out + efflux_cpt)
    d/dt(cpt11_in) <- kupCPT * cpt11_out - efflux_cpt - activ_cpt
    d/dt(sn38_out) <- vratio * (-kupSN * sn38_out + efflux_sn)
    d/dt(sn38_in) <- kupSN * sn38_out - efflux_sn + activ_cpt - glucuro_sn -
      kon_dna_top1_sn38 * dnatop1 * sn38_in + koff_dna_top1_sn38 * compl
    d/dt(sn38g_out) <- vratio * (-kupSN * sn38g_out + efflux_sng)
    d/dt(sn38g_in) <- kupSN * sn38g_out - efflux_sng + glucuro_sn
    d/dt(top1) <- kftop - kdtop * top1 - kon_dna_top1 * top1 * DNA_unbound +
      koff_dna_top1 * dnatop1 + koff_dna_top1_sn38 * compl
    d/dt(dnatop1) <- kon_dna_top1 * top1 * DNA_unbound - kon_dna_top1_sn38 * dnatop1 * sn38_in - koff_dna_top1 * dnatop1
    d/dt(compl) <- kon_dna_top1_sn38 * dnatop1 * sn38_in - koff_dna_top1_sn38 * compl - k_compl_icompl * compl
    d/dt(icompl) <- k_compl_icompl * compl

    # --- Drug-free steady-state baseline (pre-exposure): TOP1 at kftop/kdtop,
    # about one third bound to DNA (Text S1) ---
    top1(0) <- kftop / kdtop
    dnatop1(0) <- kon_dna_top1 * (kftop / kdtop) * DNA_total / (koff_dna_top1 + kon_dna_top1 * (kftop / kdtop))

    # --- Observables ---
    Ccpt11_out <- cpt11_out
    Ccpt11_in <- cpt11_in
    Csn38_out <- sn38_out
    Csn38_in <- sn38_in
    Csn38g_out <- sn38g_out
    Csn38g_in <- sn38g_in
    dna_damage <- icompl
    top1_bound <- dnatop1 + compl + icompl
    top1_total <- top1 + dnatop1 + compl + icompl
    pct_top1_bound <- 100 * top1_bound / top1_total
  })
}
