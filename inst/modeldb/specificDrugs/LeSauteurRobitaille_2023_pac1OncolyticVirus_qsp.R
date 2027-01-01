LeSauteurRobitaille_2023_pac1OncolyticVirus_qsp <- function() {
  description <- paste(
    "QSP. Human (in silico; tumour-growth parameters fitted to the KGN human",
    "granulosa cell tumour line in vitro, drug PK and PD digitised from",
    "published studies). Le Sauteur-Robitaille 2023 quantitative systems",
    "pharmacology model of combination therapy for ovarian granulosa cell",
    "tumours (GCT) with a TRAIL-producing oncolytic vaccinia virus plus the",
    "pro-apoptotic small molecule PAC-1 (first procaspase-activating",
    "compound). Eighteen ODEs. A cell-cycle tumour-growth core (quiescent",
    "Q, G1, and a six-compartment active-phase transit chain built by the",
    "linear-chain technique) is coupled to oncolytic-virus infection",
    "dynamics (infected cells, free virions), an innate immune layer",
    "(cytokine and phagocyte populations), a two-compartment oral PAC-1 PK",
    "model and an irreversible-binding TRAIL target-mediated drug",
    "disposition (TMDD) model. Drug killing enters tumour-cell death through",
    "a Greco interaction-surface pharmacodynamic function of PAC-1 and",
    "TRAIL. Deterministic: the integrated model runs at population typical",
    "values (the TRAIL and PAC-1 PK sub-models were fitted in Monolix with",
    "IIV, but no variance components are reported). See the vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Le Sauteur-Robitaille J, Crosley P, Hitt M, Jenner AL, Craig M (2023).",
    "Mathematical modeling predicts pathways to successful implementation of",
    "combination TRAIL-producing oncolytic virus and PAC-1 to treat granulosa",
    "cell tumors of the ovary. Cancer Biol Ther 24(1):2283926.",
    "doi:10.1080/15384047.2023.2283926. PMCID: PMC10783843.",
    "Model equations from Equations 1-40 (equation images); parameter values",
    "from Supplementary Information Tables 1-3. The immune and viral",
    "sub-model parameters are inherited from Jenner et al. 2021",
    "(J Immunother Cancer 9:e001387, doi:10.1136/jitc-2020-001387), whose",
    "supplement (Table TS1) fixes the units of the phagocyte state P at",
    "10^10 cells; all parameter values used here are the ones tabulated in",
    "the Le Sauteur-Robitaille supplement.",
    sep = " "
  )
  vignette <- "LeSauteurRobitaille_2023_pac1OncolyticVirus_qsp"

  # Every state is a paper-mechanistic tumour / virus / immune / drug species.
  # Names are readable forms of the paper's symbols: quiescent = Q,
  # g1 = G1, active1..active6 = A1..A6, infected = I, virus = V,
  # cytokine = C, phagocyte = P, pac_gi = PA, pac_central = PAC,
  # pac_periph = Pe, trail = T, trail_complex = TP, trail_periph = TA.
  paper_specific_compartments <- c(
    "quiescent",
    "g1",
    "active1",
    "active2",
    "active3",
    "active4",
    "active5",
    "active6",
    "infected",
    "virus",
    "cytokine",
    "phagocyte",
    "pac_gi",
    "pac_central",
    "pac_periph",
    "trail",
    "trail_complex",
    "trail_periph"
  )
  paper_specific_parameters <- c(
    "k_g1_active1",
    "prod_trail",
    "chalf",
    "cprodmax",
    "cprodstar",
    "ec50pac",
    "ec50tr",
    "emaxpac",
    "emaxtr",
    "kelim",
    "potency",
    "trail_homeostatic",
    "trail_receptor_total",
    "k_quiescent_g1",
    "k_contact_phagocyte_tumor"
  )

  # oral PAC-1; the virus is set through the solve's initial conditions.
  dosing <- "pac_gi"
  units <- list(
    time = "day",
    dosing = paste(
      "two routes: oral PAC-1 enters pac_gi in ng (mg dose x 1e6); the",
      "oncolytic virus is introduced as an initial number of virions on the",
      "virus state (multiplicity of infection x initial tumour cell count)"
    ),
    concentration = paste(
      "tumour / immune cell states in absolute cells, except phagocyte in",
      "10^10 cells and virus in virions; pac_central and pac_periph in",
      "ng/mL (pac_gi in ng); trail and trail_complex in ng/mL,",
      "trail_periph in ng"
    )
  )

  covariateData <- list()

  # What each ODE state holds, in what amount units. Verified against the
  # Equations 1-40 images, the Materials and methods narrative, and
  # Supplementary Tables 1-3; the phagocyte 10^10-cell unit is confirmed in
  # Jenner 2021 Table TS1.
  compartmentData <- list(
    quiescent = list(analyte = "quiescent tumour cells", units = "cell", specimen = "tumor", verified = TRUE),
    g1 = list(analyte = "G1-phase tumour cells", units = "cell", specimen = "tumor", verified = TRUE),
    active1 = list(
      analyte = "active-phase tumour cells (transit 1)",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    active2 = list(
      analyte = "active-phase tumour cells (transit 2)",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    active3 = list(
      analyte = "active-phase tumour cells (transit 3)",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    active4 = list(
      analyte = "active-phase tumour cells (transit 4)",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    active5 = list(
      analyte = "active-phase tumour cells (transit 5)",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    active6 = list(
      analyte = "active-phase tumour cells (transit 6, mitotic)",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    infected = list(analyte = "virus-infected tumour cells", units = "cell", specimen = "tumor", verified = TRUE),
    virus = list(analyte = "free oncolytic virions", units = "virions", specimen = "tumor", verified = TRUE),
    cytokine = list(analyte = "pro-inflammatory cytokine", units = "ng/mL", specimen = "tumor", verified = TRUE),
    phagocyte = list(
      analyte = "innate immune (phagocyte) cells",
      units = "10^10 cell",
      specimen = "tumor",
      verified = TRUE
    ),
    pac_gi = list(analyte = "PAC-1", units = "ng", specimen = "administration site", verified = TRUE),
    pac_central = list(analyte = "PAC-1", units = "ng/mL", specimen = "plasma", verified = TRUE),
    pac_periph = list(analyte = "PAC-1", units = "ng/mL", specimen = "tissue", verified = TRUE),
    trail = list(analyte = "free TRAIL ligand", units = "ng/mL", specimen = "plasma", verified = TRUE),
    trail_complex = list(analyte = "TRAIL-receptor complex", units = "ng/mL", specimen = "plasma", verified = TRUE),
    trail_periph = list(analyte = "TRAIL in peripheral tissue", units = "ng", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human (in silico; in vitro KGN GCT-derived growth parameters)",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Ovarian granulosa cell tumour (GCT). No animal model of GCT exists, so",
      "tumour-growth parameters were fitted to a KGN human GCT cell-line",
      "proliferation assay (15,000 cells seeded); drug PK/PD and the viral and",
      "immune sub-models were taken from published studies and translated to a",
      "human in silico setting.",
      sep = " "
    ),
    dose_range = paste(
      "Oral PAC-1 75-1000 mg daily (28-day cycles: 21 days on, 7 days off,",
      "per Danciu et al.); oncolytic virus introduced at a multiplicity of",
      "infection of 0.03 virions per cell.",
      sep = " "
    ),
    notes = paste(
      "Tumour-growth parameters a1, a2, d2 fitted to the KGN proliferation",
      "assay; d3 and ktr derived from the number of active-phase transit",
      "compartments and the intermitotic time. Viral and innate-immune",
      "parameters inherited from Jenner et al. 2021 (vaccinia-virus arm).",
      "TRAIL TMDD parameters fitted in Monolix to Kelley et al. 2001 data;",
      "PAC-1 two-compartment PK fitted to Danciu et al. 2023; PD interaction",
      "parameters from Cardinal et al. 2022.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # All parameters are fixed: the published integrated model runs at
    # population typical values (no IIV / residual-error components are
    # tabulated). Time is in DAYS. Values are from the Le Sauteur-Robitaille
    # supplement unless noted. See the vignette source-trace table.
    # =====================================================================

    # --- Tumour cell-cycle growth (Supp Table 1). a1, a2, d2 fitted to the
    #     KGN proliferation assay; d3, ktr calculated from the transit-chain
    #     count (j = 6) and the intermitotic time (ktr = j / tau,
    #     tau = 0.7097 d). ---
    k_quiescent_g1 <- fixed(3.3498)  ; label("Quiescent-to-G1 transition rate (1/day)")        # Supp Table 1 a1 = 3.3498, 'Fit from data'
    k_g1_active1 <- fixed(1.44)    ; label("G1-to-active-phase transition rate (1/day)")      # Supp Table 1 a2 = 1.44, 'Fit from data'
    kdeath_g1 <- fixed(0.2)     ; label("G1 apoptotic rate (1/day)")                       # Supp Table 1 d2 = 0.2, 'Fit from data'
    kdeath_active <- fixed(0.1732)  ; label("Active-phase apoptotic rate (1/day)")             # Supp Table 1 d3 = 0.1732, 'Calculated'
    ktr <- fixed(8.4540) ; label("Active-phase transit rate (1/day)")              # Supp Table 1 ktr = 8.4540, 'Calculated' (= 6 / 0.7097)

    # --- Oncolytic-virus infection and lysis (Supp Table 1; Jenner 2021,
    #     vaccinia arm). ---
    kinfect_max <- fixed(0.054) ; label("Virion infection rate (1/day)")                 # Supp Table 1 kappa = 0.054, 'Jenner et al.'
    kdeath_infected <- fixed(2.48)  ; label("Infected-cell lysis rate (1/day)")              # Supp Table 1 delta = 2.48, 'Jenner et al.'
    n_burst <- fixed(1.12)  ; label("Virion burst size (virions/cell)")              # Supp Table 1 alpha = 1.12, 'Jenner et al.'
    kdecay_virion <- fixed(40.3)  ; label("Virion decay rate (1/day)")                     # Supp Table 1 omega = 40.3, 'Jenner et al.'
    ec50_infection <- fixed(0.51); label("Virion half-effect concentration (virions)")    # Supp Table 1 eta_1/2 = 0.51, 'Jenner et al.'

    # --- Innate immune layer (Supp Table 1; Jenner 2021). The phagocyte state
    #     is in 10^10 cells (Jenner 2021 Table TS1), so kcp is used as the
    #     tabulated numeric value. ---
    k_contact_phagocyte_tumor <- fixed(9.23)      ; label("Phagocyte-tumour cell contact rate (1/day)")             # Supp Table 1 kp = 9.23, 'Jenner et al.'
    slope_inhibition_phagocytosis_quiescent <- fixed(0.064)     ; label("Phagocyte digestion constant, quiescent cells (unitless)")          # Supp Table 1 kQ = 0.064, 'Jenner et al.'
    slope_inhibition_phagocytosis_cycling <- fixed(0.064)     ; label("Phagocyte digestion constant, cycling cells (unitless)")            # Supp Table 1 ks = 0.064, 'Jenner et al.' (kq = ks)
    ec50_prod_cytokine <- fixed(0.00011) ; label("Cytokine production half-effect (10^10 cells/day)")   # Supp Table 1 Psi_1/2 = 0.00011, 'Jenner et al.'
    kprod_immune_cell <- fixed(4.6754)   ; label("Maximal immune cell production rate (10^10 cells/day)")   # Supp Table 1 k_cp = 4.6754, 'Jenner et al.'
    chalf <- fixed(0.739)  ; label("Phagocyte production half-effect (ng/mL)")               # Supp Table 1 C_1/2 = 0.739, 'Jenner et al.'
    kdeath_phagocyte <- fixed(0.35)  ; label("Phagocyte death rate (1/day)")                           # Supp Table 1 gamma_P = 0.35, 'Jenner et al.'
    cprodstar <- fixed(3.9863e-4) ; label("Homeostatic cytokine production rate (ng/mL/day)")# Supp Table 1 C_prod* = 3.9863e-4, 'Jenner et al.'
    cprodmax <- fixed(1.429) ; label("Maximal cytokine production rate (ng/mL/day)")         # Supp Table 1 C_prod_max = 1.429, 'Jenner et al.'
    kelim <- fixed(0.16139) ; label("Cytokine elimination rate (1/day)")                     # Supp Table 1 k_elim = 0.16139, 'Jenner et al.'

    # --- PAC-1 two-compartment oral PK (Supp Table 2; fitted to Danciu et al.
    #     2023). pac_gi is in ng; pac_central / pac_periph in ng/mL. ---
    ka <- fixed(2.96)     ; label("PAC-1 oral absorption rate (1/day)")             # Supp Table 2 ka = 2.96
    vc_pac1 <- fixed(3390.45); label("PAC-1 central volume (mL)")                      # Supp Table 2 V_PAC = 3390.45
    kel_pac1 <- fixed(61.97)   ; label("PAC-1 elimination rate (1/day)")                 # Supp Table 2 kep = 61.97
    k12_pac1 <- fixed(183.49) ; label("PAC-1 central-to-peripheral rate (1/day)")       # Supp Table 2 k12P = 183.49
    k21_pac1 <- fixed(1.18)   ; label("PAC-1 peripheral-to-central rate (1/day)")       # Supp Table 2 k21P = 1.18

    # --- TRAIL irreversible-binding TMDD (Supp Table 2; fitted in Monolix to
    #     Kelley et al. 2001). ---
    prod_trail <- fixed(7.5837e-6) ; label("TRAIL production from virus (ng/mL/cell)") # Supp Table 2 alpha_T = 7.5837e-6
    kel <- fixed(45)      ; label("TRAIL elimination rate (1/day)")                 # Supp Table 2 kel = 45
    kon <- fixed(0.026)   ; label("TRAIL receptor binding rate (1/day)")            # Supp Table 2 kon = 0.026
    trail_receptor_total <- fixed(457.49)   ; label("Total TRAIL receptor concentration (ng/mL)")     # Supp Table 2 R0 = 457.49
    k12 <- fixed(11.38)   ; label("TRAIL central-to-peripheral rate (1/day)")       # Supp Table 2 k12 = 11.38
    k21 <- fixed(0.0043)  ; label("TRAIL peripheral-to-central rate (1/day)")       # Supp Table 2 k21 = 0.0043
    vc_trail <- fixed(100.04)   ; label("TRAIL central volume (mL)")                      # Supp Table 2 V = 100.04
    kint <- fixed(22.15)  ; label("TRAIL complex internalization rate (1/day)")     # Supp Table 2 kint = 22.15
    trail_homeostatic <- fixed(0.08090) ; label("Homeostatic TRAIL concentration (ng/mL)")     # Supp Table 1 T* = 0.08090, 'Xiang et al.'

    # --- Combination pharmacodynamics, Greco interaction surface (Supp
    #     Table 3; Cardinal et al. 2022). ---
    emaxpac <- fixed(0.8764) ; label("Maximum efficacy of PAC-1 (fraction)")        # Supp Table 3 Emax_PAC = 0.8764
    emaxtr <- fixed(0.438)   ; label("Maximum efficacy of TRAIL (fraction)")        # Supp Table 3 Emax_TRAIL = 0.438
    ec50pac <- fixed(1176.7) ; label("PAC-1 half-effect concentration (ng/mL)")     # Supp Table 3 EC50_PAC = 1176.7
    ec50tr <- fixed(5)       ; label("TRAIL half-effect concentration (ng/mL)")     # Supp Table 3 EC50_TRAIL = 5
    hill_pac1 <- fixed(1.35)  ; label("PAC-1 Hill coefficient (unitless)")           # Supp Table 3 gamma_PAC = 1.35
    hill_trail <- fixed(0.874)  ; label("TRAIL Hill coefficient (unitless)")           # Supp Table 3 gamma_TRAIL = 0.874
    potency <- fixed(0.8)    ; label("Combination potency term, synergy < 1 (unitless)")  # Supp Table 3 Psi = 0.8
  })

  model({
    # ===================================================================
    # Derived quantities.
    # ===================================================================
    # Total cells in the active phase (sum of the transit chain), Eq 5.
    n_active <- active1 + active2 + active3 + active4 + active5 + active6

    # Homeostatic intrinsic TRAIL production, calculated so that d(trail)/dt = 0
    # in the treatment-absent steady state (Materials and methods: "T_prod was
    # calculated directly assuming homeostasis for T(t)").
    trail_complex_ss <- kon * trail_receptor_total * trail_homeostatic / (kint + kon * trail_homeostatic)
    tprod <- kel * trail_homeostatic + kon * (trail_receptor_total - trail_complex_ss) * trail_homeostatic

    # Saturating virion infection rate, Eq 6: kappa * V / (eta_1/2 + V).
    inf_rate <- kinfect_max * virus / (ec50_infection + virus)

    # Innate immune phagocytosis pressures, Eqs 9-10.
    psi_q <- k_contact_phagocyte_tumor * phagocyte / (1 + slope_inhibition_phagocytosis_quiescent * quiescent)
    psi_g <- k_contact_phagocyte_tumor * phagocyte / (1 + slope_inhibition_phagocytosis_cycling * g1)
    # Total immune pressure, Eq 12.
    psi_total <- psi_g * (g1 + n_active) + psi_q * quiescent
    # Cytokine production, Eq 11 (rho = 1).
    cprod <- cprodstar +
      (cprodmax - cprodstar) * (kdeath_infected * infected + psi_total) /
        (ec50_prod_cytokine + kdeath_infected * infected + psi_total)
    # Cytokine-driven phagocyte recruitment, Eq 13.
    phi_c <- kprod_immune_cell * cytokine / (chalf + cytokine)

    # Combination PD interaction surface (Greco), Eq 22. TRAIL drives the
    # effect through its excess over the homeostatic concentration; the excess
    # is floored at zero so the non-integer Hill power is always real (TRAIL
    # only rises above T* during treatment).
    trail_excess <- trail - trail_homeostatic
    xp <- (pac_central / (potency * ec50pac))^hill_pac1
    xt <- (max(trail_excess, 0.0) / (potency * ec50tr))^hill_trail
    e_combo <- (emaxpac * xp + emaxtr * xt +
      (emaxpac + emaxtr - emaxpac * emaxtr) * xp * xt) /
      (1 + xp + xt + xp * xt)

    # Shared tumour-cell death enhancement entering the active-phase states.
    cycling_death <- kdeath_active * (1 + e_combo) + inf_rate + psi_g

    # ===================================================================
    # Tumour growth through the cell cycle (Eqs 23-27).
    # ===================================================================
    d/dt(quiescent) <- 2 * ktr * active6 - k_quiescent_g1 * quiescent - psi_q * quiescent
    d/dt(g1) <- k_quiescent_g1 * quiescent -
      (k_g1_active1 + kdeath_g1 * (1 + e_combo) + inf_rate + psi_g) * g1
    d/dt(active1) <- k_g1_active1 * g1 - ktr * active1 - cycling_death * active1
    d/dt(active2) <- ktr * (active1 - active2) - cycling_death * active2
    d/dt(active3) <- ktr * (active2 - active3) - cycling_death * active3
    d/dt(active4) <- ktr * (active3 - active4) - cycling_death * active4
    d/dt(active5) <- ktr * (active4 - active5) - cycling_death * active5
    d/dt(active6) <- ktr * (active5 - active6) - cycling_death * active6

    # ===================================================================
    # Oncolytic-virus dynamics (Eqs 28-29). G1 and active cells are infected;
    # each infection consumes one virion; lysis releases alpha virions.
    # ===================================================================
    d/dt(infected) <- inf_rate * (g1 + n_active) - kdeath_infected * infected
    d/dt(virus) <- n_burst * kdeath_infected * infected - kdecay_virion * virus -
      inf_rate * (g1 + n_active)

    # ===================================================================
    # Innate immune layer (Eqs 30-31).
    # ===================================================================
    d/dt(cytokine) <- cprod - kelim * cytokine
    d/dt(phagocyte) <- phi_c - kdeath_phagocyte * phagocyte

    # ===================================================================
    # PAC-1 two-compartment oral PK (Eqs 32-34). pac_gi in ng, so the
    # absorption flux is divided by the central volume to give ng/mL.
    # ===================================================================
    d/dt(pac_gi) <- -ka * pac_gi
    d/dt(pac_central) <- ka * pac_gi / vc_pac1 - kel_pac1 * pac_central -
      k12_pac1 * pac_central + k21_pac1 * pac_periph
    d/dt(pac_periph) <- k12_pac1 * pac_central - k21_pac1 * pac_periph

    # ===================================================================
    # TRAIL irreversible-binding TMDD (Eqs 35-37). Infected-cell lysis
    # produces TRAIL at rate alpha_T; intrinsic production tprod maintains the
    # homeostatic baseline; trail_periph is an amount (ng), converted back to
    # concentration via vt.
    # ===================================================================
    d/dt(trail) <- prod_trail * kdeath_infected * infected - kel * trail -
      kon * (trail_receptor_total - trail_complex) * trail - k12 * trail +
      k21 * trail_periph / vc_trail + tprod
    d/dt(trail_complex) <- kon * trail_receptor_total * trail - (kint + kon * trail) * trail_complex
    d/dt(trail_periph) <- k12 * trail * vc_trail - k21 * trail_periph

    # ===================================================================
    # Intrinsic TRAIL homeostatic initial conditions (Materials and methods).
    # The tumour, virus and immune states start at zero (rxode2 default) and
    # are set per scenario via the event table / inits in the vignette.
    # ===================================================================
    trail(0) <- trail_homeostatic
    trail_complex(0) <- trail_complex_ss
    trail_periph(0) <- k12 * vc_trail * trail_homeostatic / k21

    # No residual-error model and no IIV: the integrated model is simulated
    # deterministically at population typical values (see description / Errata).
  })
}
