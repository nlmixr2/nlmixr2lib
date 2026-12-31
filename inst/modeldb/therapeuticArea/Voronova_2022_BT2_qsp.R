Voronova_2022_BT2_qsp <- function() {
  description <- paste(
    "QSP (mouse). Systems-pharmacology model of branched-chain amino acid",
    "(BCAA: leucine, isoleucine, valine) and branched-chain keto acid",
    "(BCKA: KIC, KIV, KMV) catabolism in plasma and cardiac tissue, with the",
    "BCKD-kinase (BCKDK) inhibitor BT2 (Voronova 2022). Reversible",
    "BCAT-mediated transamination (ping-pong kinetics) feeds BCKD-mediated",
    "oxidative decarboxylation; active BCKD is set by a BCKDK/PP2Cm",
    "quasi-steady-state balance that KIC and BT2 allosterically inhibit. A",
    "one-compartment BT2 PK with first-order absorption/elimination and",
    "dose-dependent bioavailability drives the inhibition, and cardiac BCAA",
    "excess drives a left-ventricular-ejection-fraction (LVEF) turnover.",
    "Deterministic (no IIV or residual error); a parallel no-drug reference",
    "system (states suffixed _b / _hb) supplies the placebo-adjusted",
    "percent-change read-outs. Default ini() values reproduce the healthy",
    "mouse; set k_prot_h = 15, bcat_h = 30.37 and kin_phosp_rat_h = 2.57 for",
    "the transverse-aortic-constriction (TAC) heart-failure state.",
    sep = " "
  )
  reference <- paste(
    "Voronova V, Sokolov V, Morias Y, Jonsson Schmunk L, Osipov M, Botesteanu DA,",
    "Benson N, Nelander K, Bottino D, Helmlinger G, Chen YH, Peskov K (2022).",
    "Evaluation of therapeutic strategies targeting BCAA catabolism using a",
    "systems pharmacology model. Front Pharmacol 13:993422.",
    "doi:10.3389/fphar.2022.993422. PMCID: PMC9744226.",
    "Model equations and parameter values from the Supplementary Material",
    "(Tables S1-S2, eq. 1-27) and the authors' as-run Monolix 2019R1 source",
    "(Supplementary Data File); where the Monolix code and the printed table",
    "disagree, the as-run code is followed (see vignette Errata).",
    sep = " "
  )
  vignette <- "Voronova_2022_BT2_qsp"

  units <- list(time = "h", dosing = "mg/kg", concentration = "umol/L")

  # Oral BT2 is dosed into the depot; the metabolite pools are endogenous and
  # never receive a dose record.
  dosing <- c("depot_bt2")

  # DOSE_BT2_MGKG carries the oral BT2 dose level (mg/kg) per dose record; it
  # sets the saturable bioavailability f = ed50_bt2 / (ed50_bt2 + DOSE_BT2_MGKG)
  # and must equal the dosed amount (mg/kg) on each BT2 record.
  covariateData <- list(
    DOSE_BT2_MGKG = list(
      description = "Administered oral BT2 dose level per dose (mg/kg body weight)",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-record dose level driving the dose-dependent BT2 bioavailability",
        "f = ed50_bt2 / (ed50_bt2 + DOSE_BT2_MGKG) (Supplementary eq. for the",
        "iv(adm=1) macro). Experimental levels: 15, 40, 120 mg/kg single oral",
        "dose or 40 mg/kg once daily. Must match the dosed amount on each BT2",
        "record; set 0 for the vehicle (no-drug) arm.",
        sep = " "
      ),
      source_name = "DOSE_BT2"
    )
  )

  # Every ODE state is a metabolite pool or a bookkeeping state of this
  # mechanistic model; none maps onto a canonical PK compartment role. The _b
  # (plasma) and _hb (heart) suffixes are the parallel no-drug reference system
  # the authors run alongside the treated system to form placebo-adjusted
  # percent-change outputs; _h marks cardiac tissue.
  paper_specific_compartments <- c(
    "depot_bt2",
    "central_bt2",
    "leu",
    "ile",
    "val",
    "kic",
    "kiv",
    "kmv",
    "leu_h",
    "ile_h",
    "val_h",
    "kic_h",
    "kiv_h",
    "kmv_h",
    "leu_b",
    "ile_b",
    "val_b",
    "kic_b",
    "kiv_b",
    "kmv_b",
    "leu_hb",
    "ile_hb",
    "val_hb",
    "kic_hb",
    "kiv_hb",
    "kmv_hb",
    "lvef_dec"
  )

  paper_specific_parameters <- c(
    "nh_bt2",
    "keq_leu",
    "keq_ile",
    "keq_val",
    "ki_kic",
    "prot_fr",
    "k_prot_h",
    "conc_atp",
    "conc_bcat",
    "conc_ketoglutarate",
    "bckd_total",
    "bcat_h",
    "bckd_h_total",
    "lvef_gain",
    "lvef_to"
  )

  compartmentData <- list(
    depot_bt2 = list(analyte = "BT2", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central_bt2 = list(analyte = "BT2", units = "mg/kg", specimen = "plasma", verified = TRUE),
    leu = list(analyte = "leucine", units = "umol/L", specimen = "plasma", verified = TRUE),
    ile = list(analyte = "isoleucine", units = "umol/L", specimen = "plasma", verified = TRUE),
    val = list(analyte = "valine", units = "umol/L", specimen = "plasma", verified = TRUE),
    kic = list(analyte = "alpha-ketoisocaproate (KIC)", units = "umol/L", specimen = "plasma", verified = TRUE),
    kiv = list(analyte = "alpha-ketoisovalerate (KIV)", units = "umol/L", specimen = "plasma", verified = TRUE),
    kmv = list(
      analyte = "alpha-keto-beta-methylvalerate (KMV)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    leu_h = list(analyte = "leucine", units = "umol/L", specimen = "tissue", verified = TRUE),
    ile_h = list(analyte = "isoleucine", units = "umol/L", specimen = "tissue", verified = TRUE),
    val_h = list(analyte = "valine", units = "umol/L", specimen = "tissue", verified = TRUE),
    kic_h = list(analyte = "alpha-ketoisocaproate (KIC)", units = "umol/L", specimen = "tissue", verified = TRUE),
    kiv_h = list(analyte = "alpha-ketoisovalerate (KIV)", units = "umol/L", specimen = "tissue", verified = TRUE),
    kmv_h = list(
      analyte = "alpha-keto-beta-methylvalerate (KMV)",
      units = "umol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    leu_b = list(analyte = "leucine (no-drug reference)", units = "umol/L", specimen = "plasma", verified = TRUE),
    ile_b = list(analyte = "isoleucine (no-drug reference)", units = "umol/L", specimen = "plasma", verified = TRUE),
    val_b = list(analyte = "valine (no-drug reference)", units = "umol/L", specimen = "plasma", verified = TRUE),
    kic_b = list(
      analyte = "alpha-ketoisocaproate (KIC, no-drug reference)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    kiv_b = list(
      analyte = "alpha-ketoisovalerate (KIV, no-drug reference)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    kmv_b = list(
      analyte = "alpha-keto-beta-methylvalerate (KMV, no-drug reference)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    leu_hb = list(analyte = "leucine (no-drug reference)", units = "umol/L", specimen = "tissue", verified = TRUE),
    ile_hb = list(analyte = "isoleucine (no-drug reference)", units = "umol/L", specimen = "tissue", verified = TRUE),
    val_hb = list(analyte = "valine (no-drug reference)", units = "umol/L", specimen = "tissue", verified = TRUE),
    kic_hb = list(
      analyte = "alpha-ketoisocaproate (KIC, no-drug reference)",
      units = "umol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    kiv_hb = list(
      analyte = "alpha-ketoisovalerate (KIV, no-drug reference)",
      units = "umol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    kmv_hb = list(
      analyte = "alpha-keto-beta-methylvalerate (KMV, no-drug reference)",
      units = "umol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    lvef_dec = list(
      analyte = "BCAA-mediated left-ventricular-ejection-fraction decrement",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (C57Bl/6, female, 8-10 weeks; healthy and TAC heart-failure)",
    n_subjects = NA_integer_,
    n_studies = 6L,
    sex_female_pct = 100,
    disease_state = paste(
      "Healthy mice (six in-house BT2 PK/PD experiments) and transverse-aortic",
      "constriction (TAC) pressure-overload heart-failure mice (LVEF layer from",
      "Chen 2019).",
      sep = " "
    ),
    dose_range = paste(
      "Oral BT2 vehicle, 15, 40 or 120 mg/kg single dose, or 40 mg/kg once",
      "daily; LVEF experiment 40 mg/kg once daily for 6 weeks starting 2 weeks",
      "post-TAC.",
      sep = " "
    ),
    notes = paste(
      "Plasma BCAA/BCKA/BT2 by LC-MS/MS at baseline and 20 min / 1 / 4 / 7 / 24",
      "/ 48 h; cardiac BCAA/BCKA at 48 h (vehicle). Enzyme kinetic constants",
      "curated from Pettit 1978, Paxton 1984, Yennawar 2006 and Wynn 2012;",
      "co-substrate and flux data from Ogawa 2014 and Neinast 2019. See",
      "Supplementary Table S1-S2.",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # Deterministic QSP: every parameter is a fixed curated constant or a fitted
    # point estimate held fixed (no IIV, no residual error). Time in hours (h);
    # metabolite concentrations and dissociation/equilibrium constants in umol/L
    # (uM); catalytic constants converted from 1/s to 1/h (x3600). Values from
    # Voronova 2022 Supplementary Table S2 and the as-run Monolix source.
    # =========================================================================

    # --- BT2 one-compartment PK (Table S2 'BT2-specific parameters') ---------
    ka_bt2 <- fixed(3.4); label("BT2 first-order absorption rate constant (1/h)") # Table S2 Ka = 3.4 (RSE 17.5%)
    cl_bt2 <- fixed(3.24); label("BT2 clearance (mL/h/kg)") # Table S2 CL = 3.24 (RSE 6.95%)
    vd_bt2 <- fixed(112); label("BT2 volume of distribution (mL/kg)") # Table S2 Vd = 112 (RSE 6.61%)
    mw_bt2 <- fixed(247.10); label("BT2 molecular weight (g/mol)") # Table S2 MW = 247.1 (Tso 2014)
    kd_bt2 <- fixed(405.749); label("BT2 dissociation constant for BCKDK inhibition (uM)") # Monolix Kd_BT2 = 405.749; Table S2 406 nM reported as uM (RSE 6.57%)
    nh_bt2 <- fixed(2.11); label("Hill coefficient for BT2 inhibition of BCKDK (unitless)") # Table S2 Nh = 2.11 (RSE 8.96%)
    ed50_bt2 <- fixed(95.8); label("BT2 dose giving 50% bioavailability (mg/kg)") # Table S2 ED50 = 95.8 (RSE 16.3%)

    # --- BCAT transamination kinetics (Table S2; Yennawar 2006) --------------
    kcat_leu <- fixed(337 * 3600); label("BCAT catalytic constant for leucine (1/h)") # Table S2 k_Leu = 337 1/s x3600
    kcat_ile <- fixed(371 * 3600); label("BCAT catalytic constant for isoleucine (1/h)") # Table S2 k_Ile = 371 1/s x3600
    kcat_val <- fixed(290 * 3600); label("BCAT catalytic constant for valine (1/h)") # Table S2 k_Val = 290 1/s x3600
    kd_leu <- fixed(1600); label("BCAT dissociation constant for leucine (uM)") # Table S2 Kd_Leu = 1600
    kd_ile <- fixed(1300); label("BCAT dissociation constant for isoleucine (uM)") # Table S2 Kd_Ile = 1300
    kd_val <- fixed(1600); label("BCAT dissociation constant for valine; assumed as Leu (uM)") # Table S2 Kd_Val = 1600 (assumed same as Leu)
    kd_akg <- fixed(8300); label("BCAT dissociation constant for ketoglutarate (uM)") # Table S2 Kd_KG = 8300
    kd_glutamate <- fixed(22700); label("BCAT dissociation constant for glutamate (uM)") # Table S2 Kd_Glu = 22700
    kd_kic_bcat <- fixed(300); label("BCAT dissociation constant for KIC (uM)") # Table S2 Kd_KIC_BCAT = 300
    kd_kmv_bcat <- fixed(200); label("BCAT dissociation constant for KMV (uM)") # Table S2 Kd_KMV_BCAT = 200
    kd_kiv_bcat <- fixed(300); label("BCAT dissociation constant for KIV; assumed as KIC (uM)") # Table S2 Kd_KIV_BCAT = 300 (assumed same as KIC)
    keq_leu <- fixed(1500); label("BCAT equilibrium constant for leucine transamination (uM)") # Table S2 Keq_Leu = 1500
    keq_ile <- fixed(1020); label("BCAT equilibrium constant for isoleucine transamination (uM)") # Table S2 Keq_Ile = 1020
    keq_val <- fixed(1500); label("BCAT equilibrium constant for valine transamination (uM)") # Table S2 Keq_Val = 1500

    # --- BCKD oxidative decarboxylation kinetics (Table S2; Pettit 1978) -----
    kcat_kic <- fixed(3.3 * 3600); label("BCKD catalytic constant for KIC (1/h)") # Table S2 k_KIC = 3.3 1/s x3600
    kcat_kiv <- fixed(5.5 * 3600); label("BCKD catalytic constant for KIV (1/h)") # Table S2 k_KIV = 5.5 1/s x3600
    kcat_kmv <- fixed(3.3 * 3600); label("BCKD catalytic constant for KMV (1/h)") # Table S2 k_KMV = 3.3 1/s x3600
    kd_kic_bckd <- fixed(50); label("BCKD dissociation constant for KIC (uM)") # Table S2 Kd_KIC_BCKD = 50
    kd_kiv_bckd <- fixed(55); label("BCKD dissociation constant for KIV (uM)") # Table S2 Kd_KIV_BCKD = 55
    kd_kmv_bckd <- fixed(37); label("BCKD dissociation constant for KMV (uM)") # Table S2 Kd_KMV_BCKD = 37

    # --- BCKDK / PP2Cm regulation (Table S2; Paxton 1984, Wynn 2012) ---------
    kd_bckd <- fixed(10); label("BCKDK dissociation constant for BCKD substrate (uM)") # Table S2 Kd_BCKD = 10
    kd_atp <- fixed(33); label("BCKDK dissociation constant for ATP (uM)") # Table S2 Kd_ATP = 33
    ki_kic <- fixed(14); label("BCKDK inhibition constant by KIC (uM)") # Table S2 Ki_KIC = 14
    kd_pp2cm <- fixed(57.8); label("PP2Cm dissociation constant for phospho-BCKD (uM)") # Table S2 Kd_PP2Cm = 57.8

    # --- Physiological / non-estimated constants (Table S2; Neinast 2019) ----
    v_heart <- fixed(9.5e-5); label("Cardiac tissue volume (L)") # Monolix Vheart = 9.5e-5; Table S2 9e-5 (PK-Sim)
    ktr_bcaa <- fixed(21); label("Plasma-to-heart BCAA transfer rate constant (1/h)") # Table S2 ktr = 21
    ktr_bcka <- fixed(21); label("Plasma-to-heart BCKA transfer rate constant (1/h)") # Table S2 ktr = 21
    prot_fr <- fixed(0.5); label("BCAA fraction disposed into protein (fraction)") # Table S2 prot_fr = 0.5
    k_prot_h <- fixed(0); label("Cardiac BCAA-to-protein rate constant; 0 healthy, 15 TAC (1/h)") # Table S2 kprot_heart = 0 (healthy), 15 (TAC)
    conc_atp <- fixed(32.37); label("ATP co-substrate concentration (uM)") # Table S2 ATP = 32.37 (Ogawa 2014)

    # --- Fitted systemic parameters held fixed (Table S2) --------------------
    conc_bcat <- fixed(0.7651); label("Systemic BCAT enzyme level (uM)") # Table S2 BCAT = 0.765 (RSE 18.3%)
    conc_ketoglutarate <- fixed(2.158); label("Ketoglutarate co-substrate concentration (uM)") # Table S2 KG = 2.158 (Ogawa 2014)
    bckd_total <- fixed(20); label("Total systemic BCKD level (uM)") # Table S2 BCKDtot = 20 (fixed)
    kin_phosp_rat <- fixed(4586.9); label("Systemic BCKDK/PP2Cm activity ratio (unitless)") # Monolix kin_phosp_rat = 4586.9; Table S2 R = 4590 (RSE 18.7%)
    v_plasma_bcaa <- fixed(0.6751); label("BCAA volume of distribution (plasma) (L)") # Table S2 Vd_BCAA = 0.675 (RSE 19.2%)

    # --- Fitted cardiac parameters held fixed (Table S2, healthy) ------------
    bcat_h <- fixed(216.93); label("Cardiac BCAT enzyme level; 216.93 healthy, 30.37 TAC (uM)") # Monolix BCAT_h = 216.93; Table S2 217 (RSE 0.0425)
    bckd_h_total <- fixed(366.61); label("Total cardiac BCKD level (uM)") # Monolix BCKD_tot_h = 366.61; Table S2 367 (RSE 2.52)
    kin_phosp_rat_h <- fixed(1.8); label("Cardiac BCKDK/PP2Cm activity ratio; 1.8 healthy, 2.57 TAC (unitless)") # Table S2 r_h = 1.8 (healthy), 2.57 (TAC)

    # --- LVEF disease-progression layer (Table S2; Chen 2019) ----------------
    slope_lvef_decline_tac <- fixed(0.010375); label("BCAA-independent TAC-induced LVEF decline rate constant (1/h)") # Table S2 Kpr = 0.010375 (RSE 12.9%)
    lvef_gain <- fixed(31.34); label("Magnitude of cardiac BCAA effect on LVEF decline (unitless)") # Monolix keff = 31.34; Table S2 31.3 (RSE 13.8%)
    lvef_to <- fixed(0.0043); label("Delay (turnover) of cardiac BCAA effect on LVEF (1/h)") # Monolix lvef_to = 0.0043; Table S2 0.00432 (RSE 29.7%)
  })

  model({
    # =========================================================================
    # Derived constants (Supplementary Material, Model calibration)
    # =========================================================================
    # Glutamate concentration back-solved from the near-equilibrium BCAT
    # condition using Leu and KIC steady-state levels (eq. 13); Leuss = 129.6,
    # KICss = 18.4 uM (Monolix source / Table S1 baselines).
    g <- 129.6 * conc_ketoglutarate * keq_leu * kd_kic_bcat * kd_glutamate / (kd_leu * kd_akg * 18.4)

    # BT2 plasma concentration (uM): amount (mg/kg) / Vd (mL/kg) / MW (g/mol) x1e6
    cc_bt2 <- central_bt2 / vd_bt2 / mw_bt2 * 1e6
    kel_bt2 <- cl_bt2 / vd_bt2

    # =========================================================================
    # Zero-order dietary BCAA intake (eq. 5): 5 g/day food, Leu 0.9%, Ile/Val
    # 0.6%; MW Leu/Ile 131, Val 117 g/mol; per plasma volume vpl, per 24 h.
    # =========================================================================
    ra_leu <- 5 * 0.9 / 100 / 131 * 1e6 / 24 / v_plasma_bcaa
    ra_ile <- 5 * 0.6 / 100 / 131 * 1e6 / 24 / v_plasma_bcaa
    ra_val <- 5 * 0.6 / 100 / 117 * 1e6 / 24 / v_plasma_bcaa

    # =========================================================================
    # Plasma-to-heart BCAA/BCKA exchange (eq. 7-8), treated and reference
    # =========================================================================
    ra_leu_h <- ktr_bcaa * (leu - leu_h)
    ra_ile_h <- ktr_bcaa * (ile - ile_h)
    ra_val_h <- ktr_bcaa * (val - val_h)
    ra_leu_hb <- ktr_bcaa * (leu_b - leu_hb)
    ra_ile_hb <- ktr_bcaa * (ile_b - ile_hb)
    ra_val_hb <- ktr_bcaa * (val_b - val_hb)
    ra_kic_h <- ktr_bcka * (kic - kic_h)
    ra_kiv_h <- ktr_bcka * (kiv - kiv_h)
    ra_kmv_h <- ktr_bcka * (kmv - kmv_h)
    ra_kic_hb <- ktr_bcka * (kic_b - kic_hb)
    ra_kiv_hb <- ktr_bcka * (kiv_b - kiv_hb)
    ra_kmv_hb <- ktr_bcka * (kmv_b - kmv_hb)

    # =========================================================================
    # Systemic BCAA-to-protein disposal (eq. 6); steady-state Leu/Ile/Val =
    # 129.6 / 86.9 / 215.8 uM. Cardiac disposal = k_prot_h * BCAA (eq. 9).
    # =========================================================================
    rd_leu <- ra_leu / 129.6 * leu * prot_fr
    rd_ile <- ra_ile / 86.9 * ile * prot_fr
    rd_val <- ra_val / 215.8 * val * prot_fr
    rd_leu_b <- ra_leu / 129.6 * leu_b * prot_fr
    rd_ile_b <- ra_ile / 86.9 * ile_b * prot_fr
    rd_val_b <- ra_val / 215.8 * val_b * prot_fr
    rd_leu_h <- leu_h * k_prot_h
    rd_ile_h <- ile_h * k_prot_h
    rd_val_h <- val_h * k_prot_h
    rd_leu_hb <- leu_hb * k_prot_h
    rd_ile_hb <- ile_hb * k_prot_h
    rd_val_hb <- val_hb * k_prot_h

    # =========================================================================
    # BCAT reversible transamination rates (ping-pong, eq. 10-11)
    # =========================================================================
    delta_bcat <- 1 + conc_ketoglutarate / kd_akg * (1 + leu / kd_leu + ile / kd_ile + val / kd_val) +
      g / kd_glutamate * (1 + kic / kd_kic_bcat + kmv / kd_kmv_bcat + kiv / kd_kiv_bcat)
    v_leu <- conc_bcat * kcat_leu * (leu * conc_ketoglutarate / kd_leu / kd_akg - 1 / keq_leu * kic * g / kd_kic_bcat / kd_glutamate) / delta_bcat
    v_ile <- conc_bcat * kcat_ile * (ile * conc_ketoglutarate / kd_ile / kd_akg - 1 / keq_ile * kmv * g / kd_kmv_bcat / kd_glutamate) / delta_bcat
    v_val <- conc_bcat * kcat_val * (val * conc_ketoglutarate / kd_val / kd_akg - 1 / keq_val * kiv * g / kd_kiv_bcat / kd_glutamate) / delta_bcat

    delta_bcat_b <- 1 + conc_ketoglutarate / kd_akg * (1 + leu_b / kd_leu + ile_b / kd_ile + val_b / kd_val) +
      g / kd_glutamate * (1 + kic_b / kd_kic_bcat + kmv_b / kd_kmv_bcat + kiv_b / kd_kiv_bcat)
    v_leu_b <- conc_bcat * kcat_leu *
      (leu_b * conc_ketoglutarate / kd_leu / kd_akg - 1 / keq_leu * kic_b * g / kd_kic_bcat / kd_glutamate) / delta_bcat_b
    v_ile_b <- conc_bcat * kcat_ile *
      (ile_b * conc_ketoglutarate / kd_ile / kd_akg - 1 / keq_ile * kmv_b * g / kd_kmv_bcat / kd_glutamate) / delta_bcat_b
    v_val_b <- conc_bcat * kcat_val *
      (val_b * conc_ketoglutarate / kd_val / kd_akg - 1 / keq_val * kiv_b * g / kd_kiv_bcat / kd_glutamate) / delta_bcat_b

    delta_bcat_h <- 1 + conc_ketoglutarate / kd_akg * (1 + leu_h / kd_leu + ile_h / kd_ile + val_h / kd_val) +
      g / kd_glutamate * (1 + kic_h / kd_kic_bcat + kmv_h / kd_kmv_bcat + kiv_h / kd_kiv_bcat)
    v_leu_h <- bcat_h * kcat_leu *
      (leu_h * conc_ketoglutarate / kd_leu / kd_akg - 1 / keq_leu * kic_h * g / kd_kic_bcat / kd_glutamate) / delta_bcat_h
    v_ile_h <- bcat_h * kcat_ile *
      (ile_h * conc_ketoglutarate / kd_ile / kd_akg - 1 / keq_ile * kmv_h * g / kd_kmv_bcat / kd_glutamate) / delta_bcat_h
    v_val_h <- bcat_h * kcat_val *
      (val_h * conc_ketoglutarate / kd_val / kd_akg - 1 / keq_val * kiv_h * g / kd_kiv_bcat / kd_glutamate) / delta_bcat_h

    delta_bcat_hb <- 1 + conc_ketoglutarate / kd_akg * (1 + leu_hb / kd_leu + ile_hb / kd_ile + val_hb / kd_val) +
      g / kd_glutamate * (1 + kic_hb / kd_kic_bcat + kmv_hb / kd_kmv_bcat + kiv_hb / kd_kiv_bcat)
    v_leu_hb <- bcat_h * kcat_leu *
      (leu_hb * conc_ketoglutarate / kd_leu / kd_akg - 1 / keq_leu * kic_hb * g / kd_kic_bcat / kd_glutamate) / delta_bcat_hb
    v_ile_hb <- bcat_h * kcat_ile *
      (ile_hb * conc_ketoglutarate / kd_ile / kd_akg - 1 / keq_ile * kmv_hb * g / kd_kmv_bcat / kd_glutamate) / delta_bcat_hb
    v_val_hb <- bcat_h * kcat_val *
      (val_hb * conc_ketoglutarate / kd_val / kd_akg - 1 / keq_val * kiv_hb * g / kd_kiv_bcat / kd_glutamate) / delta_bcat_hb

    # =========================================================================
    # Active BCKD via BCKDK/PP2Cm quasi-steady-state quadratic (eq. 17-22).
    # KIC and BT2 allosterically inhibit BCKDK; the reference (_b/_hb) system
    # has no BT2 term. comp_a/comp_s share across treated and reference.
    # =========================================================================
    comp_a <- conc_atp / kd_bckd / kd_atp
    comp_d <- comp_a * kin_phosp_rat
    comp_s <- kd_pp2cm + bckd_total
    bt2_inh <- cc_bt2^nh_bt2 / kd_bt2^nh_bt2

    comp_b <- 1 / kd_bckd * (conc_atp / kd_atp + (1 + kic / ki_kic + bt2_inh))
    comp_c <- conc_atp / kd_atp * (1 + kic / ki_kic + bt2_inh) + 1 + kic / ki_kic + bt2_inh
    comp_e <- -comp_d + comp_b
    comp_q <- comp_d * comp_s - bckd_total * comp_b + comp_c
    comp_p <- -bckd_total * comp_c
    bckd <- (-comp_q + sqrt(comp_q * comp_q - 4 * comp_e * comp_p)) / 2 / comp_e

    comp_b_b <- 1 / kd_bckd * (conc_atp / kd_atp + (1 + kic_b / ki_kic))
    comp_c_b <- conc_atp / kd_atp * (1 + kic_b / ki_kic) + 1 + kic_b / ki_kic
    comp_e_b <- -comp_d + comp_b_b
    comp_q_b <- comp_d * comp_s - bckd_total * comp_b_b + comp_c_b
    comp_p_b <- -bckd_total * comp_c_b
    bckd_b <- (-comp_q_b + sqrt(comp_q_b * comp_q_b - 4 * comp_e_b * comp_p_b)) / 2 / comp_e_b

    comp_d_h <- comp_a * kin_phosp_rat_h
    comp_s_h <- kd_pp2cm + bckd_h_total
    comp_b_h <- 1 / kd_bckd * (conc_atp / kd_atp + (1 + kic_h / ki_kic + bt2_inh))
    comp_c_h <- conc_atp / kd_atp * (1 + kic_h / ki_kic + bt2_inh) + 1 + kic_h / ki_kic + bt2_inh
    comp_e_h <- -comp_d_h + comp_b_h
    comp_q_h <- comp_d_h * comp_s_h - bckd_h_total * comp_b_h + comp_c_h
    comp_p_h <- -bckd_h_total * comp_c_h
    bckd_h <- (-comp_q_h + sqrt(comp_q_h * comp_q_h - 4 * comp_e_h * comp_p_h)) / 2 / comp_e_h

    comp_b_hb <- 1 / kd_bckd * (conc_atp / kd_atp + (1 + kic_hb / ki_kic))
    comp_c_hb <- conc_atp / kd_atp * (1 + kic_hb / ki_kic) + 1 + kic_hb / ki_kic
    comp_e_hb <- -comp_d_h + comp_b_hb
    comp_q_hb <- comp_d_h * comp_s_h - bckd_h_total * comp_b_hb + comp_c_hb
    comp_p_hb <- -bckd_h_total * comp_c_hb
    bckd_hb <- (-comp_q_hb + sqrt(comp_q_hb * comp_q_hb - 4 * comp_e_hb * comp_p_hb)) / 2 / comp_e_hb

    # =========================================================================
    # BCKA irreversible oxidation rates (eq. 14)
    # =========================================================================
    delta_bckd <- 1 + kic / kd_kic_bckd + kmv / kd_kmv_bckd + kiv / kd_kiv_bckd
    v_kic <- kcat_kic * bckd * kic / kd_kic_bckd / delta_bckd
    v_kiv <- kcat_kiv * bckd * kiv / kd_kiv_bckd / delta_bckd
    v_kmv <- kcat_kmv * bckd * kmv / kd_kmv_bckd / delta_bckd

    delta_bckd_b <- 1 + kic_b / kd_kic_bckd + kmv_b / kd_kmv_bckd + kiv_b / kd_kiv_bckd
    v_kic_b <- kcat_kic * bckd_b * kic_b / kd_kic_bckd / delta_bckd_b
    v_kiv_b <- kcat_kiv * bckd_b * kiv_b / kd_kiv_bckd / delta_bckd_b
    v_kmv_b <- kcat_kmv * bckd_b * kmv_b / kd_kmv_bckd / delta_bckd_b

    delta_bckd_h <- 1 + kic_h / kd_kic_bckd + kmv_h / kd_kmv_bckd + kiv_h / kd_kiv_bckd
    v_kic_h <- kcat_kic * bckd_h * kic_h / kd_kic_bckd / delta_bckd_h
    v_kiv_h <- kcat_kiv * bckd_h * kiv_h / kd_kiv_bckd / delta_bckd_h
    v_kmv_h <- kcat_kmv * bckd_h * kmv_h / kd_kmv_bckd / delta_bckd_h

    delta_bckd_hb <- 1 + kic_hb / kd_kic_bckd + kmv_hb / kd_kmv_bckd + kiv_hb / kd_kiv_bckd
    v_kic_hb <- kcat_kic * bckd_hb * kic_hb / kd_kic_bckd / delta_bckd_hb
    v_kiv_hb <- kcat_kiv * bckd_hb * kiv_hb / kd_kiv_bckd / delta_bckd_hb
    v_kmv_hb <- kcat_kmv * bckd_hb * kmv_hb / kd_kmv_bckd / delta_bckd_hb

    # =========================================================================
    # ODE system (eq. 1-4, 25-26); initial conditions = observed baselines.
    # Monolix runs from t0 = -200 h to settle; initialise at baseline and dose
    # BT2 at t = 0 for the same effect (see vignette). The _h cardiac initial
    # conditions keep the as-run Monolix swap of KIV/KMV between the treated
    # (kiv_h=0.52, kmv_h=2.72) and reference (kiv_hb=2.72, kmv_hb=0.52) systems.
    # =========================================================================
    d/dt(depot_bt2) <- -ka_bt2 * depot_bt2
    d/dt(central_bt2) <- ka_bt2 * depot_bt2 - kel_bt2 * central_bt2

    d/dt(leu) <- ra_leu - v_leu - rd_leu
    d/dt(ile) <- ra_ile - v_ile - rd_ile
    d/dt(val) <- ra_val - v_val - rd_val
    d/dt(kic) <- v_leu - v_kic
    d/dt(kiv) <- v_val - v_kiv
    d/dt(kmv) <- v_ile - v_kmv

    d/dt(leu_h) <- ra_leu_h - v_leu_h - rd_leu_h
    d/dt(ile_h) <- ra_ile_h - v_ile_h - rd_ile_h
    d/dt(val_h) <- ra_val_h - v_val_h - rd_val_h
    d/dt(kic_h) <- v_leu_h - v_kic_h + ra_kic_h
    d/dt(kiv_h) <- v_val_h - v_kiv_h + ra_kiv_h
    d/dt(kmv_h) <- v_ile_h - v_kmv_h + ra_kmv_h

    d/dt(leu_b) <- ra_leu - v_leu_b - rd_leu_b
    d/dt(ile_b) <- ra_ile - v_ile_b - rd_ile_b
    d/dt(val_b) <- ra_val - v_val_b - rd_val_b
    d/dt(kic_b) <- v_leu_b - v_kic_b
    d/dt(kiv_b) <- v_val_b - v_kiv_b
    d/dt(kmv_b) <- v_ile_b - v_kmv_b

    d/dt(leu_hb) <- ra_leu_hb - v_leu_hb - rd_leu_hb
    d/dt(ile_hb) <- ra_ile_hb - v_ile_hb - rd_ile_hb
    d/dt(val_hb) <- ra_val_hb - v_val_hb - rd_val_hb
    d/dt(kic_hb) <- v_leu_hb - v_kic_hb + ra_kic_hb
    d/dt(kiv_hb) <- v_val_hb - v_kiv_hb + ra_kiv_hb
    d/dt(kmv_hb) <- v_ile_hb - v_kmv_hb + ra_kmv_hb

    leu(0) <- 129.6
    ile(0) <- 86.9
    val(0) <- 215.8
    kic(0) <- 18.4
    kiv(0) <- 16.5
    kmv(0) <- 20.3
    leu_h(0) <- 756.51
    ile_h(0) <- 289.15
    val_h(0) <- 566.69
    kic_h(0) <- 0.88
    kiv_h(0) <- 0.52
    kmv_h(0) <- 2.72
    leu_b(0) <- 129.6
    ile_b(0) <- 86.9
    val_b(0) <- 215.8
    kic_b(0) <- 18.4
    kiv_b(0) <- 16.5
    kmv_b(0) <- 20.3
    leu_hb(0) <- 756.51
    ile_hb(0) <- 289.15
    val_hb(0) <- 566.69
    kic_hb(0) <- 0.88
    kiv_hb(0) <- 2.72
    kmv_hb(0) <- 0.52

    # =========================================================================
    # Dose-dependent BT2 bioavailability (Monolix iv(adm=1) macro):
    # f = ed50_bt2 / (ed50_bt2 + DOSE_BT2_MGKG)
    # =========================================================================
    f(depot_bt2) <- ed50_bt2 / (ed50_bt2 + DOSE_BT2_MGKG)

    # =========================================================================
    # LVEF disease-progression layer (eq. 23-24). tm clamps the linear decline
    # to post-dose time so the pre-dose settle period does not contribute.
    # =========================================================================
    bcaa_h <- leu_h + ile_h + val_h
    bcaa_hb <- leu_hb + ile_hb + val_hb
    tm <- t * (t > 0)
    d/dt(lvef_dec) <- lvef_to * ((bcaa_h - bcaa_hb) / bcaa_hb * lvef_gain - lvef_dec)
    lvef_cfb <- -slope_lvef_decline_tac * tm - lvef_dec

    # =========================================================================
    # Summary read-outs (Figures 2-4). Percent changes are placebo-adjusted
    # against the parallel no-drug reference system.
    # =========================================================================
    bcaa_pl <- leu + ile + val
    bcaa_plb <- leu_b + ile_b + val_b
    bcka_pl <- kic + kiv + kmv
    bcka_plb <- kic_b + kiv_b + kmv_b
    bcaa_pl_ch <- (bcaa_pl - bcaa_plb) / bcaa_plb * 100
    bcka_pl_ch <- (bcka_pl - bcka_plb) / bcka_plb * 100
    bcaa_h_ch <- (bcaa_h - bcaa_hb) / bcaa_hb * 100

    # Fraction of systemic BCAA oxidation occurring in the heart (%): cardiac
    # oxidative flux x cardiac volume over systemic intake flux x plasma volume
    # (Supplementary Material; Neinast 2019 reports ~4%).
    oxid <- v_kic + v_kiv + v_kmv
    oxid_h <- v_kic_h + v_kiv_h + v_kmv_h
    ra_sum <- ra_leu + ra_ile + ra_val
    bcaa_ox_heart <- (oxid_h * v_heart) / (ra_sum * v_plasma_bcaa) * 100
  })
}
