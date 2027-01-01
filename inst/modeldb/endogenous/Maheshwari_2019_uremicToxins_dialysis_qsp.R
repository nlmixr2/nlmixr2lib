Maheshwari_2019_uremicToxins_dialysis_qsp <- function() {
  description <- paste(
    "QSP. In silico comparison (generic ESRD hemodialysis patient; literature",
    "parameters, no fitted data). Three-compartment competitive protein-binding",
    "patient model (plasma, interstitial, intracellular) coupled to a",
    "method-of-lines-discretised arterial bloodline (plug flow, 4 nodes) and a",
    "counter-current hollow-fibre dialyzer (12 axial nodes, blood and dialysate",
    "sides), for removal of the protein-bound uremic toxins indoxyl sulfate (IS)",
    "and p-cresyl sulfate (pCS) during hemodialysis. The same model reproduces",
    "conventional HD, pre-dilution hemodiafiltration, ideal membrane adsorption,",
    "and binding-competition therapy with an infused displacer drug (tryptophan",
    "or ibuprofen) by changing the modality parameters qrep (replacement/infusion",
    "rate), cin_disp (free displacer concentration), ka_disp (displacer albumin",
    "affinity), lam (free displacer elimination) and mads (ideal membrane",
    "adsorption flag); the defaults reproduce conventional HD. Structure and",
    "patient parameters are from Maheshwari 2017 (the calibrated predecessor",
    "model); the 2019 paper adds the competitive-binding displacer and dilution",
    "terms. Typical values only; the model is fully deterministic (no IIV, no",
    "residual error, no dosing records - the circuit runs during a single 4 h",
    "session with endogenous toxin generation).",
    sep = " "
  )
  reference <- paste(
    "Maheshwari V, Thijssen S, Tao X, Fuertinger DH, Kappel F, Kotanko P.",
    "In silico comparison of protein-bound uremic toxin removal by hemodialysis,",
    "hemodiafiltration, membrane adsorption, and binding competition.",
    "Sci Rep. 2019;9:909. doi:10.1038/s41598-018-37195-1.",
    "Structure and patient parameters: Maheshwari V, Thijssen S, Tao X,",
    "Fuertinger DH, Kappel F, Kotanko P. A novel mathematical model of",
    "protein-bound uremic toxin kinetics during hemodialysis.",
    "Sci Rep. 2017;7:10371. doi:10.1038/s41598-017-10981-z.",
    sep = " "
  )
  vignette <- "Maheshwari_2019_uremicToxins_dialysis"
  units <- list(
    time = "min",
    dosing = "none (endogenous toxin generation; no dose records)",
    concentration = "M (mol/L) for all species; patient compartment states are amounts in mol, dialyzer/tube node states are concentrations in M"
  )
  population <- list(
    species = "human",
    n_subjects = 1L,
    n_studies = 0L,
    disease_state = "End-stage kidney disease on chronic high-flux hemodialysis (generic in silico patient)",
    dose_range = "No drug dosed. Endogenous IS and pCS generation. Displacer arms infuse tryptophan 2000 mg in 500 mL or ibuprofen 800 mg in 200 mL at constant rate during the 4 h session.",
    notes = paste(
      "Generic HD patient: plasma volume 3.5 L, interstitial 12 L, intracellular",
      "toxin distribution volume 28 L, 35% hematocrit, Optiflux F180NR high-flux",
      "dialyzer (1.8 m^2, 12300 fibres). Blood flow 300 mL/min, dialysate flow",
      "800 mL/min, ultrafiltration 2.4 L over 240 min. Pre-dialysis IS 100 uM",
      "(7% free), pCS 150 uM (5% free), total serum albumin 600 uM. Results",
      "section and Table 2."
    )
  )
  # Every state is a per-paper mechanistic species of the dialysis circuit; the
  # physical constants are device/geometry parameters, not canonical pmx terms.
  paper_specific_compartment_pattern <- c(
    "^(pl|is)_(t1|pt1|t2|pt2|d|pd|p)$",
    "^ic_(t1|t2|d)$",
    "^(tube|blood)[0-9]+_(t1|pt1|t2|pt2|d|pd|p)$",
    "^dial[0-9]+_(t1|t2|d)$",
    "^v(pl|is)$"
  )
  paper_specific_parameters <- c(
    "quf_net",
    "koa_dz",
    "n_fiber",
    "length_fiber",
    "radius_fiber",
    "thickness_fiber_wall",
    "diameter_dialyzer_housing",
    "kassoc",
    "keq_albumin_indoxylsulfate",
    "keq_albumin_pcresylsulfate",
    "is_tot0",
    "pcs_tot0",
    "alb_tot0",
    "radius_arterial_bloodline",
    "length_arterial_bloodline",
    "cin_disp",
    "keq_albumin_displacer",
    "elim_disp",
    "flag_membrane_adsorption"
  )

  # compartmentData, built programmatically because the circuit is discretised
  # into many per-node states (loop-built metadata is captured by rxUi).
  .an <- c(
    t1 = "indoxyl sulfate, free",
    pt1 = "indoxyl sulfate, albumin-bound",
    t2 = "p-cresyl sulfate, free",
    pt2 = "p-cresyl sulfate, albumin-bound",
    d = "displacer drug, free",
    pd = "displacer drug, albumin-bound",
    p = "albumin without bound solute"
  )
  compartmentData <- list()
  for (s in names(.an)) {
    compartmentData[[paste0("pl_", s)]] <- list(analyte = .an[[s]], units = "mol", specimen = "plasma", verified = TRUE)
    compartmentData[[paste0("is_", s)]] <- list(analyte = .an[[s]], units = "mol", specimen = "tissue", verified = TRUE)
  }
  for (s in c("t1", "t2", "d")) {
    compartmentData[[paste0("ic_", s)]] <- list(analyte = .an[[s]], units = "mol", specimen = "tissue", verified = TRUE)
  }
  for (i in 1:4) {
    for (s in names(.an)) {
      compartmentData[[sprintf("tube%d_%s", i, s)]] <- list(
        analyte = .an[[s]],
        units = "M",
        specimen = "plasma",
        verified = FALSE
      )
    }
  }
  for (i in 1:12) {
    for (s in names(.an)) {
      compartmentData[[sprintf("blood%d_%s", i, s)]] <- list(
        analyte = .an[[s]],
        units = "M",
        specimen = "plasma",
        verified = FALSE
      )
    }
  }
  for (i in 1:12) {
    for (s in c("t1", "t2", "d")) {
      compartmentData[[sprintf("dial%d_%s", i, s)]] <- list(
        analyte = .an[[s]],
        units = "M",
        specimen = "dialysate",
        verified = FALSE
      )
    }
  }
  compartmentData[["vpl"]] <- list(analyte = "plasma water", units = "L", specimen = "not applicable", verified = TRUE)
  compartmentData[["vis"]] <- list(
    analyte = "interstitial water",
    units = "L",
    specimen = "not applicable",
    verified = TRUE
  )

  ini({
    q_plasma_circuit <- fixed(0.195); label("Plasma flow from the patient into the circuit (L/min)") # Results: blood flow Qb 300 mL/min x (1 - hematocrit 0.35)
    quf_net <- fixed(0.010); label("Net ultrafiltration rate (L/min)") # Table 2 Quf = 10 mL/min (= 2.4 L over 240 min, Results)
    q_dialysate <- fixed(0.800); label("Dialysate inlet flow rate (L/min)") # Results: dialysate flow Qd 800 mL/min
    q_interstitial_plasma <- fixed(1.135); label("Free solute mass transfer, interstitial-plasma (L/min)") # Methods: Kip = 1135 mL/min (average of IS and pCS point estimates)
    q_intracellular_interstitial <- fixed(0.100); label("Free solute mass transfer, intracellular-interstitial (L/min)") # Methods: Kic = 100 mL/min
    koa_dz <- fixed(0.600); label("Dialyzer mass-transfer-area coefficient KoA (L/min)") # Table 2 / Methods: KoA = 600 mL/min
    v_plasma <- fixed(3.5); label("Initial plasma volume (L)") # Results: Vpl 3.5 L
    v_interstitial <- fixed(12); label("Initial interstitial fluid volume (L)") # Results: Vis 12 L
    v_intracellular <- fixed(28); label("Intracellular toxin distribution volume (L)") # Results: Vic 28 L
    n_fiber <- fixed(12300); label("Number of hollow fibres in the dialyzer (unitless)") # Table 2 / Results: N = 12300 (Optiflux F180NR)
    length_fiber <- fixed(0.23); label("Hollow fibre length (m)") # Table 2 L = 0.23 m (Results: 23 cm)
    radius_fiber <- fixed(1.05e-4); label("Hollow fibre inner radius (m)") # Table 2 rf = 105 um
    thickness_fiber_wall <- fixed(3.5e-5); label("Hollow fibre wall thickness (m)") # Table 2 tf = 35 um
    diameter_dialyzer_housing <- fixed(0.04); label("Dialyzer housing diameter (m)") # Table 2 Dh = 0.04 m (Results: 4 cm)
    kassoc <- fixed(1e8); label("Albumin-solute association rate constant a1 = b1 = d1 (1/(M*min))") # Table 2: association constant 1e8 1/(M min) for IS, pCS and displacer
    keq_albumin_indoxylsulfate <- fixed(3.64e4); label("IS-albumin equilibrium association constant KA (1/M)") # Results: KA IS = 3.64e4 1/M
    keq_albumin_pcresylsulfate <- fixed(5.21e4); label("pCS-albumin equilibrium association constant KA (1/M)") # Results: KA pCS = 5.21e4 1/M
    ksyn_indoxylsulfate <- fixed(0.0248); label("IS generation rate (mg/min)") # Methods: IS generation 0.0248 mg/min
    ksyn_pcresylsulfate <- fixed(0.0256); label("pCS generation rate (mg/min)") # Methods: pCS generation 0.0256 mg/min
    mw_is <- fixed(213.21); label("IS molar mass (g/mol)") # Methods: 100 uM = 21.3 mg/L
    mw_pcs <- fixed(188.2); label("pCS molar mass (g/mol)") # Methods: 150 uM = 28.2 mg/L
    is_tot0 <- fixed(1e-4); label("Pre-dialysis total IS concentration (M)") # Methods: initial IS 100 uM
    pcs_tot0 <- fixed(1.5e-4); label("Pre-dialysis total pCS concentration (M)") # Methods: initial pCS 150 uM
    alb_tot0 <- fixed(6e-4); label("Pre-dialysis total serum albumin concentration (M)") # Methods: total serum albumin 600 uM
    fu_is <- fixed(0.07); label("IS free fraction at baseline (fraction)") # Methods: IS 7% free (93% bound)
    fu_pcs <- fixed(0.05); label("pCS free fraction at baseline (fraction)") # Methods: pCS 5% free (95% bound)
    radius_arterial_bloodline <- fixed(0.0015); label("Arterial bloodline inner radius (m)") # Not reported; standard arterial bloodline (r = 1.5 mm). Fast binding makes the tube an equilibrator, so its exact area is non-load-bearing (see vignette Errata)
    length_arterial_bloodline <- fixed(0.5); label("Infusion-site-to-dialyzer tube length (m)") # Methods: infusion site 0.5 m upstream of the dialyzer inlet
    q_replacement_fluid <- fixed(0); label("Replacement-fluid or displacer infusion rate (L/min)") # Modality selector; 0 for conventional HD and membrane adsorption, >0 for HDF / displacer arms
    cin_disp <- fixed(0); label("Free displacer concentration in the infusion stream (M)") # Modality selector; 0 = no displacer
    keq_albumin_displacer <- fixed(1.73e4); label("Displacer-albumin equilibrium association constant (1/M)") # Methods: tryptophan 1.73e4, ibuprofen 1.76e5 1/M (irrelevant when cin_disp = 0)
    elim_disp <- fixed(0); label("Free displacer first-order elimination rate (1/min)") # Methods: free tryptophan t1/2 6.24 min, free ibuprofen 1 min; 0 = no displacer
    flag_membrane_adsorption <- fixed(0); label("Ideal membrane-adsorption flag (unitless)") # Methods: membrane adsorption = infinite dialysate flow (1 = dialysate free solute held at 0)
  })

  model({
    # ---- unit conversions & derived rate constants ----
    # Dialyzer/tube transport is written in SI (flows m^3/min, areas m^2,
    # lengths m, concentrations M); the three-compartment patient balances
    # use flows in L/min and amounts in mol (d(V*C)/dt).
    a_m2 <- 3.141592653589793 * radius_fiber * radius_fiber
    ad_m2 <- 3.141592653589793 * diameter_dialyzer_housing * diameter_dialyzer_housing / (4 * n_fiber) - 3.141592653589793 * (radius_fiber + thickness_fiber_wall) * (radius_fiber + thickness_fiber_wall)
    atube_m2 <- 3.141592653589793 * radius_arterial_bloodline * radius_arterial_bloodline
    koa_m3 <- koa_dz * 0.001
    qpi_m3 <- q_plasma_circuit * 0.001
    qdi_m3 <- q_dialysate * 0.001
    quf_m3 <- quf_net * 0.001
    qrep_m3 <- q_replacement_fluid * 0.001
    qtube_m3 <- qpi_m3 + qrep_m3
    qufd_m3 <- quf_m3 + qrep_m3
    dxb <- length_fiber / 12
    dxt <- length_arterial_bloodline / 4
    pe <- quf_net / koa_dz
    convf <- pe / (exp(pe) - 1)
    a1 <- kassoc
    b1 <- a1
    d1 <- a1
    a2 <- a1 / keq_albumin_indoxylsulfate
    b2 <- a1 / keq_albumin_pcresylsulfate
    d2 <- a1 / keq_albumin_displacer
    gis_mol <- ksyn_indoxylsulfate / mw_is / 1000
    gpcs_mol <- ksyn_pcresylsulfate / mw_pcs / 1000

    # ---- initial-condition quantities (pre-dialysis equilibrium) ----
    t1p0 <- fu_is * is_tot0
    pt1p0 <- (1 - fu_is) * is_tot0
    t2p0 <- fu_pcs * pcs_tot0
    pt2p0 <- (1 - fu_pcs) * pcs_tot0
    pp0 <- alb_tot0 - pt1p0 - pt2p0
    # Interstitial albumin from the stated 40%/60% plasma/interstitial mass
    # split (2017 Methods); free toxin is equilibrated across compartments so
    # the interstitial free concentrations equal the plasma free concentrations
    # and the interstitial bound pool follows local binding equilibrium.
    ptot_is <- alb_tot0 * v_plasma / 0.40 * 0.60 / v_interstitial
    pis0 <- ptot_is / (1 + keq_albumin_indoxylsulfate * t1p0 + keq_albumin_pcresylsulfate * t2p0)
    pt1is0 <- keq_albumin_indoxylsulfate * t1p0 * pis0
    pt2is0 <- keq_albumin_pcresylsulfate * t2p0 * pis0
    t1ic0 <- t1p0 + gis_mol / q_intracellular_interstitial
    t2ic0 <- t2p0 + gpcs_mol / q_intracellular_interstitial

    # ---- patient-compartment concentrations (M) ----
    cpl_t1 <- pl_t1 / vpl
    cpl_pt1 <- pl_pt1 / vpl
    cpl_t2 <- pl_t2 / vpl
    cpl_pt2 <- pl_pt2 / vpl
    cpl_d <- pl_d / vpl
    cpl_pd <- pl_pd / vpl
    cpl_p <- pl_p / vpl
    cis_t1 <- is_t1 / vis
    cis_pt1 <- is_pt1 / vis
    cis_t2 <- is_t2 / vis
    cis_pt2 <- is_pt2 / vis
    cis_d <- is_d / vis
    cis_pd <- is_pd / vis
    cis_p <- is_p / vis
    cic_t1 <- ic_t1 / v_intracellular
    cic_t2 <- ic_t2 / v_intracellular
    cic_d <- ic_d / v_intracellular
    alpha <- vis / (vpl + vis)

    # ---- arterial tube segment (plug flow, Eq. 6): infusion of displacer /
    # pre-dilution replacement fluid at rate qrep; constant area and flow ----
    d/dt(tube1_t1) <- (qtube_m3 / (atube_m2 * dxt)) * (((qpi_m3 * cpl_t1) / qtube_m3) - tube1_t1) + (-a1 * tube1_t1 * tube1_p + a2 * tube1_pt1)
    d/dt(tube1_pt1) <- (qtube_m3 / (atube_m2 * dxt)) * (((qpi_m3 * cpl_pt1) / qtube_m3) - tube1_pt1) + (a1 * tube1_t1 * tube1_p - a2 * tube1_pt1)
    d/dt(tube1_t2) <- (qtube_m3 / (atube_m2 * dxt)) * (((qpi_m3 * cpl_t2) / qtube_m3) - tube1_t2) + (-b1 * tube1_t2 * tube1_p + b2 * tube1_pt2)
    d/dt(tube1_pt2) <- (qtube_m3 / (atube_m2 * dxt)) * (((qpi_m3 * cpl_pt2) / qtube_m3) - tube1_pt2) + (b1 * tube1_t2 * tube1_p - b2 * tube1_pt2)
    d/dt(tube1_d) <- (qtube_m3 / (atube_m2 * dxt)) * (((qpi_m3 * cpl_d + qrep_m3 * cin_disp) / qtube_m3) - tube1_d) + (-d1 * tube1_d * tube1_p + d2 * tube1_pd)
    d/dt(tube1_pd) <- (qtube_m3 / (atube_m2 * dxt)) * (((qpi_m3 * cpl_pd) / qtube_m3) - tube1_pd) + (d1 * tube1_d * tube1_p - d2 * tube1_pd)
    d/dt(tube1_p) <- (qtube_m3 / (atube_m2 * dxt)) * (((qpi_m3 * cpl_p) / qtube_m3) - tube1_p) + ((-a1 * tube1_t1 * tube1_p + a2 * tube1_pt1) + (-b1 * tube1_t2 * tube1_p + b2 * tube1_pt2) + (-d1 * tube1_d * tube1_p + d2 * tube1_pd))
    d/dt(tube2_t1) <- (qtube_m3 / (atube_m2 * dxt)) * (tube1_t1 - tube2_t1) + (-a1 * tube2_t1 * tube2_p + a2 * tube2_pt1)
    d/dt(tube2_pt1) <- (qtube_m3 / (atube_m2 * dxt)) * (tube1_pt1 - tube2_pt1) + (a1 * tube2_t1 * tube2_p - a2 * tube2_pt1)
    d/dt(tube2_t2) <- (qtube_m3 / (atube_m2 * dxt)) * (tube1_t2 - tube2_t2) + (-b1 * tube2_t2 * tube2_p + b2 * tube2_pt2)
    d/dt(tube2_pt2) <- (qtube_m3 / (atube_m2 * dxt)) * (tube1_pt2 - tube2_pt2) + (b1 * tube2_t2 * tube2_p - b2 * tube2_pt2)
    d/dt(tube2_d) <- (qtube_m3 / (atube_m2 * dxt)) * (tube1_d - tube2_d) + (-d1 * tube2_d * tube2_p + d2 * tube2_pd)
    d/dt(tube2_pd) <- (qtube_m3 / (atube_m2 * dxt)) * (tube1_pd - tube2_pd) + (d1 * tube2_d * tube2_p - d2 * tube2_pd)
    d/dt(tube2_p) <- (qtube_m3 / (atube_m2 * dxt)) * (tube1_p - tube2_p) + ((-a1 * tube2_t1 * tube2_p + a2 * tube2_pt1) + (-b1 * tube2_t2 * tube2_p + b2 * tube2_pt2) + (-d1 * tube2_d * tube2_p + d2 * tube2_pd))
    d/dt(tube3_t1) <- (qtube_m3 / (atube_m2 * dxt)) * (tube2_t1 - tube3_t1) + (-a1 * tube3_t1 * tube3_p + a2 * tube3_pt1)
    d/dt(tube3_pt1) <- (qtube_m3 / (atube_m2 * dxt)) * (tube2_pt1 - tube3_pt1) + (a1 * tube3_t1 * tube3_p - a2 * tube3_pt1)
    d/dt(tube3_t2) <- (qtube_m3 / (atube_m2 * dxt)) * (tube2_t2 - tube3_t2) + (-b1 * tube3_t2 * tube3_p + b2 * tube3_pt2)
    d/dt(tube3_pt2) <- (qtube_m3 / (atube_m2 * dxt)) * (tube2_pt2 - tube3_pt2) + (b1 * tube3_t2 * tube3_p - b2 * tube3_pt2)
    d/dt(tube3_d) <- (qtube_m3 / (atube_m2 * dxt)) * (tube2_d - tube3_d) + (-d1 * tube3_d * tube3_p + d2 * tube3_pd)
    d/dt(tube3_pd) <- (qtube_m3 / (atube_m2 * dxt)) * (tube2_pd - tube3_pd) + (d1 * tube3_d * tube3_p - d2 * tube3_pd)
    d/dt(tube3_p) <- (qtube_m3 / (atube_m2 * dxt)) * (tube2_p - tube3_p) + ((-a1 * tube3_t1 * tube3_p + a2 * tube3_pt1) + (-b1 * tube3_t2 * tube3_p + b2 * tube3_pt2) + (-d1 * tube3_d * tube3_p + d2 * tube3_pd))
    d/dt(tube4_t1) <- (qtube_m3 / (atube_m2 * dxt)) * (tube3_t1 - tube4_t1) + (-a1 * tube4_t1 * tube4_p + a2 * tube4_pt1)
    d/dt(tube4_pt1) <- (qtube_m3 / (atube_m2 * dxt)) * (tube3_pt1 - tube4_pt1) + (a1 * tube4_t1 * tube4_p - a2 * tube4_pt1)
    d/dt(tube4_t2) <- (qtube_m3 / (atube_m2 * dxt)) * (tube3_t2 - tube4_t2) + (-b1 * tube4_t2 * tube4_p + b2 * tube4_pt2)
    d/dt(tube4_pt2) <- (qtube_m3 / (atube_m2 * dxt)) * (tube3_pt2 - tube4_pt2) + (b1 * tube4_t2 * tube4_p - b2 * tube4_pt2)
    d/dt(tube4_d) <- (qtube_m3 / (atube_m2 * dxt)) * (tube3_d - tube4_d) + (-d1 * tube4_d * tube4_p + d2 * tube4_pd)
    d/dt(tube4_pd) <- (qtube_m3 / (atube_m2 * dxt)) * (tube3_pd - tube4_pd) + (d1 * tube4_d * tube4_p - d2 * tube4_pd)
    d/dt(tube4_p) <- (qtube_m3 / (atube_m2 * dxt)) * (tube3_p - tube4_p) + ((-a1 * tube4_t1 * tube4_p + a2 * tube4_pt1) + (-b1 * tube4_t2 * tube4_p + b2 * tube4_pt2) + (-d1 * tube4_d * tube4_p + d2 * tube4_pd))
    tout_t1 <- tube4_t1
    tout_pt1 <- tube4_pt1
    tout_t2 <- tube4_t2
    tout_pt2 <- tube4_pt2
    tout_d <- tube4_d
    tout_pd <- tube4_pd
    tout_p <- tube4_p

    # ---- dialyzer hollow-fibre model (Eq. 8-9): blood side (7 species) and
    # counter-current dialysate side (free solutes); membrane adsorption sets
    # the dialysate-side free concentration seen by the blood to zero (mads=1) ----
    qpface0 <- qtube_m3
    qpface1 <- qtube_m3 - 0.0833333333333 * qufd_m3
    qdface1 <- qdi_m3 + 0.916666666667 * qufd_m3
    qpface2 <- qtube_m3 - 0.166666666667 * qufd_m3
    qdface2 <- qdi_m3 + 0.833333333333 * qufd_m3
    qpface3 <- qtube_m3 - 0.25 * qufd_m3
    qdface3 <- qdi_m3 + 0.75 * qufd_m3
    qpface4 <- qtube_m3 - 0.333333333333 * qufd_m3
    qdface4 <- qdi_m3 + 0.666666666667 * qufd_m3
    qpface5 <- qtube_m3 - 0.416666666667 * qufd_m3
    qdface5 <- qdi_m3 + 0.583333333333 * qufd_m3
    qpface6 <- qtube_m3 - 0.5 * qufd_m3
    qdface6 <- qdi_m3 + 0.5 * qufd_m3
    qpface7 <- qtube_m3 - 0.583333333333 * qufd_m3
    qdface7 <- qdi_m3 + 0.416666666667 * qufd_m3
    qpface8 <- qtube_m3 - 0.666666666667 * qufd_m3
    qdface8 <- qdi_m3 + 0.333333333333 * qufd_m3
    qpface9 <- qtube_m3 - 0.75 * qufd_m3
    qdface9 <- qdi_m3 + 0.25 * qufd_m3
    qpface10 <- qtube_m3 - 0.833333333333 * qufd_m3
    qdface10 <- qdi_m3 + 0.166666666667 * qufd_m3
    qpface11 <- qtube_m3 - 0.916666666667 * qufd_m3
    qdface11 <- qdi_m3 + 0.0833333333333 * qufd_m3
    qpface12 <- qtube_m3 - 1 * qufd_m3
    qdface12 <- qdi_m3 + 0 * qufd_m3
    qdface0 <- qdi_m3
    d/dt(blood1_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface0 * tout_t1 - qpface1 * blood1_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood1_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood1_t1 - (1 - flag_membrane_adsorption) * dial1_t1) + (-a1 * blood1_t1 * blood1_p + a2 * blood1_pt1)
    d/dt(blood1_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface0 * tout_pt1 - qpface1 * blood1_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood1_pt1 * (1 - 0.999) + (a1 * blood1_t1 * blood1_p - a2 * blood1_pt1)
    d/dt(blood1_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface0 * tout_t2 - qpface1 * blood1_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood1_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood1_t2 - (1 - flag_membrane_adsorption) * dial1_t2) + (-b1 * blood1_t2 * blood1_p + b2 * blood1_pt2)
    d/dt(blood1_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface0 * tout_pt2 - qpface1 * blood1_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood1_pt2 * (1 - 0.999) + (b1 * blood1_t2 * blood1_p - b2 * blood1_pt2)
    d/dt(blood1_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface0 * tout_d - qpface1 * blood1_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood1_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood1_d - (1 - flag_membrane_adsorption) * dial1_d) + (-d1 * blood1_d * blood1_p + d2 * blood1_pd)
    d/dt(blood1_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface0 * tout_pd - qpface1 * blood1_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood1_pd * (1 - 0.999) + (d1 * blood1_d * blood1_p - d2 * blood1_pd)
    d/dt(blood1_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface0 * tout_p - qpface1 * blood1_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood1_p * (1 - 0.999) + ((-a1 * blood1_t1 * blood1_p + a2 * blood1_pt1) + (-b1 * blood1_t2 * blood1_p + b2 * blood1_pt2) + (-d1 * blood1_d * blood1_p + d2 * blood1_pd))
    d/dt(blood2_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface1 * blood1_t1 - qpface2 * blood2_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood2_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood2_t1 - (1 - flag_membrane_adsorption) * dial2_t1) + (-a1 * blood2_t1 * blood2_p + a2 * blood2_pt1)
    d/dt(blood2_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface1 * blood1_pt1 - qpface2 * blood2_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood2_pt1 * (1 - 0.999) + (a1 * blood2_t1 * blood2_p - a2 * blood2_pt1)
    d/dt(blood2_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface1 * blood1_t2 - qpface2 * blood2_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood2_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood2_t2 - (1 - flag_membrane_adsorption) * dial2_t2) + (-b1 * blood2_t2 * blood2_p + b2 * blood2_pt2)
    d/dt(blood2_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface1 * blood1_pt2 - qpface2 * blood2_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood2_pt2 * (1 - 0.999) + (b1 * blood2_t2 * blood2_p - b2 * blood2_pt2)
    d/dt(blood2_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface1 * blood1_d - qpface2 * blood2_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood2_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood2_d - (1 - flag_membrane_adsorption) * dial2_d) + (-d1 * blood2_d * blood2_p + d2 * blood2_pd)
    d/dt(blood2_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface1 * blood1_pd - qpface2 * blood2_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood2_pd * (1 - 0.999) + (d1 * blood2_d * blood2_p - d2 * blood2_pd)
    d/dt(blood2_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface1 * blood1_p - qpface2 * blood2_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood2_p * (1 - 0.999) + ((-a1 * blood2_t1 * blood2_p + a2 * blood2_pt1) + (-b1 * blood2_t2 * blood2_p + b2 * blood2_pt2) + (-d1 * blood2_d * blood2_p + d2 * blood2_pd))
    d/dt(blood3_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface2 * blood2_t1 - qpface3 * blood3_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood3_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood3_t1 - (1 - flag_membrane_adsorption) * dial3_t1) + (-a1 * blood3_t1 * blood3_p + a2 * blood3_pt1)
    d/dt(blood3_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface2 * blood2_pt1 - qpface3 * blood3_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood3_pt1 * (1 - 0.999) + (a1 * blood3_t1 * blood3_p - a2 * blood3_pt1)
    d/dt(blood3_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface2 * blood2_t2 - qpface3 * blood3_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood3_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood3_t2 - (1 - flag_membrane_adsorption) * dial3_t2) + (-b1 * blood3_t2 * blood3_p + b2 * blood3_pt2)
    d/dt(blood3_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface2 * blood2_pt2 - qpface3 * blood3_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood3_pt2 * (1 - 0.999) + (b1 * blood3_t2 * blood3_p - b2 * blood3_pt2)
    d/dt(blood3_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface2 * blood2_d - qpface3 * blood3_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood3_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood3_d - (1 - flag_membrane_adsorption) * dial3_d) + (-d1 * blood3_d * blood3_p + d2 * blood3_pd)
    d/dt(blood3_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface2 * blood2_pd - qpface3 * blood3_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood3_pd * (1 - 0.999) + (d1 * blood3_d * blood3_p - d2 * blood3_pd)
    d/dt(blood3_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface2 * blood2_p - qpface3 * blood3_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood3_p * (1 - 0.999) + ((-a1 * blood3_t1 * blood3_p + a2 * blood3_pt1) + (-b1 * blood3_t2 * blood3_p + b2 * blood3_pt2) + (-d1 * blood3_d * blood3_p + d2 * blood3_pd))
    d/dt(blood4_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface3 * blood3_t1 - qpface4 * blood4_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood4_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood4_t1 - (1 - flag_membrane_adsorption) * dial4_t1) + (-a1 * blood4_t1 * blood4_p + a2 * blood4_pt1)
    d/dt(blood4_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface3 * blood3_pt1 - qpface4 * blood4_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood4_pt1 * (1 - 0.999) + (a1 * blood4_t1 * blood4_p - a2 * blood4_pt1)
    d/dt(blood4_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface3 * blood3_t2 - qpface4 * blood4_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood4_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood4_t2 - (1 - flag_membrane_adsorption) * dial4_t2) + (-b1 * blood4_t2 * blood4_p + b2 * blood4_pt2)
    d/dt(blood4_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface3 * blood3_pt2 - qpface4 * blood4_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood4_pt2 * (1 - 0.999) + (b1 * blood4_t2 * blood4_p - b2 * blood4_pt2)
    d/dt(blood4_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface3 * blood3_d - qpface4 * blood4_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood4_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood4_d - (1 - flag_membrane_adsorption) * dial4_d) + (-d1 * blood4_d * blood4_p + d2 * blood4_pd)
    d/dt(blood4_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface3 * blood3_pd - qpface4 * blood4_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood4_pd * (1 - 0.999) + (d1 * blood4_d * blood4_p - d2 * blood4_pd)
    d/dt(blood4_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface3 * blood3_p - qpface4 * blood4_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood4_p * (1 - 0.999) + ((-a1 * blood4_t1 * blood4_p + a2 * blood4_pt1) + (-b1 * blood4_t2 * blood4_p + b2 * blood4_pt2) + (-d1 * blood4_d * blood4_p + d2 * blood4_pd))
    d/dt(blood5_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface4 * blood4_t1 - qpface5 * blood5_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood5_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood5_t1 - (1 - flag_membrane_adsorption) * dial5_t1) + (-a1 * blood5_t1 * blood5_p + a2 * blood5_pt1)
    d/dt(blood5_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface4 * blood4_pt1 - qpface5 * blood5_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood5_pt1 * (1 - 0.999) + (a1 * blood5_t1 * blood5_p - a2 * blood5_pt1)
    d/dt(blood5_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface4 * blood4_t2 - qpface5 * blood5_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood5_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood5_t2 - (1 - flag_membrane_adsorption) * dial5_t2) + (-b1 * blood5_t2 * blood5_p + b2 * blood5_pt2)
    d/dt(blood5_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface4 * blood4_pt2 - qpface5 * blood5_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood5_pt2 * (1 - 0.999) + (b1 * blood5_t2 * blood5_p - b2 * blood5_pt2)
    d/dt(blood5_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface4 * blood4_d - qpface5 * blood5_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood5_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood5_d - (1 - flag_membrane_adsorption) * dial5_d) + (-d1 * blood5_d * blood5_p + d2 * blood5_pd)
    d/dt(blood5_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface4 * blood4_pd - qpface5 * blood5_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood5_pd * (1 - 0.999) + (d1 * blood5_d * blood5_p - d2 * blood5_pd)
    d/dt(blood5_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface4 * blood4_p - qpface5 * blood5_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood5_p * (1 - 0.999) + ((-a1 * blood5_t1 * blood5_p + a2 * blood5_pt1) + (-b1 * blood5_t2 * blood5_p + b2 * blood5_pt2) + (-d1 * blood5_d * blood5_p + d2 * blood5_pd))
    d/dt(blood6_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface5 * blood5_t1 - qpface6 * blood6_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood6_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood6_t1 - (1 - flag_membrane_adsorption) * dial6_t1) + (-a1 * blood6_t1 * blood6_p + a2 * blood6_pt1)
    d/dt(blood6_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface5 * blood5_pt1 - qpface6 * blood6_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood6_pt1 * (1 - 0.999) + (a1 * blood6_t1 * blood6_p - a2 * blood6_pt1)
    d/dt(blood6_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface5 * blood5_t2 - qpface6 * blood6_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood6_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood6_t2 - (1 - flag_membrane_adsorption) * dial6_t2) + (-b1 * blood6_t2 * blood6_p + b2 * blood6_pt2)
    d/dt(blood6_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface5 * blood5_pt2 - qpface6 * blood6_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood6_pt2 * (1 - 0.999) + (b1 * blood6_t2 * blood6_p - b2 * blood6_pt2)
    d/dt(blood6_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface5 * blood5_d - qpface6 * blood6_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood6_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood6_d - (1 - flag_membrane_adsorption) * dial6_d) + (-d1 * blood6_d * blood6_p + d2 * blood6_pd)
    d/dt(blood6_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface5 * blood5_pd - qpface6 * blood6_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood6_pd * (1 - 0.999) + (d1 * blood6_d * blood6_p - d2 * blood6_pd)
    d/dt(blood6_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface5 * blood5_p - qpface6 * blood6_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood6_p * (1 - 0.999) + ((-a1 * blood6_t1 * blood6_p + a2 * blood6_pt1) + (-b1 * blood6_t2 * blood6_p + b2 * blood6_pt2) + (-d1 * blood6_d * blood6_p + d2 * blood6_pd))
    d/dt(blood7_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface6 * blood6_t1 - qpface7 * blood7_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood7_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood7_t1 - (1 - flag_membrane_adsorption) * dial7_t1) + (-a1 * blood7_t1 * blood7_p + a2 * blood7_pt1)
    d/dt(blood7_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface6 * blood6_pt1 - qpface7 * blood7_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood7_pt1 * (1 - 0.999) + (a1 * blood7_t1 * blood7_p - a2 * blood7_pt1)
    d/dt(blood7_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface6 * blood6_t2 - qpface7 * blood7_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood7_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood7_t2 - (1 - flag_membrane_adsorption) * dial7_t2) + (-b1 * blood7_t2 * blood7_p + b2 * blood7_pt2)
    d/dt(blood7_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface6 * blood6_pt2 - qpface7 * blood7_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood7_pt2 * (1 - 0.999) + (b1 * blood7_t2 * blood7_p - b2 * blood7_pt2)
    d/dt(blood7_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface6 * blood6_d - qpface7 * blood7_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood7_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood7_d - (1 - flag_membrane_adsorption) * dial7_d) + (-d1 * blood7_d * blood7_p + d2 * blood7_pd)
    d/dt(blood7_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface6 * blood6_pd - qpface7 * blood7_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood7_pd * (1 - 0.999) + (d1 * blood7_d * blood7_p - d2 * blood7_pd)
    d/dt(blood7_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface6 * blood6_p - qpface7 * blood7_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood7_p * (1 - 0.999) + ((-a1 * blood7_t1 * blood7_p + a2 * blood7_pt1) + (-b1 * blood7_t2 * blood7_p + b2 * blood7_pt2) + (-d1 * blood7_d * blood7_p + d2 * blood7_pd))
    d/dt(blood8_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface7 * blood7_t1 - qpface8 * blood8_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood8_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood8_t1 - (1 - flag_membrane_adsorption) * dial8_t1) + (-a1 * blood8_t1 * blood8_p + a2 * blood8_pt1)
    d/dt(blood8_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface7 * blood7_pt1 - qpface8 * blood8_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood8_pt1 * (1 - 0.999) + (a1 * blood8_t1 * blood8_p - a2 * blood8_pt1)
    d/dt(blood8_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface7 * blood7_t2 - qpface8 * blood8_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood8_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood8_t2 - (1 - flag_membrane_adsorption) * dial8_t2) + (-b1 * blood8_t2 * blood8_p + b2 * blood8_pt2)
    d/dt(blood8_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface7 * blood7_pt2 - qpface8 * blood8_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood8_pt2 * (1 - 0.999) + (b1 * blood8_t2 * blood8_p - b2 * blood8_pt2)
    d/dt(blood8_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface7 * blood7_d - qpface8 * blood8_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood8_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood8_d - (1 - flag_membrane_adsorption) * dial8_d) + (-d1 * blood8_d * blood8_p + d2 * blood8_pd)
    d/dt(blood8_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface7 * blood7_pd - qpface8 * blood8_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood8_pd * (1 - 0.999) + (d1 * blood8_d * blood8_p - d2 * blood8_pd)
    d/dt(blood8_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface7 * blood7_p - qpface8 * blood8_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood8_p * (1 - 0.999) + ((-a1 * blood8_t1 * blood8_p + a2 * blood8_pt1) + (-b1 * blood8_t2 * blood8_p + b2 * blood8_pt2) + (-d1 * blood8_d * blood8_p + d2 * blood8_pd))
    d/dt(blood9_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface8 * blood8_t1 - qpface9 * blood9_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood9_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood9_t1 - (1 - flag_membrane_adsorption) * dial9_t1) + (-a1 * blood9_t1 * blood9_p + a2 * blood9_pt1)
    d/dt(blood9_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface8 * blood8_pt1 - qpface9 * blood9_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood9_pt1 * (1 - 0.999) + (a1 * blood9_t1 * blood9_p - a2 * blood9_pt1)
    d/dt(blood9_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface8 * blood8_t2 - qpface9 * blood9_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood9_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood9_t2 - (1 - flag_membrane_adsorption) * dial9_t2) + (-b1 * blood9_t2 * blood9_p + b2 * blood9_pt2)
    d/dt(blood9_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface8 * blood8_pt2 - qpface9 * blood9_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood9_pt2 * (1 - 0.999) + (b1 * blood9_t2 * blood9_p - b2 * blood9_pt2)
    d/dt(blood9_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface8 * blood8_d - qpface9 * blood9_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood9_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood9_d - (1 - flag_membrane_adsorption) * dial9_d) + (-d1 * blood9_d * blood9_p + d2 * blood9_pd)
    d/dt(blood9_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface8 * blood8_pd - qpface9 * blood9_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood9_pd * (1 - 0.999) + (d1 * blood9_d * blood9_p - d2 * blood9_pd)
    d/dt(blood9_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface8 * blood8_p - qpface9 * blood9_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood9_p * (1 - 0.999) + ((-a1 * blood9_t1 * blood9_p + a2 * blood9_pt1) + (-b1 * blood9_t2 * blood9_p + b2 * blood9_pt2) + (-d1 * blood9_d * blood9_p + d2 * blood9_pd))
    d/dt(blood10_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface9 * blood9_t1 - qpface10 * blood10_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood10_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood10_t1 - (1 - flag_membrane_adsorption) * dial10_t1) + (-a1 * blood10_t1 * blood10_p + a2 * blood10_pt1)
    d/dt(blood10_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface9 * blood9_pt1 - qpface10 * blood10_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood10_pt1 * (1 - 0.999) + (a1 * blood10_t1 * blood10_p - a2 * blood10_pt1)
    d/dt(blood10_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface9 * blood9_t2 - qpface10 * blood10_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood10_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood10_t2 - (1 - flag_membrane_adsorption) * dial10_t2) + (-b1 * blood10_t2 * blood10_p + b2 * blood10_pt2)
    d/dt(blood10_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface9 * blood9_pt2 - qpface10 * blood10_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood10_pt2 * (1 - 0.999) + (b1 * blood10_t2 * blood10_p - b2 * blood10_pt2)
    d/dt(blood10_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface9 * blood9_d - qpface10 * blood10_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood10_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood10_d - (1 - flag_membrane_adsorption) * dial10_d) + (-d1 * blood10_d * blood10_p + d2 * blood10_pd)
    d/dt(blood10_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface9 * blood9_pd - qpface10 * blood10_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood10_pd * (1 - 0.999) + (d1 * blood10_d * blood10_p - d2 * blood10_pd)
    d/dt(blood10_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface9 * blood9_p - qpface10 * blood10_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood10_p * (1 - 0.999) + ((-a1 * blood10_t1 * blood10_p + a2 * blood10_pt1) + (-b1 * blood10_t2 * blood10_p + b2 * blood10_pt2) + (-d1 * blood10_d * blood10_p + d2 * blood10_pd))
    d/dt(blood11_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface10 * blood10_t1 - qpface11 * blood11_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood11_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood11_t1 - (1 - flag_membrane_adsorption) * dial11_t1) + (-a1 * blood11_t1 * blood11_p + a2 * blood11_pt1)
    d/dt(blood11_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface10 * blood10_pt1 - qpface11 * blood11_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood11_pt1 * (1 - 0.999) + (a1 * blood11_t1 * blood11_p - a2 * blood11_pt1)
    d/dt(blood11_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface10 * blood10_t2 - qpface11 * blood11_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood11_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood11_t2 - (1 - flag_membrane_adsorption) * dial11_t2) + (-b1 * blood11_t2 * blood11_p + b2 * blood11_pt2)
    d/dt(blood11_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface10 * blood10_pt2 - qpface11 * blood11_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood11_pt2 * (1 - 0.999) + (b1 * blood11_t2 * blood11_p - b2 * blood11_pt2)
    d/dt(blood11_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface10 * blood10_d - qpface11 * blood11_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood11_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood11_d - (1 - flag_membrane_adsorption) * dial11_d) + (-d1 * blood11_d * blood11_p + d2 * blood11_pd)
    d/dt(blood11_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface10 * blood10_pd - qpface11 * blood11_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood11_pd * (1 - 0.999) + (d1 * blood11_d * blood11_p - d2 * blood11_pd)
    d/dt(blood11_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface10 * blood10_p - qpface11 * blood11_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood11_p * (1 - 0.999) + ((-a1 * blood11_t1 * blood11_p + a2 * blood11_pt1) + (-b1 * blood11_t2 * blood11_p + b2 * blood11_pt2) + (-d1 * blood11_d * blood11_p + d2 * blood11_pd))
    d/dt(blood12_t1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface11 * blood11_t1 - qpface12 * blood12_t1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood12_t1 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood12_t1 - (1 - flag_membrane_adsorption) * dial12_t1) + (-a1 * blood12_t1 * blood12_p + a2 * blood12_pt1)
    d/dt(blood12_pt1) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface11 * blood11_pt1 - qpface12 * blood12_pt1) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood12_pt1 * (1 - 0.999) + (a1 * blood12_t1 * blood12_p - a2 * blood12_pt1)
    d/dt(blood12_t2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface11 * blood11_t2 - qpface12 * blood12_t2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood12_t2 * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood12_t2 - (1 - flag_membrane_adsorption) * dial12_t2) + (-b1 * blood12_t2 * blood12_p + b2 * blood12_pt2)
    d/dt(blood12_pt2) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface11 * blood11_pt2 - qpface12 * blood12_pt2) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood12_pt2 * (1 - 0.999) + (b1 * blood12_t2 * blood12_p - b2 * blood12_pt2)
    d/dt(blood12_d) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface11 * blood11_d - qpface12 * blood12_d) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood12_d * (1 - 0) - convf * (1 / (n_fiber * a_m2 * length_fiber)) * koa_m3 * (blood12_d - (1 - flag_membrane_adsorption) * dial12_d) + (-d1 * blood12_d * blood12_p + d2 * blood12_pd)
    d/dt(blood12_pd) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface11 * blood11_pd - qpface12 * blood12_pd) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood12_pd * (1 - 0.999) + (d1 * blood12_d * blood12_p - d2 * blood12_pd)
    d/dt(blood12_p) <- (1 / (n_fiber * a_m2 * dxb)) * (qpface11 * blood11_p - qpface12 * blood12_p) + (1 / (n_fiber * a_m2)) * (-qufd_m3 / length_fiber) * blood12_p * (1 - 0.999) + ((-a1 * blood12_t1 * blood12_p + a2 * blood12_pt1) + (-b1 * blood12_t2 * blood12_p + b2 * blood12_pt2) + (-d1 * blood12_d * blood12_p + d2 * blood12_pd))
    d/dt(dial1_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface1 * dial2_t1 - qdface0 * dial1_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood1_t1 - dial1_t1)
    d/dt(dial1_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface1 * dial2_t2 - qdface0 * dial1_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood1_t2 - dial1_t2)
    d/dt(dial1_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface1 * dial2_d - qdface0 * dial1_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood1_d - dial1_d)
    d/dt(dial2_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface2 * dial3_t1 - qdface1 * dial2_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood2_t1 - dial2_t1)
    d/dt(dial2_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface2 * dial3_t2 - qdface1 * dial2_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood2_t2 - dial2_t2)
    d/dt(dial2_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface2 * dial3_d - qdface1 * dial2_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood2_d - dial2_d)
    d/dt(dial3_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface3 * dial4_t1 - qdface2 * dial3_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood3_t1 - dial3_t1)
    d/dt(dial3_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface3 * dial4_t2 - qdface2 * dial3_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood3_t2 - dial3_t2)
    d/dt(dial3_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface3 * dial4_d - qdface2 * dial3_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood3_d - dial3_d)
    d/dt(dial4_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface4 * dial5_t1 - qdface3 * dial4_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood4_t1 - dial4_t1)
    d/dt(dial4_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface4 * dial5_t2 - qdface3 * dial4_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood4_t2 - dial4_t2)
    d/dt(dial4_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface4 * dial5_d - qdface3 * dial4_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood4_d - dial4_d)
    d/dt(dial5_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface5 * dial6_t1 - qdface4 * dial5_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood5_t1 - dial5_t1)
    d/dt(dial5_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface5 * dial6_t2 - qdface4 * dial5_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood5_t2 - dial5_t2)
    d/dt(dial5_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface5 * dial6_d - qdface4 * dial5_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood5_d - dial5_d)
    d/dt(dial6_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface6 * dial7_t1 - qdface5 * dial6_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood6_t1 - dial6_t1)
    d/dt(dial6_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface6 * dial7_t2 - qdface5 * dial6_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood6_t2 - dial6_t2)
    d/dt(dial6_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface6 * dial7_d - qdface5 * dial6_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood6_d - dial6_d)
    d/dt(dial7_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface7 * dial8_t1 - qdface6 * dial7_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood7_t1 - dial7_t1)
    d/dt(dial7_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface7 * dial8_t2 - qdface6 * dial7_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood7_t2 - dial7_t2)
    d/dt(dial7_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface7 * dial8_d - qdface6 * dial7_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood7_d - dial7_d)
    d/dt(dial8_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface8 * dial9_t1 - qdface7 * dial8_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood8_t1 - dial8_t1)
    d/dt(dial8_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface8 * dial9_t2 - qdface7 * dial8_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood8_t2 - dial8_t2)
    d/dt(dial8_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface8 * dial9_d - qdface7 * dial8_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood8_d - dial8_d)
    d/dt(dial9_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface9 * dial10_t1 - qdface8 * dial9_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood9_t1 - dial9_t1)
    d/dt(dial9_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface9 * dial10_t2 - qdface8 * dial9_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood9_t2 - dial9_t2)
    d/dt(dial9_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface9 * dial10_d - qdface8 * dial9_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood9_d - dial9_d)
    d/dt(dial10_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface10 * dial11_t1 - qdface9 * dial10_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood10_t1 - dial10_t1)
    d/dt(dial10_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface10 * dial11_t2 - qdface9 * dial10_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood10_t2 - dial10_t2)
    d/dt(dial10_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface10 * dial11_d - qdface9 * dial10_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood10_d - dial10_d)
    d/dt(dial11_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface11 * dial12_t1 - qdface10 * dial11_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood11_t1 - dial11_t1)
    d/dt(dial11_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface11 * dial12_t2 - qdface10 * dial11_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood11_t2 - dial11_t2)
    d/dt(dial11_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface11 * dial12_d - qdface10 * dial11_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood11_d - dial11_d)
    d/dt(dial12_t1) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface12 * 0 - qdface11 * dial12_t1) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood12_t1 - dial12_t1)
    d/dt(dial12_t2) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface12 * 0 - qdface11 * dial12_t2) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood12_t2 - dial12_t2)
    d/dt(dial12_d) <- (1 / (n_fiber * ad_m2 * dxb)) * (qdface12 * 0 - qdface11 * dial12_d) + convf * (1 / (n_fiber * ad_m2 * length_fiber)) * koa_m3 * (blood12_d - dial12_d)
    out_t1 <- blood12_t1
    out_pt1 <- blood12_pt1
    out_t2 <- blood12_t2
    out_pt2 <- blood12_pt2
    out_d <- blood12_d
    out_pd <- blood12_pd
    out_p <- blood12_p

    # ---- three-compartment patient model (Eq. 2-5, amounts in mol) ----
    d/dt(pl_t1) <- -q_plasma_circuit * cpl_t1 + (q_plasma_circuit - quf_net) * out_t1 + q_interstitial_plasma * (cis_t1 - cpl_t1) + alpha * quf_net * cis_t1 + (-a1 * cpl_t1 * cpl_p + a2 * cpl_pt1) * vpl
    d/dt(pl_pt1) <- -q_plasma_circuit * cpl_pt1 + (q_plasma_circuit - quf_net) * out_pt1 + (a1 * cpl_t1 * cpl_p - a2 * cpl_pt1) * vpl
    d/dt(pl_t2) <- -q_plasma_circuit * cpl_t2 + (q_plasma_circuit - quf_net) * out_t2 + q_interstitial_plasma * (cis_t2 - cpl_t2) + alpha * quf_net * cis_t2 + (-b1 * cpl_t2 * cpl_p + b2 * cpl_pt2) * vpl
    d/dt(pl_pt2) <- -q_plasma_circuit * cpl_pt2 + (q_plasma_circuit - quf_net) * out_pt2 + (b1 * cpl_t2 * cpl_p - b2 * cpl_pt2) * vpl
    d/dt(pl_d) <- -q_plasma_circuit * cpl_d + (q_plasma_circuit - quf_net) * out_d + q_interstitial_plasma * (cis_d - cpl_d) + alpha * quf_net * cis_d + (-d1 * cpl_d * cpl_p + d2 * cpl_pd) * vpl - elim_disp * cpl_d * vpl
    d/dt(pl_pd) <- -q_plasma_circuit * cpl_pd + (q_plasma_circuit - quf_net) * out_pd + (d1 * cpl_d * cpl_p - d2 * cpl_pd) * vpl
    d/dt(pl_p) <- -q_plasma_circuit * cpl_p + (q_plasma_circuit - quf_net) * out_p + ((-a1 * cpl_t1 * cpl_p + a2 * cpl_pt1) + (-b1 * cpl_t2 * cpl_p + b2 * cpl_pt2) + (-d1 * cpl_d * cpl_p + d2 * cpl_pd)) * vpl
    d/dt(is_t1) <- q_intracellular_interstitial * (cic_t1 - cis_t1) - q_interstitial_plasma * (cis_t1 - cpl_t1) - alpha * quf_net * cis_t1 + (-a1 * cis_t1 * cis_p + a2 * cis_pt1) * vis
    d/dt(is_pt1) <- (a1 * cis_t1 * cis_p - a2 * cis_pt1) * vis
    d/dt(is_t2) <- q_intracellular_interstitial * (cic_t2 - cis_t2) - q_interstitial_plasma * (cis_t2 - cpl_t2) - alpha * quf_net * cis_t2 + (-b1 * cis_t2 * cis_p + b2 * cis_pt2) * vis
    d/dt(is_pt2) <- (b1 * cis_t2 * cis_p - b2 * cis_pt2) * vis
    d/dt(is_d) <- q_intracellular_interstitial * (cic_d - cis_d) - q_interstitial_plasma * (cis_d - cpl_d) - alpha * quf_net * cis_d + (-d1 * cis_d * cis_p + d2 * cis_pd) * vis
    d/dt(is_pd) <- (d1 * cis_d * cis_p - d2 * cis_pd) * vis
    d/dt(is_p) <- ((-a1 * cis_t1 * cis_p + a2 * cis_pt1) + (-b1 * cis_t2 * cis_p + b2 * cis_pt2) + (-d1 * cis_d * cis_p + d2 * cis_pd)) * vis
    d/dt(ic_t1) <- gis_mol - q_intracellular_interstitial * (cic_t1 - cis_t1)
    d/dt(ic_t2) <- gpcs_mol - q_intracellular_interstitial * (cic_t2 - cis_t2)
    d/dt(ic_d) <- -q_intracellular_interstitial * (cic_d - cis_d)
    d/dt(vpl) <- -(1 - alpha) * quf_net
    d/dt(vis) <- -alpha * quf_net

    # ---- outputs: total and free toxin serum (plasma) concentrations (M) ----
    cc_is <- (pl_t1 + pl_pt1) / vpl
    cc_pcs <- (pl_t2 + pl_pt2) / vpl
    cc_is_unbound <- pl_t1 / vpl
    cc_pcs_unbound <- pl_t2 / vpl
    cc_disp <- (pl_d + pl_pd) / vpl

    # ---- initial conditions (pre-dialysis equilibrium) ----
    tube1_t1(0) <- t1p0
    tube1_pt1(0) <- pt1p0
    tube1_t2(0) <- t2p0
    tube1_pt2(0) <- pt2p0
    tube1_d(0) <- 0
    tube1_pd(0) <- 0
    tube1_p(0) <- pp0
    tube2_t1(0) <- t1p0
    tube2_pt1(0) <- pt1p0
    tube2_t2(0) <- t2p0
    tube2_pt2(0) <- pt2p0
    tube2_d(0) <- 0
    tube2_pd(0) <- 0
    tube2_p(0) <- pp0
    tube3_t1(0) <- t1p0
    tube3_pt1(0) <- pt1p0
    tube3_t2(0) <- t2p0
    tube3_pt2(0) <- pt2p0
    tube3_d(0) <- 0
    tube3_pd(0) <- 0
    tube3_p(0) <- pp0
    tube4_t1(0) <- t1p0
    tube4_pt1(0) <- pt1p0
    tube4_t2(0) <- t2p0
    tube4_pt2(0) <- pt2p0
    tube4_d(0) <- 0
    tube4_pd(0) <- 0
    tube4_p(0) <- pp0
    blood1_t1(0) <- t1p0
    blood1_pt1(0) <- pt1p0
    blood1_t2(0) <- t2p0
    blood1_pt2(0) <- pt2p0
    blood1_d(0) <- 0
    blood1_pd(0) <- 0
    blood1_p(0) <- pp0
    blood2_t1(0) <- t1p0
    blood2_pt1(0) <- pt1p0
    blood2_t2(0) <- t2p0
    blood2_pt2(0) <- pt2p0
    blood2_d(0) <- 0
    blood2_pd(0) <- 0
    blood2_p(0) <- pp0
    blood3_t1(0) <- t1p0
    blood3_pt1(0) <- pt1p0
    blood3_t2(0) <- t2p0
    blood3_pt2(0) <- pt2p0
    blood3_d(0) <- 0
    blood3_pd(0) <- 0
    blood3_p(0) <- pp0
    blood4_t1(0) <- t1p0
    blood4_pt1(0) <- pt1p0
    blood4_t2(0) <- t2p0
    blood4_pt2(0) <- pt2p0
    blood4_d(0) <- 0
    blood4_pd(0) <- 0
    blood4_p(0) <- pp0
    blood5_t1(0) <- t1p0
    blood5_pt1(0) <- pt1p0
    blood5_t2(0) <- t2p0
    blood5_pt2(0) <- pt2p0
    blood5_d(0) <- 0
    blood5_pd(0) <- 0
    blood5_p(0) <- pp0
    blood6_t1(0) <- t1p0
    blood6_pt1(0) <- pt1p0
    blood6_t2(0) <- t2p0
    blood6_pt2(0) <- pt2p0
    blood6_d(0) <- 0
    blood6_pd(0) <- 0
    blood6_p(0) <- pp0
    blood7_t1(0) <- t1p0
    blood7_pt1(0) <- pt1p0
    blood7_t2(0) <- t2p0
    blood7_pt2(0) <- pt2p0
    blood7_d(0) <- 0
    blood7_pd(0) <- 0
    blood7_p(0) <- pp0
    blood8_t1(0) <- t1p0
    blood8_pt1(0) <- pt1p0
    blood8_t2(0) <- t2p0
    blood8_pt2(0) <- pt2p0
    blood8_d(0) <- 0
    blood8_pd(0) <- 0
    blood8_p(0) <- pp0
    blood9_t1(0) <- t1p0
    blood9_pt1(0) <- pt1p0
    blood9_t2(0) <- t2p0
    blood9_pt2(0) <- pt2p0
    blood9_d(0) <- 0
    blood9_pd(0) <- 0
    blood9_p(0) <- pp0
    blood10_t1(0) <- t1p0
    blood10_pt1(0) <- pt1p0
    blood10_t2(0) <- t2p0
    blood10_pt2(0) <- pt2p0
    blood10_d(0) <- 0
    blood10_pd(0) <- 0
    blood10_p(0) <- pp0
    blood11_t1(0) <- t1p0
    blood11_pt1(0) <- pt1p0
    blood11_t2(0) <- t2p0
    blood11_pt2(0) <- pt2p0
    blood11_d(0) <- 0
    blood11_pd(0) <- 0
    blood11_p(0) <- pp0
    blood12_t1(0) <- t1p0
    blood12_pt1(0) <- pt1p0
    blood12_t2(0) <- t2p0
    blood12_pt2(0) <- pt2p0
    blood12_d(0) <- 0
    blood12_pd(0) <- 0
    blood12_p(0) <- pp0
    dial1_t1(0) <- 0
    dial1_t2(0) <- 0
    dial1_d(0) <- 0
    dial2_t1(0) <- 0
    dial2_t2(0) <- 0
    dial2_d(0) <- 0
    dial3_t1(0) <- 0
    dial3_t2(0) <- 0
    dial3_d(0) <- 0
    dial4_t1(0) <- 0
    dial4_t2(0) <- 0
    dial4_d(0) <- 0
    dial5_t1(0) <- 0
    dial5_t2(0) <- 0
    dial5_d(0) <- 0
    dial6_t1(0) <- 0
    dial6_t2(0) <- 0
    dial6_d(0) <- 0
    dial7_t1(0) <- 0
    dial7_t2(0) <- 0
    dial7_d(0) <- 0
    dial8_t1(0) <- 0
    dial8_t2(0) <- 0
    dial8_d(0) <- 0
    dial9_t1(0) <- 0
    dial9_t2(0) <- 0
    dial9_d(0) <- 0
    dial10_t1(0) <- 0
    dial10_t2(0) <- 0
    dial10_d(0) <- 0
    dial11_t1(0) <- 0
    dial11_t2(0) <- 0
    dial11_d(0) <- 0
    dial12_t1(0) <- 0
    dial12_t2(0) <- 0
    dial12_d(0) <- 0
    pl_t1(0) <- t1p0 * v_plasma
    pl_pt1(0) <- pt1p0 * v_plasma
    pl_t2(0) <- t2p0 * v_plasma
    pl_pt2(0) <- pt2p0 * v_plasma
    pl_d(0) <- 0 * v_plasma
    pl_pd(0) <- 0 * v_plasma
    pl_p(0) <- pp0 * v_plasma
    is_t1(0) <- t1p0 * v_interstitial
    is_pt1(0) <- pt1is0 * v_interstitial
    is_t2(0) <- t2p0 * v_interstitial
    is_pt2(0) <- pt2is0 * v_interstitial
    is_d(0) <- 0 * v_interstitial
    is_pd(0) <- 0 * v_interstitial
    is_p(0) <- pis0 * v_interstitial
    ic_t1(0) <- t1ic0 * v_intracellular
    ic_t2(0) <- t2ic0 * v_intracellular
    ic_d(0) <- 0
    vpl(0) <- v_plasma
    vis(0) <- v_interstitial
  })
}
