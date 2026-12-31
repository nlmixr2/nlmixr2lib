Hutchinson_2025_eciskafusp_alfa_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic cis-binding / TMDD / PK model of the immunocytokine",
    "eciskafusp alfa (PD1-IL2v), a bivalent-PD-1 / monovalent-IL-2v fusion,",
    "in checkpoint-inhibitor-naive patients with solid tumours. A geometric",
    "(avidity) multivalent binding model couples a one-compartment plasma PK",
    "(first-order elimination) to IL-2Rbg target-mediated drug disposition",
    "(receptor turnover, internalisation of IL-2R-containing complexes and",
    "upregulation via >1 recycling) and a two-compartment (blood + tumour)",
    "free-drug exchange. Twenty ODE states: free drug in blood and tumour,",
    "and in each compartment a PD-1 + IL-2R T-cell (CD8) receptor module",
    "(seven binding configurations) and an IL-2R-only NK-cell module. The",
    "readout is cis-binding receptor occupancy (molecules engaging IL-2R and",
    "at least one PD-1 at once), which the model predicts is bell-shaped in",
    "dose and peaks near 1 mg. All states are molar (nM). Parameters are from",
    "the paper Table S2: konP, konI and the avidity constant Av fitted to",
    "in-vitro receptor-occupancy data, Vblood and kel fitted to Phase I",
    "clinical PK, the rest fixed from literature / SPR / in-house data /",
    "protocol / assumption. Deterministic typical-value model: the paper",
    "published no Monolix omega / sigma, so there are no etas and no residual",
    "error model (the prior-nivolumab CPI-experienced extension is not",
    "packaged; its ODEs were not reported).",
    sep = " "
  )
  reference <- paste(
    "Hutchinson LG, Lewin TD, Lauener L, Martin-Facklam M, Muecke M,",
    "Teichgraeber V, Codarri Deak L. PD-1-Cis IL-2R Agonism Determines the",
    "Predicted Pharmacological Dose Range for the Immunocytokine Eciskafusp",
    "Alfa (PD1-IL2v). CPT Pharmacometrics Syst Pharmacol. 2025;14(12):2128-2139.",
    "doi:10.1002/psp4.70112.",
    sep = " "
  )
  vignette <- "Hutchinson_2025_eciskafusp_alfa_qsp"
  units <- list(time = "h", dosing = "nmol", concentration = "nM")
  dosing <- "ab_blood"

  # The 20 ODE states are molar (nM) concentrations of free drug and of the
  # receptor / antibody-receptor-complex species of Table S1, duplicated for
  # the blood and tumour compartments and for the T-cell (PD-1 + IL-2R) and
  # NK-cell (IL-2R only) populations that coexist in each compartment. They
  # are QSP cell-binding states, not members of any canonical compartment
  # family, so they are declared via paper_specific_compartments (the same
  # mechanism used by Shchelokov_2023_nivolumab_qsp). Suffix _tcell / _nk =
  # cell population; _blood / _tumour = compartment. State names map to the
  # paper's notation: ab=Ab, rp=RP, ri=RI, xp=XP, xi=XI, xp2=XP2,
  # xp1i=XP1I (cis), xp2i=XP2I (cis).
  paper_specific_compartments <- c(
    "ab_blood",
    "rp_tcell_blood",
    "ri_tcell_blood",
    "xp_tcell_blood",
    "xi_tcell_blood",
    "xp2_tcell_blood",
    "xp1i_tcell_blood",
    "xp2i_tcell_blood",
    "ri_nk_blood",
    "xi_nk_blood",
    "ab_tumour",
    "rp_tcell_tumour",
    "ri_tcell_tumour",
    "xp_tcell_tumour",
    "xi_tcell_tumour",
    "xp2_tcell_tumour",
    "xp1i_tcell_tumour",
    "xp2i_tcell_tumour",
    "ri_nk_tumour",
    "xi_nk_tumour"
  )
  paper_specific_parameters <- c(
    "avidity_factor",
    "kinup",
    "koutup",
    "nblood",
    "r_blood_ipc",
    "r_blood_ppc",
    "r_tum_ipc",
    "r_tum_ppc",
    "recycling_multiplier_il2rbg",
    "recycling_multiplier_pd1",
    "rnk_blood_ipc",
    "rnk_tum_ipc",
    "distance_pd1_il2v",
    "distance_pd1_pd1"
  )

  compartmentData <- list(
    ab_blood = list(analyte = "eciskafusp alfa", units = "nM", specimen = "plasma", verified = TRUE),
    ab_tumour = list(analyte = "eciskafusp alfa", units = "nM", specimen = "tumor", verified = TRUE),
    rp_tcell_blood = list(analyte = "free PD-1", units = "nM", specimen = "blood cell", verified = TRUE),
    ri_tcell_blood = list(analyte = "free IL-2Rbg (T cell)", units = "nM", specimen = "blood cell", verified = TRUE),
    xp_tcell_blood = list(analyte = "drug:PD-1", units = "nM", specimen = "blood cell", verified = TRUE),
    xi_tcell_blood = list(analyte = "drug:IL-2R", units = "nM", specimen = "blood cell", verified = TRUE),
    xp2_tcell_blood = list(analyte = "drug:PD-1:PD-1", units = "nM", specimen = "blood cell", verified = TRUE),
    xp1i_tcell_blood = list(analyte = "drug:PD-1:IL-2R (cis)", units = "nM", specimen = "blood cell", verified = TRUE),
    xp2i_tcell_blood = list(
      analyte = "drug:PD-1:PD-1:IL-2R (cis)",
      units = "nM",
      specimen = "blood cell",
      verified = TRUE
    ),
    ri_nk_blood = list(analyte = "free IL-2Rbg (NK cell)", units = "nM", specimen = "blood cell", verified = TRUE),
    xi_nk_blood = list(analyte = "drug:IL-2R (NK cell)", units = "nM", specimen = "blood cell", verified = TRUE),
    rp_tcell_tumour = list(analyte = "free PD-1", units = "nM", specimen = "tumor", verified = TRUE),
    ri_tcell_tumour = list(analyte = "free IL-2Rbg (T cell)", units = "nM", specimen = "tumor", verified = TRUE),
    xp_tcell_tumour = list(analyte = "drug:PD-1", units = "nM", specimen = "tumor", verified = TRUE),
    xi_tcell_tumour = list(analyte = "drug:IL-2R", units = "nM", specimen = "tumor", verified = TRUE),
    xp2_tcell_tumour = list(analyte = "drug:PD-1:PD-1", units = "nM", specimen = "tumor", verified = TRUE),
    xp1i_tcell_tumour = list(analyte = "drug:PD-1:IL-2R (cis)", units = "nM", specimen = "tumor", verified = TRUE),
    xp2i_tcell_tumour = list(
      analyte = "drug:PD-1:PD-1:IL-2R (cis)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ri_nk_tumour = list(analyte = "free IL-2Rbg (NK cell)", units = "nM", specimen = "tumor", verified = TRUE),
    xi_nk_tumour = list(analyte = "drug:IL-2R (NK cell)", units = "nM", specimen = "tumor", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    disease_state = "Advanced / metastatic solid tumours",
    dose_range = "0.1 - 10 mg IV (Phase I single-agent dose escalation, NCT04303858); the model is simulated 0.1-1000 mg to map the pharmacological dose window",
    notes = paste(
      "The clinical PK parameters (Vblood, kel) were estimated in Monolix",
      "2023R1 (SAEM) from the 30 patients of Part One (single-agent dose",
      "escalation) of Phase I study NCT04303858. The binding parameters (konP,",
      "konI, Av) were estimated from in-vitro receptor-occupancy assays on",
      "fresh and 3-day-activated human CD4 T cells. The paper's figures show",
      "bands from 100 virtual patients, but the inter-individual variances on",
      "Vblood and kel and the residual error were not reported, so this file",
      "is the deterministic typical-value model. No animal data were used."
    )
  )

  ini({
    # ================= Fitted parameters (Table S2) =================
    # konP, konI, Av fitted to in-vitro receptor-occupancy data (lsqnonlin,
    # constant error model; Data S1 section 3.1). Vblood, kel fitted to the
    # Phase I clinical PK in Monolix. Table S2 reports no RSE / CI for any of
    # the five, so they carry initial values only. Lower-bounded at 0 as
    # physical rate constants / volumes. On-rates are in 1/nM/second and the
    # elimination rate in 1/hour, as printed; model() converts the per-second
    # binding rates to per-hour.
    kon_pd1 <- c(0, 3.34e-4) # Table S2: konP = 3.34e-4 1/nM/s, 'Fit using in-vitro data'
    label("On-rate of a single-arm PD-1 binding event (1/nM/s)")
    kon_il2v <- c(0, 1.12e-4) # Table S2: konI = 1.12e-4 1/nM/s, 'Fit using in-vitro data'
    label("On-rate of IL-2v binding (1/nM/s)")
    avidity_factor <- c(0, 0.0139) # Table S2: Av = 0.0139 (unitless), 'Fit using in-vitro data'
    label("Geometric avidity modulation factor (unitless)")
    v_blood <- c(0, 2.39) # Table S2: Vblood = 2.39 L, 'Fit using clinical data'
    label("Volume of distribution in blood (L)")
    lkel <- log(0.0197) # Table S2: kel = 0.0197 1/h, 'Fit using clinical data'
    label("First-order elimination rate (1/h)")

    # ================= Fixed binding parameters (Table S2) =================
    koff_pd1 <- fixed(2.6e-4) # Table S2: koffP = 2.6e-4 1/s, 'SPR data (in-house)'
    label("Off-rate of single-arm PD-1 binding (1/s)")
    koff_il2v <- fixed(7.23e-5) # Table S2: koffI = 7.23e-5 1/s, 'SPR data (in-house)'
    label("Off-rate of IL-2v binding (1/s)")

    # ================= Fixed geometry parameters (Table S2) =================
    rcell <- fixed(3) # Table S2: rcell = 3 um, source '[6]' (Tasnim 2018)
    label("Cell radius (um)")
    distance_pd1_pd1 <- fixed(0.0125) # Table S2: rpp = 0.0125 um, 'in-house data'
    label("Mean distance between the two PD-1 binders on the molecule (um)")
    distance_pd1_il2v <- fixed(0.0147) # Table S2: rpi = 0.0147 um, 'in-house data'
    label("Mean distance between a PD-1 binder and the IL-2v binder (um)")

    # ================= Fixed cell densities (Table S2) =================
    nblood <- fixed(2.5e11) # Table S2: Nblood = 2.5e11 /L (PD-1+/IL2b+ cells per L of blood incl. lymphoid organs), 'Estimated'
    label("PD-1+/IL-2Rb+ cell density in blood (1/L)")
    cell_density_pd1_tumor <- fixed(7e8) # Table S2: Ntum = 7e8 /L, 'Estimated from histology slides'
    label("PD-1+/IL-2Rb+ cell density in tumour tissue (1/L)")

    # ================= Fixed receptor counts (Table S2) =================
    # Receptors per cell; converted to molar baselines in model() via Eq. 1.
    r_blood_ipc <- fixed(800) # Table S2: R_I,pc^blood = 800 IL-2 receptors per T cell in blood, 'In-house data'
    label("IL-2 receptors per T cell in blood (receptors/cell)")
    r_blood_ppc <- fixed(1200) # Table S2: R_P,pc^blood = 1200 PD-1 receptors per T cell in blood, 'In-house data'
    label("PD-1 receptors per T cell in blood (receptors/cell)")
    rnk_blood_ipc <- fixed(5000) # Table S2: R_I,pc^NK,blood = 5000 IL-2 receptors per NK cell in blood, 'In-house data'
    label("IL-2 receptors per NK cell in blood (receptors/cell)")
    r_tum_ipc <- fixed(800) # Table S2: R_I,pc^tumour = 800 IL-2 receptors per T cell in tumour, 'In-house data'
    label("IL-2 receptors per T cell in tumour (receptors/cell)")
    r_tum_ppc <- fixed(5500) # Table S2: R_P,pc^tumour = 5500 PD-1 receptors per T cell in tumour, 'In-house data'
    label("PD-1 receptors per T cell in tumour (receptors/cell)")
    rnk_tum_ipc <- fixed(5000) # Table S2: R_I,pc^NK,tumour = 5000 IL-2 receptors per NK cell in tumour, 'In-house data'
    label("IL-2 receptors per NK cell in tumour (receptors/cell)")

    # ================= Fixed TMDD / turnover parameters (Table S2) =================
    kint_il2rbg <- fixed(0.0122) # Table S2: kintI = 0.0122 1/h, source '[2]' (Ribba 2018)
    label("Internalization rate of IL-2Rbg receptors (1/h)")
    recycling_multiplier_il2rbg <- fixed(1.84) # Table S2: krecyI = 1.84 (unitless, >1 => upregulation), source '[2]'
    label("Recycling multiplier of internalized IL-2Rbg receptors (unitless)")
    kout_il2rbg <- fixed(0.0111) # Table S2: koutI = 0.0111 1/h, source '[2]'
    label("IL-2Rbg receptor turnover rate out (1/h)")
    kint_pd1 <- fixed(0.0122) # Table S2: kintP = 0.0122 1/h, 'same as kintI'
    label("Internalization rate of PD-1 receptors (1/h)")
    recycling_multiplier_pd1 <- fixed(1) # Table S2: krecyP = 1 (unitless, PD-1 conserved, not upregulated), 'Assumed'
    label("Recycling multiplier of internalized PD-1 receptors (unitless)")

    # ================= Fixed tumour-uptake parameters (Table S2) =================
    v_tumor <- fixed(0.2) # Table S2: Vtum = 0.2 L, 'Assumed'
    label("Volume of distribution in tumour (L)")
    kinup <- fixed(0.0032) # Table S2: kinup = 0.0032 1/h, source '[2]'
    label("Tumour uptake rate in (1/h)")
    koutup <- fixed(0.0032) # Table S2: koutup = 0.0032 1/h, source '[2]'
    label("Tumour uptake rate out (1/h)")
  })

  model({
    # ---- physical / unit constants ----
    # Avogadro's number as the paper uses it in Eq. 1 (6.023e23).
    NAv <- 6.023e23
    # Cell surface area, 4*pi*rcell^2 (um^2).
    SA <- 4 * pi * rcell^2
    # First-order elimination rate (1/h), back-transformed from the log scale.
    kel <- exp(lkel)

    # ---- avidity geometric factors (Eq. 9) ----
    # A = 3 / (2 [cells per um^3][cell surface area][inter-binder distance]).
    # Table S2 gives cell densities per litre; 1 L = 1e15 um^3. APP uses the
    # PD-1/PD-1 distance rpp, API the PD-1/IL-2v distance rpi. Evaluated per
    # compartment from its own cell density.
    APP_blood <- 3 / (2 * (nblood / 1e15) * SA * distance_pd1_pd1)
    API_blood <- 3 / (2 * (nblood / 1e15) * SA * distance_pd1_il2v)
    APP_tum <- 3 / (2 * (cell_density_pd1_tumor / 1e15) * SA * distance_pd1_pd1)
    API_tum <- 3 / (2 * (cell_density_pd1_tumor / 1e15) * SA * distance_pd1_il2v)

    # ---- on/off rates converted from 1/s to 1/h (3600 s per hour) ----
    konPh <- kon_pd1 * 3600
    konIh <- kon_il2v * 3600
    koffPh <- koff_pd1 * 3600
    koffIh <- koff_il2v * 3600

    # ---- effective (avidity-modulated) on-rates (Eqs. 10-12) ----
    # konPeffP = Av*APP*konP (second PD-1 given PD-1 bound);
    # konIeffP = Av*API*konP (PD-1 given IL-2v bound);
    # konPeffI = Av*API*konI (IL-2v given PD-1 bound).
    konPeffP_blood <- avidity_factor * APP_blood * konPh
    konIeffP_blood <- avidity_factor * API_blood * konPh
    konPeffI_blood <- avidity_factor * API_blood * konIh
    konPeffP_tum <- avidity_factor * APP_tum * konPh
    konIeffP_tum <- avidity_factor * API_tum * konPh
    konPeffI_tum <- avidity_factor * API_tum * konIh

    # ---- molar receptor baselines (Eq. 1: receptors/cell * cells/L / NA,
    # expressed in nM so * 1e9 mol->nmol) ----
    ri_bt0 <- r_blood_ipc * nblood / NAv * 1e9
    rp_bt0 <- r_blood_ppc * nblood / NAv * 1e9
    ri_bn0 <- rnk_blood_ipc * nblood / NAv * 1e9
    ri_tt0 <- r_tum_ipc * cell_density_pd1_tumor / NAv * 1e9
    rp_tt0 <- r_tum_ppc * cell_density_pd1_tumor / NAv * 1e9
    ri_tn0 <- rnk_tum_ipc * cell_density_pd1_tumor / NAv * 1e9

    # ---- IL-2R turnover-in rates: kinI = koutI * RI(t=0) holds each
    # population's free-IL-2R baseline before drug (Table S2 kinI row). ----
    kinI_bt <- kout_il2rbg * ri_bt0
    kinI_bn <- kout_il2rbg * ri_bn0
    kinI_tt <- kout_il2rbg * ri_tt0
    kinI_tn <- kout_il2rbg * ri_tn0

    # Dose (nmol) enters blood as a molar concentration: f = 1/Vblood turns a
    # molar dose amount into the nM increment of the free-drug state.
    f(ab_blood) <- 1 / v_blood

    # =========================== BLOOD ===========================
    # Free-drug binding fluxes (negative = drug consumed) for each population,
    # from the Ab equation (Eq. 13) and its IL-2R-only NK reduction.
    bAb_bt <- -2 * konPh * ab_blood * rp_tcell_blood + koffPh * xp_tcell_blood -
      konIh * ab_blood * ri_tcell_blood + koffIh * xi_tcell_blood
    bAb_bn <- -konIh * ab_blood * ri_nk_blood + koffIh * xi_nk_blood

    # Free drug in blood: elimination (Eq. 21) + binding + tumour exchange
    # (Eq. 27). T-cell and NK-cell binding both draw on the shared free drug.
    d/dt(ab_blood) <- -kel * ab_blood + bAb_bt + bAb_bn -
      kinup * ab_blood + (v_tumor / v_blood) * koutup * ab_tumour

    # Blood T-cell receptor module: binding (Eqs. 14-20) + TMDD (Eqs. 22-26).
    d/dt(rp_tcell_blood) <-
      (-2 * konPh * ab_blood * rp_tcell_blood + koffPh * xp_tcell_blood -
        konPeffP_blood * xp_tcell_blood * rp_tcell_blood + 2 * koffPh * xp2_tcell_blood -
        2 * konIeffP_blood * xi_tcell_blood * rp_tcell_blood + koffPh * xp1i_tcell_blood -
        konPeffP_blood * xp1i_tcell_blood * rp_tcell_blood + 2 * koffPh * xp2i_tcell_blood) +
      recycling_multiplier_pd1 * kint_pd1 * (xp1i_tcell_blood + 2 * xp2i_tcell_blood)
    d/dt(ri_tcell_blood) <-
      (-konIh * ab_blood * ri_tcell_blood + koffIh * xi_tcell_blood -
        konPeffI_blood * xp2_tcell_blood * ri_tcell_blood + koffIh * xp2i_tcell_blood -
        konPeffI_blood * xp_tcell_blood * ri_tcell_blood + koffIh * xp1i_tcell_blood) +
      recycling_multiplier_il2rbg * (kint_il2rbg * xi_tcell_blood + kint_pd1 * (xp1i_tcell_blood + xp2i_tcell_blood)) -
      kout_il2rbg * ri_tcell_blood + kinI_bt
    d/dt(xp_tcell_blood) <-
      2 * konPh * ab_blood * rp_tcell_blood - koffPh * xp_tcell_blood -
      konPeffP_blood * xp_tcell_blood * rp_tcell_blood + 2 * koffPh * xp2_tcell_blood -
      konPeffI_blood * xp_tcell_blood * ri_tcell_blood + koffIh * xp1i_tcell_blood
    d/dt(xi_tcell_blood) <-
      konIh * ab_blood * ri_tcell_blood - koffIh * xi_tcell_blood -
      2 * konIeffP_blood * xi_tcell_blood * rp_tcell_blood + koffPh * xp1i_tcell_blood -
      kint_il2rbg * xi_tcell_blood
    d/dt(xp2_tcell_blood) <-
      konPeffP_blood * xp_tcell_blood * rp_tcell_blood - 2 * koffPh * xp2_tcell_blood -
      konPeffI_blood * xp2_tcell_blood * ri_tcell_blood + koffIh * xp2i_tcell_blood
    d/dt(xp1i_tcell_blood) <-
      2 * konIeffP_blood * xi_tcell_blood * rp_tcell_blood - koffPh * xp1i_tcell_blood +
      konPeffI_blood * xp_tcell_blood * ri_tcell_blood - koffIh * xp1i_tcell_blood -
      konPeffP_blood * xp1i_tcell_blood * rp_tcell_blood + 2 * koffPh * xp2i_tcell_blood -
      kint_pd1 * xp1i_tcell_blood
    d/dt(xp2i_tcell_blood) <-
      konPeffI_blood * xp2_tcell_blood * ri_tcell_blood - koffIh * xp2i_tcell_blood +
      konPeffP_blood * xp1i_tcell_blood * rp_tcell_blood - 2 * koffPh * xp2i_tcell_blood -
      kint_pd1 * xp2i_tcell_blood

    # Blood NK-cell module (IL-2R only; no PD-1 => no cis-binding).
    d/dt(ri_nk_blood) <-
      (-konIh * ab_blood * ri_nk_blood + koffIh * xi_nk_blood) +
      recycling_multiplier_il2rbg * kint_il2rbg * xi_nk_blood - kout_il2rbg * ri_nk_blood + kinI_bn
    d/dt(xi_nk_blood) <-
      konIh * ab_blood * ri_nk_blood - koffIh * xi_nk_blood - kint_il2rbg * xi_nk_blood

    # =========================== TUMOUR ===========================
    bAb_tt <- -2 * konPh * ab_tumour * rp_tcell_tumour + koffPh * xp_tcell_tumour -
      konIh * ab_tumour * ri_tcell_tumour + koffIh * xi_tcell_tumour
    bAb_tn <- -konIh * ab_tumour * ri_nk_tumour + koffIh * xi_nk_tumour

    # Free drug in tumour (Eq. 28): binding + exchange with blood.
    d/dt(ab_tumour) <- bAb_tt + bAb_tn +
      (v_blood / v_tumor) * kinup * ab_blood - koutup * ab_tumour

    d/dt(rp_tcell_tumour) <-
      (-2 * konPh * ab_tumour * rp_tcell_tumour + koffPh * xp_tcell_tumour -
        konPeffP_tum * xp_tcell_tumour * rp_tcell_tumour + 2 * koffPh * xp2_tcell_tumour -
        2 * konIeffP_tum * xi_tcell_tumour * rp_tcell_tumour + koffPh * xp1i_tcell_tumour -
        konPeffP_tum * xp1i_tcell_tumour * rp_tcell_tumour + 2 * koffPh * xp2i_tcell_tumour) +
      recycling_multiplier_pd1 * kint_pd1 * (xp1i_tcell_tumour + 2 * xp2i_tcell_tumour)
    d/dt(ri_tcell_tumour) <-
      (-konIh * ab_tumour * ri_tcell_tumour + koffIh * xi_tcell_tumour -
        konPeffI_tum * xp2_tcell_tumour * ri_tcell_tumour + koffIh * xp2i_tcell_tumour -
        konPeffI_tum * xp_tcell_tumour * ri_tcell_tumour + koffIh * xp1i_tcell_tumour) +
      recycling_multiplier_il2rbg * (kint_il2rbg * xi_tcell_tumour + kint_pd1 * (xp1i_tcell_tumour + xp2i_tcell_tumour)) -
      kout_il2rbg * ri_tcell_tumour + kinI_tt
    d/dt(xp_tcell_tumour) <-
      2 * konPh * ab_tumour * rp_tcell_tumour - koffPh * xp_tcell_tumour -
      konPeffP_tum * xp_tcell_tumour * rp_tcell_tumour + 2 * koffPh * xp2_tcell_tumour -
      konPeffI_tum * xp_tcell_tumour * ri_tcell_tumour + koffIh * xp1i_tcell_tumour
    d/dt(xi_tcell_tumour) <-
      konIh * ab_tumour * ri_tcell_tumour - koffIh * xi_tcell_tumour -
      2 * konIeffP_tum * xi_tcell_tumour * rp_tcell_tumour + koffPh * xp1i_tcell_tumour -
      kint_il2rbg * xi_tcell_tumour
    d/dt(xp2_tcell_tumour) <-
      konPeffP_tum * xp_tcell_tumour * rp_tcell_tumour - 2 * koffPh * xp2_tcell_tumour -
      konPeffI_tum * xp2_tcell_tumour * ri_tcell_tumour + koffIh * xp2i_tcell_tumour
    d/dt(xp1i_tcell_tumour) <-
      2 * konIeffP_tum * xi_tcell_tumour * rp_tcell_tumour - koffPh * xp1i_tcell_tumour +
      konPeffI_tum * xp_tcell_tumour * ri_tcell_tumour - koffIh * xp1i_tcell_tumour -
      konPeffP_tum * xp1i_tcell_tumour * rp_tcell_tumour + 2 * koffPh * xp2i_tcell_tumour -
      kint_pd1 * xp1i_tcell_tumour
    d/dt(xp2i_tcell_tumour) <-
      konPeffI_tum * xp2_tcell_tumour * ri_tcell_tumour - koffIh * xp2i_tcell_tumour +
      konPeffP_tum * xp1i_tcell_tumour * rp_tcell_tumour - 2 * koffPh * xp2i_tcell_tumour -
      kint_pd1 * xp2i_tcell_tumour

    d/dt(ri_nk_tumour) <-
      (-konIh * ab_tumour * ri_nk_tumour + koffIh * xi_nk_tumour) +
      recycling_multiplier_il2rbg * kint_il2rbg * xi_nk_tumour - kout_il2rbg * ri_nk_tumour + kinI_tn
    d/dt(xi_nk_tumour) <-
      konIh * ab_tumour * ri_nk_tumour - koffIh * xi_nk_tumour - kint_il2rbg * xi_nk_tumour

    # ---- drug-free steady-state initial conditions ----
    rp_tcell_blood(0) <- rp_bt0
    ri_tcell_blood(0) <- ri_bt0
    ri_nk_blood(0) <- ri_bn0
    rp_tcell_tumour(0) <- rp_tt0
    ri_tcell_tumour(0) <- ri_tt0
    ri_nk_tumour(0) <- ri_tn0

    # ---- readouts ----
    # Free-drug blood concentration (nM); the paper's PK observable.
    Cc <- ab_blood
    # Cis-binding = molecules occupying IL-2R and >= 1 PD-1 at once (Eq. 3);
    # cis receptor occupancy as a % of IL-2R engaged (Eq. 4).
    Xcis_blood <- xp1i_tcell_blood + xp2i_tcell_blood
    ROcis_blood <- 100 * Xcis_blood / (ri_tcell_blood + xi_tcell_blood + Xcis_blood)
    Xcis_tumour <- xp1i_tcell_tumour + xp2i_tcell_tumour
    ROcis_tumour <- 100 * Xcis_tumour / (ri_tcell_tumour + xi_tcell_tumour + Xcis_tumour)
    # Systemic (NK-cell) IL-2R occupancy, the safety proxy (Fig. 5A right).
    ROil2_nk_blood <- 100 * xi_nk_blood / (ri_nk_blood + xi_nk_blood)
  })
}
