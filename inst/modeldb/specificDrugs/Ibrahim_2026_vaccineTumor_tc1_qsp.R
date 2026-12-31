Ibrahim_2026_vaccineTumor_tc1_qsp <- function() {
  description <- "Preclinical (mouse, TC-1). QSP. Multiscale semi-mechanistic PK/PD model of a CD40-targeting bispecific antibody (STRIKE2001) conjugated to a synthetic-long-peptide vaccine antigen (pTag-HPV-16 E7 44-62) via Adaptable Drug Affinity Conjugate (ADAC) technology, in the immune-cold TC-1 tumor model. Four coupled sub-models for the hock s.c. administration route: reversible BiAb:peptide binding and lymphatic PK (popliteal + inguinal draining lymph nodes, systemic plasma with parallel linear and Michaelis-Menten clearance), antigen-presenting-cell peptide uptake and MHC presentation (transit chains), CD8+ T-cell naive/effector-memory/central-memory dynamics in both lymph nodes, and exponential-linear TC-1 tumor growth with effector-T-cell-driven shrinkage."
  reference <- "Ibrahim EIME, et al. Evaluating neoantigen-vaccine responses through mechanistic and model-based frameworks. NPJ Precis Oncol. 2026. doi:10.1038/s41698-026-01579-8. Structure and all values from the deposited NONMEM control stream TC1model.txt (Supplementary Software File)."
  vignette <- "Ibrahim_2026_neoantigen_vaccine"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L",
    tumor = "mm^3"
  )

  # Doses are given into the hock injection-site (dermis) depots. The hock s.c.
  # dose drains in parallel to the popliteal and inguinal lymph nodes; free
  # BiAb and free peptide are dosed into the corresponding depots and bind
  # reversibly in situ (the deposited model applies kon/koff at every anatomical
  # site, including the injection site). See vignette Assumptions and deviations.
  dosing <- c(
    "ab_dermis_pop",
    "ab_dermis_ing",
    "pep_dermis_pop",
    "pep_dermis_ing"
  )

  # Mechanistic states of the four coupled sub-models. None map to the canonical
  # depot/central/peripheral roles, so they are declared here (issue #482
  # escape hatch) and documented in compartmentData below.
  paper_specific_compartments <- c(
    "ab_dermis_pop",
    "ab_dermis_ing",
    "pep_dermis_pop",
    "pep_dermis_ing",
    "rc_dermis_pop",
    "rc_dermis_ing",
    "rc2_dermis_pop",
    "rc2_dermis_ing",
    "ab_plasma",
    "pep_plasma",
    "rc_plasma",
    "rc2_plasma",
    "ab_popln",
    "pep_popln",
    "rc_popln",
    "rc2_popln",
    "ab_ingln",
    "pep_ingln",
    "rc_ingln",
    "rc2_ingln",
    "apc_pop1",
    "apc_pop2",
    "apc_pop3",
    "apc_pop4",
    "apc_pop5",
    "apc_pop6",
    "apc_pop_unbound",
    "apc_pop_mhc",
    "apc_ing1",
    "apc_ing2",
    "apc_ing3",
    "apc_ing4",
    "apc_ing5",
    "apc_ing6",
    "apc_ing_unbound",
    "apc_ing_mhc",
    "ntc_pop",
    "tem_pop",
    "cm_pop",
    "ntc_ing",
    "tem_ing",
    "cm_ing",
    "tumorVeh",
    "temDelay"
  )
  paper_specific_parameters <- c(
    "bio_ab",
    "clb_coef",
    "clp_coef",
    "exp_frc",
    "frc_mem",
    "hl_apc",
    "hl_depot_deg",
    "hl_uptake",
    "immune_lit",
    "k_death_cd8",
    "ket_mult",
    "kmt_mult",
    "k_turnover_naive_t_cell",
    "koni_mhc",
    "kpep50",
    "ltcell50",
    "pow_tum_tc",
    "smtt_pep",
    "vcb_coef",
    "vcp_coef",
    "wtiln",
    "wtpln"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "g",
      type = "continuous",
      reference_category = NULL,
      notes = "Mouse body weight in grams; allometric scaling of BiAb and peptide clearance/volume uses WT/20 g with fixed exponents 0.75 (CL) and 1 (V). Virtual mice weigh 20 g (Methods: 'Model applications'), so the allometric factor is 1.",
      source_name = "WT"
    )
  )

  compartmentData <- list(
    ab_dermis_pop = list(
      analyte = "bispecific antibody (STRIKE2001)",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    ab_dermis_ing = list(
      analyte = "bispecific antibody (STRIKE2001)",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    pep_dermis_pop = list(
      analyte = "pTag-peptide antigen",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    pep_dermis_ing = list(
      analyte = "pTag-peptide antigen",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    rc_dermis_pop = list(
      analyte = "BiAb:peptide 1:1 complex",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    rc_dermis_ing = list(
      analyte = "BiAb:peptide 1:1 complex",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    rc2_dermis_pop = list(
      analyte = "BiAb:peptide 1:2 complex",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    rc2_dermis_ing = list(
      analyte = "BiAb:peptide 1:2 complex",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    ab_plasma = list(
      analyte = "bispecific antibody (STRIKE2001)",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    pep_plasma = list(analyte = "pTag-peptide antigen", units = "nmol", specimen = "plasma", verified = TRUE),
    rc_plasma = list(analyte = "BiAb:peptide 1:1 complex", units = "nmol", specimen = "plasma", verified = TRUE),
    rc2_plasma = list(analyte = "BiAb:peptide 1:2 complex", units = "nmol", specimen = "plasma", verified = TRUE),
    ab_popln = list(analyte = "bispecific antibody (STRIKE2001)", units = "nmol", specimen = "lymph", verified = TRUE),
    pep_popln = list(analyte = "pTag-peptide antigen", units = "nmol", specimen = "lymph", verified = TRUE),
    rc_popln = list(analyte = "BiAb:peptide 1:1 complex", units = "nmol", specimen = "lymph", verified = TRUE),
    rc2_popln = list(analyte = "BiAb:peptide 1:2 complex", units = "nmol", specimen = "lymph", verified = TRUE),
    ab_ingln = list(analyte = "bispecific antibody (STRIKE2001)", units = "nmol", specimen = "lymph", verified = TRUE),
    pep_ingln = list(analyte = "pTag-peptide antigen", units = "nmol", specimen = "lymph", verified = TRUE),
    rc_ingln = list(analyte = "BiAb:peptide 1:1 complex", units = "nmol", specimen = "lymph", verified = TRUE),
    rc2_ingln = list(analyte = "BiAb:peptide 1:2 complex", units = "nmol", specimen = "lymph", verified = TRUE),
    apc_pop1 = list(
      analyte = "APC-conjugated peptide, transit 1 (popliteal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_pop2 = list(
      analyte = "APC-conjugated peptide, transit 2 (popliteal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_pop3 = list(
      analyte = "APC-conjugated peptide, transit 3 (popliteal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_pop4 = list(
      analyte = "APC-conjugated peptide, transit 4 (popliteal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_pop5 = list(
      analyte = "APC-conjugated peptide, transit 5 (popliteal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_pop6 = list(
      analyte = "APC-conjugated peptide, transit 6 (popliteal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_pop_unbound = list(
      analyte = "APC free-peptide uptake (popliteal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_pop_mhc = list(
      analyte = "peptide-MHC presented on APC (popliteal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_ing1 = list(
      analyte = "APC-conjugated peptide, transit 1 (inguinal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_ing2 = list(
      analyte = "APC-conjugated peptide, transit 2 (inguinal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_ing3 = list(
      analyte = "APC-conjugated peptide, transit 3 (inguinal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_ing4 = list(
      analyte = "APC-conjugated peptide, transit 4 (inguinal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_ing5 = list(
      analyte = "APC-conjugated peptide, transit 5 (inguinal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_ing6 = list(
      analyte = "APC-conjugated peptide, transit 6 (inguinal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_ing_unbound = list(
      analyte = "APC free-peptide uptake (inguinal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    apc_ing_mhc = list(
      analyte = "peptide-MHC presented on APC (inguinal)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ntc_pop = list(
      analyte = "naive CD8+ T cells (popliteal)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tem_pop = list(
      analyte = "transitional effector-memory CD8+ T cells (popliteal)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    cm_pop = list(
      analyte = "central-memory CD8+ T cells (popliteal)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ntc_ing = list(
      analyte = "naive CD8+ T cells (inguinal)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tem_ing = list(
      analyte = "transitional effector-memory CD8+ T cells (inguinal)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    cm_ing = list(
      analyte = "central-memory CD8+ T cells (inguinal)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor = list(analyte = "TC-1 tumor volume", units = "mm^3", specimen = "tumor", verified = TRUE),
    tumorVeh = list(
      analyte = "TC-1 tumor volume, untreated vehicle reference",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    temDelay = list(
      analyte = "effect-site delayed effector CD8+ T cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (tgCD40, TC-1 tumor)",
    n_subjects = 37,
    n_studies = 3,
    disease_state = "TC-1 (HPV-16 E6/E7) subcutaneous tumor; immune-cold model",
    dose_range = "STRIKE2001 150-250 pmol + pTag-HPV-16 E7 450-750 pmol s.c. (hock), 1:3 molar ratio, 2-3 immunizations",
    notes = "Three in-vivo TC-1 tumor growth studies (Table 3, studies 1-3; n = 8, 8 and 13 per treatment arm). Virtual mice weigh 20 g (Methods: 'Model applications'). PK, APC-uptake and T-cell sub-model parameters were fixed from the sequentially developed upstream sub-models; only the tumor-growth parameters were estimated in this stream (Table 1, TC-1 block)."
  )

  ini({
    # ---------------------------------------------------------------------
    # Estimated tumor-growth parameters (TC1model.txt $THETA; Table 1, TC-1)
    # ---------------------------------------------------------------------
    lkgrow <- log(0.604484); label("First-order tumor growth rate constant kG0,TC1 (1/day)") # TC1model.txt THETA(1) = 0.604484; Table 1 kG0,TC1 = 0.605
    ltumor_lin_growth <- log(47.7653); label("Zero-order tumor growth rate constant KG1,TC1 (mm^3/day)") # TC1model.txt THETA(2) = 47.7653; Table 1 KG1,TC1 = 47.8
    lkkill <- log(0.0837426); label("Maximum T-cell-induced shrinkage rate kd,TC1 (1/day)") # TC1model.txt THETA(3) = 0.0837426; Table 1 kd,TC1 = 0.0837
    lke0 <- log(0.299612); label("Effector-T-cell effect delay rate ke0,Tcell,TC1 (1/day)") # TC1model.txt THETA(4) = 0.299612; Table 1 ke0,Tcell,TC1 = 0.300
    ltcell50 <- log(1.09252); label("Effector T-cells for half-maximal shrinkage TEM50,TC1, stored value multiplied by 1000 in model (cells)") # TC1model.txt THETA(5) = 1.09252 (x1000 -> 1093 cells); Table 1 TEM50,TC1 = 1093
    pow_tum_tc <- 0.182633; label("Tumor-size effect exponent coeff,TC1 (unitless)") # TC1model.txt THETA(6) = 0.182633; Table 1 coeff,TC1 = 0.183

    # ---------------------------------------------------------------------
    # Fixed PK sub-model constants (TC1model.txt $PK; tumor scenario STUD>=1,
    # hock injection INJ=1). Deposited values; see Suppl. Table S1.
    # ---------------------------------------------------------------------
    kon <- fixed(0.576); label("BiAb-peptide association rate constant (1/(nM*h))") # TC1model.txt KON (STUD>=1); Table 2 kon = 0.576
    koff <- fixed(0.259); label("BiAb-peptide dissociation rate constant (1/h)") # TC1model.txt KOFF (STUD>=1); Table 2 koff = 0.259
    v_injection_site <- fixed(50e-6); label("Injection-site binding reaction volume (L)") # TC1model.txt DRV (EXPERIMENT>=1) = 50*1e-6
    mtt_ln <- fixed(6.09063); label("Mean transit time, injection site to draining lymph node (h)") # TC1model.txt PLMTT = ILMTT = 6.09063
    smtt_pep <- fixed(0.249282); label("Mean absorption time of free peptide (h)") # TC1model.txt SMTTUNPEP = 0.249282
    mtt_ln_plasma <- fixed(0.0120801); label("Mean transit time, lymph node to plasma (h)") # TC1model.txt LN1CMTT = 0.0120801
    hl_depot_deg <- fixed(30.8791); label("Half-life of conjugate degradation at injection site (h)") # TC1model.txt HL_KABEL_DEPOT = 30.8791
    frac_pop <- fixed(0.567847); label("Fraction of absorbed hock dose draining to popliteal lymph node (fraction)") # TC1model.txt FRAC_POP = 0.567847
    bio_ab <- fixed(0.658415); label("BiAb subcutaneous bioavailability (fraction)") # TC1model.txt BIO_AB (STUD>0) = 0.658415
    clb_coef <- fixed(0.0224383); label("BiAb linear clearance coefficient at 20 g (mL/h)") # TC1model.txt CLB (STUD>0) = 0.0224383*(WT/20)^0.75/1000
    vcb_coef <- fixed(0.929406); label("BiAb central volume coefficient at 20 g (mL)") # TC1model.txt VCB = 0.929406*(WT/20)/1000
    vmax_ab <- fixed(0.0327985); label("BiAb Michaelis-Menten maximum elimination rate, deposited value divided by 1000 in model (nmol/h)") # TC1model.txt VMAX (STUD>0) = 0.0327985/1000
    km_biab <- fixed(0.0458258); label("BiAb Michaelis-Menten constant, deposited value divided by 1000 in model (nmol/L)") # TC1model.txt KM = 0.0458258/1000
    clp_coef <- fixed(273.389); label("Peptide clearance coefficient at 20 g (mL/h)") # TC1model.txt CLP (STUD>0) = 273.389*(WT/20)^0.75/1000
    vcp_coef <- fixed(1.27843); label("Peptide central volume coefficient at 20 g (mL)") # TC1model.txt VCP = 1.27843*(WT/20)/1000

    # ---------------------------------------------------------------------
    # Fixed APC peptide-uptake constants (TC1model.txt $PK / $DES)
    # ---------------------------------------------------------------------
    mtt_apc <- fixed(6.197); label("Mean transit time of conjugated peptide within APC (h)") # TC1model.txt MTT = 6.197 (KTR = 6/MTT)
    hl_uptake <- fixed(0.3185); label("Half-life of peptide uptake by APC (h)") # TC1model.txt HALFLIFE_K12 = 0.3185 (K12 = K34 = log(2)/HALFLIFE_K12)
    hl_apc <- fixed(20.43); label("Half-life of APC turnover (h)") # TC1model.txt HALFLIFE_DC = 20.43 (KDC = log(2)/HALFLIFE_DC)
    kd_mhc <- fixed(59.9e3); label("Peptide-MHC-I dissociation affinity for the TC-1 epitope, deposited scaled value (not stated)") # TC1model.txt KD_TC1 = 59.9E3 (pTag-HPV-16 E7; Table 2 KD,MHCI = 59.9 nM)
    koni_mhc <- fixed(1.8144e-2); label("Peptide-MHC-I association rate constant, deposited value divided by 24 in model (1/(nM*day))") # TC1model.txt KONI = (1.8144E-2)/24
    avogadro <- fixed(6.02e23); label("Avogadro number (1/mol)") # TC1model.txt AVG = 6.02E23

    # ---------------------------------------------------------------------
    # Fixed T-cell dynamics constants (CD8+; TC1model.txt $PK)
    # ---------------------------------------------------------------------
    frc_mem <- fixed(0.1); label("Fraction of effector cells differentiating to central memory (fraction)") # TC1model.txt FRC_M = 0.1
    k_turnover_naive_t_cell <- fixed(0.0029); label("Naive T-cell turnover rate, deposited value divided by 24 in model (1/day)") # TC1model.txt KNT = 0.0029/24
    k_death_cd8 <- fixed(0.022); label("CD8+ T-cell activation-linked death scale, deposited value divided by 24 in model (1/day)") # TC1model.txt KAT (CD8) = 0.022/24
    ket_mult <- fixed(2.02); label("Effector-memory death-rate multiple of KAT (unitless)") # TC1model.txt KET = 2.02*KAT
    kmt_mult <- fixed(0.2); label("Central-memory death-rate multiple of KAT (unitless)") # TC1model.txt KMT = 0.2*KAT
    kact_cd8 <- fixed(0.62754); label("CD8+ activation/proliferation/differentiation rate, deposited value divided by 24 in model (1/day)") # TC1model.txt KAPD (CD8) = 0.62754/24 (KACT = KP = KDIFF = KAPD)
    kpep50 <- fixed(11.0177e3); label("Peptide-MHC number for half-maximal T-cell effect (molecules)") # TC1model.txt KPEP50 = 11.0177*1E3
    exp_frc <- fixed(5.08485e-6); label("Peptide-specific fraction of naive lymph-node T cells (fraction)") # TC1model.txt EXP_FRC_ALL (TC-1) = 5.08485/1E6
    immune_lit <- fixed(8.5e9); label("Immune-cell density of lymph-node tissue (cells/g)") # TC1model.txt IMMUNE_LIT = 8.5E9 (Suppl. Table S4)
    wtpln <- fixed(2); label("Popliteal lymph-node weight (mg)") # Operator ruling B (2026-12-24): no measured value on disk; rounded mouse default; see vignette Errata
    wtiln <- fixed(2); label("Inguinal lymph-node weight (mg)") # Operator ruling B (2026-12-24): no measured value on disk; rounded mouse default; see vignette Errata

    # ---------------------------------------------------------------------
    # Fixed tumor-growth structural constants (TC1model.txt)
    # ---------------------------------------------------------------------
    rbase_tumor <- fixed(0.05); label("Tumor volume at cell inoculation TS0,TC1 (mm^3)") # TC1model.txt A_0(47)=A_0(48)=0.05; Table 1 TS0,TC1 = 0.05 (FIX)
    hill_grow <- fixed(20); label("Hill coefficient of exponential-to-linear growth switch (unitless)") # TC1model.txt HILLC = 20

    # ---------------------------------------------------------------------
    # Inter-animal variability (TC1model.txt $OMEGA)
    # ---------------------------------------------------------------------
    # BLOCK(3) on kG0, KG1, kd (Table 1 IAV 22%, 68%, 243%; correlations
    # -34% kG0~KG1, -86% kd~kG0, 47% kd~KG1).
    etalkgrow + etaltumor_lin_growth + etalkkill ~ c(
      0.0477312,
      -0.0502395, 0.459245,
      -0.458534, 0.778158, 5.92435
    )
    etalke0 ~ fixed(0.000625) # TC1model.txt $OMEGA 4 FIX (near-zero)
    etaltcell50 ~ fixed(0.000625) # TC1model.txt $OMEGA 5 FIX (near-zero)
    etapow_tum_tc ~ fixed(0.000625) # TC1model.txt $OMEGA 6 FIX (near-zero)

    # ---------------------------------------------------------------------
    # Residual error: additive on log-transformed tumor volume (lognormal)
    # ---------------------------------------------------------------------
    addSd_tumor_vol <- 0.356136; label("Additive residual error SD on log-transformed tumor volume (unitless)") # TC1model.txt SIGMA(1,1) = 0.126833 -> sqrt = 0.356 (Table 1 RUV_TC1,exp1&2 = 36%)
  })

  model({
    # --- individual tumor-growth parameters (per-day estimates -> per-hour) ---
    kgrow <- exp(lkgrow + etalkgrow) / 24
    tumor_lin_growth <- exp(ltumor_lin_growth + etaltumor_lin_growth) / 24
    kkill <- exp(lkkill + etalkkill) / 24
    ke0 <- exp(lke0 + etalke0) / 24
    tcell50 <- exp(ltcell50 + etaltcell50) * 1e3
    coeffTum <- pow_tum_tc + etapow_tum_tc
    wth <- (tumor_lin_growth / kgrow) # exponential-to-linear switch threshold (mm^3)

    # --- PK derived constants (hock scenario) ---
    clb <- clb_coef * (WT / 20)^0.75 / 1000
    vcb <- vcb_coef * (WT / 20) / 1000
    keb <- clb / vcb
    clp <- clp_coef * (WT / 20)^0.75 / 1000
    vcp <- vcp_coef * (WT / 20) / 1000
    kep <- clp / vcp
    kaln <- 1 / mtt_ln # BiAb/complex transit injection site -> lymph node
    kapep <- 1 / smtt_pep # free-peptide absorption to lymph node
    klnp <- 1 / mtt_ln_plasma # lymph node -> plasma
    kdeg <- log(2) / hl_depot_deg # conjugate degradation at injection site
    f11 <- frac_pop * bio_ab # BiAb fraction to popliteal depot
    f12 <- (1 - frac_pop) * bio_ab # BiAb fraction to inguinal depot
    f5 <- frac_pop # peptide fraction to popliteal depot
    f6 <- (1 - frac_pop) # peptide fraction to inguinal depot
    konDpop <- kon / (v_injection_site * f11)
    konDing <- kon / (v_injection_site * f12)
    konP <- kon / vcb
    konLpop <- kon / (wtpln * 1e-6)
    konLing <- kon / (wtiln * 1e-6)

    # --- APC derived constants ---
    ktr <- 6 / mtt_apc
    kup <- log(2) / hl_uptake # K12 = K34
    kapc <- log(2) / hl_apc # APC turnover
    kmhcOff <- kd_mhc * (koni_mhc / 24) # peptide-MHC dissociation

    # --- T-cell derived constants (CD8+) ---
    kntH <- k_turnover_naive_t_cell / 24
    katH <- k_death_cd8 / 24
    ket <- ket_mult * katH
    kmt <- kmt_mult * katH
    kapdH <- kact_cd8 / 24 # KACT = KP = KDIFF

    # --- naive T-cell baselines (operator ruling B lymph-node weights) ---
    baseTnPop <- immune_lit * wtpln * 1e-3 * exp_frc
    baseTnIng <- immune_lit * wtiln * 1e-3 * exp_frc

    # =====================================================================
    # PK sub-model
    # =====================================================================
    # Michaelis-Menten BiAb elimination from plasma (allometric).
    # vmaxAb and kmAb are the deposited pre-/1000 values (TC1model.txt
    # VMAX = 0.0327985/1000, KM = 0.0458258/1000).
    ab_plasma_total <- ab_plasma + rc_plasma + rc2_plasma
    mmScale <- ((vmax_ab / 1000) / (km_biab / 1000 + ab_plasma_total / vcb)) *
      (WT / 20)^0.75 / vcb

    # popliteal injection-site depots
    d/dt(ab_dermis_pop) <- -konDpop * 2 * ab_dermis_pop * pep_dermis_pop +
      koff * rc_dermis_pop - kaln * ab_dermis_pop
    d/dt(pep_dermis_pop) <- -konDpop * 2 * ab_dermis_pop * pep_dermis_pop -
      konDpop * rc_dermis_pop * pep_dermis_pop + koff * rc_dermis_pop +
      koff * 2 * rc2_dermis_pop - kapep * pep_dermis_pop
    d/dt(rc_dermis_pop) <- konDpop * 2 * ab_dermis_pop * pep_dermis_pop -
      koff * rc_dermis_pop - konDpop * rc_dermis_pop * pep_dermis_pop +
      koff * 2 * rc2_dermis_pop - kaln * rc_dermis_pop - kdeg * rc_dermis_pop
    d/dt(rc2_dermis_pop) <- konDpop * rc_dermis_pop * pep_dermis_pop -
      koff * 2 * rc2_dermis_pop - kaln * rc2_dermis_pop - kdeg * rc2_dermis_pop

    # inguinal injection-site depots
    d/dt(ab_dermis_ing) <- -konDing * 2 * ab_dermis_ing * pep_dermis_ing +
      koff * rc_dermis_ing - kaln * ab_dermis_ing
    d/dt(pep_dermis_ing) <- -konDing * 2 * ab_dermis_ing * pep_dermis_ing -
      konDing * rc_dermis_ing * pep_dermis_ing + koff * rc_dermis_ing +
      koff * 2 * rc2_dermis_ing - kapep * pep_dermis_ing
    d/dt(rc_dermis_ing) <- konDing * 2 * ab_dermis_ing * pep_dermis_ing -
      koff * rc_dermis_ing - konDing * rc_dermis_ing * pep_dermis_ing +
      koff * 2 * rc2_dermis_ing - kaln * rc_dermis_ing - kdeg * rc_dermis_ing
    d/dt(rc2_dermis_ing) <- konDing * rc_dermis_ing * pep_dermis_ing -
      koff * 2 * rc2_dermis_ing - kaln * rc2_dermis_ing - kdeg * rc2_dermis_ing

    # plasma (central)
    d/dt(ab_plasma) <- -konP * 2 * ab_plasma * pep_plasma + koff * rc_plasma +
      klnp * ab_popln + klnp * ab_ingln - keb * ab_plasma - mmScale * ab_plasma
    d/dt(pep_plasma) <- -konP * 2 * ab_plasma * pep_plasma -
      konP * rc_plasma * pep_plasma + koff * rc_plasma + koff * 2 * rc2_plasma +
      klnp * pep_popln + klnp * pep_ingln - kep * pep_plasma
    d/dt(rc_plasma) <- konP * 2 * ab_plasma * pep_plasma - koff * rc_plasma -
      konP * rc_plasma * pep_plasma + koff * 2 * rc2_plasma +
      klnp * rc_popln + klnp * rc_ingln - keb * rc_plasma - mmScale * rc_plasma
    d/dt(rc2_plasma) <- konP * rc_plasma * pep_plasma - koff * 2 * rc2_plasma +
      klnp * rc2_popln + klnp * rc2_ingln - keb * rc2_plasma - mmScale * rc2_plasma

    # popliteal lymph node
    d/dt(ab_popln) <- -konLpop * 2 * ab_popln * pep_popln + koff * rc_popln +
      kaln * ab_dermis_pop - klnp * ab_popln
    d/dt(pep_popln) <- -konLpop * 2 * ab_popln * pep_popln -
      konLpop * rc_popln * pep_popln + koff * rc_popln + koff * 2 * rc2_popln +
      kapep * pep_dermis_pop - klnp * pep_popln
    d/dt(rc_popln) <- konLpop * 2 * ab_popln * pep_popln - koff * rc_popln -
      konLpop * rc_popln * pep_popln + koff * 2 * rc2_popln +
      kaln * rc_dermis_pop - klnp * rc_popln
    d/dt(rc2_popln) <- konLpop * rc_popln * pep_popln - koff * 2 * rc2_popln +
      kaln * rc2_dermis_pop - klnp * rc2_popln

    # inguinal lymph node
    d/dt(ab_ingln) <- -konLing * 2 * ab_ingln * pep_ingln + koff * rc_ingln +
      kaln * ab_dermis_ing - klnp * ab_ingln
    d/dt(pep_ingln) <- -konLing * 2 * ab_ingln * pep_ingln -
      konLing * rc_ingln * pep_ingln + koff * rc_ingln + koff * 2 * rc2_ingln +
      kapep * pep_dermis_ing - klnp * pep_ingln
    d/dt(rc_ingln) <- konLing * 2 * ab_ingln * pep_ingln - koff * rc_ingln -
      konLing * rc_ingln * pep_ingln + koff * 2 * rc2_ingln +
      kaln * rc_dermis_ing - klnp * rc_ingln
    d/dt(rc2_ingln) <- konLing * rc_ingln * pep_ingln - koff * 2 * rc2_ingln +
      kaln * rc2_dermis_ing - klnp * rc2_ingln

    # =====================================================================
    # APC peptide-uptake sub-model (popliteal): 6-transit conjugate chain +
    # direct free-peptide uptake, converging on presented peptide-MHC
    # =====================================================================
    d/dt(apc_pop1) <- kup * (rc_popln + 2 * rc2_popln) - ktr * apc_pop1 - kapc * apc_pop1
    d/dt(apc_pop2) <- ktr * apc_pop1 - ktr * apc_pop2 - kapc * apc_pop2
    d/dt(apc_pop3) <- ktr * apc_pop2 - ktr * apc_pop3 - kapc * apc_pop3
    d/dt(apc_pop4) <- ktr * apc_pop3 - ktr * apc_pop4 - kapc * apc_pop4
    d/dt(apc_pop5) <- ktr * apc_pop4 - ktr * apc_pop5 - kapc * apc_pop5
    d/dt(apc_pop6) <- ktr * apc_pop5 - ktr * apc_pop6 - kapc * apc_pop6
    d/dt(apc_pop_unbound) <- kup * pep_popln - kup * apc_pop_unbound - kapc * apc_pop_unbound
    d/dt(apc_pop_mhc) <- ktr * apc_pop6 + kup * apc_pop_unbound -
      kapc * apc_pop_mhc - kmhcOff * apc_pop_mhc
    pepnoPop <- apc_pop_mhc * avogadro * 1e-9

    # APC peptide-uptake (inguinal)
    d/dt(apc_ing1) <- kup * (rc_ingln + 2 * rc2_ingln) - ktr * apc_ing1 - kapc * apc_ing1
    d/dt(apc_ing2) <- ktr * apc_ing1 - ktr * apc_ing2 - kapc * apc_ing2
    d/dt(apc_ing3) <- ktr * apc_ing2 - ktr * apc_ing3 - kapc * apc_ing3
    d/dt(apc_ing4) <- ktr * apc_ing3 - ktr * apc_ing4 - kapc * apc_ing4
    d/dt(apc_ing5) <- ktr * apc_ing4 - ktr * apc_ing5 - kapc * apc_ing5
    d/dt(apc_ing6) <- ktr * apc_ing5 - ktr * apc_ing6 - kapc * apc_ing6
    d/dt(apc_ing_unbound) <- kup * pep_ingln - kup * apc_ing_unbound - kapc * apc_ing_unbound
    d/dt(apc_ing_mhc) <- ktr * apc_ing6 + kup * apc_ing_unbound -
      kapc * apc_ing_mhc - kmhcOff * apc_ing_mhc
    pepnoIng <- apc_ing_mhc * avogadro * 1e-9

    # =====================================================================
    # T-cell dynamics sub-model (CD8+); naive -> effector memory -> central
    # memory, driven by the peptide-MHC saturation function
    # =====================================================================
    fpepPop <- pepnoPop / (kpep50 + pepnoPop)
    d/dt(ntc_pop) <- kntH * baseTnPop - kntH * ntc_pop - kapdH * fpepPop * ntc_pop
    d/dt(tem_pop) <- kapdH * fpepPop * ntc_pop + kapdH * fpepPop * tem_pop -
      kapdH * (1 - fpepPop) * tem_pop * frc_mem + kapdH * fpepPop * cm_pop -
      ket * tem_pop
    d/dt(cm_pop) <- kapdH * fpepPop * cm_pop +
      kapdH * (1 - fpepPop) * tem_pop * frc_mem - kapdH * fpepPop * cm_pop -
      kmt * cm_pop

    fpepIng <- pepnoIng / (kpep50 + pepnoIng)
    d/dt(ntc_ing) <- kntH * baseTnIng - kntH * ntc_ing - kapdH * fpepIng * ntc_ing
    d/dt(tem_ing) <- kapdH * fpepIng * ntc_ing + kapdH * fpepIng * tem_ing -
      kapdH * (1 - fpepIng) * tem_ing * frc_mem + kapdH * fpepIng * cm_ing -
      ket * tem_ing
    d/dt(cm_ing) <- kapdH * fpepIng * cm_ing +
      kapdH * (1 - fpepIng) * tem_ing * frc_mem - kapdH * fpepIng * cm_ing -
      kmt * cm_ing

    ntc_pop(0) <- baseTnPop
    ntc_ing(0) <- baseTnIng

    # =====================================================================
    # TC-1 tumor-growth sub-model (exponential-linear with effector-T-cell
    # Emax shrinkage); vehicle reference tracked in parallel
    # =====================================================================
    tv <- (tumor < 1e-6) * 1e-6 + (tumor >= 1e-6) * tumor
    tvVeh <- (tumorVeh < 1e-6) * 1e-6 + (tumorVeh >= 1e-6) * tumorVeh
    tumTc <- (tv / rbase_tumor)^coeffTum
    growthShift <- tv^hill_grow / (wth^hill_grow + tv^hill_grow)
    growthShiftVeh <- tvVeh^hill_grow / (wth^hill_grow + tvVeh^hill_grow)
    etcells_total <- tem_pop + tem_ing
    tumEff <- kkill * temDelay / (tcell50 + temDelay)

    d/dt(temDelay) <- ke0 * (etcells_total - temDelay * tumTc)
    d/dt(tumor) <- kgrow * tumor * (1 - growthShift) + tumor_lin_growth * growthShift -
      tumEff * tumor
    d/dt(tumorVeh) <- kgrow * tumorVeh * (1 - growthShiftVeh) + tumor_lin_growth * growthShiftVeh

    tumor(0) <- rbase_tumor
    tumorVeh(0) <- rbase_tumor

    # --- bioavailability of the hock injection depots ---
    f(ab_dermis_pop) <- f11
    f(ab_dermis_ing) <- f12
    f(pep_dermis_pop) <- f5
    f(pep_dermis_ing) <- f6

    # --- observation: tumor volume, additive error on log scale ---
    tumor_vol <- tumor
    tumor_vol ~ lnorm(addSd_tumor_vol)
  })
}
