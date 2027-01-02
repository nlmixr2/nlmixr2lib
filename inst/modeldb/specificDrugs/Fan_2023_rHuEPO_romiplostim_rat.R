Fan_2023_rHuEPO_romiplostim_rat <- function() {
  description <- paste(
    "QSP. Preclinical (rat, Sprague-Dawley).",
    "Mechanism-based PK/PD model of recombinant human erythropoietin (rHuEPO)",
    "plus romiplostim combination therapy for carboplatin-induced anemia and",
    "thrombocytopenia (CIAT). Three fixed drug PK layers drive one shared",
    "catenary-lifespan hematopoiesis model: carboplatin (three-compartment IV),",
    "rHuEPO (two-compartment IV) and romiplostim (one-compartment with",
    "first-order subcutaneous absorption). A hematopoietic stem and progenitor",
    "cell pool (prol) commits down the erythroid lineage",
    "(BFU-E -> CFU-E -> normoblast -> reticulocyte -> mature RBC) and the",
    "megakaryocytic lineage (10 MK-precursor aging compartments -> 10 platelet",
    "aging compartments). Carboplatin, through an effect compartment, linearly",
    "suppresses HSPC production and MK, rHuEPO drives commitment toward the",
    "erythroid lineage with a saturable Emax, romiplostim linearly stimulates",
    "both HSPC production and MK commitment, and a linear platelet feedback",
    "closes the loop. Three simultaneous outputs: RBC count, hemoglobin and",
    "platelet count. Fitted by naive pooled data in NONMEM 7.5 (FOCEI), so the",
    "model carries NO between-subject variability.",
    sep = " "
  )
  reference <- paste(
    "Fan X, Krzyzanski W, Wong RSM, Liu D, Yan X. Novel Combination of",
    "Erythropoietin and Romiplostim to Treat Chemotherapy-Induced Anemia and",
    "Thrombocytopenia via Pharmacodynamic Interaction on Hematopoietic Stem and",
    "Progenitor Cells. ACS Pharmacol Transl Sci. 2023;6(12):1884-1897.",
    "doi:10.1021/acsptsci.3c00194",
    sep = " "
  )
  vignette <- "Fan_2023_rHuEPO_romiplostim"

  # Three drugs, three concentration units. Cell states are carried in
  # 10^12 cells/L (the unit of the two estimated baselines RBC0 and PLT0).
  # Doses are per kg body weight: Table S1 prints the volumes and clearances
  # in mL and mL/h, but only per-kg doses reproduce the observed peaks of
  # Figure 4 (rHuEPO 100 IU/kg -> ~2250 mIU/mL at 5 min = 100000 / 44.38;
  # romiplostim 30 ug/kg -> ~27 ng/mL at 16 h), so they act per kg.
  units <- list(
    time = "h",
    dosing = "mIU/kg",
    concentration = "mIU/mL",
    dosing_carboplatin = "ug/kg",
    concentration_carboplatin = "ug/mL",
    dosing_romiplostim = "ng/kg",
    concentration_romiplostim = "ng/mL",
    red_blood_cells = "1e12 cells/L",
    platelets = "1e12 cells/L",
    hemoglobin = "g/dL"
  )
  dosing <- c("central_epo", "central_carb", "depot_rom")

  # Compartment names. `prol` (Friberg proliferating-cell pool, here the HSPCs)
  # and `effect` (carboplatin effect-site) are canonical. The erythroid-lineage
  # states, the mature-RBC pool, the two aging chains and the per-drug PK
  # compartments mirror the sibling Cao 2025 / Zhang 2025 rat-hematopoiesis
  # extractions and are declared paper-specific pending the maintainers'
  # ratification of a canonical hematopoiesis family.
  paper_specific_compartments <- c(
    "central_epo",
    "peripheral1_epo",
    "central_carb",
    "peripheral1_carb",
    "peripheral2_carb",
    "depot_rom",
    "central_rom",
    "bfue",
    "cfue",
    "nor",
    "ret"
  )
  paper_specific_parameters <- c(
    "lyield_mk_plt",
    "lkcp1_carb",
    "lkcp2_carb",
    "lkpc1_carb",
    "lkpc2_carb",
    "lmch",
    "lk_prol_bfue",
    "n_doublings_bfue_cfue",
    "n_doublings_cfue_normoblast"
  )

  paper_specific_compartment_pattern <- "^(mk|plt)[0-9]+$"

  compartmentData <- list(
    central_epo = list(analyte = "rHuEPO", units = "mIU/kg", specimen = "serum", verified = TRUE),
    peripheral1_epo = list(analyte = "rHuEPO", units = "mIU/kg", specimen = "tissue", verified = TRUE),
    central_carb = list(analyte = "carboplatin", units = "ug/kg", specimen = "serum", verified = TRUE),
    peripheral1_carb = list(analyte = "carboplatin", units = "ug/kg", specimen = "tissue", verified = TRUE),
    peripheral2_carb = list(analyte = "carboplatin", units = "ug/kg", specimen = "tissue", verified = TRUE),
    depot_rom = list(analyte = "romiplostim", units = "ng/kg", specimen = "administration site", verified = TRUE),
    central_rom = list(analyte = "romiplostim", units = "ng/kg", specimen = "serum", verified = TRUE),
    effect = list(analyte = "carboplatin effect-site", units = "ug/mL", specimen = "tissue", verified = TRUE),
    prol = list(
      analyte = "hematopoietic stem and progenitor cells",
      units = "1e12 cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    bfue = list(
      analyte = "burst-forming unit-erythroid cells",
      units = "1e12 cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    cfue = list(
      analyte = "colony-forming unit-erythroid cells",
      units = "1e12 cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    nor = list(analyte = "normoblasts", units = "1e12 cells/L", specimen = "tissue", verified = TRUE),
    ret = list(analyte = "reticulocytes", units = "1e12 cells/L", specimen = "blood cell", verified = TRUE),
    erythrocytes = list(
      analyte = "mature red blood cells",
      units = "1e12 cells/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    mk1 = list(analyte = "megakaryocyte precursor cells", units = "1e12 cells/L", specimen = "tissue", verified = TRUE),
    mk2 = list(analyte = "megakaryocyte precursor cells", units = "1e12 cells/L", specimen = "tissue", verified = TRUE),
    mk3 = list(analyte = "megakaryocyte precursor cells", units = "1e12 cells/L", specimen = "tissue", verified = TRUE),
    mk4 = list(analyte = "megakaryocyte precursor cells", units = "1e12 cells/L", specimen = "tissue", verified = TRUE),
    mk5 = list(analyte = "megakaryocyte precursor cells", units = "1e12 cells/L", specimen = "tissue", verified = TRUE),
    mk6 = list(analyte = "megakaryocyte precursor cells", units = "1e12 cells/L", specimen = "tissue", verified = TRUE),
    mk7 = list(analyte = "megakaryocyte precursor cells", units = "1e12 cells/L", specimen = "tissue", verified = TRUE),
    mk8 = list(analyte = "megakaryocyte precursor cells", units = "1e12 cells/L", specimen = "tissue", verified = TRUE),
    mk9 = list(analyte = "megakaryocyte precursor cells", units = "1e12 cells/L", specimen = "tissue", verified = TRUE),
    mk10 = list(
      analyte = "megakaryocyte precursor cells",
      units = "1e12 cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    plt1 = list(analyte = "platelets", units = "1e12 cells/L", specimen = "blood cell", verified = TRUE),
    plt2 = list(analyte = "platelets", units = "1e12 cells/L", specimen = "blood cell", verified = TRUE),
    plt3 = list(analyte = "platelets", units = "1e12 cells/L", specimen = "blood cell", verified = TRUE),
    plt4 = list(analyte = "platelets", units = "1e12 cells/L", specimen = "blood cell", verified = TRUE),
    plt5 = list(analyte = "platelets", units = "1e12 cells/L", specimen = "blood cell", verified = TRUE),
    plt6 = list(analyte = "platelets", units = "1e12 cells/L", specimen = "blood cell", verified = TRUE),
    plt7 = list(analyte = "platelets", units = "1e12 cells/L", specimen = "blood cell", verified = TRUE),
    plt8 = list(analyte = "platelets", units = "1e12 cells/L", specimen = "blood cell", verified = TRUE),
    plt9 = list(analyte = "platelets", units = "1e12 cells/L", specimen = "blood cell", verified = TRUE),
    plt10 = list(analyte = "platelets", units = "1e12 cells/L", specimen = "blood cell", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 54,
    n_studies = 1,
    sex_female_pct = 100,
    weight_range = "160-200 g at acquisition (Methods, Animal Model)",
    disease_state = paste(
      "Orthotopic LA-7 mammary tumor plus carboplatin-induced anemia and",
      "thrombocytopenia (CIAT); a single carboplatin 60 mg/kg IV dose 4 days",
      "post tumor-cell injection induced the myelosuppression",
      sep = " "
    ),
    dose_range = paste(
      "Nine groups (n = 6 each): tumor control, carboplatin control, rHuEPO",
      "monotherapy 100, 450 or 1350 IU/kg IV thrice-weekly for 2 weeks,",
      "romiplostim monotherapy 30 ug/kg SC once-weekly for 2 weeks, and the",
      "three rHuEPO + romiplostim combinations; rHuEPO and romiplostim dosing",
      "started on study day 8 (4 days post carboplatin)",
      sep = " "
    ),
    regions = "Hong Kong SAR, China (Chinese University of Hong Kong)",
    notes = paste(
      "Naive pooled-data analysis in NONMEM 7.5 (FOCEI, ADVAN14): all individual",
      "data were treated as one individual, so the model carries no",
      "between-subject variability and is a typical-value mechanism model. The",
      "carboplatin, rHuEPO and romiplostim PK parameters were estimated first",
      "(Supporting Information Table S1) and then fixed while the PD model was",
      "fitted. rHuEPO and romiplostim showed no PK interaction, so the",
      "combination effect is purely pharmacodynamic. Because only apparent",
      "romiplostim clearance and volume are identifiable (no IV data), its",
      "bioavailability is folded into V7/CLR and set to 1 here.",
      sep = " "
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # Carboplatin PK -- three-compartment IV (Fan 2023 Supporting
    # Information Table S1, eqs 1-3). Fixed before the PD fit.
    # ---------------------------------------------------------------------
    lkel_carb <- fixed(log(2.504))   ; label("Elimination rate constant of carboplatin, Kel(CAR) (1/h)")              # Table S1, fixed (RSE 4.907%)
    lvc_carb <- fixed(log(158.8))    ; label("Central volume of carboplatin, VCar (mL/kg)")                              # Table S1 (printed without /kg; acts per kg, see units), fixed (RSE 3.879%)
    lkcp1_carb <- fixed(log(0.06625)); label("Carboplatin central-to-peripheral-1 rate constant, KCP1(CAR) (1/h)")    # Table S1, fixed (RSE 95.59%)
    lkpc1_carb <- fixed(log(0.5182)) ; label("Carboplatin peripheral-1-to-central rate constant, KPC1(CAR) (1/h)")    # Table S1, fixed (RSE 70.8%)
    lkcp2_carb <- fixed(log(3.556))  ; label("Carboplatin central-to-peripheral-2 rate constant, KCP2(CAR) (1/h)")    # Table S1, fixed (RSE 1.683%)
    lkpc2_carb <- fixed(log(4.059))  ; label("Carboplatin peripheral-2-to-central rate constant, KPC2(CAR) (1/h)")    # Table S1, fixed; last 'KPC1(CAR)' row is a typo for KPC2 (RSE 0.9145%)

    # ---------------------------------------------------------------------
    # rHuEPO PK -- two-compartment IV (Table S1, eqs 4-5, 8). Fixed.
    # ---------------------------------------------------------------------
    lcl_epo <- fixed(log(9.696))     ; label("Clearance of rHuEPO, CLE (mL/h/kg)")                                       # Table S1 (printed without /kg; acts per kg, see units), fixed (RSE 1.644%)
    lq_epo <- fixed(log(2.959))      ; label("Tissue distribution clearance of rHuEPO, QE (mL/h/kg)")                    # Table S1 (printed without /kg; acts per kg, see units), fixed (RSE 1.275%)
    lvc_epo <- fixed(log(44.38))     ; label("Central volume of rHuEPO, V4 (mL/kg)")                                     # Table S1 (printed without /kg; acts per kg, see units), fixed (RSE 1.275%)
    lvp_epo <- fixed(log(11.97))     ; label("Peripheral volume of rHuEPO, V5 (mL/kg)")                                  # Table S1 (printed without /kg; acts per kg, see units), fixed (RSE 3.596%)

    # ---------------------------------------------------------------------
    # Romiplostim PK -- one-compartment with SC absorption (Table S1,
    # eqs 6-7). Apparent (no IV data); fixed.
    # ---------------------------------------------------------------------
    lcl_rom <- fixed(log(29.28))     ; label("Apparent clearance of romiplostim, CLR (mL/h/kg)")                         # Table S1 (printed without /kg; acts per kg, see units), fixed (RSE 2.235%)
    lvc_rom <- fixed(log(634.9))     ; label("Apparent central volume of romiplostim, V7 (mL/kg)")                       # Table S1 (printed without /kg; acts per kg, see units), fixed (RSE 2.95%)
    lka_rom <- fixed(log(0.1874))    ; label("Absorption rate constant of romiplostim, Ka (1/h)")                     # Table S1, fixed (RSE 19.14%)

    # ---------------------------------------------------------------------
    # Hematopoietic lifespan parameters -- Fan 2023 Table 1 (estimated)
    # ---------------------------------------------------------------------
    lt_ret <- log(35.13)     ; label("Mean residence time for reticulocytes, T_RET (h)")                 # Table 1 (RSE 9.669%)
    lmtt_rbc <- log(297.3)     ; label("Mean residence time for mature RBCs, T_RBC (h)")                    # Table 1 (RSE 13.72%)
    lrbase_RBC <- log(6.343) ; label("Baseline RBC count, RBC0 (10^12 cells/L)")                          # Table 1 (RSE 1.308%)
    lmtt_megakaryocyte_precursor <- log(106)        ; label("Mean lifespan of megakaryocyte precursor cells, T_MP (h)")          # Table 1 (RSE 6.087%)
    lt_plt <- log(139.8)     ; label("Mean lifespan of platelets, T_PLT (h)")                             # Table 1 (RSE 5.423%)
    lrbase_PLT <- log(1.009) ; label("Baseline platelet count, PLT0 (10^12 cells/L)")                     # Table 1 (RSE 2.064%)
    lk_prol_bfue <- log(52.94e-4)     ; label("First-order rate constant of HSPC differentiation into BFU-E, KE (1/h)") # Table 1, 52.94 x 10^-4 /h (RSE 16.02%)
    lmch <- log(21.75)       ; label("Mean corpuscular hemoglobin, MCH (pg/cell)")                        # Table 1 (RSE 0.9106%)

    # ---------------------------------------------------------------------
    # Drug effects on hematopoiesis -- Fan 2023 Table 1 (estimated)
    # ---------------------------------------------------------------------
    lslope_kill_carboplatin <- log(0.06174)    ; label("Slope of carboplatin effect-site for linear inhibition, kill (mL/ug)") # Table 1 (RSE 22.8%)
    lke0 <- log(0.01669)     ; label("Carboplatin effect-compartment equilibration rate constant, Ke0 (1/h)") # Table 1 (RSE 20.05%)
    lsmax_rom1 <- log(0.07491); label("Slope of romiplostim concentration on HSPC production, SmaxRM1 (mL/ng)") # Table 1 (RSE 10.7%)
    lsmax_rom2 <- log(0.08929); label("Slope of romiplostim concentration on HSPC-to-MK differentiation, SmaxRM2 (mL/ng)") # Table 1 (RSE 15.88%)
    lsmax_plt1 <- log(1.963) ; label("Slope of platelet feedback on HSPC production, SmaxPLT1 (L/10^12 cells)") # Table 1 (RSE 16.24%)
    lsmax_plt2 <- log(2.768) ; label("Slope of platelet feedback on HSPC-to-MK differentiation, SmaxPLT2 (L/10^12 cells)") # Table 1 (RSE 15.95%)
    lsmax_epo <- log(2.784)  ; label("Maximal stimulus of rHuEPO on HSPC-to-BFU-E differentiation, SmaxEPO (fraction)") # Table 1 (RSE 19.78%)
    lsc50_epo <- log(66.08)  ; label("rHuEPO concentration giving half-maximal effect, SC50EPO (mIU/mL)") # Table 1 (RSE 40.56%)

    # ---------------------------------------------------------------------
    # Fixed structural constants
    # ---------------------------------------------------------------------
    # Platelets shed per megakaryocyte; fixed at 4000 from Krzyzanski 2013
    # (Pharm Res 30:655-669, reference 32).
    lyield_mk_plt <- fixed(log(4000))  ; label("Platelets produced per megakaryocyte, CF (unitless)")               # Methods, PD Model; fixed from ref 32 (platelets/cell)

    # Erythroid amplification exponents: 2^MCFU CFU-E are generated per BFU-E
    # and 2^MNOR normoblasts per CFU-E (Methods, PD Model, eqs 15-16; from
    # Perez-Ruixo 2009, reference 30). Fan 2023 prints neither MCFU nor MNOR
    # and ships no secondary-parameter table, but Figure 7C pins them: the
    # baseline equations give HSPC0 = RET0 / (2^MNOR * 2^MCFU * T_RET * KE) and
    # BFUE0 = RET0 / (2^MNOR * 2^MCFU). With RET0 = RBC0*T_RET/(T_RBC+T_RET) =
    # 0.670e12/L, MCFU = MNOR = 5 reproduces HSPC0 = 3.52e9/L and
    # BFUE0 = 0.65e9/L (= 6.5 on Figure 7C's x10^8 axis) and the MK baseline
    # 1.9e7/L -- all three hidden-pool baselines in Figure 7C. No other integer
    # pair matches. These exponents do not affect the fitted outputs (RBC, HGB,
    # PLT), whose fractional dynamics are independent of the amplification
    # (they cancel against RET0's anchoring to the measured RBC0); see the
    # vignette "Assumptions and deviations" section.
    n_doublings_bfue_cfue <- fixed(5)         ; label("log2 of the number of CFU-E generated per BFU-E, MCFU (unitless)")   # Determined from Figure 7C (see comment); fixed
    n_doublings_cfue_normoblast <- fixed(5)         ; label("log2 of the number of normoblasts generated per CFU-E, MNOR (unitless)") # Determined from Figure 7C (see comment); fixed

    # ---------------------------------------------------------------------
    # Residual error -- Fan 2023 Table 1. Read on the SD / CV scale (see the
    # vignette Errata). RBC and HGB were retained as additive only, platelets
    # as combined proportional + additive.
    # ---------------------------------------------------------------------
    propSd_PLT <- 0.1657     ; label("Proportional residual error for platelets (fraction)")              # Table 1, sigma_PLT1 (RSE 5.238%)
    addSd_PLT <- 0.1103      ; label("Additive residual error for platelets (10^12 cells/L)")             # Table 1, sigma_PLT2 (RSE 5.558%)
    addSd_RBC <- 0.5616      ; label("Additive residual error for RBC (10^12 cells/L)")                   # Table 1, sigma_RBC (RSE 5.208%)
    addSd_HGB <- 1.177       ; label("Additive residual error for hemoglobin (g/dL)")                     # Table 1, sigma_HGB (RSE 6.137%)
  })

  model({
    # -------------------------------------------------------------------
    # Structural constants
    # -------------------------------------------------------------------
    # Both aging chains use n = 10 compartments (Methods, PD Model: MKn and
    # PLTn, n = 10). Structural, so hard-coded.
    nchain <- 10

    # -------------------------------------------------------------------
    # Carboplatin PK micro-constants (eqs 1-3)
    # -------------------------------------------------------------------
    kel_carb <- exp(lkel_carb)
    vc_carb <- exp(lvc_carb)
    kcp1_carb <- exp(lkcp1_carb)
    kpc1_carb <- exp(lkpc1_carb)
    kcp2_carb <- exp(lkcp2_carb)
    kpc2_carb <- exp(lkpc2_carb)

    # rHuEPO PK micro-constants (eqs 4-5, 8)
    cl_epo <- exp(lcl_epo)
    q_epo <- exp(lq_epo)
    vc_epo <- exp(lvc_epo)
    vp_epo <- exp(lvp_epo)
    kel_epo <- cl_epo / vc_epo
    kcp_epo <- q_epo / vc_epo
    kpc_epo <- q_epo / vp_epo

    # Romiplostim PK micro-constants (eqs 6-7)
    cl_rom <- exp(lcl_rom)
    vc_rom <- exp(lvc_rom)
    ka_rom <- exp(lka_rom)

    # -------------------------------------------------------------------
    # PD parameters
    # -------------------------------------------------------------------
    t_ret <- exp(lt_ret)
    mtt_rbc <- exp(lmtt_rbc)
    rbase_RBC <- exp(lrbase_RBC)
    mtt_megakaryocyte_precursor <- exp(lmtt_megakaryocyte_precursor)
    t_plt <- exp(lt_plt)
    rbase_PLT <- exp(lrbase_PLT)
    k_prol_bfue <- exp(lk_prol_bfue)
    mch <- exp(lmch)
    slope_kill_carboplatin <- exp(lslope_kill_carboplatin)
    ke0 <- exp(lke0)
    smax_rom1 <- exp(lsmax_rom1)
    smax_rom2 <- exp(lsmax_rom2)
    smax_plt1 <- exp(lsmax_plt1)
    smax_plt2 <- exp(lsmax_plt2)
    smax_epo <- exp(lsmax_epo)
    sc50_epo <- exp(lsc50_epo)
    yield_mk_plt <- exp(lyield_mk_plt)

    # T_EP1 = T_EP2 = T_EP3 = T_EP, and T_EP was assumed equal to T_RET to
    # reduce the number of parameters (Methods, PD Model).
    t_ep <- t_ret

    # -------------------------------------------------------------------
    # Baseline (secondary) parameters -- eqs 26-33
    # -------------------------------------------------------------------
    # The measured RBC count is the sum of the reticulocyte and mature-RBC
    # pools (eq 19, RBC = MRBC + RET), and eq 26 makes RET0 = MRBC0*T_RET/T_RBC.
    # Together these split the estimated RBC0 so the erythroid chain is in exact
    # flux balance at time zero.
    ret0 <- rbase_RBC * t_ret / (mtt_rbc + t_ret)
    mrbc0 <- rbase_RBC * mtt_rbc / (mtt_rbc + t_ret)
    nor0 <- ret0 * t_ep / t_ret
    cfue0 <- ret0 * t_ep / (t_ret * 2^n_doublings_cfue_normoblast)
    bfue0 <- ret0 * t_ep / (t_ret * 2^n_doublings_cfue_normoblast * 2^n_doublings_bfue_cfue)
    hspc0 <- bfue0 / (t_ep * k_prol_bfue)

    # HSPC-to-MK differentiation rate, back-calculated from the platelet
    # baseline (eq 33), so the MK/platelet chain is in exact steady state at
    # time zero.
    km <- rbase_PLT / (yield_mk_plt * t_plt * hspc0)
    # Zero-order HSPC production rate (eq 32) at the healthy steady state.
    kin1 <- hspc0 * (km + k_prol_bfue)
    # Per-compartment MK precursor baseline (eq 31).
    mk0 <- mtt_megakaryocyte_precursor * rbase_PLT / (yield_mk_plt * t_plt * nchain)

    # -------------------------------------------------------------------
    # Drug concentrations and drivers
    # -------------------------------------------------------------------
    Cc_epo <- central_epo / vc_epo
    Cc_carb <- central_carb / vc_carb
    Cc_rom <- central_rom / vc_rom

    # Platelet feedback is driven by the drop from baseline, dPLT = PLT0 - PLT
    # (Methods, PD Model). PLT is the total across the 10 platelet compartments.
    plt_total <- plt1 + plt2 + plt3 + plt4 + plt5 + plt6 + plt7 + plt8 + plt9 + plt10
    dplt <- rbase_PLT - plt_total

    # rHuEPO saturable stimulus of HSPC-to-BFU-E differentiation (eqs 10, 14).
    epo_stim <- 1 + smax_epo * Cc_epo / (sc50_epo + Cc_epo)
    # Romiplostim + platelet-feedback stimulus of HSPC-to-MK (eqs 10, 21).
    # Eqs 10 and 21 print this factor unclamped, but during the platelet
    # rebound (dPLT < 0) it turns negative, MK production becomes negative and
    # platelets diverge below zero. The same non-negativity floor that eq 12
    # applies to TOTAL is applied here.
    mk_stim <- 1 + smax_rom2 * Cc_rom + smax_plt2 * dplt
    mk_stim_c <- max(mk_stim, 0)
    # HSPC production modulation: carboplatin inhibition, romiplostim and
    # platelet-feedback stimulation, clamped non-negative (eqs 11-12).
    total <- 1 - slope_kill_carboplatin * effect + smax_rom1 * Cc_rom + smax_plt1 * dplt
    stim_c_total <- max(total, 0)

    # -------------------------------------------------------------------
    # Carboplatin PK (eqs 1-3)
    # -------------------------------------------------------------------
    d/dt(central_carb) <- -(kel_carb + kcp1_carb + kcp2_carb) * central_carb +
      kpc1_carb * peripheral1_carb + kpc2_carb * peripheral2_carb
    d/dt(peripheral1_carb) <- kcp1_carb * central_carb - kpc1_carb * peripheral1_carb
    d/dt(peripheral2_carb) <- kcp2_carb * central_carb - kpc2_carb * peripheral2_carb

    # Carboplatin effect compartment (eq 13)
    d/dt(effect) <- ke0 * (Cc_carb - effect)

    # -------------------------------------------------------------------
    # rHuEPO PK (eqs 4-5)
    # -------------------------------------------------------------------
    d/dt(central_epo) <- -(kcp_epo + kel_epo) * central_epo + kpc_epo * peripheral1_epo
    d/dt(peripheral1_epo) <- kcp_epo * central_epo - kpc_epo * peripheral1_epo

    # -------------------------------------------------------------------
    # Romiplostim PK (eqs 6-7)
    # -------------------------------------------------------------------
    d/dt(depot_rom) <- -ka_rom * depot_rom
    d/dt(central_rom) <- ka_rom * depot_rom - (cl_rom / vc_rom) * central_rom

    # -------------------------------------------------------------------
    # HSPC pool and erythroid lineage (eqs 10, 14-18)
    # -------------------------------------------------------------------
    d/dt(prol) <- kin1 * stim_c_total - k_prol_bfue * epo_stim * prol - km * mk_stim_c * prol
    d/dt(bfue) <- k_prol_bfue * epo_stim * prol - bfue / t_ep
    d/dt(cfue) <- 2^n_doublings_bfue_cfue * bfue / t_ep - cfue / t_ep
    d/dt(nor) <- 2^n_doublings_cfue_normoblast * cfue / t_ep - nor / t_ep
    d/dt(ret) <- nor / t_ep - ret / t_ret
    d/dt(erythrocytes) <- ret / t_ret - erythrocytes / mtt_rbc

    # -------------------------------------------------------------------
    # Megakaryocytic precursor aging chain, n = 10 (eqs 21-22). Carboplatin
    # induces MK apoptosis at rate kill*effect on every MK compartment.
    # The Methods text also has carboplatin inhibit HSPC differentiation into
    # BFU-E and MK, but eqs 14-18 and 21 carry no such term; the printed
    # equations are followed.
    # -------------------------------------------------------------------
    d/dt(mk1) <- km * mk_stim_c * prol - (nchain / mtt_megakaryocyte_precursor) * mk1 - slope_kill_carboplatin * effect * mk1
    d/dt(mk2) <- (nchain / mtt_megakaryocyte_precursor) * (mk1 - mk2) - slope_kill_carboplatin * effect * mk2
    d/dt(mk3) <- (nchain / mtt_megakaryocyte_precursor) * (mk2 - mk3) - slope_kill_carboplatin * effect * mk3
    d/dt(mk4) <- (nchain / mtt_megakaryocyte_precursor) * (mk3 - mk4) - slope_kill_carboplatin * effect * mk4
    d/dt(mk5) <- (nchain / mtt_megakaryocyte_precursor) * (mk4 - mk5) - slope_kill_carboplatin * effect * mk5
    d/dt(mk6) <- (nchain / mtt_megakaryocyte_precursor) * (mk5 - mk6) - slope_kill_carboplatin * effect * mk6
    d/dt(mk7) <- (nchain / mtt_megakaryocyte_precursor) * (mk6 - mk7) - slope_kill_carboplatin * effect * mk7
    d/dt(mk8) <- (nchain / mtt_megakaryocyte_precursor) * (mk7 - mk8) - slope_kill_carboplatin * effect * mk8
    d/dt(mk9) <- (nchain / mtt_megakaryocyte_precursor) * (mk8 - mk9) - slope_kill_carboplatin * effect * mk9
    d/dt(mk10) <- (nchain / mtt_megakaryocyte_precursor) * (mk9 - mk10) - slope_kill_carboplatin * effect * mk10

    # -------------------------------------------------------------------
    # Platelet aging chain, n = 10 (eqs 23-24)
    # -------------------------------------------------------------------
    d/dt(plt1) <- yield_mk_plt * (nchain / mtt_megakaryocyte_precursor) * mk10 - (nchain / t_plt) * plt1
    d/dt(plt2) <- (nchain / t_plt) * (plt1 - plt2)
    d/dt(plt3) <- (nchain / t_plt) * (plt2 - plt3)
    d/dt(plt4) <- (nchain / t_plt) * (plt3 - plt4)
    d/dt(plt5) <- (nchain / t_plt) * (plt4 - plt5)
    d/dt(plt6) <- (nchain / t_plt) * (plt5 - plt6)
    d/dt(plt7) <- (nchain / t_plt) * (plt6 - plt7)
    d/dt(plt8) <- (nchain / t_plt) * (plt7 - plt8)
    d/dt(plt9) <- (nchain / t_plt) * (plt8 - plt9)
    d/dt(plt10) <- (nchain / t_plt) * (plt9 - plt10)

    # -------------------------------------------------------------------
    # Initial conditions -- physiological steady state (eqs 26-33)
    # -------------------------------------------------------------------
    prol(0) <- hspc0
    bfue(0) <- bfue0
    cfue(0) <- cfue0
    nor(0) <- nor0
    ret(0) <- ret0
    erythrocytes(0) <- mrbc0
    mk1(0) <- mk0
    mk2(0) <- mk0
    mk3(0) <- mk0
    mk4(0) <- mk0
    mk5(0) <- mk0
    mk6(0) <- mk0
    mk7(0) <- mk0
    mk8(0) <- mk0
    mk9(0) <- mk0
    mk10(0) <- mk0
    plt1(0) <- rbase_PLT / nchain
    plt2(0) <- rbase_PLT / nchain
    plt3(0) <- rbase_PLT / nchain
    plt4(0) <- rbase_PLT / nchain
    plt5(0) <- rbase_PLT / nchain
    plt6(0) <- rbase_PLT / nchain
    plt7(0) <- rbase_PLT / nchain
    plt8(0) <- rbase_PLT / nchain
    plt9(0) <- rbase_PLT / nchain
    plt10(0) <- rbase_PLT / nchain

    # -------------------------------------------------------------------
    # Observations (eqs 19-20, 25)
    # -------------------------------------------------------------------
    # Measured RBC count includes reticulocytes (eq 19).
    RBC <- ret + erythrocytes
    # Hemoglobin from the RBC count; the 10 converts MCH to pg/cell (eq 20).
    HGB <- mch * RBC / 10
    # Platelets are the total across the 10 aging compartments (eq 25).
    PLT <- plt_total

    RBC ~ add(addSd_RBC)
    HGB ~ add(addSd_HGB)
    PLT ~ prop(propSd_PLT) + add(addSd_PLT)
  })
}
