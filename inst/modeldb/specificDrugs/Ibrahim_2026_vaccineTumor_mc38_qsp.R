Ibrahim_2026_vaccineTumor_mc38_qsp <- function() {
  description <- "Preclinical (mouse, MC38). QSP. Multiscale semi-mechanistic PK/PD model of a CD40-targeting bispecific antibody (STRIKE2001) conjugated to a synthetic-long-peptide vaccine antigen (pTag-ADPGK neoantigen) via Adaptable Drug Affinity Conjugate (ADAC) technology, in the immune-hot MC38 tumor model. Shares the hock s.c. PK, antigen-presenting-cell peptide uptake and CD8+ T-cell sub-models of the companion TC-1 model, with a Gompertz MC38 tumor-growth layer: sex-dependent natural death (females 1.2-fold higher with exponential decay), effector-T-cell-driven shrinkage, and transient plus high-dose persistent bispecific-antibody-induced shrinkage effects."
  reference <- "Ibrahim EIME, et al. Evaluating neoantigen-vaccine responses through mechanistic and model-based frameworks. NPJ Precis Oncol. 2026. doi:10.1038/s41698-026-01579-8. Structure and all values from the deposited NONMEM control stream MC38model.txt (Supplementary Software File)."
  vignette <- "Ibrahim_2026_neoantigen_vaccine"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L",
    tumor = "mm^3"
  )

  # Doses are given into the hock injection-site (dermis) depots; free BiAb and
  # free peptide bind reversibly in situ. See vignette Assumptions and deviations.
  dosing <- c(
    "ab_dermis_pop",
    "ab_dermis_ing",
    "pep_dermis_pop",
    "pep_dermis_ing"
  )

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
    "tcellDelay",
    "abDelay",
    "pepDelay"
  )
  paper_specific_parameters <- c(
    "bio_ab",
    "clb_coef",
    "clp_coef",
    "exp_frc",
    "frc_mem",
    "high_dose_time",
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
    "lfac_pep",
    "lkdt_ab",
    "lkdt_dirab",
    "lkinab50",
    "lresistn2",
    "pow_tum_tc",
    "pow_tum_veh",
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
      notes = "Mouse body weight in grams; allometric scaling of BiAb and peptide clearance/volume uses WT/20 g with fixed exponents 0.75 (CL) and 1 (V). Virtual mice weigh 20 g (Methods: 'Model applications').",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (male)",
      notes = "1 = female, 0 = male. Females have the higher natural tumor death rate (kd,nat,MC38,female) with an exponential decay over time (lambda_sup); males use kd,nat,MC38,male and no decay. MC38model.txt IF(SEX.EQ.1) selects the female branch.",
      source_name = "SEX"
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
    tumor = list(analyte = "MC38 tumor volume", units = "mm^3", specimen = "tumor", verified = TRUE),
    tumorVeh = list(
      analyte = "MC38 tumor volume, untreated vehicle reference",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    tcellDelay = list(
      analyte = "effect-site delayed effector CD8+ T cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    abDelay = list(
      analyte = "persistent BiAb-effect delay compartment",
      units = "nmol/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    pepDelay = list(
      analyte = "effect-site delayed free plasma peptide",
      units = "nmol/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (tgCD40, MC38 tumor)",
    n_subjects = 70,
    n_studies = 3,
    sex_female_pct = NA,
    disease_state = "MC38 (ADPGK neoantigen) subcutaneous colon adenocarcinoma; immune-hot model",
    dose_range = "STRIKE2001 150 pmol (450 pmol high-dose day 10) + pTag-ADPGK 450 pmol s.c. (hock), 3-4 immunizations",
    notes = "Three in-vivo MC38 tumor growth studies (Table 3, studies 4-6; n = 8, 12 and 10 per treatment arm; both sexes). Virtual mice weigh 20 g. PK, APC-uptake and T-cell sub-model parameters were fixed from the sequentially developed upstream sub-models; only the tumor-growth parameters were estimated in this stream (Table 1, MC38 block)."
  )

  ini({
    # ---------------------------------------------------------------------
    # Estimated tumor-growth parameters (MC38model.txt $THETA; Table 1, MC38)
    # ---------------------------------------------------------------------
    lkgrow <- log(0.0380668); label("First-order (Gompertz) tumor growth rate kG,MC38 (1/day)") # MC38model.txt THETA(1) = 0.0380668; Table 1 kG0,MC38 = 0.0381
    lfac_pep <- log(15.3647); label("Slope of free-peptide stimulatory effect slpAgfree,MC38, stored value multiplied by 1000 in model (1/nM)") # MC38model.txt THETA(2) = 15.3647 (x1000); Table 1 slpAgfree = 15.4e3
    lkd_tc <- log(0.0119147); label("Slope of T-cell-induced shrinkage kd,MC38, deposited value divided by 24 and 1e6 in model (1/day/cell)") # MC38model.txt THETA(3) = 0.0119147 (/24/1e6); Table 1 kd,MC38 = 0.0119e-6
    lresistn2 <- log(4.65332); label("Exponential decay of female natural death lambda_sup,MC38, deposited value divided by 24 and 1e3 in model (1/day)") # MC38model.txt THETA(4) = 4.65332 (/24/1e3); Table 1 lambda_sup,female = 0.00465
    lkdeath_tumor_natural_female <- log(0.332434); label("Female natural tumor death rate kd,nat,MC38,female (1/day)") # MC38model.txt THETA(5) = 0.332434; Table 1 = 0.332
    ltsmax <- log(47.4949); label("Maximum carrying capacity TSMC38,ss, stored value multiplied by 1e6 in model (mm^3)") # MC38model.txt THETA(6) = 47.4949 (x1e6); Table 1 TSMC38,ss = 47.5e6
    lkdt_ab <- log(0.362589); label("Maximum persistent BiAb-induced shrinkage rate kd,per,BiAb (1/day)") # MC38model.txt THETA(7) = 0.362589; Table 1 kd,per,BiAb = 0.363
    lec50_persistent_shrinkage <- log(17.9492); label("In-situ T-cells for half-maximal persistent shrinkage TEM50,tum (cells)") # MC38model.txt THETA(8) = 17.9492; Table 1 TEM50,tum = 17.0
    lke0_pep <- log(0.285659); label("Free-peptide effect delay rate ke0,Ag,MC38 (1/day)") # MC38model.txt THETA(9) = 0.285659; Table 1 ke0,Ag,MC38 = 0.286
    pow_tum_veh <- 0.0585423; label("Tumor-size-vs-vehicle growth exponent coeff,MC38,veh (unitless)") # MC38model.txt THETA(10) = 0.0585423; Table 1 coeff,MC38,veh = 0.0585
    lkinab50 <- log(259.603); label("Total BiAb concentration for half-maximal persistent T-cell production BiAbper,50 (nM)") # MC38model.txt THETA(11) = 259.603; Table 1 BiAbper,50 = 260
    lkdt_dirab <- log(1.59135); label("Slope of transient BiAb-induced shrinkage kd,trans,BiAb, deposited value divided by 24 and 1e3 in model (1/day/nM)") # MC38model.txt THETA(12) = 1.59135 (/24/1e3); Table 1 kd,trans,BiAb = 1.59e-3
    lkdeath_tumor_natural_male <- log(0.271014); label("Male natural tumor death rate kd,nat,MC38,male (1/day)") # MC38model.txt THETA(13) = 0.271014; Table 1 = 0.271
    lke0_tc <- log(0.639761); label("Effector-T-cell effect delay rate ke0,Tcell,MC38 (1/day)") # MC38model.txt THETA(14) = 0.639761; Table 1 ke0,Tcell,MC38 = 0.630
    pow_tum_tc <- -0.189099; label("Tumor-size effect exponent coeff,MC38 (unitless)") # MC38model.txt THETA(15) = -0.189099; Table 1 coeff,MC38 = -0.189

    # ---------------------------------------------------------------------
    # Fixed PK sub-model constants (MC38model.txt $PK; identical to TC-1)
    # ---------------------------------------------------------------------
    kon <- fixed(0.576); label("BiAb-peptide association rate constant (1/(nM*h))") # MC38model.txt KON (STUD>=1); Table 2 kon = 0.576
    koff <- fixed(0.259); label("BiAb-peptide dissociation rate constant (1/h)") # MC38model.txt KOFF (STUD>=1); Table 2 koff = 0.259
    v_injection_site <- fixed(50e-6); label("Injection-site binding reaction volume (L)") # MC38model.txt DRV (EXPERIMENT>=1) = 50*1e-6
    mtt_ln <- fixed(6.09063); label("Mean transit time, injection site to draining lymph node (h)") # MC38model.txt PLMTT = ILMTT = 6.09063
    smtt_pep <- fixed(0.249282); label("Mean absorption time of free peptide (h)") # MC38model.txt SMTTUNPEP = 0.249282
    mtt_ln_plasma <- fixed(0.0120801); label("Mean transit time, lymph node to plasma (h)") # MC38model.txt LN1CMTT = 0.0120801
    hl_depot_deg <- fixed(30.8791); label("Half-life of conjugate degradation at injection site (h)") # MC38model.txt HL_KABEL_DEPOT = 30.8791
    frac_pop <- fixed(0.567847); label("Fraction of absorbed hock dose draining to popliteal lymph node (fraction)") # MC38model.txt FRAC_POP = 0.567847
    bio_ab <- fixed(0.658415); label("BiAb subcutaneous bioavailability (fraction)") # MC38model.txt BIO_AB (STUD>0) = 0.658415
    clb_coef <- fixed(0.0224383); label("BiAb linear clearance coefficient at 20 g (mL/h)") # MC38model.txt CLB (STUD>0) = 0.0224383*(WT/20)^0.75/1000
    vcb_coef <- fixed(0.929406); label("BiAb central volume coefficient at 20 g (mL)") # MC38model.txt VCB = 0.929406*(WT/20)/1000
    vmax_ab <- fixed(0.0327985); label("BiAb Michaelis-Menten maximum elimination rate, deposited value divided by 1000 in model (nmol/h)") # MC38model.txt VMAX (STUD>0) = 0.0327985/1000
    km_biab <- fixed(0.0458258); label("BiAb Michaelis-Menten constant, deposited value divided by 1000 in model (nmol/L)") # MC38model.txt KM = 0.0458258/1000
    clp_coef <- fixed(273.389); label("Peptide clearance coefficient at 20 g (mL/h)") # MC38model.txt CLP (STUD>0) = 273.389*(WT/20)^0.75/1000
    vcp_coef <- fixed(1.27843); label("Peptide central volume coefficient at 20 g (mL)") # MC38model.txt VCP = 1.27843*(WT/20)/1000

    # ---------------------------------------------------------------------
    # Fixed APC peptide-uptake constants (MC38model.txt $PK / $DES)
    # ---------------------------------------------------------------------
    mtt_apc <- fixed(6.197); label("Mean transit time of conjugated peptide within APC (h)") # MC38model.txt MTT = 6.197 (KTR = 6/MTT)
    hl_uptake <- fixed(0.3185); label("Half-life of peptide uptake by APC (h)") # MC38model.txt HALFLIFE_K12 = 0.3185
    hl_apc <- fixed(20.43); label("Half-life of APC turnover (h)") # MC38model.txt HALFLIFE_DC = 20.43
    kd_mhc <- fixed(3.92e3); label("Peptide-MHC-I dissociation affinity for the MC38 ADPGK epitope, deposited scaled value (not stated)") # MC38model.txt KD_MC38 = 3.92E3 (pTag-ADPGK; Table 2 KD,MHCI = 3.92 nM)
    koni_mhc <- fixed(1.8144e-2); label("Peptide-MHC-I association rate constant, deposited value divided by 24 in model (1/(nM*day))") # MC38model.txt KONI = (1.8144E-2)/24
    avogadro <- fixed(6.02e23); label("Avogadro number (1/mol)") # MC38model.txt AVG = 6.02E23

    # ---------------------------------------------------------------------
    # Fixed T-cell dynamics constants (CD8+; MC38model.txt $PK)
    # ---------------------------------------------------------------------
    frc_mem <- fixed(0.1); label("Fraction of effector cells differentiating to central memory (fraction)") # MC38model.txt FRC_M = 0.1
    k_turnover_naive_t_cell <- fixed(0.0029); label("Naive T-cell turnover rate, deposited value divided by 24 in model (1/day)") # MC38model.txt KNT = 0.0029/24
    k_death_cd8 <- fixed(0.022); label("CD8+ T-cell activation-linked death scale, deposited value divided by 24 in model (1/day)") # MC38model.txt KAT (CD8) = 0.022/24
    ket_mult <- fixed(2.02); label("Effector-memory death-rate multiple of KAT (unitless)") # MC38model.txt KET = 2.02*KAT
    kmt_mult <- fixed(0.2); label("Central-memory death-rate multiple of KAT (unitless)") # MC38model.txt KMT = 0.2*KAT
    kact_cd8 <- fixed(0.62754); label("CD8+ activation/proliferation/differentiation rate, deposited value divided by 24 in model (1/day)") # MC38model.txt KAPD (CD8) = 0.62754/24
    kpep50 <- fixed(11.0177e3); label("Peptide-MHC number for half-maximal T-cell effect (molecules)") # MC38model.txt KPEP50 = 11.0177*1E3
    exp_frc <- fixed(5.08485e-6); label("Peptide-specific fraction of naive lymph-node T cells (fraction)") # MC38model.txt EXP_FRC_ALL (MC38) = 5.08485/1E6
    immune_lit <- fixed(8.5e9); label("Immune-cell density of lymph-node tissue (cells/g)") # MC38model.txt IMMUNE_LIT = 8.5E9 (Suppl. Table S4)
    wtpln <- fixed(2); label("Popliteal lymph-node weight (mg)") # Operator ruling B (2026-12-24): no measured value on disk; rounded mouse default; see vignette Errata
    wtiln <- fixed(2); label("Inguinal lymph-node weight (mg)") # Operator ruling B (2026-12-24): no measured value on disk; rounded mouse default; see vignette Errata

    # ---------------------------------------------------------------------
    # Fixed tumor-growth structural constants (MC38model.txt)
    # ---------------------------------------------------------------------
    rbase_tumor <- fixed(0.3); label("Tumor volume at cell inoculation TS0,MC38 (mm^3)") # MC38model.txt A_0(47)=A_0(52)=0.3; Table 1 TS0,MC38 = 0.3 (FIX)
    kin_per_max <- fixed(1); label("Maximum persistent T-cell production at tumor site Kin,per,BiAb (cells/h)") # MC38model.txt DADT(50) numerator = 1 (FIX); Table 1 Kin,per,BiAb = 1
    high_dose_time <- fixed(240); label("Time after which the high-dose persistent BiAb effect is active (h)") # MC38model.txt HIGH_DOSE = 10*24

    # ---------------------------------------------------------------------
    # Inter-animal variability (MC38model.txt $OMEGA)
    # ---------------------------------------------------------------------
    etalkgrow ~ 0.0103873 # MC38model.txt $OMEGA 1 IIV kG
    etalfac_pep ~ 0.576987 # MC38model.txt $OMEGA 2 IIV PEP_EFF
    etalkd_tc ~ 23.3241 # MC38model.txt $OMEGA 3 IIV KD_TC
    etalresistn2 ~ 1.62473 # MC38model.txt $OMEGA 4 IIV RESISTN2
    etalkdeath_tumor_natural_female ~ 0.0732687 # MC38model.txt $OMEGA 5 IIV KDN2
    etaltsmax ~ fixed(0.000625) # MC38model.txt $OMEGA 6 FIX
    etalkdt_ab ~ 13.692 # MC38model.txt $OMEGA 7 IIV KD_AB
    etalec50_persistent_shrinkage ~ fixed(0.000625) # MC38model.txt $OMEGA 8 FIX
    etalke0_pep ~ fixed(0.000625) # MC38model.txt $OMEGA 9 FIX
    etapow_tum_veh ~ fixed(0.000625) # MC38model.txt $OMEGA 10 FIX
    etalkinab50 ~ fixed(0.000625) # MC38model.txt $OMEGA 11 FIX
    etalkdt_dirab ~ fixed(0.000625) # MC38model.txt $OMEGA 12 FIX
    etalkdeath_tumor_natural_male ~ fixed(0.000625) # MC38model.txt $OMEGA 13 FIX
    etalke0_tc ~ fixed(0.000625) # MC38model.txt $OMEGA 14 FIX
    etapow_tum_tc ~ fixed(0.000625) # MC38model.txt $OMEGA 15 FIX

    # ---------------------------------------------------------------------
    # Residual error: additive on log-transformed tumor volume (lognormal)
    # ---------------------------------------------------------------------
    addSd_tumor_vol <- 0.363707; label("Additive residual error SD on log-transformed tumor volume (unitless)") # MC38model.txt SIGMA(1,1) = 0.132283 -> sqrt = 0.364 (Table 1 RUV_MC38 = 37%)
  })

  model({
    # --- individual tumor-growth parameters (per-day estimates -> per-hour) ---
    kgrow <- exp(lkgrow + etalkgrow) / 24
    facPep <- exp(lfac_pep + etalfac_pep) * 1e3
    kdTc <- exp(lkd_tc + etalkd_tc) / 24 / 1e6
    resistn2 <- exp(lresistn2 + etalresistn2) / 24 / 1e3
    kdeath_tumor_natural_female <- exp(lkdeath_tumor_natural_female + etalkdeath_tumor_natural_female) / 24
    tsmax <- exp(ltsmax + etaltsmax) * 1e6
    kdtAb <- exp(lkdt_ab + etalkdt_ab) / 24
    ec50_persistent_shrinkage <- exp(lec50_persistent_shrinkage + etalec50_persistent_shrinkage)
    ke0Pep <- exp(lke0_pep + etalke0_pep) / 24
    coeffVeh <- pow_tum_veh + etapow_tum_veh
    kinab50 <- exp(lkinab50 + etalkinab50)
    kdtDirAb <- exp(lkdt_dirab + etalkdt_dirab) / 24 / 1e3
    kdeath_tumor_natural_male <- exp(lkdeath_tumor_natural_male + etalkdeath_tumor_natural_male) / 24
    ke0Tc <- exp(lke0_tc + etalke0_tc) / 24
    coeffTc <- pow_tum_tc + etapow_tum_tc

    # sex-dependent natural tumor death (female = SEXF 1)
    kdn <- (1 - SEXF) * kdeath_tumor_natural_male + SEXF * kdeath_tumor_natural_female
    resistn <- SEXF * resistn2

    # --- PK derived constants (hock scenario; identical to TC-1) ---
    clb <- clb_coef * (WT / 20)^0.75 / 1000
    vcb <- vcb_coef * (WT / 20) / 1000
    keb <- clb / vcb
    clp <- clp_coef * (WT / 20)^0.75 / 1000
    vcp <- vcp_coef * (WT / 20) / 1000
    kep <- clp / vcp
    kaln <- 1 / mtt_ln
    kapep <- 1 / smtt_pep
    klnp <- 1 / mtt_ln_plasma
    kdeg <- log(2) / hl_depot_deg
    f11 <- frac_pop * bio_ab
    f12 <- (1 - frac_pop) * bio_ab
    f5 <- frac_pop
    f6 <- (1 - frac_pop)
    konDpop <- kon / (v_injection_site * f11)
    konDing <- kon / (v_injection_site * f12)
    konP <- kon / vcb
    konLpop <- kon / (wtpln * 1e-6)
    konLing <- kon / (wtiln * 1e-6)

    ktr <- 6 / mtt_apc
    kup <- log(2) / hl_uptake
    kapc <- log(2) / hl_apc
    kmhcOff <- kd_mhc * (koni_mhc / 24)

    kntH <- k_turnover_naive_t_cell / 24
    katH <- k_death_cd8 / 24
    ket <- ket_mult * katH
    kmt <- kmt_mult * katH
    kapdH <- kact_cd8 / 24

    baseTnPop <- immune_lit * wtpln * 1e-3 * exp_frc
    baseTnIng <- immune_lit * wtiln * 1e-3 * exp_frc

    # =====================================================================
    # PK sub-model (identical structure to the TC-1 model)
    # =====================================================================
    ab_plasma_total <- ab_plasma + rc_plasma + rc2_plasma
    mmScale <- ((vmax_ab / 1000) / (km_biab / 1000 + ab_plasma_total / vcb)) *
      (WT / 20)^0.75 / vcb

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
    # APC peptide-uptake sub-model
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
    # T-cell dynamics sub-model (CD8+)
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
    # MC38 tumor-growth sub-model (Gompertz with sex-dependent natural death,
    # effector-T-cell shrinkage, transient and high-dose persistent BiAb
    # effects); vehicle reference tracked in parallel
    # =====================================================================
    tv <- (tumor < 1e-6) * 1e-6 + (tumor >= 1e-6) * tumor
    tvVeh <- (tumorVeh < 1e-6) * 1e-6 + (tumorVeh >= 1e-6) * tumorVeh

    pep_plasma_unbound <- pep_plasma / vcp # free plasma peptide concentration
    ab_total <- (ab_plasma + rc_plasma + rc2_plasma) / vcb # total BiAb concentration

    tumDelAb <- kdtAb * abDelay / (ec50_persistent_shrinkage + abDelay) # persistent BiAb shrinkage
    tumDirAb <- kdtDirAb * ab_total # transient BiAb shrinkage
    kinDelAb <- (t > high_dose_time) * kin_per_max * ab_total / (kinab50 + ab_total)
    pepPot <- 1 + facPep * pepDelay
    tc_total <- tem_pop + tem_ing
    tumEff <- kdTc * tcellDelay
    tumTc <- (tv / rbase_tumor)^coeffTc
    tumVehRatio <- (tv / tvVeh)^coeffVeh
    naturalDeath <- kdn * exp(-resistn * t)

    d/dt(tumor) <- kgrow * tumor * log(tsmax / tv) * tumVehRatio -
      (naturalDeath + tumEff + tumDelAb + tumDirAb) * tumor
    d/dt(tcellDelay) <- ke0Tc * (tc_total * pepPot - tcellDelay * tumTc)
    d/dt(abDelay) <- kinDelAb
    d/dt(pepDelay) <- ke0Pep * (pep_plasma_unbound - pepDelay)
    d/dt(tumorVeh) <- kgrow * tumorVeh * log(tsmax / tvVeh) - naturalDeath * tumorVeh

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
