Karelina_2016_asthma_eosinophil_qsp <- function() {
  description <- paste0(
    "QSP. Mechanistic systems-pharmacology model of blood and airway ",
    "eosinophil (EOS) dynamics in asthma under anti-interleukin therapy. ",
    "Eighteen ODEs describe IL-5 (bone marrow, blood, airway), IL-13 (blood, ",
    "airway), eotaxin and periostin (blood, airway), inactive and activated ",
    "EOS (bone marrow, blood, airway), and the pharmacokinetics of the ",
    "anti-IL-5 antibody mepolizumab (1-compartment IV) and the anti-IL-13 ",
    "antibody tralokinumab (2-compartment SC). Cytokines regulate EOS ",
    "maturation, chemotaxis, activation and apoptosis through Michaelis-Menten ",
    "and linear empirical functions. A single potentiation factor (ba_activ) ",
    "and non-EOS IL-5/IL-13 synthesis switch the system between healthy and ",
    "asthmatic steady states. Drug effect enters as free-cytokine suppression ",
    "via a binding (Kd) equation. Deterministic (no IIV); parameter ",
    "uncertainty in the source was handled by Hessian Monte-Carlo, not ",
    "reproduced here. Time in hours."
  )
  reference <- paste(
    "Karelina T, Voronova V, Demin O, Colice G, Agoram BM.",
    "A Mathematical Modeling Approach to Understanding the Effect of",
    "Anti-Interleukin Therapy on Eosinophils.",
    "CPT Pharmacometrics Syst Pharmacol. 2016;5(11):608-616.",
    "doi:10.1002/psp4.12129. PMID: 27885827; PMCID: PMC5192997."
  )
  vignette <- "Karelina_2016_asthma_eosinophil_qsp"

  # 18 ODE states. The 14 biological states carry no canonical PK-compartment
  # role; the 4 drug states are drug-prefixed to avoid a central/peripheral
  # name collision between the two antibodies. All are whitelisted here as
  # paper-specific compartments (Karelina 2016 supplement Table S1).
  paper_specific_compartments <- c(
    "il5bm",
    "il5bld",
    "il5aw",
    "il13bld",
    "il13aw",
    "etxnbld",
    "etxnaw",
    "pstnbld",
    "pstnaw",
    "eosbm",
    "eosbld",
    "eosaw",
    "eosabld",
    "eosaaw",
    "mepo_central",
    "tralo_depot",
    "tralo_central",
    "tralo_peripheral"
  )

  paper_specific_parameters <- c(
    "Fmax_il5_ctxs",
    "EC50_il5_ctxs",
    "Fmax_il13_ctxs",
    "EC50_il13_ctxs",
    "Fmax_etxn_ctxs",
    "EC50_etxn_ctxs",
    "Fmax_pstn_ctxs",
    "EC50_pstn_ctxs",
    "il13_apop",
    "il5_apop",
    "Fmax_il5_act",
    "EC50_il5_act",
    "Fmax_il13_act",
    "EC50_il13_act",
    "Fmax_etxn_act",
    "EC50_etxn_act",
    "kil13_syn_etxn",
    "kil13_syn_pstn",
    "Qlymph_bm",
    "EC50_il5_matur",
    "kdeact",
    "kapop_base",
    "min_apop",
    "Fmax_il5_matur",
    "kmigr_bld_aw",
    "etxn_aw_ss",
    "etxn_bld_ss",
    "pstn_aw_ss",
    "pstn_bld_ss",
    "eos_bm_ss",
    "eos_bld_ss",
    "MW_mepo",
    "CV_mepo",
    "CL_mepo",
    "Kd_mepo",
    "MW_tralo",
    "CV_tralo",
    "Vp_tralo",
    "kabs_tralo",
    "F_tralo",
    "Q_tralo",
    "CL_tralo",
    "Kd_tralo",
    "ba_activ",
    "nonEos_syn_il",
    "antiIL13_reduce",
    "il13_block"
  )

  units <- list(
    time = "h",
    dosing = "mepolizumab dosed into mepo_central (mg, IV infusion); tralokinumab dosed into tralo_depot (mg, SC)",
    concentration = paste0(
      "pM (IL-5, IL-13, eotaxin, periostin); 10^6 cell/L (eosinophils); ",
      "mg/L (antibody plasma concentrations)"
    )
  )

  # mepolizumab (IV) and tralokinumab (SC) enter via dose events into these
  # states; declared so the convention checker does not flag them as dead.
  dosing <- c("mepo_central", "tralo_depot")

  # No subject-level covariates. Healthy-vs-asthma state and anti-IL-13
  # co-treatment effects are exposed as ini() parameters the user overrides at
  # rxSolve() time (asthma defaults shown).
  covariateData <- list()

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen read from the source supplement
  # Table S1. verified = TRUE where the supplement names the matrix explicitly.
  # specimen uses the package controlled vocabulary: the bone-marrow matrix maps
  # to 'tissue', the airway matrix (sputum/lavage in the source) to
  # 'bronchoalveolar lavage', blood eosinophils (cells) to 'whole blood', and
  # the SC dose depot to 'administration site'. The compartment name carries the
  # finer matrix distinction.
  compartmentData <- list(
    il5bm = list(analyte = "IL-5", units = "pM", specimen = "tissue", verified = TRUE),
    il5bld = list(analyte = "IL-5", units = "pM", specimen = "plasma", verified = TRUE),
    il5aw = list(analyte = "IL-5", units = "pM", specimen = "bronchoalveolar lavage", verified = TRUE),
    il13bld = list(analyte = "IL-13", units = "pM", specimen = "plasma", verified = TRUE),
    il13aw = list(analyte = "IL-13", units = "pM", specimen = "bronchoalveolar lavage", verified = TRUE),
    etxnbld = list(analyte = "eotaxin", units = "pM", specimen = "plasma", verified = TRUE),
    etxnaw = list(analyte = "eotaxin", units = "pM", specimen = "bronchoalveolar lavage", verified = TRUE),
    pstnbld = list(analyte = "periostin", units = "pM", specimen = "plasma", verified = TRUE),
    pstnaw = list(analyte = "periostin", units = "pM", specimen = "bronchoalveolar lavage", verified = TRUE),
    eosbm = list(analyte = "inactive eosinophils", units = "10^6 cell/L", specimen = "tissue", verified = TRUE),
    eosbld = list(analyte = "inactive eosinophils", units = "10^6 cell/L", specimen = "whole blood", verified = TRUE),
    eosaw = list(
      analyte = "inactive eosinophils",
      units = "10^6 cell/L",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    eosabld = list(analyte = "activated eosinophils", units = "10^6 cell/L", specimen = "whole blood", verified = TRUE),
    eosaaw = list(
      analyte = "activated eosinophils",
      units = "10^6 cell/L",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    mepo_central = list(analyte = "mepolizumab", units = "mg/L", specimen = "plasma", verified = TRUE),
    tralo_depot = list(analyte = "tralokinumab", units = "mg", specimen = "administration site", verified = TRUE),
    tralo_central = list(analyte = "tralokinumab", units = "mg/L", specimen = "plasma", verified = TRUE),
    tralo_peripheral = list(analyte = "tralokinumab", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_character_,
    disease_state = paste0(
      "Healthy subjects and subjects with mild/moderate/severe asthma; the ",
      "model is calibrated to pooled literature steady-state levels, not to an ",
      "individual-patient dataset (Karelina 2016 Figure 2, supplement Table S6, S8)."
    ),
    dose_range = paste0(
      "Validation scenarios: mepolizumab 250-750 mg IV; tralokinumab 150-300 mg SC ",
      "(Karelina 2016 Figures 3-4, supplement Section 3)."
    ),
    notes = paste0(
      "Mechanistic QSP calibrated in three stages: (1) in-vitro dose-response ",
      "data for individual cytokine effects, (2) steady-state cytokine/EOS ",
      "levels in healthy subjects and subjects with asthma, (3) antibody PK and ",
      "cytokine-binding affinities (Karelina 2016 supplement Table S1 Figure S2). ",
      "The model reproduces the direction and magnitude of blood and airway EOS ",
      "change after anti-IL-5 (decrease) and anti-IL-13 (blood increase, airway ",
      "decrease) therapy."
    )
  )

  # ------------------------------------------------------------------------
  # PARAMETER PROVENANCE
  # ------------------------------------------------------------------------
  # Every structural value is a published point estimate from Karelina 2016
  # supplement Table S8 (eosinophil/cytokine model, parameters 1-39) and
  # Table S9 (antibody PK). The deterministic model has no inter-individual
  # variability, so all parameters are held with fixed(); the source captured
  # parameter uncertainty by Hessian Monte-Carlo sampling (supplement Table
  # S10), which is a simulation overlay, not reproduced in ini().
  #
  # Six parameters (ksyn_etxn, ksyn_pstn, kel_etxn, kel_pstn, kmigr_bm_bld,
  # kmatur_bm; Table S8 rows 40-45) are not tabulated as numbers -- the
  # authors "express" them from the HEALTHY steady-state levels via Eq. S42.
  # They are computed in model() from the Table S6 steady-state anchors so a
  # reader can audit the closed form directly.
  #
  # Parameters are kept on their natural (non-log) scale to source-trace
  # one-to-one with Tables S8/S9; the usual log-THETA convention targets
  # estimable popPK parameters with IIV, which this model does not have.
  ini({
    # === Cytokine effect functions (in-vitro fitted; Table S8 rows 1-18) ===
    Fmax_il5_ctxs <- fixed(1.76)      ; label("Max IL-5 effect on EOS chemotaxis (unitless)")        # Table S8 #1
    EC50_il5_ctxs <- fixed(13.3)      ; label("IL-5 EC50 for EOS chemotaxis (pM)")                   # Table S8 #2
    Fmax_il13_ctxs <- fixed(3.23)     ; label("Max IL-13 effect on EOS chemotaxis (unitless)")       # Table S8 #3
    EC50_il13_ctxs <- fixed(2970)     ; label("IL-13 EC50 for EOS chemotaxis (pM)")                  # Table S8 #4
    Fmax_etxn_ctxs <- fixed(17.4)     ; label("Max eotaxin effect on EOS chemotaxis (unitless)")     # Table S8 #5
    EC50_etxn_ctxs <- fixed(1060)     ; label("Eotaxin EC50 for EOS chemotaxis (pM)")                # Table S8 #6
    Fmax_pstn_ctxs <- fixed(17.4)     ; label("Max periostin effect on EOS chemotaxis; assumed equal to eotaxin (unitless)")  # Table S8 #7
    EC50_pstn_ctxs <- fixed(125735)   ; label("Periostin EC50 for EOS chemotaxis; from KO-mouse eq. S36 (pM)")                # Table S8 #8
    il13_apop <- fixed(1370)          ; label("IL-13 constant for EOS survival/apoptosis (pM)")      # Table S8 #9 (value 1.37e3)
    il5_apop <- fixed(0.0754)         ; label("IL-5 constant for EOS survival/apoptosis (pM)")       # Table S8 #10
    Fmax_il5_act <- fixed(4.73)       ; label("Max IL-5 effect on EOS activation (unitless)")        # Table S8 #11
    EC50_il5_act <- fixed(29.1)       ; label("IL-5 EC50 for EOS activation (pM)")                   # Table S8 #12
    Fmax_il13_act <- fixed(3.17)      ; label("Max IL-13 effect on EOS activation (unitless)")       # Table S8 #13
    EC50_il13_act <- fixed(115)       ; label("IL-13 EC50 for EOS activation (pM)")                  # Table S8 #14
    Fmax_etxn_act <- fixed(2.00)      ; label("Max eotaxin effect on EOS activation (unitless)")     # Table S8 #15
    EC50_etxn_act <- fixed(7260)      ; label("Eotaxin EC50 for EOS activation (pM)")                # Table S8 #16
    kil13_syn_etxn <- fixed(0.0331)   ; label("IL-13 potency on eotaxin production (1/pM)")          # Table S8 #17
    kil13_syn_pstn <- fixed(0.0200)   ; label("IL-13 potency on periostin production (1/pM)")        # Table S8 #18

    # === Volumes, flows, rate constants (taken/calculated; Table S8 rows 19-32) ===
    v_airway <- fixed(0.21)                 ; label("Airway volume (L)")                                   # Table S8 #19
    v_plasma <- fixed(2.81)                ; label("Blood plasma volume (L)")                             # Table S8 #20
    v_bone_marrow <- fixed(0.825)                ; label("Bone marrow volume (L)")                              # Table S8 #21
    Qlymph_bm <- fixed(0.0294)        ; label("Lymph flow rate, bone marrow to blood (L/h)")      # Table S8 #23
    q_sputum <- fixed(0.084)               ; label("Sputum outflow rate (L/h)")                        # Table S8 #24
    ktr_bone_marrow_blood_il5 <- fixed(0.266)    ; label("IL-5 exchange permeability, blood-bone marrow (1/h)")  # Table S8 #25
    kel_il5 <- fixed(0.276)           ; label("IL-5 elimination rate (1/h)")                      # Table S8 #26
    kel_il13 <- fixed(0.276)          ; label("IL-13 elimination rate; assumed equal to IL-5 (1/h)")  # Table S8 #27
    EC50_il5_matur <- fixed(2)        ; label("IL-5 EC50 for EOS maturation (pM)")                   # Table S8 #28
    kdeact <- fixed(100)              ; label("EOS deactivation rate; assumed fast (1/h)")        # Table S8 #29 (text: 100/hour)
    kapop_base <- fixed(0.0165)       ; label("Baseline EOS apoptosis rate without survival factors (1/h)")  # Table S8 #30
    min_apop <- fixed(0.168)          ; label("Minimum EOS apoptosis fraction under survival factors (unitless)")  # Table S8 #31

    # === Human-fitted rate constants (Table S8 rows 33-38) ===
    Fmax_il5_matur <- fixed(4.79)     ; label("Max IL-5 effect on EOS maturation (unitless)")        # Table S8 #33
    kact <- fixed(136)                ; label("EOS activation rate (1/h)")                        # Table S8 #34
    ksyn_il5 <- fixed(1.59e-4)        ; label("IL-5 production rate by activated EOS (pM/h/10^6 cell)")   # Table S8 #35
    ksyn_il13 <- fixed(1.87e-5)       ; label("IL-13 production rate by activated EOS (pM/h/10^6 cell)")  # Table S8 #36
    kmigr_bld_aw <- fixed(7.40e-4)    ; label("EOS chemotaxis base rate, blood to airway (1/h)")  # Table S8 #37
    ktr_aw <- fixed(0.244)            ; label("Airway-to-blood transport rate for cytokines (L/h)")  # Table S8 #38

    # === Healthy steady-state anchors (Table S6); feed Eq. S42 only ===
    # Cytokines converted from pg/mL to pM (eotaxin Mr 10 kDa: pM = pg/mL x 0.1;
    # periostin Mr assumed 93 kDa: pM = pg/mL x 0.010753 -- see Errata).
    etxn_aw_ss <- fixed(15.86)        ; label("Healthy airway eotaxin steady state, 158.6 pg/mL (pM)")   # Table S6
    etxn_bld_ss <- fixed(8.0)         ; label("Healthy blood eotaxin steady state, 80 pg/mL (pM)")       # Table S6
    pstn_aw_ss <- fixed(1.6936)       ; label("Healthy airway periostin steady state, 157.5 pg/mL (pM)") # Table S6
    pstn_bld_ss <- fixed(0.4548)      ; label("Healthy blood periostin steady state, 42.3 pg/mL (pM)")   # Table S6
    eos_bm_ss <- fixed(124.5)         ; label("Healthy bone-marrow EOS steady state (10^6 cell/L)")  # Table S6
    eos_bld_ss <- fixed(124.5)        ; label("Healthy blood EOS steady state (10^6 cell/L)")        # Table S6

    # === Antibody PK (Table S9) ===
    MW_mepo <- fixed(149200)          ; label("Mepolizumab molecular weight (g/mol)")                # Table S9
    CV_mepo <- fixed(4.15)            ; label("Mepolizumab central volume (L)")                      # Table S9
    CL_mepo <- fixed(9.69e-3)         ; label("Mepolizumab clearance (L/h)")                      # Table S9
    Kd_mepo <- fixed(0.94)            ; label("Mepolizumab-IL-5 dissociation constant (nM)")         # Table S9
    MW_tralo <- fixed(143870)         ; label("Tralokinumab molecular weight (g/mol)")               # Table S9
    CV_tralo <- fixed(2)              ; label("Tralokinumab central volume (L)")                     # Table S9
    Vp_tralo <- fixed(1.4)            ; label("Tralokinumab peripheral volume (L)")                  # Table S9
    kabs_tralo <- fixed(0.0159)       ; label("Tralokinumab SC absorption rate (1/h)")            # Table S9
    F_tralo <- fixed(0.798)           ; label("Tralokinumab SC bioavailability (fraction)")          # Table S9
    Q_tralo <- fixed(0.058333)        ; label("Tralokinumab intercompartmental clearance (L/h)")  # Table S9
    CL_tralo <- fixed(0.009167)       ; label("Tralokinumab clearance (L/h)")                     # Table S9
    Kd_tralo <- fixed(7.8)            ; label("Tralokinumab-IL-13 dissociation constant (nM)")       # Table S9

    # === Disease / treatment scenario switches (asthma defaults) ===
    # Override at rxSolve() for other scenarios: healthy = (ba_activ=1,
    # nonEos_syn_il=0); anti-IL-13 co-treatment = (antiIL13_reduce=0.85);
    # lebrikizumab/dupilumab (no PK module) = (il13_block=1).
    ba_activ <- fixed(16.2)           ; label("Other-cytokine potentiation factor; 16.2 asthma, 1 healthy (unitless)")   # Table S8 #39
    nonEos_syn_il <- fixed(44851)     ; label("Non-EOS IL-5/IL-13 synthesis capacity, 44851 asthma / 0 healthy (10^6 cell)")  # Table S8 #32
    antiIL13_reduce <- fixed(1)       ; label("Anti-IL-13 reduction of potentiation and non-EOS synthesis; 0.85 under anti-IL-13, else 1 (fraction)")  # supplement Eq. S54
    il13_block <- fixed(0)            ; label("Forced fractional IL-13 blockade for antibodies without a PK module (0-1); lebrikizumab/dupilumab = 1 (fraction)")  # supplement Section 3
  })

  model({
    # ===== Disease/treatment-adjusted regulators =====
    ba <- ba_activ * antiIL13_reduce
    nonEos <- nonEos_syn_il * antiIL13_reduce

    # ===== Antibody plasma concentrations and free-cytokine fractions =====
    # mepo_central / tralo_central are amounts (mg); divide by volume for mg/L.
    cmepo <- mepo_central / CV_mepo
    ctralo <- tralo_central / CV_tralo
    # Convert mg/L to nM (MW g/mol): nM = (mg/L)/MW * 1e6.
    cmepo_nM <- cmepo / MW_mepo * 1e6
    ctralo_nM <- ctralo / MW_tralo * 1e6
    # Free (unbound, biologically active) cytokine fraction (Eqs. S46, S52).
    frac_il5 <- 1 - cmepo_nM / (cmepo_nM + Kd_mepo)
    frac_il13 <- (1 - il13_block) * (1 - ctralo_nM / (ctralo_nM + Kd_tralo))

    # Free cytokine levels used in all effect functions (Eqs. S47, S53).
    # Distribution/elimination ODEs below use the TOTAL cytokine state.
    il5bm_f <- il5bm * frac_il5
    il5bld_f <- il5bld * frac_il5
    il5aw_f <- il5aw * frac_il5
    il13bld_f <- il13bld * frac_il13
    il13aw_f <- il13aw * frac_il13

    # ===== Six parameters expressed from the healthy steady state (Eq. S42) =====
    # Evaluated at the healthy potentiation (ba = 1), per the supplement.
    kel_etxn <- ktr_aw * etxn_aw_ss / (etxn_bld_ss * v_plasma)
    kel_pstn <- ktr_aw * pstn_aw_ss / (pstn_bld_ss * v_plasma)
    ksyn_etxn <- etxn_aw_ss * (ktr_aw / v_airway + q_sputum / v_airway + kel_etxn)
    ksyn_pstn <- pstn_aw_ss * (ktr_aw / v_airway + q_sputum / v_airway + kel_pstn)
    # kmigr_bm_bld derived from the TOTAL (inactive+active) blood-EOS balance of
    # Eqs. S11+S13, where activation (Vact_bld) and deactivation (Vinact_bld)
    # cancel. The printed Eq. S42 instead solves the inactive balance S41 with
    # the deactivation inflow dropped, so it carries a kact*(1+...) activation
    # term; with kact = 136/hour that inflates the maturation flux ~7000x and the
    # model overshoots its own Figure 2 steady states by ~1e4. The activation
    # term does not belong in the total balance of the published recycling ODEs.
    # See the vignette Errata; an author query for the executable DBSolve model
    # is outstanding.
    kmigr_bm_bld <-
      (v_plasma / v_bone_marrow) * (eos_bld_ss / eos_bm_ss) *
        (kapop_base * (min_apop + 1) +
          kmigr_bld_aw *
            (etxn_aw_ss * Fmax_etxn_ctxs / (etxn_aw_ss + EC50_etxn_ctxs) +
              pstn_aw_ss * Fmax_pstn_ctxs / (pstn_aw_ss + EC50_pstn_ctxs)))
    kmatur_bm <- kmigr_bm_bld * eos_bm_ss

    # ===== Cytokine effect functions (Eqs. S24, S28, S31, S33) =====
    il5_matur <- 1 + il5bm_f * Fmax_il5_matur / (il5bm_f + EC50_il5_matur)

    etxn_ctxs <- etxnaw * Fmax_etxn_ctxs / (etxnaw + EC50_etxn_ctxs / ba)
    pstn_ctxs <- pstnaw * Fmax_pstn_ctxs / (pstnaw + EC50_pstn_ctxs / ba)
    il13_ctxs <- il13aw_f * Fmax_il13_ctxs / (il13aw_f + EC50_il13_ctxs / ba)
    il5_ctxs <- il5aw_f * Fmax_il5_ctxs / (il5aw_f + EC50_il5_ctxs / ba)
    eo_ctxs <- etxn_ctxs + pstn_ctxs + il13_ctxs + il5_ctxs

    etxn_act_bld <- etxnbld * Fmax_etxn_act / (etxnbld + EC50_etxn_act / ba)
    il13_act_bld <- il13bld_f * Fmax_il13_act / (il13bld_f + EC50_il13_act / ba)
    il5_act_bld <- il5bld_f * Fmax_il5_act / (il5bld_f + EC50_il5_act / ba)
    eo_act_bld <- 1 + etxn_act_bld + il13_act_bld + il5_act_bld

    etxn_act_aw <- etxnaw * Fmax_etxn_act / (etxnaw + EC50_etxn_act / ba)
    il13_act_aw <- il13aw_f * Fmax_il13_act / (il13aw_f + EC50_il13_act / ba)
    il5_act_aw <- il5aw_f * Fmax_il5_act / (il5aw_f + EC50_il5_act / ba)
    eo_act_aw <- 1 + etxn_act_aw + il13_act_aw + il5_act_aw

    kapop_bld <- kapop_base * (min_apop + 1 / (il13bld_f / il13_apop + il5bld_f / il5_apop + 1))
    kapop_aw <- kapop_base * (min_apop + 1 / (il13aw_f / il13_apop + il5aw_f / il5_apop + 1))

    il13_syn_etxn <- 1 + il13aw_f * kil13_syn_etxn * ba
    il13_syn_pstn <- 1 + il13aw_f * kil13_syn_pstn * ba

    # ===== Reaction rates (Eqs. S15-S33). Each V includes its volume factor. =====
    # IL-5 / IL-13 synthesis by activated EOS (Eq. S15) and by non-EOS (Eq. S16)
    Vsyn_bld_il5 <- v_plasma * ksyn_il5 * eosabld
    Vsyn_aw_il5 <- v_airway * ksyn_il5 * eosaaw
    VsynBA_aw_il5 <- v_airway * ksyn_il5 * nonEos
    Vsyn_bld_il13 <- v_plasma * ksyn_il13 * eosabld
    Vsyn_aw_il13 <- v_airway * ksyn_il13 * eosaaw
    VsynBA_aw_il13 <- v_airway * ksyn_il13 * nonEos

    # Cytokine transport (Eqs. S19, S20) and elimination (Eqs. S21, S22)
    Vtr_bld_bm_il5 <- v_plasma * ktr_bone_marrow_blood_il5 * (il5bld - il5bm) - Qlymph_bm * il5bm
    Vtr_aw_bld_il5 <- ktr_aw * il5aw
    Vtr_aw_bld_il13 <- ktr_aw * il13aw
    Vtr_aw_bld_etxn <- ktr_aw * etxnaw
    Vtr_aw_bld_pstn <- ktr_aw * pstnaw
    Vel_bm_il5 <- v_bone_marrow * kel_il5 * il5bm
    Vel_bld_il5 <- v_plasma * kel_il5 * il5bld
    Vel_aw_il5 <- v_airway * kel_il5 * il5aw + q_sputum * il5aw
    Vel_bld_il13 <- v_plasma * kel_il13 * il13bld
    Vel_aw_il13 <- v_airway * kel_il13 * il13aw + q_sputum * il13aw
    Vel_bld_etxn <- v_plasma * kel_etxn * etxnbld
    Vel_aw_etxn <- v_airway * kel_etxn * etxnaw + q_sputum * etxnaw
    Vel_bld_pstn <- v_plasma * kel_pstn * pstnbld
    Vel_aw_pstn <- v_airway * kel_pstn * pstnaw + q_sputum * pstnaw

    # Eotaxin / periostin synthesis (Eq. S17)
    Vsyn_aw_etxn <- v_airway * ksyn_etxn * il13_syn_etxn
    Vsyn_aw_pstn <- v_airway * ksyn_pstn * il13_syn_pstn

    # EOS maturation, migration, activation, apoptosis (Eqs. S23-S33)
    Vmatur_bm <- v_bone_marrow * kmatur_bm * il5_matur
    Vmigr_bm_bld <- v_bone_marrow * kmigr_bm_bld * eosbm
    Vmigr_bld_aw_eo <- v_plasma * eosbld * kmigr_bld_aw * eo_ctxs
    Vmigr_bld_aw_eoa <- v_plasma * eosabld * kmigr_bld_aw * eo_ctxs
    Vact_bld <- v_plasma * eosbld * kact * eo_act_bld
    Vinact_bld <- v_plasma * eosabld * kdeact
    Vact_aw <- v_airway * eosaw * kact * eo_act_aw
    Vinact_aw <- v_airway * eosaaw * kdeact
    Vapop_bld_eo <- v_plasma * kapop_bld * eosbld
    Vapop_bld_eoa <- v_plasma * kapop_bld * eosabld
    Vapop_aw_eo <- v_airway * kapop_aw * eosaw
    Vapop_aw_eoa <- v_airway * kapop_aw * eosaaw

    # ===== ODEs (Eqs. S1-S14) =====
    d/dt(il5bld) <- (Vsyn_bld_il5 + Vtr_aw_bld_il5 - Vtr_bld_bm_il5 - Vel_bld_il5) / v_plasma
    d/dt(il5aw) <- (Vsyn_aw_il5 + VsynBA_aw_il5 - Vtr_aw_bld_il5 - Vel_aw_il5) / v_airway
    d/dt(il5bm) <- (Vtr_bld_bm_il5 - Vel_bm_il5) / v_bone_marrow
    d/dt(il13bld) <- (Vsyn_bld_il13 + Vtr_aw_bld_il13 - Vel_bld_il13) / v_plasma
    d/dt(il13aw) <- (Vsyn_aw_il13 + VsynBA_aw_il13 - Vtr_aw_bld_il13 - Vel_aw_il13) / v_airway
    d/dt(etxnaw) <- (Vsyn_aw_etxn - Vtr_aw_bld_etxn - Vel_aw_etxn) / v_airway
    d/dt(etxnbld) <- (Vtr_aw_bld_etxn - Vel_bld_etxn) / v_plasma
    d/dt(pstnaw) <- (Vsyn_aw_pstn - Vtr_aw_bld_pstn - Vel_aw_pstn) / v_airway
    d/dt(pstnbld) <- (Vtr_aw_bld_pstn - Vel_bld_pstn) / v_plasma
    d/dt(eosbm) <- (Vmatur_bm - Vmigr_bm_bld) / v_bone_marrow
    d/dt(eosbld) <- (Vmigr_bm_bld - Vmigr_bld_aw_eo - Vact_bld + Vinact_bld - Vapop_bld_eo) / v_plasma
    d/dt(eosaw) <- (Vmigr_bld_aw_eo - Vact_aw + Vinact_aw - Vapop_aw_eo) / v_airway
    d/dt(eosabld) <- (-Vmigr_bld_aw_eoa + Vact_bld - Vinact_bld - Vapop_bld_eoa) / v_plasma
    d/dt(eosaaw) <- (Vmigr_bld_aw_eoa + Vact_aw - Vinact_aw - Vapop_aw_eoa) / v_airway

    # ===== Antibody PK (Eqs. S44-S51), encoded on the amount scale =====
    # Mepolizumab: 1-compartment, IV (dose into mepo_central).
    d/dt(mepo_central) <- -(CL_mepo / CV_mepo) * mepo_central
    # Tralokinumab: 2-compartment with SC depot (dose F*amount into tralo_depot).
    d/dt(tralo_depot) <- -kabs_tralo * tralo_depot
    d/dt(tralo_central) <- kabs_tralo * tralo_depot -
      (CL_tralo / CV_tralo) * tralo_central -
      Q_tralo * (tralo_central / CV_tralo - tralo_peripheral / Vp_tralo)
    d/dt(tralo_peripheral) <- Q_tralo * (tralo_central / CV_tralo - tralo_peripheral / Vp_tralo)
    f(tralo_depot) <- F_tralo

    # ===== Seed initial conditions =====
    # Healthy anchors for eotaxin/periostin/EOS; IL-5/IL-13 start negligible.
    # These are NOT the fitted asthmatic steady state -- equilibrate the system
    # (>= ~20000 hours with the asthma switches on) before applying drug. See
    # the vignette's steady-state section.
    etxnaw(0) <- 15.86
    etxnbld(0) <- 8.0
    pstnaw(0) <- 1.6936
    pstnbld(0) <- 0.4548
    eosbm(0) <- 124.5
    eosbld(0) <- 124.5
    eosaw(0) <- 1
    eosabld(0) <- 1
    eosaaw(0) <- 1

    # ===== Algebraic observation outputs =====
    eostot_bld <- eosbld + eosabld
    eostot_aw <- eosaw + eosaaw
    cmepo_out <- cmepo
    ctralo_out <- ctralo
  })
}
