Stodtmann_2021_elagolix <- function() {
  description <- paste(
    "QSP. Elagolix dose-estradiol model coupled to the Peterson-Riggs",
    "calcium-homeostasis and bone-remodelling systems pharmacology model",
    "with the Riggs 2012 estrogen extension, predicting lumbar spine bone",
    "mineral density (BMD) and the bone-turnover markers serum CTX",
    "(resorption) and P1NP (formation) in premenopausal women with",
    "endometriosis. An empirical shifted/scaled-logit function of the total",
    "daily elagolix dose gives the average serum estradiol (E2) level; E2",
    "relative to its untreated level is mapped to a fractional estrogen",
    "effect through the Riggs 2012 sigmoid scaling function, which acts on",
    "latent and active TGF-beta, responding osteoblasts, osteoblast",
    "apoptosis and the renal tubular calcium-reabsorption maximum of the",
    "29-state calcium / PTH / calcitriol / phosphate / RANK-RANKL-OPG /",
    "osteoblast-osteoclast / RUNX2-CREB-BCL2 backbone. Lumbar spine BMD",
    "follows an indirect-response equation driven by relative osteoblast",
    "(formation) and osteoclast (resorption) activity. Deterministic",
    "typical-value model: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Stodtmann S, Nader A, Polepally AR, Suleiman AA, Winzenborg I,",
    "Noertersheuser P, Ng J, Mostafa NM, Shebley M. Validation of a",
    "quantitative systems pharmacology model of calcium homeostasis using",
    "elagolix Phase 3 clinical trial data in women with endometriosis.",
    "Clin Transl Sci. 2021;14:1611-1619. doi:10.1111/cts.13040.",
    "The dose-E2 model (equation 3, Table 2) is from that paper. The QSP",
    "model was applied there without modification from Riggs MM, Bennetts",
    "M, van der Graaf PH, Martin SW. Integrated pharmacometrics and systems",
    "pharmacology model-based analyses to guide GnRH receptor modulator",
    "development for management of endometriosis. CPT Pharmacometrics Syst",
    "Pharmacol. 2012;1:e11. doi:10.1038/psp.2012.10, which supplies the",
    "estrogen effects (equations 2-5), the E2 scaling function (equation 6)",
    "and the lumbar spine BMD equation (equation 7). Riggs 2012 in turn",
    "fixes every other system value to Peterson MC, Riggs MM. Bone.",
    "2010;46(1):49-63. doi:10.1016/j.bone.2009.08.053; those backbone",
    "equations and values are transcribed from the authors' open-source",
    "release of the same model, https://github.com/metrumresearchgroup/OpenBoneMin,",
    "file inst/OpenBoneMin.cpp at commit b3d59bfc (2026-01-26), whose",
    "estrogen block carries the Riggs 2012 extension. Differences between",
    "the printed Riggs 2012 values and the code are listed in the",
    "validation vignette.",
    sep = " "
  )
  vignette <- "Stodtmann_2021_elagolix"

  # State names. The source implementation uses single-letter names for many
  # states (P, B, T, R, S, Q, O, N, M, L), several of which are unusable in
  # rxode2 (`T` collides with TRUE, `t` is reserved for time) and none of
  # which is self-describing. Each has been renamed to a descriptive symbol;
  # the mapping to the OpenBoneMin.cpp name is given on every compartmentData
  # entry and reproduced as a table in the validation vignette.
  paper_specific_compartments <- c(
    "PTH",
    "PTpool",
    "PThypertrophy",
    "calcitriol",
    "alphaOHase",
    "plasmaCa",
    "ECCPhos",
    "PhosGut",
    "IntraPO",
    "gutCa",
    "gutCaAbsorp",
    "HAp",
    "boneCaExch",
    "boneCaNonExch",
    "OBfast",
    "OBslow",
    "OC",
    "ROB",
    "TGFB",
    "TGFBact",
    "RANKL",
    "RANK",
    "RANK_RANKL",
    "OPG",
    "OPG_RANKL",
    "RX2",
    "CREB",
    "BCL2",
    "BMDls",
    "urineCa"
  )
  paper_specific_parameters <- c(
    "e2slope",
    "le2max",
    "le2min",
    "e2ref",
    "e2frac50",
    "e2gam",
    "tgfb_gam",
    "tgfbact_gam",
    "rob_gam",
    "e2_scale_pic_b1",
    "max_tmestkid",
    "k_boneCaNonExch_boneCaExch",
    "k_gutCa_plasmaCa_passive",
    "f_ca_absorbed_max",
    "k_turnover_gut_ca_absorption_min",
    "k_turnover_gut_ca_absorption_max",
    "k_PhosGut_ECCPhos",
    "k_IntraPO_ECCPhos",
    "conc_threshold_phosphate_reabsorption",
    "k_turnover_pt_pool",
    "kdiff_osteoclast",
    "pow_osteoblast_bmd_formation",
    "pow_osteoclast_bmd_elimination"
  )

  # There is no drug compartment: the dose-E2 model is a steady-state
  # function of the total daily elagolix dose, supplied as the time-varying
  # covariate DOSE_ELAGOLIX_MGD. The model has no dosing compartment.
  dosing <- character(0)

  units <- list(
    time = "h",
    dosing = "mg/day (total daily elagolix dose, supplied as a covariate)",
    concentration = "pg/mL (estradiol); pmol/L (PTH, calcitriol); mmol/L (calcium, phosphate)"
  )

  # analyte / units / specimen are `verified = TRUE` where the source states
  # the moiety and its units explicitly -- for the states Riggs 2012 writes
  # out (equations 2-5, 7) that is that paper; for the rest it is the $INIT
  # and [ODE] blocks of OpenBoneMin.cpp, whose comments name the moiety and
  # unit of every state. `verified = FALSE` marks the states whose
  # biological matrix had to be inferred because neither source names one.
  compartmentData <- list(
    PTH = list(analyte = "parathyroid hormone", units = "pmol", specimen = "plasma", verified = TRUE), # obm PTH
    PTpool = list(
      analyte = "parathyroid gland PTH-production capacity",
      units = "fraction of maximal",
      specimen = "tissue",
      verified = TRUE
    ), # obm S
    PThypertrophy = list(
      analyte = "parathyroid gland hypertrophy factor",
      units = "ratio to baseline",
      specimen = "tissue",
      verified = TRUE
    ), # obm PTmax
    calcitriol = list(
      analyte = "calcitriol (1,25-dihydroxyvitamin D3)",
      units = "pmol",
      specimen = "plasma",
      verified = TRUE
    ), # obm B
    alphaOHase = list(
      analyte = "renal 1-alpha-hydroxylase",
      units = "pmol/h equivalent",
      specimen = "tissue",
      verified = TRUE
    ), # obm AOH
    plasmaCa = list(analyte = "calcium", units = "mmol", specimen = "plasma", verified = TRUE), # obm P
    ECCPhos = list(analyte = "inorganic phosphate", units = "mmol", specimen = "plasma", verified = TRUE), # obm ECCPhos
    PhosGut = list(
      analyte = "dietary inorganic phosphate",
      units = "mmol",
      specimen = "administration site",
      verified = TRUE
    ), # obm PhosGut
    IntraPO = list(analyte = "intracellular inorganic phosphate", units = "mmol", specimen = "tissue", verified = TRUE), # obm IntraPO
    gutCa = list(analyte = "dietary calcium", units = "mmol", specimen = "administration site", verified = TRUE), # obm T
    gutCaAbsorp = list(
      analyte = "calcitriol-dependent intestinal calcium-absorption capacity",
      units = "fraction of maximal",
      specimen = "not applicable",
      verified = TRUE
    ), # obm R
    HAp = list(
      analyte = "bone hydroxyapatite deposition capacity",
      units = "ratio to baseline",
      specimen = "tissue",
      verified = TRUE
    ), # obm HAp
    boneCaExch = list(
      analyte = "immediately exchangeable bone calcium",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ), # obm Q
    boneCaNonExch = list(
      analyte = "non-immediately-exchangeable bone calcium",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ), # obm Qbone
    OBfast = list(analyte = "fast-turnover osteoblasts", units = "pmol/L", specimen = "tissue", verified = FALSE), # obm OBfast
    OBslow = list(analyte = "slow-turnover osteoblasts", units = "pmol/L", specimen = "tissue", verified = FALSE), # obm OBslow
    OC = list(analyte = "active osteoclasts", units = "pmol/L", specimen = "tissue", verified = FALSE), # obm OC
    ROB = list(analyte = "responding osteoblasts", units = "pmol/L", specimen = "tissue", verified = FALSE), # obm ROB1
    TGFB = list(
      analyte = "latent transforming growth factor beta",
      units = "pmol/L",
      specimen = "tissue",
      verified = FALSE
    ), # obm TGFB
    TGFBact = list(
      analyte = "active transforming growth factor beta",
      units = "pmol/L",
      specimen = "tissue",
      verified = FALSE
    ), # obm TGFBact
    RANKL = list(analyte = "free RANK ligand", units = "pmol/L", specimen = "tissue", verified = TRUE), # obm L
    RANK = list(analyte = "free RANK receptor", units = "pmol/L", specimen = "tissue", verified = TRUE), # obm RNK
    RANK_RANKL = list(analyte = "RANK-RANK-ligand complex", units = "pmol/L", specimen = "tissue", verified = TRUE), # obm M
    OPG = list(analyte = "free osteoprotegerin", units = "pmol/L", specimen = "tissue", verified = TRUE), # obm O
    OPG_RANKL = list(
      analyte = "osteoprotegerin-RANK-ligand complex",
      units = "pmol/L",
      specimen = "tissue",
      verified = TRUE
    ), # obm N
    RX2 = list(analyte = "RUNX2 transcription factor", units = "arbitrary", specimen = "tissue", verified = TRUE), # obm RX2
    CREB = list(
      analyte = "cAMP response element-binding protein",
      units = "arbitrary",
      specimen = "tissue",
      verified = TRUE
    ), # obm CREB
    BCL2 = list(analyte = "B-cell lymphoma 2 protein", units = "arbitrary", specimen = "tissue", verified = TRUE), # obm BCL2
    BMDls = list(
      analyte = "lumbar spine bone mineral density",
      units = "ratio to baseline",
      specimen = "not applicable",
      verified = TRUE
    ), # obm BMDls
    urineCa = list(analyte = "cumulative excreted calcium", units = "mmol", specimen = "urine", verified = TRUE) # obm UCA
  )

  covariateData <- list(
    DOSE_ELAGOLIX_MGD = list(
      description = paste(
        "Total daily elagolix dose (mg/day): 150 for 150 mg once daily, 400",
        "for 200 mg twice daily, 0 for placebo or after treatment stops.",
        "Time-varying; the dose-E2 model treats estradiol as being at the",
        "steady state of the current daily dose."
      ),
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "'DailyDose' in Stodtmann 2021 equation 3 ('the total daily dose",
        "for elagolix'). The fitted range is 0-600 mg/day (Figure 1)."
      ),
      source_name = "DailyDose"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA,
    n_studies = 6,
    age_range = "premenopausal adult women (individual demographics not reported in this paper)",
    sex_female_pct = 100,
    disease_state = paste(
      "Premenopausal women: healthy volunteers (phase 1), women with heavy",
      "menstrual bleeding associated with uterine fibroids (phase 2b) and",
      "women with moderate to severe endometriosis-associated pain (phase 3",
      "EM-I, EM-II and their extensions EM-III, EM-IV)."
    ),
    dose_range = paste(
      "Elagolix 100/150/200 mg once daily, 100/200/300 mg twice daily and",
      "600 mg once daily (total daily dose 0-600 mg) for the dose-E2 fit;",
      "150 mg once daily and 200 mg twice daily for up to 12 months with",
      "6 months post-treatment follow-up in the phase 3 validation."
    ),
    regions = "multinational (phase 3 Elaris EM program)",
    notes = paste(
      "The dose-E2 model was fit by weighted nonlinear least squares to",
      "mean E2 levels from all six studies of Table 1 (weights = cohort",
      "size, with extra weight on the intensively sampled phase 1 study);",
      "the number of subjects is not stated in the paper. The QSP model",
      "was NOT fitted to these data: all bone parameters are fixed at the",
      "published Riggs 2012 / Peterson-Riggs 2010 system values, and the",
      "phase 3 lumbar spine BMD, CTX and P1NP data served as external",
      "validation."
    )
  )

  ini({
    # =====================================================================
    # Time unit is hours (the OpenBoneMin convention). Provenance tags used
    # in the trailing comments:
    #   "Stodtmann eq 3 / Table 2" -- Stodtmann 2021 dose-E2 model
    #   "Riggs 2012 ..."           -- Riggs MM et al. CPT:PSP 2012;1:e11
    #   "obm:NNN"                  -- line NNN of inst/OpenBoneMin.cpp in
    #                                 github.com/metrumresearchgroup/OpenBoneMin
    #                                 (commit b3d59bfc), the authors' release
    #                                 of the Peterson-Riggs model including
    #                                 the Riggs 2012 estrogen block.
    #
    # Only the three dose-E2 parameters were estimated in Stodtmann 2021;
    # every QSP value was applied unchanged from Riggs 2012 and its
    # Peterson-Riggs backbone and is therefore fixed().
    # =====================================================================

    # ---- Dose-E2 model, Stodtmann 2021 equation 3 and Table 2 -------------
    e2slope <- 0.00894 ; label("Slope of the logit dose-E2 relationship (1/(mg/day))")  # Stodtmann Table 2 'Slope' = 0.00894
    le2max  <- 5.20    ; label("Log upper bound of estradiol, E2max (pg/mL)")       # Stodtmann Table 2 'Log(E2max)' = 5.20
    le2min  <- 2.14    ; label("Log lower bound of estradiol, E2min (pg/mL)")       # Stodtmann Table 2 'Log(E2min)' = 2.14

    # ---- E2 scaling function, Riggs 2012 equation 6 -----------------------
    e2ref    <- fixed(100)  ; label("Typical untreated estradiol that defines the E2 fraction (pg/mL)")  # Riggs 2012 p 2 'typical baseline E2 of ~100 pg/ml'
    e2frac50 <- fixed(0.15) ; label("E2 fraction of untreated level giving half-maximal estrogen effect (unitless)")  # Riggs 2012 eq (6)
    e2gam    <- fixed(2.1)  ; label("Hill exponent of the E2 scaling function (unitless)")                             # Riggs 2012 eq (6)

    # ---- Estrogen effects on the bone model, Riggs 2012 eqs 2-5 -----------
    # Riggs 2012 prints these four exponents; OpenBoneMin carries 0.0374,
    # 0.045273, 0.16 and 0.0000116832. The printed values govern (see the
    # vignette: the printed 0.075 reproduces Stodtmann 2021 Table 3 better).
    tgfb_gam      <- fixed(0.075)    ; label("Exponent of 1/E on latent TGF-beta production, theta_TGFb,latent (unitless)")  # Riggs 2012 p 4 = 0.075 (obm:210 = 0.0374)
    tgfbact_gam   <- fixed(0.045)    ; label("Exponent of E on latent-to-active TGF-beta conversion, theta_TGFb,active (unitless)")  # Riggs 2012 p 4 = 0.045 (obm:211 = 0.045273)
    rob_gam       <- fixed(0.16)     ; label("Exponent of 1/E on responding-osteoblast production, theta_ROB (unitless)")  # Riggs 2012 p 4 = 0.16; obm:212
    e2_scale_pic_b1 <- fixed(0.000012) ; label("Exponent of 1/E on the active-osteoblast apoptosis rate, theta_OB (unitless)")  # Riggs 2012 p 4 = 0.000012 (obm:181 = 0.0000116832)
    max_tmestkid <- fixed(0.923737)   ; label("Renal tubular calcium-reabsorption maximum at a 90% estrogen reduction, as a fraction of baseline (unitless)")  # obm:214; Riggs 2012 p 4 '~8% decline ... with a 90% estrogen reduction'

    # ---- Renal function ---------------------------------------------------
    gfr_ml_min   <- fixed(100)    ; label("Glomerular filtration rate, constant (mL/min)")    # obm:263 (GFR = 100/16.667 L/h; GFRdelta = 0 at obm:218)
    ml_min_per_l_h <- fixed(16.667) ; label("Conversion from mL/min to L/h (mL/min/(L/h))")   # obm:263

    # ---- Distribution volume ---------------------------------------------
    v_extracellular <- fixed(14.0) ; label("Extracellular fluid volume, shared by PTH, calcium, phosphate and calcitriol (L)")  # obm:54

    # ---- Baseline (t = 0) state values, the upstream steady state --------
    # These double as the reference values that many of the model's
    # normalised feedback terms divide by, so they are parameters rather
    # than literals in model().
    pthinit        <- fixed(53.90)      ; label("Baseline plasma PTH amount (pmol)")                       # obm:225
    pt_pool_init     <- fixed(0.50)       ; label("Baseline parathyroid gland pool; fraction of maximal (fraction)")   # obm:226
    pt_hyper_init    <- fixed(1.00)       ; label("Baseline parathyroid gland hypertrophy (unitless)")          # obm:227
    ctriol_init     <- fixed(1260.0)     ; label("Baseline plasma calcitriol amount (pmol)")                # obm:228
    aoh_init_factor  <- fixed(10.0)       ; label("Divisor giving baseline 1-alpha-hydroxylase from baseline calcitriol (unitless)")  # obm:42
    cainit         <- fixed(32.90)      ; label("Baseline plasma calcium amount (mmol)")                   # obm:229
    ecc_phos_init    <- fixed(16.8)       ; label("Baseline extracellular phosphate amount (mmol)")          # obm:230
    gutcainit      <- fixed(1.58471)    ; label("Baseline gut calcium amount (mmol)")                      # obm:231
    gut_ca_abs_init   <- fixed(0.50)       ; label("Baseline calcitriol-dependent gut calcium absorption capacity (fraction)")  # obm:232
    hapinit        <- fixed(1.00)       ; label("Baseline hydroxyapatite deposition capacity (unitless)")     # obm:233
    phos_gut_init    <- fixed(0.839)      ; label("Baseline dietary phosphate amount in gut (mmol)")         # obm:234
    intra_po_init    <- fixed(3226.0)     ; label("Baseline intracellular phosphate amount (mmol)")          # obm:235
    ocinit         <- fixed(0.00115398) ; label("Baseline active osteoclasts (pmol/L)")                    # obm:236
    robinit        <- fixed(0.00104122) ; label("Baseline responding osteoblasts (pmol/L)")                # obm:237
    ranklinit      <- fixed(0.40)       ; label("Baseline free RANK ligand (pmol/L)")                      # obm:238
    rankinit       <- fixed(10.0)       ; label("Baseline free RANK (pmol/L)")                             # obm:239
    opginit        <- fixed(4.0)        ; label("Baseline free osteoprotegerin (pmol/L)")                  # obm:240
    bone_ca_exch_init <- fixed(100.0)      ; label("Baseline immediately exchangeable bone calcium (mmol)")   # obm:241
    bone_ca_non_exch_init <- fixed(24900.0) ; label("Baseline non-exchangeable bone calcium (mmol)")           # obm:242
    rx2init        <- fixed(10.0)       ; label("Baseline RUNX2 (unitless)")                        # obm:243
    crebinit       <- fixed(10.0)       ; label("Baseline CREB (unitless)")                         # obm:244
    bcl2init       <- fixed(100.0)      ; label("Baseline BCL-2, the product of baseline RUNX2 and CREB (unitless)")  # obm:245
    bmd_ls_init      <- fixed(1.0)        ; label("Baseline lumbar spine bone mineral density; ratio to baseline (unitless)")            # obm:260
    ob0_total         <- fixed(0.00501324) ; label("Baseline total osteoblasts (pmol/L)")                     # obm:49
    frac_obfast     <- fixed(0.797629)   ; label("Fraction of baseline osteoblasts in the fast-turnover pool (unitless)")     # obm:154
    rbase_tgfb_active           <- fixed(0.228142)   ; label("Baseline active TGF-beta concentration, also the baseline Pic feedback value (pmol/L)")  # obm:148
    tgfbscale      <- fixed(1000.0)     ; label("Ratio of baseline latent to baseline active TGF-beta (unitless)")           # obm:36, obm:308

    # ---- Calcium fluxes: bone, gut, kidney -------------------------------
    caday      <- fixed(88.0)     ; label("Daily calcium turnover between plasma and the exchangeable bone pool (mmol/day)")  # obm:55
    frac_j14    <- fixed(0.107763) ; label("Osteoclast-dependent fraction of calcium flux from bone to plasma (unitless)")     # obm:57
    j14ocmax   <- fixed(0.543488) ; label("Maximal osteoclast-driven bone-to-plasma calcium flux term (1/h)")                 # obm:58
    j14ocgam   <- fixed(1.6971)   ; label("Hill exponent of the osteoclast effect on bone-to-plasma calcium flux (unitless)") # obm:59
    frac_j15    <- fixed(0.114376) ; label("Hydroxyapatite-dependent fraction of calcium flux from plasma to bone (unitless)") # obm:60
    k_boneCaNonExch_boneCaExch       <- fixed(0.0000244437) ; label("Rate constant for calcium transfer from non-exchangeable to exchangeable bone (1/h)")  # obm:87
    hapmrt     <- fixed(3.60609)  ; label("Mean residence time of the hydroxyapatite deposition-capacity signal (h)")         # obm:88
    capratio   <- fixed(0.464)    ; label("Molar ratio of phosphate to calcium in hydroxyapatite (unitless)")                 # obm:300, obm:377
    oral_ca     <- fixed(1.002291667) ; label("Oral calcium intake rate, 24.055 mmol/day (mmol/h)")                            # obm:134 (24.055/24)
    vmax_gut_ca_absorption        <- fixed(0.9)      ; label("Maximal saturable gut-to-plasma calcium transfer rate (1/h)")                      # obm:133
    rbase_k_gut_ca_absorption       <- fixed(0.105929) ; label("Fraction of the maximal gut-to-plasma calcium rate attained at baseline gut calcium (unitless)")  # obm:135
    km_gut_ca_absorption        <- fixed(0.75)     ; label("Half-saturation gut calcium amount for calcitriol-dependent absorption (mmol)")    # obm:131
    k_gutCa_plasmaCa_passive        <- fixed(0.0495)   ; label("First-order passive gut-to-plasma calcium transfer rate constant (1/h)")           # obm:132
    f_ca_absorbed_max        <- fixed(0.909359) ; label("Maximal fraction of an oral calcium dose absorbed (unitless)")                     # obm:136
    hill_ca_absorbed_fraction        <- fixed(4.0)      ; label("Hill exponent of gut calcium-absorption capacity on the absorbed fraction (unitless)")  # obm:137
    k_turnover_gut_ca_absorption_min        <- fixed(0.003)    ; label("Minimal turnover rate constant of gut calcium-absorption capacity (1/h)")          # obm:110
    k_turnover_gut_ca_absorption_max        <- fixed(0.037)    ; label("Maximal turnover rate constant of gut calcium-absorption capacity (1/h)")          # obm:111
    ec50_calcitriol_gut_ca_absorption        <- fixed(90.0)     ; label("Calcitriol concentration at half-maximal effect on gut calcium-absorption capacity (pmol/L)")  # obm:112
    capogam    <- fixed(1.0)      ; label("Hill exponent of calcitriol on gut calcium-absorption capacity (unitless)")        # obm:113
    reabs50    <- fixed(1.57322)  ; label("Plasma calcium concentration at half-maximal renal tubular reabsorption (mmol/L)") # obm:105
    emax_pth_ca_reabsorption        <- fixed(1.06147)  ; label("Maximal fold-effect of PTH on renal calcium reabsorption (unitless)")              # obm:82
    emax_calcitriol_ca_excretion         <- fixed(2.0)      ; label("Maximal fold-effect of calcitriol on renal calcium excretion (unitless)")          # obm:106
    ec50_calcitriol_ca_excretion         <- fixed(90.0)     ; label("Calcitriol concentration at half-maximal effect on renal calcium excretion (pmol/L)")  # obm:107
    ca_filt_fu   <- fixed(0.6)      ; label("Fraction of plasma calcium unbound and available for glomerular filtration (unitless)")  # obm:447
    ca_filt_pth_dep <- fixed(0.5)    ; label("Fraction of filtered calcium reabsorbed by the PTH-dependent route (unitless)")    # obm:447
    reabs_max_slope <- fixed(0.3)   ; label("Slope of maximal tubular calcium reabsorption on filtration rate (unitless)")      # obm:453
    reabs_max_int <- fixed(0.149997) ; label("Intercept of maximal tubular calcium reabsorption (mmol/h)")                      # obm:453

    # ---- Phosphate --------------------------------------------------------
    oral_phos     <- fixed(0.4375)   ; label("Oral phosphate intake rate, 10.5 mmol/day (mmol/h)")                            # obm:116 (10.5/24)
    frac_phos_abs  <- fixed(0.7)      ; label("Fraction of dietary phosphate absorbed (unitless)")                             # obm:117 (F12)
    k_PhosGut_ECCPhos          <- fixed(0.365)    ; label("First-order rate constant of phosphate absorption from gut (1/h)")              # obm:115
    cl_phosphate_ECCPhos_IntraPO          <- fixed(51.8)     ; label("Rate constant for phosphate movement from extracellular to intracellular pool (L/h)")  # obm:118
    k_IntraPO_ECCPhos          <- fixed(0.019268) ; label("Rate constant for phosphate movement from intracellular to extracellular pool (1/h)")  # obm:119
    conc_threshold_phosphate_reabsorption          <- fixed(1.142)    ; label("Renal tubular phosphate reabsorption threshold concentration (mmol/L)")         # obm:114
    phos_filt_frac <- fixed(0.88)     ; label("Fraction of plasma phosphate available for glomerular filtration (unitless)")   # obm:487
    phos_base     <- fixed(1.2)      ; label("Baseline extracellular phosphate concentration (mmol/L)")                       # obm:419, obm:429
    phos_eff0     <- fixed(1.52493)  ; label("Effect of phosphate on 1-alpha-hydroxylase at zero phosphate (unitless)")       # obm:100
    phos_eff50    <- fixed(1.3021)   ; label("Phosphate concentration at half-maximal inhibition of 1-alpha-hydroxylase (mmol/L)")  # obm:101
    phos_eff_gam   <- fixed(8.25229)  ; label("Hill exponent of phosphate inhibition of 1-alpha-hydroxylase (unitless)")       # obm:102
    po4inh_pthgam <- fixed(0.0)      ; label("Hill exponent of the direct phosphate effect on 1-alpha-hydroxylase, not activated in this model (unitless)")  # obm:103

    # ---- PTH, parathyroid gland, calcitriol -------------------------------
    kout        <- fixed(7.142857143) ; label("First-order PTH elimination rate constant (1/h)")  # obm:142 (100/14)
    ksyn_pth_max         <- fixed(6249.09)  ; label("CaSR feedback on PTH secretion at zero calcium (pmol/h)")  # obm:143
    hill_ca_pth_secretion         <- fixed(11.7387)  ; label("Hill exponent of the CaSR feedback on PTH secretion (unitless)")  # obm:144
    ksyn_pth_min         <- fixed(96.25)    ; label("CaSR feedback on PTH secretion at infinite calcium (pmol/h)")  # obm:145
    spthbase    <- fixed(385.0)    ; label("PTH secretion rate at baseline, used to back-solve the calcium-sensing-receptor half-saturation constant (pmol/h)")  # obm:568
    k_turnover_pt_pool         <- fixed(0.01)     ; label("Scale of the calcitriol effect on parathyroid gland pool turnover (1/h)")        # obm:108
    slope_calcitriol_pt_pool         <- fixed(0.03)     ; label("Scale factor inside the tanh of the parathyroid pool feedback (L/pmol)")         # obm:109
    sca_eff_gam   <- fixed(0.9)      ; label("Hill exponent of calcium on the parathyroid pool calcitriol set-point (unitless)")  # obm:99
    ctriol_set_pt <- fixed(90.0)     ; label("Calcitriol set-point of the parathyroid pool feedback at baseline calcium (pmol/L)")  # obm:476
    ptout       <- fixed(0.0001604) ; label("First-order turnover rate constant of parathyroid gland hypertrophy (1/h)")     # obm:141
    ctriol_max   <- fixed(4.1029)   ; label("Parathyroid hypertrophy drive at zero calcitriol (unitless)")  # obm:139
    ctriol_min   <- fixed(0.9)      ; label("Parathyroid hypertrophy drive at infinite calcitriol (unitless)")  # obm:140
    ctriol_ptgam <- fixed(12.5033)  ; label("Hill exponent of calcitriol on parathyroid hypertrophy (unitless)")  # obm:138
    kdeg_alpha_hydroxylase         <- fixed(0.05)     ; label("First-order elimination rate constant of 1-alpha-hydroxylase (1/h)")             # obm:83
    ksyn_alpha_hydroxylase_max         <- fixed(6.3)      ; label("Maximal 1-alpha-hydroxylase production rate (pmol/h)")                           # obm:84
    ec50_pth_alpha_hydroxylase         <- fixed(1.54865)  ; label("PTH concentration at half-maximal 1-alpha-hydroxylase production (pmol/L)")      # obm:85
    alph_ohgam   <- fixed(0.111241) ; label("Hill exponent of PTH on 1-alpha-hydroxylase production (unitless)")              # obm:86
    kel_calcitriol         <- fixed(0.10)     ; label("First-order calcitriol elimination rate constant (1/h)")                         # obm:104

    # ---- Bone cells: TGF-beta, osteoblast and osteoclast control ----------
    kdiff_osteoclast          <- fixed(0.02916666667) ; label("Osteoclast and precursor differentiation rate constant, 0.7/day (1/h)")     # obm:63 (0.7/24)
    kdeath_osteoblast          <- fixed(0.000605516) ; label("Baseline osteoblast elimination rate constant (1/h)")                         # obm:152
    kout_tgf0    <- fixed(0.0000298449) ; label("Baseline first-order elimination rate constant of latent TGF-beta (1/h)")    # obm:65
    kout_tgfgam  <- fixed(0.919131) ; label("Hill exponent of latent TGF-beta on its own elimination (unitless)")             # obm:66
    obtgf_gam    <- fixed(0.0111319) ; label("Hill exponent of osteoblasts on latent TGF-beta production (unitless)")         # obm:64
    octgf_gam    <- fixed(0.593891) ; label("Hill exponent of osteoclasts on TGF-beta activation (unitless)")                 # obm:67
    emax_pic_rob  <- fixed(3.9745)   ; label("Maximal active-TGF-beta effect on responding-osteoblast production (unitless)")  # obm:68
    picrobgam   <- fixed(1.80968)  ; label("Hill exponent of active TGF-beta on responding-osteoblast production (unitless)") # obm:69
    frac_pic_rob  <- fixed(0.883824) ; label("Baseline fraction of the responding-osteoblast TGF-beta effect that is ligand independent (unitless)")  # obm:70
    emax_pic_ob   <- fixed(0.251636) ; label("Maximal active-TGF-beta effect on osteoblast differentiation (unitless)")        # obm:73
    picobgam    <- fixed(0.122313) ; label("Hill exponent of active TGF-beta on osteoblast differentiation (unitless)")      # obm:71
    frac_pic_ob   <- fixed(0.000244818) ; label("Baseline fraction of the osteoblast-differentiation TGF-beta effect that is ligand independent (unitless)")  # obm:72
    emax_pic_oc   <- fixed(1.9746)   ; label("Maximal active-TGF-beta effect on osteoclast differentiation (unitless)")        # obm:77
    picocgam    <- fixed(1.0168)   ; label("Hill exponent of active TGF-beta on osteoclast differentiation (unitless)")      # obm:79
    frac_pic_oc   <- fixed(0.878215) ; label("Baseline fraction of the osteoclast-differentiation TGF-beta effect that is ligand independent (unitless)")  # obm:78
    e0meff      <- fixed(0.388267) ; label("RANK-RANKL-complex effect on osteoclast formation at zero complex (unitless)")   # obm:74
    emax_meff_oc  <- fixed(3.15667)  ; label("Maximal RANK-RANKL-complex effect on osteoclast formation (unitless)")           # obm:75
    kin_ocgam    <- fixed(8.53065)  ; label("Hill exponent of the RANK-RANKL complex on osteoclast formation (unitless)")     # obm:76
    moc_ratio_gam <- fixed(0.603754) ; label("Hill exponent of the RANK-RANKL-complex-to-osteoclast ratio on bone calcium release (unitless)")  # obm:62
    picobgamkb  <- fixed(2.92375)  ; label("Hill exponent of active TGF-beta on osteoblast apoptosis (unitless)")            # obm:120
    mult_pic_ob_kb <- fixed(3.11842)  ; label("Osteoblast-apoptosis TGF-beta effect at zero active TGF-beta, as a multiple of Pic0 (unitless)")  # obm:121
    frac_pic_0kb  <- fixed(0.764028) ; label("Osteoblast-apoptosis TGF-beta effect at infinite active TGF-beta, as a fraction of Pic0 (unitless)")  # obm:122
    frackb      <- fixed(0.313186) ; label("Fraction of the osteoblast apoptosis rate applying to the slow-turnover pool (unitless)")  # obm:130

    # ---- RANK / RANK-ligand / osteoprotegerin axis ------------------------
    kon_opg_rankl          <- fixed(0.00000624) ; label("Association rate constant of osteoprotegerin with RANK ligand (L/pmol/h)")     # obm:50
    koff_opg_rankl          <- fixed(0.112013)   ; label("Dissociation rate constant of the osteoprotegerin-RANK-ligand complex (1/h)")  # obm:51
    kon_rank_rankl          <- fixed(0.00000624) ; label("Association rate constant of RANK with RANK ligand (L/pmol/h)")                # obm:52
    koff_rank_rankl          <- fixed(0.112013)   ; label("Dissociation rate constant of the RANK-RANK-ligand complex (1/h)")             # obm:53
    koutl       <- fixed(0.00293273) ; label("First-order elimination rate constant of free RANK ligand (1/h)")              # obm:89
    kout_rnk     <- fixed(0.00323667) ; label("First-order elimination rate constant of free RANK (1/h)")                     # obm:61
    kin_rnkgam   <- fixed(0.151825)   ; label("Hill exponent of active TGF-beta on RANK production (unitless)")               # obm:60
    kout_opg     <- fixed(15.8885)    ; label("First-order elimination rate constant of free osteoprotegerin (1/h)")          # obm:151 (kO)
    opg_pth50    <- fixed(3.85)       ; label("PTH concentration at half-maximal suppression of osteoprotegerin production (pmol/L)")  # obm:91
    osteo_effect_gam <- fixed(0.173833) ; label("Hill exponent of osteoblasts on RANK-ligand production (unitless)")           # obm:90
    emax_lpth    <- fixed(1.30721)    ; label("Maximal PTH effect on RANK-ligand production (unitless)")                      # obm:150
    e0rankl     <- fixed(3.80338)    ; label("Osteoclast survival factor at zero RANK-ligand occupancy (unitless)")          # obm:80
    emaxl       <- fixed(0.469779)   ; label("Osteoclast survival factor at maximal RANK-ligand occupancy (unitless)")       # obm:81
    lsurv_ocgam  <- fixed(3.09023)    ; label("Hill exponent of RANK-ligand occupancy on osteoclast survival (unitless)")     # obm:153
    pilscale    <- fixed(10.0)       ; label("Scale factor converting the RANK-RANK-ligand complex to the osteoclast-survival driver (unitless)")  # obm:350

    # ---- Intracellular RUNX2 / CREB / BCL-2 cascade -----------------------
    rx2kout0    <- fixed(0.693)   ; label("Baseline first-order elimination rate constant of RUNX2 (1/h)")                   # obm:92
    e0_rx2_kout   <- fixed(0.125)   ; label("RUNX2 elimination rate constant at zero PTH (1/h)")                               # obm:93
    emax_pthrx2x <- fixed(5.0)     ; label("Maximal PTH effect on the RUNX2 elimination rate constant (1/h)")                 # obm:94
    e0_creb_kin   <- fixed(0.5)     ; label("CREB production at zero PTH, as a fraction of baseline (unitless)")               # obm:95
    emax_pthcreb <- fixed(3.39745) ; label("Maximal PTH effect on CREB production (unitless)")                                # obm:96
    creb_kout    <- fixed(0.00279513) ; label("First-order elimination rate constant of CREB (1/h)")                          # obm:97
    bcl2_kout    <- fixed(0.693)   ; label("First-order elimination rate constant of BCL-2, a 1-h half-life (1/h)")           # obm:98
    runx2thresh <- fixed(105.0)   ; label("BCL-2 threshold above which RUNX2 tracks BCL-2 (unitless)")                # obm:517
    runx2offset <- fixed(90.0)    ; label("Offset subtracted from BCL-2 to give RUNX2 above the threshold (unitless)") # obm:517
    runx20      <- fixed(10.0)    ; label("RUNX2 value below the BCL-2 threshold, and its reference value (unitless)") # obm:129
    runkbgam    <- fixed(3.81644) ; label("Hill exponent of RUNX2 on the osteoblast apoptosis rate constant (unitless)")     # obm:124
    run_kb_max_fact <- fixed(0.638114) ; label("Maximal RUNX2-driven reduction in the osteoblast apoptosis rate constant, as a fraction (unitless)")  # obm:128
    e0_runx2kb_eff_fact <- fixed(1.01) ; label("Osteoblast apoptosis rate constant at zero RUNX2, as a multiple of kb (unitless)")  # obm:123

    # ---- Lumbar spine BMD, Riggs 2012 equation 7 ---------------------------
    kout_bmdls <- fixed(0.000397) ; label("First-order lumbar spine BMD elimination rate constant (1/h)")  # obm:170; Riggs 2012 p 4 (0.00953 1/day, labels swapped)
    pow_osteoblast_bmd_formation     <- fixed(0.0739)   ; label("Exponent of relative osteoblasts (BSAP) on BMD formation (unitless)")  # Riggs 2012 p 4 = 0.0739 (obm:173 = 0.0793)
    pow_osteoclast_bmd_elimination   <- fixed(0.14)     ; label("Exponent of relative osteoclasts (CTX) on BMD elimination (unitless)")  # obm:174; Riggs 2012 p 4 (0.140, labels swapped)
  })

  model({
    # =====================================================================
    # Local names follow OpenBoneMin.cpp so the block can be audited
    # line-by-line against it; state names are the descriptive ones in
    # compartmentData. Reductions relative to OpenBoneMin.cpp, each inert
    # for premenopausal women treated with elagolix (see vignette):
    #   - the age-driven menopause limb of Riggs 2012 equation 1 is
    #     replaced by the E2 scaling function (its switch ESTON is 0 by
    #     default and the population is premenopausal); EST is the
    #     algebraic estrogen fraction E of Riggs 2012 equation 6,
    #   - the denosumab, teriparatide and generic-drug PK compartments,
    #     the denosumab and femoral-neck BMD states and the GFR-decline
    #     state are dropped (all inert unless dosed or switched on).
    # =====================================================================

    # ---- Dose-E2 model, Stodtmann 2021 equation 3 -------------------------
    E2max <- exp(le2max)
    E2min <- exp(le2min)
    e2 <- E2min + (E2max - E2min) / (1 + exp(e2slope * DOSE_ELAGOLIX_MGD))

    # ---- Estrogen fraction E, Riggs 2012 equation 6 -----------------------
    # E2 fraction is relative to the typical 100 pg/mL baseline of Riggs
    # 2012; E = 1 is the premenopausal steady state of the bone model.
    E2frac <- e2 / e2ref
    EST <- E2frac^e2gam / (E2frac^e2gam + e2frac50^e2gam)

    gfr <- gfr_ml_min / ml_min_per_l_h

    # ---- Baselines derived from the ini() baseline amounts ----------------
    PTHconc0    <- pthinit / v_extracellular
    CaConc0     <- cainit / v_extracellular
    CtriolConc0 <- ctriol_init / v_extracellular
    AOHinit     <- ctriol_init / aoh_init_factor          # obm:42
    OBfast0     <- ob0_total * frac_obfast                 # obm:38
    OBslow0     <- ob0_total * (1 - frac_obfast)           # obm:39
    OB0         <- ob0_total
    TGFB0       <- rbase_tgfb_active * tgfbscale                    # obm:36
    TGFBact0    <- rbase_tgfb_active                                # obm:37
    M0          <- kon_rank_rankl * rankinit * ranklinit / koff_rank_rankl      # obm:40
    N0          <- kon_opg_rankl * opginit * ranklinit / koff_opg_rankl       # obm:41

    # ---- Concentrations ---------------------------------------------------
    PTHconc <- PTH / v_extracellular
    CaConc  <- plasmaCa / v_extracellular
    C2      <- ECCPhos / v_extracellular
    C8      <- calcitriol / v_extracellular
    Osteoblast <- OBfast + OBslow

    # ---- Calcium flux from bone to plasma (J14) ---------------------------
    T13 <- (caday / 24) / bone_ca_exch_init                                       # obm:278
    T15 <- caday / (CaConc0 * v_extracellular * 24)                                         # obm:280
    J14OC50 <- exp(log((j14ocmax * ocinit^j14ocgam / T13) - ocinit^j14ocgam) / j14ocgam)  # obm:282
    OCeqn <- (j14ocmax * OC^j14ocgam) / (OC^j14ocgam + J14OC50^j14ocgam)       # obm:284
    MOCratio <- RANK_RANKL / OC                                                # obm:288
    MOCratio0 <- M0 / ocinit                                                   # obm:290
    MOCratioEff <- (MOCratio / MOCratio0)^moc_ratio_gam                          # obm:292
    J14OCdepend <- OCeqn * bone_ca_exch_init * frac_j14 * MOCratioEff              # obm:294
    J14 <- T13 * bone_ca_exch_init * (1 - frac_j14) + J14OCdepend                  # obm:296
    J41 <- capratio * J14                                                      # obm:300

    # ---- Calcium flux from plasma to bone (J15), and slow bone exchange ----
    J15 <- T15 * plasmaCa * (1 - frac_j15) + T15 * plasmaCa * frac_j15 * HAp     # obm:374
    J42 <- capratio * J15                                                      # obm:377
    k15a <- k_boneCaNonExch_boneCaExch * bone_ca_non_exch_init / bone_ca_exch_init                          # obm:362
    J14a <- k_boneCaNonExch_boneCaExch * boneCaNonExch                                               # obm:364
    J15a <- k15a * boneCaExch                                                  # obm:366
    kLShap <- 1 / hapmrt                                                       # obm:369
    kHApIn <- kLShap / OB0                                                     # obm:371

    # ---- TGF-beta ---------------------------------------------------------
    kinTGF <- kout_tgf0 * TGFB0                                                 # obm:304
    koutTGF <- kout_tgf0 * (TGFB / TGFB0)^kout_tgfgam                            # obm:306
    koutTGFact <- kout_tgf0 * tgfbscale                                         # obm:308
    koutTGFeqn <- koutTGF * TGFB * (OC / ocinit)^octgf_gam                      # obm:310

    # ---- TGF-beta effects on osteoblast lineage (Pic terms) ---------------
    bigDb <- kdeath_osteoblast * OB0 * rbase_tgfb_active / robinit                                         # obm:302
    Dr <- kdeath_osteoblast * OB0 / rbase_tgfb_active                                                      # obm:318
    E0PicROB <- frac_pic_rob * rbase_tgfb_active                                              # obm:312
    EC50PicROBparen <- (emax_pic_rob * TGFBact0^picrobgam / (rbase_tgfb_active - E0PicROB)) - TGFBact0^picrobgam  # obm:314
    EC50PicROB <- exp(log(EC50PicROBparen) / picrobgam)                        # obm:316
    PicROB <- E0PicROB + emax_pic_rob * TGFBact^picrobgam / (TGFBact^picrobgam + EC50PicROB^picrobgam)  # obm:320
    ROBin <- Dr * PicROB                                                       # obm:322
    E0PicOB <- frac_pic_ob * rbase_tgfb_active                                                # obm:324
    EC50PicOBparen <- (emax_pic_ob * TGFBact0^picobgam / (rbase_tgfb_active - E0PicOB)) - TGFBact0^picobgam  # obm:326
    EC50PicOB <- exp(log(EC50PicOBparen) / picobgam)                           # obm:328
    PicOB <- E0PicOB + emax_pic_ob * TGFBact^picobgam / (TGFBact^picobgam + EC50PicOB^picobgam)  # obm:330
    KPT <- bigDb / PicOB                                                       # obm:332

    # ---- Osteoclast formation and survival --------------------------------
    EC50MeffOC <- exp(log(M0^kin_ocgam * emax_meff_oc / (1 - e0meff) - M0^kin_ocgam) / kin_ocgam)  # obm:334
    MeffOC <- e0meff + emax_meff_oc * RANK_RANKL^kin_ocgam / (RANK_RANKL^kin_ocgam + EC50MeffOC^kin_ocgam)  # obm:336
    kinOC2 <- kdiff_osteoclast * rbase_tgfb_active * MeffOC * ocinit                                      # obm:338 (PicOCkin is #defined as Pic0)
    E0PicOC <- frac_pic_oc * rbase_tgfb_active                                                # obm:340
    EC50PicOCparen <- (emax_pic_oc * TGFBact0^picocgam / (rbase_tgfb_active - E0PicOC)) - TGFBact0^picocgam  # obm:342
    EC50PicOC <- exp(log(EC50PicOCparen) / picocgam)                           # obm:344
    PicOC <- E0PicOC + emax_pic_oc * TGFBact^picocgam / (TGFBact^picocgam + EC50PicOC^picocgam)  # obm:346
    PiL0 <- (kon_rank_rankl / koff_rank_rankl) * ranklinit                                              # obm:348
    PiL <- RANK_RANKL / pilscale                                               # obm:350
    EC50survInPar <- (e0rankl - emaxl) * (PiL0^lsurv_ocgam / (e0rankl - 1)) - PiL0^lsurv_ocgam  # obm:352
    EC50surv <- exp(log(EC50survInPar) / lsurv_ocgam)                           # obm:354
    LsurvOC <- e0rankl - (e0rankl - emaxl) * (PiL^lsurv_ocgam / (PiL^lsurv_ocgam + EC50surv^lsurv_ocgam))  # obm:356
    KLSoc <- kdiff_osteoclast * PicOC * LsurvOC                                              # obm:358

    # ---- RANK-ligand and osteoprotegerin production -----------------------
    kinRNK <- (kout_rnk * rankinit + kon_rank_rankl * rankinit * ranklinit - koff_rank_rankl * M0) / TGFBact0^kin_rnkgam  # obm:286
    kinLbase <- koutl * ranklinit                                              # obm:381
    OsteoEffect <- (Osteoblast / OB0)^osteo_effect_gam                           # obm:383
    PTH50 <- emax_lpth * PTHconc0 - PTHconc0                                    # obm:385
    LpthEff <- emax_lpth * PTHconc / ((PTH50 * OsteoEffect) + PTHconc)          # obm:387
    kinL <- kinLbase * OsteoEffect * LpthEff                                   # obm:389
    pObase <- kout_opg * opginit                                                # obm:391
    pO <- pObase * (ROB / robinit) * ((PTHconc + (opg_pth50 * (ROB / robinit))) / (2 * PTHconc))  # obm:393

    # ---- RUNX2 / CREB / BCL-2 ---------------------------------------------
    RX2Kin <- rx2kout0 * rx2init                                               # obm:395
    EC50PTHRX2x <- ((emax_pthrx2x * PTHconc0) / (rx2kout0 - e0_rx2_kout)) - PTHconc0  # obm:397
    RX2Kout <- e0_rx2_kout + emax_pthrx2x * PTHconc / (PTHconc + EC50PTHRX2x)     # obm:399
    EC50PTHcreb <- ((emax_pthcreb * PTHconc0) / (1 - e0_creb_kin)) - PTHconc0     # obm:405
    crebKin0 <- creb_kout * crebinit                                            # obm:407
    crebKin <- crebKin0 * (e0_creb_kin + emax_pthcreb * PTHconc / (PTHconc + EC50PTHcreb))  # obm:409

    # ---- Phosphate effect on 1-alpha-hydroxylase, and phosphate fluxes ----
    PO4inhPTH <- (C2 / phos_base)^po4inh_pthgam                                  # obm:419
    PhosEffTop <- (phos_eff0 - 1) * (phos_base^phos_eff_gam + phos_eff50^phos_eff_gam)  # obm:421
    PhosEffBot <- phos_eff0 * phos_base^phos_eff_gam                               # obm:423
    PhosEffMax <- PhosEffTop / PhosEffBot                                      # obm:425
    PhosEff <- phos_eff0 - (PhosEffMax * phos_eff0 * C2^phos_eff_gam / (C2^phos_eff_gam + phos_eff50^phos_eff_gam))  # obm:427
    if (C2 > phos_base) {                                                       # obm:429
      PhosEffect <- PhosEff
    } else {
      PhosEffect <- 1
    }
    T66 <- (ec50_pth_alpha_hydroxylase^alph_ohgam + PTHconc0^alph_ohgam) / PTHconc0^alph_ohgam           # obm:360
    T68 <- T66 * PTHconc^alph_ohgam / (ec50_pth_alpha_hydroxylase^alph_ohgam * PO4inhPTH + PTHconc^alph_ohgam)  # obm:431
    SE <- ksyn_alpha_hydroxylase_max * T68 * PhosEffect                                               # obm:433
    T47 <- conc_threshold_phosphate_reabsorption * phos_filt_frac * gfr                                            # obm:487
    J48a <- phos_filt_frac * gfr * C2 - T47                                      # obm:489
    if (J48a < 0) {                                                            # obm:491
      J48 <- 0
    } else {
      J48 <- J48a
    }
    J53 <- k_PhosGut_ECCPhos * PhosGut                                                       # obm:494
    J54 <- cl_phosphate_ECCPhos_IntraPO * C2                                                            # obm:496
    J56 <- k_IntraPO_ECCPhos * IntraPO                                                       # obm:498

    # ---- Calcitriol-dependent gut calcium absorption ----------------------
    T36 <- k_turnover_gut_ca_absorption_min + (k_turnover_gut_ca_absorption_max - k_turnover_gut_ca_absorption_min) * (C8^capogam / (ec50_calcitriol_gut_ca_absorption^capogam + C8^capogam))       # obm:436
    T37 <- k_turnover_gut_ca_absorption_max - (k_turnover_gut_ca_absorption_max - k_turnover_gut_ca_absorption_min) * (C8^capogam / (ec50_calcitriol_gut_ca_absorption^capogam + C8^capogam))       # obm:437
    T29 <- (vmax_gut_ca_absorption * gutcainit - rbase_k_gut_ca_absorption * gutcainit) / rbase_k_gut_ca_absorption                         # obm:538
    T31 <- vmax_gut_ca_absorption * gutCa / (gutCa + T29)                                         # obm:540
    T83 <- gutCaAbsorp / gut_ca_abs_init                                          # obm:543
    J40 <- T31 * gutCa * T83 / (gutCa + km_gut_ca_absorption) + k_gutCa_plasmaCa_passive * gutCa                     # obm:546
    T85Rpart <- gutCaAbsorp^hill_ca_absorbed_fraction / (gutCaAbsorp^hill_ca_absorbed_fraction + km_gut_ca_absorption^hill_ca_absorbed_fraction)                  # obm:550
    T85 <- f_ca_absorbed_max * T85Rpart                                                      # obm:551

    # ---- Renal calcium handling -------------------------------------------
    CaFilt <- ca_filt_fu * ca_filt_pth_dep * gfr * CaConc                           # obm:447
    mtmEST <- (1 - max_tmestkid) / (1 - 0.1)                                    # obm:450
    tmEST <- 1 - mtmEST + mtmEST * EST                                         # obm:451
    ReabsMax <- tmEST * (reabs_max_slope * gfr * CaConc0 - reabs_max_int) * (reabs50 + CaConc0) / CaConc0  # obm:453
    T17 <- PTHconc0 * emax_pth_ca_reabsorption - PTHconc0                                           # obm:456
    ReabsPTHeff <- (emax_pth_ca_reabsorption * PTHconc) / (PTHconc + T17)                           # obm:458
    CaReabsActive <- (ReabsMax * CaConc / (reabs50 + CaConc)) * ReabsPTHeff    # obm:462
    T20 <- CaFilt - CaReabsActive                                              # obm:464
    T10 <- emax_calcitriol_ca_excretion * C8 / (C8 + ec50_calcitriol_ca_excretion)                                                 # obm:466
    J27a <- (2 - T10) * T20                                                    # obm:469
    if (J27a < 0) {                                                            # obm:472
      J27 <- 0
    } else {
      J27 <- J27a
    }

    # ---- Parathyroid gland pool --------------------------------------------
    ScaEff <- (CaConc0 / CaConc)^sca_eff_gam                                     # obm:474
    T72 <- ctriol_set_pt * ScaEff                                                # obm:476
    T73 <- slope_calcitriol_pt_pool * (C8 - T72)                                                    # obm:478
    T74 <- (exp(T73) - exp(-T73)) / (exp(T73) + exp(-T73))                     # obm:480 (tanh)
    T75 <- k_turnover_pt_pool * (0.85 * (1 + T74) + 0.15)                                     # obm:482
    T76 <- k_turnover_pt_pool * (0.85 * (1 - T74) + 0.15)                                     # obm:484

    # ---- Osteoblast apoptosis --------------------------------------------
    E0PicOBkb <- mult_pic_ob_kb * rbase_tgfb_active                                            # obm:501
    EmaxPicOBkb <- frac_pic_0kb * rbase_tgfb_active                                           # obm:503
    EC50PicOBparenKb <- ((E0PicOBkb - EmaxPicOBkb) * TGFBact0^picobgamkb) / (E0PicOBkb - rbase_tgfb_active) - TGFBact0^picobgamkb  # obm:505
    EC50PicOBkb <- exp(log(EC50PicOBparenKb) / picobgamkb)                     # obm:507
    PicOBkb <- E0PicOBkb - (E0PicOBkb - EmaxPicOBkb) * TGFBact^picobgamkb / (TGFBact^picobgamkb + EC50PicOBkb^picobgamkb)  # obm:509
    PicOBkbEff <- (PicOBkb / rbase_tgfb_active) * (1 / EST^e2_scale_pic_b1)                    # obm:512
    E0RUNX2kbEff <- e0_runx2kb_eff_fact * kdeath_osteoblast                                      # obm:515
    if (BCL2 > runx2thresh) {                                                  # obm:517
      RUNX2 <- BCL2 - runx2offset
    } else {
      RUNX2 <- runx20
    }
    RUNkbMax <- E0RUNX2kbEff * run_kb_max_fact                                    # obm:519
    INparen <- (RUNkbMax * runx20^runkbgam) / (E0RUNX2kbEff - kdeath_osteoblast) - runx20^runkbgam  # obm:521
    RUNkb50 <- exp(log(INparen) / runkbgam)                                    # obm:523
    RUNX2kbPrimeEff <- RUNkbMax * RUNX2^runkbgam / (RUNX2^runkbgam + RUNkb50^runkbgam)  # obm:525
    kbprime <- E0RUNX2kbEff * PicOBkbEff - RUNX2kbPrimeEff                     # obm:527
    kbslow <- kbprime * frackb                                                 # obm:529
    kbfast <- (kdeath_osteoblast * OB0 + kbslow * OBfast0 - kbslow * OB0) / OBfast0           # obm:531
    Frackb2 <- kbfast / kbprime                                                # obm:533

    # ---- Parathyroid hypertrophy -------------------------------------------
    INparenCtriol <- ((ctriol_max - ctriol_min) * CtriolConc0^ctriol_ptgam) / (ctriol_max - 1) - CtriolConc0^ctriol_ptgam  # obm:557
    Ctriol50 <- exp(log(INparenCtriol) / ctriol_ptgam)                          # obm:559
    CtriolPTeff <- ctriol_max - (ctriol_max - ctriol_min) * C8^ctriol_ptgam / (C8^ctriol_ptgam + Ctriol50^ctriol_ptgam)  # obm:561
    PTin <- ptout * CtriolPTeff                                                # obm:563

    # ---- PTH secretion ----------------------------------------------------
    FCTD <- (PTpool / pt_pool_init) * PThypertrophy                              # obm:566
    INparenCa <- (ksyn_pth_max - ksyn_pth_min) * CaConc0^hill_ca_pth_secretion / (ksyn_pth_max - spthbase) - CaConc0^hill_ca_pth_secretion    # obm:568
    T60 <- exp(log(INparenCa) / hill_ca_pth_secretion)                                           # obm:569
    T63 <- ksyn_pth_max - (ksyn_pth_max - ksyn_pth_min) * CaConc^hill_ca_pth_secretion / (CaConc^hill_ca_pth_secretion + T60^hill_ca_pth_secretion)             # obm:570
    SPTH <- T63 * FCTD                                                         # obm:573

    # ---- Lumbar spine BMD, Riggs 2012 equation (7) -------------------------
    # BSAP / BSAP_baseline is represented by total osteoblasts relative to
    # baseline and CTx / CTx_baseline by active osteoclasts relative to
    # baseline (OpenBoneMin [TABLE], obm:781-782). kin,BMD is the baseline
    # steady-state product kout,BMD * BMD_LS(0) (obm:672).
    kinBMDls <- kout_bmdls * bmd_ls_init                                          # obm:672

    # =====================================================================
    # Differential equations
    # =====================================================================
    d/dt(PTH) <- SPTH - kout * PTH                                             # obm:583
    d/dt(PTpool) <- (1 - PTpool) * T76 - PTpool * T75                          # obm:586
    d/dt(PThypertrophy) <- PTin - ptout * PThypertrophy                        # obm:589
    d/dt(calcitriol) <- alphaOHase - kel_calcitriol * calcitriol                          # obm:591
    d/dt(alphaOHase) <- SE - kdeg_alpha_hydroxylase * alphaOHase                                  # obm:594
    d/dt(plasmaCa) <- J14 - J15 - J27 + J40                                    # obm:601
    d/dt(PhosGut) <- oral_phos * frac_phos_abs - J53                              # obm:613
    d/dt(IntraPO) <- J54 - J56                                                 # obm:614
    d/dt(ECCPhos) <- J41 - J42 - J48 + J53 - J54 + J56                         # obm:615
    d/dt(gutCa) <- oral_ca * T85 - J40                                          # obm:621
    d/dt(gutCaAbsorp) <- T36 * (1 - gutCaAbsorp) - T37 * gutCaAbsorp           # obm:625
    d/dt(HAp) <- kHApIn * Osteoblast - kLShap * HAp                            # obm:628
    d/dt(OBfast) <- (bigDb / PicOB) * ROB * frac_obfast * Frackb2 - kbfast * OBfast  # obm:648
    d/dt(OBslow) <- (bigDb / PicOB) * ROB * (1 - frac_obfast) * frackb - kbslow * OBslow  # obm:650
    d/dt(OC) <- kinOC2 - KLSoc * OC                                            # obm:653
    d/dt(ROB) <- ROBin * (1 / EST)^rob_gam - KPT * ROB                          # Riggs 2012 eq (4); obm:656
    d/dt(TGFB) <- kinTGF * (Osteoblast / OB0)^obtgf_gam * (1 / EST)^tgfb_gam - koutTGFeqn * EST^tgfbact_gam  # Riggs 2012 eq (2); obm:659
    d/dt(TGFBact) <- koutTGFeqn * EST^tgfbact_gam - koutTGFact * TGFBact        # Riggs 2012 eq (3); obm:664
    d/dt(BMDls) <- kinBMDls * (Osteoblast / OB0)^pow_osteoblast_bmd_formation - kout_bmdls * (OC / ocinit)^pow_osteoclast_bmd_elimination * BMDls  # Riggs 2012 eq (7); obm:679
    d/dt(RANKL) <- kinL - koutl * RANKL - kon_opg_rankl * OPG * RANKL + koff_opg_rankl * OPG_RANKL - kon_rank_rankl * RANK * RANKL + koff_rank_rankl * RANK_RANKL  # obm:694
    d/dt(RANK) <- kinRNK * TGFBact^kin_rnkgam - kout_rnk * RANK - kon_rank_rankl * RANK * RANKL + koff_rank_rankl * RANK_RANKL  # obm:697
    d/dt(RANK_RANKL) <- kon_rank_rankl * RANK * RANKL - koff_rank_rankl * RANK_RANKL                    # obm:700
    d/dt(OPG_RANKL) <- kon_opg_rankl * OPG * RANKL - koff_opg_rankl * OPG_RANKL                       # obm:703
    d/dt(OPG) <- pO - kon_opg_rankl * OPG * RANKL + koff_opg_rankl * OPG_RANKL - kout_opg * OPG        # obm:706
    d/dt(boneCaExch) <- J15 - J14 + J14a - J15a                                # obm:713
    d/dt(boneCaNonExch) <- J15a - J14a                                         # obm:715
    d/dt(RX2) <- RX2Kin - RX2Kout * RX2                                        # obm:725
    d/dt(CREB) <- crebKin - creb_kout * CREB                                    # obm:727
    d/dt(BCL2) <- bcl2_kout * CREB * RX2 - bcl2_kout * BCL2                      # obm:729
    d/dt(urineCa) <- J27                                                       # obm:774

    # =====================================================================
    # Initial conditions: the upstream steady state (obm $INIT, obm:222-263,
    # with the four values that obm [MAIN] overrides computed above).
    # =====================================================================
    PTH(0)           <- pthinit
    PTpool(0)        <- pt_pool_init
    PThypertrophy(0) <- pt_hyper_init
    calcitriol(0)    <- ctriol_init
    alphaOHase(0)    <- AOHinit
    plasmaCa(0)      <- cainit
    ECCPhos(0)       <- ecc_phos_init
    PhosGut(0)       <- phos_gut_init
    IntraPO(0)       <- intra_po_init
    gutCa(0)         <- gutcainit
    gutCaAbsorp(0)   <- gut_ca_abs_init
    HAp(0)           <- hapinit
    boneCaExch(0)    <- bone_ca_exch_init
    boneCaNonExch(0) <- bone_ca_non_exch_init
    OBfast(0)        <- OBfast0
    OBslow(0)        <- OBslow0
    OC(0)            <- ocinit
    ROB(0)           <- robinit
    TGFB(0)          <- TGFB0
    TGFBact(0)       <- TGFBact0
    RANKL(0)         <- ranklinit
    RANK(0)          <- rankinit
    RANK_RANKL(0)    <- M0
    OPG(0)           <- opginit
    OPG_RANKL(0)     <- N0
    RX2(0)           <- rx2init
    CREB(0)          <- crebinit
    BCL2(0)          <- bcl2init
    BMDls(0)         <- bmd_ls_init
    urineCa(0)       <- 0

    # =====================================================================
    # Reported outputs, as percent change from baseline (Stodtmann 2021
    # Figures 2-4). P1NP, the formation marker measured in the elagolix
    # studies, is represented by total osteoblasts relative to baseline
    # (the BSAP surrogate of Riggs 2012), and CTX by active osteoclasts
    # relative to baseline.
    # =====================================================================
    BMDlspct   <- (BMDls - 1) * 100                 # obm:784
    CTXchgpct  <- 100 * (OC / ocinit - 1)           # obm:782
    P1NPchgpct <- 100 * (Osteoblast / OB0 - 1)      # obm:781
  })
}
