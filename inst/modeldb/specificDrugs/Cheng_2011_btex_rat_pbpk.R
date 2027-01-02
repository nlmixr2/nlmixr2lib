Cheng_2011_btex_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK + QSP: whole-body flow-limited inhalation",
    "toxicokinetics of the four-component solvent mixture BTEX (benzene,",
    "toluene, ethylbenzene and m-xylene) coupled to a mechanistic CYP2E1",
    "metabolic-interaction network (recoded from the authors' GNU MCSim +",
    "SBML deposit, type I global model). Each chemical distributes over",
    "liver, fat, richly perfused and poorly perfused tissue as flow-limited",
    "compartments; arterial blood, venous blood and exhaled air are algebraic",
    "steady-state equations coupling cardiac output to alveolar ventilation",
    "through the blood/air partition coefficient, so inhalation enters as a",
    "square-wave air concentration rather than as a dose record. Hepatic",
    "oxidation is written with pre-Michaelian reaction microconstants (k1",
    "association, k2 dissociation, k3 product formation) acting on quantities",
    "in the liver, and all four chemicals compete for one shared, mass-",
    "conserved pool of free CYP2E1: the metabolic interaction arises",
    "automatically from depletion of that pool, with no empirical pairwise",
    "interaction constants. States are amounts (mmol); outputs are the four",
    "mixed-venous blood concentrations in mg/L. Deterministic maximum-",
    "posterior-value model: the microconstants and the sensitive physiology",
    "(fat volume, alveolar ventilation, cardiac output, blood/air partition",
    "coefficients) were Bayesian-calibrated by the authors to single-chemical",
    "rat inhalation kinetics; the published prediction envelopes come from",
    "propagating the Table 3 posterior and a geometric-SD 1.28 measurement",
    "error, neither of which is a between-subject random effect, so this file",
    "carries the point (MPV) values with no IIV and no residual error. The",
    "two more complex structures the paper explored (type II, a second CYPX",
    "pathway; type III, parent/metabolite back-competition) were not",
    "identifiable from the data and were set to plausible values as a",
    "sensitivity analysis; they are described in the vignette but not packaged."
  )
  reference <- paste(
    "Cheng S, Bois FY. A mechanistic modeling framework for predicting",
    "metabolic interactions in complex mixtures. Environ Health Perspect.",
    "2011;119(12):1712-1718. doi:10.1289/ehp.1103510. PMCID: PMC3261979.",
    "PBPK template: Figure 1 and Equations 1-4; CYP2E1 microconstant",
    "reactions: Figure 2 and Equations 5-9; Vmax/Km relationships:",
    "Equations 10-11. Chemical-independent physiology: Table 1;",
    "chemical-dependent partition coefficients: Table 2; calibrated",
    "posterior microconstants, blood/air partition coefficients, fat volume,",
    "ventilation and cardiac output: Table 3. Implied Km values vs the",
    "literature: Supplemental Material Table S3. Point (maximum-posterior)",
    "values and exposure scenarios transcribed from the authors' GNU MCSim",
    "deposit (Model_type_1_files, Prediction_type_1, Calibration): the as-run",
    "model code that outranks the printed rounding.",
    sep = " "
  )
  vignette <- "Cheng_2011_btex"

  paper_specific_parameters <- c(
    "bodyv",
    "cinh_benzene",
    "cinh_ethylbenzene",
    "cinh_mxylene",
    "cinh_toluene",
    "cyp2e1_total",
    "exp_dur",
    "exp_start",
    "flow_alv",
    "flow_total",
    "k3_benzene",
    "k3_ethylbenzene",
    "k3_mxylene",
    "k3_toluene",
    "pct_flow_fat",
    "pct_flow_liver",
    "pct_flow_pp"
  )
  units <- list(
    time = "min",
    dosing = "ppm (inhaled air concentration; exposure is a forcing input, not a dose record)",
    concentration = "mg/L",
    amount = "mmol"
  )

  population <- list(
    species = "rat",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult rat (single reference animal; no age term in the model)",
    weight_range = "250 g reference body mass (Table 1, total body volume 250 mL, density 1)",
    disease_state = "not applicable (controlled-atmosphere inhalation toxicokinetics)",
    dose_range = paste(
      "4-h inhalation exposures to 50, 100 or 200 ppm of each single chemical",
      "(calibration, Haddad et al. 2000) and to BTEX mixtures: a quaternary",
      "100 ppm benzene + 50 ppm each of the other three (Haddad et al. 1999),",
      "a binary 100 ppm toluene + 200 ppm m-xylene and a ternary 100 ppm each",
      "of toluene, ethylbenzene and m-xylene (Tardif et al. 1996). The",
      "ppm-to-mmol/L air concentrations used by the authors are 0.00208",
      "(50 ppm), 0.00416 (100 ppm) and 0.00832 (200 ppm).",
      sep = " "
    ),
    notes = paste(
      "Forward toxicokinetic PBPK/QSP simulation, not a population fit, so",
      "n_subjects = 0. Calibrated by Markov chain Monte Carlo to the",
      "mean (of five rats) venous blood concentrations of each single",
      "chemical (Haddad et al. 2000) and cross-validated against independent",
      "mixture data (Haddad et al. 1999; Tardif et al. 1996). Rat physiology",
      "is from U.S. EPA (1988) and Haddad et al. (1999); the CYP2E1 liver",
      "content is from Carlile et al. (1997) and Seaton et al. (1995).",
      sep = " "
    )
  )

  # Every state is a paper-mechanistic amount (mmol): four per-chemical
  # tissue / complex / metabolite / exhaled pools plus the one shared free
  # CYP2E1 pool. None is an instance of a canonical PK compartment role.
  paper_specific_compartment_pattern <- "^(benzene|toluene|ethylbenzene|mxylene)_"
  paper_specific_compartments <- "cyp2e1"

  compartmentData <- list(
    benzene_fat = list(analyte = "benzene", units = "mmol", specimen = "tissue", verified = TRUE),
    benzene_wp = list(analyte = "benzene", units = "mmol", specimen = "tissue", verified = TRUE),
    benzene_pp = list(analyte = "benzene", units = "mmol", specimen = "tissue", verified = TRUE),
    benzene_liver = list(analyte = "benzene", units = "mmol", specimen = "tissue", verified = TRUE),
    benzene_complex = list(analyte = "benzene-CYP2E1 complex", units = "mmol", specimen = "tissue", verified = TRUE),
    benzene_metab = list(analyte = "benzene oxide", units = "mmol", specimen = "tissue", verified = TRUE),
    benzene_exhaled = list(analyte = "benzene", units = "mmol", specimen = "not applicable", verified = TRUE),
    toluene_fat = list(analyte = "toluene", units = "mmol", specimen = "tissue", verified = TRUE),
    toluene_wp = list(analyte = "toluene", units = "mmol", specimen = "tissue", verified = TRUE),
    toluene_pp = list(analyte = "toluene", units = "mmol", specimen = "tissue", verified = TRUE),
    toluene_liver = list(analyte = "toluene", units = "mmol", specimen = "tissue", verified = TRUE),
    toluene_complex = list(analyte = "toluene-CYP2E1 complex", units = "mmol", specimen = "tissue", verified = TRUE),
    toluene_metab = list(analyte = "benzyl alcohol", units = "mmol", specimen = "tissue", verified = TRUE),
    toluene_exhaled = list(analyte = "toluene", units = "mmol", specimen = "not applicable", verified = TRUE),
    ethylbenzene_fat = list(analyte = "ethylbenzene", units = "mmol", specimen = "tissue", verified = TRUE),
    ethylbenzene_wp = list(
      analyte = "ethylbenzene",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ethylbenzene_pp = list(
      analyte = "ethylbenzene",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ethylbenzene_liver = list(analyte = "ethylbenzene", units = "mmol", specimen = "tissue", verified = TRUE),
    ethylbenzene_complex = list(
      analyte = "ethylbenzene-CYP2E1 complex",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ethylbenzene_metab = list(analyte = "1-phenylethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    ethylbenzene_exhaled = list(
      analyte = "ethylbenzene",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    mxylene_fat = list(analyte = "m-xylene", units = "mmol", specimen = "tissue", verified = TRUE),
    mxylene_wp = list(analyte = "m-xylene", units = "mmol", specimen = "tissue", verified = TRUE),
    mxylene_pp = list(analyte = "m-xylene", units = "mmol", specimen = "tissue", verified = TRUE),
    mxylene_liver = list(analyte = "m-xylene", units = "mmol", specimen = "tissue", verified = TRUE),
    mxylene_complex = list(analyte = "m-xylene-CYP2E1 complex", units = "mmol", specimen = "tissue", verified = TRUE),
    mxylene_metab = list(analyte = "3-methylbenzyl alcohol", units = "mmol", specimen = "tissue", verified = TRUE),
    mxylene_exhaled = list(
      analyte = "m-xylene",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    cyp2e1 = list(analyte = "free CYP2E1 enzyme", units = "mmol", specimen = "tissue", verified = TRUE)
  )

  ini({
    # =====================================================================
    # Deterministic maximum-posterior-value (MPV) model: every parameter is
    # fixed(). Values are the authors' as-run MPV vector (GNU MCSim deposit,
    # Prediction_type_1/BTEX.19para.MPV.dat) which reproduces the published
    # MCSim predictions exactly; the Table 1-3 printed values are cited in
    # each comment. No IIV and no residual error: the published uncertainty
    # is posterior-parameter + measurement-error propagation (Table 3,
    # geometric SD 1.28), not a between-subject random effect.
    # =====================================================================

    # ---- Chemical-independent physiology (Table 1; * = calibrated, Table 3) ---
    bodyv <- fixed(0.25)
    label("Total body volume (L)") # Table 1, total body volume 250 mL
    v_liver <- fixed(0.01)
    label("Liver volume (L)") # Table 1, liver 10 mL
    v_rapidly_perfused <- fixed(0.0125)
    label("Richly perfused tissue volume (L)") # Table 1, richly perfused 12.5 mL
    v_fat <- fixed(0.0122142)
    label("Fat volume (L)") # MPV V_fat; Table 3 mode 12 (mL), calibrated
    pct_flow_fat <- fixed(0.09)
    label("Fat blood flow, fraction of cardiac output (fraction)") # Table 1, fat 0.09
    pct_flow_liver <- fixed(0.25)
    label("Liver blood flow, fraction of cardiac output (fraction)") # Table 1, liver 0.25
    pct_flow_pp <- fixed(0.15)
    label("Poorly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table 1, poorly perfused 0.15
    flow_alv <- fixed(0.0782089)
    label("Alveolar ventilation rate (L/min)") # MPV Flow_alv; Table 3 mode 78 (mL/min), calibrated
    flow_total <- fixed(0.0896526)
    label("Cardiac output (L/min)") # MPV Flow_tot; Table 3 mode 90 (mL/min), calibrated
    cyp2e1_total <- fixed(20.913e-6)
    label("Total CYP2E1 quantity in liver (mmol)") # Table 1, 2.09e-5 mmol (Carlile 1997, Seaton 1995)

    # ---- Exposure window (overridden per scenario via rxSolve(params=)) -------
    exp_start <- fixed(0)
    label("Start time of the inhalation exposure window (min)") # MCSim PerDose start 0
    exp_dur <- fixed(240)
    label("Duration of the inhalation exposure window (min)") # 4-h exposure, PerDose exposure 240 min

    # ---- Benzene (Travis 1990 partition coefficients; Dennison 2003 k's) ------
    mw_benzene <- fixed(78)
    label("Molecular mass of benzene (g/mol)") # MCSim Benzene_MW 78
    pc_blood_air_benzene <- fixed(15.4315)
    label("Benzene blood/air partition coefficient (unitless)") # MPV; Table 2/3 mode 15.4, calibrated
    pc_fat_benzene <- fixed(33.333)
    label("Benzene fat/blood partition coefficient (unitless)") # Table 2, fat/blood 33.3
    pc_liver_benzene <- fixed(1.133)
    label("Benzene liver/blood partition coefficient (unitless)") # Table 2, liver/blood 1.13
    pc_wp_benzene <- fixed(1.133)
    label("Benzene richly perfused/blood partition coefficient (unitless)") # Table 2, richly perfused/blood 1.13
    pc_pp_benzene <- fixed(1.0)
    label("Benzene poorly perfused/blood partition coefficient (unitless)") # Table 2, poorly perfused/blood 1.0
    kon_benzene <- fixed(3.92453e7)
    label("Benzene CYP2E1 association microconstant k1 (1/(mmol*min))") # MPV; Table 3 mode 39 (1/(nmol*min)) = 3.9e7 1/(mmol*min)
    koff_benzene <- fixed(1040.53)
    label("Benzene CYP2E1 dissociation microconstant k2 (1/min)") # MPV; Table 3 mode 1040
    k3_benzene <- fixed(7.81025)
    label("Benzene product-formation microconstant k3 (1/min)") # MPV; Table 3 mode 7.8
    cinh_benzene <- fixed(0.00416)
    label("Benzene inhaled air concentration during exposure (mmol/L)") # MCSim BTEX quaternary mixture, 100 ppm

    # ---- Toluene (Tardif 1997 partition coefficients) ------------------------
    mw_toluene <- fixed(92.14)
    label("Molecular mass of toluene (g/mol)") # MCSim Toluene_MW 92.14
    pc_blood_air_toluene <- fixed(17.1718)
    label("Toluene blood/air partition coefficient (unitless)") # MPV; Table 2/3 mode 17.2, calibrated
    pc_fat_toluene <- fixed(56.722)
    label("Toluene fat/blood partition coefficient (unitless)") # Table 2, fat/blood 56.7
    pc_liver_toluene <- fixed(4.644)
    label("Toluene liver/blood partition coefficient (unitless)") # Table 2, liver/blood 4.64
    pc_wp_toluene <- fixed(4.644)
    label("Toluene richly perfused/blood partition coefficient (unitless)") # Table 2, richly perfused/blood 4.64
    pc_pp_toluene <- fixed(1.539)
    label("Toluene poorly perfused/blood partition coefficient (unitless)") # Table 2, poorly perfused/blood 1.54
    kon_toluene <- fixed(2.61712e7)
    label("Toluene CYP2E1 association microconstant k1 (1/(mmol*min))") # MPV; Table 3 mode 26 (1/(nmol*min))
    koff_toluene <- fixed(2903.68)
    label("Toluene CYP2E1 dissociation microconstant k2 (1/min)") # MPV; Table 3 mode 2900
    k3_toluene <- fixed(11.8675)
    label("Toluene product-formation microconstant k3 (1/min)") # MPV; Table 3 mode 12
    cinh_toluene <- fixed(0.00208)
    label("Toluene inhaled air concentration during exposure (mmol/L)") # MCSim BTEX quaternary mixture, 50 ppm

    # ---- Ethylbenzene (Tardif 1997 partition coefficients) -------------------
    mw_ethylbenzene <- fixed(106.17)
    label("Molecular mass of ethylbenzene (g/mol)") # MCSim Ethylbenzene_MW 106.17
    pc_blood_air_ethylbenzene <- fixed(40.3402)
    label("Ethylbenzene blood/air partition coefficient (unitless)") # MPV; Table 2/3 mode 40.3, calibrated
    pc_fat_ethylbenzene <- fixed(36.440)
    label("Ethylbenzene fat/blood partition coefficient (unitless)") # Table 2, fat/blood 36.4
    pc_liver_ethylbenzene <- fixed(1.963)
    label("Ethylbenzene liver/blood partition coefficient (unitless)") # Table 2, liver/blood 1.96
    pc_wp_ethylbenzene <- fixed(1.412)
    label("Ethylbenzene richly perfused/blood partition coefficient (unitless)") # Table 2, richly perfused/blood 1.41
    pc_pp_ethylbenzene <- fixed(0.609)
    label("Ethylbenzene poorly perfused/blood partition coefficient (unitless)") # Table 2, poorly perfused/blood 0.61
    kon_ethylbenzene <- fixed(9.36286e7)
    label("Ethylbenzene CYP2E1 association microconstant k1 (1/(mmol*min))") # MPV; Table 3 mode 94 (1/(nmol*min))
    koff_ethylbenzene <- fixed(22129)
    label("Ethylbenzene CYP2E1 dissociation microconstant k2 (1/min)") # MPV; Table 3 mode 22000
    k3_ethylbenzene <- fixed(17.1924)
    label("Ethylbenzene product-formation microconstant k3 (1/min)") # MPV; Table 3 mode 17
    cinh_ethylbenzene <- fixed(0.00208)
    label("Ethylbenzene inhaled air concentration during exposure (mmol/L)") # MCSim BTEX quaternary mixture, 50 ppm

    # ---- m-Xylene (Tardif 1997 partition coefficients) -----------------------
    mw_mxylene <- fixed(106.17)
    label("Molecular mass of m-xylene (g/mol)") # MCSim Xylene_MW 106.17
    pc_blood_air_mxylene <- fixed(48.5317)
    label("m-Xylene blood/air partition coefficient (unitless)") # MPV; Table 2/3 mode 48.5, calibrated
    pc_fat_mxylene <- fixed(40.413)
    label("m-Xylene fat/blood partition coefficient (unitless)") # Table 2, fat/blood 40.4
    pc_liver_mxylene <- fixed(1.976)
    label("m-Xylene liver/blood partition coefficient (unitless)") # MCSim prediction input; Table 2 liver/blood 1.97
    pc_wp_mxylene <- fixed(1.976)
    label("m-Xylene richly perfused/blood partition coefficient (unitless)") # MCSim prediction input; Table 2 richly perfused/blood 1.97
    pc_pp_mxylene <- fixed(0.911)
    label("m-Xylene poorly perfused/blood partition coefficient (unitless)") # Table 2, poorly perfused/blood 0.91
    kon_mxylene <- fixed(6.11068e7)
    label("m-Xylene CYP2E1 association microconstant k1 (1/(mmol*min))") # MPV; Table 3 mode 61 (1/(nmol*min))
    koff_mxylene <- fixed(6759.77)
    label("m-Xylene CYP2E1 dissociation microconstant k2 (1/min)") # MPV; Table 3 mode 6800
    k3_mxylene <- fixed(17.986)
    label("m-Xylene product-formation microconstant k3 (1/min)") # MPV; Table 3 mode 18
    cinh_mxylene <- fixed(0.00208)
    label("m-Xylene inhaled air concentration during exposure (mmol/L)") # MCSim BTEX quaternary mixture, 50 ppm
  })

  model({
    # -------------------------------------------------------------------
    # 1. Scaled flows (L/min) and volumes (L). MCSim 4cpt_PBPK.model
    #    Scale block: the poorly perfused volume is 90% of body mass minus
    #    the other tissues (10% bones); the richly perfused flow is the
    #    remainder of cardiac output after fat, liver and poorly perfused.
    # -------------------------------------------------------------------
    v_pp <- 0.9 * bodyv - v_fat - v_liver - v_rapidly_perfused
    flow_fat <- pct_flow_fat * flow_total
    flow_liver <- pct_flow_liver * flow_total
    flow_pp <- pct_flow_pp * flow_total
    flow_wp <- flow_total - flow_fat - flow_liver - flow_pp

    # -------------------------------------------------------------------
    # 2. Inhalation exposure: one square wave from exp_start for exp_dur
    #    minutes, per chemical. MCSim PerDose(Cinh, 360, 0, 240).
    # -------------------------------------------------------------------
    air_on <- (time >= exp_start) * (time < exp_start + exp_dur)
    ci_benzene <- cinh_benzene * air_on
    ci_toluene <- cinh_toluene * air_on
    ci_ethylbenzene <- cinh_ethylbenzene * air_on
    ci_mxylene <- cinh_mxylene * air_on

    # -------------------------------------------------------------------
    # 3. Per-chemical venous-effluent concentrations (mmol/L), mixed venous
    #    blood (Eq. 2) and the algebraic steady-state lung / arterial
    #    equation (Eq. 3). Cout_i = Q_i / (V_i * PC_i). MCSim Dynamics.
    # -------------------------------------------------------------------
    cout_fat_benzene <- benzene_fat / (v_fat * pc_fat_benzene)
    cout_wp_benzene <- benzene_wp / (v_rapidly_perfused * pc_wp_benzene)
    cout_pp_benzene <- benzene_pp / (v_pp * pc_pp_benzene)
    cout_liver_benzene <- benzene_liver / (v_liver * pc_liver_benzene)
    dqven_benzene <- flow_fat * cout_fat_benzene + flow_wp * cout_wp_benzene +
      flow_pp * cout_pp_benzene + flow_liver * cout_liver_benzene
    cven_benzene <- dqven_benzene / flow_total
    cart_benzene <- (flow_alv * ci_benzene + dqven_benzene) /
      (flow_total + flow_alv / pc_blood_air_benzene)
    calv_benzene <- cart_benzene / pc_blood_air_benzene

    cout_fat_toluene <- toluene_fat / (v_fat * pc_fat_toluene)
    cout_wp_toluene <- toluene_wp / (v_rapidly_perfused * pc_wp_toluene)
    cout_pp_toluene <- toluene_pp / (v_pp * pc_pp_toluene)
    cout_liver_toluene <- toluene_liver / (v_liver * pc_liver_toluene)
    dqven_toluene <- flow_fat * cout_fat_toluene + flow_wp * cout_wp_toluene +
      flow_pp * cout_pp_toluene + flow_liver * cout_liver_toluene
    cven_toluene <- dqven_toluene / flow_total
    cart_toluene <- (flow_alv * ci_toluene + dqven_toluene) /
      (flow_total + flow_alv / pc_blood_air_toluene)
    calv_toluene <- cart_toluene / pc_blood_air_toluene

    cout_fat_ethylbenzene <- ethylbenzene_fat / (v_fat * pc_fat_ethylbenzene)
    cout_wp_ethylbenzene <- ethylbenzene_wp / (v_rapidly_perfused * pc_wp_ethylbenzene)
    cout_pp_ethylbenzene <- ethylbenzene_pp / (v_pp * pc_pp_ethylbenzene)
    cout_liver_ethylbenzene <- ethylbenzene_liver / (v_liver * pc_liver_ethylbenzene)
    dqven_ethylbenzene <- flow_fat * cout_fat_ethylbenzene + flow_wp * cout_wp_ethylbenzene +
      flow_pp * cout_pp_ethylbenzene + flow_liver * cout_liver_ethylbenzene
    cven_ethylbenzene <- dqven_ethylbenzene / flow_total
    cart_ethylbenzene <- (flow_alv * ci_ethylbenzene + dqven_ethylbenzene) /
      (flow_total + flow_alv / pc_blood_air_ethylbenzene)
    calv_ethylbenzene <- cart_ethylbenzene / pc_blood_air_ethylbenzene

    cout_fat_mxylene <- mxylene_fat / (v_fat * pc_fat_mxylene)
    cout_wp_mxylene <- mxylene_wp / (v_rapidly_perfused * pc_wp_mxylene)
    cout_pp_mxylene <- mxylene_pp / (v_pp * pc_pp_mxylene)
    cout_liver_mxylene <- mxylene_liver / (v_liver * pc_liver_mxylene)
    dqven_mxylene <- flow_fat * cout_fat_mxylene + flow_wp * cout_wp_mxylene +
      flow_pp * cout_pp_mxylene + flow_liver * cout_liver_mxylene
    cven_mxylene <- dqven_mxylene / flow_total
    cart_mxylene <- (flow_alv * ci_mxylene + dqven_mxylene) /
      (flow_total + flow_alv / pc_blood_air_mxylene)
    calv_mxylene <- cart_mxylene / pc_blood_air_mxylene

    # -------------------------------------------------------------------
    # 4. CYP2E1 microconstant reaction fluxes (mmol/min), quantities in the
    #    liver (Eq. 5-9). j_assoc = k1 * Q_parent_liver * Q_free_CYP2E1 (k1
    #    in 1/(mmol*min), both factors quantities), j_dissoc = k2 * complex,
    #    j_prod = k3 * complex. All four chemicals draw on one free-CYP2E1
    #    pool, so the mixture interaction is the depletion of that pool.
    # -------------------------------------------------------------------
    j_assoc_benzene <- kon_benzene * benzene_liver * cyp2e1
    j_dissoc_benzene <- koff_benzene * benzene_complex
    j_prod_benzene <- k3_benzene * benzene_complex

    j_assoc_toluene <- kon_toluene * toluene_liver * cyp2e1
    j_dissoc_toluene <- koff_toluene * toluene_complex
    j_prod_toluene <- k3_toluene * toluene_complex

    j_assoc_ethylbenzene <- kon_ethylbenzene * ethylbenzene_liver * cyp2e1
    j_dissoc_ethylbenzene <- koff_ethylbenzene * ethylbenzene_complex
    j_prod_ethylbenzene <- k3_ethylbenzene * ethylbenzene_complex

    j_assoc_mxylene <- kon_mxylene * mxylene_liver * cyp2e1
    j_dissoc_mxylene <- koff_mxylene * mxylene_complex
    j_prod_mxylene <- k3_mxylene * mxylene_complex

    # -------------------------------------------------------------------
    # 5. Mass balances (mmol). Transport term Flow_i * (Cart - Cout_i)
    #    (Eq. 1); the liver free-parent pool also exchanges with its
    #    enzyme complex. MCSim CalcDeriv.
    # -------------------------------------------------------------------
    d/dt(benzene_fat) <- flow_fat * (cart_benzene - cout_fat_benzene)
    d/dt(benzene_wp) <- flow_wp * (cart_benzene - cout_wp_benzene)
    d/dt(benzene_pp) <- flow_pp * (cart_benzene - cout_pp_benzene)
    d/dt(benzene_liver) <- flow_liver * (cart_benzene - cout_liver_benzene) +
      j_dissoc_benzene - j_assoc_benzene
    d/dt(benzene_complex) <- j_assoc_benzene - j_dissoc_benzene - j_prod_benzene
    d/dt(benzene_metab) <- j_prod_benzene
    d/dt(benzene_exhaled) <- flow_alv * calv_benzene

    d/dt(toluene_fat) <- flow_fat * (cart_toluene - cout_fat_toluene)
    d/dt(toluene_wp) <- flow_wp * (cart_toluene - cout_wp_toluene)
    d/dt(toluene_pp) <- flow_pp * (cart_toluene - cout_pp_toluene)
    d/dt(toluene_liver) <- flow_liver * (cart_toluene - cout_liver_toluene) +
      j_dissoc_toluene - j_assoc_toluene
    d/dt(toluene_complex) <- j_assoc_toluene - j_dissoc_toluene - j_prod_toluene
    d/dt(toluene_metab) <- j_prod_toluene
    d/dt(toluene_exhaled) <- flow_alv * calv_toluene

    d/dt(ethylbenzene_fat) <- flow_fat * (cart_ethylbenzene - cout_fat_ethylbenzene)
    d/dt(ethylbenzene_wp) <- flow_wp * (cart_ethylbenzene - cout_wp_ethylbenzene)
    d/dt(ethylbenzene_pp) <- flow_pp * (cart_ethylbenzene - cout_pp_ethylbenzene)
    d/dt(ethylbenzene_liver) <- flow_liver * (cart_ethylbenzene - cout_liver_ethylbenzene) +
      j_dissoc_ethylbenzene - j_assoc_ethylbenzene
    d/dt(ethylbenzene_complex) <- j_assoc_ethylbenzene - j_dissoc_ethylbenzene - j_prod_ethylbenzene
    d/dt(ethylbenzene_metab) <- j_prod_ethylbenzene
    d/dt(ethylbenzene_exhaled) <- flow_alv * calv_ethylbenzene

    d/dt(mxylene_fat) <- flow_fat * (cart_mxylene - cout_fat_mxylene)
    d/dt(mxylene_wp) <- flow_wp * (cart_mxylene - cout_wp_mxylene)
    d/dt(mxylene_pp) <- flow_pp * (cart_mxylene - cout_pp_mxylene)
    d/dt(mxylene_liver) <- flow_liver * (cart_mxylene - cout_liver_mxylene) +
      j_dissoc_mxylene - j_assoc_mxylene
    d/dt(mxylene_complex) <- j_assoc_mxylene - j_dissoc_mxylene - j_prod_mxylene
    d/dt(mxylene_metab) <- j_prod_mxylene
    d/dt(mxylene_exhaled) <- flow_alv * calv_mxylene

    # Free CYP2E1 (Eq. 9): association consumes it, dissociation and product
    # formation release it; summed over the four competing chemicals. The
    # pool starts at its total liver content and is conserved
    # (free + all four complexes = cyp2e1_total at all times).
    d/dt(cyp2e1) <-
      (j_dissoc_benzene - j_assoc_benzene + j_prod_benzene) +
      (j_dissoc_toluene - j_assoc_toluene + j_prod_toluene) +
      (j_dissoc_ethylbenzene - j_assoc_ethylbenzene + j_prod_ethylbenzene) +
      (j_dissoc_mxylene - j_assoc_mxylene + j_prod_mxylene)
    cyp2e1(0) <- cyp2e1_total

    # -------------------------------------------------------------------
    # 6. Outputs: mixed-venous blood concentrations in mg/L (MCSim
    #    _C_ven_MGL = MW * C_ven), the quantities compared against data in
    #    Figures 6 and 7.
    # -------------------------------------------------------------------
    Cven_benzene <- mw_benzene * cven_benzene
    Cven_toluene <- mw_toluene * cven_toluene
    Cven_ethylbenzene <- mw_ethylbenzene * cven_ethylbenzene
    Cven_mxylene <- mw_mxylene * cven_mxylene
  })
}
