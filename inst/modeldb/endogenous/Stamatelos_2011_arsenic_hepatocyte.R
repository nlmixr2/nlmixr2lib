Stamatelos_2011_arsenic_hepatocyte <- function() {
  description <- "In vitro (primary human hepatocytes). Semi-mechanistic / QSP cellular toxicokinetic (TK) model of inorganic arsenic(III) (arsenite, iAsIII) uptake, biotransformation and clearance in human hepatocytes, with 19 ODEs. Arsenite enters the cell through an AQP9/GLUT2 conductance described by a Hodgkin-Huxley-type gate, is conjugated with glutathione to the triglutathione adduct ATG, then flows down the Hayakawa arsenic-GSH pathway ATG -> MADG -> (MMAIII, DMAG -> DMAIII) with oxidation of the trivalent methyl species to the pentavalent MMAV and DMAV. Methylation uses a hysteretic Hill/Michaelis-Menten hybrid (MT1, MT2) driven by total ATG, GSH-adduct hydrolysis (HDm, HDd) uses a switch-like sigmoid, and the GSH-bound adducts ATG and MADG are effluxed through multidrug-resistance proteins (MRP) by Michaelis-Menten kinetics. An oxidative-stress antioxidant response is engaged above a threshold arsenite exposure through an indirect-response block on thioredoxin reductase (TR) that up-regulates GSH, MRP and the methyltransferase AS3MT; its strength is set by the dimensionless dose signal S = (iAsIIIinit - threshold) / threshold and enters the metabolic equations through tanh(S). The model is deterministic (fmincon point estimates, no between-subject or residual random effects) and is intended as a liver module for whole-body arsenic PBTK models. Intracellular states and extracellular (medium) states are tracked separately; the published figures report arsenite, total MMA (MMAIII + MMAV) and total DMA (DMAIII + DMAV). The model carries the documented unit looseness of the source: states are bare numbers that the equations treat as amounts in some terms and as micromolar concentrations in the saturation ratios, so absolute initial conditions are taken from the paper's own figures rather than converted from the nominal exposure."
  reference <- "Stamatelos SK, Brinkerhoff CJ, Isukapalli SS, Georgopoulos PG. Mathematical model of uptake and metabolism of arsenic(III) in human hepatocytes - Incorporation of cellular antioxidant response and threshold-dependent behavior. BMC Syst Biol. 2011 Jan 25;5:16. doi:10.1186/1752-0509-5-16. PMID: 21266075. PMCID: PMC3302683. Optimized parameter values: Table 1. Model equations: Equations 1-23 (Model Development). Antioxidant-response threshold signal S and threshold = 0.1 uM: Model Development and Results (Figure 6). Time-course validation (0.1 uM, 48 h): Figure 4, top row, with experimental data from Styblo et al. (ref 51). Dose-response validation (0.1-10 uM, 24 h): Figure 5, with experimental data from Drobna et al. (ref 53, donor C, 63 y white female)."
  vignette <- "Stamatelos_2011_arsenic_hepatocyte"
  paper_specific_parameters <- c(
    "ki_madg_methylation",
    "ki_atg_methylation",
    "Vmaxd",
    "Vmaxm",
    "Vmaxt1",
    "Vmaxt2",
    "fGSHd",
    "fGSHm",
    "iAsIIIinit",
    "kATGint",
    "kDMAG",
    "kDMAIIIint",
    "kDMAext",
    "kMADGint",
    "kMMAIIIint",
    "kMMAext",
    "kTRinact",
    "kiAsIIIint",
    "k_iasiiiext_iasiiiint",
    "k_DMAIIIint_DMAVint",
    "k_MMAIIIint_MMAVint",
    "nTR",
    "fold_dma_efflux",
    "iasiii_threshold",
    "f_inact_second_methylation",
    "k_thioredoxin_reductase",
    "kbase_aqp9_efflux",
    "fold_mma_efflux"
  )
  units <- list(time = "min", dosing = "umol/L", concentration = "umol/L")

  # The experimental exposure is arsenite placed in the incubation medium at
  # time 0, so the dosing target is the extracellular arsenite state.
  dosing <- c("iAsIIIext")

  # Paper-mechanistic in vitro states: intracellular arsenicals (bare numbers
  # the equations treat as concentrations in the saturation ratios), the
  # cumulative effluxed extracellular arsenicals, and the four regulatory
  # activities of the antioxidant response. None is an instance of a canonical
  # PK compartment role.
  paper_specific_compartments <- c(
    "iAsIIIint",
    "ATGint",
    "MADGint",
    "MMAIIIint",
    "MMAVint",
    "DMAGint",
    "DMAIIIint",
    "DMAVint",
    "iAsIIIext",
    "ATGext",
    "MADGext",
    "MMAVext",
    "MMAIIIext",
    "DMAVext",
    "DMAIIIext",
    "TR",
    "GSH",
    "MRP",
    "AS3MT"
  )

  compartmentData <- list(
    iAsIIIint = list(
      analyte = "arsenite (iAsIII)",
      units = "nominal",
      specimen = "tissue",
      verified = TRUE
    ),
    ATGint = list(
      analyte = "arsenic triglutathione (ATG)",
      units = "nominal",
      specimen = "tissue",
      verified = TRUE
    ),
    MADGint = list(
      analyte = "monomethylarsonic diglutathione (MADG)",
      units = "nominal",
      specimen = "tissue",
      verified = TRUE
    ),
    MMAIIIint = list(
      analyte = "monomethylarsonous acid (MMAIII)",
      units = "nominal",
      specimen = "tissue",
      verified = TRUE
    ),
    MMAVint = list(
      analyte = "monomethylarsonic acid (MMAV)",
      units = "nominal",
      specimen = "tissue",
      verified = TRUE
    ),
    DMAGint = list(
      analyte = "dimethylarsinic glutathione (DMAG)",
      units = "nominal",
      specimen = "tissue",
      verified = TRUE
    ),
    DMAIIIint = list(
      analyte = "dimethylarsinous acid (DMAIII)",
      units = "nominal",
      specimen = "tissue",
      verified = TRUE
    ),
    DMAVint = list(
      analyte = "dimethylarsinic acid (DMAV)",
      units = "nominal",
      specimen = "tissue",
      verified = TRUE
    ),
    iAsIIIext = list(
      analyte = "arsenite (iAsIII)",
      units = "nominal",
      specimen = "culture medium",
      verified = TRUE
    ),
    ATGext = list(
      analyte = "arsenic triglutathione (ATG)",
      units = "nominal",
      specimen = "culture medium",
      verified = TRUE
    ),
    MADGext = list(
      analyte = "monomethylarsonic diglutathione (MADG)",
      units = "nominal",
      specimen = "culture medium",
      verified = TRUE
    ),
    MMAVext = list(
      analyte = "monomethylarsonic acid (MMAV)",
      units = "nominal",
      specimen = "culture medium",
      verified = TRUE
    ),
    MMAIIIext = list(
      analyte = "monomethylarsonous acid (MMAIII)",
      units = "nominal",
      specimen = "culture medium",
      verified = TRUE
    ),
    DMAVext = list(
      analyte = "dimethylarsinic acid (DMAV)",
      units = "nominal",
      specimen = "culture medium",
      verified = TRUE
    ),
    DMAIIIext = list(
      analyte = "dimethylarsinous acid (DMAIII)",
      units = "nominal",
      specimen = "culture medium",
      verified = TRUE
    ),
    TR = list(
      analyte = "thioredoxin reductase activity",
      units = "1/min",
      specimen = "tissue",
      verified = TRUE
    ),
    GSH = list(
      analyte = "glutathione production activity (relative)",
      units = "relative",
      specimen = "tissue",
      verified = TRUE
    ),
    MRP = list(
      analyte = "multidrug-resistance protein activity (relative)",
      units = "relative",
      specimen = "tissue",
      verified = TRUE
    ),
    AS3MT = list(
      analyte = "arsenic methyltransferase activity (relative)",
      units = "relative",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (primary human hepatocytes)",
    n_subjects = 1L,
    n_studies = 2L,
    donors = "Parameterized against time-course data from Styblo et al. (primary human hepatocytes, 0.1 uM arsenite, 48 h) and dose-response data from Drobna et al. donor C (a white female in her 60s, 0.1-10 uM arsenite, 24 h), chosen for similarity to the Styblo donor",
    system = "Primary cultured human hepatocytes exposed to arsenite in the incubation medium",
    dose_range = "0.1 to 10 umol/L arsenite (iAsIII)",
    duration = "48 h time course (0.1 uM) and 24 h dose response (0.1-10 uM)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Deterministic model: the 43 Table 1 parameters are fmincon point estimates fitted in MATLAB (ode15s solver); no between-subject variability, no residual-error model and no parameter uncertainty are reported, so every ini() entry is fixed().",
      "Low-dose (sub-threshold) parameters were fitted to the 0.1 uM Styblo time course assuming no induced antioxidant response; the remaining parameters were fitted to the Drobna 0.1-10 uM dose response.",
      "The antioxidant-response threshold concentration was set to 0.1 uM by sensitivity testing (Figure 6).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Every value is a fixed deterministic point estimate from Table 1
    # (fmincon optimization in MATLAB); the model carries no random effects.
    # Parameter names follow the paper's own symbols (Table 1, Equations
    # 1-23), ASCII-transliterated: the AQP9 time constant tau_e is the
    # paper's 'tau_e' and nTR is the paper's TR-inactivation Hill coefficient
    # 'N'. Reaction/parameter numbers in the comments are the Table 1 rows.
    # =====================================================================

    # ---- Transport of arsenite across the cell membrane -------------------
    k_iasiiiext_iasiiiint <- fixed(1.613);  label("Mass-transfer coefficient for arsenite influx via AQP9 (1/min)")   # Table 1 #20 kinf = 1.613
    kbase_aqp9_efflux <- fixed(4.2);      label("Basal (initial) AQP9 efflux rate constant for arsenite (1/min)")    # Table 1 #19 k0 = 4.2
    kss <- fixed(4.26);    label("Steady-state AQP9 efflux rate constant for arsenite (1/min)")       # Table 1 #17 kss = 4.26
    time_constant_aqp9_inactivation <- fixed(10);    label("Time constant of AQP9 gate inactivation (min)")                     # Table 1 #18 tau_e = 10

    # ---- Glutathione conjugation and ATG/MADG/DMAG hydrolysis -------------
    kATGint <- fixed(0.25);      label("Arsenite + GSH conjugation to ATG, catalysed by GST (1/min)")              # Table 1 #1 kATGint = 0.25
    kiAsIIIint <- fixed(320);    label("ATG hydrolysis back to arsenite (1/min)")                                 # Table 1 #6 kiAsIIIint = 320
    kMADGint <- fixed(90);       label("MMAIII + GSH conjugation to MADG, catalysed by GST (1/min)")              # Table 1 #2 kMADGint = 90
    kMMAIIIint <- fixed(1200);   label("MADG hydrolysis rate constant producing MMAIII (1/min)")                  # Table 1 #7 kMMAIIIint = 1200
    kDMAG <- fixed(0.0122);      label("DMAIII + GSH conjugation to DMAG, catalysed by GST (1/min)")              # Table 1 #3 kDMAG = 0.0122
    kDMAIIIint <- fixed(0.8472); label("DMAG hydrolysis rate constant producing DMAIII (1/min)")                  # Table 1 #12 kDMAIIIint = 0.8472

    # ---- Oxidation of trivalent to pentavalent methyl arsenicals ---------
    k_MMAIIIint_MMAVint <- fixed(0.2375);  label("Oxidation of MMAIII to MMAV (1/min)")   # Table 1 #5 koxm = 0.2375
    k_DMAIIIint_DMAVint <- fixed(33.254);  label("Oxidation of DMAIII to DMAV (1/min)")   # Table 1 #4 koxd = 33.254

    # ---- First methylation (ATG -> MADG): hysteretic Hill/MM hybrid (eq 7)
    Vmaxm <- fixed(50);     label("Maximal rate of ATG (first) methylation (pmol/min)")       # Table 1 #27 Vmaxm = 50
    km_atg_methylation <- fixed(9.32);     label("Half-saturation constant of ATG methylation (uM)")         # Table 1 #28 Kmm = 9.32
    hill_atg_methylation <- fixed(1.22);      label("Hill coefficient of ATG methylation (unitless)")                  # Table 1 #29 n1 = 1.22
    kd_atg_methylation <- fixed(0.315);    label("Dissociation constant for sigmoidal Vmaxm (uM)")           # Table 1 #30 Kd1 = 0.315
    ki_atg_methylation <- fixed(1.53);     label("Uncompetitive inhibition constant of ATG methylation (uM)") # Table 1 #31 Kim = 1.53

    # ---- Second methylation (MADG -> DMAG): hysteretic Hill/MM hybrid (eq 8)
    Vmaxd <- fixed(8);      label("Maximal rate of MADG (second) methylation (pmol/min)")     # Table 1 #33 Vmaxd = 8
    km_madg_methylation <- fixed(0.034);    label("Half-saturation constant of MADG methylation (uM)")        # Table 1 #34 Kmd = 0.034
    hill_madg_methylation <- fixed(1.83);      label("Hill coefficient of MADG methylation (unitless)")                 # Table 1 #35 n2 = 1.83
    kd_madg_methylation <- fixed(2.33);     label("Dissociation constant for sigmoidal Vmaxd (uM)")           # Table 1 #36 Kd2 = 2.33
    ki_madg_methylation <- fixed(1);        label("Uncompetitive inhibition constant of MADG methylation (uM)") # Table 1 #32 Kid = 1
    f_inact_second_methylation <- fixed(50);        label("Coefficient of second-methylation inactivation by S (unitless)")  # Table 1 #38 fA = 50

    # ---- Switch-like hydrolysis inhibition of MADG and DMAG (eqs 9-10) ----
    fGSHm <- fixed(0.992);  label("Coefficient of inhibition of MADG hydrolysis (unitless)")   # Table 1 #10 fGSHm = 0.992
    fGSHd <- fixed(0.9988); label("Coefficient of inhibition of DMAG hydrolysis (unitless)")   # Table 1 #13 fGSHd = 0.9988
    hill_madg_hydrolysis_inhibition <- fixed(8);         label("Hill coefficient of MADG-hydrolysis inhibition (unitless)") # Table 1 #8 n3 = 8
    kd_madg_hydrolysis_inhibition <- fixed(12.94);    label("Dissociation constant of MADG-hydrolysis inhibition (uM)") # Table 1 #9 Kd3 = 12.94

    # ---- MRP-mediated efflux of GSH-bound adducts (eqs 11-12) -------------
    Vmaxt1 <- fixed(0.35);  label("Maximal rate of ATG efflux via MRP (pmol/min)")     # Table 1 #23 Vmaxt1 = 0.35
    km_atg_efflux <- fixed(2.3);     label("Half-saturation constant of ATG efflux (uM)")       # Table 1 #24 Kmt1 = 2.3
    Vmaxt2 <- fixed(1.237); label("Maximal rate of MADG efflux via MRP (pmol/min)")    # Table 1 #14 Vmaxt2 = 1.237
    km_madg_efflux <- fixed(19.47);   label("Half-saturation constant of MADG efflux (uM)")      # Table 1 #15 Kmt2 = 19.47

    # ---- First-order efflux of methylated arsenicals (eqs 13-16) ----------
    kMMAext <- fixed(0.0006); label("First-order efflux rate constant of MMA (1/min)") # Table 1 #21 kMMAext = 0.0006
    fold_mma_efflux <- fixed(0.2);         label("Coefficient of MMA efflux modulation by S (unitless)")   # Table 1 #22 fm = 0.2
    kDMAext <- fixed(0.002);  label("First-order efflux rate constant of DMA (1/min)") # Table 1 #25 kDMAext = 0.002
    fold_dma_efflux <- fixed(3);           label("Coefficient of DMA efflux modulation by S (unitless)")   # Table 1 #26 fd = 3

    # ---- Antioxidant / indirect-response regulation (eqs 3-6) ------------
    k_thioredoxin_reductase <- fixed(0.99);         label("First-order rate constant for TR signalling (1/min)")      # Table 1 #39 kTR = 0.99
    kTRinact <- fixed(987.13);  label("First-order rate constant for TR inactivation (1/min)")    # Table 1 #40 kTRinact = 987.13
    ic50_thioredoxin_reductase_inactivation <- fixed(15);           label("Dimensionless TR-inactivation constant (eqs 3a/3b) (unitless)")   # Table 1 #41 TRC = 15
    hill_thioredoxin_reductase <- fixed(1.75);         label("Hill coefficient of TR inactivation by MMAIII (unitless)")        # Table 1 #42 N = 1.75
    rbase_thioredoxin_reductase <- fixed(9.27);         label("Baseline (steady-state) TR activity (1/min)")              # Table 1 #43 TR0 = 9.27
    ksyn_gsh <- fixed(704.96);      label("Rate constant of GSH-production up-regulation (1/min)")     # Table 1 #11 kgin = 704.96
    ksyn_mrp <- fixed(512.27);      label("Rate constant of MRP up-regulation (1/min)")               # Table 1 #16 kmin = 512.27
    ksyn_as3mt <- fixed(1.64);        label("Rate constant of AS3MT up-regulation (1/min)")             # Table 1 #37 kain = 1.64

    # ---- Exposure / threshold (not in Table 1; Model Development + Fig 6) --
    iAsIIIinit <- fixed(0.1);   label("Nominal arsenite exposure concentration driving the dose signal S; override per scenario (uM)")  # Model Development: S = (iAsIIIinit - threshold) / threshold; 0.1 uM is the Figure 4 scenario
    iasiii_threshold <- fixed(0.1);    label("Antioxidant-response threshold concentration (uM)")  # Results / Figure 6: threshold set to 0.1 uM by sensitivity testing

    # ---- Residual error ---------------------------------------------------
    addSd <- fixed(0);  label("Additive residual SD on the reported arsenical readout; deterministic model, no reported residual error (not stated)")
  })

  model({
    # ---- Derived first-order decay constants (eqs 4b, 5b, 6b) -------------
    # Chosen so that, with no arsenic present, TR = TR0 and the three
    # regulatory activities hold at a baseline of 1.
    kgdeg <- ksyn_gsh / rbase_thioredoxin_reductase
    kmdeg <- ksyn_mrp / rbase_thioredoxin_reductase
    kadec <- ksyn_as3mt * rbase_thioredoxin_reductase

    # ---- Dose signal S and its sigmoid switch (Model Development) ---------
    # S = (iAsIIIinit - threshold) / threshold. S = 0 at the threshold dose,
    # so tanh(S) = 0 and the antioxidant response is dormant; S grows with
    # dose and tanh(S) -> 1 engages the switch.
    S <- (iAsIIIinit - iasiii_threshold) / iasiii_threshold
    tanhS <- tanh(S)

    # ---- AQP9 conductance-based gate (eq 1b) -----------------------------
    AQP9 <- kbase_aqp9_efflux + (kss - kbase_aqp9_efflux) * (1 - exp(-t / time_constant_aqp9_inactivation))

    # ---- Total ATG available to the methyltransferase --------------------
    ATGtot <- ATGint + ATGext

    # ---- First methylation rate MADGui (eqs 7a-7b) -----------------------
    MT1 <- (ATGtot^hill_atg_methylation) / (kd_atg_methylation^hill_atg_methylation + ATGtot^hill_atg_methylation) * Vmaxm / km_atg_methylation
    MADGui <- MT1 * ATGint / (1 + (ATGint / km_atg_methylation) * (1 + ATGint / ki_atg_methylation))

    # ---- Second methylation rate DMAGui (eqs 8a-8b) ----------------------
    # The AS3MT inactivation signal fA*tanh(S) attenuates only this reaction.
    MT2 <- AS3MT / (f_inact_second_methylation * tanhS + 1) * (ATGtot^hill_madg_methylation) / (kd_madg_methylation^hill_madg_methylation + ATGtot^hill_madg_methylation) * Vmaxd / km_madg_methylation
    DMAGui <- MT2 * MADGint / (1 + (MADGint / km_madg_methylation) * (1 + ATGint / ki_madg_methylation))

    # ---- Switch-like hydrolysis of MADG and DMAG (eqs 9-10) --------------
    # GSH up-regulation attenuates hydrolysis, so the per-reaction factor is
    # inversely proportional to GSH (GS-Pm = kMMAIIIint / GSH).
    HGSH <- (ATGtot^hill_madg_hydrolysis_inhibition) / (kd_madg_hydrolysis_inhibition^hill_madg_hydrolysis_inhibition + ATGtot^hill_madg_hydrolysis_inhibition)
    GSPm <- kMMAIIIint / GSH
    GSPd <- kDMAIIIint / GSH
    HDm <- (1 - fGSHm * tanhS) * (1 - HGSH + tanhS * HGSH) * GSPm * MADGint
    HDd <- (1 - fGSHd * tanhS) * GSPd * DMAGint

    # ---- MRP-mediated efflux of GSH-bound adducts (eqs 11-12) ------------
    MRPa <- Vmaxt1 / km_atg_efflux
    MRPm <- MRP * Vmaxt2 / km_madg_efflux
    effATG <- MRPa * ATGint / (1 + ATGint / km_atg_efflux)
    effMADG <- MRPm * MADGint / (1 + MADGint / km_madg_efflux)

    # ---- First-order efflux of methylated arsenicals (eqs 13-16) ---------
    effMMAV <- ((fold_mma_efflux - 1) * tanhS + 1) * kMMAext * MMAVint
    effMMAIII <- ((fold_mma_efflux - 1) * tanhS + 1) * kMMAext * MMAIIIint
    effDMAV <- ((fold_dma_efflux - 1) * tanhS + 1) * kDMAext * DMAVint
    effDMAIII <- ((fold_dma_efflux - 1) * tanhS + 1) * kDMAext * DMAIIIint

    # ---- Antioxidant-response regulators (eqs 3-6) -----------------------
    # Indirect-response inactivation of TR by MMAIII, gated by the dose
    # signal S; TR then drives GSH, MRP and AS3MT.
    HTR <- (MMAIIIint^hill_thioredoxin_reductase) / (ic50_thioredoxin_reductase_inactivation^hill_thioredoxin_reductase + MMAIIIint^hill_thioredoxin_reductase)
    d/dt(TR) <- k_thioredoxin_reductase * (rbase_thioredoxin_reductase - TR) - (S / ic50_thioredoxin_reductase_inactivation) * kTRinact * HTR
    d/dt(GSH) <- ksyn_gsh * (1 / TR) - kgdeg * GSH
    d/dt(MRP) <- ksyn_mrp * (1 / TR) - kmdeg * MRP
    d/dt(AS3MT) <- ksyn_as3mt * TR - kadec * AS3MT

    # ---- Intracellular arsenicals (eqs 1a, 17-23) ------------------------
    d/dt(iAsIIIint) <- k_iasiiiext_iasiiiint * iAsIIIext - AQP9 * iAsIIIint - kATGint * iAsIIIint + kiAsIIIint * ATGint
    d/dt(ATGint) <- kATGint * iAsIIIint - kiAsIIIint * ATGint - MADGui - effATG
    d/dt(MADGint) <- MADGui + kMADGint * MMAIIIint - DMAGui - HDm - effMADG
    d/dt(MMAIIIint) <- HDm - (kMADGint + k_MMAIIIint_MMAVint) * MMAIIIint - effMMAIII
    d/dt(MMAVint) <- k_MMAIIIint_MMAVint * MMAIIIint - effMMAV
    d/dt(DMAGint) <- DMAGui + kDMAG * DMAIIIint - HDd
    d/dt(DMAIIIint) <- HDd - (kDMAG + k_DMAIIIint_DMAVint) * DMAIIIint - effDMAIII
    d/dt(DMAVint) <- k_DMAIIIint_DMAVint * DMAIIIint - effDMAV

    # ---- Extracellular (medium) arsenicals (eqs 2, 11a, 12a, 13-16) ------
    d/dt(iAsIIIext) <- AQP9 * iAsIIIint - k_iasiiiext_iasiiiint * iAsIIIext
    d/dt(ATGext) <- effATG
    d/dt(MADGext) <- effMADG
    d/dt(MMAVext) <- effMMAV
    d/dt(MMAIIIext) <- effMMAIII
    d/dt(DMAVext) <- effDMAV
    d/dt(DMAIIIext) <- effDMAIII

    # ---- Regulator baselines (no arsenic: TR = TR0; GSH = MRP = AS3MT = 1)
    TR(0) <- rbase_thioredoxin_reductase
    GSH(0) <- 1
    MRP(0) <- 1
    AS3MT(0) <- 1

    # ---- Observables: the arsenic species reported in Figures 4-5 ---------
    # Intracellular are model-state values; extracellular are cumulative
    # effluxed amounts. Total MMA = MMAIII + MMAV, total DMA = DMAIII + DMAV.
    iAsIII_int <- iAsIIIint
    MMA_int <- MMAIIIint + MMAVint
    DMA_int <- DMAIIIint + DMAVint
    iAsIII_ext <- iAsIIIext
    MMA_ext <- MMAIIIext + MMAVext
    DMA_ext <- DMAIIIext + DMAVext

    # Deterministic model: designate intracellular arsenite as the nominal
    # endpoint; addSd is fixed at 0 (no residual error reported).
    Cc <- iAsIIIint
    Cc ~ add(addSd)
  })
}
