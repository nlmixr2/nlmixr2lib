Kapitanov_2021_antiIL33_qsp <- function() {
  description <- paste(
    "QSP. Site-of-action (SoA) mechanistic model of an antagonistic",
    "monoclonal antibody against soluble IL-33 in asthma (site of action =",
    "lung), the fully-worked IL-33 feasibility example of the Kapitanov 2021",
    "SoA framework (Figure 4, Table 5). The base three-compartment",
    "target-binding model (free mAb in plasma, peripheral tissue and the lung",
    "SoA; reversible binding to IL-33 in plasma and at the SoA; drug-target",
    "complex in plasma and SoA) is extended with an endogenous soluble ST2",
    "(sST2) decoy that competes with the mAb for IL-33 in plasma. IL-33 is",
    "synthesized at the SoA only and distributes to plasma, where it is",
    "degraded, sequestered by sST2 or bound by drug; sST2 is synthesized and",
    "degraded in plasma only. Target synthesis and the SoA-to-plasma target",
    "and sST2:IL-33-complex initial conditions are fixed by the drug-free",
    "steady state (the paper notes this can give a non-physiologic",
    "SoA-to-plasma target rate, reproduced here). Deterministic: the source",
    "reports no IIV and no residual-error magnitudes; it is a simulation",
    "framework, not a fitted population model. Concentrations are molar (nM);",
    "the primary read-out is percent IL-33 neutralization (coverage) in the",
    "lung. The model reproduces the authors' deposited MATLAB SimBiology file",
    "(Frontiers DataSheet1.ZIP, IL33_SoA_example.sbproj) and its Figure 5 to",
    "within ~0.5% at both antibody affinities; that code also settles a",
    "Table 3 Cl/Q printing swap used here (see the vignette Errata).",
    sep = " "
  )
  reference <- paste(
    "Kapitanov GI, Chabot JR, Narula J, Roy M, Neubert H, Palandra J,",
    "Farrokhi V, Johnson JS, Webster R, Jones HM (2021). A Mechanistic",
    "Site-Of-Action Model: A Tool for Informing Right Target, Right Compound,",
    "And Right Dose for Therapeutic Antagonistic Antibody Programs.",
    "Front Bioinform 1:731340. doi:10.3389/fbinf.2021.731340. PMCID:",
    "PMC9581070. Base model equations from Eqs 1-10 and 19-23; IL-33 example",
    "parameters and the sST2 competitor from Table 5 and the Figure 4 scheme;",
    "antibody PK from Table 3; binding from the Binding Parameters section.",
    sep = " "
  )
  vignette <- "Kapitanov_2021_site_of_action_qsp"

  units <- list(time = "day", dosing = "nmol", concentration = "nM")

  covariateData <- list()

  # central = free mAb in plasma (paper DP), peripheral1 = free mAb in
  # peripheral tissue (paper DT); the remaining states are paper-mechanistic
  # SoA / target / complex / decoy species of the SoA framework and do not map
  # onto canonical PK compartment roles. All species states hold a molar
  # CONCENTRATION (nM); depot holds a dose AMOUNT (nmol).
  paper_specific_compartments <- c(
    "drug_soa",
    "complex_plasma",
    "complex_soa",
    "il33_plasma",
    "il33_soa",
    "sst2_plasma",
    "sst2_il33_plasma"
  )
  paper_specific_parameters <- c("il33p0", "il33s0", "k_target_plasma_soa", "sst2p0")

  # Issue #482: what each ODE state holds. Drug/target/complex/decoy states are
  # concentrations in nM (the model is written in concentrations throughout, so
  # the second-order binding terms are molar); depot is a dose amount in nmol.
  # Verified against Eqs 1-7, Figure 4 and Table 5.
  compartmentData <- list(
    depot = list(analyte = "anti-IL-33 mAb", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "anti-IL-33 mAb", units = "nM", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "anti-IL-33 mAb", units = "nM", specimen = "tissue", verified = TRUE),
    drug_soa = list(analyte = "anti-IL-33 mAb", units = "nM", specimen = "tissue", verified = TRUE),
    complex_plasma = list(analyte = "mAb:IL-33 complex", units = "nM", specimen = "plasma", verified = TRUE),
    complex_soa = list(analyte = "mAb:IL-33 complex", units = "nM", specimen = "tissue", verified = TRUE),
    il33_plasma = list(analyte = "free IL-33", units = "nM", specimen = "plasma", verified = TRUE),
    il33_soa = list(analyte = "free IL-33", units = "nM", specimen = "tissue", verified = TRUE),
    sst2_plasma = list(analyte = "free soluble ST2 (sST2)", units = "nM", specimen = "plasma", verified = TRUE),
    sst2_il33_plasma = list(analyte = "sST2:IL-33 complex", units = "nM", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "asthma (site of action = lung)",
    dose_range = paste(
      "Illustrative projection doses, not fitted data: 100 mg SC every 4 weeks",
      "(Figure 5). The osteopontin PK anchor (Table 3) was also simulated at",
      "300 mg SC and 1000 mg IV weekly for the companion osteopontin example.",
      sep = " "
    ),
    notes = paste(
      "Deterministic feasibility projection, not a fitted population model.",
      "Antibody PK is the generic human two-compartment anchor of Table 3",
      "(Betts et al. 2018). Target concentrations are human: free IL-33 in",
      "lung 11 pM (200 pg/mg lung tissue in COPD/asthma, Cohen et al. 2015),",
      "free IL-33 in plasma 1.5 pM (27 pg/mL, Glueck et al. 2019), free sST2",
      "in plasma 27 pM (1 ng/mL, Oshikawa et al. 2001). Interstitial lung SoA",
      "volume 0.3 L (Shah and Betts 2012, as used for the paper's IL-13 lung",
      "example). The two antibody affinities explored in Figure 5 are KD = 10",
      "pM (projected to reach >90% lung IL-33 neutralization) and KD = 100 pM.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Kapitanov 2021 SoA model, IL-33 (anti-IL-33 mAb) example. TIME = DAYS,
    # CONCENTRATIONS = nM. All values are fixed inputs: the paper fits
    # nothing (it is a simulation framework), so there are no estimated
    # parameters, no IIV and no residual error. Derived quantities
    # (micro-rate constants, steady-state synthesis and SoA->plasma target
    # rates) are computed in model() from these inputs and Eqs 8-10, 19-23.
    #
    # The paper's plasma (central) volume is VP and its peripheral volume is
    # V2; these map to the canonical nlmixr2lib central/peripheral volumes
    # 'vc' and 'vp'. The equation comments below name the paper symbol so the
    # mapping stays auditable.
    # =====================================================================

    # --- Antibody two-compartment PK anchor (Table 3; Betts et al. 2018).
    lvc <- fixed(log(3.2)); label("Central (plasma) volume, paper VP (L)")       # Table 3 VP = 3.2 L
    lvp <- fixed(log(2.2)); label("Peripheral volume, paper V2 (L)")             # Table 3 V2 = 2.2 L
    lcl <- fixed(log(0.252)); label("Drug elimination clearance Cl (L/day)")     # Deposited SimBiology code (DataSheet1.ZIP) and Betts 2018: Cl = 0.252 L/d. Table 3 PRINTS Cl = 0.454 (swapped with Q); see vignette Errata.
    lq <- fixed(log(0.454)); label("Drug distributive clearance Q (L/day)")      # Deposited SimBiology code and Betts 2018: Q = 0.454 L/d. Table 3 PRINTS Q = 0.252 (swapped with Cl); see vignette Errata.
    lka <- fixed(log(0.26)); label("First-order SC absorption rate (1/day)")     # Table 3 ka = 0.26 1/d (assumed, Dirks and Meibohm 2010)
    fdepot <- fixed(0.60); label("SC bioavailability (fraction)")                   # Table 3 F = 60%

    # --- SoA geometry / drug distribution inputs (Drug Distribution
    #     Parameters; Eqs 8-10). ratio is the steady-state SoA:plasma free-drug
    #     concentration ratio; vs is the interstitial SoA (lung) volume.
    kpuu_site_of_action <- fixed(0.30); label("SoA:plasma free-drug concentration ratio (fraction)") # Drug Distribution Parameters: 30% standard for non-brain/non-muscle tissue
    v_soa <- fixed(0.3); label("Interstitial SoA (lung) volume VS (L)")             # IL-13 lung example: interstitial lung volume 0.3 L (Shah and Betts 2012)

    # --- Drug-target binding (Binding Parameters; Table 1). kon fixed at
    #     1e6 M^-1 s^-1 = 86.4 nM^-1 day^-1; koff = kon * KD is derived.
    kon <- fixed(86.4); label("Drug-target association rate kon (1/nM/day)")     # Binding Parameters: kon assumed 1e6 M^-1 s^-1 (Foote and Eisen 1995) = 86.4 1/nM/day
    kd <- fixed(0.010); label("Drug-target dissociation constant KD (nM)")       # Figure 5: KD assumed 10 pM (the affinity reaching >90% lung coverage); 100 pM is the other scenario

    # --- IL-33 target turnover and distribution (Table 5). SoA degradation is
    #     zero: Figure 4 shows IL-33 degraded in plasma only.
    kdeg_il33p <- fixed(4.2); label("IL-33 degradation rate in plasma (1/day)")  # Table 5 kdeg_IL33p = 4.2 1/day (~4 h half-life, Cohen et al. 2015)
    kdeg_il33s <- fixed(0); label("IL-33 degradation rate at SoA (1/day)")       # Figure 4: IL-33 is degraded in plasma only, not at the SoA
    k_target_plasma_soa <- fixed(0.13); label("IL-33 distribution rate, plasma to SoA (1/day)") # Table 5 kps_IL33 = 0.13 1/day (= Qtarget/VP, Eq 22)

    # --- Drug-free initial target / decoy concentrations (Table 5; pM -> nM).
    il33p0 <- fixed(0.0015); label("Initial free IL-33 in plasma (nM)")          # Table 5 IL33p_0 = 1.5 pM = 0.0015 nM
    il33s0 <- fixed(0.011); label("Initial free IL-33 at SoA/lung (nM)")         # Table 5 IL33s_0 = 11 pM = 0.011 nM
    sst2p0 <- fixed(0.027); label("Initial free sST2 in plasma (nM)")            # Table 5 sST2_0 = 27 pM = 0.027 nM

    # --- sST2 decoy kinetics (Table 5).
    kon_st2 <- fixed(358); label("IL-33:sST2 association rate (1/nM/day)")       # Table 5 kon_ST2 = 358 1/nM/day (Palmer et al. 2008)
    kd_st2 <- fixed(0.026); label("IL-33:sST2 dissociation constant KD (nM)")    # Table 5: KD_IL33_sST2 = 26 pM = 0.026 nM (Palmer et al. 2008); koff_ST2 = kon_ST2 * KD
    kdeg_sst2p <- fixed(2.6); label("sST2 degradation rate in plasma (1/day)")   # Table 5 kdeg_sST2p = 2.6 1/day (6.3 h half-life, Jacobs et al. 1993)
    kdeg_sst2_il33p <- fixed(2.6); label("sST2:IL-33 complex degradation rate in plasma (1/day)") # Table 5 kdeg_sST2_IL33p = kdeg_sST2p (assumed)
  })

  model({
    # ===================================================================
    # 0. Back-transform the log-scale PK parameters. vc = paper plasma
    #    volume VP; vp = paper peripheral volume V2.
    # ===================================================================
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl)
    q <- exp(lq)
    ka <- exp(lka)

    # ===================================================================
    # 1. Drug micro-rate constants (Table 1 derived forms; Eqs 8-10).
    #    ksp = ktp = Q/V2; kps = ratio*(Q/V2)*(VS/VP); kpt = Q/VP - kps.
    #    Complex distribution mirrors free-drug distribution (kpsC = kps,
    #    kspC = ksp). kelC = kel for a soluble target (Table 1). VT (derived,
    #    Eq 10) is used only in the peripheral exchange terms of Eqs 1 and 3;
    #    peripheral drug concentration itself is not a quantity of interest.
    # ===================================================================
    kel <- cl / vc
    ksp <- q / vp
    ktp <- q / vp
    kps <- kpuu_site_of_action * (q / vp) * (v_soa / vc)
    kpt <- q / vc - kps
    kpsc <- kps
    kspc <- ksp
    kelc <- kel
    vt <- vc * kpt / ktp # Eq 10
    koff <- kon * kd # Binding Parameters: koff = kon * KD
    koff_st2 <- kon_st2 * kd_st2 # Table 5: koff_ST2 = kon_ST2 * KD_IL33_sST2

    # ===================================================================
    # 2. Steady-state (drug-free) synthesis and SoA->plasma rates.
    #    IL-33 is made at the SoA only (ksyn in plasma = 0). All quantities
    #    are fixed by the drug-free equilibrium so that free IL-33, free sST2
    #    and the sST2:IL-33 complex hold at their Table 5 initial values with
    #    no drug present (Eqs 19-23 and the Table 5 "preserve equilibrium"
    #    formulas).
    # ===================================================================
    # sST2:IL-33 complex equilibrium: formation = dissociation + degradation.
    sst2_il33p0 <- kon_st2 * sst2p0 * il33p0 / (koff_st2 + kdeg_sst2_il33p)
    # sST2 plasma synthesis replaces free-sST2 degradation plus complex loss.
    ksyn_sst2p <- kdeg_sst2p * sst2p0 + kdeg_sst2_il33p * sst2_il33p0
    # SoA IL-33 synthesis replaces all plasma IL-33 losses (free degradation +
    # loss via complex degradation), converted to the SoA volume.
    ksyn_il33s <- (kdeg_il33p * il33p0 + kdeg_sst2_il33p * sst2_il33p0) * (vc / v_soa)
    # SoA->plasma IL-33 rate from the drug-free SoA balance (Eq 7, no drug,
    # kdeg_il33s = 0). With kpst << kspt this is the non-physiologic asymmetry
    # the Discussion flags.
    kspt <- (k_target_plasma_soa * (vc / v_soa) * il33p0 + ksyn_il33s) / il33s0

    # ===================================================================
    # 3. Free antibody: plasma (central), peripheral tissue (peripheral1),
    #    and SoA (drug_soa). Eqs 1-3. SC input is first-order from depot.
    # ===================================================================
    d/dt(depot) <- -ka * depot
    d/dt(central) <- fdepot * ka * depot / vc +
      ksp * (v_soa / vc) * drug_soa + ktp * (vt / vc) * peripheral1 -
      kps * central - kpt * central +
      koff * complex_plasma - kon * central * il33_plasma - kel * central # Eq 1
    d/dt(peripheral1) <- kpt * (vc / vt) * central - ktp * peripheral1 # Eq 3
    d/dt(drug_soa) <- kps * (vc / v_soa) * central - ksp * drug_soa +
      koff * complex_soa - kon * drug_soa * il33_soa # Eq 2

    # ===================================================================
    # 4. mAb:IL-33 complex in plasma and SoA. Eqs 4-5.
    # ===================================================================
    d/dt(complex_plasma) <- kspc * (v_soa / vc) * complex_soa - kpsc * complex_plasma +
      kon * central * il33_plasma - koff * complex_plasma - kelc * complex_plasma # Eq 4
    d/dt(complex_soa) <- kpsc * (vc / v_soa) * complex_plasma - kspc * complex_soa +
      kon * drug_soa * il33_soa - koff * complex_soa # Eq 5

    # ===================================================================
    # 5. Free IL-33 in plasma and at the SoA. Eqs 6-7, with the sST2 decoy
    #    binding added to the plasma balance (Figure 4) and plasma synthesis 0.
    # ===================================================================
    d/dt(il33_plasma) <- kspt * (v_soa / vc) * il33_soa - k_target_plasma_soa * il33_plasma +
      koff * complex_plasma - kon * central * il33_plasma -
      kdeg_il33p * il33_plasma -
      kon_st2 * il33_plasma * sst2_plasma + koff_st2 * sst2_il33_plasma # Eq 6 + sST2 binding
    d/dt(il33_soa) <- k_target_plasma_soa * (vc / v_soa) * il33_plasma - kspt * il33_soa +
      koff * complex_soa - kon * drug_soa * il33_soa +
      ksyn_il33s - kdeg_il33s * il33_soa # Eq 7

    # ===================================================================
    # 6. Soluble ST2 decoy and the sST2:IL-33 complex (plasma only; Figure 4).
    # ===================================================================
    d/dt(sst2_plasma) <- ksyn_sst2p - kdeg_sst2p * sst2_plasma -
      kon_st2 * sst2_plasma * il33_plasma + koff_st2 * sst2_il33_plasma
    d/dt(sst2_il33_plasma) <- kon_st2 * sst2_plasma * il33_plasma -
      koff_st2 * sst2_il33_plasma - kdeg_sst2_il33p * sst2_il33_plasma

    # ===================================================================
    # 7. Drug-free initial conditions (Table 5). Drug states start at zero.
    # ===================================================================
    il33_plasma(0) <- il33p0
    il33_soa(0) <- il33s0
    sst2_plasma(0) <- sst2p0
    sst2_il33_plasma(0) <- kon_st2 * sst2p0 * il33p0 / (koff_st2 + kdeg_sst2_il33p)

    # ===================================================================
    # 8. Read-outs. Cc is the free plasma mAb concentration; cov_soa and
    #    cov_plasma are percent IL-33 neutralization (coverage) at the SoA
    #    (lung) and in plasma -- the quantity Figures 2-5 plot. No residual
    #    error: the source is a deterministic projection.
    # ===================================================================
    Cc <- central
    cov_soa <- 100 * (1 - il33_soa / il33s0)
    cov_plasma <- 100 * (1 - il33_plasma / il33p0)
  })
}
