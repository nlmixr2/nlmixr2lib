Kapitanov_2021_gsk3050002_qsp <- function() {
  description <- paste(
    "QSP. Site-of-action (SoA) mechanistic model of GSK3050002, an",
    "antagonistic monoclonal antibody against soluble CCL20, with skin as the",
    "site of action -- the 'right compound' example of the Kapitanov 2021 SoA",
    "framework (Figures 6-7). The three-compartment target-binding model",
    "(free mAb in plasma, peripheral tissue and the skin SoA) uses stepwise",
    "BIVALENT binding (single and double mAb:CCL20 complexes in plasma and at",
    "the SoA, Eqs 11-18). CCL20 is synthesized in the skin only and",
    "eliminated in plasma only; its SoA-to-plasma distribution and skin",
    "synthesis are fixed by the drug-free steady state. The example asks what",
    "antibody affinity is needed for adequate skin CCL20 coverage, concluding",
    "the clinical GSK3050002 affinity (KD 350 pM) was too weak. Deterministic:",
    "the source reports no IIV and no residual-error magnitudes; it is a",
    "projection, not a fitted population model. Concentrations are molar (nM);",
    "the read-out is percent CCL20 neutralization (coverage) in skin.",
    sep = " "
  )
  reference <- paste(
    "Kapitanov GI, Chabot JR, Narula J, Roy M, Neubert H, Palandra J,",
    "Farrokhi V, Johnson JS, Webster R, Jones HM (2021). A Mechanistic",
    "Site-Of-Action Model: A Tool for Informing Right Target, Right Compound,",
    "And Right Dose for Therapeutic Antagonistic Antibody Programs.",
    "Front Bioinform 1:731340. doi:10.3389/fbinf.2021.731340. PMCID:",
    "PMC9581070. GSK3050002 / CCL20 example (Right Compound / Figures 6-7);",
    "two-compartment PK from Table 4 (Bouma et al. 2017); SC absorption and",
    "target distribution rate inherited from Table 3 / Table 5; target",
    "concentrations, affinity, turnover and the SoA:plasma ratio from the",
    "text; bivalent binding from Eqs 11-18.",
    sep = " "
  )
  vignette <- "Kapitanov_2021_site_of_action_qsp"

  # Both routes are projected: 300 mg SC into depot (Figure 7) and 20 mg/kg IV
  # directly into central as a concentration (Figure 6). Declared so the
  # article-dose check sees the IV central dose the vignette gives.
  dosing <- c("depot", "central")

  units <- list(time = "day", dosing = "nmol", concentration = "nM")

  covariateData <- list()

  # central = free mAb in plasma (paper DP), peripheral1 = free mAb in
  # peripheral tissue (paper DT). The remaining states are paper-mechanistic
  # SoA drug / target / single-complex / double-complex species; all hold a
  # molar CONCENTRATION (nM). depot is a dose AMOUNT (nmol).
  paper_specific_compartments <- c(
    "drug_soa",
    "complex_plasma",
    "complex_soa",
    "complex2_plasma",
    "complex2_soa",
    "ccl20_plasma",
    "ccl20_soa"
  )
  paper_specific_parameters <- c("k_target_plasma_soa")

  compartmentData <- list(
    depot = list(analyte = "GSK3050002", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "GSK3050002", units = "nM", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "GSK3050002", units = "nM", specimen = "tissue", verified = TRUE),
    drug_soa = list(analyte = "GSK3050002", units = "nM", specimen = "tissue", verified = TRUE),
    complex_plasma = list(analyte = "mAb:CCL20 single complex", units = "nM", specimen = "plasma", verified = TRUE),
    complex_soa = list(analyte = "mAb:CCL20 single complex", units = "nM", specimen = "tissue", verified = TRUE),
    complex2_plasma = list(analyte = "mAb:(CCL20)2 double complex", units = "nM", specimen = "plasma", verified = TRUE),
    complex2_soa = list(analyte = "mAb:(CCL20)2 double complex", units = "nM", specimen = "tissue", verified = TRUE),
    ccl20_plasma = list(analyte = "free CCL20", units = "nM", specimen = "plasma", verified = TRUE),
    ccl20_soa = list(analyte = "free CCL20", units = "nM", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "atopic dermatitis (site of action = skin)",
    dose_range = "Illustrative projection doses: 20 mg/kg IV bolus (Figure 6) and 300 mg SC every 2 weeks (Figure 7).",
    notes = paste(
      "Deterministic projection, not a fitted population model. Two-compartment",
      "PK from Table 4 (GSK3050002 in healthy volunteers, Bouma et al. 2017).",
      "SC absorption (ka, F) is inherited from Table 3 and the target",
      "plasma-to-SoA rate from Table 5, as the paper does. Interstitial skin",
      "SoA volume 1.125 L (Shah and Betts 2012). Free CCL20 is 30 pM in plasma",
      "and assumed 10-fold higher (300 pM) in skin, with ~15 min turnover and",
      "a measured 20% skin:plasma drug ratio (text). Antibody affinities",
      "explored: KD = 350 pM (the clinical GSK3050002 value), 35 pM and 3.5 pM.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Kapitanov 2021 SoA framework, GSK3050002 / CCL20 example (skin SoA,
    # bivalent binding). TIME = DAYS, CONCENTRATIONS = nM. All inputs fixed.
    # Paper plasma volume VP -> canonical vc, peripheral volume V2 -> vp.
    # =====================================================================

    # --- Antibody two-compartment PK (Table 4; Bouma et al. 2017). Table 4
    #     prints Cl and Q directly for GSK3050002 (no swap: this is a
    #     different PK source than the Table 3 anchor).
    lvc <- fixed(log(3.63)); label("Central (plasma) volume, paper VP (L)")      # Table 4 VP = 3.63 L
    lvp <- fixed(log(3.19)); label("Peripheral volume, paper V2 (L)")            # Table 4 V2 = 3.19 L
    lcl <- fixed(log(0.475)); label("Drug elimination clearance Cl (L/day)")     # Table 4 Cl = 0.475 L/d
    lq <- fixed(log(0.374)); label("Drug distributive clearance Q (L/day)")      # Table 4 Q = 0.374 L/d
    lka <- fixed(log(0.26)); label("First-order SC absorption rate (1/day)")     # Inherited Table 3 ka = 0.26 1/d (not re-listed in Table 4)
    fdepot <- fixed(0.60); label("SC bioavailability (fraction)")                   # Inherited Table 3 F = 60%

    # --- SoA geometry / drug distribution (Drug Distribution Parameters).
    kpuu_site_of_action <- fixed(0.20); label("SoA:plasma free-drug concentration ratio (fraction)") # text: measured skin:plasma drug ratio 20%
    v_soa <- fixed(1.125); label("Interstitial SoA (skin) volume VS (L)")           # text: interstitial skin volume 1.125 L (Shah and Betts 2012)

    # --- Drug-target binding (Binding Parameters). Bivalent scheme.
    kon <- fixed(86.4); label("Drug-target association rate kon (1/nM/day)")     # Binding Parameters: kon = 1e6 M^-1 s^-1 (Foote and Eisen 1995) = 86.4 1/nM/day
    kd <- fixed(0.35); label("Drug-target dissociation constant KD (nM)")        # text: KD = 350 pM (GSK3050002); also 35 pM and 3.5 pM

    # --- CCL20 turnover and distribution. Eliminated in plasma only; skin
    #     SoA degradation is zero (synthesized in skin, eliminated in plasma).
    kdeg_ccl20p <- fixed(66.54); label("CCL20 degradation rate in plasma (1/day)") # text: half-life ~15 min -> ln(2)/(15/1440) = 66.54 /day
    kdeg_ccl20s <- fixed(0); label("CCL20 degradation rate at SoA (1/day)")      # text: CCL20 eliminated in plasma only
    k_target_plasma_soa <- fixed(0.13); label("CCL20 distribution rate, plasma to SoA (1/day)") # Inherited Table 5 kps = 0.13 1/day (= Qtarget/VP)

    # --- Drug-free initial CCL20 concentrations (text; pM -> nM).
    rbase_target_plasma <- fixed(0.030); label("Initial free CCL20 in plasma (nM)")              # text: plasma CCL20 ~30 pM = 0.030 nM
    rbase_ccl20_soa <- fixed(0.300); label("Initial free CCL20 at SoA/skin (nM)")            # text: skin CCL20 assumed 10-fold plasma = 300 pM = 0.300 nM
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
    # 1. Drug micro-rate constants (Eqs 8-10). ksp = ktp = Q/V2;
    #    kps = ratio*(Q/V2)*(VS/VP); kpt = Q/VP - kps. Complex distribution
    #    mirrors free drug (kpsC = kps, kspC = ksp); kelC = kel; koff = kon*KD.
    # ===================================================================
    kel <- cl / vc
    ksp <- q / vp
    ktp <- q / vp
    kps <- kpuu_site_of_action * (q / vp) * (v_soa / vc)
    kpt <- q / vc - kps
    kpsc <- kps
    kspc <- ksp
    kelc <- kel
    vt <- vc * kpt / ktp
    koff <- kon * kd

    # ===================================================================
    # 2. Steady-state (drug-free) skin synthesis and SoA->plasma rate. CCL20
    #    is made in skin only; plasma loss (kdeg_ccl20p * TP0) is replaced by
    #    skin synthesis. The SoA->plasma rate follows from the drug-free skin
    #    balance (Eq 16, no drug, kdeg_ccl20s = 0).
    # ===================================================================
    ksyn_ccl20s <- kdeg_ccl20p * rbase_target_plasma * (vc / v_soa)
    kspt <- (k_target_plasma_soa * (vc / v_soa) * rbase_target_plasma + ksyn_ccl20s) / rbase_ccl20_soa

    # ===================================================================
    # 3. Free antibody: plasma, peripheral tissue, SoA (skin). Eqs 1-3 with
    #    the bivalent first-arm term (2*kon forward).
    # ===================================================================
    d/dt(depot) <- -ka * depot
    d/dt(central) <- fdepot * ka * depot / vc +
      ksp * (v_soa / vc) * drug_soa + ktp * (vt / vc) * peripheral1 -
      kps * central - kpt * central +
      koff * complex_plasma - 2 * kon * central * ccl20_plasma - kel * central
    d/dt(peripheral1) <- kpt * (vc / vt) * central - ktp * peripheral1
    d/dt(drug_soa) <- kps * (vc / v_soa) * central - ksp * drug_soa +
      koff * complex_soa - 2 * kon * drug_soa * ccl20_soa

    # ===================================================================
    # 4. Single mAb:CCL20 complex in plasma and SoA. Eqs 13-14.
    # ===================================================================
    d/dt(complex_plasma) <- kspc * (v_soa / vc) * complex_soa - kpsc * complex_plasma +
      2 * kon * central * ccl20_plasma - koff * complex_plasma -
      kon * complex_plasma * ccl20_plasma + 2 * koff * complex2_plasma -
      kelc * complex_plasma
    d/dt(complex_soa) <- kpsc * (vc / v_soa) * complex_plasma - kspc * complex_soa +
      2 * kon * drug_soa * ccl20_soa - koff * complex_soa -
      kon * complex_soa * ccl20_soa + 2 * koff * complex2_soa

    # ===================================================================
    # 5. Double mAb:(CCL20)2 complex in plasma and SoA. Eqs 17-18.
    # ===================================================================
    d/dt(complex2_plasma) <- kspc * (v_soa / vc) * complex2_soa - kpsc * complex2_plasma +
      kon * complex_plasma * ccl20_plasma - 2 * koff * complex2_plasma -
      kelc * complex2_plasma
    d/dt(complex2_soa) <- kpsc * (vc / v_soa) * complex2_plasma - kspc * complex2_soa +
      kon * complex_soa * ccl20_soa - 2 * koff * complex2_soa

    # ===================================================================
    # 6. Free CCL20 in plasma and at the SoA (skin). Eqs 15-16, bivalent,
    #    with plasma synthesis 0 (skin-only synthesis) and SoA degradation 0
    #    (plasma-only elimination).
    # ===================================================================
    d/dt(ccl20_plasma) <- kspt * (v_soa / vc) * ccl20_soa - k_target_plasma_soa * ccl20_plasma +
      koff * complex_plasma - 2 * kon * central * ccl20_plasma -
      kon * complex_plasma * ccl20_plasma + 2 * koff * complex2_plasma -
      kdeg_ccl20p * ccl20_plasma
    d/dt(ccl20_soa) <- k_target_plasma_soa * (vc / v_soa) * ccl20_plasma - kspt * ccl20_soa +
      koff * complex_soa - 2 * kon * drug_soa * ccl20_soa -
      kon * complex_soa * ccl20_soa + 2 * koff * complex2_soa +
      ksyn_ccl20s - kdeg_ccl20s * ccl20_soa

    # ===================================================================
    # 7. Drug-free initial conditions (text). Drug states start at zero.
    # ===================================================================
    ccl20_plasma(0) <- rbase_target_plasma
    ccl20_soa(0) <- rbase_ccl20_soa

    # ===================================================================
    # 8. Read-outs. Cc is the free plasma mAb concentration; cov_soa and
    #    cov_plasma are percent CCL20 neutralization (coverage) in skin and
    #    plasma -- the quantity Figures 6-7 plot. No residual error.
    # ===================================================================
    Cc <- central
    cov_soa <- 100 * (1 - ccl20_soa / rbase_ccl20_soa)
    cov_plasma <- 100 * (1 - ccl20_plasma / rbase_target_plasma)
  })
}
