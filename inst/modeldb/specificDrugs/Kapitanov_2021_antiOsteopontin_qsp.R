Kapitanov_2021_antiOsteopontin_qsp <- function() {
  description <- paste(
    "QSP. Plasma-only site-of-action (SoA) feasibility model of an",
    "antagonistic monoclonal antibody against soluble osteopontin in",
    "rheumatoid arthritis, the 'right target' example of the Kapitanov 2021",
    "SoA framework (Figures 2-3). Because serum osteopontin is high (~10 nM)",
    "with very fast turnover (~10 min half-life), the authors did not build a",
    "full site-of-action model: a two-compartment antibody PK model with",
    "reversible, stepwise BIVALENT binding to osteopontin in plasma suffices",
    "to show that even non-viable doses give low trough target coverage. The",
    "two antibody arms bind sequentially (free mAb -> single complex ->",
    "double complex) with the characteristic factors of two of a 2:1",
    "binding scheme (Eqs 11-18). Target synthesis holds the 10 nM baseline at",
    "the drug-free steady state. Deterministic: the source reports no IIV and",
    "no residual-error magnitudes; it is a feasibility projection, not a",
    "fitted population model. Concentrations are molar (nM); the read-out is",
    "percent osteopontin neutralization (coverage) in plasma.",
    sep = " "
  )
  reference <- paste(
    "Kapitanov GI, Chabot JR, Narula J, Roy M, Neubert H, Palandra J,",
    "Farrokhi V, Johnson JS, Webster R, Jones HM (2021). A Mechanistic",
    "Site-Of-Action Model: A Tool for Informing Right Target, Right Compound,",
    "And Right Dose for Therapeutic Antagonistic Antibody Programs.",
    "Front Bioinform 1:731340. doi:10.3389/fbinf.2021.731340. PMCID:",
    "PMC9581070. Osteopontin example (Right Target / Figures 2-3); mAb PK",
    "from Table 3 (Cl/Q swap per the deposited SimBiology code, see the",
    "vignette); bivalent binding from Eqs 11-18; serum osteopontin level and",
    "turnover from the text.",
    sep = " "
  )
  vignette <- "Kapitanov_2021_site_of_action_qsp"

  # Both routes are projected: 300 mg SC into depot (Figure 2) and 1000 mg IV
  # directly into central as a concentration (Figure 3). Declared so the
  # article-dose check sees the IV central dose the vignette gives.
  dosing <- c("depot", "central")

  units <- list(time = "day", dosing = "nmol", concentration = "nM")

  covariateData <- list()

  # central = free mAb in plasma (paper DP), peripheral1 = free mAb in
  # peripheral tissue (paper DT). target_plasma, complex_plasma and
  # complex2_plasma are the paper-mechanistic osteopontin and single/double
  # mAb:osteopontin complexes; all hold a molar CONCENTRATION (nM). depot is a
  # dose AMOUNT (nmol).
  paper_specific_compartments <- c(
    "target_plasma",
    "complex_plasma",
    "complex2_plasma"
  )
  compartmentData <- list(
    depot = list(analyte = "anti-osteopontin mAb", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "anti-osteopontin mAb", units = "nM", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "anti-osteopontin mAb", units = "nM", specimen = "tissue", verified = TRUE),
    target_plasma = list(analyte = "free osteopontin", units = "nM", specimen = "plasma", verified = TRUE),
    complex_plasma = list(
      analyte = "mAb:osteopontin single complex",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    complex2_plasma = list(
      analyte = "mAb:(osteopontin)2 double complex",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "rheumatoid arthritis",
    dose_range = "Illustrative, non-viable projection doses: 300 mg SC and 1000 mg IV, both weekly (Figures 2-3).",
    notes = paste(
      "Deterministic feasibility projection, not a fitted population model.",
      "Antibody PK is the generic human two-compartment anchor of Table 3",
      "(Betts et al. 2018). Serum osteopontin ~10 nM with ~10 min half-life,",
      "from a human D3-leucine pulse-chase study and a nanoflow LC-MS/MS",
      "assay (text). Antibody affinities explored: KD = 1 nM, 100 pM (both",
      "regimens) and 10 pM (IV only).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Kapitanov 2021 SoA framework, osteopontin example (plasma-only,
    # bivalent binding). TIME = DAYS, CONCENTRATIONS = nM. All inputs fixed:
    # the paper fits nothing. Paper plasma volume VP -> canonical vc, paper
    # peripheral volume V2 -> canonical vp.
    # =====================================================================

    # --- Antibody two-compartment PK anchor (Table 3; Betts et al. 2018).
    #     Cl and Q follow the deposited SimBiology code (same Table 3 PK as
    #     the IL-33 example), which swaps the printed Table 3 Cl/Q; see the
    #     vignette Errata.
    lvc <- fixed(log(3.2)); label("Central (plasma) volume, paper VP (L)")       # Table 3 VP = 3.2 L
    lvp <- fixed(log(2.2)); label("Peripheral volume, paper V2 (L)")             # Table 3 V2 = 2.2 L
    lcl <- fixed(log(0.252)); label("Drug elimination clearance Cl (L/day)")     # Deposited SimBiology code / Betts 2018: Cl = 0.252 (Table 3 prints 0.454, swapped with Q)
    lq <- fixed(log(0.454)); label("Drug distributive clearance Q (L/day)")      # Deposited SimBiology code / Betts 2018: Q = 0.454 (Table 3 prints 0.252, swapped with Cl)
    lka <- fixed(log(0.26)); label("First-order SC absorption rate (1/day)")     # Table 3 ka = 0.26 1/d (assumed, Dirks and Meibohm 2010)
    fdepot <- fixed(0.60); label("SC bioavailability (fraction)")                   # Table 3 F = 60%

    # --- Drug-target binding (Binding Parameters). kon fixed at 1e6 M^-1 s^-1
    #     = 86.4 nM^-1 day^-1; koff = kon * KD is derived. Bivalent scheme.
    kon <- fixed(86.4); label("Drug-target association rate kon (1/nM/day)")     # Binding Parameters: kon = 1e6 M^-1 s^-1 (Foote and Eisen 1995) = 86.4 1/nM/day
    kd <- fixed(1.0); label("Drug-target dissociation constant KD (nM)")         # Osteopontin Example: KD = 1 nM base case (also 100 pM; 10 pM for IV)

    # --- Osteopontin turnover (text). Baseline 10 nM, half-life ~10 min, so
    #     kdeg = ln(2)/(10/1440 day) ~ 99.77 /day; synthesis holds baseline.
    rbase_target_plasma <- fixed(10); label("Initial free osteopontin in plasma (nM)")           # text: mean serum concentration ~10 nM
    kdeg <- fixed(99.77); label("Osteopontin degradation rate in plasma (1/day)") # text: half-life ~10 min -> ln(2)/(10/1440) = 99.77 /day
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
    # 1. Micro-rate constants. No site of action, so the SoA distribution
    #    terms drop out and the drug follows standard two-compartment PK:
    #    kpt = Q/VP (central->peripheral), ktp = Q/V2 (peripheral->central),
    #    VT = V2. kelC = kel for a soluble target; koff = kon*KD.
    # ===================================================================
    kel <- cl / vc
    kpt <- q / vc
    ktp <- q / vp
    vt <- vc * kpt / ktp # = vp
    kelc <- kel
    koff <- kon * kd
    ksynp <- kdeg * rbase_target_plasma # drug-free steady state holds osteopontin at tp0

    # ===================================================================
    # 2. Free antibody: plasma (central) and peripheral tissue
    #    (peripheral1). Eqs 1 and 3 with the SoA terms removed, plus the
    #    bivalent first-arm binding of Eq 11 (factor 2 forward).
    # ===================================================================
    d/dt(depot) <- -ka * depot
    d/dt(central) <- fdepot * ka * depot / vc +
      ktp * (vt / vc) * peripheral1 - kpt * central +
      koff * complex_plasma - 2 * kon * central * target_plasma - kel * central
    d/dt(peripheral1) <- kpt * (vc / vt) * central - ktp * peripheral1

    # ===================================================================
    # 3. Stepwise bivalent binding in plasma (Eqs 13, 15, 17). Single
    #    complex forms at 2*kon (two arms available) and releases at koff;
    #    the double complex forms at kon (one arm left) and releases at
    #    2*koff (two bound arms). Both complexes are eliminated at kelC.
    # ===================================================================
    d/dt(complex_plasma) <- 2 * kon * central * target_plasma - koff * complex_plasma -
      kon * complex_plasma * target_plasma + 2 * koff * complex2_plasma -
      kelc * complex_plasma
    d/dt(complex2_plasma) <- kon * complex_plasma * target_plasma -
      2 * koff * complex2_plasma - kelc * complex2_plasma
    d/dt(target_plasma) <- ksynp - kdeg * target_plasma +
      koff * complex_plasma - 2 * kon * central * target_plasma -
      kon * complex_plasma * target_plasma + 2 * koff * complex2_plasma

    # ===================================================================
    # 4. Drug-free initial condition (osteopontin at baseline).
    # ===================================================================
    target_plasma(0) <- rbase_target_plasma

    # ===================================================================
    # 5. Read-outs. Cc is the free plasma mAb concentration; cov_plasma is
    #    percent osteopontin neutralization (free-target reduction), the
    #    quantity Figures 2-3 plot. No residual error (deterministic).
    # ===================================================================
    Cc <- central
    cov_plasma <- 100 * (1 - target_plasma / rbase_target_plasma)
  })
}
