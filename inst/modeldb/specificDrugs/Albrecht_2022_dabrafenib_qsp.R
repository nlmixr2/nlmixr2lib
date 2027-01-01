Albrecht_2022_dabrafenib_qsp <- function() {
  description <- paste(
    "QSP (mechanistically coupled PK, MCPK). Coupled dabrafenib metabolism,",
    "occupancy-dependent CYP3A4 auto-induction, and ketoconazole drug-drug",
    "interaction model (Albrecht 2022). Replaces the empirical time- and",
    "dose-dependent clearance of Ouellet et al. (2013) with an explicit",
    "CYP3A4 reaction network linking dabrafenib, hydroxy-dabrafenib,",
    "carboxy-dabrafenib, desmethyl-dabrafenib, downstream metabolites, and",
    "cumulative excretion (urine and faeces) alongside a two-state oral",
    "ketoconazole PK module competing for free CYP3A4. CYP3A4 binds",
    "endogenous baseline substrates; when baseline-occupied CYP3A4 drops",
    "below a threshold (TE), CYP3A4 mRNA is transcribed and translated into",
    "additional free CYP3A4. Supports both the HPMC capsule reference",
    "formulation (FORM_SOLUTION = 0, lagged absorption) and the oral",
    "solution formulation (FORM_SOLUTION = 1, unlagged absorption with",
    "solution-specific apparent volumes and Q). Deterministic: fitted to",
    "mean clinical profiles from four published studies with no IIV and no",
    "residual-error model.",
    sep = " "
  )
  reference <- paste(
    "Albrecht M, Kogan Y, Kulms D, Sauter T. Mechanistically Coupled PK",
    "(MCPK) Model to Describe Enzyme Induction and Occupancy Dependent DDI",
    "of Dabrafenib Metabolism. Pharmaceutics. 2022;14(2):310.",
    "doi:10.3390/pharmaceutics14020310. PMID: 35214043; PMCID: PMC8875124.",
    "ODEs and unrounded final parameter estimates transcribed from the",
    "authors' MATLAB implementation (Supplementary_Code_2.m, corroborated",
    "by Supplementary_Code_5.m and Appendix A / Table A1). Fixed HPMC",
    "capsule PK parameters transferred from Ouellet D et al. (2013)",
    "J Clin Pharmacol 53(10):1041-1052 as tabulated in Supplemental",
    "Information S1 Table 1.",
    sep = " "
  )
  vignette <- "Albrecht_2022_dabrafenib_qsp"
  paper_specific_parameters <- c(
    "cyp3a4_0_total",
    "koff_cyp3a4_dabrafenib",
    "kcat_dabrafenib_hydroxydabrafenib",
    "kon_cyp3a4_hydroxydabrafenib",
    "koff_cyp3a4_hydroxydabrafenib",
    "kcat_hydroxydabrafenib_carboxydabrafenib",
    "vmax_carboxydabrafenib_desmethyldabrafenib",
    "km_carboxydabrafenib_desmethyldabrafenib",
    "kon_cyp3a4_desmethyldabrafenib",
    "koff_cyp3a4_desmethyldabrafenib",
    "kcat_desmethyldabrafenib_other_metabolites",
    "vmax_cyp2c19_desmethyldabrafenib",
    "km_cyp2c19_desmethyldabrafenib",
    "kon_cyp3a4_ketoconazole",
    "koff_cyp3a4_ketoconazole",
    "kcat_ketoconazole",
    "kon_cyp3a4_baseline",
    "koff_cyp3a4_baseline",
    "cthreshold_induction",
    "ktranslation_cyp3a4",
    "kexcretion_metabolite"
  )

  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  # Oral dabrafenib is dosed into `depot` (mg); oral ketoconazole is dosed
  # into `depot_ketoconazole` (mg).
  dosing <- c("depot", "depot_ketoconazole")

  covariateData <- list(
    FORM_SOLUTION = list(
      description = "Dabrafenib oral solution formulation indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HPMC capsule)",
      notes = paste(
        "1 = oral dabrafenib solution (Bershas et al. 2013, 95 mg radiolabeled",
        "single dose: switches absorption rate to kD = 4.5544 1/h with no lag",
        "time and switches apparent central/peripheral volumes and Q for",
        "dabrafenib and its metabolites to VcFS = 40.096 L, VpFS = 240.2 L,",
        "QFS = 0.97531 L/h per Supplementary_Code_2.m). 0 = HPMC capsule",
        "reference (Ouellet et al. 2013 and Suttle et al. 2014: Ka = 1.88 1/h,",
        "tlag = 0.482 h, VcF = 70.3 L, VpF = 174.0 L, QF = 3.3 L/h).",
        sep = " "
      ),
      source_name = "Dsolution"
    )
  )

  # Dabrafenib and hydroxy-dabrafenib use the canonical bare and `_ohdab`
  # compartment names (`depot`, `central`, `peripheral1`, `central_ohdab`,
  # `peripheral1_ohdab`). The ketoconazole states follow the Quinney 2013
  # `_ketoconazole` precedent; carboxy-dabrafenib, desmethyl-dabrafenib,
  # pooled downstream metabolites, cumulative excretion, and the explicit
  # CYP3A4 occupancy/induction states are declared as paper-specific states.
  paper_specific_compartments <- c(
    "depot_ketoconazole",
    "central_ketoconazole",
    "central_carbodab",
    "peripheral1_carbodab",
    "central_desmethyldab",
    "peripheral1_desmethyldab",
    "other_metabolites",
    "excretion",
    "cyp3a4_unbound",
    "cyp3a4_baseline",
    "cyp3a4_ketoconazole",
    "cyp3a4_dab",
    "cyp3a4_ohdab",
    "cyp3a4_desmethyldab",
    "cyp3a4_mrna",
    "cyp3a4_translation"
  )

  compartmentData <- list(
    cyp3a4_unbound = list(
      analyte = "free CYP3A4 enzyme",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    cyp3a4_baseline = list(
      analyte = "CYP3A4 enzyme occupied by endogenous baseline substrates",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    depot_ketoconazole = list(
      analyte = "ketoconazole",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_ketoconazole = list(
      analyte = "ketoconazole",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    ),
    cyp3a4_ketoconazole = list(
      analyte = "CYP3A4-ketoconazole complex",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    depot = list(
      analyte = "dabrafenib",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dabrafenib",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    ),
    cyp3a4_dab = list(
      analyte = "CYP3A4-dabrafenib complex",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    cyp3a4_ohdab = list(
      analyte = "CYP3A4-hydroxy-dabrafenib complex",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    cyp3a4_desmethyldab = list(
      analyte = "CYP3A4-desmethyl-dabrafenib complex",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_ohdab = list(
      analyte = "hydroxy-dabrafenib",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    ),
    central_carbodab = list(
      analyte = "carboxy-dabrafenib",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    ),
    central_desmethyldab = list(
      analyte = "desmethyl-dabrafenib",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    ),
    other_metabolites = list(
      analyte = "pooled downstream dabrafenib metabolites (M)",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    ),
    excretion = list(
      analyte = "cumulative excreted dabrafenib metabolites (urine and faeces)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dabrafenib",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral1_ohdab = list(
      analyte = "hydroxy-dabrafenib",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral1_carbodab = list(
      analyte = "carboxy-dabrafenib",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral1_desmethyldab = list(
      analyte = "desmethyl-dabrafenib",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    cyp3a4_mrna = list(
      analyte = "CYP3A4 mRNA",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    cyp3a4_translation = list(
      analyte = "smoothed CYP3A4 translation diagnostic state",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 4L,
    disease_state = paste(
      "Adults with BRAF-mutated solid tumours / metastatic melanoma",
      "(dabrafenib PK, metabolism, and DDI studies) and fasted adults",
      "(ketoconazole single-dose PK study).",
      sep = " "
    ),
    dose_range = paste(
      "Dabrafenib 95 mg single oral solution (Bershas 2013); dabrafenib",
      "50, 75, 100, and 150 mg BID HPMC capsules (Ouellet 2013); ketoconazole",
      "100, 200, and 400 mg single oral tablet (Heel 1982); dabrafenib 75 mg",
      "BID HPMC capsules for 22 days with concomitant ketoconazole 400 mg QD",
      "on days 19-22 (Suttle 2014).",
      sep = " "
    ),
    notes = paste(
      "Deterministic model fitted simultaneously to published mean clinical",
      "concentration-time and excretion profiles from four clinical studies",
      "(Ouellet et al. 2013, Bershas et al. 2013, Heel et al. 1982, and",
      "Suttle et al. 2014). No individual-level demographics, BSV, or",
      "residual-error estimates are reported. Experimental 3D melanoma",
      "spheroid assays (451LU, A375, SK-MEL-2) in the paper are separate",
      "in vitro pharmacology experiments and are not part of the ODE system.",
      sep = " "
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Dabrafenib HPMC capsule PK transferred from Ouellet et al. (2013)
    # Supplemental Information S1 Table 1 and Supplementary_Code_2.m
    # ---------------------------------------------------------------
    lka <- fixed(log(1.88)); label("Dabrafenib HPMC capsule absorption rate constant, Ka (1/h)") # Supplemental Table 1 and Supplementary_Code_2.m p.Ka = 1.88 (table unit prints L/h; ODE uses 1/h)
    ltlag <- fixed(log(0.482)); label("Dabrafenib HPMC capsule absorption lag time, tlag (h)") # Supplemental Table 1 and Supplementary_Code_2.m p.tlag = 0.482
    lvc <- fixed(log(70.3)); label("Dabrafenib HPMC capsule apparent central volume, Vc/F (L)") # Supplemental Table 1 and Supplementary_Code_2.m p.VcF = 70.3
    lvp <- fixed(log(174.0)); label("Dabrafenib HPMC capsule apparent peripheral volume, Vp/F (L)") # Supplemental Table 1 and Supplementary_Code_2.m p.VpF = 174.0 (differs from 154.0 in Ouellet 2013 and Supplementary_Code_1.m)
    lq <- fixed(log(3.3)); label("Dabrafenib HPMC capsule apparent intercompartmental clearance, Q/F (L/h)") # Supplemental Table 1 and Supplementary_Code_2.m p.QF = 3.3

    # ---------------------------------------------------------------
    # Structural normalisation constants for CYP3A4 regulation
    # ---------------------------------------------------------------
    cyp3a4_0_total <- fixed(1); label("Initial total CYP3A4 enzyme concentration, Etot (mg/L)") # Appendix A Etot = 1 and Supplementary_Code_2.m p.EC = 1
    lkst <- fixed(log(1)); label("CYP3A4 mRNA synthesis rate constant per baseline deficit, kst (1/h)") # Appendix A kst = 1 1/h; implicit unity multiplier in Supplementary_Code_2.m

    # ---------------------------------------------------------------
    # Dabrafenib oral solution PK (estimated; Table A1 & Supplementary_Code_2.m line 14)
    # ---------------------------------------------------------------
    lka_sol <- log(4.5544); label("Dabrafenib oral solution absorption rate constant, kD (1/h)") # Supplementary_Code_2.m p.kD = 4.5544; Table A1 kD (sol) = 4.55
    lvc_sol <- log(40.096); label("Dabrafenib oral solution apparent central volume, VcFS (L)") # Supplementary_Code_2.m p.VcFS = 40.096; Table A1 VcFS = 40.1
    lvp_sol <- log(240.2); label("Dabrafenib oral solution apparent peripheral volume, VpFS (L)") # Supplementary_Code_2.m p.VpFS = 240.2; Table A1 VpFS = 240.2
    lq_sol <- log(0.97531); label("Dabrafenib oral solution apparent intercompartmental clearance, QFS (L/h)") # Supplementary_Code_2.m p.QFS = 0.97531; Table A1 QFS = 0.98

    # ---------------------------------------------------------------
    # Ketoconazole oral PK (estimated; Table A1 & Supplementary_Code_2.m line 14)
    # ---------------------------------------------------------------
    lka_ketoconazole <- log(1.8301); label("Ketoconazole oral absorption rate constant, kK (1/h)") # Supplementary_Code_2.m p.KaK = 1.8301; Table A1 kK = 1.83
    lvc_ketoconazole <- log(51.05); label("Ketoconazole apparent central volume, VcK (L)") # Supplementary_Code_2.m p.VcK = 51.05; Table A1 VcK = 51.05

    # ---------------------------------------------------------------
    # CYP3A4 binding and catalytic rates for dabrafenib -> hydroxy-dabrafenib
    # ---------------------------------------------------------------
    kon_cyp3a4_dabrafenib <- 8.6349; label("CYP3A4 association rate constant for dabrafenib, k1b (L/mg/h)") # Supplementary_Code_2.m p.k1b = 8.6349; Table A1 k1b = 8.63
    koff_cyp3a4_dabrafenib <- 13.457; label("CYP3A4 dissociation rate constant for dabrafenib, k1r (1/h)") # Supplementary_Code_2.m p.k1r = 13.457; Table A1 k1r = 13.5
    kcat_dabrafenib_hydroxydabrafenib <- 2.7168; label("CYP3A4 catalytic conversion rate constant, dabrafenib to hydroxy-dabrafenib, k1f (1/h)") # Supplementary_Code_2.m p.k1f = 2.7168; Table A1 k1f = 2.72

    # ---------------------------------------------------------------
    # CYP3A4 binding and catalytic rates for hydroxy-dabrafenib -> carboxy-dabrafenib
    # ---------------------------------------------------------------
    kon_cyp3a4_hydroxydabrafenib <- 39.389; label("CYP3A4 association rate constant for hydroxy-dabrafenib, k2b (L/mg/h)") # Supplementary_Code_2.m p.k2b = 39.389; Table A1 k2b = 39.4
    koff_cyp3a4_hydroxydabrafenib <- 11.129; label("CYP3A4 dissociation rate constant for hydroxy-dabrafenib, k2r (1/h)") # Supplementary_Code_2.m p.k2r = 11.129; Table A1 k2r = 11.1
    kcat_hydroxydabrafenib_carboxydabrafenib <- 0.62106; label("CYP3A4 catalytic conversion rate constant, hydroxy-dabrafenib to carboxy-dabrafenib, k2f (1/h)") # Supplementary_Code_2.m p.k2f = 0.62106; Table A1 k2f = 0.62

    # ---------------------------------------------------------------
    # pH-dependent conversion: carboxy-dabrafenib -> desmethyl-dabrafenib
    # ---------------------------------------------------------------
    vmax_carboxydabrafenib_desmethyldabrafenib <- 0.14337; label("Maximum pH-dependent conversion rate, carboxy- to desmethyl-dabrafenib, k3v (mg/L/h)") # Supplementary_Code_2.m p.k3v = 0.14337; Table A1 k3v = 0.14
    km_carboxydabrafenib_desmethyldabrafenib <- 17.283; label("Michaelis constant for pH-dependent carboxy-dabrafenib conversion, k3km (mg/L)") # Supplementary_Code_2.m p.k3km = 17.283; Table A1 k3km = 17.28

    # ---------------------------------------------------------------
    # Desmethyl-dabrafenib elimination via CYP3A4 and CYP2C19+ pool
    # ---------------------------------------------------------------
    kon_cyp3a4_desmethyldabrafenib <- 2.1562; label("CYP3A4 association rate constant for desmethyl-dabrafenib, k4b (L/mg/h)") # Supplementary_Code_2.m p.k4b = 2.1562; Table A1 k4b = 2.16
    koff_cyp3a4_desmethyldabrafenib <- 20.155; label("CYP3A4 dissociation rate constant for desmethyl-dabrafenib, k4r (1/h)") # Supplementary_Code_2.m p.k4r = 20.155; Table A1 k4r = 20.2
    kcat_desmethyldabrafenib_other_metabolites <- 2.2635; label("CYP3A4 catalytic conversion rate constant, desmethyl-dabrafenib to M, k4f (1/h)") # Supplementary_Code_2.m p.k4f = 2.2635; Table A1 k4f = 2.26
    vmax_cyp2c19_desmethyldabrafenib <- 1.183; label("Maximum CYP2C19+ metabolic rate for desmethyl-dabrafenib, k4v (mg/L/h)") # Supplementary_Code_2.m p.k4v = 1.183; Table A1 k4v = 1.18
    km_cyp2c19_desmethyldabrafenib <- 8.8695; label("Michaelis constant for CYP2C19+ desmethyl-dabrafenib metabolism, k4km (mg/L)") # Supplementary_Code_2.m p.k4km = 8.8695; Table A1 k4km = 8.8

    # ---------------------------------------------------------------
    # CYP3A4 binding and catalytic clearance of ketoconazole
    # ---------------------------------------------------------------
    kon_cyp3a4_ketoconazole <- 23.982; label("CYP3A4 association rate constant for ketoconazole, k5b (L/mg/h)") # Supplementary_Code_2.m p.k5b = 23.982; Table A1 k5b = 24.0
    koff_cyp3a4_ketoconazole <- 5.0519; label("CYP3A4 dissociation rate constant for ketoconazole, k5r (1/h)") # Supplementary_Code_2.m p.k5r = 5.0519; Table A1 k5r = 5.05
    kcat_ketoconazole <- 1.0268; label("CYP3A4 catalytic clearance rate constant for ketoconazole, k5f (1/h)") # Supplementary_Code_2.m p.k5f = 1.0268; Table A1 k5f = 1.03

    # ---------------------------------------------------------------
    # CYP3A4 endogenous baseline occupancy and induction loop
    # ---------------------------------------------------------------
    kon_cyp3a4_baseline <- 5.7551; label("CYP3A4 baseline-substrate binding rate constant, k6b (1/h)") # Supplementary_Code_2.m p.k6b = 5.7551; Table A1 k6b = 5.76
    koff_cyp3a4_baseline <- 1.7941; label("CYP3A4 baseline-substrate dissociation rate constant, k6r (1/h)") # Supplementary_Code_2.m p.k6r = 1.7941; Table A1 k6r = 1.79
    cthreshold_induction <- 0.64989; label("Minimum baseline-occupied CYP3A4 threshold for induction, TE (mg/L)") # Supplementary_Code_2.m p.ET = 0.64989; Table A1 TE = 0.65
    ktranslation_cyp3a4 <- 0.60637; label("CYP3A4 mRNA translation rate constant, kt (1/h)") # Supplementary_Code_2.m p.kt = 0.60637; Table A1 kt = 0.61
    kdeg_mrna <- 10.107; label("CYP3A4 mRNA degradation rate constant, kRNAdeg (1/h)") # Supplementary_Code_2.m p.kdegRNA = 10.107; Table A1 kRNAdeg = 10.107

    # ---------------------------------------------------------------
    # Metabolite excretion (urine and faeces)
    # ---------------------------------------------------------------
    kexcretion_metabolite <- 0.018096; label("First-order metabolite excretion rate constant, kFU (1/h)") # Supplementary_Code_2.m p.FU = 0.018096; Table A1 FU = 0.02 (table prints [-] unit; ODE uses 1/h)
  })

  model({
    # 1. Back-transformed PK and structural parameters
    ka <- exp(lka)
    tlag <- exp(ltlag)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    kst <- exp(lkst)

    ka_sol <- exp(lka_sol)
    vc_sol <- exp(lvc_sol)
    vp_sol <- exp(lvp_sol)
    q_sol <- exp(lq_sol)

    ka_ketoconazole <- exp(lka_ketoconazole)
    vc_ketoconazole <- exp(lvc_ketoconazole)

    # Formulation selection: FORM_SOLUTION = 1 (oral solution) vs 0 (HPMC capsule)
    ka_dab <- FORM_SOLUTION * ka_sol + (1 - FORM_SOLUTION) * ka
    vc_dab <- FORM_SOLUTION * vc_sol + (1 - FORM_SOLUTION) * vc
    vp_dab <- FORM_SOLUTION * vp_sol + (1 - FORM_SOLUTION) * vp
    q_dab <- FORM_SOLUTION * q_sol + (1 - FORM_SOLUTION) * q
    tlag_dab <- (1 - FORM_SOLUTION) * tlag

    # 2. Reaction fluxes (Supplementary_Code_2.m function dabra)
    ph_mm <- vmax_carboxydabrafenib_desmethyldabrafenib * central_carbodab / (km_carboxydabrafenib_desmethyldabrafenib + central_carbodab)
    cyp2c19_mm <- vmax_cyp2c19_desmethyldabrafenib * central_desmethyldab / (km_cyp2c19_desmethyldabrafenib + central_desmethyldab)

    d0_use <- kon_cyp3a4_dabrafenib * cyp3a4_unbound * central - koff_cyp3a4_dabrafenib * cyp3a4_dab - kcat_dabrafenib_hydroxydabrafenib * cyp3a4_dab
    dh_use <- kon_cyp3a4_hydroxydabrafenib * cyp3a4_unbound * central_ohdab - koff_cyp3a4_hydroxydabrafenib * cyp3a4_ohdab - kcat_hydroxydabrafenib_carboxydabrafenib * cyp3a4_ohdab
    dd_use <- kon_cyp3a4_desmethyldabrafenib * cyp3a4_unbound * central_desmethyldab - koff_cyp3a4_desmethyldabrafenib * cyp3a4_desmethyldab - kcat_desmethyldabrafenib_other_metabolites * cyp3a4_desmethyldab
    b_use <- kon_cyp3a4_baseline * cyp3a4_unbound - koff_cyp3a4_baseline * cyp3a4_baseline
    keton_use <- kon_cyp3a4_ketoconazole * cyp3a4_unbound * central_ketoconazole - koff_cyp3a4_ketoconazole * cyp3a4_ketoconazole - kcat_ketoconazole * cyp3a4_ketoconazole

    # Threshold-gated baseline deficit driving CYP3A4 mRNA transcription
    baseline_deficit <- cthreshold_induction - cyp3a4_baseline
    if (baseline_deficit < 0) {
      baseline_deficit <- 0
    }

    # 3. ODE system (Supplementary_Code_2.m states c(1)-c(23), excluding
    #    unused reference curve c(6)/c(17) and neglected c(10) = E_DC)
    # CYP3A4 free and baseline-occupied pools
    d/dt(cyp3a4_unbound) <- ktranslation_cyp3a4 * cyp3a4_mrna - d0_use - dh_use - dd_use - b_use - keton_use
    d/dt(cyp3a4_baseline) <- b_use

    # Ketoconazole oral depot, central plasma concentration (mg/L), and CYP3A4 complex
    d/dt(depot_ketoconazole) <- -ka_ketoconazole * depot_ketoconazole
    d/dt(central_ketoconazole) <- ka_ketoconazole * depot_ketoconazole / vc_ketoconazole -
      kon_cyp3a4_ketoconazole * cyp3a4_unbound * central_ketoconazole + koff_cyp3a4_ketoconazole * cyp3a4_ketoconazole
    d/dt(cyp3a4_ketoconazole) <- keton_use

    # Dabrafenib oral depot (mg), central concentration (mg/L), and CYP3A4 complexes
    d/dt(depot) <- -ka_dab * depot
    d/dt(central) <- ka_dab * depot / vc_dab - q_dab / vc_dab * (central - peripheral1) -
      kon_cyp3a4_dabrafenib * cyp3a4_unbound * central + koff_cyp3a4_dabrafenib * cyp3a4_dab
    d/dt(cyp3a4_dab) <- d0_use
    d/dt(cyp3a4_ohdab) <- dh_use
    d/dt(cyp3a4_desmethyldab) <- dd_use

    # Dabrafenib metabolites (central concentrations in mg/L) and excretion
    d/dt(central_ohdab) <- -kexcretion_metabolite * central_ohdab - q_dab / vc_dab * (central_ohdab - peripheral1_ohdab) -
      kon_cyp3a4_hydroxydabrafenib * cyp3a4_unbound * central_ohdab + koff_cyp3a4_hydroxydabrafenib * cyp3a4_ohdab + kcat_dabrafenib_hydroxydabrafenib * cyp3a4_dab
    d/dt(central_carbodab) <- -kexcretion_metabolite * central_carbodab - q_dab / vc_dab * (central_carbodab - peripheral1_carbodab) -
      ph_mm + kcat_hydroxydabrafenib_carboxydabrafenib * cyp3a4_ohdab
    d/dt(central_desmethyldab) <- -kexcretion_metabolite * central_desmethyldab -
      q_dab / vc_dab * (central_desmethyldab - peripheral1_desmethyldab) -
      cyp2c19_mm + ph_mm - kon_cyp3a4_desmethyldabrafenib * cyp3a4_unbound * central_desmethyldab + koff_cyp3a4_desmethyldabrafenib * cyp3a4_desmethyldab
    d/dt(other_metabolites) <- -kexcretion_metabolite * other_metabolites + cyp2c19_mm + kcat_desmethyldabrafenib_other_metabolites * cyp3a4_desmethyldab
    d/dt(excretion) <- kexcretion_metabolite * (central_ohdab + central_carbodab + central_desmethyldab + other_metabolites)

    # Peripheral distribution compartments (mg/L)
    d/dt(peripheral1) <- q_dab / vp_dab * (central - peripheral1)
    d/dt(peripheral1_ohdab) <- q_dab / vp_dab * (central_ohdab - peripheral1_ohdab)
    d/dt(peripheral1_carbodab) <- q_dab / vp_dab * (central_carbodab - peripheral1_carbodab)
    d/dt(peripheral1_desmethyldab) <- q_dab / vp_dab * (central_desmethyldab - peripheral1_desmethyldab)

    # CYP3A4 mRNA induction and smoothed translation diagnostic (Figure 4C-D)
    d/dt(cyp3a4_mrna) <- kst * baseline_deficit - kdeg_mrna * cyp3a4_mrna
    d/dt(cyp3a4_translation) <- ktranslation_cyp3a4 * cyp3a4_mrna - cyp3a4_translation

    # Analytic pre-dose equilibrium initial conditions for CYP3A4 (Appendix A)
    cyp3a4_0_unbound <- (koff_cyp3a4_baseline / kon_cyp3a4_baseline * cyp3a4_0_total) / (1 + koff_cyp3a4_baseline / kon_cyp3a4_baseline)
    cyp3a4_unbound(0) <- cyp3a4_0_unbound
    cyp3a4_baseline(0) <- cyp3a4_0_total - cyp3a4_0_unbound

    # Absorption lag time applies only to HPMC capsules (FORM_SOLUTION = 0)
    alag(depot) <- tlag_dab

    # 4. Derived outputs in ng/mL (1000 * mg/L, matching Figure 3)
    Cc <- central * 1000
    Cc_ohdab <- central_ohdab * 1000
    Cc_carbodab <- central_carbodab * 1000
    Cc_desmethyldab <- central_desmethyldab * 1000
    Cc_ketoconazole <- central_ketoconazole * 1000

    # Total CYP3A4 enzyme pool and cumulative relative excretion (%)
    cyp3a4_total <- cyp3a4_unbound + cyp3a4_baseline + cyp3a4_dab +
      cyp3a4_ohdab + cyp3a4_desmethyldab + cyp3a4_ketoconazole
    dab_rel_total <- central + central_ohdab + central_carbodab +
      central_desmethyldab + other_metabolites + excretion
    excretion_pct <- 0
    if (dab_rel_total > 0) {
      excretion_pct <- 100 * excretion / dab_rel_total
    }
  })
}
