Chen_2014_adalimumab_immunogenicity_qsp <- function() {
  description <- "QSP (multiscale immunogenicity), adalimumab application. Chen 2014 Part 2 applies the Part 1 mechanistic antidrug-antibody (ADA) model to adalimumab (Humira, fully human IgG1 anti-TNF-alpha): subcellular T-epitope presentation on dendritic cells, T-helper and B-cell activation / proliferation / differentiation, plasma-cell ADA secretion, and a 3-compartment subcutaneous antigen PK with ADA-mediated (immune-complex and BCR-internalization) clearance. Encoded from the paper's published MATLAB code with 1 T-epitope (adalimumab heavy-chain CDR-3 epitope), 1 lumped effective MHC-II binder (DRB1*04:11, the Figure 2 demo subject; Kd = 57.44 nmol/L) and 1 lumped ADA affinity class -- deterministic single-subject simulation under the clinical 40 mg q2w SC regimen. See vignette for the paper's full 2-epitope / 6-MHC-II / 17-ADA-clone form, the population Monte-Carlo, and the reduction rationale."
  reference <- paste(
    "Chen X, Hickling TP, Vicini P.",
    "A Mechanistic, Multiscale Mathematical Model of Immunogenicity",
    "for Therapeutic Proteins: Part 2 - Model Applications.",
    "CPT Pharmacometrics Syst Pharmacol. 2014;3(9):e134.",
    "doi:10.1038/psp.2014.31.",
    "Model structure from the companion Part 1 (doi:10.1038/psp.2014.30).",
    "Adalimumab parameter set, equations and initial conditions from the",
    "published MATLAB supplement (PSP-2013-0133-s01/s02/s03.html):",
    "Main_human.m, f.m (differential equations) and Parameters.m.",
    sep = " "
  )
  vignette <- "Chen_2014_adalimumab_immunogenicity_qsp"
  paper_specific_parameters <- c(
    "n_bcr_per_bcell",
    "Vendo",
    "alphaAb",
    "alphaAgE",
    "betaAB",
    "betaAT",
    "betaAb",
    "betaAgE",
    "betaCmp",
    "betaFT",
    "betaID",
    "betaLP",
    "betaMB",
    "betaMD",
    "betaMHC",
    "betaMS",
    "betaMT",
    "betaNT",
    "betaPM",
    "betaPep",
    "betaSP",
    "cp0conc",
    "deltaID",
    "deltaMB",
    "deltaMT",
    "deltaNB",
    "deltaNT",
    "fracB1",
    "fracB2",
    "fracT1",
    "k_endosome_membrane",
    "kIntCplx",
    "koffC",
    "koffT",
    "konMHC",
    "rhoABM",
    "rhoABN",
    "rhoAT"
  )
  units <- list(
    time = "day",
    dosing = "pmole (adalimumab; 40 mg / 148 kDa = 270270 pmole nominal, F = 0.64)",
    concentration = "pM (adalimumab in plasma)"
  )
  dosing <- c("AgIS", "MS")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Mirrors the Part 1 file; the two antigen-distribution
  # states Agec / Agp are new in the adalimumab 3-compartment PK. verified =
  # FALSE means NOT independently checked against a reference assay.
  compartmentData <- list(
    AgIS = list(analyte = "adalimumab", units = NA_character_, specimen = "administration site", verified = FALSE),
    Ag = list(analyte = "adalimumab", units = NA_character_, specimen = "plasma", verified = FALSE),
    Agec = list(analyte = "adalimumab (extra-central)", units = NA_character_, specimen = "tissue", verified = FALSE),
    Agp = list(analyte = "adalimumab (peripheral)", units = NA_character_, specimen = "tissue", verified = FALSE),
    MS = list(analyte = "maturation signal (LPS)", units = NA_character_, specimen = "plasma", verified = FALSE),
    iDC = list(analyte = "immature dendritic cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    mDC = list(analyte = "mature dendritic cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    AgE = list(analyte = "adalimumab in DC endosome", units = NA_character_, specimen = "endosome", verified = FALSE),
    pE = list(
      analyte = "T-epitope peptide in endosome",
      units = NA_character_,
      specimen = "endosome",
      verified = FALSE
    ),
    cpE = list(
      analyte = "endogenous competing protein in endosome",
      units = NA_character_,
      specimen = "endosome",
      verified = FALSE
    ),
    cptE = list(
      analyte = "endogenous competing peptide in endosome",
      units = NA_character_,
      specimen = "endosome",
      verified = FALSE
    ),
    mhcE = list(analyte = "free MHC-II in endosome", units = NA_character_, specimen = "endosome", verified = FALSE),
    pmE = list(
      analyte = "T-epitope-MHC-II complex in endosome",
      units = NA_character_,
      specimen = "endosome",
      verified = FALSE
    ),
    cpmE = list(
      analyte = "competing peptide-MHC-II complex in endosome",
      units = NA_character_,
      specimen = "endosome",
      verified = FALSE
    ),
    pmM = list(
      analyte = "T-epitope-MHC-II complex on DC membrane",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    cpmM = list(
      analyte = "competing peptide-MHC-II complex on DC membrane",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    mhcM = list(
      analyte = "free MHC-II on DC membrane",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    NT = list(analyte = "naive helper T-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    aTn = list(
      analyte = "activated helper T-cells from naive",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    aTm = list(
      analyte = "activated helper T-cells from memory",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    MT = list(analyte = "memory helper T-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    FT = list(analyte = "functional helper T-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    NB = list(analyte = "naive B-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    aBn = list(
      analyte = "activated B-cells from naive",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    aBm = list(
      analyte = "activated B-cells from memory",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    MB = list(analyte = "memory B-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    SP = list(analyte = "short-lived plasma cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    LP = list(analyte = "long-lived plasma cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    Ab = list(analyte = "antidrug antibody (ADA)", units = NA_character_, specimen = "plasma", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    species = "human (North American population demo; single-subject DRB1*04:11)",
    n_subjects = 0,
    n_studies = 0,
    disease_state = "None fit. Adalimumab (anti-TNF-alpha) immunogenicity simulation. Immune parameters from the experimental-immunology literature (Part 1 Table S2, human column); adalimumab PK and T-epitope affinities from the Part 2 MATLAB supplement.",
    dose_range = "40 mg subcutaneous every 2 weeks (41 doses over 574 days), the clinical adalimumab regimen replicated in the paper's Figure 2-4 simulations.",
    regions = "North America (MHC-II DRB1 allele frequency from dbMHC); Figure 2 demo subject carries DRB1*04:11.",
    notes = "Deterministic mechanistic QSP; no IIV, no residual error in the packaged single-subject model. The paper adds inter-subject variability by random MHC-II allele draws (population frequency) and a log-normal adalimumab elimination rate (54.6% CV); that population layer is a simulation wrapper, documented in the vignette, not a structural part of the ODE model."
  )

  ini({
    # === All parameters fixed (deterministic QSP; values from the Part 2 ===
    # === adalimumab MATLAB supplement Parameters.m, human immune set) ===

    # 1) Adalimumab PK (3-compartment SC; supplement 'Therapeutic protein PK parameters')
    fdepot <- fixed(0.64)
    label("Adalimumab subcutaneous bioavailability (fraction)") # Parameters.m F_Bio
    ka_antigen <- fixed(0.28)
    label("SC absorption rate, injection site -> plasma (1/day)") # Parameters.m kaAg
    kel <- fixed(0.11370)
    label("Adalimumab plasma elimination rate (1/day)") # Parameters.m kel
    v_plasma <- fixed(2.75)
    label("Plasma volume (L)") # Parameters.m Vp
    k21 <- fixed(10000)
    label("Extra-central -> plasma distribution rate (1/day)") # Parameters.m k21
    # k12 = Vec/Vp*k21 with Vec = 0.36920 L (Parameters.m); folded to a constant
    # here because Vec enters the model only through k12.
    k12 <- fixed(0.36920 / 2.75 * 10000)
    label("Plasma -> extra-central distribution rate (1/day)") # Parameters.m k12
    k13 <- fixed(0.39930)
    label("Plasma -> peripheral distribution rate (1/day)") # Parameters.m k13
    k31 <- fixed(0.43256)
    label("Peripheral -> plasma distribution rate (1/day)") # Parameters.m k31

    # 2) Maturation signal (LPS) & dendritic cells (Part 1 section 1)
    betaMS <- fixed(0.3696)
    label("MS (LPS) elimination rate (1/day)") # Parameters.m BetaMS
    betaID <- fixed(0.0924)
    label("Immature DC death & homeostatic production rate (1/day)") # Parameters.m BetaID
    deltaID <- fixed(1.5)
    label("Maximum immature DC activation rate (1/day)") # Parameters.m DeltaID
    ec50_activation_idc <- fixed(9852)
    label("MS concentration for half-max ID activation (ng/L)") # Parameters.m KMS = 9.852e3
    betaMD <- fixed(0.2310)
    label("Mature DC death rate (1/day)") # Parameters.m BetaMD
    rbase_dc_immature <- fixed(5e7)
    label("Initial immature DC number (cells)") # Parameters.m ID0

    # 3) Antigen presentation on DCs (Part 1 section 2; supplement f.m endosomal eqs)
    alphaAgE <- fixed(14.4)
    label("Antigen internalization rate into DC (1/day)") # Parameters.m AlphaAgE
    betaAgE <- fixed(17.28)
    label("Antigen degradation rate in endosome (1/day)") # Parameters.m BetaAgE
    betaPep <- fixed(144)
    label("Epitope-peptide degradation rate in endosome (1/day)") # Parameters.m Beta_p
    betaMHC <- fixed(1.663)
    label("MHC-II degradation / homeostasis rate (1/day)") # Parameters.m BetaM
    betaPM <- fixed(0.1663)
    label("Peptide-MHC complex degradation rate (1/day)") # Parameters.m Beta_pM
    k_endosome_membrane <- fixed(28.8)
    label("Exocytosis rate, endosome -> membrane (1/day)") # Parameters.m kext
    kIntCplx <- fixed(14.4)
    label("Internalization rate, membrane -> endosome (1/day)") # Parameters.m kin
    Vendo <- fixed(4e-16)
    label("Endosome volume in one DC (L)") # Parameters.m VE
    v_dendritic_cell <- fixed(2.5388e-12)
    label("Volume of one dendritic cell (L)") # Parameters.m VD
    konMHC <- fixed(8.64e-3)
    label("On-rate for peptide-MHC-II binding (1/(pM*day))") # Parameters.m kon = 8.64e-3
    ec50_activation_t_naive <- fixed(400)
    label("Peptide-MHC on DC for half-max naive T activation (count)") # Parameters.m KpM_N
    ec50_activation_t_memory <- fixed(40)
    label("Peptide-MHC on DC for half-max memory T activation (count)") # Parameters.m KpM_M
    cp0conc <- fixed(110e6)
    label("Endogenous competing-protein plasma concentration (pM)") # Parameters.m cp0 = 110e6*Vp, /Vp = 110e6
    koffC <- fixed(8.64e-3 * 4e6)
    label("Competing peptide-MHC off-rate (1/day)") # Kd = 4 umol/L; Parameters.m koffN = kon*4000e3
    # T-epitope-MHC off-rate: Kd = koff/kon. Adalimumab heavy-chain CDR-3 epitope
    # against the Figure 2 demo allele DRB1*04:11, Kd = 57.44 nmol/L = 57440 pM
    # (supplement Parameters.m Affinity1_DR, 5th entry), times konMHC = 8.64e-3.
    koffT <- fixed(8.64e-3 * 57440)
    label("T-epitope-MHC off-rate (1/day)") # adalimumab epitope-1 vs DRB1*04:11, Kd = 57.44 nmol/L = 496.3

    # 4) T helper cell kinetics (Part 1 section 3)
    betaNT <- fixed(0.0029)
    label("Naive T-cell death rate (1/day)") # Parameters.m BetaNT
    deltaNT <- fixed(1.5)
    label("Maximum naive T-cell activation rate (1/day)") # Parameters.m DeltaNT
    rhoAT <- fixed(0.5973)
    label("Maximum activated T-cell proliferation rate (1/day)") # Parameters.m RhoAT
    betaAT <- fixed(0.18)
    label("Activated T-cell death rate (1/day)") # Parameters.m BetaAT
    deltaMT <- fixed(1.5)
    label("Maximum memory T-cell activation rate (1/day)") # Parameters.m DeltaMT
    betaMT <- fixed(2.7397e-4)
    label("Memory T-cell death rate (1/day)") # Parameters.m BetaMT = 2.7397e-4
    betaFT <- fixed(0.18)
    label("Functional T-cell death rate (1/day)") # Parameters.m BetaFT
    fracT1 <- fixed(0.5)
    label("Fraction of differentiating T cells to memory (unitless)") # Parameters.m f1
    rbase_tcell_naive <- fixed(1445)
    label("Initial naive T-cell number per T-epitope (cells)") # Parameters.m NT0 = 4.38e9*0.33/1e6

    # 5) B cell kinetics (Part 1 section 4)
    deltaNB <- fixed(3)
    label("Maximum naive B-cell activation rate (1/day)") # Parameters.m DeltaNB
    deltaMB <- fixed(3)
    label("Maximum memory B-cell activation rate (1/day)") # Parameters.m DeltaMB
    betaMB <- fixed(7.8278e-5)
    label("Memory B-cell death rate (1/day)") # Parameters.m BetaMB = 7.8278e-5
    betaSP <- fixed(0.2310)
    label("Short-lived plasma-cell death rate (1/day)") # Parameters.m BetaSP
    betaLP <- fixed(0.0050)
    label("Long-lived plasma-cell death rate (1/day)") # Parameters.m BetaLP
    rhoABN <- fixed(0.3333)
    label("Activated-B (from naive) proliferation rate (1/day)") # Parameters.m RhoAB_N
    rhoABM <- fixed(0.7273)
    label("Activated-B (from memory) proliferation rate (1/day)") # Parameters.m RhoAB_M
    betaAB <- fixed(0.2518)
    label("Activated B-cell death rate (1/day)") # Parameters.m BetaAB
    fracB1 <- fixed(0.5)
    label("Activated-B fraction to memory B (unitless)") # g1; Parameters.m g1
    fracB2 <- fixed(0.4)
    label("Activated-B fraction to short-lived plasma (unitless)") # g2; Parameters.m g2
    popmax_bcell_naive_per_tcell <- fixed(10)
    label("Carrying capacity, 1 FT cell for naive B activation (unitless)") # Parameters.m CC_N
    popmax_b_memory_per_t_helper <- fixed(100)
    label("Carrying capacity, 1 FT cell for memory B activation (unitless)") # Parameters.m CC_M
    n_bcr_per_bcell <- fixed(75000)
    label("BCR number per B cell (receptors/cell)") # Parameters.m BRN
    ec50_activation_bcr <- fixed(1)
    label("Occupied BCR for half-max naive B activation (count)") # Parameters.m K_R
    kaff_bcr <- fixed(1e-6)
    label("Ag-BCR/Ab association constant; middle ADA clone (1/pM)") # Parameters.m Ka(9) = 1e-6*2^0
    rbase_bcell_naive <- fixed(5200)
    label("Initial naive B-cell number, lumped over 17 sub-clones (cells)") # Parameters.m sum(NB0) = 1.3e9*4e-6

    # 6) ADA (antibody) disposition (Part 1 section 5)
    alphaAb <- fixed(8.64e8)
    label("Ab secretion rate per plasma cell (molecules/(cell*day))") # Parameters.m AlphaA
    betaAb <- fixed(0.030130435)
    label("Free Ab elimination rate (1/day)") # Parameters.m BetaA
    betaCmp <- fixed(10 * 0.11370)
    label("Ag-Ab immune complex elimination rate (1/day)") # = 10*kel; Parameters.m BetaC = 10*kel

    # Initial free MHC-II in one DC endosome (pmole): DRB1 count 95100/2 molecules
    # per allele copy / Avogadro * 1e12 (Parameters.m ME0, DR entries).
    rbase_mhc_endosome <- fixed(47550 / 6.0221367e23 * 1e12)
    label("Initial free MHC-II per DC endosome (pmol)") # 7.896e-8 pmol; 95100/2 molecules/NA*1e12

    # No IIV; residual error nominal (deterministic QSP)
    propSd <- fixed(0.001)
    label("Residual proportional error; nominal (fraction)")
  })

  model({
    # --- 6) Adalimumab antigen PK (3-compartment SC); concentration needed early ---
    # Free antigen is approximated by total plasma antigen concentration (the
    # supplement solves the Ag/ADA/BCR binding equilibrium for free Ag each
    # step with fzero; rxode2 cannot embed an implicit solve, so this inherits
    # Part 1's free ~ total reduction). See vignette 'Assumptions and deviations'.
    AgConc <- Ag / v_plasma

    # ADA-mediated antigen sink: BCR internalization + immune-complex clearance
    # (supplement f.m dydt(2): -kin*ro*BCR - BetaC*2*ro*A).
    Bcells_total <- NB + aBn + aBm + MB
    BCRpmole <- (n_bcr_per_bcell / 6.0221367e11) * Bcells_total
    ro <- (kaff_bcr * AgConc) / (1 + kaff_bcr * AgConc + 1e-12)
    AgSink <- kIntCplx * ro * BCRpmole + 2 * ro * betaCmp * Ab

    d/dt(AgIS) <- -ka_antigen * AgIS
    d/dt(Ag) <- ka_antigen * AgIS - (kel + k13 + k12) * Ag + k21 * Agec + k31 * Agp - AgSink
    d/dt(Agec) <- k12 * Ag - k21 * Agec
    d/dt(Agp) <- k13 * Ag - k31 * Agp
    f(AgIS) <- fdepot

    # --- 1) Maturation signal & DC dynamics (supplement f.m dydt 5-7) ---
    MSconc <- MS / v_plasma
    actFrac <- MSconc / (MSconc + ec50_activation_idc + 1e-12)
    d/dt(MS) <- -betaMS * MS
    d/dt(iDC) <- betaID * (rbase_dc_immature - iDC) - deltaID * iDC * actFrac
    d/dt(mDC) <- deltaID * iDC * actFrac - betaMD * mDC

    # --- 2) Antigen presentation per mature DC (supplement f.m endosomal eqs) ---
    # Binding uses the endosomal MHC-II concentration mhcE/Vendo (the endosome is
    # tiny, so this concentration is large and antigen presentation fires -- this
    # /Vendo scaling and the homeostatic MHC term betaMHC*(ME0 - mhcE) are the
    # supplement-code forms, and are why this adalimumab model reproduces an ADA
    # response the Part 1 encoding could not. See vignette Errata.
    mhcEconc <- mhcE / Vendo
    AgEinflux <- alphaAgE * v_dendritic_cell * AgConc
    cpEinflux <- alphaAgE * v_dendritic_cell * cp0conc

    d/dt(AgE) <- AgEinflux - betaAgE * AgE
    d/dt(cpE) <- cpEinflux - betaAgE * cpE
    d/dt(pE) <- betaAgE * AgE - betaPep * pE - konMHC * pE * mhcEconc + koffT * pmE
    d/dt(cptE) <- betaAgE * cpE - betaPep * cptE - konMHC * cptE * mhcEconc + koffC * cpmE
    d/dt(mhcE) <- betaMHC * (rbase_mhc_endosome - mhcE) - konMHC * pE * mhcEconc + koffT * pmE - konMHC * cptE * mhcEconc + koffC * cpmE + kIntCplx * mhcM
    d/dt(pmE) <- konMHC * pE * mhcEconc - koffT * pmE - betaPM * pmE - k_endosome_membrane * pmE
    d/dt(cpmE) <- konMHC * cptE * mhcEconc - koffC * cpmE - betaPM * cpmE - k_endosome_membrane * cpmE
    d/dt(pmM) <- k_endosome_membrane * pmE - koffT * pmM
    d/dt(cpmM) <- k_endosome_membrane * cpmE - koffC * cpmM
    d/dt(mhcM) <- -kIntCplx * mhcM + koffT * pmM + koffC * cpmM

    # Peptide-MHC molecule number per DC (supplement: pM*1e-12*NA; 1e-12*NA = 6.0221e11)
    pM_num <- pmM * 6.0221367e11

    # --- 3) T helper cell activation & differentiation (supplement f.m T eqs) ---
    poolT <- mDC + NT + aTn + aTm + MT + 1e-12
    Dn <- (mDC / poolT) * (pM_num / (pM_num + ec50_activation_t_naive + 1e-12))
    Dm <- (mDC / poolT) * (pM_num / (pM_num + ec50_activation_t_memory + 1e-12))
    En <- (mDC / poolT) * ((pM_num - ec50_activation_t_naive) / (pM_num + ec50_activation_t_naive + 1e-12))
    Em <- (mDC / poolT) * ((pM_num - ec50_activation_t_memory) / (pM_num + ec50_activation_t_memory + 1e-12))

    d/dt(NT) <- betaNT * (rbase_tcell_naive - NT) - deltaNT * Dn * NT
    d/dt(aTn) <- deltaNT * Dn * NT + rhoAT * En * aTn - betaAT * aTn
    d/dt(aTm) <- deltaMT * Dm * MT + rhoAT * Em * aTm - betaAT * aTm
    d/dt(MT) <- rhoAT * (1 - En) * fracT1 * aTn + rhoAT * (1 - Em) * fracT1 * aTm - deltaMT * Dm * MT - betaMT * MT
    d/dt(FT) <- rhoAT * (1 - En) * (1 - fracT1) * aTn + rhoAT * (1 - Em) * (1 - fracT1) * aTm - betaFT * FT

    # --- 4) B cell activation & differentiation (supplement f.m B eqs, i=1 lumped) ---
    Rbcr <- ro * n_bcr_per_bcell
    Ffun <- Rbcr / (ec50_activation_bcr + Rbcr + 1e-12)
    Gfun <- (1 - ro) * Ffun
    Hfun <- (Rbcr - ec50_activation_bcr) / (Rbcr + ec50_activation_bcr + 1e-12)
    poolB <- NB + aBn + aBm + MB + 1e-12
    Pn <- (popmax_bcell_naive_per_tcell * FT) / (popmax_bcell_naive_per_tcell * FT + poolB)
    Pm <- (popmax_b_memory_per_t_helper * FT) / (popmax_b_memory_per_t_helper * FT + poolB)

    d/dt(NB) <- -deltaNB * Ffun * Pn * NB
    d/dt(aBn) <- deltaNB * Gfun * Pn * NB + rhoABN * Hfun * Pn * aBn - betaAB * aBn
    d/dt(aBm) <- deltaMB * Gfun * Pm * MB + rhoABM * Hfun * Pm * aBm - betaAB * aBm
    d/dt(SP) <- rhoABN * (1 - Hfun) * Pn * fracB2 * aBn + rhoABM * (1 - Hfun) * Pm * fracB2 * aBm - betaSP * SP
    d/dt(LP) <- rhoABN * (1 - Hfun) * Pn * (1 - fracB1 - fracB2) * aBn + rhoABM * (1 - Hfun) * Pm * (1 - fracB1 - fracB2) * aBm - betaLP * LP
    d/dt(MB) <- rhoABN * (1 - Hfun) * Pn * fracB1 * aBn + rhoABM * (1 - Hfun) * Pm * fracB1 * aBm - deltaMB * Ffun * Pm * MB - betaMB * MB

    # --- 5) ADA (Ab) disposition (supplement f.m dydt A); alphaAb molecules/(cell.day) -> pmole via /6.0221e11 ---
    AbProd <- (alphaAb / 6.0221367e11) * (SP + LP)
    frac_unbound <- (1 - ro) * (1 - ro)
    frac_bound <- 2 * ro - ro * ro
    d/dt(Ab) <- AbProd - betaAb * frac_unbound * Ab - betaCmp * frac_bound * Ab

    # === Initial conditions (supplement Parameters.m) ===
    iDC(0) <- rbase_dc_immature
    NT(0) <- rbase_tcell_naive
    NB(0) <- rbase_bcell_naive
    # All others start at 0

    # Observation: adalimumab plasma concentration (pM); paper Figure 2a
    Cc <- AgConc
    Cc ~ prop(propSd)
  })
}
