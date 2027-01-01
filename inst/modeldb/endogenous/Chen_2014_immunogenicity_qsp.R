Chen_2014_immunogenicity_qsp <- function() {
  description <- "QSP (multiscale immunogenicity). Chen 2014 theoretical mechanistic model of antidrug-antibody (ADA) formation against therapeutic proteins: subcellular antigen presentation on dendritic cells, cellular T-helper and B-cell activation / proliferation / differentiation, and whole-body antigen and ADA disposition. Encoded with 1 T-epitope (j=1), 1 lumped effective binding MHC-II (representing 3 human MHC-II binders of the paper demo, all sharing the same affinity), 1 lumped ADA affinity class (i=1) and 1-compartment antigen PK -- deterministic simulation with human parameter set. See vignette for the paper's polyclonal 17-clone / 6-MHC-II full form and the reasons for the reduction."
  reference <- paste(
    "Chen X, Hickling TP, Vicini P.",
    "A Mechanistic, Multiscale Mathematical Model of Immunogenicity",
    "for Therapeutic Proteins: Part 1 - Theoretical Model.",
    "CPT Pharmacometrics Syst Pharmacol. 2014;3(9):e133.",
    "doi:10.1038/psp.2014.30.",
    "State variables from Supplementary Table S1.",
    "Parameter values from Supplementary Table S2 (human column).",
    "Equations from Supplementary Materials sections 1-6",
    "(Word document psp4201430-sup-0004.doc, equations 1-29 with sub-equations).",
    sep = " "
  )
  vignette <- "Chen_2014_immunogenicity_qsp"
  units <- list(
    time = "day",
    dosing = "pmole (antigenic protein; convert from mg via molecular weight)",
    concentration = "pM (antigenic protein in plasma)"
  )
  dosing <- c("Ag", "MS", "AgIS")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c("k_ext", "k_int_cplx", "cp0pl", "koffc", "kofft", "n_bcr_per_bcell")

  compartmentData <- list(
    MS = list(analyte = "antigenic protein", units = NA_character_, specimen = "administration site", verified = FALSE),
    iDC = list(
      analyte = "T-epitope presenting dendritic cells",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    mDC = list(
      analyte = "memory T-epitope presenting dendritic cells",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    AgE = list(
      analyte = "antigen presenting endosomes",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    pE = list(
      analyte = "processed antigen presenting endosomes",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    cpE = list(
      analyte = "cytoplasmic processed antigen presenting endosomes",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    cptE = list(
      analyte = "cytoplasmic processed T-epitope presenting endosomes",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    mhcE = list(
      analyte = "MHC-II molecules on antigen presenting endosomes",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    pmE = list(
      analyte = "processed antigen presenting macrophages",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    cpmE = list(
      analyte = "cytoplasmic processed antigen presenting macrophages",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    pmM = list(
      analyte = "processed MHC-II molecules on macrophages",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    cpmM = list(
      analyte = "cytoplasmic processed MHC-II molecules on macrophages",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    mhcM = list(
      analyte = "MHC-II molecules on macrophages",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    NT = list(analyte = "naive T-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    aTn = list(analyte = "activated naive T-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    aTm = list(analyte = "memory T-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    MT = list(analyte = "memory T-cells", units = NA_character_, specimen = "tumor", verified = FALSE),
    FT = list(analyte = "free tumor cells", units = NA_character_, specimen = "tumor", verified = FALSE),
    NB = list(analyte = "naive B-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    aBn = list(analyte = "activated naive B-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    aBm = list(analyte = "memory B-cells", units = NA_character_, specimen = "blood cell", verified = FALSE),
    MB = list(analyte = "memory B-cells", units = NA_character_, specimen = "tumor", verified = FALSE),
    SP = list(analyte = "soluble protein", units = NA_character_, specimen = "plasma", verified = FALSE),
    LP = list(analyte = "lymph node", units = NA_character_, specimen = "not applicable", verified = FALSE),
    Ab = list(analyte = "antibody", units = NA_character_, specimen = "plasma", verified = FALSE),
    AgIS = list(
      analyte = "antigenic protein in depot",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    Ag = list(analyte = "antigenic protein", units = NA_character_, specimen = "plasma", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    species = "human (theoretical / hypothetical antigenic protein)",
    n_subjects = 0,
    n_studies = 0,
    disease_state = "None (theoretical simulation, no clinical data fit). Parameters compiled from experimental immunology literature; see Supplementary Table S2 references.",
    dose_range = "50 mg/kg IV in the paper's Figure 4 hypothetical-Ag simulation (MW = 150 kDa); dose sweep 3.3e1 to 3.3e10 pmole in the Figure 5 sensitivity analysis.",
    regions = "n/a (no clinical trial)",
    notes = "Deterministic mechanistic QSP; no IIV, no residual error. See paper Methods 'Simulation of immune responses in human against a hypothetical antigen'. Encoded parameters use the human column of Supplementary Table S2."
  )

  ini({
    # === All parameters fixed (deterministic QSP, no data fit; Table S2 human values) ===

    # 1) Maturation signal (LPS) & dendritic cells (paper section 1)
    kel_ms  <- fixed(0.3696);   label("MS (LPS) elimination rate (1/day)")                        # Table S2 (Shi 2008 ref 2)
    kdeath_idc  <- fixed(0.0924);   label("Immature DC death & homeostatic production rate (1/day)")  # Table S2 (Merad 2009 ref 4)
    kact_idc <- fixed(1.5);      label("Maximum immature DC activation rate (1/day)")              # Table S2 (Lee 2009 ref 5)
    ec50_activation_idc     <- fixed(9852);     label("MS concentration for half-max ID activation (ng/L)")       # Table S2 (Saito 2006 ref 6)
    kdeath_md  <- fixed(0.2310);   label("Mature DC death rate (1/day)")                             # Table S2 (Diao 2006 ref 7)
    rbase_dc_immature    <- fixed(5e7);      label("Initial immature DC number (cells)")                       # Table S2 (Castiglione 2005 ref 26)

    # 2) Antigen presentation on DCs (paper section 2)
    kint_ag_e  <- fixed(14.4);      label("Antigen internalization rate into DC endosome (1/day)")               # Table S2 (Agrawal 1996 ref 8)
    kdeg_ag_e   <- fixed(17.28);     label("Antigen degradation rate in endosome (1/day)")                        # Table S2 (Agrawal 1996 ref 8)
    kdeg_pep   <- fixed(144);       label("Epitope-peptide degradation rate in endosome (1/day)")                # Table S2 (Agrawal 1996 ref 8)
    kdeg_mhc   <- fixed(1.663);     label("MHC-II degradation rate (1/day)")                                     # Table S2 (Cella 1997 ref 9)
    kdeg_pm    <- fixed(0.1663);    label("Peptide-MHC complex degradation rate (1/day)")                        # Table S2 (Cella 1997 ref 9)
    k_ext      <- fixed(28.8);      label("Exocytosis rate of peptide-MHC complex; endosome -> membrane (1/day)")# Table S2 (Agrawal 1996 ref 8)
    k_int_cplx  <- fixed(14.4);      label("Internalization rate of peptide-MHC & Ag-BCR; membrane -> endosome (1/day)")# Table S2 (Agrawal 1996 ref 8)
    v_endosome     <- fixed(4e-16);     label("Endosome volume in one dendritic cell (L)")                           # Table S2 (Agrawal 1996 ref 8)
    kon_mhc    <- fixed(8.64e-3);   label("On-rate constant for peptide-MHC-II binding (1/(pM*day))")            # Table S2 (Foote 1995 ref 1)
    ec50_activation_t_naive      <- fixed(400);       label("Number of peptide-MHC on DC for half-max naive T activation (unitless)")# Table S2 (Kimachi 1997 ref 10)
    ec50_activation_t_memory      <- fixed(40);        label("Number of peptide-MHC on DC for half-max memory T activation (unitless)")# Table S2 (Kimachi 1997 ref 10)
    cp0pl     <- fixed(3.025e8);   label("Endogenous competing-protein amount in plasma (pmol)")               # Table S2 (Agrawal 1996 ref 8)
    koffc     <- fixed(34560);     label("Off-rate constant for competing peptide-MHC binding (1/day)")         # Table S2 (Agrawal 1996 ref 8)
    kofft     <- fixed(150000 * 8.64e-3); label("Off-rate constant for T-epitope-MHC binding (1/day)")       # Ag-specific (Table S2 'koff'); Kd = koff/kon (supplement Eqs 5-8) with the demo T-epitope's Kd = 150 nmol/L = 150000 pM (Methods) and konMHC = 8.64e-3 /(pM*day) (Table S2): 150000 * 8.64e-3 = 1296 /day

    # 3) T helper cell kinetics (paper section 3)
    kdeath_nt   <- fixed(0.0029);     label("Naive T-cell death rate (1/day)")                          # Table S2 (McCune 2000 ref 12)
    kact_nt  <- fixed(1.5);        label("Maximum naive T-cell activation rate (1/day)")             # Table S2 (Lee 2009 ref 5)
    kgrow_at    <- fixed(0.5973);     label("Maximum activated T-cell proliferation rate (1/day)")      # Table S2 (Croft 1994 / Sundrud 2004 refs 14-15)
    kdeath_at   <- fixed(0.18);       label("Activated T-cell death rate (1/day)")                      # Table S2 (Kohler 2007 ref 16)
    kact_mt  <- fixed(1.5);        label("Maximum memory T-cell activation rate (1/day)")            # Table S2 (Lee 2009 ref 5)
    kdeath_mt   <- fixed(2.7397e-4);  label("Memory T-cell death rate (1/day)")                         # Table S2 (Hammarlund 2003 ref 17)
    kdeath_ft   <- fixed(0.18);       label("Functional T-cell death rate (1/day)")                     # Table S2 (Lee 2009 ref 5)
    frac_t1   <- fixed(0.5);        label("Fraction of activated T cells differentiating to memory T cells (unitless)")# Table S2 (Bell 1970 ref 18)
    rbase_tcell_naive      <- fixed(1445);       label("Initial naive T-cell number; per T-epitope (cells)")       # Table S2 (Castiglione 2005 / Delluc 2011 refs 26, 32)

    # 4) B cell kinetics (paper section 4)
    kact_nb  <- fixed(3);          label("Maximum naive B-cell activation rate (1/day)")             # Table S2 (Lee 2009 ref 5)
    kact_mb  <- fixed(3);          label("Maximum memory B-cell activation rate (1/day)")            # Table S2 (Lee 2009 ref 5)
    kdeath_mb   <- fixed(7.83e-5);    label("Memory B-cell death rate (1/day)")                         # Table S2 (Crotty 2004 ref 25)
    kdeath_sp   <- fixed(0.2310);     label("Short-lived plasma-cell death rate (1/day)")               # Table S2 (Castiglione 2005 ref 26)
    kdeath_lp   <- fixed(0.0050);     label("Long-lived plasma-cell death rate (1/day)")                # Table S2 (Slifka 1998 ref 27)
    kgrow_abn   <- fixed(0.3333);     label("Maximum activated-B proliferation rate (1/day)")# Table S2 (Tangye 2003 / Fecteau 2009 refs 22-23)
    kgrow_abm   <- fixed(0.7273);     label("Maximum activated-B proliferation rate (1/day)")# Table S2 (Tangye 2003 / Fecteau 2009 refs 22-23)
    kdeath_bcell   <- fixed(0.2518);     label("Activated B-cell death rate (1/day)")                      # Table S2 (Lee 2009 / Fecteau 2009 refs 5, 23)
    frac_b1   <- fixed(0.5);        label("Fraction of activated B cells differentiating to memory B (unitless)")# Table S2 (Bell 1970 ref 18)
    frac_b2   <- fixed(0.4);        label("Fraction of activated B cells differentiating to short-lived plasma (unitless)")# Table S2 (data fitting per Table S2 note)
    popmax_bcell_naive_per_tcell      <- fixed(10);         label("Carrying capacity of one FT cell for naive B activation (unitless)")# Table S2 (data fitting per Table S2 note)
    popmax_b_memory_per_t_helper      <- fixed(100);        label("Carrying capacity of one FT cell for memory B activation (unitless)")# Table S2 (Yefenof 1986 ref 21)
    n_bcr_per_bcell      <- fixed(75000);      label("BCR number per B cell (receptors/cell)")                   # Table S2 (Greer 2004 ref 20)
    ec50_activation_bcr      <- fixed(1);          label("Occupied BCR number for half-max naive B activation (unitless)")# Table S2 (Bell 1970 ref 18)
    kaff_bcr      <- fixed(1e-6);       label("Ag-BCR/Ab binding association constant; lumped middle clone, i=1 (1/pM)")# Table S2 note 1 (middle of 17-clone 2-fold ladder, Bell 1970 ref 18)
    rbase_bcell_naive      <- fixed(5200);       label("Initial naive B-cell number; i=1 lumped over 17 sub-clones (cells)")# Table S2 (Castiglione 2005 / Crotty 2003 refs 26, 33)

    # 5) ADA (antibody) disposition (paper section 5)
    kprod_ab  <- fixed(8.64e8);     label("Ab secretion rate per plasma cell (molecules/(cell*day))") # Table S2 (Auner / Hibi refs 28-29)
    kel_ab   <- fixed(0.0301);     label("Free Ab elimination rate (1/day)")                         # Table S2 (Castiglione 2005 ref 26)
    kel_cmp  <- fixed(0.0301);     label("Ag-Ab immune complex elimination rate; (paper notes as Ag-specific; set equal to kel_ab here as the neutral default) (1/day)")# paper 'Ag-specific'; see vignette Errata

    # 6) Antigen (therapeutic protein) PK (paper section 6, 1-compartment reduction of the extended 2-cpt model)
    kel_ag    <- fixed(log(2) / 2); label("Antigen plasma elimination rate; from paper t1/2 = 2 days (1/day)")# paper Methods (hypothetical Ag t1/2 = 2 days)
    ka_antigen     <- fixed(0);          label("Antigen absorption rate from injection site; 0 for IV dose (1/day)")# paper Methods (IV bolus)
    v_plasma       <- fixed(2.75);       label("Plasma volume (L)")                                        # Table S2

    # No IIV; residual error nominal (deterministic QSP)
    propSd <- fixed(0.001); label("Residual proportional error; nominal; deterministic model (fraction)")
  })

  model({
    # --- 1) Maturation signal & DC dynamics (Eqs 1-3) ---
    actFrac <- MS / (ec50_activation_idc * v_plasma + MS + 1e-12)
    d/dt(MS)  <- -kel_ms * MS
    d/dt(iDC) <- kdeath_idc * rbase_dc_immature - kdeath_idc * iDC - kact_idc * actFrac * iDC
    d/dt(mDC) <- kact_idc * actFrac * iDC - kdeath_md * mDC

    # --- 6) Antigen (therapeutic protein) PK; needed early so subcellular can reference AgConc ---
    AgConc <- Ag / v_plasma

    # --- 2) Antigen presentation per mature DC (Eqs 4-13; k=1 lumped MHC-II, j=1 T-epitope) ---
    # State variables (per-DC intensive):
    #   AgE   = antigenic protein in endosome (pmole)
    #   pE    = T-epitope peptide in endosome (pmole)
    #   mhcE  = free MHC-II in endosome (pmole)
    #   pmE   = T-epitope-MHC complex in endosome (pmole)
    #   pmM   = T-epitope-MHC complex on DC membrane (pmole)
    #   cpE   = endogenous competing protein in endosome (pmole)
    #   cptE  = competing peptide in endosome (pmole)
    #   cpmE  = competing peptide-MHC complex in endosome (pmole)
    #   cpmM  = competing peptide-MHC complex on DC membrane (pmole)
    #   mhcM  = free MHC-II on DC membrane (pmole)
    # Endosomal MHC-II synthesis (order-of-magnitude value; paper 'alphaM' not tabulated).
    # See vignette Errata for the rationale.
    Msynth <- kdeg_mhc * 1e-6

    AgEinflux <- kint_ag_e * AgConc * v_endosome
    cpEinflux <- kint_ag_e * (cp0pl / v_plasma) * v_endosome

    d/dt(AgE)  <- AgEinflux - kdeg_ag_e * AgE
    d/dt(pE)   <- kdeg_ag_e * AgE - kdeg_pep * pE - kon_mhc * pE * mhcE + kofft * pmE
    d/dt(cpE)  <- cpEinflux - kdeg_ag_e * cpE
    d/dt(cptE) <- kdeg_ag_e * cpE - kdeg_pep * cptE - kon_mhc * cptE * mhcE + koffc * cpmE
    d/dt(mhcE) <- Msynth - kdeg_mhc * mhcE - kon_mhc * pE * mhcE + kofft * pmE - kon_mhc * cptE * mhcE + koffc * cpmE + k_int_cplx * mhcM
    d/dt(pmE)  <- kon_mhc * pE * mhcE - kofft * pmE - kdeg_pm * pmE - k_ext * pmE
    d/dt(cpmE) <- kon_mhc * cptE * mhcE - koffc * cpmE - kdeg_pm * cpmE - k_ext * cpmE
    # Supplement Eqs 8, 12, 13: membrane complexes dissociate, releasing free
    # MHC-II on the membrane, which is internalized back to the endosome.
    d/dt(pmM)  <- k_ext * pmE - kofft * pmM
    d/dt(cpmM) <- k_ext * cpmE - koffc * cpmM
    d/dt(mhcM) <- -k_int_cplx * mhcM + kofft * pmM + koffc * cpmM

    # Total peptide-MHC on all DC membranes, in molecule number (Eq 14.2 with k=1, j=1):
    #   pM_j = pmM [pmole/DC] * 1e-12 [mol/pmole] * N_A [molec/mol] * mDC [DCs]
    #   1e-12 * 6.02e23 = 6.02e11
    pMtot <- pmM * 6.02e11 * mDC

    # --- 3) T helper cell activation & differentiation (Eqs 14-18) ---
    # D_{N,j} = mDC/(mDC + NT + aTn + aTm + MT) * pM/(pM + KpMN)     [naive activation function]
    # D_{M,j} = mDC/(mDC + NT + aTn + aTm + MT) * pM/(pM + KpMM)     [memory activation function]
    # E_{N,j} = mDC/(mDC + NT + aTn + aTm + MT) * (pM - KpMN)/(pM + KpMN)  [-1..+1: proliferate/differentiate]
    # E_{M,j} = mDC/(mDC + NT + aTn + aTm + MT) * (pM - KpMM)/(pM + KpMM)
    poolT <- mDC + NT + aTn + aTm + MT + 1e-12
    Dn <- (mDC / poolT) * (pMtot / (pMtot + ec50_activation_t_naive + 1e-12))
    Dm <- (mDC / poolT) * (pMtot / (pMtot + ec50_activation_t_memory + 1e-12))
    En <- (mDC / poolT) * ((pMtot - ec50_activation_t_naive) / (pMtot + ec50_activation_t_naive + 1e-12))
    Em <- (mDC / poolT) * ((pMtot - ec50_activation_t_memory) / (pMtot + ec50_activation_t_memory + 1e-12))

    # (E+1)/2 in [0,1] is the proliferation fraction; (1-E)/2 differentiates -> MT or FT
    prolTn <- (En + 1) / 2
    prolTm <- (Em + 1) / 2
    diffTn <- 1 - prolTn
    diffTm <- 1 - prolTm

    d/dt(NT)  <- kdeath_nt * rbase_tcell_naive - kdeath_nt * NT - kact_nt * Dn * NT
    d/dt(aTn) <- kact_nt * Dn * NT + kgrow_at * prolTn * aTn - kdeath_at * aTn
    d/dt(aTm) <- kact_mt * Dm * MT + kgrow_at * prolTm * aTm - kdeath_at * aTm
    d/dt(MT)  <- kgrow_at * diffTn * frac_t1 * aTn + kgrow_at * diffTm * frac_t1 * aTm - kact_mt * Dm * MT - kdeath_mt * MT
    d/dt(FT)  <- kgrow_at * diffTn * (1 - frac_t1) * aTn + kgrow_at * diffTm * (1 - frac_t1) * aTm - kdeath_ft * FT

    # --- 4) B cell activation & differentiation (Eqs 19-24, i=1 lumped ADA clone) ---
    # Free-Ag / BCR / Ab binding (Eqs 4.1.x), i=1:
    #   ro = Kab*[Ag_f] / (1 + Kab*[Ag_f]); approximate [Ag_f] ~ AgConc.
    ro   <- (kaff_bcr * AgConc) / (1 + kaff_bcr * AgConc + 1e-12)
    Rbcr <- ro * n_bcr_per_bcell                                    # occupied BCR per B cell (Eq 19.2)
    Ffun <- Rbcr / (Rbcr + ec50_activation_bcr + 1e-12)                 # activation function (Eq 19.1)
    Gfun <- Ffun * (1 - ro)                             # tolerance function (Eq 20.1)
    Hfun <- (Rbcr - ec50_activation_bcr) / (Rbcr + ec50_activation_bcr + 1e-12)         # proliferation switch (Eq 20.2)

    # P_N, P_M: helper-T support (Eqs 19.3, 21.1); i=1 so sums collapse.
    poolB <- NB + aBn + aBm + MB + 1e-12
    Pn <- (popmax_bcell_naive_per_tcell * FT) / (popmax_bcell_naive_per_tcell * FT + poolB)
    Pm <- (popmax_b_memory_per_t_helper * FT) / (popmax_b_memory_per_t_helper * FT + poolB)

    prolB  <- (Hfun + 1) / 2
    diffB  <- 1 - prolB

    d/dt(NB)  <- -kact_nb * Ffun * Pn * NB
    d/dt(aBn) <- kact_nb * Gfun * Pn * NB + kgrow_abn * prolB * Pn * aBn - kdeath_bcell * aBn
    d/dt(aBm) <- kact_mb * Gfun * Pm * MB + kgrow_abm * prolB * Pm * aBm - kdeath_bcell * aBm
    d/dt(MB)  <- kgrow_abn * diffB * Pn * frac_b1 * aBn + kgrow_abm * diffB * Pm * frac_b1 * aBm - kact_mb * Ffun * Pm * MB - kdeath_mb * MB
    d/dt(SP)  <- kgrow_abn * diffB * Pn * frac_b2 * aBn + kgrow_abm * diffB * Pm * frac_b2 * aBm - kdeath_sp * SP
    d/dt(LP)  <- kgrow_abn * diffB * Pn * (1 - frac_b1 - frac_b2) * aBn + kgrow_abm * diffB * Pm * (1 - frac_b1 - frac_b2) * aBm - kdeath_lp * LP

    # --- 5) ADA (Ab) disposition (Eq 25); alphaAb in molecules/(cell.day), so /N_A -> pmole/(cell.day) ---
    AbProd <- (kprod_ab / 6.02e11) * (SP + LP)
    frac_unbound  <- (1 - ro) * (1 - ro)          # (1 - ro)^2
    frac_bound <- 2 * ro - ro * ro             # 2*ro - ro^2
    d/dt(Ab) <- AbProd - kel_ab * frac_unbound * Ab - kel_cmp * frac_bound * Ab

    # --- 6) Antigen PK with immune-mediated clearance (Eq 27 reduced form) ---
    Bcells_total <- NB + aBn + aBm + MB
    BCRpmole  <- (n_bcr_per_bcell / 6.02e11) * Bcells_total
    AgSink    <- 2 * ro * kel_cmp * Ab + k_int_cplx * ro * BCRpmole
    d/dt(AgIS) <- -ka_antigen * AgIS
    d/dt(Ag)   <-  ka_antigen * AgIS - kel_ag * Ag - AgSink

    # === Initial conditions (paper Table S2 human) ===
    iDC(0) <- rbase_dc_immature
    NT(0)  <- rbase_tcell_naive
    NB(0)  <- rbase_bcell_naive
    # All others start at 0 (Table S2)

    # Observation: Ag concentration in plasma (pM); paper Figure 4d
    Cc <- AgConc
    Cc ~ prop(propSd)
  })
}
