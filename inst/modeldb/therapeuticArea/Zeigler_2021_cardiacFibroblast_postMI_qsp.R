Zeigler_2021_cardiacFibroblast_postMI_qsp <- function() {
  # Generated mechanically from the authors' deposited MATLAB code (Netflux
  # export fib617_params.m and fib617_modelODE_drug_static.m / dynamicODE.m);
  # see the vignette for the translation and its known-answer checks.
  description <- paste(
    "QSP. Preclinical (rat post-myocardial infarction). Logic-based ODE",
    "model of the cardiac fibroblast signaling network (107 nodes, 162",
    "reactions) with the drug-target layer of the Zeigler 2021 drug screen,",
    "in the dynamic post-MI context: nine paracrine inputs follow",
    "idealized post-MI time courses from rat data (one baseline week, MI",
    "at t = 168 h), mechanical input 0.6, coupled to the tissue-level",
    "collagen area-fraction model driven by collagen I + III mRNA,",
    "fibroblast density and MMP activity. Drugs act on all reactions",
    "producing their target node, competitively or noncompetitively, as",
    "agonists or antagonists (Table S2). Knockdown of any node is",
    "ymax = 0. Deterministic: no IIV or residual error.",
    sep = " "
  )
  reference <- paste(
    "Zeigler AC, Chandrabhatla AS, Christiansen SL, Nelson AR, Holmes JW,",
    "Saucerman JJ (2021). Network model-based screen for FDA-approved drugs",
    "affecting cardiac fibrosis. CPT Pharmacometrics Syst Pharmacol",
    "10(4):377-388. doi:10.1002/psp4.12599. PMCID: PMC8099443.",
    "Model code: Supplementary file 3 ('model code' folder: fib617_params.m,",
    "fib617_modelODE_drug_static.m, dynamicODE.m, InputCurve.m, nlincoll.m,",
    "SimulateDrugs_Static.m, SimulateDrugs_Dynamic.m, drugsToSimulate.mat,",
    "formattedReactions.mat, y0617.mat). Drug-action equations: Table S2.",
    "Drug list: Table S1. Network: Zeigler AC et al. (2016) J Mol Cell",
    "Cardiol 94:72-81, doi:10.1016/j.yjmcc.2016.03.008. Post-MI input curves",
    "and the collagen area-fraction model: Zeigler AC et al. (2020) Matrix",
    "Biol 91-92:136-151, doi:10.1016/j.matbio.2020.03.007, code",
    "github.com/saucermanlab/Zeigler_MIdynamics (commit 315392c, MISimODE.m).",
    sep = " "
  )
  vignette <- "Zeigler_2021_cardiacFibroblast_qsp"

  # Every state is a node of the logic-based network carrying a normalized
  # activity on [0, 1]; none maps onto a canonical PK compartment role.
  # Node symbols are the authors' (fib617_params.m speciesNames).
  paper_specific_compartments <- c(
    "AngII",
    "inputAngII",
    "AngIImRNA",
    "AT1R",
    "AGT",
    "ACE",
    "NOX",
    "ROS",
    "ET1",
    "inputET1",
    "ET1mRNA",
    "ETAR",
    "DAG",
    "PKC",
    "TRPC",
    "NE",
    "inputNE",
    "BAR",
    "Forskolin",
    "inputForskolin",
    "AC",
    "cAMP",
    "PKA",
    "CREB",
    "CBP",
    "TGFB",
    "inputTGFB",
    "TGFB1R",
    "smad3",
    "smad7",
    "TGFBmRNA",
    "BAMBI",
    "PDGF",
    "inputPDGF",
    "PDGFR",
    "NP",
    "inputNP",
    "NPRA",
    "cGMP",
    "PKG",
    "mechanical",
    "inputMechanical",
    "B1int",
    "Rho",
    "ROCK",
    "Ca",
    "calcineurin",
    "NFAT",
    "IL6",
    "inputIL6",
    "IL6mRNA",
    "gp130",
    "STAT",
    "IL1",
    "inputIL1",
    "IL1RI",
    "TNFa",
    "inputTNFa",
    "TNFaR",
    "NFKB",
    "PI3K",
    "Akt",
    "p38",
    "TRAF",
    "ASK1",
    "MKK3",
    "PP1",
    "JNK",
    "abl",
    "Rac1",
    "MEKK1",
    "MKK4",
    "ERK",
    "Ras",
    "Raf",
    "MEK1",
    "FAK",
    "epac",
    "Factin",
    "FA",
    "migration",
    "cmyc",
    "CTGF",
    "proliferation",
    "SRF",
    "EDAFN",
    "aSMA",
    "AP1",
    "TIMP1",
    "TIMP2",
    "PAI1",
    "proMMP14",
    "proMMP1",
    "proMMP2",
    "proMMP9",
    "MMP1",
    "MMP2",
    "MMP9",
    "MMP14",
    "periostin",
    "CImRNA",
    "CIIImRNA",
    "CI",
    "CIII",
    "LOX",
    "xlinkFibers",
    "contraction",
    "collagenAF"
  )

  compartmentData <- list(
    AngII = list(
      analyte = "angiotensin II (normalized activity of network node AngII, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    inputAngII = list(
      analyte = "paracrine/mechanical input node for AngII (normalized activity of network node inputAngII, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    AngIImRNA = list(
      analyte = "local angiotensin II generation (produced by AGT AND ACE) (normalized activity of network node AngIImRNA, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    AT1R = list(
      analyte = "angiotensin II receptor type 1 (normalized activity of network node AT1R, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    AGT = list(
      analyte = "angiotensinogen (normalized activity of network node AGT, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    ACE = list(
      analyte = "angiotensin converting enzyme (normalized activity of network node ACE, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    NOX = list(
      analyte = "NAD(P)H oxidase (normalized activity of network node NOX, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    ROS = list(
      analyte = "reactive oxygen species (normalized activity of network node ROS, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    ET1 = list(
      analyte = "endothelin 1 (normalized activity of network node ET1, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    inputET1 = list(
      analyte = "paracrine/mechanical input node for ET1 (normalized activity of network node inputET1, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    ET1mRNA = list(
      analyte = "endothelin-1 mRNA (normalized activity of network node ET1mRNA, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    ETAR = list(
      analyte = "endothelin 1 receptor A (normalized activity of network node ETAR, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    DAG = list(
      analyte = "diacyl-glycerol (normalized activity of network node DAG, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    PKC = list(
      analyte = "protein kinase C (normalized activity of network node PKC, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    TRPC = list(
      analyte = "transient receptor potential canonical (normalized activity of network node TRPC, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    NE = list(
      analyte = "norepinephrine (normalized activity of network node NE, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    inputNE = list(
      analyte = "paracrine/mechanical input node for NE (normalized activity of network node inputNE, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    BAR = list(
      analyte = "beta adrenergic receptor 1 or 2 (normalized activity of network node BAR, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    Forskolin = list(
      analyte = "forskolin (normalized activity of network node Forskolin, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    inputForskolin = list(
      analyte = "paracrine/mechanical input node for Forskolin (normalized activity of network node inputForskolin, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    AC = list(
      analyte = "adenylate cyclase (normalized activity of network node AC, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    cAMP = list(
      analyte = "cyclic adenosine monophosphate (normalized activity of network node cAMP, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    PKA = list(
      analyte = "protein kinase A (normalized activity of network node PKA, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    CREB = list(
      analyte = "cAMP response-element binding protein (normalized activity of network node CREB, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    CBP = list(
      analyte = "CREB - binding protein (normalized activity of network node CBP, g-coupled module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    TGFB = list(
      analyte = "transforming growth factor beta 1 (normalized activity of network node TGFB, growth factor module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    inputTGFB = list(
      analyte = "paracrine/mechanical input node for TGFB (normalized activity of network node inputTGFB, growth factor module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    TGFB1R = list(
      analyte = "TGFB receptor (normalized activity of network node TGFB1R, growth factor module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    smad3 = list(
      analyte = "small mothers against decapentaplegic 2 and 3 (normalized activity of network node smad3, growth factor module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    smad7 = list(
      analyte = "SMAD7 (normalized activity of network node smad7, growth factor module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    TGFBmRNA = list(
      analyte = "TGFB1 with latent protein complex (normalized activity of network node TGFBmRNA, growth factor module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    BAMBI = list(
      analyte = "BMP and activin bound inhibitor (normalized activity of network node BAMBI, growth factor module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    PDGF = list(
      analyte = "platelet derived growth factor (normalized activity of network node PDGF, growth factor module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    inputPDGF = list(
      analyte = "paracrine/mechanical input node for PDGF (normalized activity of network node inputPDGF, growth factor module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    PDGFR = list(
      analyte = "platelet derived growth factor receptor (normalized activity of network node PDGFR, growth factor module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    NP = list(
      analyte = "natriuretic peptide (normalized activity of network node NP, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    inputNP = list(
      analyte = "paracrine/mechanical input node for NP (normalized activity of network node inputNP, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    NPRA = list(
      analyte = "natriuretic peptide receptor (normalized activity of network node NPRA, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    cGMP = list(
      analyte = "cyclic guanosine monophosphate (normalized activity of network node cGMP, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    PKG = list(
      analyte = "protein kinase G (normalized activity of network node PKG, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    mechanical = list(
      analyte = "stretch (normalized activity of network node mechanical, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    inputMechanical = list(
      analyte = "paracrine/mechanical input node for Mechanical (normalized activity of network node inputMechanical, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    B1int = list(
      analyte = "beta 1 integrin (normalized activity of network node B1int, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    Rho = list(
      analyte = "a Rho-dependent GTPase (normalized activity of network node Rho, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    ROCK = list(
      analyte = "rho associated protein kinase (normalized activity of network node ROCK, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    Ca = list(
      analyte = "calcium (normalized activity of network node Ca, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    calcineurin = list(
      analyte = "calcineurin (normalized activity of network node calcineurin, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    NFAT = list(
      analyte = "nuclear factor of activated T-cells (normalized activity of network node NFAT, pressure/stretch module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    IL6 = list(
      analyte = "interleukin-6 (normalized activity of network node IL6, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    inputIL6 = list(
      analyte = "paracrine/mechanical input node for IL6 (normalized activity of network node inputIL6, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    IL6mRNA = list(
      analyte = "interleukin-6 mRNA (normalized activity of network node IL6mRNA, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    gp130 = list(
      analyte = "IL-6 receptor complexed to gp130 for signal transduction (normalized activity of network node gp130, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    STAT = list(
      analyte = "signal transducers and activators of transcription 1 and 3 (normalized activity of network node STAT, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    IL1 = list(
      analyte = "interleukin-1 alpha and beta (normalized activity of network node IL1, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    inputIL1 = list(
      analyte = "paracrine/mechanical input node for IL1 (normalized activity of network node inputIL1, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    IL1RI = list(
      analyte = "IL1 receptor type I (normalized activity of network node IL1RI, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    TNFa = list(
      analyte = "tissue necrosis factor alpha (normalized activity of network node TNFa, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    inputTNFa = list(
      analyte = "paracrine/mechanical input node for TNFa (normalized activity of network node inputTNFa, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    TNFaR = list(
      analyte = "TNF alpha receptor (normalized activity of network node TNFaR, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    NFKB = list(
      analyte = "nuclear factor kappa-light-chain-enhancer of activated B cells (normalized activity of network node NFKB, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    PI3K = list(
      analyte = "phosphoinositide 3-kinase (normalized activity of network node PI3K, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    Akt = list(
      analyte = "protein kinase B (normalized activity of network node Akt, cytokine module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    p38 = list(
      analyte = "a MAP kinase (normalized activity of network node p38, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    TRAF = list(
      analyte = "tnf receptor associated factor either 2/6 (normalized activity of network node TRAF, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    ASK1 = list(
      analyte = "apoptosis signal related kinase 1 (normalized activity of network node ASK1, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    MKK3 = list(
      analyte = "mitogen activated protein kinase kinase (normalized activity of network node MKK3, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    PP1 = list(
      analyte = "protein phosphatase 1 (normalized activity of network node PP1, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    JNK = list(
      analyte = "a MAP kinase (normalized activity of network node JNK, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    abl = list(
      analyte = "abl tyrosine kinase (normalized activity of network node abl, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    Rac1 = list(
      analyte = "a Rho-dependent GTPase (normalized activity of network node Rac1, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    MEKK1 = list(
      analyte = "a MAP3K associated with p38 and JNK (normalized activity of network node MEKK1, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    MKK4 = list(
      analyte = "a MAP2K associated with p38 and JNK (normalized activity of network node MKK4, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    ERK = list(
      analyte = "a MAP kinase (normalized activity of network node ERK, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    Ras = list(
      analyte = "representing the family of GTPases (normalized activity of network node Ras, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    Raf = list(
      analyte = "family of raf protein serine/threonine kinases (normalized activity of network node Raf, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    MEK1 = list(
      analyte = "a MAP2K mainly specific to ERK (normalized activity of network node MEK1, MAPK module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    FAK = list(
      analyte = "focal adhesion kinase (normalized activity of network node FAK, adhesion module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    epac = list(
      analyte = "exchange protein activated by cAMP 1 (normalized activity of network node epac, adhesion module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    Factin = list(
      analyte = "polymerized actin (normalized activity of network node Factin, adhesion module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    FA = list(
      analyte = "formation of focal adhesions (normalized activity of network node FA, adhesion module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    migration = list(
      analyte = "mobility (normalized activity of network node migration, adhesion module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    cmyc = list(
      analyte = "myc transcription factor (normalized activity of network node cmyc, growth module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    CTGF = list(
      analyte = "connective tissue growth factor (normalized activity of network node CTGF, growth module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    proliferation = list(
      analyte = "proliferation (normalized activity of network node proliferation, growth module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    SRF = list(
      analyte = "serum response factor (normalized activity of network node SRF, differentiation module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    EDAFN = list(
      analyte = "extra domain A of fibronectin (normalized activity of network node EDAFN, differentiation module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    aSMA = list(
      analyte = "alpha-smooth muscle actin (normalized activity of network node aSMA, differentiation module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    AP1 = list(
      analyte = "activator protein 1 (normalized activity of network node AP1, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    TIMP1 = list(
      analyte = "tissue inhibitor of metalloproteinase 1 (normalized activity of network node TIMP1, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    TIMP2 = list(
      analyte = "tissue inhibitor of metalloproteinase 2 (normalized activity of network node TIMP2, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    PAI1 = list(
      analyte = "plasminogen activator inhibitor 1 (normalized activity of network node PAI1, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    proMMP14 = list(
      analyte = "inactive MMP14 (normalized activity of network node proMMP14, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    proMMP1 = list(
      analyte = "inactive MMP1 (normalized activity of network node proMMP1, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    proMMP2 = list(
      analyte = "inactive MMP2 (normalized activity of network node proMMP2, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    proMMP9 = list(
      analyte = "inactive MMP9 (normalized activity of network node proMMP9, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    MMP1 = list(
      analyte = "metalloproteinase-1 (normalized activity of network node MMP1, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    MMP2 = list(
      analyte = "metalloproteinase-2 (normalized activity of network node MMP2, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    MMP9 = list(
      analyte = "metalloproteinase-9 (normalized activity of network node MMP9, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    MMP14 = list(
      analyte = "metalloproteinase-14 (normalized activity of network node MMP14, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    periostin = list(
      analyte = "periostin (normalized activity of network node periostin, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    CImRNA = list(
      analyte = "collagen I mRNA (normalized activity of network node CImRNA, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    CIIImRNA = list(
      analyte = "collagen III mRNA (normalized activity of network node CIIImRNA, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    CI = list(
      analyte = "collagen I (normalized activity of network node CI, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    CIII = list(
      analyte = "collagen III (normalized activity of network node CIII, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    LOX = list(
      analyte = "lysyl oxidase (normalized activity of network node LOX, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    xlinkFibers = list(
      analyte = "crosslinked collagen fibers (normalized activity of network node xlinkFibers, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    contraction = list(
      analyte = "contraction (normalized activity of network node contraction, ECM module)",
      units = "fraction of maximal activity",
      specimen = "not applicable",
      verified = TRUE
    ),
    collagenAF = list(
      analyte = "infarct collagen area fraction (tissue-level model of Zeigler 2020, MISimODE.m)",
      units = "percent of infarct area",
      specimen = "tissue",
      verified = TRUE
    )
  )

  units <- list(
    time = "h",
    dosing = "(no dosing events; drugs enter as normalized dose parameters d on [0, 1])",
    concentration = "(normalized node activity on [0, 1]; collagen area fraction in percent)"
  )

  covariateData <- list()

  population <- list(
    species = "rat (in vivo post-myocardial-infarction paracrine environment driving an in silico cardiac fibroblast network)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "(not applicable; in silico cell-signaling network)",
    weight_range = "(not applicable; in silico cell-signaling network)",
    sex_female_pct = NA_real_,
    disease_state = "myocardial infarction (infarct wound healing and fibrosis, days 0 to 42 post-MI)",
    dose_range = "normalized drug dose 0.85 (85% of saturating) applied from the start of the simulation, for the 36 unique drug-target interactions of Table S1",
    regions = "(not applicable)",
    n_drugs_screened = 121L,
    n_unique_drug_target_interactions = 36L,
    notes = paste(
      "No patients or animals were fitted. Nine paracrine inputs (TGFB, IL6,",
      "IL1, TNFa, NE, ET1, BNP as the NP node, AngII, PDGF) follow idealized",
      "time courses built from published rat post-MI measurements",
      "(Zeigler 2020; InputCurve.m), each converted to a reaction weight",
      "that peaks near 0.6; the mechanical input is 0.6. The simulation runs",
      "one week (168 h) at baseline input weight 0.1 before the infarct.",
      "The tissue-level collagen area-fraction model (Zeigler 2020,",
      "MISimODE.m) was calibrated to rat infarct collagen data.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Logic-based differential equations (Kraeutler 2010 normalized-Hill
    # formalism, as exported by Netflux). For node j with reaction
    # target B_j built from Hill transfer functions of its inputs:
    #   dy_j/dt = (B_j * ymax_j - y_j) / tau_j
    # Every reaction uses the same Hill coefficient n and EC50, and every
    # reaction weight is 1 except those listed below (fib617_params.m).
    # Nothing here was estimated: the authors use Netflux default
    # parameters throughout (Methods, 'Network model formulation and
    # simulation'), so every value is fixed().
    # =====================================================================
    nhill <- fixed(1.4) ; label("Hill coefficient n of every reaction (unitless)") # Methods: 'n ... is set to 1.4 in our model'; fib617_params.m n = 1.4 for all 162 reactions
    ec50 <- fixed(0.6) ; label("Half-maximal input activity EC50 of every reaction; normalized (unitless)") # fib617_params.m EC50 = 0.6 for all 162 reactions

    # Time constants (h). Methods: 'time constant, tau, that is scaled based
    # on the type of reaction: 6 min for signaling, 1 h for transcription,
    # and 10 h for translation reactions'. fib617_params.m assigns 0.1 h to
    # 54 nodes, 1 h to 31 nodes and 10 h to 22 nodes; the per-node class is
    # the one used in the d/dt() line of each node below.
    tau_fast <- fixed(0.1) ; label("Time constant of signaling nodes (h)") # fib617_params.m tau = 1.000000e-01; Methods '6 min for signaling'
    tau_mid <- fixed(1) ; label("Time constant of input, ligand and intermediate nodes (h)") # fib617_params.m tau = 1; Methods '1 h'
    tau_slow <- fixed(10) ; label("Time constant of mRNA and protein-expression nodes (h)") # fib617_params.m tau = 10; Methods '10 h'

    # Reaction weights that differ from 1.
    w_tgfbmrna_mmp9_tgfb <- fixed(0.6) ; label("Weight of the AND reaction MMP9 & TGFBmRNA => TGFB; latent TGF-beta activation by MMP9 (unitless)") # SimulateDrugs_Static.m / SimulateDrugs_Dynamic.m wNew(23) = 0.6
    w_tgfbmrna_mmp2_tgfb <- fixed(0.6) ; label("Weight of the AND reaction MMP2 & TGFBmRNA => TGFB; latent TGF-beta activation by MMP2 (unitless)") # SimulateDrugs_Static.m / SimulateDrugs_Dynamic.m wNew(24) = 0.6
    w_tgfbmrna_tgfb <- fixed(0) ; label("Weight of the reaction TGFBmRNA => TGFB; MMP-independent activation; switched off (unitless)") # SimulateDrugs_Static.m / SimulateDrugs_Dynamic.m wNew(25) = 0
    w_cbp_smad3_srf_asma <- fixed(0) ; label("Weight of the AND reaction CBP & smad3 & SRF => aSMA; switched off (unitless)") # fib617_params.m w(146) = 0

    # Maximal activity ymax of every node (normalized). All are 1 except
    # smad7 (0.5). Setting a node's ymax to 0 is the knockdown the authors
    # use for the mechanism screens (Methods, 'Determining mechanistic
    # maps': 'knockdown of each node was individually simulated by setting
    # the ymax of that node to 0').
    ymax_angii <- fixed(               1) ; label("Maximal activity of node AngII; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(1)
    ymax_input_angii <- fixed(               1) ; label("Maximal activity of node inputAngII; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(2)
    ymax_angiimrna <- fixed(               1) ; label("Maximal activity of node AngIImRNA; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(3)
    ymax_at1r <- fixed(               1) ; label("Maximal activity of node AT1R; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(4)
    ymax_agt <- fixed(               1) ; label("Maximal activity of node AGT; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(5)
    ymax_ace <- fixed(               1) ; label("Maximal activity of node ACE; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(6)
    ymax_nox <- fixed(               1) ; label("Maximal activity of node NOX; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(7)
    ymax_ros <- fixed(               1) ; label("Maximal activity of node ROS; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(8)
    ymax_et1 <- fixed(               1) ; label("Maximal activity of node ET1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(9)
    ymax_input_et1 <- fixed(               1) ; label("Maximal activity of node inputET1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(10)
    ymax_et1mrna <- fixed(               1) ; label("Maximal activity of node ET1mRNA; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(11)
    ymax_etar <- fixed(               1) ; label("Maximal activity of node ETAR; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(12)
    ymax_dag <- fixed(               1) ; label("Maximal activity of node DAG; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(13)
    ymax_pkc <- fixed(               1) ; label("Maximal activity of node PKC; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(14)
    ymax_trpc <- fixed(               1) ; label("Maximal activity of node TRPC; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(15)
    ymax_ne <- fixed(               1) ; label("Maximal activity of node NE; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(16)
    ymax_input_ne <- fixed(               1) ; label("Maximal activity of node inputNE; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(17)
    ymax_bar <- fixed(               1) ; label("Maximal activity of node BAR; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(18)
    ymax_forskolin <- fixed(               1) ; label("Maximal activity of node Forskolin; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(19)
    ymax_input_forskolin <- fixed(               1) ; label("Maximal activity of node inputForskolin; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(20)
    ymax_ac <- fixed(               1) ; label("Maximal activity of node AC; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(21)
    ymax_camp <- fixed(               1) ; label("Maximal activity of node cAMP; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(22)
    ymax_pka <- fixed(               1) ; label("Maximal activity of node PKA; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(23)
    ymax_creb <- fixed(               1) ; label("Maximal activity of node CREB; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(24)
    ymax_cbp <- fixed(               1) ; label("Maximal activity of node CBP; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(25)
    ymax_tgfb <- fixed(               1) ; label("Maximal activity of node TGFB; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(26)
    ymax_input_tgfb <- fixed(               1) ; label("Maximal activity of node inputTGFB; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(27)
    ymax_tgfb1r <- fixed(               1) ; label("Maximal activity of node TGFB1R; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(28)
    ymax_smad3 <- fixed(               1) ; label("Maximal activity of node smad3; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(29)
    ymax_smad7 <- fixed(             0.5) ; label("Maximal activity of node smad7; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(30)
    ymax_tgfbmrna <- fixed(               1) ; label("Maximal activity of node TGFBmRNA; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(31)
    ymax_bambi <- fixed(               1) ; label("Maximal activity of node BAMBI; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(32)
    ymax_pdgf <- fixed(               1) ; label("Maximal activity of node PDGF; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(33)
    ymax_input_pdgf <- fixed(               1) ; label("Maximal activity of node inputPDGF; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(34)
    ymax_pdgfr <- fixed(               1) ; label("Maximal activity of node PDGFR; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(35)
    ymax_np <- fixed(               1) ; label("Maximal activity of node NP; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(36)
    ymax_input_np <- fixed(               1) ; label("Maximal activity of node inputNP; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(37)
    ymax_npra <- fixed(               1) ; label("Maximal activity of node NPRA; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(38)
    ymax_cgmp <- fixed(               1) ; label("Maximal activity of node cGMP; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(39)
    ymax_pkg <- fixed(               1) ; label("Maximal activity of node PKG; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(40)
    ymax_mechanical <- fixed(               1) ; label("Maximal activity of node mechanical; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(41)
    ymax_input_mechanical <- fixed(               1) ; label("Maximal activity of node inputMechanical; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(42)
    ymax_b1int <- fixed(               1) ; label("Maximal activity of node B1int; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(43)
    ymax_rho <- fixed(               1) ; label("Maximal activity of node Rho; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(44)
    ymax_rock <- fixed(               1) ; label("Maximal activity of node ROCK; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(45)
    ymax_ca <- fixed(               1) ; label("Maximal activity of node Ca; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(46)
    ymax_calcineurin <- fixed(               1) ; label("Maximal activity of node calcineurin; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(47)
    ymax_nfat <- fixed(               1) ; label("Maximal activity of node NFAT; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(48)
    ymax_il6 <- fixed(               1) ; label("Maximal activity of node IL6; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(49)
    ymax_input_il6 <- fixed(               1) ; label("Maximal activity of node inputIL6; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(50)
    ymax_il6mrna <- fixed(               1) ; label("Maximal activity of node IL6mRNA; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(51)
    ymax_gp130 <- fixed(               1) ; label("Maximal activity of node gp130; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(52)
    ymax_stat <- fixed(               1) ; label("Maximal activity of node STAT; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(53)
    ymax_il1 <- fixed(               1) ; label("Maximal activity of node IL1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(54)
    ymax_input_il1 <- fixed(               1) ; label("Maximal activity of node inputIL1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(55)
    ymax_il1ri <- fixed(               1) ; label("Maximal activity of node IL1RI; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(56)
    ymax_tnfa <- fixed(               1) ; label("Maximal activity of node TNFa; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(57)
    ymax_input_tnfa <- fixed(               1) ; label("Maximal activity of node inputTNFa; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(58)
    ymax_tnfar <- fixed(               1) ; label("Maximal activity of node TNFaR; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(59)
    ymax_nfkb <- fixed(               1) ; label("Maximal activity of node NFKB; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(60)
    ymax_pi3k <- fixed(               1) ; label("Maximal activity of node PI3K; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(61)
    ymax_akt <- fixed(               1) ; label("Maximal activity of node Akt; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(62)
    ymax_p38 <- fixed(               1) ; label("Maximal activity of node p38; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(63)
    ymax_traf <- fixed(               1) ; label("Maximal activity of node TRAF; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(64)
    ymax_ask1 <- fixed(               1) ; label("Maximal activity of node ASK1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(65)
    ymax_mkk3 <- fixed(               1) ; label("Maximal activity of node MKK3; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(66)
    ymax_pp1 <- fixed(               1) ; label("Maximal activity of node PP1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(67)
    ymax_jnk <- fixed(               1) ; label("Maximal activity of node JNK; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(68)
    ymax_abl <- fixed(               1) ; label("Maximal activity of node abl; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(69)
    ymax_rac1 <- fixed(               1) ; label("Maximal activity of node Rac1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(70)
    ymax_mekk1 <- fixed(               1) ; label("Maximal activity of node MEKK1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(71)
    ymax_mkk4 <- fixed(               1) ; label("Maximal activity of node MKK4; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(72)
    ymax_erk <- fixed(               1) ; label("Maximal activity of node ERK; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(73)
    ymax_ras <- fixed(               1) ; label("Maximal activity of node Ras; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(74)
    ymax_raf <- fixed(               1) ; label("Maximal activity of node Raf; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(75)
    ymax_mek1 <- fixed(               1) ; label("Maximal activity of node MEK1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(76)
    ymax_fak <- fixed(               1) ; label("Maximal activity of node FAK; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(77)
    ymax_epac <- fixed(               1) ; label("Maximal activity of node epac; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(78)
    ymax_factin <- fixed(               1) ; label("Maximal activity of node Factin; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(79)
    ymax_fa <- fixed(               1) ; label("Maximal activity of node FA; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(80)
    ymax_migration <- fixed(               1) ; label("Maximal activity of node migration; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(81)
    ymax_cmyc <- fixed(               1) ; label("Maximal activity of node cmyc; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(82)
    ymax_ctgf <- fixed(               1) ; label("Maximal activity of node CTGF; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(83)
    ymax_proliferation <- fixed(               1) ; label("Maximal activity of node proliferation; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(84)
    ymax_srf <- fixed(               1) ; label("Maximal activity of node SRF; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(85)
    ymax_edafn <- fixed(               1) ; label("Maximal activity of node EDAFN; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(86)
    ymax_asma <- fixed(               1) ; label("Maximal activity of node aSMA; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(87)
    ymax_ap1 <- fixed(               1) ; label("Maximal activity of node AP1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(88)
    ymax_timp1 <- fixed(               1) ; label("Maximal activity of node TIMP1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(89)
    ymax_timp2 <- fixed(               1) ; label("Maximal activity of node TIMP2; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(90)
    ymax_pai1 <- fixed(               1) ; label("Maximal activity of node PAI1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(91)
    ymax_pro_mmp14 <- fixed(               1) ; label("Maximal activity of node proMMP14; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(92)
    ymax_pro_mmp1 <- fixed(               1) ; label("Maximal activity of node proMMP1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(93)
    ymax_pro_mmp2 <- fixed(               1) ; label("Maximal activity of node proMMP2; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(94)
    ymax_pro_mmp9 <- fixed(               1) ; label("Maximal activity of node proMMP9; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(95)
    ymax_mmp1 <- fixed(               1) ; label("Maximal activity of node MMP1; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(96)
    ymax_mmp2 <- fixed(               1) ; label("Maximal activity of node MMP2; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(97)
    ymax_mmp9 <- fixed(               1) ; label("Maximal activity of node MMP9; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(98)
    ymax_mmp14 <- fixed(               1) ; label("Maximal activity of node MMP14; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(99)
    ymax_periostin <- fixed(               1) ; label("Maximal activity of node periostin; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(100)
    ymax_cimrna <- fixed(               1) ; label("Maximal activity of node CImRNA; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(101)
    ymax_ciiimrna <- fixed(               1) ; label("Maximal activity of node CIIImRNA; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(102)
    ymax_ci <- fixed(               1) ; label("Maximal activity of node CI; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(103)
    ymax_ciii <- fixed(               1) ; label("Maximal activity of node CIII; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(104)
    ymax_lox <- fixed(               1) ; label("Maximal activity of node LOX; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(105)
    ymax_xlink_fibers <- fixed(               1) ; label("Maximal activity of node xlinkFibers; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(106)
    ymax_contraction <- fixed(               1) ; label("Maximal activity of node contraction; normalized; 0 = knockdown (unitless)") # fib617_params.m ymax(107)

    # =====================================================================
    # Drug action (Table S2; SimulateDrugs_Static.m / SimulateDrugs_Dynamic.m).
    # A drug acts on every reaction whose OUTPUT is its target node
    # (formattedReactions.mat ReactionOutputNode). Competitive drugs shift
    # each input activity x of those reactions before the Hill function:
    # x - d in activating terms and x + d in inhibiting terms, with d > 0
    # for an antagonist and d < 0 for an agonist (the code stores an
    # agonist's dose as -0.85). Noncompetitive drugs scale each reaction
    # term f: f * (1 - d) for an antagonist and f * (1 - d) + d for an
    # agonist. The screen uses the normalized dose d = 0.85 throughout
    # (Methods 'drugs were simulated at 85% of saturating dose').
    # One parameter per (target node, mechanism) pair used by the 36
    # unique drug-target interactions of Table S1 / drugsToSimulate.mat;
    # all default to 0 (no drug).
    # =====================================================================
    dcomp_at1r <- fixed(0) ; label("Competitive drug shift on reactions producing AT1R; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_ace <- fixed(0) ; label("Competitive drug shift on reactions producing ACE; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_etar <- fixed(0) ; label("Competitive drug shift on reactions producing ETAR; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_bar <- fixed(0) ; label("Competitive drug shift on reactions producing BAR; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_tgfbmrna <- fixed(0) ; label("Competitive drug shift on reactions producing TGFBmRNA; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_pdgfr <- fixed(0) ; label("Competitive drug shift on reactions producing PDGFR; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_npra <- fixed(0) ; label("Competitive drug shift on reactions producing NPRA; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_rock <- fixed(0) ; label("Competitive drug shift on reactions producing ROCK; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_il6 <- fixed(0) ; label("Competitive drug shift on reactions producing IL6; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_gp130 <- fixed(0) ; label("Competitive drug shift on reactions producing gp130; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_il1 <- fixed(0) ; label("Competitive drug shift on reactions producing IL1; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_il1ri <- fixed(0) ; label("Competitive drug shift on reactions producing IL1RI; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_tnfa <- fixed(0) ; label("Competitive drug shift on reactions producing TNFa; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_erk <- fixed(0) ; label("Competitive drug shift on reactions producing ERK; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_mek1 <- fixed(0) ; label("Competitive drug shift on reactions producing MEK1; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_ap1 <- fixed(0) ; label("Competitive drug shift on reactions producing AP1; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_mmp1 <- fixed(0) ; label("Competitive drug shift on reactions producing MMP1; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_mmp2 <- fixed(0) ; label("Competitive drug shift on reactions producing MMP2; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_mmp9 <- fixed(0) ; label("Competitive drug shift on reactions producing MMP9; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dcomp_mmp14 <- fixed(0) ; label("Competitive drug shift on reactions producing MMP14; normalized; +d antagonist, -d agonist (unitless)") # Table S2 competitive rows; SimulateDrugs_*.m drugBinding = 1
    dncant_at1r <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing AT1R; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_bar <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing BAR; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_tgfb1r <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing TGFB1R; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_pdgfr <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing PDGFR; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_b1int <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing B1int; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_il1 <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing IL1; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_tnfa <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing TNFa; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_nfkb <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing NFKB; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_abl <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing abl; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_raf <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing Raf; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_mek1 <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing MEK1; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_edafn <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing EDAFN; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_pai1 <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing PAI1; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncant_mmp9 <- fixed(0) ; label("Noncompetitive antagonist fraction on reactions producing MMP9; normalized (fraction)") # Table S2 noncompetitive antagonist: f * (1 - d)
    dncag_np <- fixed(0) ; label("Noncompetitive agonist fraction on reactions producing NP; normalized (fraction)") # Table S2 noncompetitive agonist: f * (1 - d) + d
    dncag_cgmp <- fixed(0) ; label("Noncompetitive agonist fraction on reactions producing cGMP; normalized (fraction)") # Table S2 noncompetitive agonist: f * (1 - d) + d

    # Input weights of the dynamic post-MI context (SimulateDrugs_Dynamic.m,
    # InputCurve.m called as InputCurve(0.6, 0.6)).
    w_input_mechanical <- fixed(0.6) ; label("Weight of the mechanical (stretch) input; normalized (unitless)") # SimulateDrugs_Dynamic.m wNew(3) = 0.6; Methods 'simulations were conducted with mechanical stimulus set to 0.6'
    w_input_forskolin <- fixed(0.1) ; label("Weight of the forskolin input; normalized (unitless)") # fib617_params.m w(11) = 0.1 (not overwritten in SimulateDrugs_Dynamic.m)
    w_baseline <- fixed(0.1) ; label("Weight of every paracrine input before the infarct; normalized (unitless)") # InputCurve.m InputCsim = [ones(9,168).*0.1, InputC] 'add a week's worth of normal stimulation'
    tmi <- fixed(168) ; label("Time of myocardial infarction after the start of the simulation (h)") # InputCurve.m: 168 h of baseline before the post-MI curves; SimulateDrugs_Dynamic.m timePointsOfInterest 168 = day 0

    # Idealized post-MI fold change of each paracrine input,
    #   FC(tpost) = 1 + amp * exp(-tpost / tdecay) * (1 - exp(-tpost / trise)),
    # tpost in h after the infarct (InputCurve.m paramsHandTuned_<input>), and
    # its linear conversion to a reaction weight w = slope * FC + int. slope
    # and int are the least-squares line InputCurve.m fits (lsqcurvefit, a
    # linear problem with a unique solution) through (FCmin, 0), (1, 0.1)
    # and (1.05 * FCmax, 1.05 * 0.6), FCmin = (1 - FCmax) * 0.6 / 0.5 + FCmax,
    # FCmax the largest literature fold change listed for that input.
    fc_amp_tgfb <- fixed( 209.12699999991) ; label("Post-MI fold-change amplitude of the TGFB input (unitless)") # InputCurve.m paramsHandTuned_TGFB(1)
    fc_tdecay_tgfb <- fixed(            1000) ; label("Post-MI fold-change decay time constant of the TGFB input (h)") # InputCurve.m paramsHandTuned_TGFB(2)
    fc_trise_tgfb <- fixed(              50) ; label("Post-MI fold-change rise time constant of the TGFB input (h)") # InputCurve.m paramsHandTuned_TGFB(3)
    wslope_tgfb <- fixed(0.00291403192237215) ; label("Slope of the fold-change to weight conversion of the TGFB input (unitless)") # derived: InputCurve.m fTGFB_Convert least-squares fit, FCmax =              174
    wint_tgfb <- fixed(0.0975346028173133) ; label("Intercept of the fold-change to weight conversion of the TGFB input; normalized (unitless)") # derived: InputCurve.m fTGFB_Convert least-squares fit, FCmax =              174
    fc_amp_il6 <- fixed(6687.72799901963) ; label("Post-MI fold-change amplitude of the IL6 input (unitless)") # InputCurve.m paramsHandTuned_IL6(1)
    fc_tdecay_il6 <- fixed(              10) ; label("Post-MI fold-change decay time constant of the IL6 input (h)") # InputCurve.m paramsHandTuned_IL6(2)
    fc_trise_il6 <- fixed(             550) ; label("Post-MI fold-change rise time constant of the IL6 input (h)") # InputCurve.m paramsHandTuned_IL6(3)
    wslope_il6 <- fixed(0.0112449419987917) ; label("Slope of the fold-change to weight conversion of the IL6 input (unitless)") # derived: InputCurve.m fIL6_Convert least-squares fit, FCmax =             45.8
    wint_il6 <- fixed(0.0891651785298992) ; label("Intercept of the fold-change to weight conversion of the IL6 input; normalized (unitless)") # derived: InputCurve.m fIL6_Convert least-squares fit, FCmax =             45.8
    fc_amp_il1 <- fixed(66.1659999999568) ; label("Post-MI fold-change amplitude of the IL1 input (unitless)") # InputCurve.m paramsHandTuned_IL1(1)
    fc_tdecay_il1 <- fixed(              18) ; label("Post-MI fold-change decay time constant of the IL1 input (h)") # InputCurve.m paramsHandTuned_IL1(2)
    fc_trise_il1 <- fixed(               6) ; label("Post-MI fold-change rise time constant of the IL1 input (h)") # InputCurve.m paramsHandTuned_IL1(3)
    wslope_il1 <- fixed(0.0158856824365242) ; label("Slope of the fold-change to weight conversion of the IL1 input (unitless)") # derived: InputCurve.m fIL1_Convert least-squares fit, FCmax =             32.7
    wint_il1 <- fixed(0.084502985105485) ; label("Intercept of the fold-change to weight conversion of the IL1 input; normalized (unitless)") # derived: InputCurve.m fIL1_Convert least-squares fit, FCmax =             32.7
    fc_amp_tnfa <- fixed(39.9369999999981) ; label("Post-MI fold-change amplitude of the TNFa input (unitless)") # InputCurve.m paramsHandTuned_TNFa(1)
    fc_tdecay_tnfa <- fixed(            1000) ; label("Post-MI fold-change decay time constant of the TNFa input (h)") # InputCurve.m paramsHandTuned_TNFa(2)
    fc_trise_tnfa <- fixed(              50) ; label("Post-MI fold-change rise time constant of the TNFa input (h)") # InputCurve.m paramsHandTuned_TNFa(3)
    wslope_tnfa <- fixed(0.0152606878991244) ; label("Slope of the fold-change to weight conversion of the TNFa input (unitless)") # derived: InputCurve.m fTNFa_Convert least-squares fit, FCmax =               34
    wint_tnfa <- fixed(0.0851308687790773) ; label("Intercept of the fold-change to weight conversion of the TNFa input; normalized (unitless)") # derived: InputCurve.m fTNFa_Convert least-squares fit, FCmax =               34
    fc_amp_ne <- fixed(0.516969999992107) ; label("Post-MI fold-change amplitude of the NE input (unitless)") # InputCurve.m paramsHandTuned_NE(1)
    fc_tdecay_ne <- fixed(            3200) ; label("Post-MI fold-change decay time constant of the NE input (h)") # InputCurve.m paramsHandTuned_NE(2)
    fc_trise_ne <- fixed(             750) ; label("Post-MI fold-change rise time constant of the NE input (h)") # InputCurve.m paramsHandTuned_NE(3)
    wslope_ne <- fixed(1.78400799970371) ; label("Slope of the fold-change to weight conversion of the NE input (unitless)") # derived: InputCurve.m fNE_Convert least-squares fit, FCmax =             1.24
    wint_ne <- fixed(-1.69172067701196) ; label("Intercept of the fold-change to weight conversion of the NE input; normalized (unitless)") # derived: InputCurve.m fNE_Convert least-squares fit, FCmax =             1.24
    fc_amp_et1 <- fixed(90.0012800177651) ; label("Post-MI fold-change amplitude of the ET1 input (unitless)") # InputCurve.m paramsHandTuned_ET1(1)
    fc_tdecay_et1 <- fixed(             120) ; label("Post-MI fold-change decay time constant of the ET1 input (h)") # InputCurve.m paramsHandTuned_ET1(2)
    fc_trise_et1 <- fixed(              60) ; label("Post-MI fold-change rise time constant of the ET1 input (h)") # InputCurve.m paramsHandTuned_ET1(3)
    wslope_et1 <- fixed(0.014389706413622) ; label("Slope of the fold-change to weight conversion of the ET1 input (unitless)") # derived: InputCurve.m fET1_Convert least-squares fit, FCmax =               36
    wint_et1 <- fixed(0.0860058765443992) ; label("Intercept of the fold-change to weight conversion of the ET1 input; normalized (unitless)") # derived: InputCurve.m fET1_Convert least-squares fit, FCmax =               36
    fc_amp_np <- fixed( 90.514890017928) ; label("Post-MI fold-change amplitude of the NP input (unitless)") # InputCurve.m paramsHandTuned_BNP(1)
    fc_tdecay_np <- fixed(             120) ; label("Post-MI fold-change decay time constant of the NP input (h)") # InputCurve.m paramsHandTuned_BNP(2)
    fc_trise_np <- fixed(              60) ; label("Post-MI fold-change rise time constant of the NP input (h)") # InputCurve.m paramsHandTuned_BNP(3)
    wslope_np <- fixed(0.0143080453332767) ; label("Slope of the fold-change to weight conversion of the NP input (unitless)") # derived: InputCurve.m fBNP_Convert least-squares fit, FCmax =             36.2
    wint_np <- fixed(0.0860879151206228) ; label("Intercept of the fold-change to weight conversion of the NP input; normalized (unitless)") # derived: InputCurve.m fBNP_Convert least-squares fit, FCmax =             36.2
    fc_amp_angii <- fixed(10.0797999997794) ; label("Post-MI fold-change amplitude of the AngII input (unitless)") # InputCurve.m paramsHandTuned_Ang(1)
    fc_tdecay_angii <- fixed(            3200) ; label("Post-MI fold-change decay time constant of the AngII input (h)") # InputCurve.m paramsHandTuned_Ang(2)
    fc_trise_angii <- fixed(             750) ; label("Post-MI fold-change rise time constant of the AngII input (h)") # InputCurve.m paramsHandTuned_Ang(3)
    wslope_angii <- fixed(0.0901654373604961) ; label("Slope of the fold-change to weight conversion of the AngII input (unitless)") # derived: InputCurve.m fAng_Convert least-squares fit, FCmax =             6.55
    wint_angii <- fixed(0.00987998843411544) ; label("Intercept of the fold-change to weight conversion of the AngII input; normalized (unitless)") # derived: InputCurve.m fAng_Convert least-squares fit, FCmax =             6.55
    fc_amp_pdgf <- fixed(17.9955999999834) ; label("Post-MI fold-change amplitude of the PDGF input (unitless)") # InputCurve.m paramsHandTuned_PDGF(1)
    fc_tdecay_pdgf <- fixed(             400) ; label("Post-MI fold-change decay time constant of the PDGF input (h)") # InputCurve.m paramsHandTuned_PDGF(2)
    fc_trise_pdgf <- fixed(             560) ; label("Post-MI fold-change rise time constant of the PDGF input (h)") # InputCurve.m paramsHandTuned_PDGF(3)
    wslope_pdgf <- fixed(0.141543563777096) ; label("Slope of the fold-change to weight conversion of the PDGF input (unitless)") # derived: InputCurve.m fPDGF_Convert least-squares fit, FCmax =             4.52
    wint_pdgf <- fixed(-0.0417354041137373) ; label("Intercept of the fold-change to weight conversion of the PDGF input; normalized (unitless)") # derived: InputCurve.m fPDGF_Convert least-squares fit, FCmax =             4.52

    # Tissue-level collagen area-fraction model (Zeigler 2020 MISimODE.m and
    # nlincoll.m; nlincoll.m is also in this paper's code supplement).
    #   dC/dday = kgen * kgt(t) * fibro(t) - kdeg * kdt(t) * C,  C(day -7) = 3
    # kgt rescales collagen I + III mRNA onto [0.05, 1] between the minimum
    # of the simulated trajectory and the peak of the untreated post-MI run;
    # fibro is fibroblast density; kdt is the idealized MMP activity curve.
    kgen_col <- fixed(1.92) ; label("Collagen generation rate constant, as percent area fraction (%/day)") # MISimODE.m kgen = 1.92
    kdeg_col <- fixed(0.024) ; label("Collagen degradation rate constant (1/day)") # MISimODE.m kdeg = 0.024
    kgt_floor <- fixed(0.05) ; label("Lower bound of the rescaled collagen-mRNA production signal (unitless)") # MISimODE.m kgt = (1-0.05).*(...) + 0.05
    cmrna_min <- fixed(0.0190696051871717) ; label("Minimum of collagen I + III mRNA over the simulated trajectory; normalized; re-derive per scenario (unitless)") # MISimODE.m min(rawCol2); value from solving the untreated post-MI run of the authors' code, minimum over days -7 to 89
    cmrna_peak <- fixed(0.421745438138598) ; label("Peak of collagen I + III mRNA in the untreated post-MI run; normalized (unitless)") # DrugDeepDiveBarGraphs_ATO.m peakCol = max(CmRNA) of the control run, passed to MISimODE.m; value from solving the untreated post-MI run of the authors' code
    fibro_base <- fixed(0.1) ; label("Relative fibroblast density before and at the infarct; 1 = maximal (unitless)") # MISimODE.m fibro = [ones(1,71)*0.1, linspace(0.1,1,70), ones(1,759)]
    fibro_start <- fixed(0.581757508342603) ; label("Day post-MI at which fibroblast density starts rising (day)") # MISimODE.m: days(72) of linspace(-7,89,900) = -7 + 71*96/899
    fibro_end <- fixed(7.94994438264739) ; label("Day post-MI at which fibroblast density reaches 1 (day)") # MISimODE.m: days(141) of linspace(-7,89,900) = -7 + 140*96/899
    kd0_mmp <- fixed(0.2) ; label("Baseline (minimum) relative MMP activity (unitless)") # MISimODE.m kd0 = 0.2
    kd2_mmp <- fixed(0.5592) ; label("Rise rate constant of the idealized MMP activity curve (1/day)") # MISimODE.m kd2 = 0.0466*24/2
    kd3_mmp <- fixed(0.10368) ; label("Fall rate constant of the idealized MMP activity curve (1/day)") # MISimODE.m kd3 = 0.00432*24
    kdt_start <- fixed(0.474972191323693) ; label("Day post-MI from which the MMP activity curve applies (day)") # MISimODE.m: kdt uses days(71:end); days(71) = -7 + 70*96/899
    kdt_flat <- fixed(0.368186874304783) ; label("Last day post-MI at the baseline MMP activity kd0 (day)") # MISimODE.m: kdt(1:70) = kd0; days(70) = -7 + 69*96/899
    col_af0 <- fixed(3) ; label("Collagen area fraction at the start of the simulation, day -7 (%)") # MISimODE.m ode45(..., 3.0, ...)
    col_af_cap <- fixed(100) ; label("Upper cap applied to the reported collagen area fraction (%)") # MISimODE.m c1(c1 > 100) = 100
  })

  model({
    # Post-MI paracrine input weights (InputCurve.m). Before t = tMI - 1 h
    # every paracrine input is at w_baseline; the authors' hourly input
    # table is interpolated linearly, so the last baseline hour ramps to
    # the curve's value at the infarct, and the curve itself (sampled
    # hourly in the code) is evaluated continuously afterwards.
    tpost <- t - tmi
    wcurve_TGFB <- wslope_tgfb * (1 + fc_amp_tgfb * exp(-max(tpost, 0) / fc_tdecay_tgfb) * (1 - exp(-max(tpost, 0) / fc_trise_tgfb))) + wint_tgfb
    w_inputTGFB <- w_baseline
    if (tpost >= -1) w_inputTGFB <- w_baseline + (tpost + 1) * (wslope_tgfb + wint_tgfb - w_baseline)
    if (tpost >= 0) w_inputTGFB <- wcurve_TGFB
    wcurve_IL6 <- wslope_il6 * (1 + fc_amp_il6 * exp(-max(tpost, 0) / fc_tdecay_il6) * (1 - exp(-max(tpost, 0) / fc_trise_il6))) + wint_il6
    w_inputIL6 <- w_baseline
    if (tpost >= -1) w_inputIL6 <- w_baseline + (tpost + 1) * (wslope_il6 + wint_il6 - w_baseline)
    if (tpost >= 0) w_inputIL6 <- wcurve_IL6
    wcurve_IL1 <- wslope_il1 * (1 + fc_amp_il1 * exp(-max(tpost, 0) / fc_tdecay_il1) * (1 - exp(-max(tpost, 0) / fc_trise_il1))) + wint_il1
    w_inputIL1 <- w_baseline
    if (tpost >= -1) w_inputIL1 <- w_baseline + (tpost + 1) * (wslope_il1 + wint_il1 - w_baseline)
    if (tpost >= 0) w_inputIL1 <- wcurve_IL1
    wcurve_TNFa <- wslope_tnfa * (1 + fc_amp_tnfa * exp(-max(tpost, 0) / fc_tdecay_tnfa) * (1 - exp(-max(tpost, 0) / fc_trise_tnfa))) + wint_tnfa
    w_inputTNFa <- w_baseline
    if (tpost >= -1) w_inputTNFa <- w_baseline + (tpost + 1) * (wslope_tnfa + wint_tnfa - w_baseline)
    if (tpost >= 0) w_inputTNFa <- wcurve_TNFa
    wcurve_NE <- wslope_ne * (1 + fc_amp_ne * exp(-max(tpost, 0) / fc_tdecay_ne) * (1 - exp(-max(tpost, 0) / fc_trise_ne))) + wint_ne
    w_inputNE <- w_baseline
    if (tpost >= -1) w_inputNE <- w_baseline + (tpost + 1) * (wslope_ne + wint_ne - w_baseline)
    if (tpost >= 0) w_inputNE <- wcurve_NE
    wcurve_ET1 <- wslope_et1 * (1 + fc_amp_et1 * exp(-max(tpost, 0) / fc_tdecay_et1) * (1 - exp(-max(tpost, 0) / fc_trise_et1))) + wint_et1
    w_inputET1 <- w_baseline
    if (tpost >= -1) w_inputET1 <- w_baseline + (tpost + 1) * (wslope_et1 + wint_et1 - w_baseline)
    if (tpost >= 0) w_inputET1 <- wcurve_ET1
    wcurve_NP <- wslope_np * (1 + fc_amp_np * exp(-max(tpost, 0) / fc_tdecay_np) * (1 - exp(-max(tpost, 0) / fc_trise_np))) + wint_np
    w_inputNP <- w_baseline
    if (tpost >= -1) w_inputNP <- w_baseline + (tpost + 1) * (wslope_np + wint_np - w_baseline)
    if (tpost >= 0) w_inputNP <- wcurve_NP
    wcurve_AngII <- wslope_angii * (1 + fc_amp_angii * exp(-max(tpost, 0) / fc_tdecay_angii) * (1 - exp(-max(tpost, 0) / fc_trise_angii))) + wint_angii
    w_inputAngII <- w_baseline
    if (tpost >= -1) w_inputAngII <- w_baseline + (tpost + 1) * (wslope_angii + wint_angii - w_baseline)
    if (tpost >= 0) w_inputAngII <- wcurve_AngII
    wcurve_PDGF <- wslope_pdgf * (1 + fc_amp_pdgf * exp(-max(tpost, 0) / fc_tdecay_pdgf) * (1 - exp(-max(tpost, 0) / fc_trise_pdgf))) + wint_pdgf
    w_inputPDGF <- w_baseline
    if (tpost >= -1) w_inputPDGF <- w_baseline + (tpost + 1) * (wslope_pdgf + wint_pdgf - w_baseline)
    if (tpost >= 0) w_inputPDGF <- wcurve_PDGF

    # Normalized Hill function (Methods): f(x) = w * beta * x^n / (K^n + x^n),
    # with beta and K chosen so that f(0) = 0, f(EC50) = 0.5 and f(1) = 1
    # (fib617_modelODE_drug_static.m calculateFact). hillKn is K^n.
    hillB <- (ec50^nhill - 1) / (2 * ec50^nhill - 1)
    hillKn <- hillB - 1

    # Reaction terms. r<k>_<input> is the term of reaction k (column k of
    # the authors' rpar matrix) driven by node <input>; x<...> is that
    # input clamped to [0, 1] after any competitive drug shift, exactly as
    # act() / inhib() do. Activation: Hill(x); inhibition: 1 - Hill(x).
    # OR(a, b) = a + b - a * b, written in its equivalent product form
    # 1 - (1 - a) * (1 - b); AND multiplies its terms and divides by
    # w^(m - 1), which for weight-1 reactions is the plain product and for
    # the weighted AND reactions is w * product of unweighted terms.
    # AngII
    xr12_inputAngII <- min(max(inputAngII, 0), 1)
    r12_inputAngII <- hillB * xr12_inputAngII^nhill / (hillKn + xr12_inputAngII^nhill)
    xr27_AngIImRNA <- min(max(AngIImRNA, 0), 1)
    r27_AngIImRNA <- hillB * xr27_AngIImRNA^nhill / (hillKn + xr27_AngIImRNA^nhill)
    tgt_AngII <- 1 - (1 - r12_inputAngII) * (1 - r27_AngIImRNA)
    # AngIImRNA
    xr26_AGT <- min(max(AGT, 0), 1)
    r26_AGT <- hillB * xr26_AGT^nhill / (hillKn + xr26_AGT^nhill)
    xr26_ACE <- min(max(ACE, 0), 1)
    r26_ACE <- hillB * xr26_ACE^nhill / (hillKn + xr26_ACE^nhill)
    tgt_AngIImRNA <- r26_AGT * r26_ACE
    # AT1R
    xr34_AngII <- min(max(AngII - dcomp_at1r, 0), 1)
    r34_AngII <- (hillB * xr34_AngII^nhill / (hillKn + xr34_AngII^nhill)) * (1 - dncant_at1r)
    tgt_AT1R <- r34_AngII
    # AGT
    xr46_AT1R <- min(max(AT1R, 0), 1)
    r46_AT1R <- 1 - hillB * xr46_AT1R^nhill / (hillKn + xr46_AT1R^nhill)
    xr46_p38 <- min(max(p38, 0), 1)
    r46_p38 <- hillB * xr46_p38^nhill / (hillKn + xr46_p38^nhill)
    xr46_JNK <- min(max(JNK, 0), 1)
    r46_JNK <- 1 - hillB * xr46_JNK^nhill / (hillKn + xr46_JNK^nhill)
    tgt_AGT <- r46_AT1R * r46_p38 * r46_JNK
    # ACE
    xr69_TGFB1R <- min(max(TGFB1R - dcomp_ace, 0), 1)
    r69_TGFB1R <- hillB * xr69_TGFB1R^nhill / (hillKn + xr69_TGFB1R^nhill)
    tgt_ACE <- r69_TGFB1R
    # NOX
    xr35_AT1R <- min(max(AT1R, 0), 1)
    r35_AT1R <- hillB * xr35_AT1R^nhill / (hillKn + xr35_AT1R^nhill)
    xr132_TGFB1R <- min(max(TGFB1R, 0), 1)
    r132_TGFB1R <- hillB * xr132_TGFB1R^nhill / (hillKn + xr132_TGFB1R^nhill)
    tgt_NOX <- 1 - (1 - r35_AT1R) * (1 - r132_TGFB1R)
    # ROS
    xr36_NOX <- min(max(NOX, 0), 1)
    r36_NOX <- hillB * xr36_NOX^nhill / (hillKn + xr36_NOX^nhill)
    xr56_ETAR <- min(max(ETAR, 0), 1)
    r56_ETAR <- hillB * xr56_ETAR^nhill / (hillKn + xr56_ETAR^nhill)
    tgt_ROS <- 1 - (1 - r36_NOX) * (1 - r56_ETAR)
    # ET1
    xr20_inputET1 <- min(max(inputET1, 0), 1)
    r20_inputET1 <- hillB * xr20_inputET1^nhill / (hillKn + xr20_inputET1^nhill)
    xr33_ET1mRNA <- min(max(ET1mRNA, 0), 1)
    r33_ET1mRNA <- hillB * xr33_ET1mRNA^nhill / (hillKn + xr33_ET1mRNA^nhill)
    tgt_ET1 <- 1 - (1 - r20_inputET1) * (1 - r33_ET1mRNA)
    # ET1mRNA
    xr32_AP1 <- min(max(AP1, 0), 1)
    r32_AP1 <- hillB * xr32_AP1^nhill / (hillKn + xr32_AP1^nhill)
    tgt_ET1mRNA <- r32_AP1
    # ETAR
    xr81_ET1 <- min(max(ET1 - dcomp_etar, 0), 1)
    r81_ET1 <- hillB * xr81_ET1^nhill / (hillKn + xr81_ET1^nhill)
    tgt_ETAR <- r81_ET1
    # DAG
    xr152_ETAR <- min(max(ETAR, 0), 1)
    r152_ETAR <- hillB * xr152_ETAR^nhill / (hillKn + xr152_ETAR^nhill)
    xr153_AT1R <- min(max(AT1R, 0), 1)
    r153_AT1R <- hillB * xr153_AT1R^nhill / (hillKn + xr153_AT1R^nhill)
    tgt_DAG <- 1 - (1 - r152_ETAR) * (1 - r153_AT1R)
    # PKC
    xr157_DAG <- min(max(DAG, 0), 1)
    r157_DAG <- hillB * xr157_DAG^nhill / (hillKn + xr157_DAG^nhill)
    tgt_PKC <- r157_DAG
    # TRPC
    xr154_DAG <- min(max(DAG, 0), 1)
    r154_DAG <- hillB * xr154_DAG^nhill / (hillKn + xr154_DAG^nhill)
    tgt_TRPC <- r154_DAG
    # NE
    xr18_inputNE <- min(max(inputNE, 0), 1)
    r18_inputNE <- hillB * xr18_inputNE^nhill / (hillKn + xr18_inputNE^nhill)
    tgt_NE <- r18_inputNE
    # BAR
    xr80_NE <- min(max(NE - dcomp_bar, 0), 1)
    r80_NE <- (hillB * xr80_NE^nhill / (hillKn + xr80_NE^nhill)) * (1 - dncant_bar)
    tgt_BAR <- r80_NE
    # Forskolin
    xr22_inputForskolin <- min(max(inputForskolin, 0), 1)
    r22_inputForskolin <- hillB * xr22_inputForskolin^nhill / (hillKn + xr22_inputForskolin^nhill)
    tgt_Forskolin <- r22_inputForskolin
    # AC
    xr93_BAR <- min(max(BAR, 0), 1)
    r93_BAR <- hillB * xr93_BAR^nhill / (hillKn + xr93_BAR^nhill)
    xr94_AT1R <- min(max(AT1R, 0), 1)
    r94_AT1R <- hillB * xr94_AT1R^nhill / (hillKn + xr94_AT1R^nhill)
    xr94_BAR <- min(max(BAR, 0), 1)
    r94_BAR <- hillB * xr94_BAR^nhill / (hillKn + xr94_BAR^nhill)
    xr137_Forskolin <- min(max(Forskolin, 0), 1)
    r137_Forskolin <- hillB * xr137_Forskolin^nhill / (hillKn + xr137_Forskolin^nhill)
    tgt_AC <- 1 - (1 - r93_BAR) * (1 - (r94_AT1R * r94_BAR)) * (1 - r137_Forskolin)
    # cAMP
    xr95_AC <- min(max(AC, 0), 1)
    r95_AC <- hillB * xr95_AC^nhill / (hillKn + xr95_AC^nhill)
    tgt_cAMP <- r95_AC
    # PKA
    xr63_cAMP <- min(max(cAMP, 0), 1)
    r63_cAMP <- hillB * xr63_cAMP^nhill / (hillKn + xr63_cAMP^nhill)
    tgt_PKA <- r63_cAMP
    # CREB
    xr78_PKA <- min(max(PKA, 0), 1)
    r78_PKA <- hillB * xr78_PKA^nhill / (hillKn + xr78_PKA^nhill)
    tgt_CREB <- r78_PKA
    # CBP
    xr65_smad3 <- min(max(smad3, 0), 1)
    r65_smad3 <- 1 - hillB * xr65_smad3^nhill / (hillKn + xr65_smad3^nhill)
    xr66_CREB <- min(max(CREB, 0), 1)
    r66_CREB <- 1 - hillB * xr66_CREB^nhill / (hillKn + xr66_CREB^nhill)
    tgt_CBP <- 1 - (1 - r65_smad3) * (1 - r66_CREB)
    # TGFB
    xr13_inputTGFB <- min(max(inputTGFB, 0), 1)
    r13_inputTGFB <- hillB * xr13_inputTGFB^nhill / (hillKn + xr13_inputTGFB^nhill)
    xr23_TGFBmRNA <- min(max(TGFBmRNA, 0), 1)
    r23_TGFBmRNA <- hillB * xr23_TGFBmRNA^nhill / (hillKn + xr23_TGFBmRNA^nhill)
    xr23_MMP9 <- min(max(MMP9, 0), 1)
    r23_MMP9 <- hillB * xr23_MMP9^nhill / (hillKn + xr23_MMP9^nhill)
    xr24_TGFBmRNA <- min(max(TGFBmRNA, 0), 1)
    r24_TGFBmRNA <- hillB * xr24_TGFBmRNA^nhill / (hillKn + xr24_TGFBmRNA^nhill)
    xr24_MMP2 <- min(max(MMP2, 0), 1)
    r24_MMP2 <- hillB * xr24_MMP2^nhill / (hillKn + xr24_MMP2^nhill)
    xr25_TGFBmRNA <- min(max(TGFBmRNA, 0), 1)
    r25_TGFBmRNA <- w_tgfbmrna_tgfb * (hillB * xr25_TGFBmRNA^nhill / (hillKn + xr25_TGFBmRNA^nhill))
    tgt_TGFB <- 1 - (1 - r13_inputTGFB) * (1 - (w_tgfbmrna_mmp9_tgfb * r23_TGFBmRNA * r23_MMP9)) * (1 - (w_tgfbmrna_mmp2_tgfb * r24_TGFBmRNA * r24_MMP2)) * (1 - r25_TGFBmRNA)
    # TGFB1R
    xr76_TGFB <- min(max(TGFB, 0), 1)
    r76_TGFB <- (hillB * xr76_TGFB^nhill / (hillKn + xr76_TGFB^nhill)) * (1 - dncant_tgfb1r)
    xr76_BAMBI <- min(max(BAMBI, 0), 1)
    r76_BAMBI <- (1 - hillB * xr76_BAMBI^nhill / (hillKn + xr76_BAMBI^nhill)) * (1 - dncant_tgfb1r)
    tgt_TGFB1R <- r76_TGFB * r76_BAMBI
    # smad3
    xr47_TGFB1R <- min(max(TGFB1R, 0), 1)
    r47_TGFB1R <- hillB * xr47_TGFB1R^nhill / (hillKn + xr47_TGFB1R^nhill)
    xr47_smad7 <- min(max(smad7, 0), 1)
    r47_smad7 <- 1 - hillB * xr47_smad7^nhill / (hillKn + xr47_smad7^nhill)
    xr47_PKG <- min(max(PKG, 0), 1)
    r47_PKG <- 1 - hillB * xr47_PKG^nhill / (hillKn + xr47_PKG^nhill)
    tgt_smad3 <- r47_TGFB1R * r47_smad7 * r47_PKG
    # smad7
    xr138_STAT <- min(max(STAT, 0), 1)
    r138_STAT <- hillB * xr138_STAT^nhill / (hillKn + xr138_STAT^nhill)
    tgt_smad7 <- r138_STAT
    # TGFBmRNA
    xr97_AP1 <- min(max(AP1 - dcomp_tgfbmrna, 0), 1)
    r97_AP1 <- hillB * xr97_AP1^nhill / (hillKn + xr97_AP1^nhill)
    tgt_TGFBmRNA <- r97_AP1
    # BAMBI
    xr136_TGFB <- min(max(TGFB, 0), 1)
    r136_TGFB <- hillB * xr136_TGFB^nhill / (hillKn + xr136_TGFB^nhill)
    xr136_IL1RI <- min(max(IL1RI, 0), 1)
    r136_IL1RI <- hillB * xr136_IL1RI^nhill / (hillKn + xr136_IL1RI^nhill)
    tgt_BAMBI <- r136_TGFB * r136_IL1RI
    # PDGF
    xr19_inputPDGF <- min(max(inputPDGF, 0), 1)
    r19_inputPDGF <- hillB * xr19_inputPDGF^nhill / (hillKn + xr19_inputPDGF^nhill)
    tgt_PDGF <- r19_inputPDGF
    # PDGFR
    xr92_PDGF <- min(max(PDGF - dcomp_pdgfr, 0), 1)
    r92_PDGF <- (hillB * xr92_PDGF^nhill / (hillKn + xr92_PDGF^nhill)) * (1 - dncant_pdgfr)
    tgt_PDGFR <- r92_PDGF
    # NP
    xr21_inputNP <- min(max(inputNP, 0), 1)
    r21_inputNP <- (hillB * xr21_inputNP^nhill / (hillKn + xr21_inputNP^nhill)) * (1 - dncag_np) + dncag_np
    tgt_NP <- r21_inputNP
    # NPRA
    xr103_NP <- min(max(NP - dcomp_npra, 0), 1)
    r103_NP <- hillB * xr103_NP^nhill / (hillKn + xr103_NP^nhill)
    tgt_NPRA <- r103_NP
    # cGMP
    xr104_NPRA <- min(max(NPRA, 0), 1)
    r104_NPRA <- (hillB * xr104_NPRA^nhill / (hillKn + xr104_NPRA^nhill)) * (1 - dncag_cgmp) + dncag_cgmp
    tgt_cGMP <- r104_NPRA
    # PKG
    xr105_cGMP <- min(max(cGMP, 0), 1)
    r105_cGMP <- hillB * xr105_cGMP^nhill / (hillKn + xr105_cGMP^nhill)
    tgt_PKG <- r105_cGMP
    # mechanical
    xr14_inputMechanical <- min(max(inputMechanical, 0), 1)
    r14_inputMechanical <- hillB * xr14_inputMechanical^nhill / (hillKn + xr14_inputMechanical^nhill)
    tgt_mechanical <- r14_inputMechanical
    # B1int
    xr62_PKC <- min(max(PKC, 0), 1)
    r62_PKC <- (hillB * xr62_PKC^nhill / (hillKn + xr62_PKC^nhill)) * (1 - dncant_b1int)
    xr62_mechanical <- min(max(mechanical, 0), 1)
    r62_mechanical <- (hillB * xr62_mechanical^nhill / (hillKn + xr62_mechanical^nhill)) * (1 - dncant_b1int)
    xr67_mechanical <- min(max(mechanical, 0), 1)
    r67_mechanical <- (hillB * xr67_mechanical^nhill / (hillKn + xr67_mechanical^nhill)) * (1 - dncant_b1int)
    tgt_B1int <- 1 - (1 - (r62_PKC * r62_mechanical)) * (1 - r67_mechanical)
    # Rho
    xr43_B1int <- min(max(B1int, 0), 1)
    r43_B1int <- hillB * xr43_B1int^nhill / (hillKn + xr43_B1int^nhill)
    tgt_Rho <- r43_B1int
    # ROCK
    xr99_Rho <- min(max(Rho - dcomp_rock, 0), 1)
    r99_Rho <- hillB * xr99_Rho^nhill / (hillKn + xr99_Rho^nhill)
    tgt_ROCK <- r99_Rho
    # Ca
    xr155_TRPC <- min(max(TRPC, 0), 1)
    r155_TRPC <- hillB * xr155_TRPC^nhill / (hillKn + xr155_TRPC^nhill)
    tgt_Ca <- r155_TRPC
    # calcineurin
    xr156_Ca <- min(max(Ca, 0), 1)
    r156_Ca <- hillB * xr156_Ca^nhill / (hillKn + xr156_Ca^nhill)
    tgt_calcineurin <- r156_Ca
    # NFAT
    xr147_calcineurin <- min(max(calcineurin, 0), 1)
    r147_calcineurin <- hillB * xr147_calcineurin^nhill / (hillKn + xr147_calcineurin^nhill)
    tgt_NFAT <- r147_calcineurin
    # IL6
    xr15_inputIL6 <- min(max(inputIL6 - dcomp_il6, 0), 1)
    r15_inputIL6 <- hillB * xr15_inputIL6^nhill / (hillKn + xr15_inputIL6^nhill)
    xr31_IL6mRNA <- min(max(IL6mRNA - dcomp_il6, 0), 1)
    r31_IL6mRNA <- hillB * xr31_IL6mRNA^nhill / (hillKn + xr31_IL6mRNA^nhill)
    tgt_IL6 <- 1 - (1 - r15_inputIL6) * (1 - r31_IL6mRNA)
    # IL6mRNA
    xr28_CREB <- min(max(CREB, 0), 1)
    r28_CREB <- hillB * xr28_CREB^nhill / (hillKn + xr28_CREB^nhill)
    xr28_CBP <- min(max(CBP, 0), 1)
    r28_CBP <- hillB * xr28_CBP^nhill / (hillKn + xr28_CBP^nhill)
    xr29_NFKB <- min(max(NFKB, 0), 1)
    r29_NFKB <- hillB * xr29_NFKB^nhill / (hillKn + xr29_NFKB^nhill)
    xr30_AP1 <- min(max(AP1, 0), 1)
    r30_AP1 <- hillB * xr30_AP1^nhill / (hillKn + xr30_AP1^nhill)
    tgt_IL6mRNA <- 1 - (1 - (r28_CREB * r28_CBP)) * (1 - r29_NFKB) * (1 - r30_AP1)
    # gp130
    xr37_IL6 <- min(max(IL6 - dcomp_gp130, 0), 1)
    r37_IL6 <- hillB * xr37_IL6^nhill / (hillKn + xr37_IL6^nhill)
    tgt_gp130 <- r37_IL6
    # STAT
    xr44_gp130 <- min(max(gp130, 0), 1)
    r44_gp130 <- hillB * xr44_gp130^nhill / (hillKn + xr44_gp130^nhill)
    tgt_STAT <- r44_gp130
    # IL1
    xr16_inputIL1 <- min(max(inputIL1 - dcomp_il1, 0), 1)
    r16_inputIL1 <- (hillB * xr16_inputIL1^nhill / (hillKn + xr16_inputIL1^nhill)) * (1 - dncant_il1)
    tgt_IL1 <- r16_inputIL1
    # IL1RI
    xr83_IL1 <- min(max(IL1 - dcomp_il1ri, 0), 1)
    r83_IL1 <- hillB * xr83_IL1^nhill / (hillKn + xr83_IL1^nhill)
    tgt_IL1RI <- r83_IL1
    # TNFa
    xr17_inputTNFa <- min(max(inputTNFa - dcomp_tnfa, 0), 1)
    r17_inputTNFa <- (hillB * xr17_inputTNFa^nhill / (hillKn + xr17_inputTNFa^nhill)) * (1 - dncant_tnfa)
    tgt_TNFa <- r17_inputTNFa
    # TNFaR
    xr102_TNFa <- min(max(TNFa, 0), 1)
    r102_TNFa <- hillB * xr102_TNFa^nhill / (hillKn + xr102_TNFa^nhill)
    tgt_TNFaR <- r102_TNFa
    # NFKB
    xr41_IL1RI <- min(max(IL1RI, 0), 1)
    r41_IL1RI <- (hillB * xr41_IL1RI^nhill / (hillKn + xr41_IL1RI^nhill)) * (1 - dncant_nfkb)
    xr53_ERK <- min(max(ERK, 0), 1)
    r53_ERK <- (hillB * xr53_ERK^nhill / (hillKn + xr53_ERK^nhill)) * (1 - dncant_nfkb)
    xr54_p38 <- min(max(p38, 0), 1)
    r54_p38 <- (hillB * xr54_p38^nhill / (hillKn + xr54_p38^nhill)) * (1 - dncant_nfkb)
    xr133_Akt <- min(max(Akt, 0), 1)
    r133_Akt <- (hillB * xr133_Akt^nhill / (hillKn + xr133_Akt^nhill)) * (1 - dncant_nfkb)
    tgt_NFKB <- 1 - (1 - r41_IL1RI) * (1 - r53_ERK) * (1 - r54_p38) * (1 - r133_Akt)
    # PI3K
    xr45_TNFaR <- min(max(TNFaR, 0), 1)
    r45_TNFaR <- hillB * xr45_TNFaR^nhill / (hillKn + xr45_TNFaR^nhill)
    xr129_TGFB1R <- min(max(TGFB1R, 0), 1)
    r129_TGFB1R <- hillB * xr129_TGFB1R^nhill / (hillKn + xr129_TGFB1R^nhill)
    xr130_PDGFR <- min(max(PDGFR, 0), 1)
    r130_PDGFR <- hillB * xr130_PDGFR^nhill / (hillKn + xr130_PDGFR^nhill)
    xr131_FAK <- min(max(FAK, 0), 1)
    r131_FAK <- hillB * xr131_FAK^nhill / (hillKn + xr131_FAK^nhill)
    tgt_PI3K <- 1 - (1 - r45_TNFaR) * (1 - r129_TGFB1R) * (1 - r130_PDGFR) * (1 - r131_FAK)
    # Akt
    xr128_PI3K <- min(max(PI3K, 0), 1)
    r128_PI3K <- hillB * xr128_PI3K^nhill / (hillKn + xr128_PI3K^nhill)
    tgt_Akt <- r128_PI3K
    # p38
    xr39_ROS <- min(max(ROS, 0), 1)
    r39_ROS <- hillB * xr39_ROS^nhill / (hillKn + xr39_ROS^nhill)
    xr110_MKK3 <- min(max(MKK3, 0), 1)
    r110_MKK3 <- hillB * xr110_MKK3^nhill / (hillKn + xr110_MKK3^nhill)
    xr127_Ras <- min(max(Ras, 0), 1)
    r127_Ras <- hillB * xr127_Ras^nhill / (hillKn + xr127_Ras^nhill)
    xr140_Rho <- min(max(Rho, 0), 1)
    r140_Rho <- hillB * xr140_Rho^nhill / (hillKn + xr140_Rho^nhill)
    xr140_Rac1 <- min(max(Rac1, 0), 1)
    r140_Rac1 <- 1 - hillB * xr140_Rac1^nhill / (hillKn + xr140_Rac1^nhill)
    tgt_p38 <- 1 - (1 - r39_ROS) * (1 - r110_MKK3) * (1 - r127_Ras) * (1 - (r140_Rho * r140_Rac1))
    # TRAF
    xr111_TGFB1R <- min(max(TGFB1R, 0), 1)
    r111_TGFB1R <- hillB * xr111_TGFB1R^nhill / (hillKn + xr111_TGFB1R^nhill)
    xr119_TNFaR <- min(max(TNFaR, 0), 1)
    r119_TNFaR <- hillB * xr119_TNFaR^nhill / (hillKn + xr119_TNFaR^nhill)
    tgt_TRAF <- 1 - (1 - r111_TGFB1R) * (1 - r119_TNFaR)
    # ASK1
    xr120_TRAF <- min(max(TRAF, 0), 1)
    r120_TRAF <- hillB * xr120_TRAF^nhill / (hillKn + xr120_TRAF^nhill)
    xr123_IL1RI <- min(max(IL1RI, 0), 1)
    r123_IL1RI <- hillB * xr123_IL1RI^nhill / (hillKn + xr123_IL1RI^nhill)
    tgt_ASK1 <- 1 - (1 - r120_TRAF) * (1 - r123_IL1RI)
    # MKK3
    xr121_ASK1 <- min(max(ASK1, 0), 1)
    r121_ASK1 <- hillB * xr121_ASK1^nhill / (hillKn + xr121_ASK1^nhill)
    tgt_MKK3 <- r121_ASK1
    # PP1
    xr109_p38 <- min(max(p38, 0), 1)
    r109_p38 <- hillB * xr109_p38^nhill / (hillKn + xr109_p38^nhill)
    tgt_PP1 <- r109_p38
    # JNK
    xr40_ROS <- min(max(ROS, 0), 1)
    r40_ROS <- hillB * xr40_ROS^nhill / (hillKn + xr40_ROS^nhill)
    xr114_NFKB <- min(max(NFKB, 0), 1)
    r114_NFKB <- 1 - hillB * xr114_NFKB^nhill / (hillKn + xr114_NFKB^nhill)
    xr114_MKK4 <- min(max(MKK4, 0), 1)
    r114_MKK4 <- hillB * xr114_MKK4^nhill / (hillKn + xr114_MKK4^nhill)
    xr141_Rho <- min(max(Rho, 0), 1)
    r141_Rho <- 1 - hillB * xr141_Rho^nhill / (hillKn + xr141_Rho^nhill)
    xr141_MKK4 <- min(max(MKK4, 0), 1)
    r141_MKK4 <- hillB * xr141_MKK4^nhill / (hillKn + xr141_MKK4^nhill)
    tgt_JNK <- 1 - (1 - r40_ROS) * (1 - (r114_NFKB * r114_MKK4)) * (1 - (r141_Rho * r141_MKK4))
    # abl
    xr115_PDGFR <- min(max(PDGFR, 0), 1)
    r115_PDGFR <- (hillB * xr115_PDGFR^nhill / (hillKn + xr115_PDGFR^nhill)) * (1 - dncant_abl)
    tgt_abl <- r115_PDGFR
    # Rac1
    xr42_B1int <- min(max(B1int, 0), 1)
    r42_B1int <- hillB * xr42_B1int^nhill / (hillKn + xr42_B1int^nhill)
    xr116_abl <- min(max(abl, 0), 1)
    r116_abl <- hillB * xr116_abl^nhill / (hillKn + xr116_abl^nhill)
    tgt_Rac1 <- 1 - (1 - r42_B1int) * (1 - r116_abl)
    # MEKK1
    xr96_FAK <- min(max(FAK, 0), 1)
    r96_FAK <- hillB * xr96_FAK^nhill / (hillKn + xr96_FAK^nhill)
    xr112_Rac1 <- min(max(Rac1, 0), 1)
    r112_Rac1 <- hillB * xr112_Rac1^nhill / (hillKn + xr112_Rac1^nhill)
    tgt_MEKK1 <- 1 - (1 - r96_FAK) * (1 - r112_Rac1)
    # MKK4
    xr113_MEKK1 <- min(max(MEKK1, 0), 1)
    r113_MEKK1 <- hillB * xr113_MEKK1^nhill / (hillKn + xr113_MEKK1^nhill)
    xr122_ASK1 <- min(max(ASK1, 0), 1)
    r122_ASK1 <- hillB * xr122_ASK1^nhill / (hillKn + xr122_ASK1^nhill)
    tgt_MKK4 <- 1 - (1 - r113_MEKK1) * (1 - r122_ASK1)
    # ERK
    xr108_MEK1 <- min(max(MEK1 - dcomp_erk, 0), 1)
    r108_MEK1 <- hillB * xr108_MEK1^nhill / (hillKn + xr108_MEK1^nhill)
    tgt_ERK <- r108_MEK1
    # Ras
    xr148_AT1R <- min(max(AT1R, 0), 1)
    r148_AT1R <- hillB * xr148_AT1R^nhill / (hillKn + xr148_AT1R^nhill)
    tgt_Ras <- r148_AT1R
    # Raf
    xr106_Ras <- min(max(Ras, 0), 1)
    r106_Ras <- (hillB * xr106_Ras^nhill / (hillKn + xr106_Ras^nhill)) * (1 - dncant_raf)
    tgt_Raf <- r106_Ras
    # MEK1
    xr38_ROS <- min(max(ROS - dcomp_mek1, 0), 1)
    r38_ROS <- (hillB * xr38_ROS^nhill / (hillKn + xr38_ROS^nhill)) * (1 - dncant_mek1)
    xr38_PP1 <- min(max(PP1 + dcomp_mek1, 0), 1)
    r38_PP1 <- (1 - hillB * xr38_PP1^nhill / (hillKn + xr38_PP1^nhill)) * (1 - dncant_mek1)
    xr107_ERK <- min(max(ERK + dcomp_mek1, 0), 1)
    r107_ERK <- (1 - hillB * xr107_ERK^nhill / (hillKn + xr107_ERK^nhill)) * (1 - dncant_mek1)
    xr107_Raf <- min(max(Raf - dcomp_mek1, 0), 1)
    r107_Raf <- (hillB * xr107_Raf^nhill / (hillKn + xr107_Raf^nhill)) * (1 - dncant_mek1)
    tgt_MEK1 <- 1 - (1 - (r38_ROS * r38_PP1)) * (1 - (r107_ERK * r107_Raf))
    # FAK
    xr149_ROCK <- min(max(ROCK, 0), 1)
    r149_ROCK <- hillB * xr149_ROCK^nhill / (hillKn + xr149_ROCK^nhill)
    tgt_FAK <- r149_ROCK
    # epac
    xr98_cAMP <- min(max(cAMP, 0), 1)
    r98_cAMP <- hillB * xr98_cAMP^nhill / (hillKn + xr98_cAMP^nhill)
    tgt_epac <- r98_cAMP
    # Factin
    xr142_ROCK <- min(max(ROCK, 0), 1)
    r142_ROCK <- hillB * xr142_ROCK^nhill / (hillKn + xr142_ROCK^nhill)
    tgt_Factin <- r142_ROCK
    # FA
    xr144_B1int <- min(max(B1int, 0), 1)
    r144_B1int <- hillB * xr144_B1int^nhill / (hillKn + xr144_B1int^nhill)
    xr144_Factin <- min(max(Factin, 0), 1)
    r144_Factin <- hillB * xr144_Factin^nhill / (hillKn + xr144_Factin^nhill)
    tgt_FA <- r144_B1int * r144_Factin
    # migration
    xr100_MMP9 <- min(max(MMP9, 0), 1)
    r100_MMP9 <- hillB * xr100_MMP9^nhill / (hillKn + xr100_MMP9^nhill)
    xr101_MMP2 <- min(max(MMP2, 0), 1)
    r101_MMP2 <- hillB * xr101_MMP2^nhill / (hillKn + xr101_MMP2^nhill)
    xr125_PKA <- min(max(PKA, 0), 1)
    r125_PKA <- 1 - hillB * xr125_PKA^nhill / (hillKn + xr125_PKA^nhill)
    xr125_epac <- min(max(epac, 0), 1)
    r125_epac <- hillB * xr125_epac^nhill / (hillKn + xr125_epac^nhill)
    tgt_migration <- 1 - (1 - r100_MMP9) * (1 - r101_MMP2) * (1 - (r125_PKA * r125_epac))
    # cmyc
    xr117_JNK <- min(max(JNK, 0), 1)
    r117_JNK <- hillB * xr117_JNK^nhill / (hillKn + xr117_JNK^nhill)
    tgt_cmyc <- r117_JNK
    # CTGF
    xr48_CBP <- min(max(CBP, 0), 1)
    r48_CBP <- hillB * xr48_CBP^nhill / (hillKn + xr48_CBP^nhill)
    xr48_smad3 <- min(max(smad3, 0), 1)
    r48_smad3 <- hillB * xr48_smad3^nhill / (hillKn + xr48_smad3^nhill)
    xr48_ERK <- min(max(ERK, 0), 1)
    r48_ERK <- hillB * xr48_ERK^nhill / (hillKn + xr48_ERK^nhill)
    tgt_CTGF <- r48_CBP * r48_smad3 * r48_ERK
    # proliferation
    xr77_AP1 <- min(max(AP1, 0), 1)
    r77_AP1 <- hillB * xr77_AP1^nhill / (hillKn + xr77_AP1^nhill)
    xr79_CREB <- min(max(CREB, 0), 1)
    r79_CREB <- hillB * xr79_CREB^nhill / (hillKn + xr79_CREB^nhill)
    xr82_CTGF <- min(max(CTGF, 0), 1)
    r82_CTGF <- hillB * xr82_CTGF^nhill / (hillKn + xr82_CTGF^nhill)
    xr84_PKC <- min(max(PKC, 0), 1)
    r84_PKC <- hillB * xr84_PKC^nhill / (hillKn + xr84_PKC^nhill)
    xr118_cmyc <- min(max(cmyc, 0), 1)
    r118_cmyc <- hillB * xr118_cmyc^nhill / (hillKn + xr118_cmyc^nhill)
    tgt_proliferation <- 1 - (1 - r77_AP1) * (1 - r79_CREB) * (1 - r82_CTGF) * (1 - r84_PKC) * (1 - r118_cmyc)
    # SRF
    xr143_Factin <- min(max(Factin, 0), 1)
    r143_Factin <- hillB * xr143_Factin^nhill / (hillKn + xr143_Factin^nhill)
    tgt_SRF <- r143_Factin
    # EDAFN
    xr64_CBP <- min(max(CBP, 0), 1)
    r64_CBP <- (hillB * xr64_CBP^nhill / (hillKn + xr64_CBP^nhill)) * (1 - dncant_edafn)
    xr64_smad3 <- min(max(smad3, 0), 1)
    r64_smad3 <- (hillB * xr64_smad3^nhill / (hillKn + xr64_smad3^nhill)) * (1 - dncant_edafn)
    xr68_NFAT <- min(max(NFAT, 0), 1)
    r68_NFAT <- (hillB * xr68_NFAT^nhill / (hillKn + xr68_NFAT^nhill)) * (1 - dncant_edafn)
    xr134_NFKB <- min(max(NFKB, 0), 1)
    r134_NFKB <- (hillB * xr134_NFKB^nhill / (hillKn + xr134_NFKB^nhill)) * (1 - dncant_edafn)
    tgt_EDAFN <- 1 - (1 - (r64_CBP * r64_smad3)) * (1 - r68_NFAT) * (1 - r134_NFKB)
    # aSMA
    xr146_CBP <- min(max(CBP, 0), 1)
    r146_CBP <- hillB * xr146_CBP^nhill / (hillKn + xr146_CBP^nhill)
    xr146_smad3 <- min(max(smad3, 0), 1)
    r146_smad3 <- hillB * xr146_smad3^nhill / (hillKn + xr146_smad3^nhill)
    xr146_SRF <- min(max(SRF, 0), 1)
    r146_SRF <- hillB * xr146_SRF^nhill / (hillKn + xr146_SRF^nhill)
    xr150_CBP <- min(max(CBP, 0), 1)
    r150_CBP <- hillB * xr150_CBP^nhill / (hillKn + xr150_CBP^nhill)
    xr150_smad3 <- min(max(smad3, 0), 1)
    r150_smad3 <- hillB * xr150_smad3^nhill / (hillKn + xr150_smad3^nhill)
    xr151_SRF <- min(max(SRF, 0), 1)
    r151_SRF <- hillB * xr151_SRF^nhill / (hillKn + xr151_SRF^nhill)
    tgt_aSMA <- 1 - (1 - (w_cbp_smad3_srf_asma * r146_CBP * r146_smad3 * r146_SRF)) * (1 - (r150_CBP * r150_smad3)) * (1 - r151_SRF)
    # AP1
    xr57_ERK <- min(max(ERK - dcomp_ap1, 0), 1)
    r57_ERK <- hillB * xr57_ERK^nhill / (hillKn + xr57_ERK^nhill)
    xr135_JNK <- min(max(JNK - dcomp_ap1, 0), 1)
    r135_JNK <- hillB * xr135_JNK^nhill / (hillKn + xr135_JNK^nhill)
    tgt_AP1 <- 1 - (1 - r57_ERK) * (1 - r135_JNK)
    # TIMP1
    xr60_AP1 <- min(max(AP1, 0), 1)
    r60_AP1 <- hillB * xr60_AP1^nhill / (hillKn + xr60_AP1^nhill)
    tgt_TIMP1 <- r60_AP1
    # TIMP2
    xr61_AP1 <- min(max(AP1, 0), 1)
    r61_AP1 <- hillB * xr61_AP1^nhill / (hillKn + xr61_AP1^nhill)
    tgt_TIMP2 <- r61_AP1
    # PAI1
    xr124_smad3 <- min(max(smad3, 0), 1)
    r124_smad3 <- (hillB * xr124_smad3^nhill / (hillKn + xr124_smad3^nhill)) * (1 - dncant_pai1)
    tgt_PAI1 <- r124_smad3
    # proMMP14
    xr91_AP1 <- min(max(AP1, 0), 1)
    r91_AP1 <- hillB * xr91_AP1^nhill / (hillKn + xr91_AP1^nhill)
    xr126_NFKB <- min(max(NFKB, 0), 1)
    r126_NFKB <- hillB * xr126_NFKB^nhill / (hillKn + xr126_NFKB^nhill)
    tgt_proMMP14 <- 1 - (1 - r91_AP1) * (1 - r126_NFKB)
    # proMMP1
    xr55_smad3 <- min(max(smad3, 0), 1)
    r55_smad3 <- 1 - hillB * xr55_smad3^nhill / (hillKn + xr55_smad3^nhill)
    xr55_NFKB <- min(max(NFKB, 0), 1)
    r55_NFKB <- hillB * xr55_NFKB^nhill / (hillKn + xr55_NFKB^nhill)
    xr160_smad3 <- min(max(smad3, 0), 1)
    r160_smad3 <- 1 - hillB * xr160_smad3^nhill / (hillKn + xr160_smad3^nhill)
    xr160_AP1 <- min(max(AP1, 0), 1)
    r160_AP1 <- hillB * xr160_AP1^nhill / (hillKn + xr160_AP1^nhill)
    tgt_proMMP1 <- 1 - (1 - (r55_smad3 * r55_NFKB)) * (1 - (r160_smad3 * r160_AP1))
    # proMMP2
    xr49_STAT <- min(max(STAT, 0), 1)
    r49_STAT <- hillB * xr49_STAT^nhill / (hillKn + xr49_STAT^nhill)
    xr58_AP1 <- min(max(AP1, 0), 1)
    r58_AP1 <- hillB * xr58_AP1^nhill / (hillKn + xr58_AP1^nhill)
    tgt_proMMP2 <- 1 - (1 - r49_STAT) * (1 - r58_AP1)
    # proMMP9
    xr50_STAT <- min(max(STAT, 0), 1)
    r50_STAT <- hillB * xr50_STAT^nhill / (hillKn + xr50_STAT^nhill)
    xr59_NFKB <- min(max(NFKB, 0), 1)
    r59_NFKB <- hillB * xr59_NFKB^nhill / (hillKn + xr59_NFKB^nhill)
    xr59_AP1 <- min(max(AP1, 0), 1)
    r59_AP1 <- hillB * xr59_AP1^nhill / (hillKn + xr59_AP1^nhill)
    tgt_proMMP9 <- 1 - (1 - r50_STAT) * (1 - (r59_NFKB * r59_AP1))
    # MMP1
    xr72_TIMP1 <- min(max(TIMP1 + dcomp_mmp1, 0), 1)
    r72_TIMP1 <- 1 - hillB * xr72_TIMP1^nhill / (hillKn + xr72_TIMP1^nhill)
    xr72_proMMP1 <- min(max(proMMP1 - dcomp_mmp1, 0), 1)
    r72_proMMP1 <- hillB * xr72_proMMP1^nhill / (hillKn + xr72_proMMP1^nhill)
    tgt_MMP1 <- r72_TIMP1 * r72_proMMP1
    # MMP2
    xr74_TIMP1 <- min(max(TIMP1 + dcomp_mmp2, 0), 1)
    r74_TIMP1 <- 1 - hillB * xr74_TIMP1^nhill / (hillKn + xr74_TIMP1^nhill)
    xr74_proMMP2 <- min(max(proMMP2 - dcomp_mmp2, 0), 1)
    r74_proMMP2 <- hillB * xr74_proMMP2^nhill / (hillKn + xr74_proMMP2^nhill)
    xr74_MMP14 <- min(max(MMP14 - dcomp_mmp2, 0), 1)
    r74_MMP14 <- hillB * xr74_MMP14^nhill / (hillKn + xr74_MMP14^nhill)
    xr75_proMMP2 <- min(max(proMMP2 - dcomp_mmp2, 0), 1)
    r75_proMMP2 <- hillB * xr75_proMMP2^nhill / (hillKn + xr75_proMMP2^nhill)
    xr75_MMP14 <- min(max(MMP14 - dcomp_mmp2, 0), 1)
    r75_MMP14 <- hillB * xr75_MMP14^nhill / (hillKn + xr75_MMP14^nhill)
    tgt_MMP2 <- 1 - (1 - (r74_TIMP1 * r74_proMMP2 * r74_MMP14)) * (1 - (r75_proMMP2 * r75_MMP14))
    # MMP9
    xr71_TIMP1 <- min(max(TIMP1 + dcomp_mmp9, 0), 1)
    r71_TIMP1 <- (1 - hillB * xr71_TIMP1^nhill / (hillKn + xr71_TIMP1^nhill)) * (1 - dncant_mmp9)
    xr71_proMMP9 <- min(max(proMMP9 - dcomp_mmp9, 0), 1)
    r71_proMMP9 <- (hillB * xr71_proMMP9^nhill / (hillKn + xr71_proMMP9^nhill)) * (1 - dncant_mmp9)
    xr73_TIMP2 <- min(max(TIMP2 + dcomp_mmp9, 0), 1)
    r73_TIMP2 <- (1 - hillB * xr73_TIMP2^nhill / (hillKn + xr73_TIMP2^nhill)) * (1 - dncant_mmp9)
    xr73_proMMP9 <- min(max(proMMP9 - dcomp_mmp9, 0), 1)
    r73_proMMP9 <- (hillB * xr73_proMMP9^nhill / (hillKn + xr73_proMMP9^nhill)) * (1 - dncant_mmp9)
    tgt_MMP9 <- 1 - (1 - (r71_TIMP1 * r71_proMMP9)) * (1 - (r73_TIMP2 * r73_proMMP9))
    # MMP14
    xr70_proMMP14 <- min(max(proMMP14 - dcomp_mmp14, 0), 1)
    r70_proMMP14 <- hillB * xr70_proMMP14^nhill / (hillKn + xr70_proMMP14^nhill)
    tgt_MMP14 <- r70_proMMP14
    # periostin
    xr51_CBP <- min(max(CBP, 0), 1)
    r51_CBP <- hillB * xr51_CBP^nhill / (hillKn + xr51_CBP^nhill)
    xr51_smad3 <- min(max(smad3, 0), 1)
    r51_smad3 <- hillB * xr51_smad3^nhill / (hillKn + xr51_smad3^nhill)
    xr52_CREB <- min(max(CREB, 0), 1)
    r52_CREB <- hillB * xr52_CREB^nhill / (hillKn + xr52_CREB^nhill)
    xr52_CBP <- min(max(CBP, 0), 1)
    r52_CBP <- hillB * xr52_CBP^nhill / (hillKn + xr52_CBP^nhill)
    tgt_periostin <- 1 - (1 - (r51_CBP * r51_smad3)) * (1 - (r52_CREB * r52_CBP))
    # CImRNA
    xr85_CBP <- min(max(CBP, 0), 1)
    r85_CBP <- hillB * xr85_CBP^nhill / (hillKn + xr85_CBP^nhill)
    xr85_smad3 <- min(max(smad3, 0), 1)
    r85_smad3 <- hillB * xr85_smad3^nhill / (hillKn + xr85_smad3^nhill)
    xr85_epac <- min(max(epac, 0), 1)
    r85_epac <- 1 - hillB * xr85_epac^nhill / (hillKn + xr85_epac^nhill)
    xr139_SRF <- min(max(SRF, 0), 1)
    r139_SRF <- hillB * xr139_SRF^nhill / (hillKn + xr139_SRF^nhill)
    tgt_CImRNA <- 1 - (1 - (r85_CBP * r85_smad3 * r85_epac)) * (1 - r139_SRF)
    # CIIImRNA
    xr86_CBP <- min(max(CBP, 0), 1)
    r86_CBP <- hillB * xr86_CBP^nhill / (hillKn + xr86_CBP^nhill)
    xr86_smad3 <- min(max(smad3, 0), 1)
    r86_smad3 <- hillB * xr86_smad3^nhill / (hillKn + xr86_smad3^nhill)
    xr86_epac <- min(max(epac, 0), 1)
    r86_epac <- 1 - hillB * xr86_epac^nhill / (hillKn + xr86_epac^nhill)
    xr145_SRF <- min(max(SRF, 0), 1)
    r145_SRF <- hillB * xr145_SRF^nhill / (hillKn + xr145_SRF^nhill)
    tgt_CIIImRNA <- 1 - (1 - (r86_CBP * r86_smad3 * r86_epac)) * (1 - r145_SRF)
    # CI
    xr87_MMP1 <- min(max(MMP1, 0), 1)
    r87_MMP1 <- 1 - hillB * xr87_MMP1^nhill / (hillKn + xr87_MMP1^nhill)
    xr87_CImRNA <- min(max(CImRNA, 0), 1)
    r87_CImRNA <- hillB * xr87_CImRNA^nhill / (hillKn + xr87_CImRNA^nhill)
    xr89_MMP2 <- min(max(MMP2, 0), 1)
    r89_MMP2 <- 1 - hillB * xr89_MMP2^nhill / (hillKn + xr89_MMP2^nhill)
    xr89_CImRNA <- min(max(CImRNA, 0), 1)
    r89_CImRNA <- hillB * xr89_CImRNA^nhill / (hillKn + xr89_CImRNA^nhill)
    tgt_CI <- 1 - (1 - (r87_MMP1 * r87_CImRNA)) * (1 - (r89_MMP2 * r89_CImRNA))
    # CIII
    xr88_MMP1 <- min(max(MMP1, 0), 1)
    r88_MMP1 <- 1 - hillB * xr88_MMP1^nhill / (hillKn + xr88_MMP1^nhill)
    xr88_CIIImRNA <- min(max(CIIImRNA, 0), 1)
    r88_CIIImRNA <- hillB * xr88_CIIImRNA^nhill / (hillKn + xr88_CIIImRNA^nhill)
    xr90_MMP2 <- min(max(MMP2, 0), 1)
    r90_MMP2 <- 1 - hillB * xr90_MMP2^nhill / (hillKn + xr90_MMP2^nhill)
    xr90_CIIImRNA <- min(max(CIIImRNA, 0), 1)
    r90_CIIImRNA <- hillB * xr90_CIIImRNA^nhill / (hillKn + xr90_CIIImRNA^nhill)
    tgt_CIII <- 1 - (1 - (r88_MMP1 * r88_CIIImRNA)) * (1 - (r90_MMP2 * r90_CIIImRNA))
    # LOX
    xr158_Akt <- min(max(Akt, 0), 1)
    r158_Akt <- hillB * xr158_Akt^nhill / (hillKn + xr158_Akt^nhill)
    tgt_LOX <- r158_Akt
    # xlinkFibers
    xr159_CI <- min(max(CI, 0), 1)
    r159_CI <- hillB * xr159_CI^nhill / (hillKn + xr159_CI^nhill)
    xr159_LOX <- min(max(LOX, 0), 1)
    r159_LOX <- hillB * xr159_LOX^nhill / (hillKn + xr159_LOX^nhill)
    tgt_xlinkFibers <- r159_CI * r159_LOX
    # contraction
    xr161_FA <- min(max(FA, 0), 1)
    r161_FA <- hillB * xr161_FA^nhill / (hillKn + xr161_FA^nhill)
    xr162_aSMA <- min(max(aSMA, 0), 1)
    r162_aSMA <- hillB * xr162_aSMA^nhill / (hillKn + xr162_aSMA^nhill)
    tgt_contraction <- 1 - (1 - r161_FA) * (1 - r162_aSMA)

    # ODEs (fib617_modelODE_drug_static.m / dynamicODE.m, one line per node,
    # in the authors' state order). Input nodes relax to their reaction
    # weight; every other node relaxes to its reaction target times ymax.
    d/dt(AngII) <- (tgt_AngII * ymax_angii - AngII) / tau_mid
    d/dt(inputAngII) <- (w_inputAngII * ymax_input_angii - inputAngII) / tau_mid
    d/dt(AngIImRNA) <- (tgt_AngIImRNA * ymax_angiimrna - AngIImRNA) / tau_slow
    d/dt(AT1R) <- (tgt_AT1R * ymax_at1r - AT1R) / tau_fast
    d/dt(AGT) <- (tgt_AGT * ymax_agt - AGT) / tau_slow
    d/dt(ACE) <- (tgt_ACE * ymax_ace - ACE) / tau_fast
    d/dt(NOX) <- (tgt_NOX * ymax_nox - NOX) / tau_fast
    d/dt(ROS) <- (tgt_ROS * ymax_ros - ROS) / tau_fast
    d/dt(ET1) <- (tgt_ET1 * ymax_et1 - ET1) / tau_mid
    d/dt(inputET1) <- (w_inputET1 * ymax_input_et1 - inputET1) / tau_mid
    d/dt(ET1mRNA) <- (tgt_ET1mRNA * ymax_et1mrna - ET1mRNA) / tau_slow
    d/dt(ETAR) <- (tgt_ETAR * ymax_etar - ETAR) / tau_fast
    d/dt(DAG) <- (tgt_DAG * ymax_dag - DAG) / tau_fast
    d/dt(PKC) <- (tgt_PKC * ymax_pkc - PKC) / tau_fast
    d/dt(TRPC) <- (tgt_TRPC * ymax_trpc - TRPC) / tau_fast
    d/dt(NE) <- (tgt_NE * ymax_ne - NE) / tau_mid
    d/dt(inputNE) <- (w_inputNE * ymax_input_ne - inputNE) / tau_mid
    d/dt(BAR) <- (tgt_BAR * ymax_bar - BAR) / tau_fast
    d/dt(Forskolin) <- (tgt_Forskolin * ymax_forskolin - Forskolin) / tau_mid
    d/dt(inputForskolin) <- (w_input_forskolin * ymax_input_forskolin - inputForskolin) / tau_mid
    d/dt(AC) <- (tgt_AC * ymax_ac - AC) / tau_fast
    d/dt(cAMP) <- (tgt_cAMP * ymax_camp - cAMP) / tau_fast
    d/dt(PKA) <- (tgt_PKA * ymax_pka - PKA) / tau_fast
    d/dt(CREB) <- (tgt_CREB * ymax_creb - CREB) / tau_fast
    d/dt(CBP) <- (tgt_CBP * ymax_cbp - CBP) / tau_fast
    d/dt(TGFB) <- (tgt_TGFB * ymax_tgfb - TGFB) / tau_mid
    d/dt(inputTGFB) <- (w_inputTGFB * ymax_input_tgfb - inputTGFB) / tau_mid
    d/dt(TGFB1R) <- (tgt_TGFB1R * ymax_tgfb1r - TGFB1R) / tau_fast
    d/dt(smad3) <- (tgt_smad3 * ymax_smad3 - smad3) / tau_fast
    d/dt(smad7) <- (tgt_smad7 * ymax_smad7 - smad7) / tau_slow
    d/dt(TGFBmRNA) <- (tgt_TGFBmRNA * ymax_tgfbmrna - TGFBmRNA) / tau_slow
    d/dt(BAMBI) <- (tgt_BAMBI * ymax_bambi - BAMBI) / tau_fast
    d/dt(PDGF) <- (tgt_PDGF * ymax_pdgf - PDGF) / tau_mid
    d/dt(inputPDGF) <- (w_inputPDGF * ymax_input_pdgf - inputPDGF) / tau_mid
    d/dt(PDGFR) <- (tgt_PDGFR * ymax_pdgfr - PDGFR) / tau_fast
    d/dt(NP) <- (tgt_NP * ymax_np - NP) / tau_mid
    d/dt(inputNP) <- (w_inputNP * ymax_input_np - inputNP) / tau_mid
    d/dt(NPRA) <- (tgt_NPRA * ymax_npra - NPRA) / tau_fast
    d/dt(cGMP) <- (tgt_cGMP * ymax_cgmp - cGMP) / tau_fast
    d/dt(PKG) <- (tgt_PKG * ymax_pkg - PKG) / tau_fast
    d/dt(mechanical) <- (tgt_mechanical * ymax_mechanical - mechanical) / tau_mid
    d/dt(inputMechanical) <- (w_input_mechanical * ymax_input_mechanical - inputMechanical) / tau_mid
    d/dt(B1int) <- (tgt_B1int * ymax_b1int - B1int) / tau_fast
    d/dt(Rho) <- (tgt_Rho * ymax_rho - Rho) / tau_fast
    d/dt(ROCK) <- (tgt_ROCK * ymax_rock - ROCK) / tau_fast
    d/dt(Ca) <- (tgt_Ca * ymax_ca - Ca) / tau_fast
    d/dt(calcineurin) <- (tgt_calcineurin * ymax_calcineurin - calcineurin) / tau_fast
    d/dt(NFAT) <- (tgt_NFAT * ymax_nfat - NFAT) / tau_fast
    d/dt(IL6) <- (tgt_IL6 * ymax_il6 - IL6) / tau_mid
    d/dt(inputIL6) <- (w_inputIL6 * ymax_input_il6 - inputIL6) / tau_mid
    d/dt(IL6mRNA) <- (tgt_IL6mRNA * ymax_il6mrna - IL6mRNA) / tau_slow
    d/dt(gp130) <- (tgt_gp130 * ymax_gp130 - gp130) / tau_fast
    d/dt(STAT) <- (tgt_STAT * ymax_stat - STAT) / tau_fast
    d/dt(IL1) <- (tgt_IL1 * ymax_il1 - IL1) / tau_mid
    d/dt(inputIL1) <- (w_inputIL1 * ymax_input_il1 - inputIL1) / tau_mid
    d/dt(IL1RI) <- (tgt_IL1RI * ymax_il1ri - IL1RI) / tau_fast
    d/dt(TNFa) <- (tgt_TNFa * ymax_tnfa - TNFa) / tau_mid
    d/dt(inputTNFa) <- (w_inputTNFa * ymax_input_tnfa - inputTNFa) / tau_mid
    d/dt(TNFaR) <- (tgt_TNFaR * ymax_tnfar - TNFaR) / tau_fast
    d/dt(NFKB) <- (tgt_NFKB * ymax_nfkb - NFKB) / tau_fast
    d/dt(PI3K) <- (tgt_PI3K * ymax_pi3k - PI3K) / tau_fast
    d/dt(Akt) <- (tgt_Akt * ymax_akt - Akt) / tau_fast
    d/dt(p38) <- (tgt_p38 * ymax_p38 - p38) / tau_fast
    d/dt(TRAF) <- (tgt_TRAF * ymax_traf - TRAF) / tau_fast
    d/dt(ASK1) <- (tgt_ASK1 * ymax_ask1 - ASK1) / tau_fast
    d/dt(MKK3) <- (tgt_MKK3 * ymax_mkk3 - MKK3) / tau_fast
    d/dt(PP1) <- (tgt_PP1 * ymax_pp1 - PP1) / tau_fast
    d/dt(JNK) <- (tgt_JNK * ymax_jnk - JNK) / tau_fast
    d/dt(abl) <- (tgt_abl * ymax_abl - abl) / tau_fast
    d/dt(Rac1) <- (tgt_Rac1 * ymax_rac1 - Rac1) / tau_fast
    d/dt(MEKK1) <- (tgt_MEKK1 * ymax_mekk1 - MEKK1) / tau_fast
    d/dt(MKK4) <- (tgt_MKK4 * ymax_mkk4 - MKK4) / tau_fast
    d/dt(ERK) <- (tgt_ERK * ymax_erk - ERK) / tau_fast
    d/dt(Ras) <- (tgt_Ras * ymax_ras - Ras) / tau_fast
    d/dt(Raf) <- (tgt_Raf * ymax_raf - Raf) / tau_fast
    d/dt(MEK1) <- (tgt_MEK1 * ymax_mek1 - MEK1) / tau_fast
    d/dt(FAK) <- (tgt_FAK * ymax_fak - FAK) / tau_fast
    d/dt(epac) <- (tgt_epac * ymax_epac - epac) / tau_fast
    d/dt(Factin) <- (tgt_Factin * ymax_factin - Factin) / tau_mid
    d/dt(FA) <- (tgt_FA * ymax_fa - FA) / tau_mid
    d/dt(migration) <- (tgt_migration * ymax_migration - migration) / tau_slow
    d/dt(cmyc) <- (tgt_cmyc * ymax_cmyc - cmyc) / tau_fast
    d/dt(CTGF) <- (tgt_CTGF * ymax_ctgf - CTGF) / tau_fast
    d/dt(proliferation) <- (tgt_proliferation * ymax_proliferation - proliferation) / tau_slow
    d/dt(SRF) <- (tgt_SRF * ymax_srf - SRF) / tau_fast
    d/dt(EDAFN) <- (tgt_EDAFN * ymax_edafn - EDAFN) / tau_slow
    d/dt(aSMA) <- (tgt_aSMA * ymax_asma - aSMA) / tau_slow
    d/dt(AP1) <- (tgt_AP1 * ymax_ap1 - AP1) / tau_fast
    d/dt(TIMP1) <- (tgt_TIMP1 * ymax_timp1 - TIMP1) / tau_slow
    d/dt(TIMP2) <- (tgt_TIMP2 * ymax_timp2 - TIMP2) / tau_slow
    d/dt(PAI1) <- (tgt_PAI1 * ymax_pai1 - PAI1) / tau_slow
    d/dt(proMMP14) <- (tgt_proMMP14 * ymax_pro_mmp14 - proMMP14) / tau_mid
    d/dt(proMMP1) <- (tgt_proMMP1 * ymax_pro_mmp1 - proMMP1) / tau_mid
    d/dt(proMMP2) <- (tgt_proMMP2 * ymax_pro_mmp2 - proMMP2) / tau_mid
    d/dt(proMMP9) <- (tgt_proMMP9 * ymax_pro_mmp9 - proMMP9) / tau_mid
    d/dt(MMP1) <- (tgt_MMP1 * ymax_mmp1 - MMP1) / tau_slow
    d/dt(MMP2) <- (tgt_MMP2 * ymax_mmp2 - MMP2) / tau_slow
    d/dt(MMP9) <- (tgt_MMP9 * ymax_mmp9 - MMP9) / tau_slow
    d/dt(MMP14) <- (tgt_MMP14 * ymax_mmp14 - MMP14) / tau_slow
    d/dt(periostin) <- (tgt_periostin * ymax_periostin - periostin) / tau_slow
    d/dt(CImRNA) <- (tgt_CImRNA * ymax_cimrna - CImRNA) / tau_mid
    d/dt(CIIImRNA) <- (tgt_CIIImRNA * ymax_ciiimrna - CIIImRNA) / tau_mid
    d/dt(CI) <- (tgt_CI * ymax_ci - CI) / tau_slow
    d/dt(CIII) <- (tgt_CIII * ymax_ciii - CIII) / tau_slow
    d/dt(LOX) <- (tgt_LOX * ymax_lox - LOX) / tau_slow
    d/dt(xlinkFibers) <- (tgt_xlinkFibers * ymax_xlink_fibers - xlinkFibers) / tau_slow
    d/dt(contraction) <- (tgt_contraction * ymax_contraction - contraction) / tau_mid

    # Initial conditions: y0617.mat, the state vector the authors start
    # every simulation from (all input weights 0.1, mechanical 0.725).
    AngII(0) <- 0.0415099871778801
    inputAngII(0) <-              0.1
    AngIImRNA(0) <- 5.26996414757339e-05
    AT1R(0) <- 0.0121366732144828
    AGT(0) <- 0.104176071425785
    ACE(0) <- 0.00794285863352271
    NOX(0) <- 0.0100963676950137
    ROS(0) <- 0.0096021792073154
    ET1(0) <- 0.0804907155159163
    inputET1(0) <-              0.1
    ET1mRNA(0) <- 0.0985489199145715
    ETAR(0) <- 0.0306468082960487
    DAG(0) <- 0.0100916794232893
    PKC(0) <- 0.00167624387767322
    TRPC(0) <- 0.00167624387767322
    NE(0) <- 0.0415089614558418
    inputNE(0) <-              0.1
    BAR(0) <- 0.0121362535735188
    Forskolin(0) <- 0.0415089614558418
    inputForskolin(0) <-              0.1
    AC(0) <- 0.0142852006679514
    cAMP(0) <- 0.00272710011168751
    PKA(0) <- 0.000268464713427545
    CREB(0) <- 1.0455686831287e-05
    CBP(0) <- 0.999999999866757
    TGFB(0) <- 0.0805151438572723
    inputTGFB(0) <-              0.1
    TGFB1R(0) <- 0.030659768064771
    smad3(0) <- 0.0079415753478994
    smad7(0) <- 0.00184104128808918
    TGFBmRNA(0) <- 0.0985489199145715
    BAMBI(0) <- 6.65516004671962e-05
    PDGF(0) <- 0.0415089614558418
    inputPDGF(0) <-              0.1
    PDGFR(0) <- 0.0121362535735188
    NP(0) <- 0.0415089614558418
    inputNP(0) <-              0.1
    NPRA(0) <- 0.0121362535735188
    cGMP(0) <- 0.00217064596128914
    PKG(0) <- 0.000195043574801979
    mechanical(0) <- 0.64749103260943
    inputMechanical(0) <-            0.725
    B1int(0) <- 0.554972908004267
    Rho(0) <- 0.449259104049986
    ROCK(0) <- 0.335851698675722
    Ca(0) <- 0.000136003171951074
    calcineurin(0) <- 4.00504203115142e-06
    NFAT(0) <- 3.01792502158945e-08
    IL6(0) <- 0.121303101764332
    inputIL6(0) <-              0.1
    IL6mRNA(0) <- 0.164603219624501
    gp130(0) <- 0.0543654084644549
    STAT(0) <- 0.0177029930506885
    IL1(0) <- 0.0415089614558418
    inputIL1(0) <-              0.1
    IL1RI(0) <- 0.0121362535735188
    TNFa(0) <- 0.0415089614558418
    inputTNFa(0) <-              0.1
    TNFaR(0) <- 0.0121362535735188
    NFKB(0) <- 0.15022193632719
    PI3K(0) <- 0.139030937721147
    Akt(0) <- 0.065761416847797
    p38(0) <- 0.224400393646965
    TRAF(0) <- 0.0100962634607979
    ASK1(0) <- 0.00384431486119066
    MKK3(0) <- 0.000434407153419199
    PP1(0) <- 0.128222066182402
    JNK(0) <- 0.292967738668887
    abl(0) <- 0.00217064596128914
    Rac1(0) <- 0.449366522523122
    MEKK1(0) <- 0.421196830405647
    MKK4(0) <- 0.307519889489124
    ERK(0) <- 0.000113963336636201
    Ras(0) <- 0.00217075103005123
    Raf(0) <- 0.000195056792105112
    MEK1(0) <- 0.00147868023333598
    FAK(0) <- 0.224562265915187
    epac(0) <- 0.000268464713427545
    Factin(0) <- 0.224564179140482
    FA(0) <- 0.0576637457709907
    migration(0) <- 0.000663578102389013
    cmyc(0) <- 0.185825776807138
    CTGF(0) <- 3.77228106513261e-09
    proliferation(0) <- 0.187494716961746
    SRF(0) <- 0.128353064273706
    EDAFN(0) <- 0.0743863541008391
    aSMA(0) <- 0.0599568914998887
    AP1(0) <- 0.185828339401926
    TIMP1(0) <- 0.0985489199145715
    TIMP2(0) <- 0.0985489199145715
    PAI1(0) <- 0.00119877510671825
    proMMP14(0) <- 0.164598531970409
    proMMP1(0) <- 0.164409861861369
    proMMP2(0) <- 0.101863356832073
    proMMP9(0) <- 0.0108763300536468
    MMP1(0) <- 0.0797362516137473
    MMP2(0) <- 0.00267945376691668
    MMP9(0) <- 0.00356931542103892
    MMP14(0) <- 0.0832496855762293
    periostin(0) <- 0.0011988861474935
    CImRNA(0) <- 0.0599568691051131
    CIIImRNA(0) <- 0.0599568691051131
    CI(0) <- 0.0395823805394202
    CIII(0) <- 0.0395823805394202
    LOX(0) <- 0.0231057698651374
    xlinkFibers(0) <- 6.07047574692739e-05
    contraction(0) <- 0.0391332917031828

    # Tissue-level collagen area fraction (MISimODE.m / nlincoll.m), in days
    # post-MI; the solver time t is in hours, hence the division by 24.
    tday <- tpost / 24
    colmRNA <- CImRNA + CIIImRNA
    kgt <- (1 - kgt_floor) * (colmRNA - cmrna_min) / (cmrna_peak - cmrna_min) + kgt_floor
    fibro <- fibro_base
    if (tday > fibro_start) fibro <- fibro_base + (1 - fibro_base) * (tday - fibro_start) / (fibro_end - fibro_start)
    if (tday >= fibro_end) fibro <- 1
    tpd <- log(kd2_mmp / kd3_mmp) / (kd2_mmp - kd3_mmp)
    kd1_mmp <- (1 - kd0_mmp) / (exp(-kd3_mmp * tpd) - exp(-kd2_mmp * tpd))
    kdtStart <- kd0_mmp + kd1_mmp * (exp(-kd3_mmp * kdt_start) - exp(-kd2_mmp * kdt_start))
    kdt <- kd0_mmp
    if (tday > kdt_flat) kdt <- kd0_mmp + (tday - kdt_flat) * (kdtStart - kd0_mmp) / (kdt_start - kdt_flat)
    if (tday >= kdt_start) kdt <- kd0_mmp + kd1_mmp * (exp(-kd3_mmp * tday) - exp(-kd2_mmp * tday))
    d/dt(collagenAF) <- (kgen_col * kgt * fibro - kdeg_col * kdt * collagenAF) / 24
    collagenAF(0) <- col_af0
    collagenAreaFraction <- min(collagenAF, col_af_cap)
  })
}
