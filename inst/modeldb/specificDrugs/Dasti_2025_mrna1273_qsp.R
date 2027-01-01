Dasti_2025_mrna1273_qsp <- function() {
  description <- paste(
    "QSP (multiscale mRNA-vaccine immune response, tissue layer). Dasti 2025",
    "model of the humoral response to the Moderna mRNA-1273 COVID-19",
    "mRNA vaccine in adults. Three physiological",
    "compartments (intramuscular injection site, draining lymph node, blood)",
    "track LNP-encapsulated mRNA uptake and degradation, four antigen-",
    "presenting-cell populations (neutrophils, monocytes, myeloid and",
    "plasmacytoid dendritic cells) with a reversible low/medium/high",
    "MHC-II-antigen exposure chain on each dendritic-cell population, naive /",
    "activated / memory / functional helper T cells, and 17 B-cell affinity",
    "subclones spanning a 2-fold Ka ladder that each activate, enter the",
    "germinal centre, and differentiate into memory B cells and short- and",
    "long-lived plasma cells. Plasma cells migrate to blood and secrete",
    "anti-RBD IgG, the single observable. 220 ODEs. The dose-dependent",
    "saturable mRNA-degradation term reproduces the non-linear dose /",
    "immunogenicity relationship. Deterministic mechanism model: the authors",
    "quantified uncertainty by Fisher-information sampling of the parameter",
    "covariance rather than by fitting IIV, so no etas are encoded and the",
    "residual SD is fixed at 0. The molecular layer that supplies the",
    "dendritic-cell transition rates is a separate model file",
    "(Dasti_2025_bnt162b2_molecular_qsp).",
    sep = " "
  )
  reference <- paste(
    "Dasti L, Giampiccolo S, Pettina E, Fiandaca G, Zangani N, Leonardelli L,",
    "De Lima Hedayioglu F, Campanile E, Marchetti L. A Multiscale Quantitative",
    "Systems Pharmacology Model for the Development and Optimization of mRNA",
    "Vaccines. CPT Pharmacometrics Syst Pharmacol. 2025;14(7):1213-1224.",
    "doi:10.1002/psp4.70041.",
    "Tissue-layer state variables from Supporting Information Table S1,",
    "initial values from Table S2, parameters from Table S3 and the mRNA-1273 estimates from Table S9,",
    "equations from Supporting Information Section S1.4 (equations 1-66).",
    "Full-precision parameter values and the resolution of three Supporting",
    "Information typographical errors were taken from the authors' published",
    "MATLAB implementation at https://github.com/cosbi-research/QSPmRNAVaccines",
    "(Figure_reproduction/Figure 7/{model_equations,Parameters,simulation}.m);",
    "see the vignette Errata section.",
    sep = " "
  )
  vignette <- "Dasti_2025_mrna_vaccines"
  units <- list(
    time = "day",
    dosing = "pmol (LNP-encapsulated mRNA at the injection site)",
    concentration = "ng/mL (total anti-RBD IgG in serum)"
  )
  # The vaccine dose is given into the mRNA state, not depot/central.
  dosing <- "mRNA"
  # Every state is a paper-mechanistic immunological species; the j=1..17
  # suffixes index the B-cell affinity subclones of SI Table S1, not
  # arbitrary numbering.
  paper_specific_compartments <- c(
    "mRNA",
    "NP_IS",
    "NPL_IS",
    "NPAg_IS",
    "MN_IS",
    "MNL_IS",
    "MNAg_IS",
    "mDC_IS",
    "mDCL_IS",
    "mDCAgLon_IS",
    "mDCAgMon_IS",
    "mDCAgH_IS",
    "mDCAgMoff_IS",
    "mDCAgLoff_IS",
    "mDCoff_IS",
    "pDC_IS",
    "pDCL_IS",
    "pDCAgLon_IS",
    "pDCAgMon_IS",
    "pDCAgH_IS",
    "pDCAgMoff_IS",
    "pDCAgLoff_IS",
    "pDCoff_IS",
    "NPL_LN",
    "NPAg_LN",
    "MNL_LN",
    "MNAg_LN",
    "mDCL_LN",
    "mDCAgLon_LN",
    "mDCAgMon_LN",
    "mDCAgH_LN",
    "mDCAgMoff_LN",
    "mDCAgLoff_LN",
    "mDC_LN",
    "pDCL_LN",
    "pDCAgLon_LN",
    "pDCAgMon_LN",
    "pDCAgH_LN",
    "pDCAgMoff_LN",
    "pDCAgLoff_LN",
    "pDC_LN",
    "NT",
    "AT_N",
    "MT",
    "AT_M",
    "FT",
    "NB1",
    "NB2",
    "NB3",
    "NB4",
    "NB5",
    "NB6",
    "NB7",
    "NB8",
    "NB9",
    "NB10",
    "NB11",
    "NB12",
    "NB13",
    "NB14",
    "NB15",
    "NB16",
    "NB17",
    "ABN1",
    "ABN2",
    "ABN3",
    "ABN4",
    "ABN5",
    "ABN6",
    "ABN7",
    "ABN8",
    "ABN9",
    "ABN10",
    "ABN11",
    "ABN12",
    "ABN13",
    "ABN14",
    "ABN15",
    "ABN16",
    "ABN17",
    "GCB1",
    "GCB2",
    "GCB3",
    "GCB4",
    "GCB5",
    "GCB6",
    "GCB7",
    "GCB8",
    "GCB9",
    "GCB10",
    "GCB11",
    "GCB12",
    "GCB13",
    "GCB14",
    "GCB15",
    "GCB16",
    "GCB17",
    "MB1",
    "MB2",
    "MB3",
    "MB4",
    "MB5",
    "MB6",
    "MB7",
    "MB8",
    "MB9",
    "MB10",
    "MB11",
    "MB12",
    "MB13",
    "MB14",
    "MB15",
    "MB16",
    "MB17",
    "ABM1",
    "ABM2",
    "ABM3",
    "ABM4",
    "ABM5",
    "ABM6",
    "ABM7",
    "ABM8",
    "ABM9",
    "ABM10",
    "ABM11",
    "ABM12",
    "ABM13",
    "ABM14",
    "ABM15",
    "ABM16",
    "ABM17",
    "SP1",
    "SP2",
    "SP3",
    "SP4",
    "SP5",
    "SP6",
    "SP7",
    "SP8",
    "SP9",
    "SP10",
    "SP11",
    "SP12",
    "SP13",
    "SP14",
    "SP15",
    "SP16",
    "SP17",
    "LP1",
    "LP2",
    "LP3",
    "LP4",
    "LP5",
    "LP6",
    "LP7",
    "LP8",
    "LP9",
    "LP10",
    "LP11",
    "LP12",
    "LP13",
    "LP14",
    "LP15",
    "LP16",
    "LP17",
    "NP_BL",
    "MN_BL",
    "mDC_BL",
    "pDC_BL",
    "SPBL1",
    "SPBL2",
    "SPBL3",
    "SPBL4",
    "SPBL5",
    "SPBL6",
    "SPBL7",
    "SPBL8",
    "SPBL9",
    "SPBL10",
    "SPBL11",
    "SPBL12",
    "SPBL13",
    "SPBL14",
    "SPBL15",
    "SPBL16",
    "SPBL17",
    "LPBL1",
    "LPBL2",
    "LPBL3",
    "LPBL4",
    "LPBL5",
    "LPBL6",
    "LPBL7",
    "LPBL8",
    "LPBL9",
    "LPBL10",
    "LPBL11",
    "LPBL12",
    "LPBL13",
    "LPBL14",
    "LPBL15",
    "LPBL16",
    "LPBL17",
    "Ab1",
    "Ab2",
    "Ab3",
    "Ab4",
    "Ab5",
    "Ab6",
    "Ab7",
    "Ab8",
    "Ab9",
    "Ab10",
    "Ab11",
    "Ab12",
    "Ab13",
    "Ab14",
    "Ab15",
    "Ab16",
    "Ab17"
  )
  paper_specific_parameters <- c(
    "f_differentiation_bcell_memory",
    "f_differentiation_plasma_short_lived",
    "width_switch_mrna",
    "weight_maturation_high",
    "weight_maturation_low",
    "weight_maturation_medium",
    "kdmrna",
    "kmrna",
    "sfmrna",
    "mrnamax",
    "exp_ag",
    "kdt_np",
    "krc_np",
    "kexp_np",
    "kis2lnnplnp",
    "kis2lnnpag",
    "kis2blnp",
    "np0is",
    "np0bl",
    "kdt_mn",
    "krc_mn",
    "kexp_mn",
    "kis2lnmnlnp",
    "kis2lnmnag",
    "kis2blmn",
    "mn0is",
    "mn0bl",
    "kdt_imdc",
    "kdt_mdc",
    "krc_mdc",
    "kexp_mdc",
    "kis2lnmdclnp",
    "kis2lnmdcag",
    "kis2blmdc",
    "mdc0is",
    "mdc0bl",
    "kdt_ipdc",
    "kdt_pdc",
    "krc_pdc",
    "kexp_pdc",
    "kis2lnpdclnp",
    "kis2lnpdcag",
    "kis2blpdc",
    "pdc0is",
    "pdc0bl",
    "katr_hmdc",
    "katr_mmdc",
    "katr_lmdc",
    "katr_hpdc",
    "katr_mpdc",
    "katr_lpdc",
    "nmax_mhcmdc",
    "nmax_mhcpdc",
    "kdt_nt",
    "kdt_at",
    "kdt_mt",
    "kdt_ft",
    "f_tcell_memory",
    "kprol_at",
    "kamid",
    "kdt_ab",
    "kdt_nb",
    "kdt_mb",
    "kprol_abn",
    "kprol_abm",
    "kln2blpc",
    "kdt_sp",
    "kdt_lp",
    "delayb",
    "nb0_1",
    "nb0_2",
    "nb0_3",
    "nb0_4",
    "nb0_5",
    "nb0_6",
    "nb0_7",
    "nb0_8",
    "nb0_9",
    "nb0_10",
    "nb0_11",
    "nb0_12",
    "nb0_13",
    "nb0_14",
    "nb0_15",
    "nb0_16",
    "nb0_17",
    "n_bcr_per_bcell"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Descriptions transcribed from SI Table S1;
  # verified = TRUE means checked against that table. Sub-anatomical sites
  # (injection-site muscle, lymph node, blood) are mapped onto the
  # controlled specimen vocabulary; the analyte text carries the detail.
  compartmentData <- list(
    mRNA = list(
      analyte = "LNP-encapsulated mRNA product at the intramuscular injection site",
      units = "pmol",
      specimen = "administration site",
      verified = TRUE
    ),
    NP_IS = list(
      analyte = "resident naive neutrophils at the injection site",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    NPL_IS = list(
      analyte = "neutrophils that internalized the LNPs",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    NPAg_IS = list(
      analyte = "neutrophils expressing the antigen protein",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    MN_IS = list(
      analyte = "resident naive monocytes at the injection site",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    MNL_IS = list(
      analyte = "monocytes that internalized the LNPs",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    MNAg_IS = list(
      analyte = "monocytes expressing the antigen protein",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    mDC_IS = list(
      analyte = "resident naive myeloid dendritic cells at the injection site",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    mDCL_IS = list(
      analyte = "myeloid dendritic cells that internalized the LNPs",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    mDCAgLon_IS = list(
      analyte = "myeloid dendritic cells with low antigen expression (binding phase)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    mDCAgMon_IS = list(
      analyte = "myeloid dendritic cells with medium antigen expression (binding phase)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    mDCAgH_IS = list(
      analyte = "myeloid dendritic cells with high antigen expression",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    mDCAgMoff_IS = list(
      analyte = "myeloid dendritic cells with medium antigen expression (unbinding phase)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    mDCAgLoff_IS = list(
      analyte = "myeloid dendritic cells with low antigen expression (unbinding phase)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    mDCoff_IS = list(
      analyte = "mature myeloid dendritic cells with no antigen expression (unbinding-phase endpoint)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    pDC_IS = list(
      analyte = "resident naive plasmacytoid dendritic cells at the injection site",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    pDCL_IS = list(
      analyte = "plasmacytoid dendritic cells that internalized the LNPs",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    pDCAgLon_IS = list(
      analyte = "plasmacytoid dendritic cells with low antigen expression (binding phase)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    pDCAgMon_IS = list(
      analyte = "plasmacytoid dendritic cells with medium antigen expression (binding phase)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    pDCAgH_IS = list(
      analyte = "plasmacytoid dendritic cells with high antigen expression",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    pDCAgMoff_IS = list(
      analyte = "plasmacytoid dendritic cells with medium antigen expression (unbinding phase)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    pDCAgLoff_IS = list(
      analyte = "plasmacytoid dendritic cells with low antigen expression (unbinding phase)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    pDCoff_IS = list(
      analyte = "mature plasmacytoid dendritic cells with no antigen expression (unbinding-phase endpoint)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    NPL_LN = list(
      analyte = "neutrophils that internalized the LNPs",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NPAg_LN = list(
      analyte = "neutrophils producing antigen protein from translated mRNA",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MNL_LN = list(
      analyte = "monocytes that internalized the LNPs",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MNAg_LN = list(
      analyte = "monocytes producing antigen protein from translated mRNA",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    mDCL_LN = list(
      analyte = "myeloid dendritic cells that internalized the LNPs",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    mDCAgLon_LN = list(
      analyte = "myeloid dendritic cells with low antigen expression (binding phase)",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    mDCAgMon_LN = list(
      analyte = "myeloid dendritic cells with medium antigen expression (binding phase)",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    mDCAgH_LN = list(
      analyte = "myeloid dendritic cells with high antigen expression",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    mDCAgMoff_LN = list(
      analyte = "myeloid dendritic cells with medium antigen expression (unbinding phase)",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    mDCAgLoff_LN = list(
      analyte = "myeloid dendritic cells with low antigen expression (unbinding phase)",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    mDC_LN = list(
      analyte = "mature myeloid dendritic cells with no antigen expression (unbinding-phase endpoint)",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    pDCL_LN = list(
      analyte = "plasmacytoid dendritic cells that internalized the LNPs",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    pDCAgLon_LN = list(
      analyte = "plasmacytoid dendritic cells with low antigen expression (binding phase)",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    pDCAgMon_LN = list(
      analyte = "plasmacytoid dendritic cells with medium antigen expression (binding phase)",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    pDCAgH_LN = list(
      analyte = "plasmacytoid dendritic cells with high antigen expression",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    pDCAgMoff_LN = list(
      analyte = "plasmacytoid dendritic cells with medium antigen expression (unbinding phase)",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    pDCAgLoff_LN = list(
      analyte = "plasmacytoid dendritic cells with low antigen expression (unbinding phase)",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    pDC_LN = list(
      analyte = "mature plasmacytoid dendritic cells with no antigen expression (unbinding-phase endpoint)",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NT = list(analyte = "naive T-helper cells", units = "cells", specimen = "lymph", verified = TRUE),
    AT_N = list(
      analyte = "activated T-helper cells derived from naive T cells",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MT = list(analyte = "memory T cells", units = "cells", specimen = "lymph", verified = TRUE),
    AT_M = list(
      analyte = "activated T-helper cells derived from memory T cells",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    FT = list(analyte = "functional T cells", units = "cells", specimen = "lymph", verified = TRUE),
    NB1 = list(
      analyte = "naive B cells, affinity subclone 1 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB2 = list(
      analyte = "naive B cells, affinity subclone 2 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB3 = list(
      analyte = "naive B cells, affinity subclone 3 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB4 = list(
      analyte = "naive B cells, affinity subclone 4 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB5 = list(
      analyte = "naive B cells, affinity subclone 5 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB6 = list(
      analyte = "naive B cells, affinity subclone 6 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB7 = list(
      analyte = "naive B cells, affinity subclone 7 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB8 = list(
      analyte = "naive B cells, affinity subclone 8 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB9 = list(
      analyte = "naive B cells, affinity subclone 9 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB10 = list(
      analyte = "naive B cells, affinity subclone 10 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB11 = list(
      analyte = "naive B cells, affinity subclone 11 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB12 = list(
      analyte = "naive B cells, affinity subclone 12 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB13 = list(
      analyte = "naive B cells, affinity subclone 13 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB14 = list(
      analyte = "naive B cells, affinity subclone 14 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB15 = list(
      analyte = "naive B cells, affinity subclone 15 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB16 = list(
      analyte = "naive B cells, affinity subclone 16 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NB17 = list(
      analyte = "naive B cells, affinity subclone 17 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN1 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 1 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN2 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 2 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN3 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 3 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN4 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 4 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN5 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 5 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN6 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 6 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN7 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 7 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN8 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 8 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN9 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 9 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN10 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 10 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN11 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 11 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN12 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 12 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN13 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 13 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN14 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 14 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN15 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 15 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN16 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 16 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABN17 = list(
      analyte = "activated B cells derived from naive B cells (SI Table S1 ANB), affinity subclone 17 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB1 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 1 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB2 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 2 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB3 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 3 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB4 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 4 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB5 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 5 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB6 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 6 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB7 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 7 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB8 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 8 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB9 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 9 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB10 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 10 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB11 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 11 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB12 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 12 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB13 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 13 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB14 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 14 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB15 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 15 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB16 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 16 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    GCB17 = list(
      analyte = "activated B cells that entered the germinal centre, affinity subclone 17 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB1 = list(
      analyte = "memory B cells, affinity subclone 1 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB2 = list(
      analyte = "memory B cells, affinity subclone 2 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB3 = list(
      analyte = "memory B cells, affinity subclone 3 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB4 = list(
      analyte = "memory B cells, affinity subclone 4 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB5 = list(
      analyte = "memory B cells, affinity subclone 5 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB6 = list(
      analyte = "memory B cells, affinity subclone 6 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB7 = list(
      analyte = "memory B cells, affinity subclone 7 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB8 = list(
      analyte = "memory B cells, affinity subclone 8 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB9 = list(
      analyte = "memory B cells, affinity subclone 9 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB10 = list(
      analyte = "memory B cells, affinity subclone 10 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB11 = list(
      analyte = "memory B cells, affinity subclone 11 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB12 = list(
      analyte = "memory B cells, affinity subclone 12 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB13 = list(
      analyte = "memory B cells, affinity subclone 13 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB14 = list(
      analyte = "memory B cells, affinity subclone 14 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB15 = list(
      analyte = "memory B cells, affinity subclone 15 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB16 = list(
      analyte = "memory B cells, affinity subclone 16 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    MB17 = list(
      analyte = "memory B cells, affinity subclone 17 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM1 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 1 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM2 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 2 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM3 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 3 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM4 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 4 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM5 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 5 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM6 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 6 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM7 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 7 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM8 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 8 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM9 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 9 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM10 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 10 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM11 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 11 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM12 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 12 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM13 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 13 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM14 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 14 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM15 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 15 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM16 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 16 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    ABM17 = list(
      analyte = "activated B cells derived from memory B cells (SI Table S1 AMB), affinity subclone 17 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP1 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 1 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP2 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 2 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP3 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 3 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP4 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 4 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP5 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 5 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP6 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 6 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP7 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 7 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP8 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 8 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP9 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 9 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP10 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 10 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP11 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 11 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP12 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 12 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP13 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 13 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP14 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 14 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP15 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 15 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP16 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 16 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    SP17 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 17 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP1 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 1 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP2 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 2 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP3 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 3 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP4 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 4 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP5 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 5 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP6 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 6 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP7 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 7 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP8 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 8 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP9 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 9 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP10 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 10 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP11 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 11 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP12 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 12 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP13 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 13 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP14 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 14 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP15 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 15 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP16 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 16 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    LP17 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 17 of 17",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    NP_BL = list(analyte = "naive neutrophils", units = "cells", specimen = "blood cell", verified = TRUE),
    MN_BL = list(analyte = "naive monocytes", units = "cells", specimen = "blood cell", verified = TRUE),
    mDC_BL = list(analyte = "naive myeloid dendritic cells", units = "cells", specimen = "blood cell", verified = TRUE),
    pDC_BL = list(
      analyte = "naive plasmacytoid dendritic cells",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL1 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 1 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL2 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 2 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL3 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 3 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL4 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 4 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL5 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 5 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL6 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 6 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL7 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 7 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL8 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 8 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL9 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 9 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL10 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 10 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL11 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 11 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL12 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 12 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL13 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 13 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL14 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 14 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL15 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 15 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL16 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 16 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    SPBL17 = list(
      analyte = "short-lived antibody-secreting plasma cells, affinity subclone 17 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL1 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 1 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL2 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 2 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL3 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 3 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL4 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 4 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL5 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 5 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL6 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 6 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL7 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 7 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL8 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 8 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL9 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 9 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL10 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 10 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL11 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 11 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL12 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 12 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL13 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 13 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL14 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 14 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL15 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 15 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL16 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 16 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    LPBL17 = list(
      analyte = "long-lived antibody-secreting plasma cells, affinity subclone 17 of 17",
      units = "cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    Ab1 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 1 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab2 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 2 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab3 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 3 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab4 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 4 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab5 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 5 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab6 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 6 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab7 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 7 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab8 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 8 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab9 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 9 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab10 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 10 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab11 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 11 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab12 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 12 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab13 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 13 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab14 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 14 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab15 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 15 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab16 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 16 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    ),
    Ab17 = list(
      analyte = "anti-spike (anti-RBD) IgG antibody in blood, affinity subclone 17 of 17",
      units = "pmol",
      specimen = "serum",
      verified = TRUE
    )
  )
  covariateData <- list()
  population <- list(
    species = "human",
    disease_state = "healthy adults receiving prophylactic COVID-19 mRNA vaccination",
    age_range = "adults (not age-stratified)",
    vaccine = "Moderna mRNA-1273",
    dose_range = "25, 50 and 100 ug mRNA per injection, two doses 28 days apart",
    n_subjects = NA_integer_,
    notes = paste(
      "Calibrated on 100 ug mRNA-1273 anti-RBD IgG data from Keshavarz 2022",
      "and validated against the 25 ug and 50 ug dose levels of the phase 1",
      "(Jochum 2022) and phase 2 (Kirste 2023) trials. mRNA-1273 encodes the",
      "same spike antigen as BNT162b2, so the published implementation reuses",
      "the BNT162b2 mRNA molecular weight when converting the mass dose to",
      "pmol. Sample sizes of the source studies are listed in SI Table S8.",
      sep = " "
    )
  )

  ini({
    kdmrna       <- fixed(log(2) / (10 / 24)); label("mRNA degradation rate; from the 10-h mRNA half-life (1/day)") # Table S3 general parameters (1.6636/day); ref 3
    v_lnode          <- fixed(5e-4); label("Draining lymph node volume (L)") # Table S3 general parameters; ref 5
    v_blood          <- fixed(5); label("Blood volume (L)") # Table S2 blood initial values (all four are per-5-L); Table S3 prints 5.5 L -- see vignette Errata
    avogadro         <- fixed(6.022e23); label("Avogadro constant (molecules/mol)") # Table S3 general parameters; ref 7
    kdeg         <- fixed(0.118692187); label("LNP/mRNA degradation rate by muscle uptake (1/day)") # Table S3 (0.1186); fitted on Liang 2017 data
    kmrna        <- fixed(0.2072438573); label("mRNA amount giving 50% naive-APC recruitment rate (pmol)") # Table S3 (0.2072); fitted on Liang 2017 data
    sfmrna       <- fixed(2958.763891); label("Scaling factor for the mRNA uptake rate (1/pmol)") # Table S3 (2.9587e+03); fitted on Liang 2017 data
    mrnamax      <- fixed(3.141600294); label("mRNA amount triggering the regulatory response at the injection site (pmol)") # Table S3 (3.1416); fitted on antibody data
    kdeg_mrna_regulatory         <- fixed(55.83299964); label("mRNA degradation rate from the regulatory mechanism (1/day)") # Table S3 (55.8330); fitted on antibody data
    width_switch_mrna       <- fixed(1); label("Slope of the regulatory (tanh) switch (pmol)") # Table S3; model assumption to adimensionalise the term
    exp_ag        <- fixed(337132.5865); label("Scaling factor for antigen quantity in the lymph node (unitless)") # Table S3 (3.3713e+05); fitted on antibody data, held constant across all three calibrations (SI Section S5)
    kdt_np        <- fixed(24 * log(2) / 7); label("Neutrophil death rate; 7-h half-life (1/day)") # Table S3 (2.3765/day); ref 4
    krc_np        <- fixed(0.00086040978); label("Neutrophil recruitment rate, mRNA-driven (1/day)") # Table S3 (8.6040e-04); fitted on Liang 2017 data
    kup_np        <- fixed(2.321695675e-06); label("Neutrophil LNP internalisation rate (1/day)") # Table S3 (2.3216e-06); fitted on Liang 2017 data
    kexp_np       <- fixed(0.1822345729); label("Neutrophil antigen expression rate (1/day)") # Table S3 (0.1822); fitted on Liang 2017 data
    kis2lnnplnp  <- fixed(0.02263828077); label("LNP-loaded neutrophil migration rate, injection site to lymph node (1/day)") # published code Parameters.m Liang_fit(8); Table S3 misprints this as 0.1822 (a duplicate of kexpNP) -- see vignette Errata
    kis2lnnpag   <- fixed(0.1112715793); label("Antigen-expressing neutrophil migration rate, injection site to lymph node (1/day)") # Table S3 (0.1112); fitted on Liang 2017 data
    kis2blnp     <- fixed(0.0004102812887); label("Naive neutrophil migration rate, injection site to blood (1/day)") # Table S3 (4.1028e-04); fitted on Liang 2017 data
    np0is        <- fixed(0); label("Initial naive neutrophils at the injection site (cells)") # Table S2 (0 cells); Liang 2017 first timepoint
    np0bl        <- fixed(1.595e10); label("Initial naive neutrophils in blood (cells)") # Table S2 (1.5950e+10 cells); ref 4
    kdt_mn        <- fixed(24 * log(2) / 24); label("Monocyte death rate; 24-h half-life (1/day)") # Table S3 (0.6931/day); ref 4
    krc_mn        <- fixed(0.003809771376); label("Monocyte recruitment rate, mRNA-driven (1/day)") # Table S3 (0.0038); fitted on Liang 2017 data
    kup_mn        <- fixed(4.059326032e-06); label("Monocyte LNP internalisation rate (1/day)") # Table S3 (4.0593e-06); fitted on Liang 2017 data
    kexp_mn       <- fixed(4.30403771); label("Monocyte antigen expression rate (1/day)") # Table S3 (4.3040); fitted on Liang 2017 data
    kis2lnmnlnp  <- fixed(0.5219812732); label("LNP-loaded monocyte migration rate, injection site to lymph node (1/day)") # Table S3 (0.5219); fitted on Liang 2017 data
    kis2lnmnag   <- fixed(0.0001194687646); label("Antigen-expressing monocyte migration rate, injection site to lymph node (1/day)") # Table S3 (1.1946e-04); fitted on Liang 2017 data
    kis2blmn     <- fixed(0.006083687683); label("Naive monocyte migration rate, injection site to blood (1/day)") # Table S3 (0.0060); fitted on Liang 2017 data
    mn0is        <- fixed(300); label("Initial naive monocytes at the injection site (cells)") # Table S2 (300 cells); Liang 2017 first timepoint
    mn0bl        <- fixed(1.88e9); label("Initial naive monocytes in blood (cells)") # Table S2 (1.8800e+09 cells); ref 5
    kdt_imdc      <- fixed(0.0924); label("Naive (immature) myeloid dendritic cell death rate (1/day)") # Table S3 (0.0924); ref 4
    kdt_mdc       <- fixed(1.140252427); label("Mature myeloid dendritic cell death rate (1/day)") # Table S3 (1.1402); fitted on Liang 2017 data
    krc_mdc       <- fixed(0.005220380831); label("Myeloid dendritic cell recruitment rate, mRNA-driven (1/day)") # Table S3 (0.0052); fitted on Liang 2017 data
    kup_mdc       <- fixed(5.085514757e-06); label("Myeloid dendritic cell LNP internalisation rate (1/day)") # Table S3 (5.0855e-06); fitted on Liang 2017 data
    kexp_mdc      <- fixed(4.9219018); label("Myeloid dendritic cell maturation rate, mDC_LNP to mDC_Ag_Lon (1/day)") # Table S3 (4.9219); fitted on Liang 2017 data
    kis2lnmdclnp <- fixed(0.1468493298); label("LNP-loaded myeloid dendritic cell migration rate, injection site to lymph node (1/day)") # Table S3 (0.1468); fitted on Liang 2017 data
    kis2lnmdcag  <- fixed(0.2351721546); label("Antigen-presenting myeloid dendritic cell migration rate, injection site to lymph node (1/day)") # Table S3 (0.2351); fitted on Liang 2017 data
    kis2blmdc    <- fixed(0.2449181227); label("Naive myeloid dendritic cell migration rate, injection site to blood (1/day)") # Table S3 (0.2449); fitted on Liang 2017 data
    mdc0is       <- fixed(1864.37); label("Initial naive myeloid dendritic cells at the injection site (cells)") # Table S2 (1.8644e+03 cells); Liang 2017 first timepoint
    mdc0bl       <- fixed(6.1925e7); label("Initial naive myeloid dendritic cells in blood (cells)") # Table S2 (6.1925e+07 cells); ref 5
    kdt_ipdc      <- fixed(0.0924); label("Naive (immature) plasmacytoid dendritic cell death rate (1/day)") # Table S3 (0.0924); ref 4
    kdt_pdc       <- fixed(1.350173307); label("Mature plasmacytoid dendritic cell death rate (1/day)") # Table S3 (1.3501); fitted on Liang 2017 data
    krc_pdc       <- fixed(0.0004999447019); label("Plasmacytoid dendritic cell recruitment rate, mRNA-driven (1/day)") # Table S3 (4.9994e-04); fitted on Liang 2017 data
    kup_pdc       <- fixed(4.430919993e-06); label("Plasmacytoid dendritic cell LNP internalisation rate (1/day)") # Table S3 (4.4309e-06); fitted on Liang 2017 data
    kexp_pdc      <- fixed(29.15987199); label("Plasmacytoid dendritic cell maturation rate, pDC_LNP to pDC_Ag_Lon (1/day)") # Table S3 (29.1598); fitted on Liang 2017 data
    kis2lnpdclnp <- fixed(27.07264527); label("LNP-loaded plasmacytoid dendritic cell migration rate, injection site to lymph node (1/day)") # Table S3 (27.0726); fitted on Liang 2017 data
    kis2lnpdcag  <- fixed(0.003917403408); label("Antigen-presenting plasmacytoid dendritic cell migration rate, injection site to lymph node (1/day)") # Table S3 (0.0039); fitted on Liang 2017 data
    kis2blpdc    <- fixed(0.1548673895); label("Naive plasmacytoid dendritic cell migration rate, injection site to blood (1/day)") # Table S3 (0.1548); fitted on Liang 2017 data
    pdc0is       <- fixed(0); label("Initial naive plasmacytoid dendritic cells at the injection site (cells)") # Table S2 (0 cells); Liang 2017 first timepoint
    pdc0bl       <- fixed(3.5e7); label("Initial naive plasmacytoid dendritic cells in blood (cells)") # Table S2 (3.5e+07 cells); ref 5
    weight_maturation_low           <- fixed(0.2); label("Low antigen-expression maturation weight (unitless)") # Table S3 (0.2); model assumption
    weight_maturation_medium           <- fixed(0.65); label("Medium antigen-expression maturation weight (unitless)") # Table S3 (0.65); model assumption
    weight_maturation_high           <- fixed(1); label("High antigen-expression maturation weight (unitless)") # Table S3 (1); model assumption
    ktr_mmdc      <- fixed(5.984386009847674); label("mDC transition rate, Ag_Lon to Ag_Mon (1/day)") # Table S3 (5.9867); derived from the molecular layer, SI Section S3 -- full precision from published code Parameters.m
    ktr_hmdc      <- fixed(4.023456291503178); label("mDC transition rate, Ag_Mon to Ag_H (1/day)") # Table S3 (4.0242); derived from the molecular layer, SI Section S3
    katr_hmdc     <- fixed(2.00114454171865); label("mDC transition rate, Ag_H to Ag_Moff (1/day)") # Table S3 (2.0006); derived from the molecular layer, SI Section S3
    katr_mmdc     <- fixed(1.18252548339979); label("mDC transition rate, Ag_Moff to Ag_Loff (1/day)") # Table S3 (1.1825); derived from the molecular layer, SI Section S3
    katr_lmdc     <- fixed(0.393936426260313); label("mDC transition rate, Ag_Loff to mDC_off (1/day)") # Table S3 (0.3939); derived from the molecular layer, SI Section S3
    ktr_mpdc      <- fixed(5.985073797735384); label("pDC transition rate, Ag_Lon to Ag_Mon (1/day)") # Table S3 (5.9887); derived from the molecular layer, SI Section S3
    ktr_hpdc      <- fixed(4.025034796217001); label("pDC transition rate, Ag_Mon to Ag_H (1/day)") # Table S3 (4.0250); derived from the molecular layer, SI Section S3
    katr_hpdc     <- fixed(2.000405122440113); label("pDC transition rate, Ag_H to Ag_Moff (1/day)") # Table S3 (2.0004); derived from the molecular layer, SI Section S3
    katr_mpdc     <- fixed(1.182561965521271); label("pDC transition rate, Ag_Moff to Ag_Loff (1/day)") # Table S3 (1.1824); derived from the molecular layer, SI Section S3
    katr_lpdc     <- fixed(0.393949613591618); label("pDC transition rate, Ag_Loff to pDC_off (1/day)") # Table S3 (0.3939); derived from the molecular layer, SI Section S3
    nmax_mhcmdc   <- fixed(12264.33347931808); label("Maximum MHC-II/antigen complexes on a mature mDC membrane (molecules)") # derived from the molecular layer, SI Section S3; value from published code Parameters.m
    nmax_mhcpdc   <- fixed(12264.33347931808); label("Maximum MHC-II/antigen complexes on a mature pDC membrane (molecules)") # derived from the molecular layer, SI Section S3; value from published code Parameters.m
    rbase_tcell_naive          <- fixed(1445); label("Initial naive helper T cells in the lymph node (cells)") # Table S2 (1445 cells); ref 3
    km_naive_t_cell_activation          <- fixed(400); label("MHC-II/peptide complexes for 50% naive T-cell activation; epitopes (complexes)") # Table S3 (400); ref 4
    km_memory_t_cell_activation          <- fixed(40); label("MHC-II/peptide complexes for 50% memory T-cell activation; epitopes (complexes)") # Table S3 (40); ref 4
    kdt_nt        <- fixed(0.0029); label("Naive helper T-cell death rate (1/day)") # Table S3 (0.0029); ref 4
    kdt_at        <- fixed(0.18); label("Activated helper T-cell death rate (1/day)") # Table S3 (0.18); ref 4
    kdt_mt        <- fixed(2.7397e-4); label("Memory helper T-cell death rate (1/day)") # Table S3 (2.7397e-04); ref 4
    kdt_ft        <- fixed(0.18); label("Functional helper T-cell death rate (1/day)") # Table S3 (0.1800); ref 4
    f_tcell_memory          <- fixed(0.5); label("Fraction of activated T cells differentiating into memory T cells (unitless)") # Table S3 (0.5); model assumption
    kact_nt       <- fixed(305.593943); label("Maximum naive helper T-cell activation rate (1/day)") # Table S9 (305.5939), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    kact_mt       <- fixed(637.5926644); label("Maximum memory helper T-cell activation rate (1/day)") # Table S9 (637.5927), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    kprol_at      <- fixed(6.239953041); label("Maximum activated helper T-cell proliferation rate (1/day)") # Table S9 (6.2400), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    n_bcr_per_bcell          <- fixed(75000); label("B-cell receptors per B cell (receptors/cell)") # Table S3 (75000); ref 4
    kamid        <- fixed(1e-6); label("Ag/BCR association constant of the middle affinity subclone j=9; subclone j uses KaMid*2^(j-9) (1/pM)") # Table S3 (Ka,i from 3.9063e-09 to 2.56e-04 1/pM over the 17 subclones); ref 4
    ec50_bcr_occupied           <- fixed(1); label("Occupied BCRs for 50% naive B-cell activation (unitless)") # Table S3 (1); ref 4
    kact_nb       <- fixed(2.48); label("Maximum naive B-cell activation rate (1/day)") # Table S3 (2.48); ref 13
    kdt_ab        <- fixed(0.2518); label("Activated B-cell death rate (1/day)") # Table S3 (0.2518); ref 4
    kdt_nb        <- fixed(0.029); label("Naive B-cell death rate (1/day)") # Table S3 (0.029; the row is mislabelled k_dt^MB -- the description reads 'naive B-cells'); refs 13-15
    kdt_mb        <- fixed(7.8278e-5); label("Memory B-cell death rate (1/day)") # Table S3 (7.8278e-05); ref 4
    f_differentiation_bcell_memory           <- fixed(0.5); label("Fraction of activated B cells differentiating into memory B cells (unitless)") # Table S3 (0.5); ref 4
    f_differentiation_plasma_short_lived           <- fixed(0.4); label("Fraction of activated B cells differentiating into short-lived plasma cells (unitless)") # Table S3 (0.4); ref 4
    popmax_bcell_naive_per_tcell          <- fixed(96.66083585); label("Carrying capacity of 1 functional T cell for naive B-cell activation (unitless)") # Table S9 (96.6608), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    kact_mb       <- fixed(14.25252128); label("Maximum memory B-cell activation rate (1/day)") # Table S9 (14.2525), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    kprol_abn     <- fixed(9.78725703); label("Maximum proliferation rate of activated B cells derived from naive B cells (1/day)") # Table S9 (9.7873), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    kprol_abm     <- fixed(2.911196668); label("Maximum proliferation rate of activated B cells derived from memory B cells (1/day)") # Table S9 (2.9112), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    kln2blpc     <- fixed(23.88807008); label("Plasma-cell migration rate, lymph node to blood (1/day)") # Table S9 (23.8881), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    kdt_sp        <- fixed(0.06506866486); label("Short-lived plasma-cell death rate (1/day)") # Table S9 (0.0651), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    kdt_lp        <- fixed(0.006996046844); label("Long-lived plasma-cell death rate (1/day)") # Table S9 (0.0070), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    delayb       <- fixed(0.0008119979953); label("Activated B-cell migration rate into the germinal centre (1/day)") # Table S9 (8.1200e-04), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    nb0_1        <- fixed(8.653744563715161); label("Initial naive B cells, affinity subclone 1 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_2        <- fixed(24.845573920059596); label("Initial naive B cells, affinity subclone 2 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_3        <- fixed(61.97568463471193); label("Initial naive B cells, affinity subclone 3 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_4        <- fixed(134.31390362766157); label("Initial naive B cells, affinity subclone 4 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_5        <- fixed(252.899486900331); label("Initial naive B cells, affinity subclone 5 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_6        <- fixed(413.7159489978759); label("Initial naive B cells, affinity subclone 6 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_7        <- fixed(588.0089240916109); label("Initial naive B cells, affinity subclone 7 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_8        <- fixed(726.0941029474715); label("Initial naive B cells, affinity subclone 8 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_9        <- fixed(778.9852606331245); label("Initial naive B cells, affinity subclone 9 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_10       <- fixed(726.0941029474715); label("Initial naive B cells, affinity subclone 10 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_11       <- fixed(588.0089240916109); label("Initial naive B cells, affinity subclone 11 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_12       <- fixed(413.7159489978759); label("Initial naive B cells, affinity subclone 12 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_13       <- fixed(252.899486900331); label("Initial naive B cells, affinity subclone 13 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_14       <- fixed(134.31390362766157); label("Initial naive B cells, affinity subclone 14 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_15       <- fixed(61.97568463471193); label("Initial naive B cells, affinity subclone 15 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_16       <- fixed(24.845573920059596); label("Initial naive B cells, affinity subclone 16 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    nb0_17       <- fixed(8.653744563715161); label("Initial naive B cells, affinity subclone 17 (cells)") # Table S2 (NB0 spans 8.6537 to 778.9853 cells); normal-density allocation of 5200 naive B cells across the 17 subclones per published code Parameters.m
    kprod_ab      <- fixed(8.64e8); label("Antibody secretion rate per plasma cell (molecules/(cell*day))") # Table S3 (8.64e+08); ref 4
    kdeg_ab       <- fixed(0.1424413132); label("Antibody elimination rate in blood (1/day)") # Table S9 (0.1424), the column headed 'Calibration with Pfizer over 60 y.o. data'; that header is transposed with the Moderna header -- see vignette Errata
    mw_igg         <- fixed(150000); label("IgG molecular weight (g/mol)") # published code Parameters.m (MW_Ab = 150000 Da); used only for the pmol-to-ng/mL output conversion
    expSd        <- fixed(0); label("Exponential (log-scale) residual SD -- not reported by the paper (unitless)") # SI Section S5 states Step 3 was fitted 'assuming an exponential error model' but reports no residual SD; fixed at 0 so the model simulates the deterministic typical-value trajectory the paper plots. See vignette Errata.
  })

  model({
    # ==== Homeostatic generation rates ================================
    # Table S3 reports these as 'computed to preserve steady state
    # without vaccination'. They are derived here from that constraint
    # (as the published code does) so the no-vaccine steady state is
    # exact; see vignette Errata on the two printed IS values.
    kbrNPIS <- np0is * (kdt_np + kis2blnp)
    kbrNPBL <- kdt_np * np0bl - kis2blnp * np0is
    kbrMNIS <- mn0is * (kdt_mn + kis2blmn)
    kbrMNBL <- kdt_mn * mn0bl - kis2blmn * mn0is
    kbrmDCIS <- mdc0is * (kdt_imdc + kis2blmdc)
    kbrmDCBL <- kdt_imdc * mdc0bl - kis2blmdc * mdc0is
    kbrpDCIS <- pdc0is * (kdt_ipdc + kis2blpdc)
    kbrpDCBL <- kdt_ipdc * pdc0bl - kis2blpdc * pdc0is

    # ==== Antigen/BCR affinity ladder =================================
    # Ka_j = KaMid * 2^(j - 9), j = 1..17 (SI Table S3)
    Ka1 <- kamid /  256
    Ka2 <- kamid /  128
    Ka3 <- kamid /  64
    Ka4 <- kamid /  32
    Ka5 <- kamid /  16
    Ka6 <- kamid /  8
    Ka7 <- kamid /  4
    Ka8 <- kamid /  2
    Ka9 <- kamid *  1
    Ka10 <- kamid *  2
    Ka11 <- kamid *  4
    Ka12 <- kamid *  8
    Ka13 <- kamid *  16
    Ka14 <- kamid *  32
    Ka15 <- kamid *  64
    Ka16 <- kamid *  128
    Ka17 <- kamid *  256

    # ==== Injection site: LNP-encapsulated mRNA (SI eq. 1) ============
    mRNAreg <- kdeg_mrna_regulatory * mRNA * 0.5 * (1 + tanh((mRNA - mrnamax) / width_switch_mrna))
    d/dt(mRNA) <- -kup_pdc * mRNA * pDC_IS - kup_mdc * mRNA * mDC_IS -
      kup_mn * mRNA * MN_IS - kup_np * mRNA * NP_IS -
      kdmrna * mRNA - kdeg * mRNA - mRNAreg
    # Note: the uptake terms in the mRNA balance carry no SFmRNA factor,
    # whereas the cell-side uptake terms below do. This asymmetry is
    # exactly as published (model_equations.m dydt(1) vs dydt(2..)).
    recFrac <- mRNA / (kmrna + mRNA)

    # ==== Injection site: neutrophils (SI eqs. 2-4) ===================
    d/dt(NP_IS) <- kbrNPIS + krc_np * recFrac * NP_BL -
      kup_np * sfmrna * mRNA * NP_IS - kdt_np * NP_IS - kis2blnp * NP_IS
    d/dt(NPL_IS) <- kup_np * sfmrna * mRNA * NP_IS - kexp_np * NPL_IS -
      kdt_np * NPL_IS - kis2lnnplnp * NPL_IS
    d/dt(NPAg_IS) <- kexp_np * NPL_IS - kdt_np * NPAg_IS - kis2lnnpag * NPAg_IS

    # ==== Injection site: monocytes (SI eqs. 5-7) =====================
    d/dt(MN_IS) <- kbrMNIS + krc_mn * recFrac * MN_BL -
      kup_mn * sfmrna * mRNA * MN_IS - kdt_mn * MN_IS - kis2blmn * MN_IS
    d/dt(MNL_IS) <- kup_mn * sfmrna * mRNA * MN_IS - kexp_mn * MNL_IS -
      kdt_mn * MNL_IS - kis2lnmnlnp * MNL_IS
    d/dt(MNAg_IS) <- kexp_mn * MNL_IS - kdt_mn * MNAg_IS - kis2lnmnag * MNAg_IS

    # ==== Injection site: mDC antigen-exposure chain (SI eqs. 8-15) ====
    d/dt(mDC_IS) <- kbrmDCIS + krc_mdc * recFrac * mDC_BL -
      kup_mdc * sfmrna * mRNA * mDC_IS - kdt_imdc * mDC_IS - kis2blmdc * mDC_IS
    d/dt(mDCL_IS) <- kup_mdc * sfmrna * mRNA * mDC_IS - kexp_mdc * mDCL_IS -
      kdt_mdc * mDCL_IS - kis2lnmdclnp * mDCL_IS
    d/dt(mDCAgLon_IS) <- kexp_mdc * mDCL_IS - ktr_mmdc * mDCAgLon_IS -
      kdt_mdc * mDCAgLon_IS - kis2lnmdcag * mDCAgLon_IS
    d/dt(mDCAgMon_IS) <- ktr_mmdc * mDCAgLon_IS - ktr_hmdc * mDCAgMon_IS -
      kdt_mdc * mDCAgMon_IS - kis2lnmdcag * mDCAgMon_IS
    d/dt(mDCAgH_IS) <- ktr_hmdc * mDCAgMon_IS - katr_hmdc * mDCAgH_IS -
      kdt_mdc * mDCAgH_IS - kis2lnmdcag * mDCAgH_IS
    d/dt(mDCAgMoff_IS) <- katr_hmdc * mDCAgH_IS - katr_mmdc * mDCAgMoff_IS -
      kdt_mdc * mDCAgMoff_IS - kis2lnmdcag * mDCAgMoff_IS
    d/dt(mDCAgLoff_IS) <- katr_mmdc * mDCAgMoff_IS - katr_lmdc * mDCAgLoff_IS -
      kdt_mdc * mDCAgLoff_IS - kis2lnmdcag * mDCAgLoff_IS
    d/dt(mDCoff_IS) <- katr_lmdc * mDCAgLoff_IS - kdt_mdc * mDCoff_IS - kis2lnmdcag * mDCoff_IS

    # ==== Injection site: pDC antigen-exposure chain (SI eqs. 16-23) ====
    d/dt(pDC_IS) <- kbrpDCIS + krc_pdc * recFrac * pDC_BL -
      kup_pdc * sfmrna * mRNA * pDC_IS - kdt_ipdc * pDC_IS - kis2blpdc * pDC_IS
    d/dt(pDCL_IS) <- kup_pdc * sfmrna * mRNA * pDC_IS - kexp_pdc * pDCL_IS -
      kdt_pdc * pDCL_IS - kis2lnpdclnp * pDCL_IS
    d/dt(pDCAgLon_IS) <- kexp_pdc * pDCL_IS - ktr_mpdc * pDCAgLon_IS -
      kdt_pdc * pDCAgLon_IS - kis2lnpdcag * pDCAgLon_IS
    d/dt(pDCAgMon_IS) <- ktr_mpdc * pDCAgLon_IS - ktr_hpdc * pDCAgMon_IS -
      kdt_pdc * pDCAgMon_IS - kis2lnpdcag * pDCAgMon_IS
    d/dt(pDCAgH_IS) <- ktr_hpdc * pDCAgMon_IS - katr_hpdc * pDCAgH_IS -
      kdt_pdc * pDCAgH_IS - kis2lnpdcag * pDCAgH_IS
    d/dt(pDCAgMoff_IS) <- katr_hpdc * pDCAgH_IS - katr_mpdc * pDCAgMoff_IS -
      kdt_pdc * pDCAgMoff_IS - kis2lnpdcag * pDCAgMoff_IS
    d/dt(pDCAgLoff_IS) <- katr_mpdc * pDCAgMoff_IS - katr_lpdc * pDCAgLoff_IS -
      kdt_pdc * pDCAgLoff_IS - kis2lnpdcag * pDCAgLoff_IS
    d/dt(pDCoff_IS) <- katr_lpdc * pDCAgLoff_IS - kdt_pdc * pDCoff_IS - kis2lnpdcag * pDCoff_IS

    # ==== Draining lymph node: neutrophils and monocytes (SI eqs. 24-27)
    d/dt(NPL_LN) <- kis2lnnplnp * NPL_IS - kexp_np * NPL_LN - kdt_np * NPL_LN
    d/dt(NPAg_LN) <- kis2lnnpag * NPAg_IS + kexp_np * NPL_LN - kdt_np * NPAg_LN
    d/dt(MNL_LN) <- kis2lnmnlnp * MNL_IS - kexp_mn * MNL_LN - kdt_mn * MNL_LN
    d/dt(MNAg_LN) <- kis2lnmnag * MNAg_IS + kexp_mn * MNL_LN - kdt_mn * MNAg_LN

    # ==== Draining lymph node: mDC antigen-exposure chain (SI eqs. 28-34)
    d/dt(mDCL_LN) <- kis2lnmdclnp * mDCL_IS - kexp_mdc * mDCL_LN - kdt_mdc * mDCL_LN
    d/dt(mDCAgLon_LN) <- kis2lnmdcag * mDCAgLon_IS + kexp_mdc * mDCL_LN -
      ktr_mmdc * mDCAgLon_LN - kdt_mdc * mDCAgLon_LN
    d/dt(mDCAgMon_LN) <- kis2lnmdcag * mDCAgMon_IS + ktr_mmdc * mDCAgLon_LN -
      ktr_hmdc * mDCAgMon_LN - kdt_mdc * mDCAgMon_LN
    d/dt(mDCAgH_LN) <- kis2lnmdcag * mDCAgH_IS + ktr_hmdc * mDCAgMon_LN -
      katr_hmdc * mDCAgH_LN - kdt_mdc * mDCAgH_LN
    d/dt(mDCAgMoff_LN) <- kis2lnmdcag * mDCAgMoff_IS + katr_hmdc * mDCAgH_LN -
      katr_mmdc * mDCAgMoff_LN - kdt_mdc * mDCAgMoff_LN
    d/dt(mDCAgLoff_LN) <- kis2lnmdcag * mDCAgLoff_IS + katr_mmdc * mDCAgMoff_LN -
      katr_lmdc * mDCAgLoff_LN - kdt_mdc * mDCAgLoff_LN
    d/dt(mDC_LN) <- kis2lnmdcag * mDCoff_IS + katr_lmdc * mDCAgLoff_LN - kdt_mdc * mDC_LN

    # ==== Draining lymph node: pDC antigen-exposure chain (SI eqs. 35-41)
    d/dt(pDCL_LN) <- kis2lnpdclnp * pDCL_IS - kexp_pdc * pDCL_LN - kdt_pdc * pDCL_LN
    d/dt(pDCAgLon_LN) <- kis2lnpdcag * pDCAgLon_IS + kexp_pdc * pDCL_LN -
      ktr_mpdc * pDCAgLon_LN - kdt_pdc * pDCAgLon_LN
    d/dt(pDCAgMon_LN) <- kis2lnpdcag * pDCAgMon_IS + ktr_mpdc * pDCAgLon_LN -
      ktr_hpdc * pDCAgMon_LN - kdt_pdc * pDCAgMon_LN
    d/dt(pDCAgH_LN) <- kis2lnpdcag * pDCAgH_IS + ktr_hpdc * pDCAgMon_LN -
      katr_hpdc * pDCAgH_LN - kdt_pdc * pDCAgH_LN
    d/dt(pDCAgMoff_LN) <- kis2lnpdcag * pDCAgMoff_IS + katr_hpdc * pDCAgH_LN -
      katr_mpdc * pDCAgMoff_LN - kdt_pdc * pDCAgMoff_LN
    d/dt(pDCAgLoff_LN) <- kis2lnpdcag * pDCAgLoff_IS + katr_mpdc * pDCAgMoff_LN -
      katr_lpdc * pDCAgLoff_LN - kdt_pdc * pDCAgLoff_LN
    d/dt(pDC_LN) <- kis2lnpdcag * pDCoff_IS + katr_lpdc * pDCAgLoff_LN - kdt_pdc * pDC_LN

    # ==== Antigen presentation summaries (SI Section S1.4.2) ==========
    mDCAgL_LN <- mDCAgLon_LN + mDCAgLoff_LN
    mDCAgM_LN <- mDCAgMon_LN + mDCAgMoff_LN
    pDCAgL_LN <- pDCAgLon_LN + pDCAgLoff_LN
    pDCAgM_LN <- pDCAgMon_LN + pDCAgMoff_LN
    mDCmat <- mDCAgL_LN * weight_maturation_low + mDCAgM_LN * weight_maturation_medium + mDCAgH_LN * weight_maturation_high
    pDCmat <- pDCAgL_LN * weight_maturation_low + pDCAgM_LN * weight_maturation_medium + pDCAgH_LN * weight_maturation_high
    mDCtot <- mDCAgL_LN + mDCAgM_LN + mDCAgH_LN
    pDCtot <- pDCAgL_LN + pDCAgM_LN + pDCAgH_LN
    # Below one low-exposure-equivalent mature DC the published model
    # switches antigen presentation off entirely (a hard switch in
    # model_equations.m; it also guards the 0/0 at mDCtot = 0).
    if (mDCmat < weight_maturation_low) {
      NmedioMDC <- 0
    } else {
      NmedioMDC <- mDCmat * nmax_mhcmdc / mDCtot
    }
    if (pDCmat < weight_maturation_low) {
      NmedioPDC <- 0
    } else {
      NmedioPDC <- pDCmat * nmax_mhcpdc / pDCtot
    }
    tPool <- mDCtot + pDCtot + NT + AT_N + AT_M + MT
    sumMDCT <- mDCtot / (mDCtot + NT + AT_N + AT_M + MT)
    sumPDCT <- pDCtot / (pDCtot + NT + AT_N + AT_M + MT)
    if (mDCtot + pDCtot <= 0) {
      wMDC <- 0
      wPDC <- 0
    } else {
      wMDC <- mDCtot / (mDCtot + pDCtot)
      wPDC <- pDCtot / (mDCtot + pDCtot)
    }

    # ==== T-cell activation / proliferation functions (SI eqs. 42-46) =
    DmdcN <- sumMDCT * NmedioMDC / (NmedioMDC + km_naive_t_cell_activation)
    DpdcN <- sumPDCT * NmedioPDC / (NmedioPDC + km_naive_t_cell_activation)
    DmdcM <- sumMDCT * NmedioMDC / (NmedioMDC + km_memory_t_cell_activation)
    DpdcM <- sumPDCT * NmedioPDC / (NmedioPDC + km_memory_t_cell_activation)
    DN <- DmdcN * wMDC + DpdcN * wPDC
    DM <- DmdcM * wMDC + DpdcM * wPDC
    EmdcN <- sumMDCT * (NmedioMDC - km_naive_t_cell_activation) / (NmedioMDC + km_naive_t_cell_activation)
    EmdcM <- sumMDCT * (NmedioMDC - km_memory_t_cell_activation) / (NmedioMDC + km_memory_t_cell_activation)
    EpdcN <- sumPDCT * (NmedioPDC - km_naive_t_cell_activation) / (NmedioPDC + km_naive_t_cell_activation)
    EpdcM <- sumPDCT * (NmedioPDC - km_memory_t_cell_activation) / (NmedioPDC + km_memory_t_cell_activation)
    ENraw <- EmdcN * wMDC + EpdcN * wPDC
    EMraw <- EmdcM * wMDC + EpdcM * wPDC
    # The published code floors E at zero for the first 0.1 day, which
    # prevents a spurious negative proliferation signal before any
    # antigen-presenting DC has reached the lymph node.
    if (t < 0.1) {
      EN <- max(ENraw, 0)
      EM <- max(EMraw, 0)
    } else {
      EN <- ENraw
      EM <- EMraw
    }
    d/dt(NT) <- kdt_nt * (rbase_tcell_naive - NT) - kact_nt * DN * NT
    d/dt(AT_N) <- kact_nt * DN * NT + kprol_at * EN * AT_N - kdt_at * AT_N
    d/dt(MT) <- kprol_at * (1 - EN) * f_tcell_memory * AT_N +
      kprol_at * (1 - EM) * f_tcell_memory * AT_M - kact_mt * DM * MT - kdt_mt * MT
    d/dt(AT_M) <- kact_mt * DM * MT + kprol_at * EM * AT_M - kdt_at * AT_M
    d/dt(FT) <- kprol_at * (1 - EN) * (1 - f_tcell_memory) * AT_N +
      kprol_at * (1 - EM) * (1 - f_tcell_memory) * AT_M - kdt_ft * FT

    # ==== Free antigen in the lymph node (SI eq. 47) ==================
    # Total antigen available to B cells, from the MHC-II/antigen
    # exposure of the mature DC pools.
    wLM <- abs(weight_maturation_low - weight_maturation_medium) / 2 + weight_maturation_low
    wMH <- abs(weight_maturation_medium - weight_maturation_high) / 2 + weight_maturation_medium
    wHH <- abs(weight_maturation_high - 1) / 2 + weight_maturation_high
    maxMHCmDC <- nmax_mhcmdc / avogadro * 1e12
    maxMHCpDC <- nmax_mhcpdc / avogadro * 1e12
    AgLN <- exp_ag * (maxMHCmDC * (wLM * mDCAgL_LN + wMH * mDCAgM_LN +
      wHH * mDCAgH_LN) + maxMHCpDC * (wLM * pDCAgL_LN + wMH * pDCAgM_LN +
      wHH * pDCAgH_LN))
    AgTot <- AgLN / v_lnode
    bcrSc <- n_bcr_per_bcell / avogadro * 1e12 / v_lnode
    B1 <- (NB1 + ABN1 + GCB1 + ABM1 + MB1) * bcrSc
    B2 <- (NB2 + ABN2 + GCB2 + ABM2 + MB2) * bcrSc
    B3 <- (NB3 + ABN3 + GCB3 + ABM3 + MB3) * bcrSc
    B4 <- (NB4 + ABN4 + GCB4 + ABM4 + MB4) * bcrSc
    B5 <- (NB5 + ABN5 + GCB5 + ABM5 + MB5) * bcrSc
    B6 <- (NB6 + ABN6 + GCB6 + ABM6 + MB6) * bcrSc
    B7 <- (NB7 + ABN7 + GCB7 + ABM7 + MB7) * bcrSc
    B8 <- (NB8 + ABN8 + GCB8 + ABM8 + MB8) * bcrSc
    B9 <- (NB9 + ABN9 + GCB9 + ABM9 + MB9) * bcrSc
    B10 <- (NB10 + ABN10 + GCB10 + ABM10 + MB10) * bcrSc
    B11 <- (NB11 + ABN11 + GCB11 + ABM11 + MB11) * bcrSc
    B12 <- (NB12 + ABN12 + GCB12 + ABM12 + MB12) * bcrSc
    B13 <- (NB13 + ABN13 + GCB13 + ABM13 + MB13) * bcrSc
    B14 <- (NB14 + ABN14 + GCB14 + ABM14 + MB14) * bcrSc
    B15 <- (NB15 + ABN15 + GCB15 + ABM15 + MB15) * bcrSc
    B16 <- (NB16 + ABN16 + GCB16 + ABM16 + MB16) * bcrSc
    B17 <- (NB17 + ABN17 + GCB17 + ABM17 + MB17) * bcrSc
    # The published implementation solves the multi-affinity binding
    # equilibrium  AgTot = x + sum_j B_j*Ka_j*x/(1 + Ka_j*x)  for the free
    # concentration x with a numerical root finder (MATLAB fzero).
    # rxode2 has no in-RHS root finder, so the identical equation is
    # solved by Newton iteration written out in closed form. g(x) is
    # increasing and concave with g(0) < 0, so Newton started from x = 0
    # converges monotonically from below. The first step reduces to
    # AgTot/(1 + sum_j B_j*Ka_j); four further steps follow. Three steps
    # already reproduce the activation function F to machine precision
    # over the whole simulated trajectory (see vignette Errata).
    sBK <- B1 * Ka1 + B2 * Ka2 + B3 * Ka3 + B4 * Ka4 + B5 * Ka5 + B6 * Ka6 + 
      B7 * Ka7 + B8 * Ka8 + B9 * Ka9 + B10 * Ka10 + B11 * Ka11 + B12 * Ka12 + 
      B13 * Ka13 + B14 * Ka14 + B15 * Ka15 + B16 * Ka16 + B17 * Ka17
    agf <- AgTot / (1 + sBK)
    gS1 <- B1 * Ka1 * agf / (1 + Ka1 * agf) + B2 * Ka2 * agf / (1 + Ka2 * agf) + B3 * Ka3 * agf / (1 + Ka3 * agf) + B4 * Ka4 * agf / (1 + Ka4 * agf) + B5 * Ka5 * agf / (1 + Ka5 * agf) + B6 * Ka6 * agf / (1 + Ka6 * agf) + 
      B7 * Ka7 * agf / (1 + Ka7 * agf) + B8 * Ka8 * agf / (1 + Ka8 * agf) + B9 * Ka9 * agf / (1 + Ka9 * agf) + B10 * Ka10 * agf / (1 + Ka10 * agf) + B11 * Ka11 * agf / (1 + Ka11 * agf) + B12 * Ka12 * agf / (1 + Ka12 * agf) + 
      B13 * Ka13 * agf / (1 + Ka13 * agf) + B14 * Ka14 * agf / (1 + Ka14 * agf) + B15 * Ka15 * agf / (1 + Ka15 * agf) + B16 * Ka16 * agf / (1 + Ka16 * agf) + B17 * Ka17 * agf / (1 + Ka17 * agf)
    gD1 <- B1 * Ka1 / (1 + Ka1 * agf)^2 + B2 * Ka2 / (1 + Ka2 * agf)^2 + B3 * Ka3 / (1 + Ka3 * agf)^2 + B4 * Ka4 / (1 + Ka4 * agf)^2 + B5 * Ka5 / (1 + Ka5 * agf)^2 + B6 * Ka6 / (1 + Ka6 * agf)^2 + 
      B7 * Ka7 / (1 + Ka7 * agf)^2 + B8 * Ka8 / (1 + Ka8 * agf)^2 + B9 * Ka9 / (1 + Ka9 * agf)^2 + B10 * Ka10 / (1 + Ka10 * agf)^2 + B11 * Ka11 / (1 + Ka11 * agf)^2 + B12 * Ka12 / (1 + Ka12 * agf)^2 + 
      B13 * Ka13 / (1 + Ka13 * agf)^2 + B14 * Ka14 / (1 + Ka14 * agf)^2 + B15 * Ka15 / (1 + Ka15 * agf)^2 + B16 * Ka16 / (1 + Ka16 * agf)^2 + B17 * Ka17 / (1 + Ka17 * agf)^2
    agf <- agf - (agf + gS1 - AgTot) / (1 + gD1)
    gS2 <- B1 * Ka1 * agf / (1 + Ka1 * agf) + B2 * Ka2 * agf / (1 + Ka2 * agf) + B3 * Ka3 * agf / (1 + Ka3 * agf) + B4 * Ka4 * agf / (1 + Ka4 * agf) + B5 * Ka5 * agf / (1 + Ka5 * agf) + B6 * Ka6 * agf / (1 + Ka6 * agf) + 
      B7 * Ka7 * agf / (1 + Ka7 * agf) + B8 * Ka8 * agf / (1 + Ka8 * agf) + B9 * Ka9 * agf / (1 + Ka9 * agf) + B10 * Ka10 * agf / (1 + Ka10 * agf) + B11 * Ka11 * agf / (1 + Ka11 * agf) + B12 * Ka12 * agf / (1 + Ka12 * agf) + 
      B13 * Ka13 * agf / (1 + Ka13 * agf) + B14 * Ka14 * agf / (1 + Ka14 * agf) + B15 * Ka15 * agf / (1 + Ka15 * agf) + B16 * Ka16 * agf / (1 + Ka16 * agf) + B17 * Ka17 * agf / (1 + Ka17 * agf)
    gD2 <- B1 * Ka1 / (1 + Ka1 * agf)^2 + B2 * Ka2 / (1 + Ka2 * agf)^2 + B3 * Ka3 / (1 + Ka3 * agf)^2 + B4 * Ka4 / (1 + Ka4 * agf)^2 + B5 * Ka5 / (1 + Ka5 * agf)^2 + B6 * Ka6 / (1 + Ka6 * agf)^2 + 
      B7 * Ka7 / (1 + Ka7 * agf)^2 + B8 * Ka8 / (1 + Ka8 * agf)^2 + B9 * Ka9 / (1 + Ka9 * agf)^2 + B10 * Ka10 / (1 + Ka10 * agf)^2 + B11 * Ka11 / (1 + Ka11 * agf)^2 + B12 * Ka12 / (1 + Ka12 * agf)^2 + 
      B13 * Ka13 / (1 + Ka13 * agf)^2 + B14 * Ka14 / (1 + Ka14 * agf)^2 + B15 * Ka15 / (1 + Ka15 * agf)^2 + B16 * Ka16 / (1 + Ka16 * agf)^2 + B17 * Ka17 / (1 + Ka17 * agf)^2
    agf <- agf - (agf + gS2 - AgTot) / (1 + gD2)
    gS3 <- B1 * Ka1 * agf / (1 + Ka1 * agf) + B2 * Ka2 * agf / (1 + Ka2 * agf) + B3 * Ka3 * agf / (1 + Ka3 * agf) + B4 * Ka4 * agf / (1 + Ka4 * agf) + B5 * Ka5 * agf / (1 + Ka5 * agf) + B6 * Ka6 * agf / (1 + Ka6 * agf) + 
      B7 * Ka7 * agf / (1 + Ka7 * agf) + B8 * Ka8 * agf / (1 + Ka8 * agf) + B9 * Ka9 * agf / (1 + Ka9 * agf) + B10 * Ka10 * agf / (1 + Ka10 * agf) + B11 * Ka11 * agf / (1 + Ka11 * agf) + B12 * Ka12 * agf / (1 + Ka12 * agf) + 
      B13 * Ka13 * agf / (1 + Ka13 * agf) + B14 * Ka14 * agf / (1 + Ka14 * agf) + B15 * Ka15 * agf / (1 + Ka15 * agf) + B16 * Ka16 * agf / (1 + Ka16 * agf) + B17 * Ka17 * agf / (1 + Ka17 * agf)
    gD3 <- B1 * Ka1 / (1 + Ka1 * agf)^2 + B2 * Ka2 / (1 + Ka2 * agf)^2 + B3 * Ka3 / (1 + Ka3 * agf)^2 + B4 * Ka4 / (1 + Ka4 * agf)^2 + B5 * Ka5 / (1 + Ka5 * agf)^2 + B6 * Ka6 / (1 + Ka6 * agf)^2 + 
      B7 * Ka7 / (1 + Ka7 * agf)^2 + B8 * Ka8 / (1 + Ka8 * agf)^2 + B9 * Ka9 / (1 + Ka9 * agf)^2 + B10 * Ka10 / (1 + Ka10 * agf)^2 + B11 * Ka11 / (1 + Ka11 * agf)^2 + B12 * Ka12 / (1 + Ka12 * agf)^2 + 
      B13 * Ka13 / (1 + Ka13 * agf)^2 + B14 * Ka14 / (1 + Ka14 * agf)^2 + B15 * Ka15 / (1 + Ka15 * agf)^2 + B16 * Ka16 / (1 + Ka16 * agf)^2 + B17 * Ka17 / (1 + Ka17 * agf)^2
    agf <- agf - (agf + gS3 - AgTot) / (1 + gD3)
    gS4 <- B1 * Ka1 * agf / (1 + Ka1 * agf) + B2 * Ka2 * agf / (1 + Ka2 * agf) + B3 * Ka3 * agf / (1 + Ka3 * agf) + B4 * Ka4 * agf / (1 + Ka4 * agf) + B5 * Ka5 * agf / (1 + Ka5 * agf) + B6 * Ka6 * agf / (1 + Ka6 * agf) + 
      B7 * Ka7 * agf / (1 + Ka7 * agf) + B8 * Ka8 * agf / (1 + Ka8 * agf) + B9 * Ka9 * agf / (1 + Ka9 * agf) + B10 * Ka10 * agf / (1 + Ka10 * agf) + B11 * Ka11 * agf / (1 + Ka11 * agf) + B12 * Ka12 * agf / (1 + Ka12 * agf) + 
      B13 * Ka13 * agf / (1 + Ka13 * agf) + B14 * Ka14 * agf / (1 + Ka14 * agf) + B15 * Ka15 * agf / (1 + Ka15 * agf) + B16 * Ka16 * agf / (1 + Ka16 * agf) + B17 * Ka17 * agf / (1 + Ka17 * agf)
    gD4 <- B1 * Ka1 / (1 + Ka1 * agf)^2 + B2 * Ka2 / (1 + Ka2 * agf)^2 + B3 * Ka3 / (1 + Ka3 * agf)^2 + B4 * Ka4 / (1 + Ka4 * agf)^2 + B5 * Ka5 / (1 + Ka5 * agf)^2 + B6 * Ka6 / (1 + Ka6 * agf)^2 + 
      B7 * Ka7 / (1 + Ka7 * agf)^2 + B8 * Ka8 / (1 + Ka8 * agf)^2 + B9 * Ka9 / (1 + Ka9 * agf)^2 + B10 * Ka10 / (1 + Ka10 * agf)^2 + B11 * Ka11 / (1 + Ka11 * agf)^2 + B12 * Ka12 / (1 + Ka12 * agf)^2 + 
      B13 * Ka13 / (1 + Ka13 * agf)^2 + B14 * Ka14 / (1 + Ka14 * agf)^2 + B15 * Ka15 / (1 + Ka15 * agf)^2 + B16 * Ka16 / (1 + Ka16 * agf)^2 + B17 * Ka17 / (1 + Ka17 * agf)^2
    agf <- agf - (agf + gS4 - AgTot) / (1 + gD4)

    # ==== B-cell receptor occupancy functions (SI eqs. 48-50) =========
    ro1 <- Ka1 * agf / (1 + Ka1 * agf)
    ro2 <- Ka2 * agf / (1 + Ka2 * agf)
    ro3 <- Ka3 * agf / (1 + Ka3 * agf)
    ro4 <- Ka4 * agf / (1 + Ka4 * agf)
    ro5 <- Ka5 * agf / (1 + Ka5 * agf)
    ro6 <- Ka6 * agf / (1 + Ka6 * agf)
    ro7 <- Ka7 * agf / (1 + Ka7 * agf)
    ro8 <- Ka8 * agf / (1 + Ka8 * agf)
    ro9 <- Ka9 * agf / (1 + Ka9 * agf)
    ro10 <- Ka10 * agf / (1 + Ka10 * agf)
    ro11 <- Ka11 * agf / (1 + Ka11 * agf)
    ro12 <- Ka12 * agf / (1 + Ka12 * agf)
    ro13 <- Ka13 * agf / (1 + Ka13 * agf)
    ro14 <- Ka14 * agf / (1 + Ka14 * agf)
    ro15 <- Ka15 * agf / (1 + Ka15 * agf)
    ro16 <- Ka16 * agf / (1 + Ka16 * agf)
    ro17 <- Ka17 * agf / (1 + Ka17 * agf)
    R1 <- ro1 * n_bcr_per_bcell
    R2 <- ro2 * n_bcr_per_bcell
    R3 <- ro3 * n_bcr_per_bcell
    R4 <- ro4 * n_bcr_per_bcell
    R5 <- ro5 * n_bcr_per_bcell
    R6 <- ro6 * n_bcr_per_bcell
    R7 <- ro7 * n_bcr_per_bcell
    R8 <- ro8 * n_bcr_per_bcell
    R9 <- ro9 * n_bcr_per_bcell
    R10 <- ro10 * n_bcr_per_bcell
    R11 <- ro11 * n_bcr_per_bcell
    R12 <- ro12 * n_bcr_per_bcell
    R13 <- ro13 * n_bcr_per_bcell
    R14 <- ro14 * n_bcr_per_bcell
    R15 <- ro15 * n_bcr_per_bcell
    R16 <- ro16 * n_bcr_per_bcell
    R17 <- ro17 * n_bcr_per_bcell
    Ff1 <- R1 / (ec50_bcr_occupied + R1)
    Gf1 <- (1 - ro1) * Ff1
    Hf1 <- (R1 - ec50_bcr_occupied) / (R1 + ec50_bcr_occupied)
    Ff2 <- R2 / (ec50_bcr_occupied + R2)
    Gf2 <- (1 - ro2) * Ff2
    Hf2 <- (R2 - ec50_bcr_occupied) / (R2 + ec50_bcr_occupied)
    Ff3 <- R3 / (ec50_bcr_occupied + R3)
    Gf3 <- (1 - ro3) * Ff3
    Hf3 <- (R3 - ec50_bcr_occupied) / (R3 + ec50_bcr_occupied)
    Ff4 <- R4 / (ec50_bcr_occupied + R4)
    Gf4 <- (1 - ro4) * Ff4
    Hf4 <- (R4 - ec50_bcr_occupied) / (R4 + ec50_bcr_occupied)
    Ff5 <- R5 / (ec50_bcr_occupied + R5)
    Gf5 <- (1 - ro5) * Ff5
    Hf5 <- (R5 - ec50_bcr_occupied) / (R5 + ec50_bcr_occupied)
    Ff6 <- R6 / (ec50_bcr_occupied + R6)
    Gf6 <- (1 - ro6) * Ff6
    Hf6 <- (R6 - ec50_bcr_occupied) / (R6 + ec50_bcr_occupied)
    Ff7 <- R7 / (ec50_bcr_occupied + R7)
    Gf7 <- (1 - ro7) * Ff7
    Hf7 <- (R7 - ec50_bcr_occupied) / (R7 + ec50_bcr_occupied)
    Ff8 <- R8 / (ec50_bcr_occupied + R8)
    Gf8 <- (1 - ro8) * Ff8
    Hf8 <- (R8 - ec50_bcr_occupied) / (R8 + ec50_bcr_occupied)
    Ff9 <- R9 / (ec50_bcr_occupied + R9)
    Gf9 <- (1 - ro9) * Ff9
    Hf9 <- (R9 - ec50_bcr_occupied) / (R9 + ec50_bcr_occupied)
    Ff10 <- R10 / (ec50_bcr_occupied + R10)
    Gf10 <- (1 - ro10) * Ff10
    Hf10 <- (R10 - ec50_bcr_occupied) / (R10 + ec50_bcr_occupied)
    Ff11 <- R11 / (ec50_bcr_occupied + R11)
    Gf11 <- (1 - ro11) * Ff11
    Hf11 <- (R11 - ec50_bcr_occupied) / (R11 + ec50_bcr_occupied)
    Ff12 <- R12 / (ec50_bcr_occupied + R12)
    Gf12 <- (1 - ro12) * Ff12
    Hf12 <- (R12 - ec50_bcr_occupied) / (R12 + ec50_bcr_occupied)
    Ff13 <- R13 / (ec50_bcr_occupied + R13)
    Gf13 <- (1 - ro13) * Ff13
    Hf13 <- (R13 - ec50_bcr_occupied) / (R13 + ec50_bcr_occupied)
    Ff14 <- R14 / (ec50_bcr_occupied + R14)
    Gf14 <- (1 - ro14) * Ff14
    Hf14 <- (R14 - ec50_bcr_occupied) / (R14 + ec50_bcr_occupied)
    Ff15 <- R15 / (ec50_bcr_occupied + R15)
    Gf15 <- (1 - ro15) * Ff15
    Hf15 <- (R15 - ec50_bcr_occupied) / (R15 + ec50_bcr_occupied)
    Ff16 <- R16 / (ec50_bcr_occupied + R16)
    Gf16 <- (1 - ro16) * Ff16
    Hf16 <- (R16 - ec50_bcr_occupied) / (R16 + ec50_bcr_occupied)
    Ff17 <- R17 / (ec50_bcr_occupied + R17)
    Gf17 <- (1 - ro17) * Ff17
    Hf17 <- (R17 - ec50_bcr_occupied) / (R17 + ec50_bcr_occupied)

    # ==== Helper-T support functions (SI eqs. 51-52) ==================
    bPool <- NB1 + ABN1 + GCB1 + ABM1 + MB1 + NB2 + ABN2 + GCB2 + ABM2 + MB2 + NB3 + ABN3 + GCB3 + ABM3 + MB3 + 
      NB4 + ABN4 + GCB4 + ABM4 + MB4 + NB5 + ABN5 + GCB5 + ABM5 + MB5 + NB6 + ABN6 + GCB6 + ABM6 + MB6 + 
      NB7 + ABN7 + GCB7 + ABM7 + MB7 + NB8 + ABN8 + GCB8 + ABM8 + MB8 + NB9 + ABN9 + GCB9 + ABM9 + MB9 + 
      NB10 + ABN10 + GCB10 + ABM10 + MB10 + NB11 + ABN11 + GCB11 + ABM11 + MB11 + NB12 + ABN12 + GCB12 + ABM12 + MB12 + 
      NB13 + ABN13 + GCB13 + ABM13 + MB13 + NB14 + ABN14 + GCB14 + ABM14 + MB14 + NB15 + ABN15 + GCB15 + ABM15 + MB15 + 
      NB16 + ABN16 + GCB16 + ABM16 + MB16 + NB17 + ABN17 + GCB17 + ABM17 + MB17
    PN <- popmax_bcell_naive_per_tcell * FT / (popmax_bcell_naive_per_tcell * FT + bPool)
    # CC_M is fixed at 10 x CC_N (Table S3 model assumption)
    PM <- (popmax_bcell_naive_per_tcell * 10) * FT / ((popmax_bcell_naive_per_tcell * 10) * FT + bPool)

    # ==== B-cell subclones in the lymph node (SI eqs. 53-59) ==========
    # 17 affinity subclones, indexed j = 1..17 by increasing Ka.
    d/dt(NB1) <- kdt_nb * (nb0_1 - NB1) - kact_nb * Ff1 * PN * NB1
    d/dt(NB2) <- kdt_nb * (nb0_2 - NB2) - kact_nb * Ff2 * PN * NB2
    d/dt(NB3) <- kdt_nb * (nb0_3 - NB3) - kact_nb * Ff3 * PN * NB3
    d/dt(NB4) <- kdt_nb * (nb0_4 - NB4) - kact_nb * Ff4 * PN * NB4
    d/dt(NB5) <- kdt_nb * (nb0_5 - NB5) - kact_nb * Ff5 * PN * NB5
    d/dt(NB6) <- kdt_nb * (nb0_6 - NB6) - kact_nb * Ff6 * PN * NB6
    d/dt(NB7) <- kdt_nb * (nb0_7 - NB7) - kact_nb * Ff7 * PN * NB7
    d/dt(NB8) <- kdt_nb * (nb0_8 - NB8) - kact_nb * Ff8 * PN * NB8
    d/dt(NB9) <- kdt_nb * (nb0_9 - NB9) - kact_nb * Ff9 * PN * NB9
    d/dt(NB10) <- kdt_nb * (nb0_10 - NB10) - kact_nb * Ff10 * PN * NB10
    d/dt(NB11) <- kdt_nb * (nb0_11 - NB11) - kact_nb * Ff11 * PN * NB11
    d/dt(NB12) <- kdt_nb * (nb0_12 - NB12) - kact_nb * Ff12 * PN * NB12
    d/dt(NB13) <- kdt_nb * (nb0_13 - NB13) - kact_nb * Ff13 * PN * NB13
    d/dt(NB14) <- kdt_nb * (nb0_14 - NB14) - kact_nb * Ff14 * PN * NB14
    d/dt(NB15) <- kdt_nb * (nb0_15 - NB15) - kact_nb * Ff15 * PN * NB15
    d/dt(NB16) <- kdt_nb * (nb0_16 - NB16) - kact_nb * Ff16 * PN * NB16
    d/dt(NB17) <- kdt_nb * (nb0_17 - NB17) - kact_nb * Ff17 * PN * NB17
    d/dt(ABN1) <- kact_nb * Gf1 * PN * NB1 - delayb * ABN1 - kdt_ab * ABN1
    d/dt(ABN2) <- kact_nb * Gf2 * PN * NB2 - delayb * ABN2 - kdt_ab * ABN2
    d/dt(ABN3) <- kact_nb * Gf3 * PN * NB3 - delayb * ABN3 - kdt_ab * ABN3
    d/dt(ABN4) <- kact_nb * Gf4 * PN * NB4 - delayb * ABN4 - kdt_ab * ABN4
    d/dt(ABN5) <- kact_nb * Gf5 * PN * NB5 - delayb * ABN5 - kdt_ab * ABN5
    d/dt(ABN6) <- kact_nb * Gf6 * PN * NB6 - delayb * ABN6 - kdt_ab * ABN6
    d/dt(ABN7) <- kact_nb * Gf7 * PN * NB7 - delayb * ABN7 - kdt_ab * ABN7
    d/dt(ABN8) <- kact_nb * Gf8 * PN * NB8 - delayb * ABN8 - kdt_ab * ABN8
    d/dt(ABN9) <- kact_nb * Gf9 * PN * NB9 - delayb * ABN9 - kdt_ab * ABN9
    d/dt(ABN10) <- kact_nb * Gf10 * PN * NB10 - delayb * ABN10 - kdt_ab * ABN10
    d/dt(ABN11) <- kact_nb * Gf11 * PN * NB11 - delayb * ABN11 - kdt_ab * ABN11
    d/dt(ABN12) <- kact_nb * Gf12 * PN * NB12 - delayb * ABN12 - kdt_ab * ABN12
    d/dt(ABN13) <- kact_nb * Gf13 * PN * NB13 - delayb * ABN13 - kdt_ab * ABN13
    d/dt(ABN14) <- kact_nb * Gf14 * PN * NB14 - delayb * ABN14 - kdt_ab * ABN14
    d/dt(ABN15) <- kact_nb * Gf15 * PN * NB15 - delayb * ABN15 - kdt_ab * ABN15
    d/dt(ABN16) <- kact_nb * Gf16 * PN * NB16 - delayb * ABN16 - kdt_ab * ABN16
    d/dt(ABN17) <- kact_nb * Gf17 * PN * NB17 - delayb * ABN17 - kdt_ab * ABN17
    d/dt(GCB1) <- delayb * ABN1 + kprol_abn * Hf1 * PN * GCB1 - kdt_ab * GCB1
    d/dt(GCB2) <- delayb * ABN2 + kprol_abn * Hf2 * PN * GCB2 - kdt_ab * GCB2
    d/dt(GCB3) <- delayb * ABN3 + kprol_abn * Hf3 * PN * GCB3 - kdt_ab * GCB3
    d/dt(GCB4) <- delayb * ABN4 + kprol_abn * Hf4 * PN * GCB4 - kdt_ab * GCB4
    d/dt(GCB5) <- delayb * ABN5 + kprol_abn * Hf5 * PN * GCB5 - kdt_ab * GCB5
    d/dt(GCB6) <- delayb * ABN6 + kprol_abn * Hf6 * PN * GCB6 - kdt_ab * GCB6
    d/dt(GCB7) <- delayb * ABN7 + kprol_abn * Hf7 * PN * GCB7 - kdt_ab * GCB7
    d/dt(GCB8) <- delayb * ABN8 + kprol_abn * Hf8 * PN * GCB8 - kdt_ab * GCB8
    d/dt(GCB9) <- delayb * ABN9 + kprol_abn * Hf9 * PN * GCB9 - kdt_ab * GCB9
    d/dt(GCB10) <- delayb * ABN10 + kprol_abn * Hf10 * PN * GCB10 - kdt_ab * GCB10
    d/dt(GCB11) <- delayb * ABN11 + kprol_abn * Hf11 * PN * GCB11 - kdt_ab * GCB11
    d/dt(GCB12) <- delayb * ABN12 + kprol_abn * Hf12 * PN * GCB12 - kdt_ab * GCB12
    d/dt(GCB13) <- delayb * ABN13 + kprol_abn * Hf13 * PN * GCB13 - kdt_ab * GCB13
    d/dt(GCB14) <- delayb * ABN14 + kprol_abn * Hf14 * PN * GCB14 - kdt_ab * GCB14
    d/dt(GCB15) <- delayb * ABN15 + kprol_abn * Hf15 * PN * GCB15 - kdt_ab * GCB15
    d/dt(GCB16) <- delayb * ABN16 + kprol_abn * Hf16 * PN * GCB16 - kdt_ab * GCB16
    d/dt(GCB17) <- delayb * ABN17 + kprol_abn * Hf17 * PN * GCB17 - kdt_ab * GCB17
    d/dt(MB1) <- kprol_abn * (1 - Hf1) * PN * f_differentiation_bcell_memory * GCB1 +
      kprol_abm * (1 - Hf1) * PM * f_differentiation_bcell_memory * ABM1 -
      kact_mb * Ff1 * PM * MB1 - kdt_mb * MB1
    d/dt(MB2) <- kprol_abn * (1 - Hf2) * PN * f_differentiation_bcell_memory * GCB2 +
      kprol_abm * (1 - Hf2) * PM * f_differentiation_bcell_memory * ABM2 -
      kact_mb * Ff2 * PM * MB2 - kdt_mb * MB2
    d/dt(MB3) <- kprol_abn * (1 - Hf3) * PN * f_differentiation_bcell_memory * GCB3 +
      kprol_abm * (1 - Hf3) * PM * f_differentiation_bcell_memory * ABM3 -
      kact_mb * Ff3 * PM * MB3 - kdt_mb * MB3
    d/dt(MB4) <- kprol_abn * (1 - Hf4) * PN * f_differentiation_bcell_memory * GCB4 +
      kprol_abm * (1 - Hf4) * PM * f_differentiation_bcell_memory * ABM4 -
      kact_mb * Ff4 * PM * MB4 - kdt_mb * MB4
    d/dt(MB5) <- kprol_abn * (1 - Hf5) * PN * f_differentiation_bcell_memory * GCB5 +
      kprol_abm * (1 - Hf5) * PM * f_differentiation_bcell_memory * ABM5 -
      kact_mb * Ff5 * PM * MB5 - kdt_mb * MB5
    d/dt(MB6) <- kprol_abn * (1 - Hf6) * PN * f_differentiation_bcell_memory * GCB6 +
      kprol_abm * (1 - Hf6) * PM * f_differentiation_bcell_memory * ABM6 -
      kact_mb * Ff6 * PM * MB6 - kdt_mb * MB6
    d/dt(MB7) <- kprol_abn * (1 - Hf7) * PN * f_differentiation_bcell_memory * GCB7 +
      kprol_abm * (1 - Hf7) * PM * f_differentiation_bcell_memory * ABM7 -
      kact_mb * Ff7 * PM * MB7 - kdt_mb * MB7
    d/dt(MB8) <- kprol_abn * (1 - Hf8) * PN * f_differentiation_bcell_memory * GCB8 +
      kprol_abm * (1 - Hf8) * PM * f_differentiation_bcell_memory * ABM8 -
      kact_mb * Ff8 * PM * MB8 - kdt_mb * MB8
    d/dt(MB9) <- kprol_abn * (1 - Hf9) * PN * f_differentiation_bcell_memory * GCB9 +
      kprol_abm * (1 - Hf9) * PM * f_differentiation_bcell_memory * ABM9 -
      kact_mb * Ff9 * PM * MB9 - kdt_mb * MB9
    d/dt(MB10) <- kprol_abn * (1 - Hf10) * PN * f_differentiation_bcell_memory * GCB10 +
      kprol_abm * (1 - Hf10) * PM * f_differentiation_bcell_memory * ABM10 -
      kact_mb * Ff10 * PM * MB10 - kdt_mb * MB10
    d/dt(MB11) <- kprol_abn * (1 - Hf11) * PN * f_differentiation_bcell_memory * GCB11 +
      kprol_abm * (1 - Hf11) * PM * f_differentiation_bcell_memory * ABM11 -
      kact_mb * Ff11 * PM * MB11 - kdt_mb * MB11
    d/dt(MB12) <- kprol_abn * (1 - Hf12) * PN * f_differentiation_bcell_memory * GCB12 +
      kprol_abm * (1 - Hf12) * PM * f_differentiation_bcell_memory * ABM12 -
      kact_mb * Ff12 * PM * MB12 - kdt_mb * MB12
    d/dt(MB13) <- kprol_abn * (1 - Hf13) * PN * f_differentiation_bcell_memory * GCB13 +
      kprol_abm * (1 - Hf13) * PM * f_differentiation_bcell_memory * ABM13 -
      kact_mb * Ff13 * PM * MB13 - kdt_mb * MB13
    d/dt(MB14) <- kprol_abn * (1 - Hf14) * PN * f_differentiation_bcell_memory * GCB14 +
      kprol_abm * (1 - Hf14) * PM * f_differentiation_bcell_memory * ABM14 -
      kact_mb * Ff14 * PM * MB14 - kdt_mb * MB14
    d/dt(MB15) <- kprol_abn * (1 - Hf15) * PN * f_differentiation_bcell_memory * GCB15 +
      kprol_abm * (1 - Hf15) * PM * f_differentiation_bcell_memory * ABM15 -
      kact_mb * Ff15 * PM * MB15 - kdt_mb * MB15
    d/dt(MB16) <- kprol_abn * (1 - Hf16) * PN * f_differentiation_bcell_memory * GCB16 +
      kprol_abm * (1 - Hf16) * PM * f_differentiation_bcell_memory * ABM16 -
      kact_mb * Ff16 * PM * MB16 - kdt_mb * MB16
    d/dt(MB17) <- kprol_abn * (1 - Hf17) * PN * f_differentiation_bcell_memory * GCB17 +
      kprol_abm * (1 - Hf17) * PM * f_differentiation_bcell_memory * ABM17 -
      kact_mb * Ff17 * PM * MB17 - kdt_mb * MB17
    d/dt(ABM1) <- kact_mb * Gf1 * PM * MB1 +
      kprol_abm * Hf1 * PM * ABM1 - kdt_ab * ABM1
    d/dt(ABM2) <- kact_mb * Gf2 * PM * MB2 +
      kprol_abm * Hf2 * PM * ABM2 - kdt_ab * ABM2
    d/dt(ABM3) <- kact_mb * Gf3 * PM * MB3 +
      kprol_abm * Hf3 * PM * ABM3 - kdt_ab * ABM3
    d/dt(ABM4) <- kact_mb * Gf4 * PM * MB4 +
      kprol_abm * Hf4 * PM * ABM4 - kdt_ab * ABM4
    d/dt(ABM5) <- kact_mb * Gf5 * PM * MB5 +
      kprol_abm * Hf5 * PM * ABM5 - kdt_ab * ABM5
    d/dt(ABM6) <- kact_mb * Gf6 * PM * MB6 +
      kprol_abm * Hf6 * PM * ABM6 - kdt_ab * ABM6
    d/dt(ABM7) <- kact_mb * Gf7 * PM * MB7 +
      kprol_abm * Hf7 * PM * ABM7 - kdt_ab * ABM7
    d/dt(ABM8) <- kact_mb * Gf8 * PM * MB8 +
      kprol_abm * Hf8 * PM * ABM8 - kdt_ab * ABM8
    d/dt(ABM9) <- kact_mb * Gf9 * PM * MB9 +
      kprol_abm * Hf9 * PM * ABM9 - kdt_ab * ABM9
    d/dt(ABM10) <- kact_mb * Gf10 * PM * MB10 +
      kprol_abm * Hf10 * PM * ABM10 - kdt_ab * ABM10
    d/dt(ABM11) <- kact_mb * Gf11 * PM * MB11 +
      kprol_abm * Hf11 * PM * ABM11 - kdt_ab * ABM11
    d/dt(ABM12) <- kact_mb * Gf12 * PM * MB12 +
      kprol_abm * Hf12 * PM * ABM12 - kdt_ab * ABM12
    d/dt(ABM13) <- kact_mb * Gf13 * PM * MB13 +
      kprol_abm * Hf13 * PM * ABM13 - kdt_ab * ABM13
    d/dt(ABM14) <- kact_mb * Gf14 * PM * MB14 +
      kprol_abm * Hf14 * PM * ABM14 - kdt_ab * ABM14
    d/dt(ABM15) <- kact_mb * Gf15 * PM * MB15 +
      kprol_abm * Hf15 * PM * ABM15 - kdt_ab * ABM15
    d/dt(ABM16) <- kact_mb * Gf16 * PM * MB16 +
      kprol_abm * Hf16 * PM * ABM16 - kdt_ab * ABM16
    d/dt(ABM17) <- kact_mb * Gf17 * PM * MB17 +
      kprol_abm * Hf17 * PM * ABM17 - kdt_ab * ABM17
    d/dt(SP1) <- kprol_abn * (1 - Hf1) * PN * f_differentiation_plasma_short_lived * GCB1 +
      kprol_abm * (1 - Hf1) * PM * f_differentiation_plasma_short_lived * ABM1 -
      (kdt_sp + kln2blpc) * SP1
    d/dt(SP2) <- kprol_abn * (1 - Hf2) * PN * f_differentiation_plasma_short_lived * GCB2 +
      kprol_abm * (1 - Hf2) * PM * f_differentiation_plasma_short_lived * ABM2 -
      (kdt_sp + kln2blpc) * SP2
    d/dt(SP3) <- kprol_abn * (1 - Hf3) * PN * f_differentiation_plasma_short_lived * GCB3 +
      kprol_abm * (1 - Hf3) * PM * f_differentiation_plasma_short_lived * ABM3 -
      (kdt_sp + kln2blpc) * SP3
    d/dt(SP4) <- kprol_abn * (1 - Hf4) * PN * f_differentiation_plasma_short_lived * GCB4 +
      kprol_abm * (1 - Hf4) * PM * f_differentiation_plasma_short_lived * ABM4 -
      (kdt_sp + kln2blpc) * SP4
    d/dt(SP5) <- kprol_abn * (1 - Hf5) * PN * f_differentiation_plasma_short_lived * GCB5 +
      kprol_abm * (1 - Hf5) * PM * f_differentiation_plasma_short_lived * ABM5 -
      (kdt_sp + kln2blpc) * SP5
    d/dt(SP6) <- kprol_abn * (1 - Hf6) * PN * f_differentiation_plasma_short_lived * GCB6 +
      kprol_abm * (1 - Hf6) * PM * f_differentiation_plasma_short_lived * ABM6 -
      (kdt_sp + kln2blpc) * SP6
    d/dt(SP7) <- kprol_abn * (1 - Hf7) * PN * f_differentiation_plasma_short_lived * GCB7 +
      kprol_abm * (1 - Hf7) * PM * f_differentiation_plasma_short_lived * ABM7 -
      (kdt_sp + kln2blpc) * SP7
    d/dt(SP8) <- kprol_abn * (1 - Hf8) * PN * f_differentiation_plasma_short_lived * GCB8 +
      kprol_abm * (1 - Hf8) * PM * f_differentiation_plasma_short_lived * ABM8 -
      (kdt_sp + kln2blpc) * SP8
    d/dt(SP9) <- kprol_abn * (1 - Hf9) * PN * f_differentiation_plasma_short_lived * GCB9 +
      kprol_abm * (1 - Hf9) * PM * f_differentiation_plasma_short_lived * ABM9 -
      (kdt_sp + kln2blpc) * SP9
    d/dt(SP10) <- kprol_abn * (1 - Hf10) * PN * f_differentiation_plasma_short_lived * GCB10 +
      kprol_abm * (1 - Hf10) * PM * f_differentiation_plasma_short_lived * ABM10 -
      (kdt_sp + kln2blpc) * SP10
    d/dt(SP11) <- kprol_abn * (1 - Hf11) * PN * f_differentiation_plasma_short_lived * GCB11 +
      kprol_abm * (1 - Hf11) * PM * f_differentiation_plasma_short_lived * ABM11 -
      (kdt_sp + kln2blpc) * SP11
    d/dt(SP12) <- kprol_abn * (1 - Hf12) * PN * f_differentiation_plasma_short_lived * GCB12 +
      kprol_abm * (1 - Hf12) * PM * f_differentiation_plasma_short_lived * ABM12 -
      (kdt_sp + kln2blpc) * SP12
    d/dt(SP13) <- kprol_abn * (1 - Hf13) * PN * f_differentiation_plasma_short_lived * GCB13 +
      kprol_abm * (1 - Hf13) * PM * f_differentiation_plasma_short_lived * ABM13 -
      (kdt_sp + kln2blpc) * SP13
    d/dt(SP14) <- kprol_abn * (1 - Hf14) * PN * f_differentiation_plasma_short_lived * GCB14 +
      kprol_abm * (1 - Hf14) * PM * f_differentiation_plasma_short_lived * ABM14 -
      (kdt_sp + kln2blpc) * SP14
    d/dt(SP15) <- kprol_abn * (1 - Hf15) * PN * f_differentiation_plasma_short_lived * GCB15 +
      kprol_abm * (1 - Hf15) * PM * f_differentiation_plasma_short_lived * ABM15 -
      (kdt_sp + kln2blpc) * SP15
    d/dt(SP16) <- kprol_abn * (1 - Hf16) * PN * f_differentiation_plasma_short_lived * GCB16 +
      kprol_abm * (1 - Hf16) * PM * f_differentiation_plasma_short_lived * ABM16 -
      (kdt_sp + kln2blpc) * SP16
    d/dt(SP17) <- kprol_abn * (1 - Hf17) * PN * f_differentiation_plasma_short_lived * GCB17 +
      kprol_abm * (1 - Hf17) * PM * f_differentiation_plasma_short_lived * ABM17 -
      (kdt_sp + kln2blpc) * SP17
    d/dt(LP1) <- kprol_abn * (1 - Hf1) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB1 +
      kprol_abm * (1 - Hf1) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM1 -
      (kdt_lp + kln2blpc) * LP1
    d/dt(LP2) <- kprol_abn * (1 - Hf2) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB2 +
      kprol_abm * (1 - Hf2) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM2 -
      (kdt_lp + kln2blpc) * LP2
    d/dt(LP3) <- kprol_abn * (1 - Hf3) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB3 +
      kprol_abm * (1 - Hf3) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM3 -
      (kdt_lp + kln2blpc) * LP3
    d/dt(LP4) <- kprol_abn * (1 - Hf4) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB4 +
      kprol_abm * (1 - Hf4) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM4 -
      (kdt_lp + kln2blpc) * LP4
    d/dt(LP5) <- kprol_abn * (1 - Hf5) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB5 +
      kprol_abm * (1 - Hf5) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM5 -
      (kdt_lp + kln2blpc) * LP5
    d/dt(LP6) <- kprol_abn * (1 - Hf6) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB6 +
      kprol_abm * (1 - Hf6) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM6 -
      (kdt_lp + kln2blpc) * LP6
    d/dt(LP7) <- kprol_abn * (1 - Hf7) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB7 +
      kprol_abm * (1 - Hf7) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM7 -
      (kdt_lp + kln2blpc) * LP7
    d/dt(LP8) <- kprol_abn * (1 - Hf8) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB8 +
      kprol_abm * (1 - Hf8) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM8 -
      (kdt_lp + kln2blpc) * LP8
    d/dt(LP9) <- kprol_abn * (1 - Hf9) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB9 +
      kprol_abm * (1 - Hf9) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM9 -
      (kdt_lp + kln2blpc) * LP9
    d/dt(LP10) <- kprol_abn * (1 - Hf10) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB10 +
      kprol_abm * (1 - Hf10) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM10 -
      (kdt_lp + kln2blpc) * LP10
    d/dt(LP11) <- kprol_abn * (1 - Hf11) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB11 +
      kprol_abm * (1 - Hf11) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM11 -
      (kdt_lp + kln2blpc) * LP11
    d/dt(LP12) <- kprol_abn * (1 - Hf12) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB12 +
      kprol_abm * (1 - Hf12) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM12 -
      (kdt_lp + kln2blpc) * LP12
    d/dt(LP13) <- kprol_abn * (1 - Hf13) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB13 +
      kprol_abm * (1 - Hf13) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM13 -
      (kdt_lp + kln2blpc) * LP13
    d/dt(LP14) <- kprol_abn * (1 - Hf14) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB14 +
      kprol_abm * (1 - Hf14) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM14 -
      (kdt_lp + kln2blpc) * LP14
    d/dt(LP15) <- kprol_abn * (1 - Hf15) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB15 +
      kprol_abm * (1 - Hf15) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM15 -
      (kdt_lp + kln2blpc) * LP15
    d/dt(LP16) <- kprol_abn * (1 - Hf16) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB16 +
      kprol_abm * (1 - Hf16) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM16 -
      (kdt_lp + kln2blpc) * LP16
    d/dt(LP17) <- kprol_abn * (1 - Hf17) * PN * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * GCB17 +
      kprol_abm * (1 - Hf17) * PM * (1 - f_differentiation_bcell_memory - f_differentiation_plasma_short_lived) * ABM17 -
      (kdt_lp + kln2blpc) * LP17

    # ==== Blood: innate populations (SI eqs. 60-63) ===================
    d/dt(NP_BL) <- kbrNPBL - krc_np * recFrac * NP_BL - kdt_np * NP_BL +
      kis2blnp * NP_IS
    d/dt(MN_BL) <- kbrMNBL - krc_mn * recFrac * MN_BL - kdt_mn * MN_BL +
      kis2blmn * MN_IS
    d/dt(mDC_BL) <- kbrmDCBL - krc_mdc * recFrac * mDC_BL - kdt_imdc * mDC_BL +
      kis2blmdc * mDC_IS
    d/dt(pDC_BL) <- kbrpDCBL - krc_pdc * recFrac * pDC_BL - kdt_ipdc * pDC_BL +
      kis2blpdc * pDC_IS

    # ==== Blood: plasma cells and antibody (SI eqs. 64-66) ============
    # kprodAb is molecules/(cell*day); /NAvo*1e12 converts to pmol.
    abSc <- kprod_ab / avogadro * 1e12
    d/dt(SPBL1) <- kln2blpc * SP1 - kdt_sp * SPBL1
    d/dt(SPBL2) <- kln2blpc * SP2 - kdt_sp * SPBL2
    d/dt(SPBL3) <- kln2blpc * SP3 - kdt_sp * SPBL3
    d/dt(SPBL4) <- kln2blpc * SP4 - kdt_sp * SPBL4
    d/dt(SPBL5) <- kln2blpc * SP5 - kdt_sp * SPBL5
    d/dt(SPBL6) <- kln2blpc * SP6 - kdt_sp * SPBL6
    d/dt(SPBL7) <- kln2blpc * SP7 - kdt_sp * SPBL7
    d/dt(SPBL8) <- kln2blpc * SP8 - kdt_sp * SPBL8
    d/dt(SPBL9) <- kln2blpc * SP9 - kdt_sp * SPBL9
    d/dt(SPBL10) <- kln2blpc * SP10 - kdt_sp * SPBL10
    d/dt(SPBL11) <- kln2blpc * SP11 - kdt_sp * SPBL11
    d/dt(SPBL12) <- kln2blpc * SP12 - kdt_sp * SPBL12
    d/dt(SPBL13) <- kln2blpc * SP13 - kdt_sp * SPBL13
    d/dt(SPBL14) <- kln2blpc * SP14 - kdt_sp * SPBL14
    d/dt(SPBL15) <- kln2blpc * SP15 - kdt_sp * SPBL15
    d/dt(SPBL16) <- kln2blpc * SP16 - kdt_sp * SPBL16
    d/dt(SPBL17) <- kln2blpc * SP17 - kdt_sp * SPBL17
    d/dt(LPBL1) <- kln2blpc * LP1 - kdt_lp * LPBL1
    d/dt(LPBL2) <- kln2blpc * LP2 - kdt_lp * LPBL2
    d/dt(LPBL3) <- kln2blpc * LP3 - kdt_lp * LPBL3
    d/dt(LPBL4) <- kln2blpc * LP4 - kdt_lp * LPBL4
    d/dt(LPBL5) <- kln2blpc * LP5 - kdt_lp * LPBL5
    d/dt(LPBL6) <- kln2blpc * LP6 - kdt_lp * LPBL6
    d/dt(LPBL7) <- kln2blpc * LP7 - kdt_lp * LPBL7
    d/dt(LPBL8) <- kln2blpc * LP8 - kdt_lp * LPBL8
    d/dt(LPBL9) <- kln2blpc * LP9 - kdt_lp * LPBL9
    d/dt(LPBL10) <- kln2blpc * LP10 - kdt_lp * LPBL10
    d/dt(LPBL11) <- kln2blpc * LP11 - kdt_lp * LPBL11
    d/dt(LPBL12) <- kln2blpc * LP12 - kdt_lp * LPBL12
    d/dt(LPBL13) <- kln2blpc * LP13 - kdt_lp * LPBL13
    d/dt(LPBL14) <- kln2blpc * LP14 - kdt_lp * LPBL14
    d/dt(LPBL15) <- kln2blpc * LP15 - kdt_lp * LPBL15
    d/dt(LPBL16) <- kln2blpc * LP16 - kdt_lp * LPBL16
    d/dt(LPBL17) <- kln2blpc * LP17 - kdt_lp * LPBL17
    d/dt(Ab1) <- abSc * (SPBL1 + LPBL1) - kdeg_ab * Ab1
    d/dt(Ab2) <- abSc * (SPBL2 + LPBL2) - kdeg_ab * Ab2
    d/dt(Ab3) <- abSc * (SPBL3 + LPBL3) - kdeg_ab * Ab3
    d/dt(Ab4) <- abSc * (SPBL4 + LPBL4) - kdeg_ab * Ab4
    d/dt(Ab5) <- abSc * (SPBL5 + LPBL5) - kdeg_ab * Ab5
    d/dt(Ab6) <- abSc * (SPBL6 + LPBL6) - kdeg_ab * Ab6
    d/dt(Ab7) <- abSc * (SPBL7 + LPBL7) - kdeg_ab * Ab7
    d/dt(Ab8) <- abSc * (SPBL8 + LPBL8) - kdeg_ab * Ab8
    d/dt(Ab9) <- abSc * (SPBL9 + LPBL9) - kdeg_ab * Ab9
    d/dt(Ab10) <- abSc * (SPBL10 + LPBL10) - kdeg_ab * Ab10
    d/dt(Ab11) <- abSc * (SPBL11 + LPBL11) - kdeg_ab * Ab11
    d/dt(Ab12) <- abSc * (SPBL12 + LPBL12) - kdeg_ab * Ab12
    d/dt(Ab13) <- abSc * (SPBL13 + LPBL13) - kdeg_ab * Ab13
    d/dt(Ab14) <- abSc * (SPBL14 + LPBL14) - kdeg_ab * Ab14
    d/dt(Ab15) <- abSc * (SPBL15 + LPBL15) - kdeg_ab * Ab15
    d/dt(Ab16) <- abSc * (SPBL16 + LPBL16) - kdeg_ab * Ab16
    d/dt(Ab17) <- abSc * (SPBL17 + LPBL17) - kdeg_ab * Ab17

    # ==== Initial conditions (SI Table S2) ============================
    # The mRNA state starts empty; the vaccine dose is given as a bolus
    # into mRNA (pmol) from the event table, matching the published
    # code, which adds mRNA0_pmol to the mRNA state at each injection.
    NP_IS(0) <- np0is
    MN_IS(0) <- mn0is
    mDC_IS(0) <- mdc0is
    pDC_IS(0) <- pdc0is
    NT(0) <- rbase_tcell_naive
    NP_BL(0) <- np0bl
    MN_BL(0) <- mn0bl
    mDC_BL(0) <- mdc0bl
    pDC_BL(0) <- pdc0bl
    NB1(0) <- nb0_1
    NB2(0) <- nb0_2
    NB3(0) <- nb0_3
    NB4(0) <- nb0_4
    NB5(0) <- nb0_5
    NB6(0) <- nb0_6
    NB7(0) <- nb0_7
    NB8(0) <- nb0_8
    NB9(0) <- nb0_9
    NB10(0) <- nb0_10
    NB11(0) <- nb0_11
    NB12(0) <- nb0_12
    NB13(0) <- nb0_13
    NB14(0) <- nb0_14
    NB15(0) <- nb0_15
    NB16(0) <- nb0_16
    NB17(0) <- nb0_17
    # every other state starts at 0 (Table S2)

    # ==== Observation ================================================
    # Total anti-RBD IgG in serum. Cc is the canonical single-output
    # observation name; here it is the antibody concentration in blood
    # (ng/mL), NOT a concentration of the dosed mRNA. The conversion is
    # pmol -> ng/mL: sum(Ab)*1e-12 mol * MWAb g/mol * 1e9 ng/g / (VBL*1e3 mL).
    AbTot <- Ab1 + Ab2 + Ab3 + Ab4 + Ab5 + Ab6 + 
      Ab7 + Ab8 + Ab9 + Ab10 + Ab11 + Ab12 + 
      Ab13 + Ab14 + Ab15 + Ab16 + Ab17
    Cc <- AbTot * 1e-12 * mw_igg * 1e9 / (v_blood * 1e3)
    Cc ~ lnorm(expSd)
  })
}
