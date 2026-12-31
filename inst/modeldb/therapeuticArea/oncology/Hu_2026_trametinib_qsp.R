Hu_2026_trametinib_qsp <- function() {
  description <- "QSP (preclinical, mouse NCI-H1395 cell-derived xenograft). Class II BRAF-mutant NSCLC quantitative systems pharmacology model from Hu 2026, encoded from the authors' deposited MATLAB SimBiology model (Zenodo). A 34-state intracellular signaling network couples EGFR, FGFR1 and IGF1R receptor-tyrosine-kinase inputs through the RAS/RAF/MEK/ERK (MAPK) and PI3K/AKT/mTOR cascades (mass-action and Hill-type kinetics); class II mutant BRAF (RAS-independent dimer) drives MEK phosphorylation. Phosphorylated ERK and mTOR drive a logistic tumour-cell-number state (net growth minus death), reported as tumour volume (mm3). The MEK inhibitor trametinib is given by a two-compartment oral PK model; the intratumoural drug level is a fixed fraction (Kp 0.15) of plasma and inhibits MEK phosphorylation. Parameterised to the class II NCI-H1395 CDX scenario and reproduces the trametinib tumour-growth-inhibition curves of Figure 5F. In vivo ligand concentrations (EGF, IGF1, FGF2) are zero, so the receptor-ligand arms are quiescent and FGFR1 signals via ligand-independent autophosphorylation."
  reference <- "Hu Y, et al. (2026). Quantitative systems pharmacology modeling of class I-III BRAF-mutant NSCLC enables subgroup treatment analysis and combination therapy design. iScience. doi:10.1016/j.isci.2026.117854. Model structure and parameter values encoded from the authors' deposited runnable MATLAB SimBiology code (Zenodo, doi:10.5281/zenodo.20852473): the full set of reactions, species fluxes and parameters is Table S1 of the supplement, and the as-run class II in-vivo values are run_BRAF_II_TGI_Trametinib.m."
  vignette <- "Hu_2026_brafNsclc_qsp"

  units <- list(
    time = "day",
    dosing = "nmol (amount dosed into the trametinib depot)",
    concentration = "Cc is the trametinib plasma concentration (dose amount / Vc); tumour_vol is tumour volume in mm3; signaling species are relative protein levels (nmol/L in the authors' model, normalised arms)"
  )

  dosing <- c("depot")

  population <- list(
    species = "mouse (BALB/c nude; NCI-H1395 cell-derived xenograft)",
    disease_state = "class II BRAF-mutant (RAS-independent dimer) non-small cell lung cancer, cell-derived xenograft",
    n_subjects = NA_integer_,
    dose_range = "trametinib 0.3 mg/kg oral once daily (9.75 nmol per dose in the deposited scenario); control = no drug",
    notes = "Preclinical tumour-growth-inhibition scenario (Hu 2026 Figure 5F). The weight of a mouse was taken as ~20 g to convert mg/kg doses to amounts. Figure 5F plots tumour volume relative to its starting value (tumour_vol minus the baseline 200 mm3)."
  )

  paper_specific_compartments <- c(
    "transit1",
    "IGF1R",
    "IGF1_IGF1R",
    "IGF1_IGF1R_p",
    "EGF_EGFR",
    "EGF_EGFR_p",
    "EGFR",
    "FGFR1",
    "FGF2_FGFR1",
    "FGF2_FGFR1_p",
    "FGFR1_Dimer_p",
    "FRS2",
    "FRS2_p",
    "IRS1",
    "IRS1_p",
    "SHP2",
    "SHP2_p",
    "RASGTP",
    "RASGDP",
    "NF1_a",
    "GAB1",
    "GAB1_p",
    "MEK",
    "MEK_p",
    "ERK",
    "ERK_p",
    "CRAF",
    "CRAF_p",
    "PI3K",
    "PI3K_p",
    "AKT",
    "AKT_p",
    "mTOR",
    "mTOR_p",
    "cell"
  )
  paper_specific_parameters <- c(
    "braf_ii",
    "braf_iii",
    "fgf2",
    "igf1",
    "k_egf_egfr_egf_egfr_p",
    "k2off",
    "k_igf1_igf1r_igf1_igf1r_p",
    "k_nf1",
    "kcl_tra",
    "coef_shp2_activation_gab1",
    "coef_pi3k_activation_shp2",
    "koff1",
    "koff2",
    "koff3",
    "maxcell",
    "nf1_i",
    "k_fgf2_fgfr1_fgf2_fgfr1_p",
    "coef_shp2_activation_frs2",
    "coef_ras_activation_shp2",
    "coef_ras_activation_irs1",
    "coef_pi3k_activation_irs1",
    "coef_tumor_growth_erk",
    "coef_tumor_growth_mtor"
  )

  compartmentData <- list(
    depot = list(analyte = "trametinib (gut depot)", units = "nmol", specimen = "administration site", verified = TRUE),
    transit1 = list(
      analyte = "trametinib (absorption transit)",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "trametinib (central)", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "trametinib (peripheral)", units = "nmol", specimen = "plasma", verified = TRUE),
    EGFR = list(analyte = "EGFR", units = "relative level", specimen = "tumor", verified = TRUE),
    EGF_EGFR = list(analyte = "EGF:EGFR complex", units = "relative level", specimen = "tumor", verified = TRUE),
    EGF_EGFR_p = list(
      analyte = "phosphorylated EGF:EGFR complex",
      units = "relative level",
      specimen = "tumor",
      verified = TRUE
    ),
    IGF1R = list(analyte = "IGF1R", units = "relative level", specimen = "tumor", verified = TRUE),
    IGF1_IGF1R = list(analyte = "IGF1:IGF1R complex", units = "relative level", specimen = "tumor", verified = TRUE),
    IGF1_IGF1R_p = list(
      analyte = "phosphorylated IGF1:IGF1R complex",
      units = "relative level",
      specimen = "tumor",
      verified = TRUE
    ),
    FGFR1 = list(analyte = "FGFR1", units = "relative level", specimen = "tumor", verified = TRUE),
    FGF2_FGFR1 = list(analyte = "FGF2:FGFR1 complex", units = "relative level", specimen = "tumor", verified = TRUE),
    FGF2_FGFR1_p = list(
      analyte = "phosphorylated FGF2:FGFR1 complex",
      units = "relative level",
      specimen = "tumor",
      verified = TRUE
    ),
    FGFR1_Dimer_p = list(
      analyte = "autophosphorylated FGFR1 dimer",
      units = "relative level",
      specimen = "tumor",
      verified = TRUE
    ),
    FRS2 = list(analyte = "FRS2", units = "relative level", specimen = "tumor", verified = TRUE),
    FRS2_p = list(analyte = "phosphorylated FRS2", units = "relative level", specimen = "tumor", verified = TRUE),
    IRS1 = list(analyte = "IRS-1", units = "relative level", specimen = "tumor", verified = TRUE),
    IRS1_p = list(analyte = "phosphorylated IRS-1", units = "relative level", specimen = "tumor", verified = TRUE),
    SHP2 = list(analyte = "SHP2", units = "relative level", specimen = "tumor", verified = TRUE),
    SHP2_p = list(analyte = "phosphorylated SHP2", units = "relative level", specimen = "tumor", verified = TRUE),
    GAB1 = list(analyte = "GAB1", units = "relative level", specimen = "tumor", verified = TRUE),
    GAB1_p = list(analyte = "phosphorylated GAB1", units = "relative level", specimen = "tumor", verified = TRUE),
    RASGDP = list(analyte = "RAS-GDP (inactive)", units = "relative level", specimen = "tumor", verified = TRUE),
    RASGTP = list(analyte = "RAS-GTP (active)", units = "relative level", specimen = "tumor", verified = TRUE),
    NF1_a = list(analyte = "active NF1", units = "relative level", specimen = "tumor", verified = TRUE),
    CRAF = list(analyte = "CRAF", units = "relative level", specimen = "tumor", verified = TRUE),
    CRAF_p = list(analyte = "phosphorylated CRAF", units = "relative level", specimen = "tumor", verified = TRUE),
    MEK = list(analyte = "MEK", units = "relative level", specimen = "tumor", verified = TRUE),
    MEK_p = list(analyte = "phosphorylated MEK", units = "relative level", specimen = "tumor", verified = TRUE),
    ERK = list(analyte = "ERK", units = "relative level", specimen = "tumor", verified = TRUE),
    ERK_p = list(analyte = "phosphorylated ERK", units = "relative level", specimen = "tumor", verified = TRUE),
    PI3K = list(analyte = "PI3K", units = "relative level", specimen = "tumor", verified = TRUE),
    PI3K_p = list(analyte = "phosphorylated PI3K", units = "relative level", specimen = "tumor", verified = TRUE),
    AKT = list(analyte = "AKT", units = "relative level", specimen = "tumor", verified = TRUE),
    AKT_p = list(analyte = "phosphorylated AKT", units = "relative level", specimen = "tumor", verified = TRUE),
    mTOR = list(analyte = "mTOR", units = "relative level", specimen = "tumor", verified = TRUE),
    mTOR_p = list(analyte = "phosphorylated mTOR", units = "relative level", specimen = "tumor", verified = TRUE),
    cell = list(analyte = "viable tumour cell number", units = "cells", specimen = "tumor", verified = TRUE)
  )

  ini({
    # --- IGF1R/EGFR receptor turnover and ligand binding (ligands = 0 in vivo; arms quiescent, SBML default 1 retained) ---
    kon_igf1_igf1r <- fixed(1); label("kon2 (L/nmol/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    koff2 <- fixed(1); label("Koff2 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    k_igf1_igf1r_igf1_igf1r_p <- fixed(1); label("k2on (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    k2off <- fixed(1); label("k2off (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ksyn_igf1r <- fixed(1); label("ks2 (nmol/L/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    kdeg_igf1r <- fixed(1); label("kd2 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    kdeg_igf1_igf1r_p <- fixed(1); label("kd6p (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ksyn_egfr <- fixed(1); label("ks1 (nmol/L/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    kdeg_egfr <- fixed(1); label("kd1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    koff1 <- fixed(1); label("Koff1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    kon_egf_egfr <- fixed(1); label("kon1 (L/nmol/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    kdeg_egf_egfr_p <- fixed(1); label("kd1p (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    k_egf_egfr_egf_egfr_p <- fixed(1); label("k1on (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    koff_egf_egfr <- fixed(1); label("k1off (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- FGFR1 pathway (active in vivo via ligand-independent autophosphorylation) ---
    kon_fgf2_fgfr1 <- fixed(16.646); label("kon3 (L/nmol/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    koff3 <- fixed(257.760); label("Koff3 (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    k_fgf2_fgfr1_fgf2_fgfr1_p <- fixed(36.720); label("k3on (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    k3off <- fixed(19.872); label("k3off (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    kdeg_fgfr1 <- fixed(14.4); label("kd3 (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    ksyn_fgfr1 <- fixed((14.4*3.8)); label("ks3 (nmol/L/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    kdeg_fgf2_fgfr1_p <- fixed(28.080); label("kd3p (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    kon_fgfr1_dimer <- fixed(0.037); label("k4on (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    k4off <- fixed(198.72); label("k4off (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    kdeg_fgfr1_dimer_p <- fixed(28.080); label("kd4 (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    km_frs2_activation <- fixed((1/1)); label("km19 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    ic50_bgj398_fgfr1 <- fixed(1); label("km31 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- FRS2 / SHP2 / IRS1 adaptors ---
    kon_frs2 <- fixed(36.720); label("kon_FRS2 (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    koff_frs2 <- fixed(198.720); label("koff_FRS2 (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    kon_shp2 <- fixed(36.72); label("kon_SHP2 (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    koff_shp2 <- fixed(1987.2); label("koff_SHP2 (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    coef_shp2_activation_gab1 <- fixed(1); label("km2 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    coef_shp2_activation_frs2 <- fixed((1/1.05)); label("km20 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    km_shp2_activation <- fixed((1/10)); label("k2 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    kon_irs1 <- fixed(1); label("kon_IRS1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    koff_irs1 <- fixed(1); label("koff_IRS1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_irs1_activation <- fixed(1); label("km12 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- RAS cycling and NF1 feedback (RAS = 0 in vivo; class II drives MEK directly via BRAF_II) ---
    kon_ras_gdp <- fixed(1); label("kon_RAS_GDP (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    koff_ras_gtp <- fixed(1); label("koff_RAS_GTP (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    coef_ras_activation_shp2 <- fixed(1); label("km3 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    coef_ras_activation_irs1 <- fixed(1); label("km17 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_ras_activation <- fixed(1); label("k3 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_ras_inactivation_nf1 <- fixed(1); label("km4 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    k_nf1 <- fixed(1); label("k_nf1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    emax_nf1_activation <- fixed(1); label("k1 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    hill_nf1_activation <- fixed(1); label("n3 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_nf1_activation <- fixed(1); label("km8 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    kdeg_nf1_a <- fixed(1); label("kd7 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- CRAF (class III driver; inactive in class II) ---
    kon_craf <- fixed(1); label("kon_CRAF (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    koff_craf <- fixed(1); label("koff_CRAF (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_craf_activation_braf_iii <- fixed(1); label("km21 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_craf_activation_ras <- fixed(1); label("km32 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- MEK / ERK core (class-specific) ---
    kon_mek <- fixed(3.67E+02); label("kon_MEK (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    koff_mek <- fixed(5.52E+02); label("koff_MEK (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    km_mek_activation_braf_ii <- fixed(24.94); label("km15 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    kon_erk <- fixed(3.67E+02); label("kon_ERK (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    koff_erk <- fixed(2.34E+02); label("koff_ERK (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    km_erk_activation <- fixed((1/15)); label("km7 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    hill_erk_activation <- fixed(2); label("n2 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated

    # --- GAB1 ---
    kon_gab1 <- fixed(1); label("kon_GAB1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    koff_gab1 <- fixed(1); label("koff_GAB1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_gab1_activation <- fixed(1); label("km1 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- PI3K / AKT / mTOR ---
    kon_pi3k <- fixed(36.720); label("kon_PI3K (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    koff_pi3k <- fixed(1.99E+04); label("koff_PI3K (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    coef_pi3k_activation_shp2 <- fixed((1/1)); label("km9 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    coef_pi3k_activation_irs1 <- fixed((1/10)); label("km18 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    km_pi3k_activation <- fixed((1/1)); label("k5 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    km_pi3k_inactivation_pten <- fixed((1/0.01)); label("km10 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    kon_akt <- fixed(3.67); label("kon_AKT (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    koff_akt <- fixed(1.99E+03); label("koff_AKT (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    km_akt_activation <- fixed((1/20000)); label("km11 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    kon_mtor <- fixed(3.67); label("kon_mTOR (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    koff_mtor <- fixed(1.99E+02); label("koff_mTOR (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    km_mtor_activation <- fixed((1/3000)); label("km13 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated

    # --- Tumour growth / death (class-specific; mouse CDX calibration) ---
    kgrow_tumor_max <- fixed(0.11); label("umax (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    kdeath_tumor <- fixed(0.079); label("dmax (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    km_tumor_growth <- fixed(5e-13); label("km23 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    coef_tumor_growth_erk <- fixed(0.0006); label("w1 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    coef_tumor_growth_mtor <- fixed((1.5/30)); label("w2 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    hill_tumor_growth <- fixed(3); label("n4 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    maxcell <- fixed(1e+9); label("maxcell (cells)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated

    # --- Drug-target inhibition constants km (tumour-cell drug = 0.15 x plasma); only trametinib dosed here ---
    ic50_trametinib_mek <- fixed((1/6.5)); label("km24 (unitless)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    ic50_vemurafenib_mek <- fixed(1); label("km25 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ic50_dabrafenib_mek <- fixed(1); label("km26 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ic50_cobimetinib_mek <- fixed(1); label("km27 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ic50_encorafenib_mek <- fixed(1); label("km28 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ic50_ravoxertinib_erk <- fixed(1); label("km29 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ic50_ulixertinib_erk <- fixed(1); label("km30 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- Trametinib two-compartment PK (mouse; deposited run script) ---
    ka_tra1 <- fixed(4); label("ka_tra1 (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    ka_tra2 <- fixed(4); label("ka_tra2 (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    kcl_tra <- fixed(6000); label("kcl_tra (1/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    q_tra <- fixed(0.0926); label("Q_tra (L/day)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    vc <- fixed(0.001); label("Vc (L)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated
    vp_tra <- fixed(0.007); label("Vp_tra (L)") # deposited class II in-vivo run script (H1395/trametinib), = Table S1 class II where tabulated

    # --- Mutant BRAF drivers and boundary species (constant in this scenario) ---
    braf_ii <- fixed(37.45); label("BRAF_II (nM)") # class II mutant BRAF level; deposited class II run script initial amount 37.45
    braf_iii <- fixed(0); label("BRAF_III (nM)") # class III CRAF-driver BRAF; 0 in class II (deposited script does not set it)
    pten <- fixed(1); label("PTEN (nM)") # PTEN level; constant (catalyses PI3K dephosphorylation); SBML default 1
    nf1_i <- fixed(0); label("NF1_i (nM)") # inactive NF1 pool; 0 in vivo, so ERK->NF1 feedback is off
    conc_egf <- fixed(0); label("EGF (nM)") # EGF ligand; 0 in vivo (no exogenous ligand)
    igf1 <- fixed(0); label("IGF1 (nM)") # IGF1 ligand; 0 in vivo (no exogenous ligand)
    fgf2 <- fixed(0); label("FGF2 (nM)") # FGF2 ligand; 0 in vivo (no exogenous ligand)

    # --- Residual error (deterministic simulation model; the paper reports goodness of fit, no residual error) ---
    addSd_tumor_vol <- fixed(0); label("Additive residual SD on tumour volume (mm^3)") # simulation-only QSP model
  })

  model({
    # ================= Trametinib two-compartment oral PK (amount form; dose into depot) =================
    k12 <- q_tra / vc
    k21 <- q_tra / vp_tra
    d/dt(depot) <- -ka_tra1 * depot
    d/dt(transit1) <- ka_tra1 * depot - ka_tra2 * transit1
    d/dt(central) <- ka_tra2 * transit1 - kcl_tra * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # ================= Intratumoural drug levels (Kp = 0.15 x plasma; only trametinib dosed here) =================
    trametinib_tum <- 0.15 * Cc
    vemurafenib_tum <- 0
    cobimetinib_tum <- 0
    dabrafenib_tum <- 0
    encorafenib_tum <- 0
    ravoxertinib_tum <- 0
    ulixertinib_tum <- 0
    BGJ398_tum <- 0

    # ================= Intracellular signaling network (Hu 2026 Table S1 reactions; class II driver) =================
    d/dt(IGF1R) <- -(((kon_igf1_igf1r * igf1 * IGF1R) - (koff2 * IGF1_IGF1R)) ) -(kdeg_igf1r * IGF1R ) +(ksyn_igf1r )
    d/dt(IGF1_IGF1R) <- +(((kon_igf1_igf1r * igf1 * IGF1R) - (koff2 * IGF1_IGF1R)) ) -(((k_igf1_igf1r_igf1_igf1r_p * IGF1_IGF1R) - (k2off * IGF1_IGF1R_p)) )
    d/dt(IGF1_IGF1R_p) <- +(((k_igf1_igf1r_igf1_igf1r_p * IGF1_IGF1R) - (k2off * IGF1_IGF1R_p)) ) -(kdeg_igf1_igf1r_p * IGF1_IGF1R_p ) -(kon_irs1 * IRS1 * (IGF1_IGF1R_p / (km_irs1_activation + IGF1_IGF1R_p)) ) +(kon_irs1 * IRS1 * (IGF1_IGF1R_p / (km_irs1_activation + IGF1_IGF1R_p)) )
    d/dt(EGF_EGFR_p) <- -(kdeg_egf_egfr_p * EGF_EGFR_p ) +(((k_egf_egfr_egf_egfr_p * EGF_EGFR) - (koff_egf_egfr * EGF_EGFR_p)) ) -(kon_gab1 * GAB1 * (EGF_EGFR_p / (km_gab1_activation + EGF_EGFR_p)) ) +(kon_gab1 * GAB1 * (EGF_EGFR_p / (km_gab1_activation + EGF_EGFR_p)) )
    d/dt(EGF_EGFR) <- -(((k_egf_egfr_egf_egfr_p * EGF_EGFR) - (koff_egf_egfr * EGF_EGFR_p)) ) +(((kon_egf_egfr * conc_egf * EGFR) - (koff1 * EGF_EGFR)) )
    d/dt(EGFR) <- +(ksyn_egfr ) -(kdeg_egfr * EGFR ) -(((kon_egf_egfr * conc_egf * EGFR) - (koff1 * EGF_EGFR)) )
    d/dt(FGFR1) <- -(((kon_fgf2_fgfr1 * fgf2 * FGFR1) - (koff3 * FGF2_FGFR1)) ) +(ksyn_fgfr1 ) -(kdeg_fgfr1 * FGFR1 ) -(kon_fgfr1_dimer * FGFR1 * FGFR1 * (1 - (BGJ398_tum / (ic50_bgj398_fgfr1 + BGJ398_tum))) ) +(k4off * FGFR1_Dimer_p )
    d/dt(FGF2_FGFR1) <- +(((kon_fgf2_fgfr1 * fgf2 * FGFR1) - (koff3 * FGF2_FGFR1)) ) -(k_fgf2_fgfr1_fgf2_fgfr1_p * FGF2_FGFR1 ) +(k3off * FGF2_FGFR1_p )
    d/dt(FGF2_FGFR1_p) <- +(k_fgf2_fgfr1_fgf2_fgfr1_p * FGF2_FGFR1 ) -(kdeg_fgf2_fgfr1_p * FGF2_FGFR1_p ) -(kon_frs2 * FRS2 * ((FGF2_FGFR1_p + FGFR1_Dimer_p) / (km_frs2_activation + FGF2_FGFR1_p + FGFR1_Dimer_p)) ) +(kon_frs2 * FRS2 * ((FGF2_FGFR1_p + FGFR1_Dimer_p) / (km_frs2_activation + FGF2_FGFR1_p + FGFR1_Dimer_p)) ) -(k3off * FGF2_FGFR1_p )
    d/dt(FRS2) <- -(kon_frs2 * FRS2 * ((FGF2_FGFR1_p + FGFR1_Dimer_p) / (km_frs2_activation + FGF2_FGFR1_p + FGFR1_Dimer_p)) ) +(koff_frs2 * FRS2_p )
    d/dt(FRS2_p) <- +(kon_frs2 * FRS2 * ((FGF2_FGFR1_p + FGFR1_Dimer_p) / (km_frs2_activation + FGF2_FGFR1_p + FGFR1_Dimer_p)) ) -(kon_shp2 * SHP2 * (((GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2)) / (km_shp2_activation + (GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2))) ) +(kon_shp2 * SHP2 * (((GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2)) / (km_shp2_activation + (GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2))) ) -(koff_frs2 * FRS2_p )
    d/dt(IRS1_p) <- +(kon_irs1 * IRS1 * (IGF1_IGF1R_p / (km_irs1_activation + IGF1_IGF1R_p)) ) -(koff_irs1 * IRS1_p ) -(kon_ras_gdp * RASGDP * (((SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1)) / (km_ras_activation + (SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1))) ) +(kon_ras_gdp * RASGDP * (((SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1)) / (km_ras_activation + (SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1))) ) -(kon_pi3k * PI3K * ((((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1)) / (km_pi3k_activation + ((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1))) ) +(kon_pi3k * PI3K * ((((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1)) / (km_pi3k_activation + ((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1))) )
    d/dt(IRS1) <- -(kon_irs1 * IRS1 * (IGF1_IGF1R_p / (km_irs1_activation + IGF1_IGF1R_p)) ) +(koff_irs1 * IRS1_p )
    d/dt(SHP2) <- -(kon_shp2 * SHP2 * (((GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2)) / (km_shp2_activation + (GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2))) ) +(koff_shp2 * SHP2_p )
    d/dt(SHP2_p) <- +(kon_shp2 * SHP2 * (((GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2)) / (km_shp2_activation + (GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2))) ) -(koff_shp2 * SHP2_p ) -(kon_ras_gdp * RASGDP * (((SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1)) / (km_ras_activation + (SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1))) ) +(kon_ras_gdp * RASGDP * (((SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1)) / (km_ras_activation + (SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1))) ) -(kon_pi3k * PI3K * ((((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1)) / (km_pi3k_activation + ((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1))) ) +(kon_pi3k * PI3K * ((((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1)) / (km_pi3k_activation + ((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1))) )
    d/dt(RASGTP) <- -(koff_ras_gtp * RASGTP * (1 + (NF1_a / (km_ras_inactivation_nf1 + NF1_a))) ) +(kon_ras_gdp * RASGDP * (((SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1)) / (km_ras_activation + (SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1))) ) -(kon_craf * CRAF * (braf_iii / (km_craf_activation_braf_iii + braf_iii)) * (1 + (RASGTP / (km_craf_activation_ras + RASGTP))) ) +(kon_craf * CRAF * (braf_iii / (km_craf_activation_braf_iii + braf_iii)) * (1 + (RASGTP / (km_craf_activation_ras + RASGTP))) )
    d/dt(RASGDP) <- +(koff_ras_gtp * RASGTP * (1 + (NF1_a / (km_ras_inactivation_nf1 + NF1_a))) ) -(kon_ras_gdp * RASGDP * (((SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1)) / (km_ras_activation + (SHP2_p * coef_ras_activation_shp2) + (IRS1_p * coef_ras_activation_irs1))) )
    d/dt(NF1_a) <- -(koff_ras_gtp * RASGTP * (1 + (NF1_a / (km_ras_inactivation_nf1 + NF1_a))) ) +(koff_ras_gtp * RASGTP * (1 + (NF1_a / (km_ras_inactivation_nf1 + NF1_a))) ) +(k_nf1 * nf1_i * ((emax_nf1_activation * (ERK_p ^ hill_nf1_activation)) / (km_nf1_activation + (ERK_p ^ hill_nf1_activation))) ) -(kdeg_nf1_a * NF1_a )
    d/dt(MEK_p) <- -(koff_mek * MEK_p ) +(kon_mek * MEK * (braf_ii / (km_mek_activation_braf_ii + braf_ii)) * (1 - (trametinib_tum / (ic50_trametinib_mek + trametinib_tum))) * (1 - (cobimetinib_tum / (ic50_cobimetinib_mek + cobimetinib_tum))) * (1 - (vemurafenib_tum / (ic50_vemurafenib_mek + vemurafenib_tum))) * (1 - ((dabrafenib_tum ^ 1) / (ic50_dabrafenib_mek + (dabrafenib_tum ^ 1)))) * (1 - ((encorafenib_tum ^ 1) / (ic50_encorafenib_mek + (encorafenib_tum ^ 1)))) ) -(kon_erk * ERK * ((MEK_p ^ hill_erk_activation) / (km_erk_activation + (MEK_p ^ hill_erk_activation))) * (1 - (ravoxertinib_tum / (ic50_ravoxertinib_erk + ravoxertinib_tum))) * (1 - (ulixertinib_tum / (ic50_ulixertinib_erk + ulixertinib_tum))) ) +(kon_erk * ERK * ((MEK_p ^ hill_erk_activation) / (km_erk_activation + (MEK_p ^ hill_erk_activation))) * (1 - (ravoxertinib_tum / (ic50_ravoxertinib_erk + ravoxertinib_tum))) * (1 - (ulixertinib_tum / (ic50_ulixertinib_erk + ulixertinib_tum))) )
    d/dt(MEK) <- +(koff_mek * MEK_p ) -(kon_mek * MEK * (braf_ii / (km_mek_activation_braf_ii + braf_ii)) * (1 - (trametinib_tum / (ic50_trametinib_mek + trametinib_tum))) * (1 - (cobimetinib_tum / (ic50_cobimetinib_mek + cobimetinib_tum))) * (1 - (vemurafenib_tum / (ic50_vemurafenib_mek + vemurafenib_tum))) * (1 - ((dabrafenib_tum ^ 1) / (ic50_dabrafenib_mek + (dabrafenib_tum ^ 1)))) * (1 - ((encorafenib_tum ^ 1) / (ic50_encorafenib_mek + (encorafenib_tum ^ 1)))) )
    d/dt(ERK) <- -(kon_erk * ERK * ((MEK_p ^ hill_erk_activation) / (km_erk_activation + (MEK_p ^ hill_erk_activation))) * (1 - (ravoxertinib_tum / (ic50_ravoxertinib_erk + ravoxertinib_tum))) * (1 - (ulixertinib_tum / (ic50_ulixertinib_erk + ulixertinib_tum))) ) +(koff_erk * ERK_p )
    d/dt(ERK_p) <- +(kon_erk * ERK * ((MEK_p ^ hill_erk_activation) / (km_erk_activation + (MEK_p ^ hill_erk_activation))) * (1 - (ravoxertinib_tum / (ic50_ravoxertinib_erk + ravoxertinib_tum))) * (1 - (ulixertinib_tum / (ic50_ulixertinib_erk + ulixertinib_tum))) ) -(koff_erk * ERK_p ) -(kgrow_tumor_max * (((((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth) / (km_tumor_growth + (((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth))) + 0) * (1 - (cell / maxcell)) * cell ) +(kgrow_tumor_max * (((((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth) / (km_tumor_growth + (((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth))) + 0) * (1 - (cell / maxcell)) * cell ) -(k_nf1 * nf1_i * ((emax_nf1_activation * (ERK_p ^ hill_nf1_activation)) / (km_nf1_activation + (ERK_p ^ hill_nf1_activation))) ) +(k_nf1 * nf1_i * ((emax_nf1_activation * (ERK_p ^ hill_nf1_activation)) / (km_nf1_activation + (ERK_p ^ hill_nf1_activation))) )
    d/dt(cell) <- +(kgrow_tumor_max * (((((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth) / (km_tumor_growth + (((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth))) + 0) * (1 - (cell / maxcell)) * cell ) -(kdeath_tumor * cell )
    d/dt(mTOR_p) <- -(kgrow_tumor_max * (((((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth) / (km_tumor_growth + (((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth))) + 0) * (1 - (cell / maxcell)) * cell ) +(kgrow_tumor_max * (((((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth) / (km_tumor_growth + (((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth))) + 0) * (1 - (cell / maxcell)) * cell ) -(koff_mtor * mTOR_p ) +(kon_mtor * mTOR * ((AKT_p ^ 2) / (km_mtor_activation + (AKT_p ^ 2))) )
    d/dt(mTOR) <- +(koff_mtor * mTOR_p ) -(kon_mtor * mTOR * ((AKT_p ^ 2) / (km_mtor_activation + (AKT_p ^ 2))) )
    d/dt(AKT) <- -(kon_akt * AKT * ((PI3K_p ^ 0.5) / (km_akt_activation + (PI3K_p ^ 0.5))) ) +(koff_akt * AKT_p )
    d/dt(AKT_p) <- -(kon_mtor * mTOR * ((AKT_p ^ 2) / (km_mtor_activation + (AKT_p ^ 2))) ) +(kon_mtor * mTOR * ((AKT_p ^ 2) / (km_mtor_activation + (AKT_p ^ 2))) ) +(kon_akt * AKT * ((PI3K_p ^ 0.5) / (km_akt_activation + (PI3K_p ^ 0.5))) ) -(koff_akt * AKT_p )
    d/dt(CRAF_p) <- -(kon_mek * MEK * (braf_ii / (km_mek_activation_braf_ii + braf_ii)) * (1 - (trametinib_tum / (ic50_trametinib_mek + trametinib_tum))) * (1 - (cobimetinib_tum / (ic50_cobimetinib_mek + cobimetinib_tum))) * (1 - (vemurafenib_tum / (ic50_vemurafenib_mek + vemurafenib_tum))) * (1 - ((dabrafenib_tum ^ 1) / (ic50_dabrafenib_mek + (dabrafenib_tum ^ 1)))) * (1 - ((encorafenib_tum ^ 1) / (ic50_encorafenib_mek + (encorafenib_tum ^ 1)))) ) +(kon_mek * MEK * (braf_ii / (km_mek_activation_braf_ii + braf_ii)) * (1 - (trametinib_tum / (ic50_trametinib_mek + trametinib_tum))) * (1 - (cobimetinib_tum / (ic50_cobimetinib_mek + cobimetinib_tum))) * (1 - (vemurafenib_tum / (ic50_vemurafenib_mek + vemurafenib_tum))) * (1 - ((dabrafenib_tum ^ 1) / (ic50_dabrafenib_mek + (dabrafenib_tum ^ 1)))) * (1 - ((encorafenib_tum ^ 1) / (ic50_encorafenib_mek + (encorafenib_tum ^ 1)))) ) +(kon_craf * CRAF * (braf_iii / (km_craf_activation_braf_iii + braf_iii)) * (1 + (RASGTP / (km_craf_activation_ras + RASGTP))) ) -(koff_craf * CRAF_p )
    d/dt(PI3K_p) <- -(kon_akt * AKT * ((PI3K_p ^ 0.5) / (km_akt_activation + (PI3K_p ^ 0.5))) ) +(kon_akt * AKT * ((PI3K_p ^ 0.5) / (km_akt_activation + (PI3K_p ^ 0.5))) ) -(koff_pi3k * PI3K_p * (pten / (km_pi3k_inactivation_pten + pten)) ) +(kon_pi3k * PI3K * ((((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1)) / (km_pi3k_activation + ((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1))) )
    d/dt(PI3K) <- +(koff_pi3k * PI3K_p * (pten / (km_pi3k_inactivation_pten + pten)) ) -(kon_pi3k * PI3K * ((((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1)) / (km_pi3k_activation + ((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1))) )
    d/dt(GAB1_p) <- -(kon_shp2 * SHP2 * (((GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2)) / (km_shp2_activation + (GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2))) ) +(kon_shp2 * SHP2 * (((GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2)) / (km_shp2_activation + (GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2))) ) +(kon_gab1 * GAB1 * (EGF_EGFR_p / (km_gab1_activation + EGF_EGFR_p)) ) -(koff_gab1 * GAB1_p )
    d/dt(GAB1) <- -(kon_gab1 * GAB1 * (EGF_EGFR_p / (km_gab1_activation + EGF_EGFR_p)) ) +(koff_gab1 * GAB1_p )
    d/dt(FGFR1_Dimer_p) <- -(kon_frs2 * FRS2 * ((FGF2_FGFR1_p + FGFR1_Dimer_p) / (km_frs2_activation + FGF2_FGFR1_p + FGFR1_Dimer_p)) ) +(kon_frs2 * FRS2 * ((FGF2_FGFR1_p + FGFR1_Dimer_p) / (km_frs2_activation + FGF2_FGFR1_p + FGFR1_Dimer_p)) ) +(kon_fgfr1_dimer * FGFR1 * FGFR1 * (1 - (BGJ398_tum / (ic50_bgj398_fgfr1 + BGJ398_tum))) ) -(kdeg_fgfr1_dimer_p * FGFR1_Dimer_p ) -(k4off * FGFR1_Dimer_p )
    d/dt(CRAF) <- -(kon_craf * CRAF * (braf_iii / (km_craf_activation_braf_iii + braf_iii)) * (1 + (RASGTP / (km_craf_activation_ras + RASGTP))) ) +(koff_craf * CRAF_p )


    # ================= Tumour outputs =================
    tumor_vol <- cell / 5e8 * 1000
    tumor_diam <- (6 * tumor_vol / pi)^(1 / 3)

    # ================= Initial conditions (deposited class II NCI-H1395 scenario) =================
    FGFR1(0) <- 3.8
    FGFR1_Dimer_p(0) <- 0.0023
    FRS2(0) <- 1
    FRS2_p(0) <- 4.3e-4
    SHP2(0) <- 1
    SHP2_p(0) <- 7.53e-5
    MEK(0) <- 0.7149
    MEK_p(0) <- 0.2851
    ERK(0) <- 0.5262
    ERK_p(0) <- 0.4738
    PI3K(0) <- 1
    AKT(0) <- 1
    mTOR(0) <- 1
    cell(0) <- 1e8

    # ================= Observations =================
    tumor_vol ~ add(addSd_tumor_vol)
  })
}
