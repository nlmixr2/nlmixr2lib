Hu_2026_vemurafenib_qsp <- function() {
  description <- "QSP (preclinical, mouse HCC364 cell-derived xenograft). Class I BRAF-mutant NSCLC quantitative systems pharmacology model from Hu 2026, encoded from the authors' deposited MATLAB SimBiology model (Zenodo). A 34-state intracellular signaling network couples EGFR, FGFR1 and IGF1R receptor-tyrosine-kinase inputs through the RAS/RAF/MEK/ERK (MAPK) and PI3K/AKT/mTOR cascades (mass-action and Hill-type kinetics); class I mutant BRAF drives MEK phosphorylation directly. Phosphorylated ERK and mTOR drive a logistic tumour-cell-number state (net growth minus death), reported as tumour volume (mm3). The RAF inhibitor vemurafenib is given by a two-compartment oral PK model; the intratumoural drug level is a fixed fraction (Kp 0.15) of plasma and inhibits MEK phosphorylation. Parameterised to the class I HCC364 CDX scenario and reproduces the vemurafenib tumour-growth-inhibition curves of Figure 5E. In vivo ligand concentrations (EGF, IGF1, FGF2) are zero, so the receptor-ligand arms are quiescent and FGFR1 signals via ligand-independent autophosphorylation."
  reference <- "Hu Y, et al. (2026). Quantitative systems pharmacology modeling of class I-III BRAF-mutant NSCLC enables subgroup treatment analysis and combination therapy design. iScience. doi:10.1016/j.isci.2026.117854. Model structure and parameter values encoded from the authors' deposited runnable MATLAB SimBiology code (Zenodo, doi:10.5281/zenodo.20852473): the full set of reactions, species fluxes and parameters is Table S1 of the supplement, and the as-run class I in-vivo values are run_BRAF_I_TGI_Vemurafenib.m."
  vignette <- "Hu_2026_brafNsclc_qsp"

  units <- list(
    time = "day",
    dosing = "nmol (amount dosed into the vemurafenib depot)",
    concentration = "Cc is the vemurafenib plasma concentration (dose amount / Vc); tumour_vol is tumour volume in mm3; signaling species are relative protein levels (nmol/L in the authors' model, normalised arms)"
  )

  dosing <- c("depot")

  population <- list(
    species = "mouse (BALB/c nude; HCC364 cell-derived xenograft)",
    disease_state = "class I BRAF-mutant (BRAF V600E) non-small cell lung cancer, cell-derived xenograft",
    n_subjects = NA_integer_,
    dose_range = "vemurafenib 125 mg/kg oral twice daily (5100 nmol per dose in the deposited scenario); control = no drug",
    notes = "Preclinical tumour-growth-inhibition scenario (Hu 2026 Figure 5E). The weight of a mouse was taken as ~20 g to convert mg/kg doses to amounts. Tumours were allowed to reach a starting volume before dosing; maximum tumour volume capped at 2000 mm3 in the source study."
  )

  # Non-canonical QSP states (intracellular signaling species and the tumour-cell state).
  # The vemurafenib PK uses canonical depot/central/peripheral1 plus one transit compartment.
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
    "braf_i",
    "braf_iii",
    "fgf2",
    "igf1",
    "k_egf_egfr_egf_egfr_p",
    "k2off",
    "k_igf1_igf1r_igf1_igf1r_p",
    "k_nf1",
    "kcl_vem",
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
    depot = list(
      analyte = "vemurafenib (gut depot)",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "vemurafenib (absorption transit)",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "vemurafenib (central)", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vemurafenib (peripheral)", units = "nmol", specimen = "plasma", verified = TRUE),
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
    kon_fgf2_fgfr1 <- fixed(16.646); label("kon3 (L/nmol/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    koff3 <- fixed(257.760); label("Koff3 (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    k_fgf2_fgfr1_fgf2_fgfr1_p <- fixed(36.720); label("k3on (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    k3off <- fixed(19.872); label("k3off (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    kdeg_fgfr1 <- fixed(14.4); label("kd3 (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    ksyn_fgfr1 <- fixed((14.4*14.5)); label("ks3 (nmol/L/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    kdeg_fgf2_fgfr1_p <- fixed(28.080); label("kd3p (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    kon_fgfr1_dimer <- fixed(0.037); label("k4on (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    k4off <- fixed(198.72); label("k4off (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    kdeg_fgfr1_dimer_p <- fixed(28.080); label("kd4 (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    km_frs2_activation <- fixed((1/1)); label("km19 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    ic50_bgj398_fgfr1 <- fixed(1); label("km31 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- FRS2 / SHP2 / IRS1 adaptors ---
    kon_frs2 <- fixed(36.720); label("kon_FRS2 (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    koff_frs2 <- fixed(198.720); label("koff_FRS2 (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    kon_shp2 <- fixed(36.72); label("kon_SHP2 (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    koff_shp2 <- fixed(1987.2); label("koff_SHP2 (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    coef_shp2_activation_gab1 <- fixed(1); label("km2 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    coef_shp2_activation_frs2 <- fixed((1/1.05)); label("km20 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    km_shp2_activation <- fixed((1/10)); label("k2 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    kon_irs1 <- fixed(1); label("kon_IRS1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    koff_irs1 <- fixed(1); label("koff_IRS1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_irs1_activation <- fixed(1); label("km12 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- RAS cycling and NF1 feedback (RAS = 0 in vivo; class I drives MEK directly via BRAF_I) ---
    kon_ras_gdp <- fixed(1); label("kon_RAS_GDP (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    koff_ras_gtp <- fixed(1); label("koff_RAS_GTP (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    coef_ras_activation_shp2 <- fixed((1/0.001)); label("km3 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    coef_ras_activation_irs1 <- fixed(1); label("km17 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_ras_activation <- fixed(1); label("k3 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_ras_inactivation_nf1 <- fixed(1); label("km4 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    k_nf1 <- fixed(1); label("k_nf1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    emax_nf1_activation <- fixed(1); label("k1 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    hill_nf1_activation <- fixed(1); label("n3 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_nf1_activation <- fixed(1); label("km8 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    kdeg_nf1_a <- fixed(1); label("kd7 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- CRAF (class III driver; inactive in class I) ---
    kon_craf <- fixed(1); label("kon_CRAF (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    koff_craf <- fixed(1); label("koff_CRAF (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_craf_activation_braf_iii <- fixed(1); label("km21 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_craf_activation_ras <- fixed(1); label("km32 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- MEK / ERK core (class-specific) ---
    kon_mek <- fixed(1.84E+02); label("kon_MEK (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    koff_mek <- fixed(1.32E+04); label("koff_MEK (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    km_mek_activation_braf_i <- fixed(0.001); label("km14 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    kon_erk <- fixed(3.67E+02); label("kon_ERK (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    koff_erk <- fixed(3.97E+03); label("koff_ERK (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    km_erk_activation <- fixed((1/25)); label("km7 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    hill_erk_activation <- fixed(1.2); label("n2 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated

    # --- GAB1 ---
    kon_gab1 <- fixed(1); label("kon_GAB1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    koff_gab1 <- fixed(1); label("koff_GAB1 (1/day)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    km_gab1_activation <- fixed(1); label("km1 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- PI3K / AKT / mTOR ---
    kon_pi3k <- fixed(36.720); label("kon_PI3K (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    koff_pi3k <- fixed(1.99E+04); label("koff_PI3K (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    coef_pi3k_activation_shp2 <- fixed((1/1)); label("km9 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    coef_pi3k_activation_irs1 <- fixed((1/10)); label("km18 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    km_pi3k_activation <- fixed((1/1)); label("k5 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    km_pi3k_inactivation_pten <- fixed((1/0.01)); label("km10 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    kon_akt <- fixed(3.67); label("kon_AKT (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    koff_akt <- fixed(1.99E+03); label("koff_AKT (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    km_akt_activation <- fixed((1/20000)); label("km11 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    kon_mtor <- fixed(3.67); label("kon_mTOR (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    koff_mtor <- fixed(1.99E+02); label("koff_mTOR (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    km_mtor_activation <- fixed((1/3000)); label("km13 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated

    # --- Tumour growth / death (class-specific; mouse CDX calibration) ---
    kgrow_tumor_max <- fixed(0.125); label("umax (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    kdeath_tumor <- fixed(0.001); label("dmax (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    km_tumor_growth <- fixed(1e-15); label("km23 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    coef_tumor_growth_erk <- fixed(0.003); label("w1 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    coef_tumor_growth_mtor <- fixed((1.5/11000)); label("w2 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    hill_tumor_growth <- fixed(3); label("n4 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    maxcell <- fixed(2e+9); label("maxcell (cells)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated

    # --- Drug-target inhibition constants km (tumour-cell drug = 0.15 x plasma); only vemurafenib dosed here ---
    ic50_trametinib_mek <- fixed(1); label("km24 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ic50_vemurafenib_mek <- fixed((1/0.0003)); label("km25 (unitless)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    ic50_dabrafenib_mek <- fixed(1); label("km26 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ic50_cobimetinib_mek <- fixed(1); label("km27 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ic50_encorafenib_mek <- fixed(1); label("km28 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ic50_ravoxertinib_erk <- fixed(1); label("km29 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)
    ic50_ulixertinib_erk <- fixed(1); label("km30 (unitless)") # SBML default 1 (not set in the deposited in-vivo script; term carries zero flux in this scenario)

    # --- Vemurafenib two-compartment PK (mouse; deposited run script) ---
    ka_vem1 <- fixed(12); label("ka_vem1 (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    ka_vem2 <- fixed(15); label("ka_vem2 (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    kcl_vem <- fixed(320); label("kcl_vem (1/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    q_vem <- fixed(0.0926); label("Q_vem (L/day)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    vc <- fixed(0.001); label("Vc (L)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated
    vp_vem <- fixed(0.007); label("Vp_vem (L)") # deposited class I in-vivo run script (HCC364/vemurafenib), = Table S1 class I where tabulated

    # --- Mutant BRAF drivers and boundary species (constant in this scenario) ---
    braf_i <- fixed(37.45); label("BRAF_I (nM)") # class I mutant BRAF level; deposited class I run script initial amount 37.45
    braf_iii <- fixed(0); label("BRAF_III (nM)") # class III CRAF-driver BRAF; 0 in class I (deposited script does not set it)
    pten <- fixed(1); label("PTEN (nM)") # PTEN level; deposited class I run script 1 (constant; catalyses PI3K dephosphorylation)
    nf1_i <- fixed(0); label("NF1_i (nM)") # inactive NF1 pool; 0 in vivo (not set in the deposited script), so ERK->NF1 feedback is off
    conc_egf <- fixed(0); label("EGF (nM)") # EGF ligand; 0 in vivo (no exogenous ligand)
    igf1 <- fixed(0); label("IGF1 (nM)") # IGF1 ligand; 0 in vivo (no exogenous ligand)
    fgf2 <- fixed(0); label("FGF2 (nM)") # FGF2 ligand; 0 in vivo (no exogenous ligand)

    # --- Residual error (deterministic simulation model; the paper reports goodness of fit, no residual error) ---
    addSd_tumor_vol <- fixed(0); label("Additive residual SD on tumour volume (mm^3)") # simulation-only QSP model
  })

  model({
    # ================= Mutant-BRAF / boundary constants pulled from ini =================
    # (BRAF_I, BRAF_III, PTEN, NF1_i, EGF, IGF1, FGF2 are fixed inputs)

    # ================= Vemurafenib two-compartment oral PK (amount form; dose into depot) =================
    # SimBiology reaction rates ka*species*Vc divide by compartment volume to give these amount-rate constants;
    # kcl_vem is the elimination rate constant and Q_vem/Vc, Q_vem/Vp_vem the distribution micro-constants.
    k12 <- q_vem / vc
    k21 <- q_vem / vp_vem
    d/dt(depot) <- -ka_vem1 * depot
    d/dt(transit1) <- ka_vem1 * depot - ka_vem2 * transit1
    d/dt(central) <- ka_vem2 * transit1 - kcl_vem * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # ================= Intratumoural drug levels (Kp = 0.15 x plasma; only vemurafenib dosed here) =================
    vemurafenib_tum <- 0.15 * Cc
    trametinib_tum <- 0
    cobimetinib_tum <- 0
    dabrafenib_tum <- 0
    encorafenib_tum <- 0
    ravoxertinib_tum <- 0
    ulixertinib_tum <- 0
    BGJ398_tum <- 0

    # ================= Intracellular signaling network (Hu 2026 Table S1 reactions) =================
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
    d/dt(MEK_p) <- -(koff_mek * MEK_p ) +(kon_mek * MEK * (braf_i / (km_mek_activation_braf_i + braf_i)) * (1 - (trametinib_tum / (ic50_trametinib_mek + trametinib_tum))) * (1 - (cobimetinib_tum / (ic50_cobimetinib_mek + cobimetinib_tum))) * (1 - (vemurafenib_tum / (ic50_vemurafenib_mek + vemurafenib_tum))) * (1 - ((dabrafenib_tum ^ 1) / (ic50_dabrafenib_mek + (dabrafenib_tum ^ 1)))) * (1 - ((encorafenib_tum ^ 1) / (ic50_encorafenib_mek + (encorafenib_tum ^ 1)))) ) -(kon_erk * ERK * ((MEK_p ^ hill_erk_activation) / (km_erk_activation + (MEK_p ^ hill_erk_activation))) * (1 - (ravoxertinib_tum / (ic50_ravoxertinib_erk + ravoxertinib_tum))) * (1 - (ulixertinib_tum / (ic50_ulixertinib_erk + ulixertinib_tum))) ) +(kon_erk * ERK * ((MEK_p ^ hill_erk_activation) / (km_erk_activation + (MEK_p ^ hill_erk_activation))) * (1 - (ravoxertinib_tum / (ic50_ravoxertinib_erk + ravoxertinib_tum))) * (1 - (ulixertinib_tum / (ic50_ulixertinib_erk + ulixertinib_tum))) )
    d/dt(MEK) <- +(koff_mek * MEK_p ) -(kon_mek * MEK * (braf_i / (km_mek_activation_braf_i + braf_i)) * (1 - (trametinib_tum / (ic50_trametinib_mek + trametinib_tum))) * (1 - (cobimetinib_tum / (ic50_cobimetinib_mek + cobimetinib_tum))) * (1 - (vemurafenib_tum / (ic50_vemurafenib_mek + vemurafenib_tum))) * (1 - ((dabrafenib_tum ^ 1) / (ic50_dabrafenib_mek + (dabrafenib_tum ^ 1)))) * (1 - ((encorafenib_tum ^ 1) / (ic50_encorafenib_mek + (encorafenib_tum ^ 1)))) )
    d/dt(ERK) <- -(kon_erk * ERK * ((MEK_p ^ hill_erk_activation) / (km_erk_activation + (MEK_p ^ hill_erk_activation))) * (1 - (ravoxertinib_tum / (ic50_ravoxertinib_erk + ravoxertinib_tum))) * (1 - (ulixertinib_tum / (ic50_ulixertinib_erk + ulixertinib_tum))) ) +(koff_erk * ERK_p )
    d/dt(ERK_p) <- +(kon_erk * ERK * ((MEK_p ^ hill_erk_activation) / (km_erk_activation + (MEK_p ^ hill_erk_activation))) * (1 - (ravoxertinib_tum / (ic50_ravoxertinib_erk + ravoxertinib_tum))) * (1 - (ulixertinib_tum / (ic50_ulixertinib_erk + ulixertinib_tum))) ) -(koff_erk * ERK_p ) -(kgrow_tumor_max * (((((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth) / (km_tumor_growth + (((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth))) + 0) * (1 - (cell / maxcell)) * cell ) +(kgrow_tumor_max * (((((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth) / (km_tumor_growth + (((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth))) + 0) * (1 - (cell / maxcell)) * cell ) -(k_nf1 * nf1_i * ((emax_nf1_activation * (ERK_p ^ hill_nf1_activation)) / (km_nf1_activation + (ERK_p ^ hill_nf1_activation))) ) +(k_nf1 * nf1_i * ((emax_nf1_activation * (ERK_p ^ hill_nf1_activation)) / (km_nf1_activation + (ERK_p ^ hill_nf1_activation))) )
    d/dt(cell) <- +(kgrow_tumor_max * (((((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth) / (km_tumor_growth + (((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth))) + 0) * (1 - (cell / maxcell)) * cell ) -(kdeath_tumor * cell )
    d/dt(mTOR_p) <- -(kgrow_tumor_max * (((((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth) / (km_tumor_growth + (((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth))) + 0) * (1 - (cell / maxcell)) * cell ) +(kgrow_tumor_max * (((((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth) / (km_tumor_growth + (((coef_tumor_growth_erk * ERK_p) + (coef_tumor_growth_mtor * mTOR_p)) ^ hill_tumor_growth))) + 0) * (1 - (cell / maxcell)) * cell ) -(koff_mtor * mTOR_p ) +(kon_mtor * mTOR * ((AKT_p ^ 2) / (km_mtor_activation + (AKT_p ^ 2))) )
    d/dt(mTOR) <- +(koff_mtor * mTOR_p ) -(kon_mtor * mTOR * ((AKT_p ^ 2) / (km_mtor_activation + (AKT_p ^ 2))) )
    d/dt(AKT) <- -(kon_akt * AKT * ((PI3K_p ^ 0.5) / (km_akt_activation + (PI3K_p ^ 0.5))) ) +(koff_akt * AKT_p )
    d/dt(AKT_p) <- -(kon_mtor * mTOR * ((AKT_p ^ 2) / (km_mtor_activation + (AKT_p ^ 2))) ) +(kon_mtor * mTOR * ((AKT_p ^ 2) / (km_mtor_activation + (AKT_p ^ 2))) ) +(kon_akt * AKT * ((PI3K_p ^ 0.5) / (km_akt_activation + (PI3K_p ^ 0.5))) ) -(koff_akt * AKT_p )
    d/dt(CRAF_p) <- -(kon_mek * MEK * (braf_i / (km_mek_activation_braf_i + braf_i)) * (1 - (trametinib_tum / (ic50_trametinib_mek + trametinib_tum))) * (1 - (cobimetinib_tum / (ic50_cobimetinib_mek + cobimetinib_tum))) * (1 - (vemurafenib_tum / (ic50_vemurafenib_mek + vemurafenib_tum))) * (1 - ((dabrafenib_tum ^ 1) / (ic50_dabrafenib_mek + (dabrafenib_tum ^ 1)))) * (1 - ((encorafenib_tum ^ 1) / (ic50_encorafenib_mek + (encorafenib_tum ^ 1)))) ) +(kon_mek * MEK * (braf_i / (km_mek_activation_braf_i + braf_i)) * (1 - (trametinib_tum / (ic50_trametinib_mek + trametinib_tum))) * (1 - (cobimetinib_tum / (ic50_cobimetinib_mek + cobimetinib_tum))) * (1 - (vemurafenib_tum / (ic50_vemurafenib_mek + vemurafenib_tum))) * (1 - ((dabrafenib_tum ^ 1) / (ic50_dabrafenib_mek + (dabrafenib_tum ^ 1)))) * (1 - ((encorafenib_tum ^ 1) / (ic50_encorafenib_mek + (encorafenib_tum ^ 1)))) ) +(kon_craf * CRAF * (braf_iii / (km_craf_activation_braf_iii + braf_iii)) * (1 + (RASGTP / (km_craf_activation_ras + RASGTP))) ) -(koff_craf * CRAF_p )
    d/dt(PI3K_p) <- -(kon_akt * AKT * ((PI3K_p ^ 0.5) / (km_akt_activation + (PI3K_p ^ 0.5))) ) +(kon_akt * AKT * ((PI3K_p ^ 0.5) / (km_akt_activation + (PI3K_p ^ 0.5))) ) -(koff_pi3k * PI3K_p * (pten / (km_pi3k_inactivation_pten + pten)) ) +(kon_pi3k * PI3K * ((((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1)) / (km_pi3k_activation + ((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1))) )
    d/dt(PI3K) <- +(koff_pi3k * PI3K_p * (pten / (km_pi3k_inactivation_pten + pten)) ) -(kon_pi3k * PI3K * ((((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1)) / (km_pi3k_activation + ((SHP2_p ^ 1) * coef_pi3k_activation_shp2) + (IRS1_p * coef_pi3k_activation_irs1))) )
    d/dt(GAB1_p) <- -(kon_shp2 * SHP2 * (((GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2)) / (km_shp2_activation + (GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2))) ) +(kon_shp2 * SHP2 * (((GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2)) / (km_shp2_activation + (GAB1_p * coef_shp2_activation_gab1) + (FRS2_p * coef_shp2_activation_frs2))) ) +(kon_gab1 * GAB1 * (EGF_EGFR_p / (km_gab1_activation + EGF_EGFR_p)) ) -(koff_gab1 * GAB1_p )
    d/dt(GAB1) <- -(kon_gab1 * GAB1 * (EGF_EGFR_p / (km_gab1_activation + EGF_EGFR_p)) ) +(koff_gab1 * GAB1_p )
    d/dt(FGFR1_Dimer_p) <- -(kon_frs2 * FRS2 * ((FGF2_FGFR1_p + FGFR1_Dimer_p) / (km_frs2_activation + FGF2_FGFR1_p + FGFR1_Dimer_p)) ) +(kon_frs2 * FRS2 * ((FGF2_FGFR1_p + FGFR1_Dimer_p) / (km_frs2_activation + FGF2_FGFR1_p + FGFR1_Dimer_p)) ) +(kon_fgfr1_dimer * FGFR1 * FGFR1 * (1 - (BGJ398_tum / (ic50_bgj398_fgfr1 + BGJ398_tum))) ) -(kdeg_fgfr1_dimer_p * FGFR1_Dimer_p ) -(k4off * FGFR1_Dimer_p )
    d/dt(CRAF) <- -(kon_craf * CRAF * (braf_iii / (km_craf_activation_braf_iii + braf_iii)) * (1 + (RASGTP / (km_craf_activation_ras + RASGTP))) ) +(koff_craf * CRAF_p )


    # ================= Tumour outputs =================
    tumor_vol <- cell / 5e8 * 1000
    tumor_diam <- (6 * tumor_vol / pi)^(1 / 3)

    # ================= Initial conditions (deposited class I HCC364 scenario) =================
    FGFR1(0) <- 14.5
    FGFR1_Dimer_p(0) <- 0.034
    FRS2(0) <- 0.994
    FRS2_p(0) <- 0.006
    SHP2(0) <- 0.999
    SHP2_p(0) <- 0.001
    MEK(0) <- 0.986
    MEK_p(0) <- 0.014
    ERK(0) <- 0.9886
    ERK_p(0) <- 0.0114
    PI3K(0) <- 1
    AKT(0) <- 1
    mTOR(0) <- 1
    cell(0) <- 7.2e7

    # ================= Observations =================
    tumor_vol ~ add(addSd_tumor_vol)
  })
}
