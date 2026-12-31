Hu_2022_mAb_pbpk <- function() {
  description <- "PBPK (whole-body, ADAPT 5). Platform physiologically based pharmacokinetic model for intravenously administered IgG monoclonal antibodies (mAbs) in a 70 kg adult human, with competition between the mAb and endogenous IgG for FcRn in three pH-specific endothelial endosomal sub-compartments (early pH 7.4, late pH 6.0, recycling pH 7.4), two-pore (small/large pore) paracellular convection and diffusion, a lumped lymph node and lymphatic vessel, and a skin/muscle peripheral sampling site. Nine organs (lung, heart, liver, spleen, GI tract, kidney, muscle, skin, other) and 179 ODE states. The three antibody-specific inputs are predicted from in vitro physicochemical assays: the pinocytosis scale factor Spino and the diffusion-convection scale factor Sdiff-conv from heparin-column relative retention time (Hep_RT), and the pH 6.0 FcRn dissociation constant Kd6.0 from human-FcRn-column relative retention time (hFcRn_RT); molecular weight sets the two-pore transport terms. Log-normal between-antibody uncertainty on Spino and Sdiff-conv reproduces the paper's population simulations. Defaults are trastuzumab (Hep_RT 0.66, hFcRn_RT 0.46, MW 148 kDa)."
  reference <- paste(
    "Hu S, Datta-Mannan A, D'Argenio DZ. Physiologically based modeling to",
    "predict monoclonal antibody pharmacokinetics in humans from in vitro",
    "physiochemical properties. MAbs. 2022;14(1):2056944.",
    "doi:10.1080/19420862.2022.2056944. PMID 35491902. PMCID PMC9067474.",
    "Full equation set in the Supplemental Material (S5) and remaining",
    "parameters in S6. Two-pore parameter formulas, the lymph node and",
    "lymphatic vessel equations and the IgG pH 6.0 FcRn association rate are",
    "inherited, as the paper states, from Hu S, D'Argenio DZ. Predicting",
    "monoclonal antibody pharmacokinetics following subcutaneous",
    "administration via whole-body physiologically-based modeling. J",
    "Pharmacokinet Pharmacodyn. 2020;47(5):385-409.",
    "doi:10.1007/s10928-020-09691-3 (PMCID PMC7529865; Eqs. 23-24 and",
    "29-34, Tables 5-6).",
    sep = " "
  )
  vignette <- "Hu_2022_mAb_pbpk"
  units <- list(time = "day", dosing = "nmol", concentration = "nM")
  dosing <- "venous_mab"

  # All states are paper-mechanistic PBPK sub-spaces. Naming:
  #   vasc_<species>_<organ>, inter_<species>_<organ>  amounts (nmol) in the
  #     organ vascular and interstitial spaces
  #   e74a_ / e60_ / e74b_<species>_<organ>  concentrations (nM) in the early
  #     (pH 7.4a), late (pH 6.0) and recycling (pH 7.4b) endosomal
  #     sub-compartments; species igg / iggfc / mab / mabfc / fcrn
  #   venous_, arterial_, lymnode_, lymves_<species>  amounts (nmol)
  # <species> is igg (endogenous IgG) or mab (the administered antibody).
  paper_specific_compartment_pattern <- c(
    "^(vasc|inter)_(igg|mab)_[a-z]+$",
    "^e(74a|60|74b)_(igg|iggfc|mab|mabfc|fcrn)_[a-z]+$",
    "^(venous|arterial|lymnode|lymves)_(igg|mab)$"
  )
  paper_specific_etas <- c("etaspino", "etasdiffconv")

  covariateData <- list()

  paper_specific_parameters <- c(
    "f_recyc",
    "hep_rt",
    "heprt_mean",
    "heprt_sxx",
    "k_lymnode",
    "kd60_0",
    "koff60",
    "koff74",
    "kon60_igg",
    "kon74",
    "n_mab_reg",
    "radius_large_pore",
    "radius_small_pore",
    "rse_sdiffconv",
    "rse_spino",
    "sdiffconv_int",
    "spino_int",
    "f_isogravimetric_flow",
    "coef_two_pore_permeability"
  )

  compartmentData <- list(
    vasc_igg_lung = list(analyte = "endogenous IgG", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_igg_lung = list(analyte = "endogenous IgG", units = "nmol", specimen = "tissue", verified = TRUE),
    vasc_mab_lung = list(analyte = "administered mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_mab_lung = list(analyte = "administered mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    e74a_igg_lung = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_iggfc_lung = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_mab_lung = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_mabfc_lung = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_fcrn_lung = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e60_igg_lung = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e60_iggfc_lung = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_mab_lung = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e60_mabfc_lung = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_fcrn_lung = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_igg_lung = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_iggfc_lung = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_mab_lung = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_mabfc_lung = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_fcrn_lung = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    vasc_igg_heart = list(analyte = "endogenous IgG", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_igg_heart = list(analyte = "endogenous IgG", units = "nmol", specimen = "tissue", verified = TRUE),
    vasc_mab_heart = list(analyte = "administered mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_mab_heart = list(analyte = "administered mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    e74a_igg_heart = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_iggfc_heart = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_mab_heart = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_mabfc_heart = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_fcrn_heart = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e60_igg_heart = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e60_iggfc_heart = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_mab_heart = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e60_mabfc_heart = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_fcrn_heart = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_igg_heart = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_iggfc_heart = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_mab_heart = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_mabfc_heart = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_fcrn_heart = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    vasc_igg_liver = list(analyte = "endogenous IgG", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_igg_liver = list(analyte = "endogenous IgG", units = "nmol", specimen = "tissue", verified = TRUE),
    vasc_mab_liver = list(analyte = "administered mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_mab_liver = list(analyte = "administered mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    e74a_igg_liver = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_iggfc_liver = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_mab_liver = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_mabfc_liver = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_fcrn_liver = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e60_igg_liver = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e60_iggfc_liver = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_mab_liver = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e60_mabfc_liver = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_fcrn_liver = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_igg_liver = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_iggfc_liver = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_mab_liver = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_mabfc_liver = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_fcrn_liver = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    vasc_igg_spleen = list(analyte = "endogenous IgG", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_igg_spleen = list(analyte = "endogenous IgG", units = "nmol", specimen = "tissue", verified = TRUE),
    vasc_mab_spleen = list(analyte = "administered mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_mab_spleen = list(analyte = "administered mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    e74a_igg_spleen = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_iggfc_spleen = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_mab_spleen = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_mabfc_spleen = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_fcrn_spleen = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e60_igg_spleen = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e60_iggfc_spleen = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_mab_spleen = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e60_mabfc_spleen = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_fcrn_spleen = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_igg_spleen = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_iggfc_spleen = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_mab_spleen = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_mabfc_spleen = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_fcrn_spleen = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    vasc_igg_gi = list(analyte = "endogenous IgG", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_igg_gi = list(analyte = "endogenous IgG", units = "nmol", specimen = "tissue", verified = TRUE),
    vasc_mab_gi = list(analyte = "administered mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_mab_gi = list(analyte = "administered mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    e74a_igg_gi = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_iggfc_gi = list(analyte = "endogenous IgG-FcRn complex", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_mab_gi = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_mabfc_gi = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_fcrn_gi = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e60_igg_gi = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e60_iggfc_gi = list(analyte = "endogenous IgG-FcRn complex", units = "nM", specimen = "endosome", verified = TRUE),
    e60_mab_gi = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e60_mabfc_gi = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_fcrn_gi = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_igg_gi = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_iggfc_gi = list(analyte = "endogenous IgG-FcRn complex", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_mab_gi = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_mabfc_gi = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_fcrn_gi = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    vasc_igg_kidney = list(analyte = "endogenous IgG", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_igg_kidney = list(analyte = "endogenous IgG", units = "nmol", specimen = "tissue", verified = TRUE),
    vasc_mab_kidney = list(analyte = "administered mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_mab_kidney = list(analyte = "administered mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    e74a_igg_kidney = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_iggfc_kidney = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_mab_kidney = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_mabfc_kidney = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_fcrn_kidney = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e60_igg_kidney = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e60_iggfc_kidney = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_mab_kidney = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e60_mabfc_kidney = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_fcrn_kidney = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_igg_kidney = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_iggfc_kidney = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_mab_kidney = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_mabfc_kidney = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_fcrn_kidney = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    vasc_igg_muscle = list(analyte = "endogenous IgG", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_igg_muscle = list(analyte = "endogenous IgG", units = "nmol", specimen = "tissue", verified = TRUE),
    vasc_mab_muscle = list(analyte = "administered mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_mab_muscle = list(analyte = "administered mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    e74a_igg_muscle = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_iggfc_muscle = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_mab_muscle = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_mabfc_muscle = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_fcrn_muscle = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e60_igg_muscle = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e60_iggfc_muscle = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_mab_muscle = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e60_mabfc_muscle = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_fcrn_muscle = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_igg_muscle = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_iggfc_muscle = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_mab_muscle = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_mabfc_muscle = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_fcrn_muscle = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    vasc_igg_skin = list(analyte = "endogenous IgG", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_igg_skin = list(analyte = "endogenous IgG", units = "nmol", specimen = "tissue", verified = TRUE),
    vasc_mab_skin = list(analyte = "administered mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_mab_skin = list(analyte = "administered mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    e74a_igg_skin = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_iggfc_skin = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_mab_skin = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_mabfc_skin = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_fcrn_skin = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e60_igg_skin = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e60_iggfc_skin = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_mab_skin = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e60_mabfc_skin = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_fcrn_skin = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_igg_skin = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_iggfc_skin = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_mab_skin = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_mabfc_skin = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_fcrn_skin = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    vasc_igg_other = list(analyte = "endogenous IgG", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_igg_other = list(analyte = "endogenous IgG", units = "nmol", specimen = "tissue", verified = TRUE),
    vasc_mab_other = list(analyte = "administered mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    inter_mab_other = list(analyte = "administered mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    e74a_igg_other = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_iggfc_other = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_mab_other = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74a_mabfc_other = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74a_fcrn_other = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e60_igg_other = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e60_iggfc_other = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_mab_other = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e60_mabfc_other = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e60_fcrn_other = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_igg_other = list(analyte = "free endogenous IgG", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_iggfc_other = list(
      analyte = "endogenous IgG-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_mab_other = list(analyte = "free administered mAb", units = "nM", specimen = "endosome", verified = TRUE),
    e74b_mabfc_other = list(
      analyte = "administered mAb-FcRn complex",
      units = "nM",
      specimen = "endosome",
      verified = TRUE
    ),
    e74b_fcrn_other = list(analyte = "free FcRn", units = "nM", specimen = "endosome", verified = TRUE),
    venous_igg = list(analyte = "endogenous IgG", units = "nmol", specimen = "plasma", verified = TRUE),
    venous_mab = list(analyte = "administered mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    arterial_igg = list(analyte = "endogenous IgG", units = "nmol", specimen = "plasma", verified = TRUE),
    arterial_mab = list(analyte = "administered mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    lymnode_igg = list(analyte = "endogenous IgG", units = "nmol", specimen = "lymph", verified = TRUE),
    lymnode_mab = list(analyte = "administered mAb", units = "nmol", specimen = "lymph", verified = TRUE),
    lymves_igg = list(analyte = "endogenous IgG", units = "nmol", specimen = "lymph", verified = TRUE),
    lymves_mab = list(analyte = "administered mAb", units = "nmol", specimen = "lymph", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA,
    n_studies = 22,
    age_range = "adults",
    weight_range = "70 kg reference adult (Hu 2022 Methods, organ weights from Sowby for a representative 70-kg human)",
    sex_female_pct = NA,
    race_ethnicity = NA,
    disease_state = "Mixed: published phase 1-3 intravenous PK studies of 22 IgG1/IgG2/IgG4 mAbs (14 approved) in healthy volunteers and patients (oncology, autoimmune, asthma, multiple sclerosis, Alzheimer disease, pain); Hu 2022 Table 1 and Supplemental Table S1.",
    dose_range = "Single IV doses from 0.01 to 30 mg/kg, flat 3-1400 mg, and 200-400 mg/m^2 (Hu 2022 Table 1); linear-PK antibodies only (no apparent TMDD).",
    regions = NA,
    notes = paste0(
      "Fitted to digitized MEAN plasma concentration-time profiles from the literature, one antibody at a time ",
      "(ADAPT 5 ID or naive-pooled-data estimation), so there is no between-subject variability. The two random ",
      "effects describe between-ANTIBODY uncertainty in Spino and Sdiff-conv predicted from Hep_RT, used by the ",
      "paper for its n = 1000 population simulations (Figure 5). Endogenous IgG is produced at 1.54e4 nmol/day ",
      "and starts at its steady state (about 12.5 mg/mL)."
    ),
    model_class = "Whole-body mAb PBPK (FcRn-mediated endosomal recycling with endogenous IgG competition; two-pore transcapillary transport)",
    n_states = 179,
    upstream_model = "Hu & D'Argenio 2020 (doi:10.1007/s10928-020-09691-3), itself extending Glassman & Balthasar 2016; two-pore formalism from Li & Shah 2019 (doi:10.1007/s10928-019-09639-2)."
  )

  ini({
    # ---- Antibody-specific inputs (defaults: trastuzumab, Hu 2022 Table 1) --
    hep_rt <- fixed(0.66); label("Heparin-column relative retention time, Hep_RT (unitless)") # Table 1, trastuzumab Hep_RT = 0.66
    fcrn_rt <- fixed(0.46); label("Human-FcRn-column relative retention time, hFcRn_RT (unitless)") # Table 1, trastuzumab hFcRn_RT = 0.46
    mw <- fixed(148000); label("Antibody molecular weight (g/mol)") # Table 1, trastuzumab 1.48 x 10^5 g/mol

    # ---- In vitro to model-parameter regressions --------------------------
    spino_int <- fixed(0.53); label("Spino regression intercept (unitless)") # Figure 4a: Spino = 0.75*Hep_RT + 0.53
    cov_heprt_spino <- fixed(0.75); label("Spino regression slope on Hep_RT (unitless)") # Figure 4a
    sdiffconv_int <- fixed(0.35); label("Sdiff-conv regression intercept (unitless)") # Figure 4b: Sdiff-conv = 0.73*Hep_RT + 0.35
    cov_heprt_sdiffconv <- fixed(0.73); label("Sdiff-conv regression slope on Hep_RT (unitless)") # Figure 4b
    kd60_0 <- fixed(1136); label("Kd6.0 at hFcRn_RT = 0 (nM)") # Results and Figure 2: Kd6.0 = 1136*exp(-0.52*hFcRn_RT)
    cov_fcrnrt_kd60 <- fixed(0.52); label("Exponential decay of Kd6.0 with hFcRn_RT (unitless)") # Results and Figure 2

    # Standard error of a regression prediction, s*sqrt(1 + 1/n + (x - xbar)^2/Sxx),
    # used by the paper as the SD of Spino and Sdiff-conv in its population
    # simulations (Methods, Model-based prediction of antibody PK).
    rse_spino <- fixed(0.148); label("Residual standard error of the Spino regression (unitless)") # Figure 4a caption: residual standard error = 0.148
    rse_sdiffconv <- fixed(0.197); label("Residual standard error of the Sdiff-conv regression (unitless)") # Figure 4b caption: residual standard error = 0.197
    n_mab_reg <- fixed(22); label("Number of antibodies in the regressions (unitless)") # Table 1, 22 mAbs
    heprt_mean <- fixed(0.6582); label("Mean Hep_RT of the 22 regression antibodies (unitless)") # computed from the 22 Table 1 Hep_RT values (mean 0.65818)
    heprt_sxx <- fixed(0.5475); label("Sum of squared Hep_RT deviations of the 22 regression antibodies (unitless)") # computed from the 22 Table 1 Hep_RT values (0.54753); reproduces the Results Spino SDs 0.16/0.18/0.15/0.15

    # ---- Endosomal processing (Table 4; all organs and antibodies) --------
    mtt_endosome <- fixed(0.00375); label("Transit time between endosomal sub-compartments (day)") # Table 4
    f_recyc <- fixed(0.715); label("Fraction of exocytosed IgG returned to the vascular space (unitless)") # Table 4, fIgGrecyc = 0.7150
    koff60 <- fixed(573.1); label("IgG/mAb-FcRn dissociation rate constant at pH 6.0 (1/day)") # Table 4
    kon74 <- fixed(0.06336); label("IgG/mAb-FcRn association rate constant at pH 7.4 (1/(nM*day))") # Table 4
    koff74 <- fixed(573.1); label("IgG/mAb-FcRn dissociation rate constant at pH 7.4 (1/day)") # Table 4
    kon60_igg <- fixed(13.42); label("Endogenous IgG-FcRn association rate constant at pH 6.0 (1/(nM*day))") # not printed in Hu 2022 (Table 4 lists kon6.0 as antibody-specific); inherited from Hu & D'Argenio 2020 Table 6, kon6.0 = 13.42

    # ---- Two-pore transport (Table 4; Hu & D'Argenio 2020 Eqs. 29-34) ----
    radius_small_pore <- fixed(4.44); label("Small pore radius (nm)") # Table 4, rS = 4.440
    radius_large_pore <- fixed(22.85); label("Large pore radius (nm)") # Table 4, rL = 22.85
    f_hydraulic_conductance_small_pore <- fixed(0.958); label("Fractional hydraulic conductance of small pores (unitless)") # Table 4, alphaS = 0.9580
    f_hydraulic_conductance_large_pore <- fixed(0.042); label("Fractional hydraulic conductance of large pores (unitless)") # Table 4, alphaL = 0.04200
    coef_two_pore_permeability <- fixed(13197); label("Two-pore permeability constant XP (nm^3)") # Hu & D'Argenio 2020 text after Eq. 32, XP = 13197 nm^3 (Li & Shah 2019)
    f_isogravimetric_flow <- fixed(0.38); label("Isogravimetric flow as a fraction of organ lymph flow, XJ (unitless)") # Hu & D'Argenio 2020 text after Eq. 32, XJ = 0.38; reproduces Hu 2022 Table 4 JisoLiver = 0.38*261 = 99.18
    mw_igg <- fixed(150000); label("Endogenous IgG molecular weight for its two-pore terms (g/mol)") # Table 4 header: two-pore values given for a 150 kDa IgG

    # ---- Endogenous IgG and central compartments (S6) --------------------
    ksyn_igg <- fixed(15400); label("Endogenous IgG production rate (nmol/day)") # Supplement S6, 1.540 x 10^4 nmol/day
    v_venous <- fixed(1947); label("Central venous plasma volume (mL)") # Methods and Supplement S6
    v_arterial <- fixed(755); label("Central arterial plasma volume (mL)") # Methods and Supplement S6
    k_lymnode <- fixed(23.83); label("Rate constant of transit out of the lymph node (1/day)") # Supplement S6
    v_lymves <- fixed(11.35); label("Lymphatic vessel volume (mL)") # Supplement S6
    q_lymves <- fixed(4000); label("Lymph flow out of the lymphatic vessel (mL/day)") # Supplement S6
    reflection_lymph <- fixed(0.2); label("Lymph reflection coefficient (unitless)") # Supplement S6

    # ---- Organ physiology (Table 3) ---------------------------------------
    # Lung
    v_lung_vascular <- fixed(58.11); label("Lung vascular volume (mL)") # Table 3, Lung row, Vascular volume = 58.11
    v_lung_interstitial <- fixed(151.2); label("Lung interstitial volume (mL)") # Table 3, Lung row, Interstitial volume = 151.2
    q_lung <- fixed(5.148e6); label("Lung plasma flow (mL/day)") # Table 3, Lung row, Plasma flow = 5.148e6
    q_lymph_lung <- fixed(4.015e3); label("Lung lymph flow (mL/day)") # Table 3, Lung row, Lymph flow = 4.015e3
    fcrn_lung <- fixed(33000); label("Lung endosomal FcRn concentration (nM)") # Table 3, Lung row, FcRn = 33000
    cl_lung_vascular_pinocytosis <- fixed(1.083); label("Lung vascular IgG pinocytosis clearance (mL/day)") # Table 3, Lung row, CLpino = 1.083
    v_lung_endosomal <- fixed(8.120e-3); label("Lung endosomal volume (mL)") # Table 3, Lung row, Endosomal volume = 8.120e-3
    # Heart
    v_heart_vascular <- fixed(2.571); label("Heart vascular volume (mL)") # Table 3, Heart row, Vascular volume = 2.571
    v_heart_interstitial <- fixed(47.67); label("Heart interstitial volume (mL)") # Table 3, Heart row, Interstitial volume = 47.67
    q_heart <- fixed(2.059e5); label("Heart plasma flow (mL/day)") # Table 3, Heart row, Plasma flow = 2.059e5
    q_lymph_heart <- fixed(1.606e2); label("Heart lymph flow (mL/day)") # Table 3, Heart row, Lymph flow = 1.606e2
    fcrn_heart <- fixed(20200); label("Heart endosomal FcRn concentration (nM)") # Table 3, Heart row, FcRn = 20200
    cl_heart_vascular_pinocytosis <- fixed(0.7286); label("Heart vascular IgG pinocytosis clearance (mL/day)") # Table 3, Heart row, CLpino = 0.7286
    v_heart_endosomal <- fixed(5.460e-3); label("Heart endosomal volume (mL)") # Table 3, Heart row, Endosomal volume = 5.460e-3
    # Liver
    v_liver_vascular <- fixed(25.71); label("Liver vascular volume (mL)") # Table 3, Liver row, Vascular volume = 25.71
    v_liver_interstitial <- fixed(382.5); label("Liver interstitial volume (mL)") # Table 3, Liver row, Interstitial volume = 382.5
    q_liver <- fixed(3.346e5); label("Liver plasma flow (mL/day)") # Table 3, Liver row, Plasma flow = 3.346e5; hepatic ARTERY plasma flow -- the nine Table 3 flows sum to the 5.148e6 mL/day cardiac output
    q_lymph_liver <- fixed(2.610e2); label("Liver lymph flow (mL/day)") # Table 3, Liver row, Lymph flow = 2.610e2
    fcrn_liver <- fixed(33000); label("Liver endosomal FcRn concentration (nM)") # Table 3, Liver row, FcRn = 33000
    cl_liver_vascular_pinocytosis <- fixed(3.975); label("Liver vascular IgG pinocytosis clearance (mL/day)") # Table 3, Liver row, CLpino = 3.975
    v_liver_endosomal <- fixed(2.980e-2); label("Liver endosomal volume (mL)") # Table 3, Liver row, Endosomal volume = 2.980e-2
    # Spleen
    v_spleen_vascular <- fixed(3.600); label("Spleen vascular volume (mL)") # Table 3, Spleen row, Vascular volume = 3.600
    v_spleen_interstitial <- fixed(32.59); label("Spleen interstitial volume (mL)") # Table 3, Spleen row, Interstitial volume = 32.59
    q_spleen <- fixed(1.544e5); label("Spleen plasma flow (mL/day)") # Table 3, Spleen row, Plasma flow = 1.544e5
    q_lymph_spleen <- fixed(1.205e2); label("Spleen lymph flow (mL/day)") # Table 3, Spleen row, Lymph flow = 1.205e2
    fcrn_spleen <- fixed(33000); label("Spleen endosomal FcRn concentration (nM)") # Table 3, Spleen row, FcRn = 33000
    cl_spleen_vascular_pinocytosis <- fixed(0.3249); label("Spleen vascular IgG pinocytosis clearance (mL/day)") # Table 3, Spleen row, CLpino = 0.3249
    v_spleen_endosomal <- fixed(2.430e-3); label("Spleen endosomal volume (mL)") # Table 3, Spleen row, Endosomal volume = 2.430e-3
    # GI Tract
    v_gut_vascular <- fixed(18.00); label("GI Tract vascular volume (mL)") # Table 3, GI Tract row, Vascular volume = 18.00
    v_gut_interstitial <- fixed(335.1); label("GI Tract interstitial volume (mL)") # Table 3, GI Tract row, Interstitial volume = 335.1
    q_gut <- fixed(7.722e5); label("GI Tract plasma flow (mL/day)") # Table 3, GI Tract row, Plasma flow = 7.722e5
    q_lymph_gut <- fixed(6.023e2); label("GI Tract lymph flow (mL/day)") # Table 3, GI Tract row, Lymph flow = 6.023e2
    fcrn_gi <- fixed(4180); label("GI Tract endosomal FcRn concentration (nM)") # Table 3, GI Tract row, FcRn = 4180
    cl_gut_vascular_pinocytosis <- fixed(4.484); label("GI Tract vascular IgG pinocytosis clearance (mL/day)") # Table 3, GI Tract row, CLpino = 4.484
    v_gut_endosomal <- fixed(3.360e-2); label("GI Tract endosomal volume (mL)") # Table 3, GI Tract row, Endosomal volume = 3.360e-2
    # Kidney
    v_kidney_vascular <- fixed(5.143); label("Kidney vascular volume (mL)") # Table 3, Kidney row, Vascular volume = 5.143
    v_kidney_interstitial <- fixed(46.85); label("Kidney interstitial volume (mL)") # Table 3, Kidney row, Interstitial volume = 46.85
    q_kidney <- fixed(9.781e5); label("Kidney plasma flow (mL/day)") # Table 3, Kidney row, Plasma flow = 9.781e5
    q_lymph_kidney <- fixed(7.629e2); label("Kidney lymph flow (mL/day)") # Table 3, Kidney row, Lymph flow = 7.629e2
    fcrn_kidney <- fixed(33000); label("Kidney endosomal FcRn concentration (nM)") # Table 3, Kidney row, FcRn = 33000
    cl_kidney_vascular_pinocytosis <- fixed(0.6714); label("Kidney vascular IgG pinocytosis clearance (mL/day)") # Table 3, Kidney row, CLpino = 0.6714
    v_kidney_endosomal <- fixed(5.036e-3); label("Kidney endosomal volume (mL)") # Table 3, Kidney row, Endosomal volume = 5.036e-3
    # Muscle
    v_muscle_vascular <- fixed(36.00); label("Muscle vascular volume (mL)") # Table 3, Muscle row, Vascular volume = 36.00
    v_muscle_interstitial <- fixed(3702); label("Muscle interstitial volume (mL)") # Table 3, Muscle row, Interstitial volume = 3702
    q_muscle <- fixed(8.752e5); label("Muscle plasma flow (mL/day)") # Table 3, Muscle row, Plasma flow = 8.752e5
    q_lymph_muscle <- fixed(6.826e2); label("Muscle lymph flow (mL/day)") # Table 3, Muscle row, Lymph flow = 6.826e2
    fcrn_muscle <- fixed(33000); label("Muscle endosomal FcRn concentration (nM)") # Table 3, Muscle row, FcRn = 33000
    cl_muscle_vascular_pinocytosis <- fixed(63.36); label("Muscle vascular IgG pinocytosis clearance (mL/day)") # Table 3, Muscle row, CLpino = 63.36
    v_muscle_endosomal <- fixed(4.751e-1); label("Muscle endosomal volume (mL)") # Table 3, Muscle row, Endosomal volume = 4.751e-1
    # Skin
    v_skin_vascular <- fixed(7.714); label("Skin vascular volume (mL)") # Table 3, Skin row, Vascular volume = 7.714
    v_skin_interstitial <- fixed(1099); label("Skin interstitial volume (mL)") # Table 3, Skin row, Interstitial volume = 1099
    q_skin <- fixed(2.574e5); label("Skin plasma flow (mL/day)") # Table 3, Skin row, Plasma flow = 2.574e5
    q_lymph_skin <- fixed(2.008e2); label("Skin lymph flow (mL/day)") # Table 3, Skin row, Lymph flow = 2.008e2
    fcrn_skin <- fixed(33000); label("Skin endosomal FcRn concentration (nM)") # Table 3, Skin row, FcRn = 33000
    cl_skin_vascular_pinocytosis <- fixed(7.286); label("Skin vascular IgG pinocytosis clearance (mL/day)") # Table 3, Skin row, CLpino = 7.286
    v_skin_endosomal <- fixed(5.460e-2); label("Skin endosomal volume (mL)") # Table 3, Skin row, Endosomal volume = 5.460e-2
    # Other
    v_other_vascular <- fixed(46.54); label("Other vascular volume (mL)") # Table 3, Other row, Vascular volume = 46.54
    v_other_interstitial <- fixed(4677); label("Other interstitial volume (mL)") # Table 3, Other row, Interstitial volume = 4677
    q_other <- fixed(1.570e6); label("Other plasma flow (mL/day)") # Table 3, Other row, Plasma flow = 1.570e6
    q_lymph_other <- fixed(1.225e3); label("Other lymph flow (mL/day)") # Table 3, Other row, Lymph flow = 1.225e3
    fcrn_other <- fixed(33000); label("Other endosomal FcRn concentration (nM)") # Table 3, Other row, FcRn = 33000
    cl_other_vascular_pinocytosis <- fixed(59.49); label("Other vascular IgG pinocytosis clearance (mL/day)") # Table 3, Other row, CLpino = 59.49
    v_other_endosomal <- fixed(4.461e-1); label("Other endosomal volume (mL)") # Table 3, Other row, Endosomal volume = 4.461e-1

    # ---- Between-antibody prediction uncertainty --------------------------
    # Standard-normal deviates. The model scales them by the antibody-specific
    # prediction standard error, so their variance is fixed at 1.
    etaspino ~ fixed(1)
    etasdiffconv ~ fixed(1)

    # ---- Residual error ----------------------------------------------------
    # Methods: additive plus proportional error variance model (ADAPT 5 maximum
    # likelihood), estimated separately for each antibody; no values are
    # reported, so both are fixed at zero.
    addSd <- fixed(0); label("Additive residual error (nM)") # Methods, Model parameter values - estimated: values not reported
    propSd <- fixed(0); label("Proportional residual error (fraction)") # Methods, Model parameter values - estimated: values not reported
  })

  model({
    # ---- Antibody-specific parameters from the in vitro assays -----------
    spino_mean <- spino_int + cov_heprt_spino * hep_rt
    sdiffconv_mean <- sdiffconv_int + cov_heprt_sdiffconv * hep_rt
    lev_heprt <- 1 + 1 / n_mab_reg + (hep_rt - heprt_mean)^2 / heprt_sxx
    se_spino <- rse_spino * sqrt(lev_heprt)
    se_sdiffconv <- rse_sdiffconv * sqrt(lev_heprt)
    # Log-normal with arithmetic mean = regression prediction and SD = its
    # prediction standard error (Methods, Model-based prediction of antibody PK)
    sdlog_spino <- sqrt(log(1 + (se_spino / spino_mean)^2))
    sdlog_sdiffconv <- sqrt(log(1 + (se_sdiffconv / sdiffconv_mean)^2))
    spino <- spino_mean * exp(sdlog_spino * etaspino - sdlog_spino^2 / 2)
    sdiffconv <- sdiffconv_mean * exp(sdlog_sdiffconv * etasdiffconv - sdlog_sdiffconv^2 / 2)
    kd60_mab <- kd60_0 * exp(-cov_fcrnrt_kd60 * fcrn_rt)
    kon60_mab <- koff60 / kd60_mab

    # ---- Two-pore terms (Hu & D'Argenio 2020 Eqs. 29-34, MW in g/mol) ----
    ae_igg <- 0.0483 * mw_igg^0.386
    sigma_s_igg <- 1 - 0.8489 * exp(-0.00004 * mw_igg)
    sigma_l_igg <- 0.000035 * mw_igg^0.717
    afrac_s_igg <- 0.2352 * exp(-0.00008295 * mw_igg) + 0.7767 * exp(-0.00053095 * mw_igg)
    afrac_l_igg <- 0.3429 * exp(-0.00012175 * mw_igg) + 0.6571 * exp(-0.00000421 * mw_igg)
    pe_s_igg <- (-f_isogravimetric_flow + f_hydraulic_conductance_small_pore) * (1 - sigma_s_igg) * ae_igg * radius_small_pore^2 / (coef_two_pore_permeability * afrac_s_igg * f_hydraulic_conductance_small_pore)
    pe_l_igg <- (f_isogravimetric_flow + f_hydraulic_conductance_large_pore) * (1 - sigma_l_igg) * ae_igg * radius_large_pore^2 / (coef_two_pore_permeability * afrac_l_igg * f_hydraulic_conductance_large_pore)
    # permeability-surface area products per unit organ lymph flow (Eq. 33)
    pss_igg <- coef_two_pore_permeability / ae_igg * afrac_s_igg * (1 - f_hydraulic_conductance_large_pore) / radius_small_pore^2
    psl_igg <- coef_two_pore_permeability / ae_igg * afrac_l_igg * f_hydraulic_conductance_large_pore / radius_large_pore^2
    # diffusion factor Pe/(exp(Pe) - 1) of the two-pore flux
    dfs_igg <- pe_s_igg / (exp(pe_s_igg) - 1)
    dfl_igg <- pe_l_igg / (exp(pe_l_igg) - 1)
    ae_mab <- 0.0483 * mw^0.386
    sigma_s_mab <- 1 - 0.8489 * exp(-0.00004 * mw)
    sigma_l_mab <- 0.000035 * mw^0.717
    afrac_s_mab <- 0.2352 * exp(-0.00008295 * mw) + 0.7767 * exp(-0.00053095 * mw)
    afrac_l_mab <- 0.3429 * exp(-0.00012175 * mw) + 0.6571 * exp(-0.00000421 * mw)
    pe_s_mab <- (-f_isogravimetric_flow + f_hydraulic_conductance_small_pore) * (1 - sigma_s_mab) * ae_mab * radius_small_pore^2 / (coef_two_pore_permeability * afrac_s_mab * f_hydraulic_conductance_small_pore)
    pe_l_mab <- (f_isogravimetric_flow + f_hydraulic_conductance_large_pore) * (1 - sigma_l_mab) * ae_mab * radius_large_pore^2 / (coef_two_pore_permeability * afrac_l_mab * f_hydraulic_conductance_large_pore)
    # permeability-surface area products per unit organ lymph flow (Eq. 33)
    pss_mab <- coef_two_pore_permeability / ae_mab * afrac_s_mab * (1 - f_hydraulic_conductance_large_pore) / radius_small_pore^2
    psl_mab <- coef_two_pore_permeability / ae_mab * afrac_l_mab * f_hydraulic_conductance_large_pore / radius_large_pore^2
    # diffusion factor Pe/(exp(Pe) - 1) of the two-pore flux
    dfs_mab <- pe_s_mab / (exp(pe_s_mab) - 1)
    dfl_mab <- pe_l_mab / (exp(pe_l_mab) - 1)
    # isogravimetric and pore lymph flows per unit organ lymph flow (Eq. 34)
    fjs <- (1 - f_hydraulic_conductance_large_pore) - f_isogravimetric_flow
    fjl <- f_hydraulic_conductance_large_pore + f_isogravimetric_flow

    # ---- Concentrations (nM = 1000 * nmol / mL) ---------------------------
    vsub_lung <- v_lung_endosomal / 3
    c_vasc_igg_lung <- 1000 * vasc_igg_lung / v_lung_vascular
    c_vasc_mab_lung <- 1000 * vasc_mab_lung / v_lung_vascular
    c_inter_igg_lung <- 1000 * inter_igg_lung / v_lung_interstitial
    c_inter_mab_lung <- 1000 * inter_mab_lung / v_lung_interstitial
    vsub_heart <- v_heart_endosomal / 3
    c_vasc_igg_heart <- 1000 * vasc_igg_heart / v_heart_vascular
    c_vasc_mab_heart <- 1000 * vasc_mab_heart / v_heart_vascular
    c_inter_igg_heart <- 1000 * inter_igg_heart / v_heart_interstitial
    c_inter_mab_heart <- 1000 * inter_mab_heart / v_heart_interstitial
    vsub_liver <- v_liver_endosomal / 3
    c_vasc_igg_liver <- 1000 * vasc_igg_liver / v_liver_vascular
    c_vasc_mab_liver <- 1000 * vasc_mab_liver / v_liver_vascular
    c_inter_igg_liver <- 1000 * inter_igg_liver / v_liver_interstitial
    c_inter_mab_liver <- 1000 * inter_mab_liver / v_liver_interstitial
    vsub_spleen <- v_spleen_endosomal / 3
    c_vasc_igg_spleen <- 1000 * vasc_igg_spleen / v_spleen_vascular
    c_vasc_mab_spleen <- 1000 * vasc_mab_spleen / v_spleen_vascular
    c_inter_igg_spleen <- 1000 * inter_igg_spleen / v_spleen_interstitial
    c_inter_mab_spleen <- 1000 * inter_mab_spleen / v_spleen_interstitial
    vsub_gi <- v_gut_endosomal / 3
    c_vasc_igg_gi <- 1000 * vasc_igg_gi / v_gut_vascular
    c_vasc_mab_gi <- 1000 * vasc_mab_gi / v_gut_vascular
    c_inter_igg_gi <- 1000 * inter_igg_gi / v_gut_interstitial
    c_inter_mab_gi <- 1000 * inter_mab_gi / v_gut_interstitial
    vsub_kidney <- v_kidney_endosomal / 3
    c_vasc_igg_kidney <- 1000 * vasc_igg_kidney / v_kidney_vascular
    c_vasc_mab_kidney <- 1000 * vasc_mab_kidney / v_kidney_vascular
    c_inter_igg_kidney <- 1000 * inter_igg_kidney / v_kidney_interstitial
    c_inter_mab_kidney <- 1000 * inter_mab_kidney / v_kidney_interstitial
    vsub_muscle <- v_muscle_endosomal / 3
    c_vasc_igg_muscle <- 1000 * vasc_igg_muscle / v_muscle_vascular
    c_vasc_mab_muscle <- 1000 * vasc_mab_muscle / v_muscle_vascular
    c_inter_igg_muscle <- 1000 * inter_igg_muscle / v_muscle_interstitial
    c_inter_mab_muscle <- 1000 * inter_mab_muscle / v_muscle_interstitial
    vsub_skin <- v_skin_endosomal / 3
    c_vasc_igg_skin <- 1000 * vasc_igg_skin / v_skin_vascular
    c_vasc_mab_skin <- 1000 * vasc_mab_skin / v_skin_vascular
    c_inter_igg_skin <- 1000 * inter_igg_skin / v_skin_interstitial
    c_inter_mab_skin <- 1000 * inter_mab_skin / v_skin_interstitial
    vsub_other <- v_other_endosomal / 3
    c_vasc_igg_other <- 1000 * vasc_igg_other / v_other_vascular
    c_vasc_mab_other <- 1000 * vasc_mab_other / v_other_vascular
    c_inter_igg_other <- 1000 * inter_igg_other / v_other_interstitial
    c_inter_mab_other <- 1000 * inter_mab_other / v_other_interstitial
    c_venous_igg <- 1000 * venous_igg / v_venous
    c_venous_mab <- 1000 * venous_mab / v_venous
    c_arterial_igg <- 1000 * arterial_igg / v_arterial
    c_arterial_mab <- 1000 * arterial_mab / v_arterial
    c_lymves_igg <- 1000 * lymves_igg / v_lymves
    c_lymves_mab <- 1000 * lymves_mab / v_lymves

    # ==== Lung ====
    tp_igg_lung <- (pss_igg * q_lymph_lung * (c_vasc_igg_lung - c_inter_igg_lung) * dfs_igg + psl_igg * q_lymph_lung * (c_vasc_igg_lung - c_inter_igg_lung) * dfl_igg + fjl * q_lymph_lung * (1 - sigma_l_igg) * c_vasc_igg_lung + fjs * q_lymph_lung * (1 - sigma_s_igg) * c_vasc_igg_lung)
    exo_igg_lung <- cl_lung_vascular_pinocytosis * e74b_igg_lung
    d/dt(vasc_igg_lung) <- (q_lung * c_venous_igg - (q_lung - q_lymph_lung) * c_vasc_igg_lung - cl_lung_vascular_pinocytosis * c_vasc_igg_lung + f_recyc * exo_igg_lung - tp_igg_lung) / 1000
    d/dt(inter_igg_lung) <- ((1 - f_recyc) * exo_igg_lung - cl_lung_vascular_pinocytosis * c_inter_igg_lung - (1 - reflection_lymph) * q_lymph_lung * c_inter_igg_lung + tp_igg_lung) / 1000
    d/dt(e74a_igg_lung) <- cl_lung_vascular_pinocytosis * (c_vasc_igg_lung + c_inter_igg_lung) / vsub_lung + koff74 * e74a_iggfc_lung - kon74 * e74a_igg_lung * e74a_fcrn_lung - e74a_igg_lung / mtt_endosome
    d/dt(e74a_iggfc_lung) <- kon74 * e74a_igg_lung * e74a_fcrn_lung - koff74 * e74a_iggfc_lung + (e74b_iggfc_lung - e74a_iggfc_lung) / mtt_endosome
    d/dt(e60_igg_lung) <- koff60 * e60_iggfc_lung - kon60_igg * e60_igg_lung * e60_fcrn_lung + (e74a_igg_lung - e60_igg_lung) / mtt_endosome
    d/dt(e60_iggfc_lung) <- kon60_igg * e60_igg_lung * e60_fcrn_lung - koff60 * e60_iggfc_lung + (e74a_iggfc_lung - e60_iggfc_lung) / mtt_endosome
    d/dt(e74b_igg_lung) <- koff74 * e74b_iggfc_lung - kon74 * e74b_igg_lung * e74b_fcrn_lung - exo_igg_lung / vsub_lung
    d/dt(e74b_iggfc_lung) <- kon74 * e74b_igg_lung * e74b_fcrn_lung - koff74 * e74b_iggfc_lung + (e60_iggfc_lung - e74b_iggfc_lung) / mtt_endosome
    tp_mab_lung <- sdiffconv * (pss_mab * q_lymph_lung * (c_vasc_mab_lung - c_inter_mab_lung) * dfs_mab + psl_mab * q_lymph_lung * (c_vasc_mab_lung - c_inter_mab_lung) * dfl_mab + fjl * q_lymph_lung * (1 - sigma_l_mab) * c_vasc_mab_lung + fjs * q_lymph_lung * (1 - sigma_s_mab) * c_vasc_mab_lung)
    exo_mab_lung <- spino * cl_lung_vascular_pinocytosis * e74b_mab_lung
    d/dt(vasc_mab_lung) <- (q_lung * c_venous_mab - (q_lung - q_lymph_lung) * c_vasc_mab_lung - spino * cl_lung_vascular_pinocytosis * c_vasc_mab_lung + f_recyc * exo_mab_lung - tp_mab_lung) / 1000
    d/dt(inter_mab_lung) <- ((1 - f_recyc) * exo_mab_lung - spino * cl_lung_vascular_pinocytosis * c_inter_mab_lung - (1 - reflection_lymph) * q_lymph_lung * c_inter_mab_lung + tp_mab_lung) / 1000
    d/dt(e74a_mab_lung) <- spino * cl_lung_vascular_pinocytosis * (c_vasc_mab_lung + c_inter_mab_lung) / vsub_lung + koff74 * e74a_mabfc_lung - kon74 * e74a_mab_lung * e74a_fcrn_lung - e74a_mab_lung / mtt_endosome
    d/dt(e74a_mabfc_lung) <- kon74 * e74a_mab_lung * e74a_fcrn_lung - koff74 * e74a_mabfc_lung + (e74b_mabfc_lung - e74a_mabfc_lung) / mtt_endosome
    d/dt(e60_mab_lung) <- koff60 * e60_mabfc_lung - kon60_mab * e60_mab_lung * e60_fcrn_lung + (e74a_mab_lung - e60_mab_lung) / mtt_endosome
    d/dt(e60_mabfc_lung) <- kon60_mab * e60_mab_lung * e60_fcrn_lung - koff60 * e60_mabfc_lung + (e74a_mabfc_lung - e60_mabfc_lung) / mtt_endosome
    d/dt(e74b_mab_lung) <- koff74 * e74b_mabfc_lung - kon74 * e74b_mab_lung * e74b_fcrn_lung - exo_mab_lung / vsub_lung
    d/dt(e74b_mabfc_lung) <- kon74 * e74b_mab_lung * e74b_fcrn_lung - koff74 * e74b_mabfc_lung + (e60_mabfc_lung - e74b_mabfc_lung) / mtt_endosome
    d/dt(e74a_fcrn_lung) <- koff74 * (e74a_iggfc_lung + e74a_mabfc_lung) - kon74 * (e74a_igg_lung + e74a_mab_lung) * e74a_fcrn_lung + (e74b_fcrn_lung - e74a_fcrn_lung) / mtt_endosome
    d/dt(e60_fcrn_lung) <- koff60 * (e60_iggfc_lung + e60_mabfc_lung) - (kon60_igg * e60_igg_lung + kon60_mab * e60_mab_lung) * e60_fcrn_lung + (e74a_fcrn_lung - e60_fcrn_lung) / mtt_endosome
    d/dt(e74b_fcrn_lung) <- koff74 * (e74b_iggfc_lung + e74b_mabfc_lung) - kon74 * (e74b_igg_lung + e74b_mab_lung) * e74b_fcrn_lung + (e60_fcrn_lung - e74b_fcrn_lung) / mtt_endosome
    # ==== Heart ====
    tp_igg_heart <- (pss_igg * q_lymph_heart * (c_vasc_igg_heart - c_inter_igg_heart) * dfs_igg + psl_igg * q_lymph_heart * (c_vasc_igg_heart - c_inter_igg_heart) * dfl_igg + fjl * q_lymph_heart * (1 - sigma_l_igg) * c_vasc_igg_heart + fjs * q_lymph_heart * (1 - sigma_s_igg) * c_vasc_igg_heart)
    exo_igg_heart <- cl_heart_vascular_pinocytosis * e74b_igg_heart
    d/dt(vasc_igg_heart) <- (q_heart * c_arterial_igg - (q_heart - q_lymph_heart) * c_vasc_igg_heart - cl_heart_vascular_pinocytosis * c_vasc_igg_heart + f_recyc * exo_igg_heart - tp_igg_heart) / 1000
    d/dt(inter_igg_heart) <- ((1 - f_recyc) * exo_igg_heart - cl_heart_vascular_pinocytosis * c_inter_igg_heart - (1 - reflection_lymph) * q_lymph_heart * c_inter_igg_heart + tp_igg_heart) / 1000
    d/dt(e74a_igg_heart) <- cl_heart_vascular_pinocytosis * (c_vasc_igg_heart + c_inter_igg_heart) / vsub_heart + koff74 * e74a_iggfc_heart - kon74 * e74a_igg_heart * e74a_fcrn_heart - e74a_igg_heart / mtt_endosome
    d/dt(e74a_iggfc_heart) <- kon74 * e74a_igg_heart * e74a_fcrn_heart - koff74 * e74a_iggfc_heart + (e74b_iggfc_heart - e74a_iggfc_heart) / mtt_endosome
    d/dt(e60_igg_heart) <- koff60 * e60_iggfc_heart - kon60_igg * e60_igg_heart * e60_fcrn_heart + (e74a_igg_heart - e60_igg_heart) / mtt_endosome
    d/dt(e60_iggfc_heart) <- kon60_igg * e60_igg_heart * e60_fcrn_heart - koff60 * e60_iggfc_heart + (e74a_iggfc_heart - e60_iggfc_heart) / mtt_endosome
    d/dt(e74b_igg_heart) <- koff74 * e74b_iggfc_heart - kon74 * e74b_igg_heart * e74b_fcrn_heart - exo_igg_heart / vsub_heart
    d/dt(e74b_iggfc_heart) <- kon74 * e74b_igg_heart * e74b_fcrn_heart - koff74 * e74b_iggfc_heart + (e60_iggfc_heart - e74b_iggfc_heart) / mtt_endosome
    tp_mab_heart <- sdiffconv * (pss_mab * q_lymph_heart * (c_vasc_mab_heart - c_inter_mab_heart) * dfs_mab + psl_mab * q_lymph_heart * (c_vasc_mab_heart - c_inter_mab_heart) * dfl_mab + fjl * q_lymph_heart * (1 - sigma_l_mab) * c_vasc_mab_heart + fjs * q_lymph_heart * (1 - sigma_s_mab) * c_vasc_mab_heart)
    exo_mab_heart <- spino * cl_heart_vascular_pinocytosis * e74b_mab_heart
    d/dt(vasc_mab_heart) <- (q_heart * c_arterial_mab - (q_heart - q_lymph_heart) * c_vasc_mab_heart - spino * cl_heart_vascular_pinocytosis * c_vasc_mab_heart + f_recyc * exo_mab_heart - tp_mab_heart) / 1000
    d/dt(inter_mab_heart) <- ((1 - f_recyc) * exo_mab_heart - spino * cl_heart_vascular_pinocytosis * c_inter_mab_heart - (1 - reflection_lymph) * q_lymph_heart * c_inter_mab_heart + tp_mab_heart) / 1000
    d/dt(e74a_mab_heart) <- spino * cl_heart_vascular_pinocytosis * (c_vasc_mab_heart + c_inter_mab_heart) / vsub_heart + koff74 * e74a_mabfc_heart - kon74 * e74a_mab_heart * e74a_fcrn_heart - e74a_mab_heart / mtt_endosome
    d/dt(e74a_mabfc_heart) <- kon74 * e74a_mab_heart * e74a_fcrn_heart - koff74 * e74a_mabfc_heart + (e74b_mabfc_heart - e74a_mabfc_heart) / mtt_endosome
    d/dt(e60_mab_heart) <- koff60 * e60_mabfc_heart - kon60_mab * e60_mab_heart * e60_fcrn_heart + (e74a_mab_heart - e60_mab_heart) / mtt_endosome
    d/dt(e60_mabfc_heart) <- kon60_mab * e60_mab_heart * e60_fcrn_heart - koff60 * e60_mabfc_heart + (e74a_mabfc_heart - e60_mabfc_heart) / mtt_endosome
    d/dt(e74b_mab_heart) <- koff74 * e74b_mabfc_heart - kon74 * e74b_mab_heart * e74b_fcrn_heart - exo_mab_heart / vsub_heart
    d/dt(e74b_mabfc_heart) <- kon74 * e74b_mab_heart * e74b_fcrn_heart - koff74 * e74b_mabfc_heart + (e60_mabfc_heart - e74b_mabfc_heart) / mtt_endosome
    d/dt(e74a_fcrn_heart) <- koff74 * (e74a_iggfc_heart + e74a_mabfc_heart) - kon74 * (e74a_igg_heart + e74a_mab_heart) * e74a_fcrn_heart + (e74b_fcrn_heart - e74a_fcrn_heart) / mtt_endosome
    d/dt(e60_fcrn_heart) <- koff60 * (e60_iggfc_heart + e60_mabfc_heart) - (kon60_igg * e60_igg_heart + kon60_mab * e60_mab_heart) * e60_fcrn_heart + (e74a_fcrn_heart - e60_fcrn_heart) / mtt_endosome
    d/dt(e74b_fcrn_heart) <- koff74 * (e74b_iggfc_heart + e74b_mabfc_heart) - kon74 * (e74b_igg_heart + e74b_mab_heart) * e74b_fcrn_heart + (e60_fcrn_heart - e74b_fcrn_heart) / mtt_endosome
    # ==== Liver ====
    tp_igg_liver <- (pss_igg * q_lymph_liver * (c_vasc_igg_liver - c_inter_igg_liver) * dfs_igg + psl_igg * q_lymph_liver * (c_vasc_igg_liver - c_inter_igg_liver) * dfl_igg + fjl * q_lymph_liver * (1 - sigma_l_igg) * c_vasc_igg_liver + fjs * q_lymph_liver * (1 - sigma_s_igg) * c_vasc_igg_liver)
    exo_igg_liver <- cl_liver_vascular_pinocytosis * e74b_igg_liver
    d/dt(vasc_igg_liver) <- (q_liver * c_arterial_igg + (q_gut - q_lymph_gut) * c_vasc_igg_gi + (q_spleen - q_lymph_spleen) * c_vasc_igg_spleen - (q_liver + q_gut - q_lymph_gut + q_spleen - q_lymph_spleen - q_lymph_liver) * c_vasc_igg_liver - cl_liver_vascular_pinocytosis * c_vasc_igg_liver + f_recyc * exo_igg_liver - tp_igg_liver) / 1000
    d/dt(inter_igg_liver) <- ((1 - f_recyc) * exo_igg_liver - cl_liver_vascular_pinocytosis * c_inter_igg_liver - (1 - reflection_lymph) * q_lymph_liver * c_inter_igg_liver + tp_igg_liver) / 1000
    d/dt(e74a_igg_liver) <- cl_liver_vascular_pinocytosis * (c_vasc_igg_liver + c_inter_igg_liver) / vsub_liver + koff74 * e74a_iggfc_liver - kon74 * e74a_igg_liver * e74a_fcrn_liver - e74a_igg_liver / mtt_endosome
    d/dt(e74a_iggfc_liver) <- kon74 * e74a_igg_liver * e74a_fcrn_liver - koff74 * e74a_iggfc_liver + (e74b_iggfc_liver - e74a_iggfc_liver) / mtt_endosome
    d/dt(e60_igg_liver) <- koff60 * e60_iggfc_liver - kon60_igg * e60_igg_liver * e60_fcrn_liver + (e74a_igg_liver - e60_igg_liver) / mtt_endosome
    d/dt(e60_iggfc_liver) <- kon60_igg * e60_igg_liver * e60_fcrn_liver - koff60 * e60_iggfc_liver + (e74a_iggfc_liver - e60_iggfc_liver) / mtt_endosome
    d/dt(e74b_igg_liver) <- koff74 * e74b_iggfc_liver - kon74 * e74b_igg_liver * e74b_fcrn_liver - exo_igg_liver / vsub_liver
    d/dt(e74b_iggfc_liver) <- kon74 * e74b_igg_liver * e74b_fcrn_liver - koff74 * e74b_iggfc_liver + (e60_iggfc_liver - e74b_iggfc_liver) / mtt_endosome
    tp_mab_liver <- sdiffconv * (pss_mab * q_lymph_liver * (c_vasc_mab_liver - c_inter_mab_liver) * dfs_mab + psl_mab * q_lymph_liver * (c_vasc_mab_liver - c_inter_mab_liver) * dfl_mab + fjl * q_lymph_liver * (1 - sigma_l_mab) * c_vasc_mab_liver + fjs * q_lymph_liver * (1 - sigma_s_mab) * c_vasc_mab_liver)
    exo_mab_liver <- spino * cl_liver_vascular_pinocytosis * e74b_mab_liver
    d/dt(vasc_mab_liver) <- (q_liver * c_arterial_mab + (q_gut - q_lymph_gut) * c_vasc_mab_gi + (q_spleen - q_lymph_spleen) * c_vasc_mab_spleen - (q_liver + q_gut - q_lymph_gut + q_spleen - q_lymph_spleen - q_lymph_liver) * c_vasc_mab_liver - spino * cl_liver_vascular_pinocytosis * c_vasc_mab_liver + f_recyc * exo_mab_liver - tp_mab_liver) / 1000
    d/dt(inter_mab_liver) <- ((1 - f_recyc) * exo_mab_liver - spino * cl_liver_vascular_pinocytosis * c_inter_mab_liver - (1 - reflection_lymph) * q_lymph_liver * c_inter_mab_liver + tp_mab_liver) / 1000
    d/dt(e74a_mab_liver) <- spino * cl_liver_vascular_pinocytosis * (c_vasc_mab_liver + c_inter_mab_liver) / vsub_liver + koff74 * e74a_mabfc_liver - kon74 * e74a_mab_liver * e74a_fcrn_liver - e74a_mab_liver / mtt_endosome
    d/dt(e74a_mabfc_liver) <- kon74 * e74a_mab_liver * e74a_fcrn_liver - koff74 * e74a_mabfc_liver + (e74b_mabfc_liver - e74a_mabfc_liver) / mtt_endosome
    d/dt(e60_mab_liver) <- koff60 * e60_mabfc_liver - kon60_mab * e60_mab_liver * e60_fcrn_liver + (e74a_mab_liver - e60_mab_liver) / mtt_endosome
    d/dt(e60_mabfc_liver) <- kon60_mab * e60_mab_liver * e60_fcrn_liver - koff60 * e60_mabfc_liver + (e74a_mabfc_liver - e60_mabfc_liver) / mtt_endosome
    d/dt(e74b_mab_liver) <- koff74 * e74b_mabfc_liver - kon74 * e74b_mab_liver * e74b_fcrn_liver - exo_mab_liver / vsub_liver
    d/dt(e74b_mabfc_liver) <- kon74 * e74b_mab_liver * e74b_fcrn_liver - koff74 * e74b_mabfc_liver + (e60_mabfc_liver - e74b_mabfc_liver) / mtt_endosome
    d/dt(e74a_fcrn_liver) <- koff74 * (e74a_iggfc_liver + e74a_mabfc_liver) - kon74 * (e74a_igg_liver + e74a_mab_liver) * e74a_fcrn_liver + (e74b_fcrn_liver - e74a_fcrn_liver) / mtt_endosome
    d/dt(e60_fcrn_liver) <- koff60 * (e60_iggfc_liver + e60_mabfc_liver) - (kon60_igg * e60_igg_liver + kon60_mab * e60_mab_liver) * e60_fcrn_liver + (e74a_fcrn_liver - e60_fcrn_liver) / mtt_endosome
    d/dt(e74b_fcrn_liver) <- koff74 * (e74b_iggfc_liver + e74b_mabfc_liver) - kon74 * (e74b_igg_liver + e74b_mab_liver) * e74b_fcrn_liver + (e60_fcrn_liver - e74b_fcrn_liver) / mtt_endosome
    # ==== Spleen ====
    tp_igg_spleen <- (pss_igg * q_lymph_spleen * (c_vasc_igg_spleen - c_inter_igg_spleen) * dfs_igg + psl_igg * q_lymph_spleen * (c_vasc_igg_spleen - c_inter_igg_spleen) * dfl_igg + fjl * q_lymph_spleen * (1 - sigma_l_igg) * c_vasc_igg_spleen + fjs * q_lymph_spleen * (1 - sigma_s_igg) * c_vasc_igg_spleen)
    exo_igg_spleen <- cl_spleen_vascular_pinocytosis * e74b_igg_spleen
    d/dt(vasc_igg_spleen) <- (q_spleen * c_arterial_igg - (q_spleen - q_lymph_spleen) * c_vasc_igg_spleen - cl_spleen_vascular_pinocytosis * c_vasc_igg_spleen + f_recyc * exo_igg_spleen - tp_igg_spleen) / 1000
    d/dt(inter_igg_spleen) <- ((1 - f_recyc) * exo_igg_spleen - cl_spleen_vascular_pinocytosis * c_inter_igg_spleen - (1 - reflection_lymph) * q_lymph_spleen * c_inter_igg_spleen + tp_igg_spleen) / 1000
    d/dt(e74a_igg_spleen) <- cl_spleen_vascular_pinocytosis * (c_vasc_igg_spleen + c_inter_igg_spleen) / vsub_spleen + koff74 * e74a_iggfc_spleen - kon74 * e74a_igg_spleen * e74a_fcrn_spleen - e74a_igg_spleen / mtt_endosome
    d/dt(e74a_iggfc_spleen) <- kon74 * e74a_igg_spleen * e74a_fcrn_spleen - koff74 * e74a_iggfc_spleen + (e74b_iggfc_spleen - e74a_iggfc_spleen) / mtt_endosome
    d/dt(e60_igg_spleen) <- koff60 * e60_iggfc_spleen - kon60_igg * e60_igg_spleen * e60_fcrn_spleen + (e74a_igg_spleen - e60_igg_spleen) / mtt_endosome
    d/dt(e60_iggfc_spleen) <- kon60_igg * e60_igg_spleen * e60_fcrn_spleen - koff60 * e60_iggfc_spleen + (e74a_iggfc_spleen - e60_iggfc_spleen) / mtt_endosome
    d/dt(e74b_igg_spleen) <- koff74 * e74b_iggfc_spleen - kon74 * e74b_igg_spleen * e74b_fcrn_spleen - exo_igg_spleen / vsub_spleen
    d/dt(e74b_iggfc_spleen) <- kon74 * e74b_igg_spleen * e74b_fcrn_spleen - koff74 * e74b_iggfc_spleen + (e60_iggfc_spleen - e74b_iggfc_spleen) / mtt_endosome
    tp_mab_spleen <- sdiffconv * (pss_mab * q_lymph_spleen * (c_vasc_mab_spleen - c_inter_mab_spleen) * dfs_mab + psl_mab * q_lymph_spleen * (c_vasc_mab_spleen - c_inter_mab_spleen) * dfl_mab + fjl * q_lymph_spleen * (1 - sigma_l_mab) * c_vasc_mab_spleen + fjs * q_lymph_spleen * (1 - sigma_s_mab) * c_vasc_mab_spleen)
    exo_mab_spleen <- spino * cl_spleen_vascular_pinocytosis * e74b_mab_spleen
    d/dt(vasc_mab_spleen) <- (q_spleen * c_arterial_mab - (q_spleen - q_lymph_spleen) * c_vasc_mab_spleen - spino * cl_spleen_vascular_pinocytosis * c_vasc_mab_spleen + f_recyc * exo_mab_spleen - tp_mab_spleen) / 1000
    d/dt(inter_mab_spleen) <- ((1 - f_recyc) * exo_mab_spleen - spino * cl_spleen_vascular_pinocytosis * c_inter_mab_spleen - (1 - reflection_lymph) * q_lymph_spleen * c_inter_mab_spleen + tp_mab_spleen) / 1000
    d/dt(e74a_mab_spleen) <- spino * cl_spleen_vascular_pinocytosis * (c_vasc_mab_spleen + c_inter_mab_spleen) / vsub_spleen + koff74 * e74a_mabfc_spleen - kon74 * e74a_mab_spleen * e74a_fcrn_spleen - e74a_mab_spleen / mtt_endosome
    d/dt(e74a_mabfc_spleen) <- kon74 * e74a_mab_spleen * e74a_fcrn_spleen - koff74 * e74a_mabfc_spleen + (e74b_mabfc_spleen - e74a_mabfc_spleen) / mtt_endosome
    d/dt(e60_mab_spleen) <- koff60 * e60_mabfc_spleen - kon60_mab * e60_mab_spleen * e60_fcrn_spleen + (e74a_mab_spleen - e60_mab_spleen) / mtt_endosome
    d/dt(e60_mabfc_spleen) <- kon60_mab * e60_mab_spleen * e60_fcrn_spleen - koff60 * e60_mabfc_spleen + (e74a_mabfc_spleen - e60_mabfc_spleen) / mtt_endosome
    d/dt(e74b_mab_spleen) <- koff74 * e74b_mabfc_spleen - kon74 * e74b_mab_spleen * e74b_fcrn_spleen - exo_mab_spleen / vsub_spleen
    d/dt(e74b_mabfc_spleen) <- kon74 * e74b_mab_spleen * e74b_fcrn_spleen - koff74 * e74b_mabfc_spleen + (e60_mabfc_spleen - e74b_mabfc_spleen) / mtt_endosome
    d/dt(e74a_fcrn_spleen) <- koff74 * (e74a_iggfc_spleen + e74a_mabfc_spleen) - kon74 * (e74a_igg_spleen + e74a_mab_spleen) * e74a_fcrn_spleen + (e74b_fcrn_spleen - e74a_fcrn_spleen) / mtt_endosome
    d/dt(e60_fcrn_spleen) <- koff60 * (e60_iggfc_spleen + e60_mabfc_spleen) - (kon60_igg * e60_igg_spleen + kon60_mab * e60_mab_spleen) * e60_fcrn_spleen + (e74a_fcrn_spleen - e60_fcrn_spleen) / mtt_endosome
    d/dt(e74b_fcrn_spleen) <- koff74 * (e74b_iggfc_spleen + e74b_mabfc_spleen) - kon74 * (e74b_igg_spleen + e74b_mab_spleen) * e74b_fcrn_spleen + (e60_fcrn_spleen - e74b_fcrn_spleen) / mtt_endosome
    # ==== GI Tract ====
    tp_igg_gi <- (pss_igg * q_lymph_gut * (c_vasc_igg_gi - c_inter_igg_gi) * dfs_igg + psl_igg * q_lymph_gut * (c_vasc_igg_gi - c_inter_igg_gi) * dfl_igg + fjl * q_lymph_gut * (1 - sigma_l_igg) * c_vasc_igg_gi + fjs * q_lymph_gut * (1 - sigma_s_igg) * c_vasc_igg_gi)
    exo_igg_gi <- cl_gut_vascular_pinocytosis * e74b_igg_gi
    d/dt(vasc_igg_gi) <- (q_gut * c_arterial_igg - (q_gut - q_lymph_gut) * c_vasc_igg_gi - cl_gut_vascular_pinocytosis * c_vasc_igg_gi + f_recyc * exo_igg_gi - tp_igg_gi) / 1000
    d/dt(inter_igg_gi) <- ((1 - f_recyc) * exo_igg_gi - cl_gut_vascular_pinocytosis * c_inter_igg_gi - (1 - reflection_lymph) * q_lymph_gut * c_inter_igg_gi + tp_igg_gi) / 1000
    d/dt(e74a_igg_gi) <- cl_gut_vascular_pinocytosis * (c_vasc_igg_gi + c_inter_igg_gi) / vsub_gi + koff74 * e74a_iggfc_gi - kon74 * e74a_igg_gi * e74a_fcrn_gi - e74a_igg_gi / mtt_endosome
    d/dt(e74a_iggfc_gi) <- kon74 * e74a_igg_gi * e74a_fcrn_gi - koff74 * e74a_iggfc_gi + (e74b_iggfc_gi - e74a_iggfc_gi) / mtt_endosome
    d/dt(e60_igg_gi) <- koff60 * e60_iggfc_gi - kon60_igg * e60_igg_gi * e60_fcrn_gi + (e74a_igg_gi - e60_igg_gi) / mtt_endosome
    d/dt(e60_iggfc_gi) <- kon60_igg * e60_igg_gi * e60_fcrn_gi - koff60 * e60_iggfc_gi + (e74a_iggfc_gi - e60_iggfc_gi) / mtt_endosome
    d/dt(e74b_igg_gi) <- koff74 * e74b_iggfc_gi - kon74 * e74b_igg_gi * e74b_fcrn_gi - exo_igg_gi / vsub_gi
    d/dt(e74b_iggfc_gi) <- kon74 * e74b_igg_gi * e74b_fcrn_gi - koff74 * e74b_iggfc_gi + (e60_iggfc_gi - e74b_iggfc_gi) / mtt_endosome
    tp_mab_gi <- sdiffconv * (pss_mab * q_lymph_gut * (c_vasc_mab_gi - c_inter_mab_gi) * dfs_mab + psl_mab * q_lymph_gut * (c_vasc_mab_gi - c_inter_mab_gi) * dfl_mab + fjl * q_lymph_gut * (1 - sigma_l_mab) * c_vasc_mab_gi + fjs * q_lymph_gut * (1 - sigma_s_mab) * c_vasc_mab_gi)
    exo_mab_gi <- spino * cl_gut_vascular_pinocytosis * e74b_mab_gi
    d/dt(vasc_mab_gi) <- (q_gut * c_arterial_mab - (q_gut - q_lymph_gut) * c_vasc_mab_gi - spino * cl_gut_vascular_pinocytosis * c_vasc_mab_gi + f_recyc * exo_mab_gi - tp_mab_gi) / 1000
    d/dt(inter_mab_gi) <- ((1 - f_recyc) * exo_mab_gi - spino * cl_gut_vascular_pinocytosis * c_inter_mab_gi - (1 - reflection_lymph) * q_lymph_gut * c_inter_mab_gi + tp_mab_gi) / 1000
    d/dt(e74a_mab_gi) <- spino * cl_gut_vascular_pinocytosis * (c_vasc_mab_gi + c_inter_mab_gi) / vsub_gi + koff74 * e74a_mabfc_gi - kon74 * e74a_mab_gi * e74a_fcrn_gi - e74a_mab_gi / mtt_endosome
    d/dt(e74a_mabfc_gi) <- kon74 * e74a_mab_gi * e74a_fcrn_gi - koff74 * e74a_mabfc_gi + (e74b_mabfc_gi - e74a_mabfc_gi) / mtt_endosome
    d/dt(e60_mab_gi) <- koff60 * e60_mabfc_gi - kon60_mab * e60_mab_gi * e60_fcrn_gi + (e74a_mab_gi - e60_mab_gi) / mtt_endosome
    d/dt(e60_mabfc_gi) <- kon60_mab * e60_mab_gi * e60_fcrn_gi - koff60 * e60_mabfc_gi + (e74a_mabfc_gi - e60_mabfc_gi) / mtt_endosome
    d/dt(e74b_mab_gi) <- koff74 * e74b_mabfc_gi - kon74 * e74b_mab_gi * e74b_fcrn_gi - exo_mab_gi / vsub_gi
    d/dt(e74b_mabfc_gi) <- kon74 * e74b_mab_gi * e74b_fcrn_gi - koff74 * e74b_mabfc_gi + (e60_mabfc_gi - e74b_mabfc_gi) / mtt_endosome
    d/dt(e74a_fcrn_gi) <- koff74 * (e74a_iggfc_gi + e74a_mabfc_gi) - kon74 * (e74a_igg_gi + e74a_mab_gi) * e74a_fcrn_gi + (e74b_fcrn_gi - e74a_fcrn_gi) / mtt_endosome
    d/dt(e60_fcrn_gi) <- koff60 * (e60_iggfc_gi + e60_mabfc_gi) - (kon60_igg * e60_igg_gi + kon60_mab * e60_mab_gi) * e60_fcrn_gi + (e74a_fcrn_gi - e60_fcrn_gi) / mtt_endosome
    d/dt(e74b_fcrn_gi) <- koff74 * (e74b_iggfc_gi + e74b_mabfc_gi) - kon74 * (e74b_igg_gi + e74b_mab_gi) * e74b_fcrn_gi + (e60_fcrn_gi - e74b_fcrn_gi) / mtt_endosome
    # ==== Kidney ====
    tp_igg_kidney <- (pss_igg * q_lymph_kidney * (c_vasc_igg_kidney - c_inter_igg_kidney) * dfs_igg + psl_igg * q_lymph_kidney * (c_vasc_igg_kidney - c_inter_igg_kidney) * dfl_igg + fjl * q_lymph_kidney * (1 - sigma_l_igg) * c_vasc_igg_kidney + fjs * q_lymph_kidney * (1 - sigma_s_igg) * c_vasc_igg_kidney)
    exo_igg_kidney <- cl_kidney_vascular_pinocytosis * e74b_igg_kidney
    d/dt(vasc_igg_kidney) <- (q_kidney * c_arterial_igg - (q_kidney - q_lymph_kidney) * c_vasc_igg_kidney - cl_kidney_vascular_pinocytosis * c_vasc_igg_kidney + f_recyc * exo_igg_kidney - tp_igg_kidney) / 1000
    d/dt(inter_igg_kidney) <- ((1 - f_recyc) * exo_igg_kidney - cl_kidney_vascular_pinocytosis * c_inter_igg_kidney - (1 - reflection_lymph) * q_lymph_kidney * c_inter_igg_kidney + tp_igg_kidney) / 1000
    d/dt(e74a_igg_kidney) <- cl_kidney_vascular_pinocytosis * (c_vasc_igg_kidney + c_inter_igg_kidney) / vsub_kidney + koff74 * e74a_iggfc_kidney - kon74 * e74a_igg_kidney * e74a_fcrn_kidney - e74a_igg_kidney / mtt_endosome
    d/dt(e74a_iggfc_kidney) <- kon74 * e74a_igg_kidney * e74a_fcrn_kidney - koff74 * e74a_iggfc_kidney + (e74b_iggfc_kidney - e74a_iggfc_kidney) / mtt_endosome
    d/dt(e60_igg_kidney) <- koff60 * e60_iggfc_kidney - kon60_igg * e60_igg_kidney * e60_fcrn_kidney + (e74a_igg_kidney - e60_igg_kidney) / mtt_endosome
    d/dt(e60_iggfc_kidney) <- kon60_igg * e60_igg_kidney * e60_fcrn_kidney - koff60 * e60_iggfc_kidney + (e74a_iggfc_kidney - e60_iggfc_kidney) / mtt_endosome
    d/dt(e74b_igg_kidney) <- koff74 * e74b_iggfc_kidney - kon74 * e74b_igg_kidney * e74b_fcrn_kidney - exo_igg_kidney / vsub_kidney
    d/dt(e74b_iggfc_kidney) <- kon74 * e74b_igg_kidney * e74b_fcrn_kidney - koff74 * e74b_iggfc_kidney + (e60_iggfc_kidney - e74b_iggfc_kidney) / mtt_endosome
    tp_mab_kidney <- sdiffconv * (pss_mab * q_lymph_kidney * (c_vasc_mab_kidney - c_inter_mab_kidney) * dfs_mab + psl_mab * q_lymph_kidney * (c_vasc_mab_kidney - c_inter_mab_kidney) * dfl_mab + fjl * q_lymph_kidney * (1 - sigma_l_mab) * c_vasc_mab_kidney + fjs * q_lymph_kidney * (1 - sigma_s_mab) * c_vasc_mab_kidney)
    exo_mab_kidney <- spino * cl_kidney_vascular_pinocytosis * e74b_mab_kidney
    d/dt(vasc_mab_kidney) <- (q_kidney * c_arterial_mab - (q_kidney - q_lymph_kidney) * c_vasc_mab_kidney - spino * cl_kidney_vascular_pinocytosis * c_vasc_mab_kidney + f_recyc * exo_mab_kidney - tp_mab_kidney) / 1000
    d/dt(inter_mab_kidney) <- ((1 - f_recyc) * exo_mab_kidney - spino * cl_kidney_vascular_pinocytosis * c_inter_mab_kidney - (1 - reflection_lymph) * q_lymph_kidney * c_inter_mab_kidney + tp_mab_kidney) / 1000
    d/dt(e74a_mab_kidney) <- spino * cl_kidney_vascular_pinocytosis * (c_vasc_mab_kidney + c_inter_mab_kidney) / vsub_kidney + koff74 * e74a_mabfc_kidney - kon74 * e74a_mab_kidney * e74a_fcrn_kidney - e74a_mab_kidney / mtt_endosome
    d/dt(e74a_mabfc_kidney) <- kon74 * e74a_mab_kidney * e74a_fcrn_kidney - koff74 * e74a_mabfc_kidney + (e74b_mabfc_kidney - e74a_mabfc_kidney) / mtt_endosome
    d/dt(e60_mab_kidney) <- koff60 * e60_mabfc_kidney - kon60_mab * e60_mab_kidney * e60_fcrn_kidney + (e74a_mab_kidney - e60_mab_kidney) / mtt_endosome
    d/dt(e60_mabfc_kidney) <- kon60_mab * e60_mab_kidney * e60_fcrn_kidney - koff60 * e60_mabfc_kidney + (e74a_mabfc_kidney - e60_mabfc_kidney) / mtt_endosome
    d/dt(e74b_mab_kidney) <- koff74 * e74b_mabfc_kidney - kon74 * e74b_mab_kidney * e74b_fcrn_kidney - exo_mab_kidney / vsub_kidney
    d/dt(e74b_mabfc_kidney) <- kon74 * e74b_mab_kidney * e74b_fcrn_kidney - koff74 * e74b_mabfc_kidney + (e60_mabfc_kidney - e74b_mabfc_kidney) / mtt_endosome
    d/dt(e74a_fcrn_kidney) <- koff74 * (e74a_iggfc_kidney + e74a_mabfc_kidney) - kon74 * (e74a_igg_kidney + e74a_mab_kidney) * e74a_fcrn_kidney + (e74b_fcrn_kidney - e74a_fcrn_kidney) / mtt_endosome
    d/dt(e60_fcrn_kidney) <- koff60 * (e60_iggfc_kidney + e60_mabfc_kidney) - (kon60_igg * e60_igg_kidney + kon60_mab * e60_mab_kidney) * e60_fcrn_kidney + (e74a_fcrn_kidney - e60_fcrn_kidney) / mtt_endosome
    d/dt(e74b_fcrn_kidney) <- koff74 * (e74b_iggfc_kidney + e74b_mabfc_kidney) - kon74 * (e74b_igg_kidney + e74b_mab_kidney) * e74b_fcrn_kidney + (e60_fcrn_kidney - e74b_fcrn_kidney) / mtt_endosome
    # ==== Muscle ====
    tp_igg_muscle <- (pss_igg * q_lymph_muscle * (c_vasc_igg_muscle - c_inter_igg_muscle) * dfs_igg + psl_igg * q_lymph_muscle * (c_vasc_igg_muscle - c_inter_igg_muscle) * dfl_igg + fjl * q_lymph_muscle * (1 - sigma_l_igg) * c_vasc_igg_muscle + fjs * q_lymph_muscle * (1 - sigma_s_igg) * c_vasc_igg_muscle)
    exo_igg_muscle <- cl_muscle_vascular_pinocytosis * e74b_igg_muscle
    d/dt(vasc_igg_muscle) <- (q_muscle * c_arterial_igg - (q_muscle - q_lymph_muscle) * c_vasc_igg_muscle - cl_muscle_vascular_pinocytosis * c_vasc_igg_muscle + f_recyc * exo_igg_muscle - tp_igg_muscle) / 1000
    d/dt(inter_igg_muscle) <- ((1 - f_recyc) * exo_igg_muscle - cl_muscle_vascular_pinocytosis * c_inter_igg_muscle - (1 - reflection_lymph) * q_lymph_muscle * c_inter_igg_muscle + tp_igg_muscle) / 1000
    d/dt(e74a_igg_muscle) <- cl_muscle_vascular_pinocytosis * (c_vasc_igg_muscle + c_inter_igg_muscle) / vsub_muscle + koff74 * e74a_iggfc_muscle - kon74 * e74a_igg_muscle * e74a_fcrn_muscle - e74a_igg_muscle / mtt_endosome
    d/dt(e74a_iggfc_muscle) <- kon74 * e74a_igg_muscle * e74a_fcrn_muscle - koff74 * e74a_iggfc_muscle + (e74b_iggfc_muscle - e74a_iggfc_muscle) / mtt_endosome
    d/dt(e60_igg_muscle) <- koff60 * e60_iggfc_muscle - kon60_igg * e60_igg_muscle * e60_fcrn_muscle + (e74a_igg_muscle - e60_igg_muscle) / mtt_endosome
    d/dt(e60_iggfc_muscle) <- kon60_igg * e60_igg_muscle * e60_fcrn_muscle - koff60 * e60_iggfc_muscle + (e74a_iggfc_muscle - e60_iggfc_muscle) / mtt_endosome
    d/dt(e74b_igg_muscle) <- koff74 * e74b_iggfc_muscle - kon74 * e74b_igg_muscle * e74b_fcrn_muscle - exo_igg_muscle / vsub_muscle
    d/dt(e74b_iggfc_muscle) <- kon74 * e74b_igg_muscle * e74b_fcrn_muscle - koff74 * e74b_iggfc_muscle + (e60_iggfc_muscle - e74b_iggfc_muscle) / mtt_endosome
    tp_mab_muscle <- sdiffconv * (pss_mab * q_lymph_muscle * (c_vasc_mab_muscle - c_inter_mab_muscle) * dfs_mab + psl_mab * q_lymph_muscle * (c_vasc_mab_muscle - c_inter_mab_muscle) * dfl_mab + fjl * q_lymph_muscle * (1 - sigma_l_mab) * c_vasc_mab_muscle + fjs * q_lymph_muscle * (1 - sigma_s_mab) * c_vasc_mab_muscle)
    exo_mab_muscle <- spino * cl_muscle_vascular_pinocytosis * e74b_mab_muscle
    d/dt(vasc_mab_muscle) <- (q_muscle * c_arterial_mab - (q_muscle - q_lymph_muscle) * c_vasc_mab_muscle - spino * cl_muscle_vascular_pinocytosis * c_vasc_mab_muscle + f_recyc * exo_mab_muscle - tp_mab_muscle) / 1000
    d/dt(inter_mab_muscle) <- ((1 - f_recyc) * exo_mab_muscle - spino * cl_muscle_vascular_pinocytosis * c_inter_mab_muscle - (1 - reflection_lymph) * q_lymph_muscle * c_inter_mab_muscle + tp_mab_muscle) / 1000
    d/dt(e74a_mab_muscle) <- spino * cl_muscle_vascular_pinocytosis * (c_vasc_mab_muscle + c_inter_mab_muscle) / vsub_muscle + koff74 * e74a_mabfc_muscle - kon74 * e74a_mab_muscle * e74a_fcrn_muscle - e74a_mab_muscle / mtt_endosome
    d/dt(e74a_mabfc_muscle) <- kon74 * e74a_mab_muscle * e74a_fcrn_muscle - koff74 * e74a_mabfc_muscle + (e74b_mabfc_muscle - e74a_mabfc_muscle) / mtt_endosome
    d/dt(e60_mab_muscle) <- koff60 * e60_mabfc_muscle - kon60_mab * e60_mab_muscle * e60_fcrn_muscle + (e74a_mab_muscle - e60_mab_muscle) / mtt_endosome
    d/dt(e60_mabfc_muscle) <- kon60_mab * e60_mab_muscle * e60_fcrn_muscle - koff60 * e60_mabfc_muscle + (e74a_mabfc_muscle - e60_mabfc_muscle) / mtt_endosome
    d/dt(e74b_mab_muscle) <- koff74 * e74b_mabfc_muscle - kon74 * e74b_mab_muscle * e74b_fcrn_muscle - exo_mab_muscle / vsub_muscle
    d/dt(e74b_mabfc_muscle) <- kon74 * e74b_mab_muscle * e74b_fcrn_muscle - koff74 * e74b_mabfc_muscle + (e60_mabfc_muscle - e74b_mabfc_muscle) / mtt_endosome
    d/dt(e74a_fcrn_muscle) <- koff74 * (e74a_iggfc_muscle + e74a_mabfc_muscle) - kon74 * (e74a_igg_muscle + e74a_mab_muscle) * e74a_fcrn_muscle + (e74b_fcrn_muscle - e74a_fcrn_muscle) / mtt_endosome
    d/dt(e60_fcrn_muscle) <- koff60 * (e60_iggfc_muscle + e60_mabfc_muscle) - (kon60_igg * e60_igg_muscle + kon60_mab * e60_mab_muscle) * e60_fcrn_muscle + (e74a_fcrn_muscle - e60_fcrn_muscle) / mtt_endosome
    d/dt(e74b_fcrn_muscle) <- koff74 * (e74b_iggfc_muscle + e74b_mabfc_muscle) - kon74 * (e74b_igg_muscle + e74b_mab_muscle) * e74b_fcrn_muscle + (e60_fcrn_muscle - e74b_fcrn_muscle) / mtt_endosome
    # ==== Skin ====
    tp_igg_skin <- (pss_igg * q_lymph_skin * (c_vasc_igg_skin - c_inter_igg_skin) * dfs_igg + psl_igg * q_lymph_skin * (c_vasc_igg_skin - c_inter_igg_skin) * dfl_igg + fjl * q_lymph_skin * (1 - sigma_l_igg) * c_vasc_igg_skin + fjs * q_lymph_skin * (1 - sigma_s_igg) * c_vasc_igg_skin)
    exo_igg_skin <- cl_skin_vascular_pinocytosis * e74b_igg_skin
    d/dt(vasc_igg_skin) <- (q_skin * c_arterial_igg - (q_skin - q_lymph_skin) * c_vasc_igg_skin - cl_skin_vascular_pinocytosis * c_vasc_igg_skin + f_recyc * exo_igg_skin - tp_igg_skin) / 1000
    d/dt(inter_igg_skin) <- ((1 - f_recyc) * exo_igg_skin - cl_skin_vascular_pinocytosis * c_inter_igg_skin - (1 - reflection_lymph) * q_lymph_skin * c_inter_igg_skin + tp_igg_skin) / 1000
    d/dt(e74a_igg_skin) <- cl_skin_vascular_pinocytosis * (c_vasc_igg_skin + c_inter_igg_skin) / vsub_skin + koff74 * e74a_iggfc_skin - kon74 * e74a_igg_skin * e74a_fcrn_skin - e74a_igg_skin / mtt_endosome
    d/dt(e74a_iggfc_skin) <- kon74 * e74a_igg_skin * e74a_fcrn_skin - koff74 * e74a_iggfc_skin + (e74b_iggfc_skin - e74a_iggfc_skin) / mtt_endosome
    d/dt(e60_igg_skin) <- koff60 * e60_iggfc_skin - kon60_igg * e60_igg_skin * e60_fcrn_skin + (e74a_igg_skin - e60_igg_skin) / mtt_endosome
    d/dt(e60_iggfc_skin) <- kon60_igg * e60_igg_skin * e60_fcrn_skin - koff60 * e60_iggfc_skin + (e74a_iggfc_skin - e60_iggfc_skin) / mtt_endosome
    d/dt(e74b_igg_skin) <- koff74 * e74b_iggfc_skin - kon74 * e74b_igg_skin * e74b_fcrn_skin - exo_igg_skin / vsub_skin
    d/dt(e74b_iggfc_skin) <- kon74 * e74b_igg_skin * e74b_fcrn_skin - koff74 * e74b_iggfc_skin + (e60_iggfc_skin - e74b_iggfc_skin) / mtt_endosome
    tp_mab_skin <- sdiffconv * (pss_mab * q_lymph_skin * (c_vasc_mab_skin - c_inter_mab_skin) * dfs_mab + psl_mab * q_lymph_skin * (c_vasc_mab_skin - c_inter_mab_skin) * dfl_mab + fjl * q_lymph_skin * (1 - sigma_l_mab) * c_vasc_mab_skin + fjs * q_lymph_skin * (1 - sigma_s_mab) * c_vasc_mab_skin)
    exo_mab_skin <- spino * cl_skin_vascular_pinocytosis * e74b_mab_skin
    d/dt(vasc_mab_skin) <- (q_skin * c_arterial_mab - (q_skin - q_lymph_skin) * c_vasc_mab_skin - spino * cl_skin_vascular_pinocytosis * c_vasc_mab_skin + f_recyc * exo_mab_skin - tp_mab_skin) / 1000
    d/dt(inter_mab_skin) <- ((1 - f_recyc) * exo_mab_skin - spino * cl_skin_vascular_pinocytosis * c_inter_mab_skin - (1 - reflection_lymph) * q_lymph_skin * c_inter_mab_skin + tp_mab_skin) / 1000
    d/dt(e74a_mab_skin) <- spino * cl_skin_vascular_pinocytosis * (c_vasc_mab_skin + c_inter_mab_skin) / vsub_skin + koff74 * e74a_mabfc_skin - kon74 * e74a_mab_skin * e74a_fcrn_skin - e74a_mab_skin / mtt_endosome
    d/dt(e74a_mabfc_skin) <- kon74 * e74a_mab_skin * e74a_fcrn_skin - koff74 * e74a_mabfc_skin + (e74b_mabfc_skin - e74a_mabfc_skin) / mtt_endosome
    d/dt(e60_mab_skin) <- koff60 * e60_mabfc_skin - kon60_mab * e60_mab_skin * e60_fcrn_skin + (e74a_mab_skin - e60_mab_skin) / mtt_endosome
    d/dt(e60_mabfc_skin) <- kon60_mab * e60_mab_skin * e60_fcrn_skin - koff60 * e60_mabfc_skin + (e74a_mabfc_skin - e60_mabfc_skin) / mtt_endosome
    d/dt(e74b_mab_skin) <- koff74 * e74b_mabfc_skin - kon74 * e74b_mab_skin * e74b_fcrn_skin - exo_mab_skin / vsub_skin
    d/dt(e74b_mabfc_skin) <- kon74 * e74b_mab_skin * e74b_fcrn_skin - koff74 * e74b_mabfc_skin + (e60_mabfc_skin - e74b_mabfc_skin) / mtt_endosome
    d/dt(e74a_fcrn_skin) <- koff74 * (e74a_iggfc_skin + e74a_mabfc_skin) - kon74 * (e74a_igg_skin + e74a_mab_skin) * e74a_fcrn_skin + (e74b_fcrn_skin - e74a_fcrn_skin) / mtt_endosome
    d/dt(e60_fcrn_skin) <- koff60 * (e60_iggfc_skin + e60_mabfc_skin) - (kon60_igg * e60_igg_skin + kon60_mab * e60_mab_skin) * e60_fcrn_skin + (e74a_fcrn_skin - e60_fcrn_skin) / mtt_endosome
    d/dt(e74b_fcrn_skin) <- koff74 * (e74b_iggfc_skin + e74b_mabfc_skin) - kon74 * (e74b_igg_skin + e74b_mab_skin) * e74b_fcrn_skin + (e60_fcrn_skin - e74b_fcrn_skin) / mtt_endosome
    # ==== Other ====
    tp_igg_other <- (pss_igg * q_lymph_other * (c_vasc_igg_other - c_inter_igg_other) * dfs_igg + psl_igg * q_lymph_other * (c_vasc_igg_other - c_inter_igg_other) * dfl_igg + fjl * q_lymph_other * (1 - sigma_l_igg) * c_vasc_igg_other + fjs * q_lymph_other * (1 - sigma_s_igg) * c_vasc_igg_other)
    exo_igg_other <- cl_other_vascular_pinocytosis * e74b_igg_other
    d/dt(vasc_igg_other) <- (q_other * c_arterial_igg - (q_other - q_lymph_other) * c_vasc_igg_other - cl_other_vascular_pinocytosis * c_vasc_igg_other + f_recyc * exo_igg_other - tp_igg_other) / 1000
    d/dt(inter_igg_other) <- ((1 - f_recyc) * exo_igg_other - cl_other_vascular_pinocytosis * c_inter_igg_other - (1 - reflection_lymph) * q_lymph_other * c_inter_igg_other + tp_igg_other) / 1000
    d/dt(e74a_igg_other) <- cl_other_vascular_pinocytosis * (c_vasc_igg_other + c_inter_igg_other) / vsub_other + koff74 * e74a_iggfc_other - kon74 * e74a_igg_other * e74a_fcrn_other - e74a_igg_other / mtt_endosome
    d/dt(e74a_iggfc_other) <- kon74 * e74a_igg_other * e74a_fcrn_other - koff74 * e74a_iggfc_other + (e74b_iggfc_other - e74a_iggfc_other) / mtt_endosome
    d/dt(e60_igg_other) <- koff60 * e60_iggfc_other - kon60_igg * e60_igg_other * e60_fcrn_other + (e74a_igg_other - e60_igg_other) / mtt_endosome
    d/dt(e60_iggfc_other) <- kon60_igg * e60_igg_other * e60_fcrn_other - koff60 * e60_iggfc_other + (e74a_iggfc_other - e60_iggfc_other) / mtt_endosome
    d/dt(e74b_igg_other) <- koff74 * e74b_iggfc_other - kon74 * e74b_igg_other * e74b_fcrn_other - exo_igg_other / vsub_other
    d/dt(e74b_iggfc_other) <- kon74 * e74b_igg_other * e74b_fcrn_other - koff74 * e74b_iggfc_other + (e60_iggfc_other - e74b_iggfc_other) / mtt_endosome
    tp_mab_other <- sdiffconv * (pss_mab * q_lymph_other * (c_vasc_mab_other - c_inter_mab_other) * dfs_mab + psl_mab * q_lymph_other * (c_vasc_mab_other - c_inter_mab_other) * dfl_mab + fjl * q_lymph_other * (1 - sigma_l_mab) * c_vasc_mab_other + fjs * q_lymph_other * (1 - sigma_s_mab) * c_vasc_mab_other)
    exo_mab_other <- spino * cl_other_vascular_pinocytosis * e74b_mab_other
    d/dt(vasc_mab_other) <- (q_other * c_arterial_mab - (q_other - q_lymph_other) * c_vasc_mab_other - spino * cl_other_vascular_pinocytosis * c_vasc_mab_other + f_recyc * exo_mab_other - tp_mab_other) / 1000
    d/dt(inter_mab_other) <- ((1 - f_recyc) * exo_mab_other - spino * cl_other_vascular_pinocytosis * c_inter_mab_other - (1 - reflection_lymph) * q_lymph_other * c_inter_mab_other + tp_mab_other) / 1000
    d/dt(e74a_mab_other) <- spino * cl_other_vascular_pinocytosis * (c_vasc_mab_other + c_inter_mab_other) / vsub_other + koff74 * e74a_mabfc_other - kon74 * e74a_mab_other * e74a_fcrn_other - e74a_mab_other / mtt_endosome
    d/dt(e74a_mabfc_other) <- kon74 * e74a_mab_other * e74a_fcrn_other - koff74 * e74a_mabfc_other + (e74b_mabfc_other - e74a_mabfc_other) / mtt_endosome
    d/dt(e60_mab_other) <- koff60 * e60_mabfc_other - kon60_mab * e60_mab_other * e60_fcrn_other + (e74a_mab_other - e60_mab_other) / mtt_endosome
    d/dt(e60_mabfc_other) <- kon60_mab * e60_mab_other * e60_fcrn_other - koff60 * e60_mabfc_other + (e74a_mabfc_other - e60_mabfc_other) / mtt_endosome
    d/dt(e74b_mab_other) <- koff74 * e74b_mabfc_other - kon74 * e74b_mab_other * e74b_fcrn_other - exo_mab_other / vsub_other
    d/dt(e74b_mabfc_other) <- kon74 * e74b_mab_other * e74b_fcrn_other - koff74 * e74b_mabfc_other + (e60_mabfc_other - e74b_mabfc_other) / mtt_endosome
    d/dt(e74a_fcrn_other) <- koff74 * (e74a_iggfc_other + e74a_mabfc_other) - kon74 * (e74a_igg_other + e74a_mab_other) * e74a_fcrn_other + (e74b_fcrn_other - e74a_fcrn_other) / mtt_endosome
    d/dt(e60_fcrn_other) <- koff60 * (e60_iggfc_other + e60_mabfc_other) - (kon60_igg * e60_igg_other + kon60_mab * e60_mab_other) * e60_fcrn_other + (e74a_fcrn_other - e60_fcrn_other) / mtt_endosome
    d/dt(e74b_fcrn_other) <- koff74 * (e74b_iggfc_other + e74b_mabfc_other) - kon74 * (e74b_igg_other + e74b_mab_other) * e74b_fcrn_other + (e60_fcrn_other - e74b_fcrn_other) / mtt_endosome

    # ==== Central venous and arterial plasma (Supplement S5, Plasma) ====
    d/dt(venous_igg) <- ksyn_igg + ((q_liver + q_gut - q_lymph_gut + q_spleen - q_lymph_spleen - q_lymph_liver) * c_vasc_igg_liver + (q_heart - q_lymph_heart) * c_vasc_igg_heart + (q_kidney - q_lymph_kidney) * c_vasc_igg_kidney + (q_muscle - q_lymph_muscle) * c_vasc_igg_muscle + (q_skin - q_lymph_skin) * c_vasc_igg_skin + (q_other - q_lymph_other) * c_vasc_igg_other - q_lung * c_venous_igg + q_lymves * c_lymves_igg) / 1000
    d/dt(arterial_igg) <- ((q_lung - q_lymph_lung) * c_vasc_igg_lung - (q_heart + q_liver + q_spleen + q_gut + q_kidney + q_muscle + q_skin + q_other) * c_arterial_igg) / 1000
    d/dt(venous_mab) <- ((q_liver + q_gut - q_lymph_gut + q_spleen - q_lymph_spleen - q_lymph_liver) * c_vasc_mab_liver + (q_heart - q_lymph_heart) * c_vasc_mab_heart + (q_kidney - q_lymph_kidney) * c_vasc_mab_kidney + (q_muscle - q_lymph_muscle) * c_vasc_mab_muscle + (q_skin - q_lymph_skin) * c_vasc_mab_skin + (q_other - q_lymph_other) * c_vasc_mab_other - q_lung * c_venous_mab + q_lymves * c_lymves_mab) / 1000
    d/dt(arterial_mab) <- ((q_lung - q_lymph_lung) * c_vasc_mab_lung - (q_heart + q_liver + q_spleen + q_gut + q_kidney + q_muscle + q_skin + q_other) * c_arterial_mab) / 1000

    # ==== Lymph node and lymphatic vessel (Hu & D'Argenio 2020 Eqs. 23-26) ====
    d/dt(lymnode_igg) <- ((1 - reflection_lymph) * q_lymph_lung * c_inter_igg_lung + (1 - reflection_lymph) * q_lymph_heart * c_inter_igg_heart + (1 - reflection_lymph) * q_lymph_liver * c_inter_igg_liver + (1 - reflection_lymph) * q_lymph_spleen * c_inter_igg_spleen + (1 - reflection_lymph) * q_lymph_gut * c_inter_igg_gi + (1 - reflection_lymph) * q_lymph_kidney * c_inter_igg_kidney + (1 - reflection_lymph) * q_lymph_muscle * c_inter_igg_muscle + (1 - reflection_lymph) * q_lymph_skin * c_inter_igg_skin + (1 - reflection_lymph) * q_lymph_other * c_inter_igg_other) / 1000 - k_lymnode * lymnode_igg
    d/dt(lymves_igg) <- k_lymnode * lymnode_igg - q_lymves * c_lymves_igg / 1000
    d/dt(lymnode_mab) <- ((1 - reflection_lymph) * q_lymph_lung * c_inter_mab_lung + (1 - reflection_lymph) * q_lymph_heart * c_inter_mab_heart + (1 - reflection_lymph) * q_lymph_liver * c_inter_mab_liver + (1 - reflection_lymph) * q_lymph_spleen * c_inter_mab_spleen + (1 - reflection_lymph) * q_lymph_gut * c_inter_mab_gi + (1 - reflection_lymph) * q_lymph_kidney * c_inter_mab_kidney + (1 - reflection_lymph) * q_lymph_muscle * c_inter_mab_muscle + (1 - reflection_lymph) * q_lymph_skin * c_inter_mab_skin + (1 - reflection_lymph) * q_lymph_other * c_inter_mab_other) / 1000 - k_lymnode * lymnode_mab
    d/dt(lymves_mab) <- k_lymnode * lymnode_mab - q_lymves * c_lymves_mab / 1000

    # ==== Initial conditions ====
    # Endogenous IgG starts at its steady state for the default physiology
    # (no mAb). The values were obtained by solving this model for 3000 days
    # from zero IgG with free FcRn at the Table 3 concentration in every
    # sub-compartment; they hold only for the default parameter values.
    # Free FcRn is written as its steady-state fraction of the organ FcRn
    # parameter; the remainder is bound in IgG-FcRn complexes.
    vasc_igg_lung(0) <- 4859.0577
    inter_igg_lung(0) <- 5521.2639
    e74a_igg_lung(0) <- 168765.28
    e74a_iggfc_lung(0) <- 31049.289
    e60_igg_lung(0) <- 166823.24
    e60_iggfc_lung(0) <- 32991.323
    e74b_igg_lung(0) <- 8953.3021
    e74b_iggfc_lung(0) <- 19557.235
    e74a_fcrn_lung(0) <- fcrn_lung * 0.059112467
    e60_fcrn_lung(0) <- fcrn_lung * 0.00026293146
    e74b_fcrn_lung(0) <- fcrn_lung * 0.40735651
    vasc_igg_heart(0) <- 214.93159
    inter_igg_heart(0) <- 1731.5692
    e74a_igg_heart(0) <- 171858.54
    e74a_iggfc_heart(0) <- 18999.847
    e60_igg_heart(0) <- 170663.58
    e60_iggfc_heart(0) <- 20194.808
    e74b_igg_heart(0) <- 6240.4974
    e74b_iggfc_heart(0) <- 10826.347
    e74a_fcrn_heart(0) <- fcrn_heart * 0.059413505
    e60_fcrn_heart(0) <- fcrn_heart * 0.00025705208
    e74b_fcrn_heart(0) <- fcrn_heart * 0.46404225
    vasc_igg_liver(0) <- 2149.3088
    inter_igg_liver(0) <-  13726.93
    e74a_igg_liver(0) <-  167821.2
    e74a_iggfc_liver(0) <- 31039.108
    e60_igg_liver(0) <- 165869.04
    e60_iggfc_liver(0) <- 32991.272
    e74b_igg_liver(0) <- 8952.5709
    e74b_iggfc_liver(0) <- 19556.783
    e74a_fcrn_liver(0) <- fcrn_liver * 0.059420982
    e60_fcrn_liver(0) <- fcrn_liver * 0.00026448042
    e74b_fcrn_liver(0) <- fcrn_liver * 0.40737022
    vasc_igg_spleen(0) <-  300.9549
    inter_igg_spleen(0) <- 1186.4565
    e74a_igg_spleen(0) <- 169002.31
    e74a_iggfc_spleen(0) <- 31051.606
    e60_igg_spleen(0) <- 167062.58
    e60_iggfc_spleen(0) <- 32991.336
    e74b_igg_spleen(0) <- 8937.5858
    e74b_iggfc_spleen(0) <- 19547.717
    e74a_fcrn_spleen(0) <- fcrn_spleen * 0.05904225
    e60_fcrn_spleen(0) <- fcrn_spleen * 0.00026254658
    e74b_fcrn_spleen(0) <- fcrn_spleen * 0.40764493
    vasc_igg_gi(0) <- 1504.7683
    inter_igg_gi(0) <- 12126.691
    e74a_igg_gi(0) <- 177563.03
    e74a_iggfc_gi(0) <- 3926.0307
    e60_igg_gi(0) <-  177310.1
    e60_iggfc_gi(0) <- 4178.9652
    e74b_igg_gi(0) <- 1685.2328
    e74b_iggfc_gi(0) <- 1648.8589
    e74a_fcrn_gi(0) <- fcrn_gi * 0.060758195
    e60_fcrn_gi(0) <- fcrn_gi * 0.00024757046
    e74b_fcrn_gi(0) <- fcrn_gi * 0.60553615
    vasc_igg_kidney(0) <- 429.94794
    inter_igg_kidney(0) <-  1709.181
    e74a_igg_kidney(0) <-  168614.2
    e74a_iggfc_kidney(0) <- 31047.704
    e60_igg_kidney(0) <- 166670.58
    e60_iggfc_kidney(0) <- 32991.315
    e74b_igg_kidney(0) <- 8955.8966
    e74b_iggfc_kidney(0) <- 19558.804
    e74a_fcrn_kidney(0) <- fcrn_kidney * 0.059160473
    e60_fcrn_kidney(0) <- fcrn_kidney * 0.00026317792
    e74b_fcrn_kidney(0) <- fcrn_kidney * 0.40730897
    vasc_igg_muscle(0) <- 3009.3522
    inter_igg_muscle(0) <- 122170.14
    e74a_igg_muscle(0) <- 163494.53
    e74a_iggfc_muscle(0) <- 30991.123
    e60_igg_muscle(0) <- 161494.62
    e60_iggfc_muscle(0) <-  32991.03
    e74b_igg_muscle(0) <- 8953.8104
    e74b_iggfc_muscle(0) <- 19557.487
    e74a_fcrn_muscle(0) <- fcrn_muscle * 0.060875057
    e60_fcrn_muscle(0) <- fcrn_muscle * 0.00027182049
    e74b_fcrn_muscle(0) <- fcrn_muscle * 0.40734887
    vasc_igg_skin(0) <- 644.86368
    inter_igg_skin(0) <- 38521.421
    e74a_igg_skin(0) <- 166647.41
    e74a_iggfc_skin(0) <- 31026.276
    e60_igg_skin(0) <- 164682.48
    e60_iggfc_skin(0) <- 32991.208
    e74b_igg_skin(0) <- 8949.9663
    e74b_iggfc_skin(0) <- 19555.194
    e74a_fcrn_skin(0) <- fcrn_skin * 0.05980981
    e60_fcrn_skin(0) <- fcrn_skin * 0.00026643221
    e74b_fcrn_skin(0) <- fcrn_skin * 0.40741837
    vasc_igg_other(0) <- 3890.5486
    inter_igg_other(0) <- 161744.74
    e74a_igg_other(0) <- 165838.31
    e74a_iggfc_other(0) <- 31017.418
    e60_igg_other(0) <- 163864.57
    e60_iggfc_other(0) <- 32991.163
    e74b_igg_other(0) <- 8954.1318
    e74b_iggfc_other(0) <- 19557.707
    e74a_fcrn_other(0) <- fcrn_other * 0.060078228
    e60_fcrn_other(0) <- fcrn_other * 0.00026779411
    e74b_fcrn_other(0) <- fcrn_other * 0.40734221
    venous_igg(0) <-  162722.2
    arterial_igg(0) <- 63085.008
    lymnode_igg(0) <- 9660.3414
    lymves_igg(0) <- 653.20934

    # ==== Observation ====
    # Peripheral sampling site: 0.7 skin + 0.3 muscle vascular concentration
    # (Methods, CmAbPeri = 0.7*CmAbvascSkin + 0.3*CmAbvascMuscle)
    Cc <- 0.7 * c_vasc_mab_skin + 0.3 * c_vasc_mab_muscle
    cigg_plasma <- 0.7 * c_vasc_igg_skin + 0.3 * c_vasc_igg_muscle
    Cc ~ add(addSd) + prop(propSd)
  })
}
