Budithi_2021_folfiri_colon_qsp <- function() {
  description <- paste(
    "QSP. Data-driven quantitative systems pharmacology model of FOLFIRI",
    "(folinic acid / leucovorin, fluorouracil (5-FU) and irinotecan) treatment",
    "of human colon cancer. Seventeen ODEs: a 14-state tumor-immune",
    "micro-environment network (naive, helper, cytotoxic and regulatory",
    "T-cells; naive and activated dendritic cells; macrophages; cancer and",
    "necrotic cells; HMGB1; the carcinogenic cytokine group mu1; the",
    "immunosuppressive group mu2; IFN-gamma; TGF-beta) coupled to three drug",
    "states (5-FU, irinotecan, leucovorin). The immune/cancer backbone is the",
    "non-dimensionalized model of Kirshtein 2020 (every cell/cytokine state is",
    "scaled by its steady-state value, so the untreated steady state is 1 by",
    "construction); Budithi 2021 adds the FOLFIRI drug interactions (direct and",
    "IFN-gamma- and leucovorin-enhanced 5-FU cytotoxicity, macrophage",
    "attenuation of 5-FU, irinotecan cytotoxicity and irinotecan depletion of",
    "regulatory T-cells, and 5-FU-driven dendritic-cell activation of helper",
    "and cytotoxic T-cells). Deterministic: the source reports no",
    "inter-individual variability and no residual-error model. Parameters are",
    "patient-immune-cluster-specific; the defaults packaged here are cluster 1",
    "(the deposited code's default and the largest validation cohort). The",
    "other four clusters' parameter vectors are given in the vignette.",
    sep = " "
  )
  reference <- paste(
    "Budithi A, Su S, Kirshtein A, Shahriyari L (2021). Data Driven",
    "Mathematical Model of FOLFIRI Treatment for Colon Cancer. Cancers (Basel)",
    "13(11):2632. doi:10.3390/cancers13112632. PMCID: PMC8198096.",
    "Immune/cancer backbone and its parameters: Kirshtein A, Akbarinejad S,",
    "Hao W, Le T, Su S, Aronow RA, Shahriyari L (2020). Data Driven",
    "Mathematical Model of Colon Cancer Progression. J Clin Med 9(12):3947.",
    "doi:10.3390/jcm9123947. Model equations from Section 2.1 and Appendix A;",
    "drug half-lives, dose data and parameter assumptions from Appendix A and",
    "Table 3. Numeric parameter values are the non-dimensional values produced",
    "by the authors' deposited code (qspmodel.py / folfiri_qspmodel.py,",
    "https://github.com/ShahriyariLab/",
    "Data-driven-mathematical-model-of-FOLFIRI-treatment-for-colon-cancer),",
    "re-run on each cluster's mean immune-cell fractions.",
    sep = " "
  )
  vignette <- "Budithi_2021_folfiri_colon_qsp"

  # The three drug states receive FOLFIRI infusions as dosing events (the Ainj
  # terms of Eqs A15-A17); without a dose they stay empty.
  dosing <- c("FU", "IR", "LV")

  # All 17 states are paper-mechanistic tumor-immune or drug species; none maps
  # onto a canonical PK compartment role. Names follow the paper's Table 1
  # symbols (Tn, Th, Tc, Tr naive/helper/cytotoxic/regulatory T-cells; Dn/D
  # naive/activated dendritic cells; M macrophages; C cancer; N necrotic; mu1,
  # mu2 cytokine groups; H HMGB1; Ig IFN-gamma; Gb TGF-beta; FU 5-FU; IR
  # irinotecan; LV leucovorin). Every cell/cytokine state is non-dimensional
  # (value / untreated steady-state value); the three drug states are
  # non-dimensional drug concentrations.
  paper_specific_compartments <- c(
    "Tn",
    "Th",
    "Tc",
    "Tr",
    "Dn",
    "D",
    "M",
    "C",
    "N",
    "mu1",
    "mu2",
    "H",
    "Ig",
    "Gb",
    "FU",
    "IR",
    "LV"
  )

  paper_specific_parameters <- c(
    "scale_necrotic_cancer",
    "ksec_cytokine_il6_il17_tcell_helper",
    "ksec_cytokine_il6_il17_macrophage",
    "ksec_cytokine_il6_il17_dendritic",
    "ksec_cytokine_suppressive_macrophage",
    "ksec_cytokine_suppressive_dendritic",
    "ksec_cytokine_suppressive_treg",
    "ksec_hmgb1_necrotic",
    "ksec_hmgb1_macrophage",
    "ksec_hmgb1_tcell_helper",
    "ksec_hmgb1_tcell_cytotoxic",
    "ksec_hmgb1_treg",
    "ksec_ifng_tcell_helper",
    "ksec_ifng_tcell_cytotoxic",
    "ksec_ifng_macrophage",
    "ksec_tgfb_macrophage",
    "ksec_tgfb_treg",
    "carrying_capacity_macrophage",
    "carrying_capacity_cancer",
    "ratio_th_tn",
    "ratio_tc_tn",
    "ratio_tr_tn",
    "ratio_d_dn",
    "scale_consumption_5fu_cancer",
    "scale_consumption_irinotecan_cancer",
    "scale_consumption_irinotecan_treg",
    "scale_consumption_leucovorin_cancer"
  )

  units <- list(
    time = "day",
    dosing = paste(
      "non-dimensional drug input. FOLFIRI is given as repeating cycles (12",
      "cycles of 14 days in the base case): a 1 h irinotecan infusion, then a",
      "1 h leucovorin infusion, then a 46 h 5-FU infusion. Each drug enters its",
      "own state (FU, IR, LV) as a zero-order infusion whose non-dimensional",
      "height is (cycle length / infusion duration) * the drug decay rate; see",
      "the vignette for the event-table construction",
      sep = " "
    ),
    concentration = paste(
      "dimensionless: cell and cytokine states are each scaled by their",
      "untreated steady-state value (steady state = 1); drug states are scaled",
      "by (daily median dose) / (drug decay rate)",
      sep = " "
    )
  )

  # No measured covariates enter the ODEs. Patients are stratified into five
  # immune clusters (K-means on 22 CIBERSORTx immune-cell fractions of TCGA
  # COAD tumors, Kirshtein 2020 / Figure 2); the cluster determines the whole
  # parameter set, not a within-model covariate effect, so it is documented in
  # population$notes and realized by swapping the parameter vector (vignette),
  # not as a covariateData entry.
  covariateData <- list()

  compartmentData <- list(
    Tn = list(
      analyte = "naive T-cells",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    Th = list(
      analyte = "helper T-cells",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    Tc = list(
      analyte = "cytotoxic cells (CD8+ T-cells and NK cells)",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    Tr = list(
      analyte = "regulatory T-cells",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    Dn = list(
      analyte = "naive dendritic cells",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    D = list(
      analyte = "activated dendritic cells",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    M = list(
      analyte = "macrophages",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    C = list(
      analyte = "cancer cells",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    N = list(
      analyte = "necrotic cells",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    mu1 = list(
      analyte = "carcinogenic cytokine group (IL-6, IL-17, IL-21, IL-22)",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    mu2 = list(
      analyte = "immunosuppressive agent group (IL-10, CCL20)",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    H = list(
      analyte = "HMGB1",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    Ig = list(
      analyte = "IFN-gamma",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    Gb = list(
      analyte = "TGF-beta",
      units = "dimensionless (fraction of steady state)",
      specimen = "tissue",
      verified = TRUE
    ),
    FU = list(
      analyte = "fluorouracil (5-FU)",
      units = "dimensionless (scaled drug concentration)",
      specimen = "tissue",
      verified = TRUE
    ),
    IR = list(
      analyte = "irinotecan",
      units = "dimensionless (scaled drug concentration)",
      specimen = "tissue",
      verified = TRUE
    ),
    LV = list(
      analyte = "leucovorin (folinic acid)",
      units = "dimensionless (scaled drug concentration)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 329L,
    disease_state = "colon adenocarcinoma (TCGA COAD primary tumors)",
    dose_range = paste(
      "FOLFIRI, median prescribed doses per cycle 5-FU 770 mg, leucovorin",
      "725 mg, irinotecan 300 mg; minimum doses 598 / 75 / 208 mg; median 12",
      "cycles of 14 days (Table 3).",
      sep = " "
    ),
    notes = paste(
      "Parameters are derived per immune cluster. RSEM-normalized RNA-seq of",
      "329 TCGA COAD primary tumors was deconvolved with CIBERSORTx and",
      "K-means clustered into five immune patterns (Kirshtein 2020). For each",
      "cluster the 63 non-dimensional backbone parameters are obtained by",
      "inverting the untreated steady-state balance from that cluster's mean",
      "immune-cell fractions, and the 16 drug parameters from the Appendix A",
      "assumptions; the untreated steady state is 1 for every cell/cytokine",
      "state in every cluster. Cluster 3 (highest regulatory-T / helper-T",
      "ratio) responds best to FOLFIRI and cluster 2 (lowest ratio) is most",
      "resistant. The defaults here are cluster 1; all five clusters' parameter",
      "vectors are tabulated in the vignette. Validation used tumor status at",
      "follow-up for 36 patients treated with 5-FU + leucovorin.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # All 79 parameters are non-dimensional and are held fixed (this is a
    # calibrated mechanistic model, not a fitted-with-uncertainty popPK
    # model). Time is in DAYS. Values are cluster 1; the other clusters are
    # in the vignette. Provenance: the 63 immune/cancer backbone parameters
    # (lam_* activation/production, del_* degradation/death, A_* sources,
    # M0/C0 capacities, alp_* naive-cell consumption scalings) are the
    # non-dimensional values the authors' deposited code
    # (qspmodel.py::parameters_from_assumptions) produces by inverting the
    # untreated steady-state balance from cluster 1's mean immune-cell
    # fractions together with the fixed bio-research rate constants, extreme
    # and mean values hardcoded in that code; the 16 FOLFIRI parameters are
    # the Appendix A assumptions (folfiri_qspmodel.py). A handful are fixed
    # bio-research constants shared across all clusters and traceable to the
    # paper directly: del_Tn/del_Th/del_Tc/del_Tr/del_D/del_M and
    # del_mu1/del_mu2/del_H/del_Ig/del_Gb are the globvals of Appendix A;
    # C0 = 2; del_5fu/del_Ir/del_LV are the Appendix A half-life conversions
    # (ln2 / 14 min, / 11.5 h, / 6.5 h); alp_IrC = alp_IrTr and
    # del_CIr = del_TrIr by the Appendix A equalities.
    # =====================================================================

    # --- Immune/cancer backbone (Kirshtein 2020; non-dimensional). ---
    kact_tcell_helper_dendritic <- fixed(2.139920192)
    label("helper T-cell activation by dendritic cells (1/day)")
    kact_tcell_helper_macrophage <- fixed(0.03917145411)
    label("helper T-cell activation by macrophages (1/day)")
    kact_tcell_helper_cytokine_il6_il17 <- fixed(0.01187095404)
    label("helper T-cell activation by mu1 cytokines (1/day)")
    kact_tcell_cytotoxic_tcell_helper <- fixed(3.250252642)
    label("cytotoxic-cell activation by helper T-cells (1/day)")
    kact_tcell_cytotoxic_dendritic <- fixed(0.6005301101)
    label("cytotoxic-cell activation by dendritic cells (1/day)")
    kact_treg_tcell_helper <- fixed(0.8289795471)
    label("regulatory T-cell activation by helper T-cells (1/day)")
    kact_treg_cytokine_suppressive <- fixed(0.05112031367)
    label("regulatory T-cell activation by mu2 agents (1/day)")
    kact_treg_tgfb <- fixed(0.06412036917)
    label("regulatory T-cell activation by TGF-beta (1/day)")
    kact_dendritic_hmgb1 <- fixed(0.2613429523)
    label("dendritic-cell activation by HMGB1 (1/day)")
    kact_dendritic_cancer <- fixed(0.1012876201)
    label("dendritic-cell activation by cancer cells (1/day)")
    kact_macrophage_cytokine_suppressive <- fixed(0.00060388579)
    label("macrophage activation by mu2 agents (1/day)")
    kact_macrophage_ifng <- fixed(0.0005453601471)
    label("macrophage activation by IFN-gamma (1/day)")
    kact_macrophage_tcell_helper <- fixed(0.02448190028)
    label("macrophage activation by helper T-cells (1/day)")
    kgrow_cancer <- fixed(0.005332312393)
    label("cancer-cell baseline proliferation rate (1/day)")
    kgrow_cancer_cytokine_il6_il17 <- fixed(0.003645252564)
    label("cancer-cell proliferation by mu1 cytokines (1/day)")
    scale_necrotic_cancer <- fixed(1.5)
    label("necrotic-cell production fraction from dying cancer (unitless)")
    ksec_cytokine_il6_il17_tcell_helper <- fixed(0.09515448363)
    label("mu1 production by helper T-cells (1/day)")
    ksec_cytokine_il6_il17_macrophage <- fixed(0.9686657121)
    label("mu1 production by macrophages (1/day)")
    ksec_cytokine_il6_il17_dendritic <- fixed(0.0061798043)
    label("mu1 production by dendritic cells (1/day)")
    ksec_cytokine_suppressive_macrophage <- fixed(3.685556427)
    label("mu2 production by macrophages (1/day)")
    ksec_cytokine_suppressive_dendritic <- fixed(0.1881021877)
    label("mu2 production by dendritic cells (1/day)")
    ksec_cytokine_suppressive_treg <- fixed(0.7463413855)
    label("mu2 production by regulatory T-cells (1/day)")
    ksec_hmgb1_necrotic <- fixed(56.64504095)
    label("HMGB1 release by necrotic cells (1/day)")
    ksec_hmgb1_macrophage <- fixed(1.460266769)
    label("HMGB1 secretion by macrophages (1/day)")
    ksec_hmgb1_tcell_helper <- fixed(0.2868913984)
    label("HMGB1 secretion by helper T-cells (1/day)")
    ksec_hmgb1_tcell_cytotoxic <- fixed(0.1599456608)
    label("HMGB1 secretion by cytotoxic cells (1/day)")
    ksec_hmgb1_treg <- fixed(0.1478552215)
    label("HMGB1 secretion by regulatory T-cells (1/day)")
    ksec_ifng_tcell_helper <- fixed(8.897986792)
    label("IFN-gamma secretion by helper T-cells (1/day)")
    ksec_ifng_tcell_cytotoxic <- fixed(19.84297034)
    label("IFN-gamma secretion by cytotoxic cells (1/day)")
    ksec_ifng_macrophage <- fixed(4.52904287)
    label("IFN-gamma secretion by macrophages (1/day)")
    ksec_tgfb_macrophage <- fixed(414.9672973)
    label("TGF-beta production by macrophages (1/day)")
    ksec_tgfb_treg <- fixed(84.03270273)
    label("TGF-beta production by regulatory T-cells (1/day)")
    kdeath_tcell_naive <- fixed(0.00094951)
    label("naive T-cell degradation rate (1/day)")
    kdeath_tcell_helper_cytokine_suppressive <- fixed(0.4291090099)
    label("helper T-cell inhibition by mu2 agents (1/day)")
    kdeath_tcell_helper_treg <- fixed(1.530853591)
    label("helper T-cell inhibition by regulatory T-cells (1/day)")
    kdeath_tcell_helper <- fixed(0.231)
    label("helper T-cell death rate (1/day)")
    kdeath_tcell_cytotoxic_cytokine_suppressive <- fixed(0.7541915932)
    label("cytotoxic-cell inhibition by mu2 agents (1/day)")
    kdeath_tcell_cytotoxic_treg <- fixed(2.690591159)
    label("cytotoxic-cell inhibition by regulatory T-cells (1/day)")
    kdeath_tcell_cytotoxic <- fixed(0.406)
    label("cytotoxic-cell death rate (1/day)")
    kdeath_treg_cytokine_il6_il17 <- fixed(0.7132202299)
    label("regulatory T-cell inhibition by mu1 cytokines (1/day)")
    kdeath_treg <- fixed(0.231)
    label("regulatory T-cell death rate (1/day)")
    kdeath_dendritic_hmgb1 <- fixed(0.03357714495)
    label("dendritic-cell maturation/loss rate by HMGB1 (1/day)")
    kdeath_dendritic_cancer <- fixed(0.05205342743)
    label("dendritic-cell apoptosis by cancer cells (1/day)")
    kdeath_dendritic <- fixed(0.277)
    label("dendritic-cell death rate (1/day)")
    kdeath_macrophage <- fixed(0.02)
    label("macrophage death rate (1/day)")
    kkill_cancer_tgfb <- fixed(0.0009159953623)
    label("cancer-cell suppression by TGF-beta (1/day)")
    kkill_cancer_ifng <- fixed(0.0006595069226)
    label("cancer-cell suppression by IFN-gamma (1/day)")
    kkill_cancer_tcell_cytotoxic <- fixed(0.002127022129)
    label("cancer-cell killing by cytotoxic cells (1/day)")
    kdeath_cancer <- fixed(0.0007862580643)
    label("cancer-cell baseline apoptosis rate (1/day)")
    kdeg_necrotic <- fixed(0.006733173718)
    label("necrotic-cell clearance rate (1/day)")
    kdeg_cytokine_il6_il17 <- fixed(1.07)
    label("mu1 cytokine degradation rate (1/day)")
    kdeg_cytokine_suppressive <- fixed(4.62)
    label("mu2 agent degradation rate (1/day)")
    kdeg_hmgb1 <- fixed(58.7)
    label("HMGB1 degradation rate (1/day)")
    kdeg_ifng <- fixed(33.27)
    label("IFN-gamma degradation rate (1/day)")
    kdeg_tgfb <- fixed(499)
    label("TGF-beta degradation rate (1/day)")
    kprod_tcell_naive <- fixed(1.500587989)
    label("naive T-cell source rate (1/day)")
    kprod_dendritic_naive <- fixed(1.026387849)
    label("naive dendritic-cell source rate (1/day)")
    carrying_capacity_macrophage <- fixed(1.780300648)
    label("total macrophage capacity (unitless)")
    carrying_capacity_cancer <- fixed(2)
    label("cancer-cell carrying capacity (unitless)")
    ratio_th_tn <- fixed(0.3108415595)
    label("naive T-cell consumption per helper-cell activation (unitless)")
    ratio_tc_tn <- fixed(0.173298185)
    label("naive T-cell consumption per cytotoxic-cell activation (unitless)")
    ratio_tr_tn <- fixed(0.1601984161)
    label("naive T-cell consumption per regulatory-cell activation (unitless)")
    ratio_d_dn <- fixed(1.973939205)
    label("naive dendritic-cell consumption per activation (unitless)")

    # --- FOLFIRI drug interactions (Budithi 2021 Appendix A; non-dimensional). ---
    kact_tcell_helper_dendritic_5fu <- fixed(0.01932269027)
    label("helper T-cell activation by 5-FU-transfected dendritic cells (1/day)")
    kact_tcell_cytotoxic_dendritic_5fu <- fixed(0.005422565457)
    label("cytotoxic-cell activation by 5-FU-transfected dendritic cells (1/day)")
    kkill_cancer_5fu_ifng <- fixed(0.0001786531298)
    label("cancer death by 5-FU enhanced by IFN-gamma (1/day)")
    kkill_attenuation_cancer_5fu_macrophage <- fixed(3.616603317e-06)
    label("reduction of 5-FU cancer-killing by macrophages (1/day)")
    scale_consumption_5fu_cancer <- fixed(8470.663786)
    label("5-FU consumed per unit cancer killed (unitless)")
    kel_5fu_dendritic <- fixed(9.878676501e-07)
    label("5-FU consumed in dendritic-cell T-cell activation (1/day)")
    kel_5fu <- fixed(71.3)
    label("5-FU elimination rate (1/day)")
    kkill_cancer_5fu <- fixed(0.00141992408)
    label("direct cancer-cell cytotoxicity of 5-FU (1/day)")
    kkill_cancer_5fu_leucovorin <- fixed(0.0005361692488)
    label("cancer death by combined 5-FU and leucovorin (1/day)")
    scale_consumption_irinotecan_cancer <- fixed(12.36009227)
    label("irinotecan consumed per unit cancer killed (unitless)")
    scale_consumption_irinotecan_treg <- fixed(12.36009227)
    label("irinotecan consumed per unit Treg depleted (unitless)")
    kkill_cancer_irinotecan <- fixed(0.0391043467)
    label("direct cancer-cell cytotoxicity of irinotecan (1/day)")
    kkill_treg_irinotecan <- fixed(0.0391043467)
    label("regulatory T-cell depletion by irinotecan (1/day)")
    kel_irinotecan <- fixed(1.45)
    label("irinotecan elimination rate (1/day)")
    kel_leucovorin <- fixed(2.56)
    label("leucovorin elimination rate (1/day)")
    scale_consumption_leucovorin_cancer <- fixed(314.1191946)
    label("leucovorin effectiveness in killing cancer (unitless)")
  })

  model({
    # =====================================================================
    # Budithi 2021 Appendix A (dimensional Eqs A1-A17; the solved system is
    # the non-dimensional form A18-A25 with the backbone equations of
    # Kirshtein 2020). Transcribed from the authors' deposited RHS
    # (folfiri_qspmodel.py::Colon_5fu_Functions.__call__). Drug infusions
    # (the Ainj terms of Eqs A15-A17) are supplied as dosing events into the
    # FU, IR and LV states, not written here.
    #
    # T-cells (Eqs A1-A4). Naive T-cells feed helper/cytotoxic/regulatory
    # activation, each scaled by alp_Tn*; 5-FU-loaded dendritic cells add
    # lam_ThD5fu / lam_TcD5fu activation terms; irinotecan depletes Tr.
    # =====================================================================
    d/dt(Tn) <- kprod_tcell_naive - kdeath_tcell_naive * Tn -
      ratio_tr_tn * Tn * (kact_treg_tcell_helper * Th + kact_treg_cytokine_suppressive * mu2 + kact_treg_tgfb * Gb) -
      ratio_th_tn * Tn * (kact_tcell_helper_dendritic * D + kact_tcell_helper_macrophage * M + kact_tcell_helper_cytokine_il6_il17 * mu1 + kact_tcell_helper_dendritic_5fu * D * FU) -
      ratio_tc_tn * Tn * (kact_tcell_cytotoxic_tcell_helper * Th + kact_tcell_cytotoxic_dendritic * D + kact_tcell_cytotoxic_dendritic_5fu * D * FU)
    d/dt(Th) <- -Th * (kdeath_tcell_helper + kdeath_tcell_helper_treg * Tr + kdeath_tcell_helper_cytokine_suppressive * mu2) +
      Tn * (kact_tcell_helper_dendritic * D + kact_tcell_helper_macrophage * M + kact_tcell_helper_cytokine_il6_il17 * mu1 + kact_tcell_helper_dendritic_5fu * D * FU)
    d/dt(Tc) <- -Tc * (kdeath_tcell_cytotoxic + kdeath_tcell_cytotoxic_treg * Tr + kdeath_tcell_cytotoxic_cytokine_suppressive * mu2) +
      Tn * (kact_tcell_cytotoxic_tcell_helper * Th + kact_tcell_cytotoxic_dendritic * D + kact_tcell_cytotoxic_dendritic_5fu * D * FU)
    d/dt(Tr) <- Tn * (kact_treg_tcell_helper * Th + kact_treg_cytokine_suppressive * mu2 + kact_treg_tgfb * Gb) -
      Tr * (kdeath_treg + kdeath_treg_cytokine_il6_il17 * mu1 + kkill_treg_irinotecan * IR)

    # Dendritic cells (Eqs A5-A6): activated by HMGB1 and cancer.
    d/dt(Dn) <- kprod_dendritic_naive - ratio_d_dn * Dn * (kact_dendritic_cancer * C + kact_dendritic_hmgb1 * H) - Dn * (kdeath_dendritic + kdeath_dendritic_hmgb1 * H)
    d/dt(D) <- Dn * (kact_dendritic_cancer * C + kact_dendritic_hmgb1 * H) - D * (kdeath_dendritic + kdeath_dendritic_cancer * C + kdeath_dendritic_hmgb1 * H)

    # Macrophages (Eq A7): logistic toward capacity M0.
    d/dt(M) <- -kdeath_macrophage * M + (carrying_capacity_macrophage - M) * (kact_macrophage_tcell_helper * Th + kact_macrophage_cytokine_suppressive * mu2 + kact_macrophage_ifng * Ig)

    # Cancer (Eq A8 / 15) and necrotic cells (Eq A9 / 16). The bracketed
    # cancer death rate is shared by both equations: baseline apoptosis,
    # cytotoxic/IFN-gamma/TGF-beta suppression, direct and IFN-gamma- and
    # leucovorin-enhanced 5-FU cytotoxicity (minus macrophage attenuation),
    # and irinotecan cytotoxicity.
    d/dt(C) <- C * (1 - C / carrying_capacity_cancer) * (kgrow_cancer + kgrow_cancer_cytokine_il6_il17 * mu1) -
      C * (kdeath_cancer + kkill_cancer_tcell_cytotoxic * Tc + kkill_cancer_ifng * Ig + kkill_cancer_tgfb * Gb +
        kkill_cancer_5fu * FU - kkill_attenuation_cancer_5fu_macrophage * M * FU + kkill_cancer_5fu_ifng * Ig * FU +
        kkill_cancer_irinotecan * IR + kkill_cancer_5fu_leucovorin * FU * LV)
    d/dt(N) <- -kdeg_necrotic * N +
      scale_necrotic_cancer * C * (kdeath_cancer + kkill_cancer_tcell_cytotoxic * Tc + kkill_cancer_ifng * Ig + kkill_cancer_tgfb * Gb +
        kkill_cancer_5fu * FU - kkill_attenuation_cancer_5fu_macrophage * M * FU + kkill_cancer_5fu_ifng * Ig * FU +
        kkill_cancer_irinotecan * IR + kkill_cancer_5fu_leucovorin * FU * LV)

    # Cytokines (Eqs A10-A14).
    d/dt(mu1) <- ksec_cytokine_il6_il17_tcell_helper * Th + ksec_cytokine_il6_il17_dendritic * D + ksec_cytokine_il6_il17_macrophage * M - kdeg_cytokine_il6_il17 * mu1
    d/dt(mu2) <- ksec_cytokine_suppressive_treg * Tr + ksec_cytokine_suppressive_dendritic * D + ksec_cytokine_suppressive_macrophage * M - kdeg_cytokine_suppressive * mu2
    d/dt(H) <- ksec_hmgb1_tcell_helper * Th + ksec_hmgb1_tcell_cytotoxic * Tc + ksec_hmgb1_treg * Tr + ksec_hmgb1_macrophage * M + ksec_hmgb1_necrotic * N - kdeg_hmgb1 * H
    d/dt(Ig) <- ksec_ifng_tcell_helper * Th + ksec_ifng_tcell_cytotoxic * Tc + ksec_ifng_macrophage * M - kdeg_ifng * Ig
    d/dt(Gb) <- ksec_tgfb_treg * Tr + ksec_tgfb_macrophage * M - kdeg_tgfb * Gb

    # Drugs (Eqs A15-A17). Infusion inputs enter as dosing events. 5-FU is
    # consumed in killing cancer (scaled by alp_5fu) and in dendritic-cell
    # T-cell activation; irinotecan is consumed killing cancer and depleting
    # Tr; leucovorin is consumed in the combined 5-FU/leucovorin cancer kill.
    d/dt(FU) <- -kel_5fu * FU - kel_5fu_dendritic * D * FU -
      scale_consumption_5fu_cancer * C * (kkill_cancer_5fu * FU - kkill_attenuation_cancer_5fu_macrophage * M * FU + kkill_cancer_5fu_ifng * Ig * FU + kkill_cancer_5fu_leucovorin * FU * LV)
    d/dt(IR) <- -kel_irinotecan * IR - scale_consumption_irinotecan_treg * kkill_treg_irinotecan * Tr * IR - scale_consumption_irinotecan_cancer * kkill_cancer_irinotecan * C * IR
    d/dt(LV) <- -kel_leucovorin * LV - kkill_cancer_5fu_leucovorin * scale_consumption_leucovorin_cancer * C * FU * LV

    # Untreated steady state is 1 for every cell/cytokine state (the
    # non-dimensionalization scales each state by its own steady-state value);
    # drug states start empty. These are the Figure 3 "large tumor" initial
    # conditions. Smaller-tumor initial conditions (Table 2) and other cluster
    # parameter sets are applied in the vignette.
    Tn(0) <- 1
    Th(0) <- 1
    Tc(0) <- 1
    Tr(0) <- 1
    Dn(0) <- 1
    D(0) <- 1
    M(0) <- 1
    C(0) <- 1
    N(0) <- 1
    mu1(0) <- 1
    mu2(0) <- 1
    H(0) <- 1
    Ig(0) <- 1
    Gb(0) <- 1

    # No residual-error or IIV model: the source is a deterministic systems
    # model calibrated to population-level cell fractions and tumor status, and
    # reports neither a residual-error magnitude nor between-subject variance.
  })
}
