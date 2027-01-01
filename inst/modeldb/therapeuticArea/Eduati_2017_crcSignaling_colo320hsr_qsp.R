Eduati_2017_crcSignaling_colo320hsr_qsp <- function() {
  description <- paste(
    "QSP. In vitro (COLO320HSR human colorectal cancer cell line). Cell",
    "line-specific logic-based ODE model of the EGFR / MAPK / PI3K-mTOR /",
    "TNF-IKK / TGF-beta signaling network (Eduati 2017), one of 14",
    "colorectal cancer cell-line models sharing the same compressed network",
    "and fitted separately. Twenty-five network nodes are ODE states holding",
    "a normalized activity on [0, 1] (0.5 = basal); five ligands (EGF, HGF,",
    "IGF-1, TGF-beta, TNF-alpha), the BRAF inhibitor PLX4720 as a",
    "paradoxical-activation stimulus, and seven kinase-inhibitor node clamps",
    "(IKK, MEK, PI3K, BRAF, TAK1, TBK1, mTOR) enter as per-condition",
    "covariates. Each state relaxes toward the continuous OR of its",
    "normalized-Hill-transformed inputs (negative edges enter as NOT) at a",
    "node-specific rate tau. COLO320HSR is BRAF wild-type, so PLX4720 enters",
    "as the paradoxical-activation stimulus STIM_PLX4720_NORM = 1 and",
    "BRAF_INHIBITED stays 0. Parameters are the median of 150 bootstrap fits",
    "(25 tau, 63 k) to 43 perturbation conditions of 14 phosphoproteins at",
    "30 min. Deterministic: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Eduati F, Doldan-Martelli V, Klinger B, Cokelaer T, Sieber A, Kogera F,",
    "Dorel M, Garnett MJ, Bluthgen N, Saez-Rodriguez J (2017). Drug",
    "Resistance Mechanisms in Colorectal Cancer Dissected with Cell",
    "Type-Specific Dynamic Logic Models. Cancer Res 77(12):3364-3375.",
    "doi:10.1158/0008-5472.CAN-17-0078. PMCID: PMC6433282. Median bootstrap",
    "parameters (Supplementary Table S2) as deposited by the authors in",
    "https://github.com/saezlab/CRC-pathway-biomarkers (GPLv3), file",
    "output/allModelsParameters.txt; prior knowledge network",
    "data/base/PKN.sif; normalized training data data/processed/MIDAS;",
    "fitting script analysis/example_model_optimisation.R. Transfer function",
    "and right-hand side read from the C sources of CNORode2017",
    "(https://github.com/saezlab/CNORode2017), the package cited in the",
    "paper's Methods, whose README links the repository above.",
    sep = " "
  )
  vignette <- "Eduati_2017_crcSignaling_qsp"

  # Every state is a signaling-network node carrying a normalized protein
  # activity, not a drug amount, so none maps onto a canonical PK compartment
  # role. Node symbols are those of the source network (PKN.sif), whose
  # capitalization is meaningful (mTOR, p38, IkBa, cJun).
  paper_specific_compartments <- c(
    "TAK1",
    "TGFRb",
    "EGFR",
    "IRS1",
    "AKT",
    "M3K1",
    "RPS6",
    "ERK",
    "MP2K4",
    "S6K",
    "TBK1",
    "mTOR",
    "IKK",
    "PI3K",
    "RASK",
    "MEK",
    "BRAF",
    "RSKp90",
    "JNK",
    "PAK1",
    "p38",
    "SMAD2",
    "GSK3",
    "IkBa",
    "cJun"
  )

  paper_specific_parameters <- c(
    "nhill",
    "k_PLX_BRAF",
    "k_TAK1_p38",
    "k_TAK1_MP2K4",
    "k_TGFRb_SMAD2",
    "k_TGFb_TGFRb",
    "k_EGFR_TGFRb",
    "k_EGFR_PI3K",
    "k_IRS1_PI3K",
    "k_AKT_mTOR",
    "k_AKT_GSK3",
    "k_AKT_PAK1",
    "k_M3K1_IKK",
    "k_M3K1_MP2K4",
    "k_RPS6_PI3K",
    "k_EGF_EGFR",
    "k_ERK_RPS6",
    "k_ERK_EGFR",
    "k_ERK_BRAF",
    "k_ERK_RSKp90",
    "k_MP2K4_JNK",
    "k_MP2K4_p38",
    "k_S6K_RPS6",
    "k_S6K_IRS1",
    "k_TBK1_IKK",
    "k_TBK1_IRS1",
    "k_IRS1_JNK",
    "k_TBK1_p38",
    "k_mTOR_IRS1",
    "k_mTOR_S6K",
    "k_IKK_IkBa",
    "k_IKK_ERK",
    "k_IKK_TBK1",
    "k_PI3K_AKT",
    "k_RASK_M3K1",
    "k_RASK_BRAF",
    "k_RASK_PI3K",
    "k_MEK_ERK",
    "k_MEK_IRS1",
    "k_BRAF_MEK",
    "k_RSKp90_RPS6",
    "k_RSKp90_GSK3",
    "k_JNK_cJun",
    "k_PAK1_MEK",
    "k_PAK1_BRAF",
    "k_TAK1_IkBa",
    "k_TAK1_IKK",
    "k_TNFa_PI3K",
    "k_AKT_IKK",
    "k_IGF1_IRS1",
    "k_IGF1_PI3K",
    "k_PI3K_M3K1",
    "k_PI3K_PAK1",
    "k_TAK1_JNK",
    "k_M3K1_JNK",
    "k_TNFa_TAK1",
    "k_TNFa_IKK",
    "k_TNFa_MP2K4",
    "k_TNFa_JNK",
    "k_TGFRb_TAK1",
    "k_HGF_PI3K",
    "k_EGFR_RASK",
    "k_PI3K_S6K",
    "k_HGF_RASK",
    "k_IGF1_RASK"
  )

  units <- list(
    time = "min",
    dosing = paste(
      "(no dosing events; inhibitors and ligands are applied to the culture",
      "and enter as the STIM_* and *_INHIBITED covariates)",
      sep = " "
    ),
    concentration = paste(
      "(normalized node activity on [0, 1]; 0.5 is the unperturbed basal",
      "state, i.e. a log2 fold change of zero)",
      sep = " "
    )
  )

  # Fourteen nodes are the phosphosites assayed with the Bio-Plex panel
  # (Methods, 'Experimental setup of perturbation screen'); the other eleven
  # are unmeasured network states. Specimen is the cultured cell monolayer.
  compartmentData <- list(
    TAK1 = list(
      analyte = "TAK1 (MAP3K7) activity (normalized, unmeasured network state)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    TGFRb = list(
      analyte = "TGF-beta receptor activity (normalized, unmeasured network state)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    EGFR = list(
      analyte = "phospho-EGFR (Y1068) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    IRS1 = list(
      analyte = "insulin receptor substrate 1 activity (normalized, unmeasured network state)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    AKT = list(
      analyte = "phospho-AKT (S473) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    M3K1 = list(
      analyte = "MAP3K1 (MEKK1) activity (normalized, unmeasured network state)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    RPS6 = list(
      analyte = "phospho-ribosomal protein S6 (S235/S236) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    ERK = list(
      analyte = "phospho-ERK1/2 (T202/Y204, T185/Y187) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    MP2K4 = list(
      analyte = "MAP2K4 (MKK4) activity (normalized, unmeasured network state)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    S6K = list(
      analyte = "p70 S6 kinase activity (normalized, unmeasured network state)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    TBK1 = list(
      analyte = "TANK-binding kinase 1 activity (normalized, unmeasured network state)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    mTOR = list(
      analyte = "phospho-mTOR (S2448) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    IKK = list(
      analyte = "IkB kinase activity (normalized, unmeasured network state)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    PI3K = list(
      analyte = "phospho-PI3K p85 (Y458) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    RASK = list(
      analyte = "KRAS activity (normalized, unmeasured network state)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    MEK = list(
      analyte = "phospho-MEK1 (S217/S221) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    BRAF = list(
      analyte = "BRAF activity (normalized, unmeasured network state)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    RSKp90 = list(
      analyte = "phospho-p90RSK (S380) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    JNK = list(
      analyte = "phospho-JNK (T183/Y185) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    PAK1 = list(
      analyte = "p21-activated kinase 1 activity (normalized, unmeasured network state)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    p38 = list(
      analyte = "phospho-p38 MAPK (T180/Y182) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    SMAD2 = list(
      analyte = "phospho-SMAD2 (S465/S467) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    GSK3 = list(
      analyte = "phospho-GSK3 alpha/beta (S21/S9) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    IkBa = list(
      analyte = "phospho-IkB alpha (S32/S36) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    ),
    cJun = list(
      analyte = "phospho-c-Jun (S63) (measured phosphosite, normalized)",
      units = "fraction of maximal activity",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    STIM_EGF_NORM = list(
      description = paste(
        "Normalized activity of the epidermal growth factor (EGF) input node.",
        "0.5 = ligand not added (basal), 1 = ligand applied to the culture.",
        sep = " "
      ),
      units = "(fraction)",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time. Applied at 25 ng/mL 30 min",
        "before lysis (Methods). The fitting script recodes an absent stimulus",
        "from 0 to the basal 0.5",
        "('cnolist$valueStimuli[cnolist$valueStimuli==0]=0.5'). Units: fraction",
        "of maximal activity, `[0, 1]`.",
        "Reference: 0.5 (no EGF).",
        sep = " "
      ),
      source_name = "TR:EGF"
    ),
    STIM_HGF_NORM = list(
      description = paste(
        "Normalized activity of the hepatocyte growth factor (HGF) input node.",
        "0.5 = ligand not added (basal), 1 = ligand applied to the culture.",
        sep = " "
      ),
      units = "(fraction)",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time. Applied at 50 ng/mL 30 min",
        "before lysis (Methods). The fitting script recodes an absent stimulus",
        "from 0 to the basal 0.5",
        "('cnolist$valueStimuli[cnolist$valueStimuli==0]=0.5'). Units: fraction",
        "of maximal activity, `[0, 1]`.",
        "Reference: 0.5 (no HGF).",
        sep = " "
      ),
      source_name = "TR:HGF"
    ),
    STIM_IGF1_NORM = list(
      description = paste(
        "Normalized activity of the insulin-like growth factor 1 (IGF-1) input",
        "node. 0.5 = ligand not added (basal), 1 = ligand applied to the",
        "culture.",
        sep = " "
      ),
      units = "(fraction)",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time. Applied at 10 ng/mL 30 min",
        "before lysis (Methods). The fitting script recodes an absent stimulus",
        "from 0 to the basal 0.5",
        "('cnolist$valueStimuli[cnolist$valueStimuli==0]=0.5'). Units: fraction",
        "of maximal activity, `[0, 1]`.",
        "Reference: 0.5 (no IGF1).",
        sep = " "
      ),
      source_name = "TR:IGF1"
    ),
    STIM_TGFB_NORM = list(
      description = paste(
        "Normalized activity of the transforming growth factor beta (TGF-beta)",
        "input node. 0.5 = ligand not added (basal), 1 = ligand applied to the",
        "culture.",
        sep = " "
      ),
      units = "(fraction)",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time. Applied at 5 ng/mL 30 min",
        "before lysis (Methods). The fitting script recodes an absent stimulus",
        "from 0 to the basal 0.5",
        "('cnolist$valueStimuli[cnolist$valueStimuli==0]=0.5'). Units: fraction",
        "of maximal activity, `[0, 1]`.",
        "Reference: 0.5 (no TGFb).",
        sep = " "
      ),
      source_name = "TR:TGFb"
    ),
    STIM_TNFA_NORM = list(
      description = paste(
        "Normalized activity of the tumour necrosis factor alpha (TNF-alpha)",
        "input node. 0.5 = ligand not added (basal), 1 = ligand applied to the",
        "culture.",
        sep = " "
      ),
      units = "(fraction)",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time. Applied at 10 ng/mL 30 min",
        "before lysis (Methods). The fitting script recodes an absent stimulus",
        "from 0 to the basal 0.5",
        "('cnolist$valueStimuli[cnolist$valueStimuli==0]=0.5'). Units: fraction",
        "of maximal activity, `[0, 1]`.",
        "Reference: 0.5 (no TNFa).",
        sep = " "
      ),
      source_name = "TR:TNFa"
    ),
    STIM_PLX4720_NORM = list(
      description = paste(
        "Normalized activity of the PLX4720 input node that models the",
        "paradoxical activation of wild-type BRAF by this selective BRAF V600E",
        "inhibitor. 0.5 = PLX4720 not added, 1 = PLX4720 applied in a BRAF",
        "wild-type cell line.",
        sep = " "
      ),
      units = "(fraction)",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time. PLX4720 5 uM, applied 90 min",
        "before lysis (Methods). The authors model PLX4720 as an inhibitor of",
        "BRAF in the BRAF V600E lines (HT29, SNUC5) and as a stimulus acting on",
        "BRAF through the artificial edge PLX -> BRAF, whose strength is fixed",
        "at 0.5, in the BRAF wild-type lines (processMIDAS.R,",
        "example_model_optimisation.R). In this BRAF wild-type line PLX4720 is",
        "coded on this input and BRAF_INHIBITED is 0 in every training",
        "condition. Units: fraction of maximal activity, `[0, 1]`.",
        "Reference: 0.5 (no PLX4720).",
        sep = " "
      ),
      source_name = "TR:PLX"
    ),
    IKK_INHIBITED = list(
      description = paste(
        "1 = the culture was treated with the IKK inhibitor BMS-345541 (25 uM),",
        "0 = untreated.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no IKK inhibitor)",
      notes = paste(
        "Per-condition covariate, constant in time; inhibitors were added 90 min",
        "before lysis (Methods). In CNORode2017 the inhibitor multiplies the",
        "whole right-hand side of the IKK node by (1 - IKK_INHIBITED), so a",
        "value of 1 pins the node at its basal initial value 0.5.",
        sep = " "
      ),
      source_name = "TR:IKKi"
    ),
    MEK_INHIBITED = list(
      description = paste(
        "1 = the culture was treated with the MEK inhibitor AZD6244",
        "(selumetinib, 4 uM), 0 = untreated.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no MEK inhibitor)",
      notes = paste(
        "Per-condition covariate, constant in time; inhibitors were added 90 min",
        "before lysis (Methods). In CNORode2017 the inhibitor multiplies the",
        "whole right-hand side of the MEK node by (1 - MEK_INHIBITED), so a",
        "value of 1 pins the node at its basal initial value 0.5.",
        sep = " "
      ),
      source_name = "TR:MEKi"
    ),
    PI3K_INHIBITED = list(
      description = paste(
        "1 = the culture was treated with the PI3K inhibitor AZD6482 (10 uM), 0",
        "= untreated.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no PI3K inhibitor)",
      notes = paste(
        "Per-condition covariate, constant in time; inhibitors were added 90 min",
        "before lysis (Methods). In CNORode2017 the inhibitor multiplies the",
        "whole right-hand side of the PI3K node by (1 - PI3K_INHIBITED), so a",
        "value of 1 pins the node at its basal initial value 0.5.",
        sep = " "
      ),
      source_name = "TR:PI3Ki"
    ),
    BRAF_INHIBITED = list(
      description = paste(
        "1 = the culture was treated with the BRAF inhibitor PLX4720 (5 uM), in",
        "the BRAF V600E-mutant lines only, 0 = untreated.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no BRAF inhibitor)",
      notes = paste(
        "Per-condition covariate, constant in time; inhibitors were added 90 min",
        "before lysis (Methods). In CNORode2017 the inhibitor multiplies the",
        "whole right-hand side of the BRAF node by (1 - BRAF_INHIBITED), so a",
        "value of 1 pins the node at its basal initial value 0.5. In this BRAF",
        "wild-type line PLX4720 is coded on STIM_PLX4720_NORM instead, so this",
        "covariate is 0 in every training condition.",
        sep = " "
      ),
      source_name = "TR:BRAFi"
    ),
    TAK1_INHIBITED = list(
      description = paste(
        "1 = the culture was treated with the TAK1 inhibitor 5Z-7-oxozeaenol (5",
        "uM), 0 = untreated.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no TAK1 inhibitor)",
      notes = paste(
        "Per-condition covariate, constant in time; inhibitors were added 90 min",
        "before lysis (Methods). In CNORode2017 the inhibitor multiplies the",
        "whole right-hand side of the TAK1 node by (1 - TAK1_INHIBITED), so a",
        "value of 1 pins the node at its basal initial value 0.5.",
        sep = " "
      ),
      source_name = "TR:TAK1i"
    ),
    TBK1_INHIBITED = list(
      description = paste(
        "1 = the culture was treated with the TBK1 inhibitor BX-795 (10 uM), 0 =",
        "untreated.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no TBK1 inhibitor)",
      notes = paste(
        "Per-condition covariate, constant in time; inhibitors were added 90 min",
        "before lysis (Methods). In CNORode2017 the inhibitor multiplies the",
        "whole right-hand side of the TBK1 node by (1 - TBK1_INHIBITED), so a",
        "value of 1 pins the node at its basal initial value 0.5.",
        sep = " "
      ),
      source_name = "TR:TBK1i"
    ),
    MTOR_INHIBITED = list(
      description = paste(
        "1 = the culture was treated with the mTOR inhibitor AZD8055 (2 uM), 0 =",
        "untreated.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no mTOR inhibitor)",
      notes = paste(
        "Per-condition covariate, constant in time; inhibitors were added 90 min",
        "before lysis (Methods). In CNORode2017 the inhibitor multiplies the",
        "whole right-hand side of the mTOR node by (1 - MTOR_INHIBITED), so a",
        "value of 1 pins the node at its basal initial value 0.5.",
        sep = " "
      ),
      source_name = "TR:mTORi"
    )
  )

  population <- list(
    species = "in vitro (COLO320HSR human colorectal cancer cell line)",
    n_subjects = 43,
    n_studies = 1,
    age_range = "(not applicable; cultured cell line)",
    weight_range = "(not applicable; cultured cell line)",
    sex_female_pct = NA_real_,
    disease_state = "colorectal cancer (COLO320HSR cell line; BRAF wild-type)",
    dose_range = paste(
      "43 perturbation conditions: the unperturbed control, each of the seven",
      "inhibitors alone, and every combination of one inhibitor (or none) with",
      "one of the five ligands. Inhibitors MEK AZD6244 4 uM, PI3K AZD6482 10",
      "uM, mTOR AZD8055 2 uM, TBK1 BX-795 10 uM, IKK BMS-345541 25 uM, BRAF",
      "PLX4720 5 uM, TAK1 5Z-7-oxozeaenol 5 uM; ligands EGF 25 ng/mL, HGF 50",
      "ng/mL, IGF1 10 ng/mL, TGF-beta 5 ng/mL, TNF-alpha 10 ng/mL.",
      sep = " "
    ),
    regions = "(not applicable; cell culture)",
    cell_line = "COLO320HSR",
    braf_status = "wild-type",
    n_conditions = 43,
    n_measured_nodes = 14,
    n_timepoints_used = "1 (30 min after ligand stimulation; the model is also penalized to be at steady state there)",
    notes = paste(
      "The 'subject' in this model is a perturbation condition, not an",
      "organism. Cells were starved overnight, treated with inhibitor 90 min",
      "and ligand 30 min before lysis, and 14 phosphoproteins were measured by",
      "Bio-Plex bead assay. Data were expressed as log2 fold change versus the",
      "median of four control replicates and linearly rescaled per readout",
      "onto [0, 1] with 0.5 at basal. The model is one of 14 cell",
      "line-specific fits of the same compressed network (49-node, 86-edge",
      "prior knowledge network compressed to 25 states and 65 reactions); the",
      "EGFR-inhibitor arm was removed by the authors as not working properly.",
      "Parameters are the median of 150 bootstrap re-fits.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Logic ODE formalism (Wittmann 2009) as implemented in CNORode2017:
    #   dx_i/dt = tau_i * ( B_i(f(x_1i), ..., f(x_Ni)) - x_i ) * (1 - inh_i)
    # with the normalized-Hill edge transfer function selected by
    # transfer_function = 4 (src/FG_transfer_function.c),
    #   f(x, n, k) = 1 - (1 - x)^n / ((1 - x)^n + k^n) * (1 + k^n),
    # and B_i the multilinear (truth-table) homologue of the OR of the node's
    # input literals, a negative edge contributing NOT x (src/rhsODE.c).
    # The network was compressed without expansion, so every multi-input
    # node is an OR gate (example_model_optimisation.R: 'no expansion, only
    # OR gates are considered').
    #
    # tau and k are bounded on [0, 1] in the fit (LB_tau = 0, UB_tau = 1,
    # LB_k = 0, UB_k = 1) and many medians sit exactly on 0, so they are
    # carried on the natural scale, not log-transformed. They were estimated
    # and are not wrapped in fixed(); the Hill exponent (default_n = 3,
    # opt_n = FALSE), the basal level and the artificial PLX -> BRAF edge
    # (set to 0.5 and removed from index_opt_pars) were fixed.
    # =====================================================================
    nhill <- fixed(3) ; label("Hill exponent n of every edge transfer function (unitless)") # example_model_optimisation.R: createLBodeContPars(..., default_n = 3, opt_n = FALSE)
    rbase_node <- fixed(0.5) ; label("Normalized basal node activity, the initial condition of every state (unitless)") # Methods 'Data preprocessing': '0.5 corresponding to the basal (control) condition'; processMIDAS.R sets every t0 readout to 0.5
    k_PLX_BRAF <- fixed(0.5) ; label("Edge strength k of the artificial PLX4720 -> BRAF paradoxical-activation edge (unitless)") # example_model_optimisation.R: parValues[parNames == 'PLX_k_BRAF'] <- 0.5, removed from index_opt_pars

    # Node lifetimes tau (1/min): allModelsParameters.txt (Supplementary Table S2), row "COLO320HSR".
    kturnover_TAK1 <- 0.00428013691318732 ; label("Lifetime parameter tau of TAK1 (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_TAK1'
    kturnover_TGFRb <- 0 ; label("Lifetime parameter tau of TGFRb; zero, so the node is frozen at basal (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_TGFRb'
    kturnover_EGFR <- 0.00713704323005481 ; label("Lifetime parameter tau of EGFR (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_EGFR'
    kturnover_IRS1 <- 0 ; label("Lifetime parameter tau of IRS1; zero, so the node is frozen at basal (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_IRS1'
    kturnover_AKT <- 0.111018601260448 ; label("Lifetime parameter tau of AKT (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_AKT'
    kturnover_M3K1 <- 0 ; label("Lifetime parameter tau of M3K1; zero, so the node is frozen at basal (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_M3K1'
    kturnover_RPS6 <- 0.0986263474309318 ; label("Lifetime parameter tau of RPS6 (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_RPS6'
    kturnover_ERK <- 0.0725586905183786 ; label("Lifetime parameter tau of ERK (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_ERK'
    kturnover_MP2K4 <- 0 ; label("Lifetime parameter tau of MP2K4; zero, so the node is frozen at basal (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_MP2K4'
    kturnover_S6K <- 0.048136688451897 ; label("Lifetime parameter tau of S6K (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_S6K'
    kturnover_TBK1 <- 0.0013428247344953 ; label("Lifetime parameter tau of TBK1 (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_TBK1'
    kturnover_mTOR <- 0.130437077267065 ; label("Lifetime parameter tau of mTOR (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_mTOR'
    kturnover_IKK <- 0.108093558670459 ; label("Lifetime parameter tau of IKK (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_IKK'
    kturnover_PI3K <- 0.0105785583276997 ; label("Lifetime parameter tau of PI3K (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_PI3K'
    kturnover_RASK <- 0 ; label("Lifetime parameter tau of RASK; zero, so the node is frozen at basal (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_RASK'
    kturnover_MEK <- 0.170596658931432 ; label("Lifetime parameter tau of MEK (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_MEK'
    kturnover_BRAF <- 0 ; label("Lifetime parameter tau of BRAF; zero, so the node is frozen at basal (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_BRAF'
    kturnover_RSKp90 <- 0.202767454791195 ; label("Lifetime parameter tau of RSKp90 (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_RSKp90'
    kturnover_JNK <- 0.00568558044662145 ; label("Lifetime parameter tau of JNK (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_JNK'
    kturnover_PAK1 <- 0.138366056241479 ; label("Lifetime parameter tau of PAK1 (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_PAK1'
    kturnover_p38 <- 0.0159843759084425 ; label("Lifetime parameter tau of p38 (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_p38'
    kturnover_SMAD2 <- 0.0137720185818068 ; label("Lifetime parameter tau of SMAD2 (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_SMAD2'
    kturnover_GSK3 <- 0.123654893115203 ; label("Lifetime parameter tau of GSK3 (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_GSK3'
    kturnover_IkBa <- 0.0276600706540772 ; label("Lifetime parameter tau of IkBa (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_IkBa'
    kturnover_cJun <- 0.0697277721232028 ; label("Lifetime parameter tau of cJun (1/min)") # allModelsParameters.txt row 'COLO320HSR' column 'tau_cJun'

    # Edge strengths k (unitless): allModelsParameters.txt (Supplementary Table S2), row "COLO320HSR";
    # source columns are named '<source>_k_<target>'.
    k_TAK1_p38 <- 0.798873541820034 ; label("Edge strength k of TAK1 -> p38 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TAK1_k_p38'
    k_TAK1_MP2K4 <- 0 ; label("Edge strength k of TAK1 -> MP2K4 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TAK1_k_MP2K4'
    k_TGFRb_SMAD2 <-  0.9431325962403 ; label("Edge strength k of TGFRb -> SMAD2 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TGFRb_k_SMAD2'
    k_TGFb_TGFRb <- 0 ; label("Edge strength k of TGFb -> TGFRb (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TGFb_k_TGFRb'
    k_EGFR_TGFRb <- 0 ; label("Edge strength k of EGFR -> TGFRb (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'EGFR_k_TGFRb'
    k_EGFR_PI3K <- 0 ; label("Edge strength k of EGFR -> PI3K (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'EGFR_k_PI3K'
    k_IRS1_PI3K <- 0 ; label("Edge strength k of IRS1 -> PI3K (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'IRS1_k_PI3K'
    k_AKT_mTOR <- 0.552819291676635 ; label("Edge strength k of AKT -> mTOR (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'AKT_k_mTOR'
    k_AKT_GSK3 <- 0.456936803566053 ; label("Edge strength k of AKT -> GSK3 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'AKT_k_GSK3'
    k_AKT_PAK1 <- 0.95792899399868 ; label("Edge strength k of AKT -> PAK1 (inhibiting) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'AKT_k_PAK1'
    k_M3K1_IKK <- 0 ; label("Edge strength k of M3K1 -> IKK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'M3K1_k_IKK'
    k_M3K1_MP2K4 <- 0 ; label("Edge strength k of M3K1 -> MP2K4 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'M3K1_k_MP2K4'
    k_RPS6_PI3K <- 0.577259843817907 ; label("Edge strength k of RPS6 -> PI3K (inhibiting) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'RPS6_k_PI3K'
    k_EGF_EGFR <- 0 ; label("Edge strength k of EGF -> EGFR (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'EGF_k_EGFR'
    k_ERK_RPS6 <- 0 ; label("Edge strength k of ERK -> RPS6 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'ERK_k_RPS6'
    k_ERK_EGFR <- 0 ; label("Edge strength k of ERK -> EGFR (inhibiting) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'ERK_k_EGFR'
    k_ERK_BRAF <- 0 ; label("Edge strength k of ERK -> BRAF (inhibiting) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'ERK_k_BRAF'
    k_ERK_RSKp90 <- 0.550090696301794 ; label("Edge strength k of ERK -> RSKp90 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'ERK_k_RSKp90'
    k_MP2K4_JNK <- 0.710082501415885 ; label("Edge strength k of MP2K4 -> JNK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'MP2K4_k_JNK'
    k_MP2K4_p38 <- 0 ; label("Edge strength k of MP2K4 -> p38 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'MP2K4_k_p38'
    k_S6K_RPS6 <- 0.471171541982179 ; label("Edge strength k of S6K -> RPS6 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'S6K_k_RPS6'
    k_S6K_IRS1 <- 0 ; label("Edge strength k of S6K -> IRS1 (inhibiting) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'S6K_k_IRS1'
    k_TBK1_IKK <- 0.550280312129711 ; label("Edge strength k of TBK1 -> IKK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TBK1_k_IKK'
    k_TBK1_IRS1 <- 0 ; label("Edge strength k of TBK1 -> IRS1 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TBK1_k_IRS1'
    k_IRS1_JNK <- 0 ; label("Edge strength k of IRS1 -> JNK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'IRS1_k_JNK'
    k_TBK1_p38 <- 0 ; label("Edge strength k of TBK1 -> p38 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TBK1_k_p38'
    k_mTOR_IRS1 <- 0 ; label("Edge strength k of mTOR -> IRS1 (inhibiting) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'mTOR_k_IRS1'
    k_mTOR_S6K <- 0 ; label("Edge strength k of mTOR -> S6K (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'mTOR_k_S6K'
    k_IKK_IkBa <- 0 ; label("Edge strength k of IKK -> IkBa (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'IKK_k_IkBa'
    k_IKK_ERK <- 0.92891194442578 ; label("Edge strength k of IKK -> ERK (inhibiting) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'IKK_k_ERK'
    k_IKK_TBK1 <- 0 ; label("Edge strength k of IKK -> TBK1 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'IKK_k_TBK1'
    k_PI3K_AKT <- 0.561861172774469 ; label("Edge strength k of PI3K -> AKT (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'PI3K_k_AKT'
    k_RASK_M3K1 <- 0 ; label("Edge strength k of RASK -> M3K1 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'RASK_k_M3K1'
    k_RASK_BRAF <- 0 ; label("Edge strength k of RASK -> BRAF (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'RASK_k_BRAF'
    k_RASK_PI3K <- 0 ; label("Edge strength k of RASK -> PI3K (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'RASK_k_PI3K'
    k_MEK_ERK <- 0.48862527968115 ; label("Edge strength k of MEK -> ERK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'MEK_k_ERK'
    k_MEK_IRS1 <- 0 ; label("Edge strength k of MEK -> IRS1 (inhibiting) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'MEK_k_IRS1'
    k_BRAF_MEK <- 0 ; label("Edge strength k of BRAF -> MEK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'BRAF_k_MEK'
    k_RSKp90_RPS6 <- 0.310484670754312 ; label("Edge strength k of RSKp90 -> RPS6 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'RSKp90_k_RPS6'
    k_RSKp90_GSK3 <- 0.312823854762847 ; label("Edge strength k of RSKp90 -> GSK3 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'RSKp90_k_GSK3'
    k_JNK_cJun <- 0.598750383837801 ; label("Edge strength k of JNK -> cJun (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'JNK_k_cJun'
    k_PAK1_MEK <- 0.542879340794413 ; label("Edge strength k of PAK1 -> MEK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'PAK1_k_MEK'
    k_PAK1_BRAF <- 0 ; label("Edge strength k of PAK1 -> BRAF (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'PAK1_k_BRAF'
    k_TAK1_IkBa <- 0.718192084465597 ; label("Edge strength k of TAK1 -> IkBa (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TAK1_k_IkBa'
    k_TAK1_IKK <- 0 ; label("Edge strength k of TAK1 -> IKK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TAK1_k_IKK'
    k_TNFa_PI3K <- 0 ; label("Edge strength k of TNFa -> PI3K (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TNFa_k_PI3K'
    k_AKT_IKK <- 0 ; label("Edge strength k of AKT -> IKK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'AKT_k_IKK'
    k_IGF1_IRS1 <- 0 ; label("Edge strength k of IGF1 -> IRS1 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'IGF1_k_IRS1'
    k_IGF1_PI3K <- 0 ; label("Edge strength k of IGF1 -> PI3K (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'IGF1_k_PI3K'
    k_PI3K_M3K1 <- 0 ; label("Edge strength k of PI3K -> M3K1 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'PI3K_k_M3K1'
    k_PI3K_PAK1 <- 0.447771428910375 ; label("Edge strength k of PI3K -> PAK1 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'PI3K_k_PAK1'
    k_TAK1_JNK <- 0 ; label("Edge strength k of TAK1 -> JNK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TAK1_k_JNK'
    k_M3K1_JNK <- 0 ; label("Edge strength k of M3K1 -> JNK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'M3K1_k_JNK'
    k_TNFa_TAK1 <- 0.681744850984287 ; label("Edge strength k of TNFa -> TAK1 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TNFa_k_TAK1'
    k_TNFa_IKK <- 0 ; label("Edge strength k of TNFa -> IKK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TNFa_k_IKK'
    k_TNFa_MP2K4 <- 0 ; label("Edge strength k of TNFa -> MP2K4 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TNFa_k_MP2K4'
    k_TNFa_JNK <- 0.802610853829037 ; label("Edge strength k of TNFa -> JNK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TNFa_k_JNK'
    k_TGFRb_TAK1 <- 0 ; label("Edge strength k of TGFRb -> TAK1 (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'TGFRb_k_TAK1'
    k_HGF_PI3K <- 0 ; label("Edge strength k of HGF -> PI3K (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'HGF_k_PI3K'
    k_EGFR_RASK <- 0 ; label("Edge strength k of EGFR -> RASK (activating and inhibiting (both literals; see b_RASK)) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'EGFR_k_RASK'
    k_PI3K_S6K <- 0.538789978087946 ; label("Edge strength k of PI3K -> S6K (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'PI3K_k_S6K'
    k_HGF_RASK <- 0 ; label("Edge strength k of HGF -> RASK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'HGF_k_RASK'
    k_IGF1_RASK <- 0 ; label("Edge strength k of IGF1 -> RASK (activating) (unitless)") # allModelsParameters.txt row 'COLO320HSR' column 'IGF1_k_RASK'
  })

  model({
    # =====================================================================
    # Edge transfer functions f(x, n = nhill, k), written in the equivalent
    # form k^n * (1 - (1 - x)^n) / ((1 - x)^n + k^n). CNORode2017 evaluates
    # 0 / 0 when k = 0 and the input is exactly 1 (an applied stimulus), so
    # the (k == 0) * (x >= 1) terms supply the k -> 0+ limit there, f = 1;
    # for x < 1 an edge with k = 0 gives f = 0. Stimulus inputs are the
    # STIM_* covariates; inhibitor covariates act on the ODEs below.
    # =====================================================================
    f_TAK1_p38 <- (k_TAK1_p38^nhill * (1 - (1 - TAK1)^nhill) + (k_TAK1_p38 == 0) * (TAK1 >= 1)) / ((1 - TAK1)^nhill + k_TAK1_p38^nhill + (k_TAK1_p38 == 0) * (TAK1 >= 1))
    f_TAK1_MP2K4 <- (k_TAK1_MP2K4^nhill * (1 - (1 - TAK1)^nhill) + (k_TAK1_MP2K4 == 0) * (TAK1 >= 1)) / ((1 - TAK1)^nhill + k_TAK1_MP2K4^nhill + (k_TAK1_MP2K4 == 0) * (TAK1 >= 1))
    f_TGFRb_SMAD2 <- (k_TGFRb_SMAD2^nhill * (1 - (1 - TGFRb)^nhill) + (k_TGFRb_SMAD2 == 0) * (TGFRb >= 1)) / ((1 - TGFRb)^nhill + k_TGFRb_SMAD2^nhill + (k_TGFRb_SMAD2 == 0) * (TGFRb >= 1))
    f_TGFb_TGFRb <- (k_TGFb_TGFRb^nhill * (1 - (1 - STIM_TGFB_NORM)^nhill) + (k_TGFb_TGFRb == 0) * (STIM_TGFB_NORM >= 1)) / ((1 - STIM_TGFB_NORM)^nhill + k_TGFb_TGFRb^nhill + (k_TGFb_TGFRb == 0) * (STIM_TGFB_NORM >= 1))
    f_EGFR_TGFRb <- (k_EGFR_TGFRb^nhill * (1 - (1 - EGFR)^nhill) + (k_EGFR_TGFRb == 0) * (EGFR >= 1)) / ((1 - EGFR)^nhill + k_EGFR_TGFRb^nhill + (k_EGFR_TGFRb == 0) * (EGFR >= 1))
    f_EGFR_PI3K <- (k_EGFR_PI3K^nhill * (1 - (1 - EGFR)^nhill) + (k_EGFR_PI3K == 0) * (EGFR >= 1)) / ((1 - EGFR)^nhill + k_EGFR_PI3K^nhill + (k_EGFR_PI3K == 0) * (EGFR >= 1))
    f_IRS1_PI3K <- (k_IRS1_PI3K^nhill * (1 - (1 - IRS1)^nhill) + (k_IRS1_PI3K == 0) * (IRS1 >= 1)) / ((1 - IRS1)^nhill + k_IRS1_PI3K^nhill + (k_IRS1_PI3K == 0) * (IRS1 >= 1))
    f_AKT_mTOR <- (k_AKT_mTOR^nhill * (1 - (1 - AKT)^nhill) + (k_AKT_mTOR == 0) * (AKT >= 1)) / ((1 - AKT)^nhill + k_AKT_mTOR^nhill + (k_AKT_mTOR == 0) * (AKT >= 1))
    f_AKT_GSK3 <- (k_AKT_GSK3^nhill * (1 - (1 - AKT)^nhill) + (k_AKT_GSK3 == 0) * (AKT >= 1)) / ((1 - AKT)^nhill + k_AKT_GSK3^nhill + (k_AKT_GSK3 == 0) * (AKT >= 1))
    f_AKT_PAK1 <- (k_AKT_PAK1^nhill * (1 - (1 - AKT)^nhill) + (k_AKT_PAK1 == 0) * (AKT >= 1)) / ((1 - AKT)^nhill + k_AKT_PAK1^nhill + (k_AKT_PAK1 == 0) * (AKT >= 1))
    f_M3K1_IKK <- (k_M3K1_IKK^nhill * (1 - (1 - M3K1)^nhill) + (k_M3K1_IKK == 0) * (M3K1 >= 1)) / ((1 - M3K1)^nhill + k_M3K1_IKK^nhill + (k_M3K1_IKK == 0) * (M3K1 >= 1))
    f_M3K1_MP2K4 <- (k_M3K1_MP2K4^nhill * (1 - (1 - M3K1)^nhill) + (k_M3K1_MP2K4 == 0) * (M3K1 >= 1)) / ((1 - M3K1)^nhill + k_M3K1_MP2K4^nhill + (k_M3K1_MP2K4 == 0) * (M3K1 >= 1))
    f_RPS6_PI3K <- (k_RPS6_PI3K^nhill * (1 - (1 - RPS6)^nhill) + (k_RPS6_PI3K == 0) * (RPS6 >= 1)) / ((1 - RPS6)^nhill + k_RPS6_PI3K^nhill + (k_RPS6_PI3K == 0) * (RPS6 >= 1))
    f_EGF_EGFR <- (k_EGF_EGFR^nhill * (1 - (1 - STIM_EGF_NORM)^nhill) + (k_EGF_EGFR == 0) * (STIM_EGF_NORM >= 1)) / ((1 - STIM_EGF_NORM)^nhill + k_EGF_EGFR^nhill + (k_EGF_EGFR == 0) * (STIM_EGF_NORM >= 1))
    f_ERK_RPS6 <- (k_ERK_RPS6^nhill * (1 - (1 - ERK)^nhill) + (k_ERK_RPS6 == 0) * (ERK >= 1)) / ((1 - ERK)^nhill + k_ERK_RPS6^nhill + (k_ERK_RPS6 == 0) * (ERK >= 1))
    f_ERK_EGFR <- (k_ERK_EGFR^nhill * (1 - (1 - ERK)^nhill) + (k_ERK_EGFR == 0) * (ERK >= 1)) / ((1 - ERK)^nhill + k_ERK_EGFR^nhill + (k_ERK_EGFR == 0) * (ERK >= 1))
    f_ERK_BRAF <- (k_ERK_BRAF^nhill * (1 - (1 - ERK)^nhill) + (k_ERK_BRAF == 0) * (ERK >= 1)) / ((1 - ERK)^nhill + k_ERK_BRAF^nhill + (k_ERK_BRAF == 0) * (ERK >= 1))
    f_ERK_RSKp90 <- (k_ERK_RSKp90^nhill * (1 - (1 - ERK)^nhill) + (k_ERK_RSKp90 == 0) * (ERK >= 1)) / ((1 - ERK)^nhill + k_ERK_RSKp90^nhill + (k_ERK_RSKp90 == 0) * (ERK >= 1))
    f_MP2K4_JNK <- (k_MP2K4_JNK^nhill * (1 - (1 - MP2K4)^nhill) + (k_MP2K4_JNK == 0) * (MP2K4 >= 1)) / ((1 - MP2K4)^nhill + k_MP2K4_JNK^nhill + (k_MP2K4_JNK == 0) * (MP2K4 >= 1))
    f_MP2K4_p38 <- (k_MP2K4_p38^nhill * (1 - (1 - MP2K4)^nhill) + (k_MP2K4_p38 == 0) * (MP2K4 >= 1)) / ((1 - MP2K4)^nhill + k_MP2K4_p38^nhill + (k_MP2K4_p38 == 0) * (MP2K4 >= 1))
    f_S6K_RPS6 <- (k_S6K_RPS6^nhill * (1 - (1 - S6K)^nhill) + (k_S6K_RPS6 == 0) * (S6K >= 1)) / ((1 - S6K)^nhill + k_S6K_RPS6^nhill + (k_S6K_RPS6 == 0) * (S6K >= 1))
    f_S6K_IRS1 <- (k_S6K_IRS1^nhill * (1 - (1 - S6K)^nhill) + (k_S6K_IRS1 == 0) * (S6K >= 1)) / ((1 - S6K)^nhill + k_S6K_IRS1^nhill + (k_S6K_IRS1 == 0) * (S6K >= 1))
    f_TBK1_IKK <- (k_TBK1_IKK^nhill * (1 - (1 - TBK1)^nhill) + (k_TBK1_IKK == 0) * (TBK1 >= 1)) / ((1 - TBK1)^nhill + k_TBK1_IKK^nhill + (k_TBK1_IKK == 0) * (TBK1 >= 1))
    f_TBK1_IRS1 <- (k_TBK1_IRS1^nhill * (1 - (1 - TBK1)^nhill) + (k_TBK1_IRS1 == 0) * (TBK1 >= 1)) / ((1 - TBK1)^nhill + k_TBK1_IRS1^nhill + (k_TBK1_IRS1 == 0) * (TBK1 >= 1))
    f_IRS1_JNK <- (k_IRS1_JNK^nhill * (1 - (1 - IRS1)^nhill) + (k_IRS1_JNK == 0) * (IRS1 >= 1)) / ((1 - IRS1)^nhill + k_IRS1_JNK^nhill + (k_IRS1_JNK == 0) * (IRS1 >= 1))
    f_TBK1_p38 <- (k_TBK1_p38^nhill * (1 - (1 - TBK1)^nhill) + (k_TBK1_p38 == 0) * (TBK1 >= 1)) / ((1 - TBK1)^nhill + k_TBK1_p38^nhill + (k_TBK1_p38 == 0) * (TBK1 >= 1))
    f_mTOR_IRS1 <- (k_mTOR_IRS1^nhill * (1 - (1 - mTOR)^nhill) + (k_mTOR_IRS1 == 0) * (mTOR >= 1)) / ((1 - mTOR)^nhill + k_mTOR_IRS1^nhill + (k_mTOR_IRS1 == 0) * (mTOR >= 1))
    f_mTOR_S6K <- (k_mTOR_S6K^nhill * (1 - (1 - mTOR)^nhill) + (k_mTOR_S6K == 0) * (mTOR >= 1)) / ((1 - mTOR)^nhill + k_mTOR_S6K^nhill + (k_mTOR_S6K == 0) * (mTOR >= 1))
    f_IKK_IkBa <- (k_IKK_IkBa^nhill * (1 - (1 - IKK)^nhill) + (k_IKK_IkBa == 0) * (IKK >= 1)) / ((1 - IKK)^nhill + k_IKK_IkBa^nhill + (k_IKK_IkBa == 0) * (IKK >= 1))
    f_IKK_ERK <- (k_IKK_ERK^nhill * (1 - (1 - IKK)^nhill) + (k_IKK_ERK == 0) * (IKK >= 1)) / ((1 - IKK)^nhill + k_IKK_ERK^nhill + (k_IKK_ERK == 0) * (IKK >= 1))
    f_IKK_TBK1 <- (k_IKK_TBK1^nhill * (1 - (1 - IKK)^nhill) + (k_IKK_TBK1 == 0) * (IKK >= 1)) / ((1 - IKK)^nhill + k_IKK_TBK1^nhill + (k_IKK_TBK1 == 0) * (IKK >= 1))
    f_PI3K_AKT <- (k_PI3K_AKT^nhill * (1 - (1 - PI3K)^nhill) + (k_PI3K_AKT == 0) * (PI3K >= 1)) / ((1 - PI3K)^nhill + k_PI3K_AKT^nhill + (k_PI3K_AKT == 0) * (PI3K >= 1))
    f_RASK_M3K1 <- (k_RASK_M3K1^nhill * (1 - (1 - RASK)^nhill) + (k_RASK_M3K1 == 0) * (RASK >= 1)) / ((1 - RASK)^nhill + k_RASK_M3K1^nhill + (k_RASK_M3K1 == 0) * (RASK >= 1))
    f_RASK_BRAF <- (k_RASK_BRAF^nhill * (1 - (1 - RASK)^nhill) + (k_RASK_BRAF == 0) * (RASK >= 1)) / ((1 - RASK)^nhill + k_RASK_BRAF^nhill + (k_RASK_BRAF == 0) * (RASK >= 1))
    f_RASK_PI3K <- (k_RASK_PI3K^nhill * (1 - (1 - RASK)^nhill) + (k_RASK_PI3K == 0) * (RASK >= 1)) / ((1 - RASK)^nhill + k_RASK_PI3K^nhill + (k_RASK_PI3K == 0) * (RASK >= 1))
    f_MEK_ERK <- (k_MEK_ERK^nhill * (1 - (1 - MEK)^nhill) + (k_MEK_ERK == 0) * (MEK >= 1)) / ((1 - MEK)^nhill + k_MEK_ERK^nhill + (k_MEK_ERK == 0) * (MEK >= 1))
    f_MEK_IRS1 <- (k_MEK_IRS1^nhill * (1 - (1 - MEK)^nhill) + (k_MEK_IRS1 == 0) * (MEK >= 1)) / ((1 - MEK)^nhill + k_MEK_IRS1^nhill + (k_MEK_IRS1 == 0) * (MEK >= 1))
    f_BRAF_MEK <- (k_BRAF_MEK^nhill * (1 - (1 - BRAF)^nhill) + (k_BRAF_MEK == 0) * (BRAF >= 1)) / ((1 - BRAF)^nhill + k_BRAF_MEK^nhill + (k_BRAF_MEK == 0) * (BRAF >= 1))
    f_RSKp90_RPS6 <- (k_RSKp90_RPS6^nhill * (1 - (1 - RSKp90)^nhill) + (k_RSKp90_RPS6 == 0) * (RSKp90 >= 1)) / ((1 - RSKp90)^nhill + k_RSKp90_RPS6^nhill + (k_RSKp90_RPS6 == 0) * (RSKp90 >= 1))
    f_RSKp90_GSK3 <- (k_RSKp90_GSK3^nhill * (1 - (1 - RSKp90)^nhill) + (k_RSKp90_GSK3 == 0) * (RSKp90 >= 1)) / ((1 - RSKp90)^nhill + k_RSKp90_GSK3^nhill + (k_RSKp90_GSK3 == 0) * (RSKp90 >= 1))
    f_JNK_cJun <- (k_JNK_cJun^nhill * (1 - (1 - JNK)^nhill) + (k_JNK_cJun == 0) * (JNK >= 1)) / ((1 - JNK)^nhill + k_JNK_cJun^nhill + (k_JNK_cJun == 0) * (JNK >= 1))
    f_PAK1_MEK <- (k_PAK1_MEK^nhill * (1 - (1 - PAK1)^nhill) + (k_PAK1_MEK == 0) * (PAK1 >= 1)) / ((1 - PAK1)^nhill + k_PAK1_MEK^nhill + (k_PAK1_MEK == 0) * (PAK1 >= 1))
    f_PAK1_BRAF <- (k_PAK1_BRAF^nhill * (1 - (1 - PAK1)^nhill) + (k_PAK1_BRAF == 0) * (PAK1 >= 1)) / ((1 - PAK1)^nhill + k_PAK1_BRAF^nhill + (k_PAK1_BRAF == 0) * (PAK1 >= 1))
    f_TAK1_IkBa <- (k_TAK1_IkBa^nhill * (1 - (1 - TAK1)^nhill) + (k_TAK1_IkBa == 0) * (TAK1 >= 1)) / ((1 - TAK1)^nhill + k_TAK1_IkBa^nhill + (k_TAK1_IkBa == 0) * (TAK1 >= 1))
    f_PLX_BRAF <- (k_PLX_BRAF^nhill * (1 - (1 - STIM_PLX4720_NORM)^nhill) + (k_PLX_BRAF == 0) * (STIM_PLX4720_NORM >= 1)) / ((1 - STIM_PLX4720_NORM)^nhill + k_PLX_BRAF^nhill + (k_PLX_BRAF == 0) * (STIM_PLX4720_NORM >= 1))
    f_TAK1_IKK <- (k_TAK1_IKK^nhill * (1 - (1 - TAK1)^nhill) + (k_TAK1_IKK == 0) * (TAK1 >= 1)) / ((1 - TAK1)^nhill + k_TAK1_IKK^nhill + (k_TAK1_IKK == 0) * (TAK1 >= 1))
    f_TNFa_PI3K <- (k_TNFa_PI3K^nhill * (1 - (1 - STIM_TNFA_NORM)^nhill) + (k_TNFa_PI3K == 0) * (STIM_TNFA_NORM >= 1)) / ((1 - STIM_TNFA_NORM)^nhill + k_TNFa_PI3K^nhill + (k_TNFa_PI3K == 0) * (STIM_TNFA_NORM >= 1))
    f_AKT_IKK <- (k_AKT_IKK^nhill * (1 - (1 - AKT)^nhill) + (k_AKT_IKK == 0) * (AKT >= 1)) / ((1 - AKT)^nhill + k_AKT_IKK^nhill + (k_AKT_IKK == 0) * (AKT >= 1))
    f_IGF1_IRS1 <- (k_IGF1_IRS1^nhill * (1 - (1 - STIM_IGF1_NORM)^nhill) + (k_IGF1_IRS1 == 0) * (STIM_IGF1_NORM >= 1)) / ((1 - STIM_IGF1_NORM)^nhill + k_IGF1_IRS1^nhill + (k_IGF1_IRS1 == 0) * (STIM_IGF1_NORM >= 1))
    f_IGF1_PI3K <- (k_IGF1_PI3K^nhill * (1 - (1 - STIM_IGF1_NORM)^nhill) + (k_IGF1_PI3K == 0) * (STIM_IGF1_NORM >= 1)) / ((1 - STIM_IGF1_NORM)^nhill + k_IGF1_PI3K^nhill + (k_IGF1_PI3K == 0) * (STIM_IGF1_NORM >= 1))
    f_PI3K_M3K1 <- (k_PI3K_M3K1^nhill * (1 - (1 - PI3K)^nhill) + (k_PI3K_M3K1 == 0) * (PI3K >= 1)) / ((1 - PI3K)^nhill + k_PI3K_M3K1^nhill + (k_PI3K_M3K1 == 0) * (PI3K >= 1))
    f_PI3K_PAK1 <- (k_PI3K_PAK1^nhill * (1 - (1 - PI3K)^nhill) + (k_PI3K_PAK1 == 0) * (PI3K >= 1)) / ((1 - PI3K)^nhill + k_PI3K_PAK1^nhill + (k_PI3K_PAK1 == 0) * (PI3K >= 1))
    f_TAK1_JNK <- (k_TAK1_JNK^nhill * (1 - (1 - TAK1)^nhill) + (k_TAK1_JNK == 0) * (TAK1 >= 1)) / ((1 - TAK1)^nhill + k_TAK1_JNK^nhill + (k_TAK1_JNK == 0) * (TAK1 >= 1))
    f_M3K1_JNK <- (k_M3K1_JNK^nhill * (1 - (1 - M3K1)^nhill) + (k_M3K1_JNK == 0) * (M3K1 >= 1)) / ((1 - M3K1)^nhill + k_M3K1_JNK^nhill + (k_M3K1_JNK == 0) * (M3K1 >= 1))
    f_TNFa_TAK1 <- (k_TNFa_TAK1^nhill * (1 - (1 - STIM_TNFA_NORM)^nhill) + (k_TNFa_TAK1 == 0) * (STIM_TNFA_NORM >= 1)) / ((1 - STIM_TNFA_NORM)^nhill + k_TNFa_TAK1^nhill + (k_TNFa_TAK1 == 0) * (STIM_TNFA_NORM >= 1))
    f_TNFa_IKK <- (k_TNFa_IKK^nhill * (1 - (1 - STIM_TNFA_NORM)^nhill) + (k_TNFa_IKK == 0) * (STIM_TNFA_NORM >= 1)) / ((1 - STIM_TNFA_NORM)^nhill + k_TNFa_IKK^nhill + (k_TNFa_IKK == 0) * (STIM_TNFA_NORM >= 1))
    f_TNFa_MP2K4 <- (k_TNFa_MP2K4^nhill * (1 - (1 - STIM_TNFA_NORM)^nhill) + (k_TNFa_MP2K4 == 0) * (STIM_TNFA_NORM >= 1)) / ((1 - STIM_TNFA_NORM)^nhill + k_TNFa_MP2K4^nhill + (k_TNFa_MP2K4 == 0) * (STIM_TNFA_NORM >= 1))
    f_TNFa_JNK <- (k_TNFa_JNK^nhill * (1 - (1 - STIM_TNFA_NORM)^nhill) + (k_TNFa_JNK == 0) * (STIM_TNFA_NORM >= 1)) / ((1 - STIM_TNFA_NORM)^nhill + k_TNFa_JNK^nhill + (k_TNFa_JNK == 0) * (STIM_TNFA_NORM >= 1))
    f_TGFRb_TAK1 <- (k_TGFRb_TAK1^nhill * (1 - (1 - TGFRb)^nhill) + (k_TGFRb_TAK1 == 0) * (TGFRb >= 1)) / ((1 - TGFRb)^nhill + k_TGFRb_TAK1^nhill + (k_TGFRb_TAK1 == 0) * (TGFRb >= 1))
    f_HGF_PI3K <- (k_HGF_PI3K^nhill * (1 - (1 - STIM_HGF_NORM)^nhill) + (k_HGF_PI3K == 0) * (STIM_HGF_NORM >= 1)) / ((1 - STIM_HGF_NORM)^nhill + k_HGF_PI3K^nhill + (k_HGF_PI3K == 0) * (STIM_HGF_NORM >= 1))
    f_EGFR_RASK <- (k_EGFR_RASK^nhill * (1 - (1 - EGFR)^nhill) + (k_EGFR_RASK == 0) * (EGFR >= 1)) / ((1 - EGFR)^nhill + k_EGFR_RASK^nhill + (k_EGFR_RASK == 0) * (EGFR >= 1))
    f_PI3K_S6K <- (k_PI3K_S6K^nhill * (1 - (1 - PI3K)^nhill) + (k_PI3K_S6K == 0) * (PI3K >= 1)) / ((1 - PI3K)^nhill + k_PI3K_S6K^nhill + (k_PI3K_S6K == 0) * (PI3K >= 1))
    f_HGF_RASK <- (k_HGF_RASK^nhill * (1 - (1 - STIM_HGF_NORM)^nhill) + (k_HGF_RASK == 0) * (STIM_HGF_NORM >= 1)) / ((1 - STIM_HGF_NORM)^nhill + k_HGF_RASK^nhill + (k_HGF_RASK == 0) * (STIM_HGF_NORM >= 1))
    f_IGF1_RASK <- (k_IGF1_RASK^nhill * (1 - (1 - STIM_IGF1_NORM)^nhill) + (k_IGF1_RASK == 0) * (STIM_IGF1_NORM >= 1)) / ((1 - STIM_IGF1_NORM)^nhill + k_IGF1_RASK^nhill + (k_IGF1_RASK == 0) * (STIM_IGF1_NORM >= 1))

    # =====================================================================
    # Continuous OR targets B_i = 1 - prod(1 - f) over activating inputs
    # times prod(f) over inhibiting inputs, which is the truth-table sum of
    # CNORode2017 src/rhsODE.c for an OR gate. Single activating-input nodes
    # use their transfer value directly in the ODE.
    #
    # RASK: compression leaves both EGFR -> RASK (via SHC1-GRB2-SOS1) and
    # EGFR -| RASK (via RASA1). CNORode2017 maps both onto one adjacency
    # entry, so the gate is OR(EGFR, NOT EGFR, IGF1, HGF), whose truth table
    # is true on all eight rows. The truth-table sum over those rows
    # factorizes to the product below, which is identically 1: RASK relaxes
    # to full activity at rate tau_RASK whatever its inputs.
    # =====================================================================
    b_TAK1 <- 1 - (1 - f_TNFa_TAK1) * (1 - f_TGFRb_TAK1)
    b_TGFRb <- 1 - (1 - f_TGFb_TGFRb) * (1 - f_EGFR_TGFRb)
    b_EGFR <- 1 - (1 - f_EGF_EGFR) * f_ERK_EGFR
    b_IRS1 <- 1 - f_S6K_IRS1 * (1 - f_TBK1_IRS1) * f_mTOR_IRS1 * f_MEK_IRS1 * (1 - f_IGF1_IRS1)
    b_M3K1 <- 1 - (1 - f_RASK_M3K1) * (1 - f_PI3K_M3K1)
    b_RPS6 <- 1 - (1 - f_ERK_RPS6) * (1 - f_S6K_RPS6) * (1 - f_RSKp90_RPS6)
    b_ERK <- 1 - f_IKK_ERK * (1 - f_MEK_ERK)
    b_MP2K4 <- 1 - (1 - f_TAK1_MP2K4) * (1 - f_M3K1_MP2K4) * (1 - f_TNFa_MP2K4)
    b_S6K <- 1 - (1 - f_mTOR_S6K) * (1 - f_PI3K_S6K)
    b_IKK <- 1 - (1 - f_M3K1_IKK) * (1 - f_TBK1_IKK) * (1 - f_TAK1_IKK) * (1 - f_AKT_IKK) * (1 - f_TNFa_IKK)
    b_PI3K <- 1 - (1 - f_EGFR_PI3K) * (1 - f_IRS1_PI3K) * f_RPS6_PI3K * (1 - f_RASK_PI3K) * (1 - f_TNFa_PI3K) * (1 - f_IGF1_PI3K) * (1 - f_HGF_PI3K)
    b_RASK <- (f_EGFR_RASK + (1 - f_EGFR_RASK)) * (f_HGF_RASK + (1 - f_HGF_RASK)) * (f_IGF1_RASK + (1 - f_IGF1_RASK))
    b_MEK <- 1 - (1 - f_BRAF_MEK) * (1 - f_PAK1_MEK)
    b_BRAF <- 1 - f_ERK_BRAF * (1 - f_RASK_BRAF) * (1 - f_PAK1_BRAF) * (1 - f_PLX_BRAF)
    b_JNK <- 1 - (1 - f_MP2K4_JNK) * (1 - f_IRS1_JNK) * (1 - f_TAK1_JNK) * (1 - f_M3K1_JNK) * (1 - f_TNFa_JNK)
    b_PAK1 <- 1 - f_AKT_PAK1 * (1 - f_PI3K_PAK1)
    b_p38 <- 1 - (1 - f_TAK1_p38) * (1 - f_MP2K4_p38) * (1 - f_TBK1_p38)
    b_GSK3 <- 1 - (1 - f_AKT_GSK3) * (1 - f_RSKp90_GSK3)
    b_IkBa <- 1 - (1 - f_IKK_IkBa) * (1 - f_TAK1_IkBa)

    # =====================================================================
    # ODE system. Inhibitor covariates multiply the whole right-hand side of
    # their node (CNORode2017 src/rhsODE.c, factor (1 - inhibitor_array[j])).
    # =====================================================================
    d/dt(TAK1) <- kturnover_TAK1 * (b_TAK1 - TAK1) * (1 - TAK1_INHIBITED)
    d/dt(TGFRb) <- kturnover_TGFRb * (b_TGFRb - TGFRb)
    d/dt(EGFR) <- kturnover_EGFR * (b_EGFR - EGFR)
    d/dt(IRS1) <- kturnover_IRS1 * (b_IRS1 - IRS1)
    d/dt(AKT) <- kturnover_AKT * (f_PI3K_AKT - AKT)
    d/dt(M3K1) <- kturnover_M3K1 * (b_M3K1 - M3K1)
    d/dt(RPS6) <- kturnover_RPS6 * (b_RPS6 - RPS6)
    d/dt(ERK) <- kturnover_ERK * (b_ERK - ERK)
    d/dt(MP2K4) <- kturnover_MP2K4 * (b_MP2K4 - MP2K4)
    d/dt(S6K) <- kturnover_S6K * (b_S6K - S6K)
    d/dt(TBK1) <- kturnover_TBK1 * (f_IKK_TBK1 - TBK1) * (1 - TBK1_INHIBITED)
    d/dt(mTOR) <- kturnover_mTOR * (f_AKT_mTOR - mTOR) * (1 - MTOR_INHIBITED)
    d/dt(IKK) <- kturnover_IKK * (b_IKK - IKK) * (1 - IKK_INHIBITED)
    d/dt(PI3K) <- kturnover_PI3K * (b_PI3K - PI3K) * (1 - PI3K_INHIBITED)
    d/dt(RASK) <- kturnover_RASK * (b_RASK - RASK)
    d/dt(MEK) <- kturnover_MEK * (b_MEK - MEK) * (1 - MEK_INHIBITED)
    d/dt(BRAF) <- kturnover_BRAF * (b_BRAF - BRAF) * (1 - BRAF_INHIBITED)
    d/dt(RSKp90) <- kturnover_RSKp90 * (f_ERK_RSKp90 - RSKp90)
    d/dt(JNK) <- kturnover_JNK * (b_JNK - JNK)
    d/dt(PAK1) <- kturnover_PAK1 * (b_PAK1 - PAK1)
    d/dt(p38) <- kturnover_p38 * (b_p38 - p38)
    d/dt(SMAD2) <- kturnover_SMAD2 * (f_TGFRb_SMAD2 - SMAD2)
    d/dt(GSK3) <- kturnover_GSK3 * (b_GSK3 - GSK3)
    d/dt(IkBa) <- kturnover_IkBa * (b_IkBa - IkBa)
    d/dt(cJun) <- kturnover_cJun * (f_JNK_cJun - cJun)

    # Every state starts at the normalized basal activity (CNORode2017
    # src/simulateODE.c; processMIDAS.R sets every t0 readout to 0.5).
    TAK1(0) <- rbase_node
    TGFRb(0) <- rbase_node
    EGFR(0) <- rbase_node
    IRS1(0) <- rbase_node
    AKT(0) <- rbase_node
    M3K1(0) <- rbase_node
    RPS6(0) <- rbase_node
    ERK(0) <- rbase_node
    MP2K4(0) <- rbase_node
    S6K(0) <- rbase_node
    TBK1(0) <- rbase_node
    mTOR(0) <- rbase_node
    IKK(0) <- rbase_node
    PI3K(0) <- rbase_node
    RASK(0) <- rbase_node
    MEK(0) <- rbase_node
    BRAF(0) <- rbase_node
    RSKp90(0) <- rbase_node
    JNK(0) <- rbase_node
    PAK1(0) <- rbase_node
    p38(0) <- rbase_node
    SMAD2(0) <- rbase_node
    GSK3(0) <- rbase_node
    IkBa(0) <- rbase_node
    cJun(0) <- rbase_node

    # The fourteen measured readouts are the states themselves, on the same
    # normalized [0, 1] scale as the training data. No residual error model,
    # IIV or parameter standard errors are reported: the fit minimizes a sum
    # of squared residuals plus steady-state penalties.
  })
}
