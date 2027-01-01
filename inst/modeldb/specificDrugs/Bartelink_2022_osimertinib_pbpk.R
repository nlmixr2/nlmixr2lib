Bartelink_2022_osimertinib_pbpk <- function() {
  description <- paste(
    "PBPK (steady-state tissue distribution, algebraic, no ODEs). Predicted",
    "tissue-to-blood concentration ratios of [11C]osimertinib in advanced-stage",
    "EGFR-mutated NSCLC, from the Rodgers and Rowland tissue-composition",
    "equations for moderate-to-strong bases (Bartelink 2022 'model 2'):",
    "unbound drug in intracellular and extracellular water, partitioning into",
    "neutral lipids and neutral phospholipids, and electrostatic binding to",
    "acidic phospholipids (affinity derived from red-cell partitioning),",
    "extended with intracellular EGFR binding, lysosomal sequestration",
    "(membrane binding plus pH trapping; per cell type in lung), tumor immune",
    "deprivation (tumor = 100% residual cells) and an acidified (pH 6.7)",
    "tumor extracellular water. Outputs are the tissue-to-blood ratios of",
    "brain, lung, spleen, kidney, bone (vertebra) and lung tumor; the",
    "tumor-to-lung contrast is kp_tumor / kp_lung. Nothing was estimated:",
    "every input is a fixed literature value, so there is no variability and",
    "no residual error. As in the authors' implementation, the log10",
    "octanol:water partition coefficient enters the lipid terms where the",
    "equations print P (see the vignette)."
  )
  reference <- paste(
    "Bartelink IH, van de Stadt EA, Leeuwerik AF, Thijssen VLJL, Hupsel JRI,",
    "van den Nieuwendijk JF, Bahce I, Yaqub M, Hendrikse NH. Physiologically",
    "Based Pharmacokinetic (PBPK) Modeling to Predict PET Image Quality of",
    "Three Generations EGFR TKI in Advanced-Stage NSCLC Patients.",
    "Pharmaceuticals (Basel). 2022;15(7):796. doi:10.3390/ph15070796.",
    "Tissue composition, lung and tumor cell-type parameters, EGFR",
    "concentrations and osimertinib properties from main-text Table 3;",
    "equations from Supplemental Materials S-I, S-III (Eq 5-10) and S-V",
    "(tumor extracellular-water pH, Eq 8-12).",
    sep = " "
  )
  vignette <- "Bartelink_2022_egfrtki_pbpk"
  units <- list(
    time = paste(
      "n/a -- the model has no dynamics. Each record returns the steady-state",
      "tissue-to-blood ratios, so the time column is ignored."
    ),
    dosing = "n/a (steady-state partition model; no dosing)",
    concentration = paste(
      "n/a (no drug concentration). Outputs kp_<tissue> are dimensionless",
      "tissue-to-blood concentration ratios; kpu_<tissue> are the unbound",
      "tissue-to-plasma partition coefficients."
    )
  )
  covariateData <- list()
  paper_specific_parameters <- c("ph_bc", "fperf_tumor")

  population <- list(
    species = "human",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "mean 64.8 years (SD 17.8) for the osimertinib cohort",
    weight_range = NA_character_,
    sex_female_pct = 50,
    race_ethnicity = NA_character_,
    disease_state = paste(
      "Advanced-stage EGFR-mutated non-small cell lung cancer, osimertinib-naive",
      "at the time of the PET scan."
    ),
    dose_range = "Single intravenous [11C]osimertinib PET microdose (323 +/- 79 MBq).",
    regions = "Netherlands (Amsterdam UMC)",
    notes = paste(
      "The model is a bottom-up prediction and was not fitted to these",
      "patients. Their static 40-60 min whole-body PET scans (6 tumors)",
      "supplied the observed tissue-to-blood ratios used for validation",
      "(main-text Table 2; Supplemental Materials S-VI). The sibling erlotinib",
      "(8 patients) and afatinib (7 patients) cohorts are described in",
      "Bartelink_2022_erlotinib_pbpk and Bartelink_2022_afatinib_pbpk."
    )
  )

  ini({
    # All parameters are fixed: the paper predicts tissue distribution
    # bottom-up from literature inputs and estimates nothing (Methods 4.4).
    # ---- Osimertinib properties (Table 3, compound-specific parameters) ----
    logp <- fixed(3.2)
    label("Log10 octanol:water partition coefficient (unitless)") # Table 3: Log P 3.2 (Colclough 2021)
    pka <- fixed(9.0)
    label("Acid dissociation constant of the conjugate acid (unitless)") # Table 3: pKa 9.0
    bpr <- fixed(0.79)
    label("Blood-to-plasma concentration ratio (unitless)") # Table 3: B:P ratio 0.79 (van de Stadt 2021 PET data)
    kd <- fixed(155)
    label("Equilibrium dissociation constant for wild-type EGFR (nM)") # Table 3: Kd EGFR 155 nM (Joly-Tonetti 2021)
    fu <- fixed(0.017)
    label("Fraction unbound in plasma (fraction)") # Table 3: F unbound 0.017
    # ---- Physiology ----
    hct <- fixed(0.45)
    label("Haematocrit (fraction)") # Table 3 footnote 4: Hematocrit (H) 0.45
    ph_plasma <- fixed(7.4)
    label("pH of plasma and of healthy-tissue extracellular water (unitless)") # Table 3 footnote 3: pHp 7.4
    ph_iw <- fixed(7.0)
    label("pH of intracellular water (unitless)") # Table 3 footnote 3: pHiw 7.0
    ph_bc <- fixed(7.22)
    label("pH of red-blood-cell water (unitless)") # Table 3 footnote 3: '7.22' (printed as 'Lung pHew'); see vignette
    ph_lys <- fixed(5.3)
    label("Lysosomal pH, whole-tissue value for brain, spleen and kidney (unitless)") # Table 3 footnote 3: pHlys 5.3
    ph_ew_tumor <- fixed(6.7)
    label("pH of tumor extracellular water (unitless)") # Table 3 tumor-specific row: pHew 6.7; Methods 4.7
    # ---- Tumor perfusion / vascularization coefficient ----
    fperf_tumor <- fixed(1)
    label("Tumor perfusion coefficient relative to lung (fraction)") # Table 3 footnote: Fperf 1 (final model); Fvasc 0.36 is the sensitivity-analysis alternative
  })
  model({
    # ---- Tissue composition (Table 3, tissue-specific input parameters) ----
    # Fractional tissue volumes of neutral lipids (fnl), neutral
    # phospholipids (fnp), extracellular water (few) and intracellular
    # water (fiw); lysosomal volume fraction (flys); acidic-phospholipid
    # concentration (ap, mg/g); EGFR concentration (egfr, nM). Lung and
    # tumor share one composition row; their lysosomal content is set per
    # cell type below. Bone lysosomal fraction is 'n.d.' in Table 3 and is
    # taken as zero. Brain and bone carry no EGFR (Methods 4.5).
    fnl_brain <- 0.039
    fnp_brain <- 0.0015
    few_brain <- 0.16
    fiw_brain <- 0.61
    flys_brain <- 0.014
    ap_brain <- 0.40
    fnl_lung <- 0.0088
    fnp_lung <- 0.0030
    few_lung <- 0.34
    fiw_lung <- 0.43
    ap_lung <- 0.57
    egfr_lung <- 31.1
    egfr_tumor <- 299
    fnl_spleen <- 0.021
    fnp_spleen <- 0.017
    few_spleen <- 0.21
    fiw_spleen <- 0.53
    flys_spleen <- 0.053
    ap_spleen <- 3.18
    egfr_spleen <- 54.6
    fnl_kidney <- 0.039
    fnp_kidney <- 0.012
    few_kidney <- 0.27
    fiw_kidney <- 0.47
    flys_kidney <- 0.017
    ap_kidney <- 2.44
    egfr_kidney <- 177
    fnl_bone <- 0.017
    fnp_bone <- 0.0017
    few_bone <- 0.1
    fiw_bone <- 0.35
    ap_bone <- 0.67
    # Red blood cells (Table 3, 'Blood cells' row)
    fnl_bc <- 1.7e-3
    fnp_bc <- 0.0029
    fiw_bc <- 0.60
    ap_bc <- 0.50

    # P in the lipid terms. The supplement defines P as the octanol:water
    # partition coefficient, but the published predictions (Tables 1, 2
    # and S1) are reproduced only when the Log P value itself is used.
    # To evaluate the equation as printed, override logp with 10^3.2.
    pow <- logp

    # ---- Ionisation terms (Supplement S-I a-c) ----
    dp <- 1 + 10^(pka - ph_plasma)
    diw <- 1 + 10^(pka - ph_iw)
    xiw <- diw / dp
    aiw <- 10^(pka - ph_iw)
    xew_tumor <- (1 + 10^(pka - ph_ew_tumor)) / dp

    # ---- Acidic-phospholipid affinity from red cells (S-III Eq 8-9) ----
    kpu_bc <- (hct - 1 + bpr) / (fu * hct)
    kaap <- (kpu_bc - (1 + 10^(pka - ph_bc)) / dp * fiw_bc -
      (pow * fnl_bc + (0.3 * pow + 0.7) * fnp_bc) / dp) *
      dp / (ap_bc * 10^(pka - ph_bc))

    # ---- Lipid terms ----
    lip_brain <- (pow * fnl_brain + (0.3 * pow + 0.7) * fnp_brain) / dp
    lip_lung <- (pow * fnl_lung + (0.3 * pow + 0.7) * fnp_lung) / dp
    lip_spleen <- (pow * fnl_spleen + (0.3 * pow + 0.7) * fnp_spleen) / dp
    lip_kidney <- (pow * fnl_kidney + (0.3 * pow + 0.7) * fnp_kidney) / dp
    lip_bone <- (pow * fnl_bone + (0.3 * pow + 0.7) * fnp_bone) / dp

    # ---- Kpu(2) per tissue (S-III Eq 5) ----
    kpu_brain <- xiw * fiw_brain + few_brain + kaap * ap_brain * aiw / dp + lip_brain
    kpu_spleen <- xiw * fiw_spleen + few_spleen + kaap * ap_spleen * aiw / dp + lip_spleen
    kpu_kidney <- xiw * fiw_kidney + few_kidney + kaap * ap_kidney * aiw / dp + lip_kidney
    kpu_bone <- xiw * fiw_bone + few_bone + kaap * ap_bone * aiw / dp + lip_bone
    # Lung and tumor term by term, so the shares of main-text Table 1 can be
    # read off the solved output. Tumor: S-V Eq 8, where only the EW term
    # carries the tumor extracellular pH.
    kpu_iw_lung <- xiw * fiw_lung
    kpu_ew_lung <- few_lung
    kpu_ap_lung <- kaap * ap_lung * aiw / dp
    kpu_lip_lung <- lip_lung
    kpu_lung <- kpu_iw_lung + kpu_ew_lung + kpu_ap_lung + kpu_lip_lung
    kpu_iw_tumor <- kpu_iw_lung
    kpu_ew_tumor <- xew_tumor * few_lung
    kpu_ap_tumor <- kpu_ap_lung
    kpu_lip_tumor <- lip_lung
    kpu_tumor <- kpu_iw_tumor + kpu_ew_tumor + kpu_ap_tumor + kpu_lip_tumor

    # ---- Intracellular EGFR binding (S-III Eq 6) ----
    kpu_egfr_lung <- egfr_lung / kd * xiw * fiw_lung
    kpu_egfr_tumor <- egfr_tumor / kd * xiw * fiw_lung
    kpu_egfr_spleen <- egfr_spleen / kd * xiw * fiw_spleen
    kpu_egfr_kidney <- egfr_kidney / kd * xiw * fiw_kidney

    # ---- Lysosomal sequestration (S-III Eq 7 and Eq 10) ----
    # Kpu,lys at lysosomal pH x: pH trapping relative to intracellular
    # water, acidic-phospholipid binding of the lysosomal membrane, and
    # lipid partitioning, the membrane assumed to have the composition of
    # the cell membrane. Its contribution to the tissue is
    # xiw x Kpu,lys x Flys x Fcell, summed over cell types. Eq 7 prints
    # 'fiw' twice in the first term; it enters once.
    kpu_lys_brain <- xiw * flys_brain *
      ((1 + 10^(pka - ph_lys)) / diw * fiw_brain +
        kaap * ap_brain * 10^(pka - ph_lys) / diw + lip_brain)
    kpu_lys_spleen <- xiw * flys_spleen *
      ((1 + 10^(pka - ph_lys)) / diw * fiw_spleen +
        kaap * ap_spleen * 10^(pka - ph_lys) / diw + lip_spleen)
    kpu_lys_kidney <- xiw * flys_kidney *
      ((1 + 10^(pka - ph_lys)) / diw * fiw_kidney +
        kaap * ap_kidney * 10^(pka - ph_lys) / diw + lip_kidney)
    # Lung (Table 3 lung-specific parameters; Methods 4.7): alveolar
    # macrophages (Fcell 0.041, Flys 0.078, pH 4.75), type II cells (0.083,
    # 0.03, 5.1) and residual cells (0.88, 0.01, 5.1).
    kpu_lys_lung <- xiw * (
      0.078 * 0.041 * ((1 + 10^(pka - 4.75)) / diw * fiw_lung +
        kaap * ap_lung * 10^(pka - 4.75) / diw + lip_lung) +
        0.03 * 0.083 * ((1 + 10^(pka - 5.1)) / diw * fiw_lung +
          kaap * ap_lung * 10^(pka - 5.1) / diw + lip_lung) +
        0.01 * 0.88 * ((1 + 10^(pka - 5.1)) / diw * fiw_lung +
          kaap * ap_lung * 10^(pka - 5.1) / diw + lip_lung))
    # Tumor immune deprivation (Table 3 tumor-specific parameters; S-III
    # note 9): residual cells only (Fcell 1, Flys 0.01, pH 5.1). The
    # prefactor stays xiw: S-V Eq 10 and 12 print the tumor extracellular
    # pH there, but the text states lysosomal uptake is unaffected by it.
    kpu_lys_tumor <- xiw * 0.01 * 1 *
      ((1 + 10^(pka - 5.1)) / diw * fiw_lung +
        kaap * ap_lung * 10^(pka - 5.1) / diw + lip_lung)

    # ---- Tissue-to-blood ratios (S-III Eq 10) ----
    # pTBR = Fvasc/perf x (Kpu(2) + EGFR binding + lysosomal term) x
    # fu / B:P. The perfusion coefficient applies to the tumor only.
    kp_brain <- (kpu_brain + kpu_lys_brain) * fu / bpr
    kp_lung <- (kpu_lung + kpu_egfr_lung + kpu_lys_lung) * fu / bpr
    kp_spleen <- (kpu_spleen + kpu_egfr_spleen + kpu_lys_spleen) * fu / bpr
    kp_kidney <- (kpu_kidney + kpu_egfr_kidney + kpu_lys_kidney) * fu / bpr
    kp_bone <- kpu_bone * fu / bpr
    kp_tumor <- fperf_tumor * (kpu_tumor + kpu_egfr_tumor + kpu_lys_tumor) * fu / bpr
  })
}
