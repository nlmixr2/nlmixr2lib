Bartelink_2022_erlotinib_pbpk <- function() {
  description <- paste(
    "PBPK (steady-state tissue distribution, algebraic, no ODEs). Predicted",
    "tissue-to-blood concentration ratios of [11C]erlotinib in advanced-stage",
    "EGFR-mutated NSCLC, from the Rodgers and Rowland tissue-composition",
    "equations for weak bases (Bartelink 2022 'model 1'): unbound drug in",
    "intracellular and extracellular water, partitioning into neutral lipids",
    "and neutral phospholipids, and binding to tissue albumin, extended with",
    "intracellular EGFR binding and an acidified (pH 6.7) tumor extracellular",
    "water. Outputs are the tissue-to-blood ratios of brain, lung, spleen,",
    "kidney, bone (vertebra) and lung tumor; the tumor-to-lung contrast is",
    "kp_tumor / kp_lung. Nothing was estimated: every input is a fixed",
    "literature value, so there is no variability and no residual error. As",
    "in the authors' implementation, the log10 octanol:water partition",
    "coefficient enters the lipid terms where the equations print P (see the",
    "vignette)."
  )
  reference <- paste(
    "Bartelink IH, van de Stadt EA, Leeuwerik AF, Thijssen VLJL, Hupsel JRI,",
    "van den Nieuwendijk JF, Bahce I, Yaqub M, Hendrikse NH. Physiologically",
    "Based Pharmacokinetic (PBPK) Modeling to Predict PET Image Quality of",
    "Three Generations EGFR TKI in Advanced-Stage NSCLC Patients.",
    "Pharmaceuticals (Basel). 2022;15(7):796. doi:10.3390/ph15070796.",
    "Tissue composition, EGFR concentrations and erlotinib properties from",
    "main-text Table 3; equations from Supplemental Materials S-I, S-II",
    "(Eq 1-4) and S-V (tumor extracellular-water pH, Eq 6-7 and 9).",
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
  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "mean 69.8 years (SD 0.46) for the erlotinib cohort",
    weight_range = NA_character_,
    sex_female_pct = 46,
    race_ethnicity = NA_character_,
    disease_state = paste(
      "Advanced-stage EGFR-mutated non-small cell lung cancer, erlotinib-naive",
      "at the time of the PET scan."
    ),
    dose_range = paste(
      "Single intravenous [11C]erlotinib PET microdose (387 +/- 23 MBq;",
      "about 2.2 ug erlotinib)."
    ),
    regions = "Netherlands (Amsterdam UMC)",
    notes = paste(
      "The model is a bottom-up prediction and was not fitted to these",
      "patients. Their static 40-60 min whole-body PET scans (12 tumors)",
      "supplied the observed tissue-to-blood ratios used for validation",
      "(main-text Table 2; Supplemental Materials S-VI). Brain was outside",
      "the erlotinib field of view. The sibling afatinib (7 patients) and",
      "osimertinib (4 patients) cohorts are described in",
      "Bartelink_2022_afatinib_pbpk and Bartelink_2022_osimertinib_pbpk."
    )
  )

  paper_specific_parameters <- c("fperf_tumor")

  ini({
    # All parameters are fixed: the paper predicts tissue distribution
    # bottom-up from literature inputs and estimates nothing (Methods 4.4).
    # ---- Erlotinib properties (Table 3, compound-specific parameters) ----
    logp <- fixed(3.3)
    label("Log10 octanol:water partition coefficient (unitless)") # Table 3: Log P 3.3 (Colclough 2021)
    pka <- fixed(5.5)
    label("Acid dissociation constant of the conjugate acid (unitless)") # Table 3: pKa 5.5
    bpr <- fixed(0.95)
    label("Blood-to-plasma concentration ratio (unitless)") # Table 3: B:P ratio 0.95 (van de Stadt 2021 PET data)
    kd <- fixed(2164)
    label("Equilibrium dissociation constant for wild-type EGFR (nM)") # Table 3: Kd EGFR 2164 nM (Joly-Tonetti 2021)
    fu <- fixed(0.088)
    label("Fraction unbound in plasma (fraction)") # Table 3: F unbound 0.088
    # ---- pH of the body-water spaces ----
    ph_plasma <- fixed(7.4)
    label("pH of plasma and of healthy-tissue extracellular water (unitless)") # Table 3 footnote 3: pHp 7.4
    ph_iw <- fixed(7.0)
    label("pH of intracellular water (unitless)") # Table 3 footnote 3: pHiw 7.0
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
    # water (fiw); albumin tissue-to-plasma ratio (alb); EGFR
    # concentration (egfr, nM). Lung and tumor share one composition row.
    # Brain and bone carry no EGFR (Methods 4.5). Kidney, lung, tumor and
    # spleen lipid fractions carry the rat-to-human translation factor of
    # Table 3 footnote 1.
    fnl_brain <- 0.039
    fnp_brain <- 0.0015
    few_brain <- 0.16
    fiw_brain <- 0.61
    alb_brain <- 0.048
    fnl_lung <- 0.0088
    fnp_lung <- 0.0030
    few_lung <- 0.34
    fiw_lung <- 0.43
    alb_lung <- 0.21
    egfr_lung <- 31.1
    egfr_tumor <- 299
    fnl_spleen <- 0.021
    fnp_spleen <- 0.017
    few_spleen <- 0.21
    fiw_spleen <- 0.53
    alb_spleen <- 0.097
    egfr_spleen <- 54.6
    fnl_kidney <- 0.039
    fnp_kidney <- 0.012
    few_kidney <- 0.27
    fiw_kidney <- 0.47
    alb_kidney <- 0.13
    egfr_kidney <- 177
    fnl_bone <- 0.017
    fnp_bone <- 0.0017
    few_bone <- 0.1
    fiw_bone <- 0.35
    alb_bone <- 0.10

    # ---- Ionisation terms (Supplement S-I a-b) ----
    dp <- 1 + 10^(pka - ph_plasma)
    diw <- 1 + 10^(pka - ph_iw)
    xiw <- diw / dp
    # Tumor extracellular water at pH 6.7 (Supplement S-V, Eq 3 and 6).
    xew_tumor <- (1 + 10^(pka - ph_ew_tumor)) / dp

    # P in the lipid terms. The supplement defines P as the octanol:water
    # partition coefficient, but the published predictions (Tables 1, 2
    # and S1) are reproduced only when the Log P value itself is used;
    # with P = 10^logp every erlotinib ratio rises 7- to 56-fold. To
    # evaluate the equation as printed, override logp with 10^3.3.
    pow <- logp

    # ---- Albumin binding (Supplement S-II Eq 3) ----
    # Ka,albumin x [ALB]tissue = (1/fu - 1 - plasma lipid term) x
    # albumin tissue-to-plasma ratio. Table 3 gives no plasma lipid
    # fractions ('n.a.'), so the plasma lipid term is omitted; with the
    # Log P convention above it would be below 0.1% of 1/fu - 1.
    kaalb <- 1 / fu - 1

    # ---- Kpu(1) per tissue (Supplement S-II Eq 1) ----
    kpu_brain <- xiw * fiw_brain + few_brain +
      (pow * fnl_brain + (0.3 * pow + 0.7) * fnp_brain) / dp +
      kaalb * alb_brain
    kpu_spleen <- xiw * fiw_spleen + few_spleen +
      (pow * fnl_spleen + (0.3 * pow + 0.7) * fnp_spleen) / dp +
      kaalb * alb_spleen
    kpu_kidney <- xiw * fiw_kidney + few_kidney +
      (pow * fnl_kidney + (0.3 * pow + 0.7) * fnp_kidney) / dp +
      kaalb * alb_kidney
    kpu_bone <- xiw * fiw_bone + few_bone +
      (pow * fnl_bone + (0.3 * pow + 0.7) * fnp_bone) / dp +
      kaalb * alb_bone

    # Lung and tumor are written term by term so that the shares of main-text
    # Table 1 can be read off the solved output.
    kpu_iw_lung <- xiw * fiw_lung
    kpu_ew_lung <- few_lung
    kpu_lip_lung <- (pow * fnl_lung + (0.3 * pow + 0.7) * fnp_lung) / dp
    kpu_alb_lung <- kaalb * alb_lung
    kpu_lung <- kpu_iw_lung + kpu_ew_lung + kpu_lip_lung + kpu_alb_lung

    # Tumor (Supplement S-V Eq 7): the acidified extracellular water raises
    # the unbound extracellular concentration, and with it both the EW term
    # and the extracellular albumin binding; the intracellular terms are
    # unchanged because the two pH factors cancel (S-V Eq 5).
    kpu_iw_tumor <- xiw * fiw_lung
    kpu_ew_tumor <- xew_tumor * few_lung
    kpu_lip_tumor <- kpu_lip_lung
    kpu_alb_tumor <- kaalb * alb_lung * xew_tumor
    kpu_tumor <- kpu_iw_tumor + kpu_ew_tumor + kpu_lip_tumor + kpu_alb_tumor

    # ---- Intracellular EGFR binding (Supplement S-II Eq 2, S-V Eq 9) ----
    kpu_egfr_lung <- egfr_lung / kd * xiw * fiw_lung
    kpu_egfr_tumor <- egfr_tumor / kd * xiw * fiw_lung
    kpu_egfr_spleen <- egfr_spleen / kd * xiw * fiw_spleen
    kpu_egfr_kidney <- egfr_kidney / kd * xiw * fiw_kidney

    # ---- Tissue-to-blood ratios (Supplement S-II Eq 4) ----
    # pTBR = Fvasc/perf x (Kpu(1) + EGFR binding) x fu / B:P. The
    # perfusion coefficient applies to the tumor only.
    kp_brain <- kpu_brain * fu / bpr
    kp_lung <- (kpu_lung + kpu_egfr_lung) * fu / bpr
    kp_spleen <- (kpu_spleen + kpu_egfr_spleen) * fu / bpr
    kp_kidney <- (kpu_kidney + kpu_egfr_kidney) * fu / bpr
    kp_bone <- kpu_bone * fu / bpr
    kp_tumor <- fperf_tumor * (kpu_tumor + kpu_egfr_tumor) * fu / bpr
  })
}
