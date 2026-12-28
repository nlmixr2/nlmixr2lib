Mistry_2025_mANK101_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, female C57BL/6; tumor-naive SC and MC38 syngeneic",
    "colorectal tumor-bearing IT). Deterministic two-compartment extravascular",
    "PK model comparing free murine IL-12 fused to an alum-binding peptide",
    "(mIL-12-ABP; FORM_MIL12ABP_ALUM = 0) with the aluminum hydroxide-anchored",
    "conjugate mANK-101 (mIL-12-ABP + alum; FORM_MIL12ABP_ALUM = 1). Both",
    "formulations and routes share systemic micro-constants (ke, k12, k21),",
    "while alum anchoring slows first-order absorption ~13-fold (ka 0.09 vs",
    "0.007 1/h) and increases apparent central volume ~9-fold (V/F 0.003 vs",
    "0.026 L, reflecting reduced systemic bioavailability). Fitted by",
    "Levenberg-Marquardt nonlinear least squares (minpack.lm) without IIV."
  )
  reference <- paste(
    "Mistry HB, Hodson D, Battula S, Schmidt MM, Tighe R, Kaufman HL,",
    "Chassagnole C. A Pharmacokinetic and Pharmacodynamic Model of an IL-12",
    "Anchored-Drug Conjugate for the Treatment of Solid Tumors. Mol Cancer",
    "Ther. 2025;24(7):1054-1062. doi:10.1158/1535-7163.MCT-24-1051.",
    "Methods 'Comparative PK analysis of mIL-12-ABP and mANK-101',",
    "Figures 1-2, and Supplementary Table S2.",
    sep = " "
  )
  vignette <- "Mistry_2025_mANK101"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")
  dosing <- "depot"

  covariateData <- list(
    FORM_MIL12ABP_ALUM = list(
      description = "Alum-anchored formulation indicator: 1 = mANK-101 (5 ug mIL-12-ABP + 50 ug aluminum hydroxide), 0 = free mIL-12-ABP protein",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (free mIL-12-ABP protein)",
      notes = paste(
        "Per-animal / per-dose formulation indicator. Selects the alum-anchored",
        "absorption rate (ka,2 = 0.007 1/h vs ka,1 = 0.09 1/h) and apparent",
        "central volume (V2/F = 0.026 L vs V1/F = 0.003 L) from Mistry 2025",
        "Supplementary Table S2. Both SC (tumor-naive) and IT (MC38 tumor)",
        "routes share identical parameters in the final pooled PK model."
      ),
      source_name = "TRT"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "mIL-12-ABP",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "mIL-12-ABP",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "mIL-12-ABP",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female C57BL/6; tumor-naive and MC38 syngeneic tumor-bearing)",
    n_subjects = 40L,
    n_studies = 2L,
    age_range = "6-8 weeks",
    sex_female_pct = 100,
    disease_state = "healthy (tumor-naive, SC dosing) and subcutaneous MC38 murine colorectal carcinoma (mean tumor volume 99 mm^3 at dosing, IT dosing)",
    dose_range = "Single 5 ug dose of free mIL-12-ABP or mANK-101 (5 ug mIL-12-ABP + 50 ug alum), administered SC or IT",
    notes = paste(
      "Methods 'Mouse models' and 'Serum PK measurements': female C57BL/6 mice",
      "(n = 10 per group across 4 arms: tumor-naive SC mIL-12-ABP, tumor-naive",
      "SC mANK-101, MC38 IT mIL-12-ABP, MC38 IT mANK-101), with half of the",
      "animals sampled at alternating time points (0.083, 0.25, 0.5, 1, 3, 6,",
      "24, 48, 72, 120, 168, and 336 h; Figure 2 legend notes N = 3 per time",
      "bin). Plasma mIL-12-ABP measured by Meso Scale Discovery V-PLEX Mouse",
      "IL-12p70 electrochemiluminescence assay (LLOQ 30.86 pg/mL, ULOQ",
      "126,400 pg/mL)."
    )
  )

  ini({
    # Structural PK parameters -- Mistry 2025 Supplementary Table S2.
    # Reference formulation (FORM_MIL12ABP_ALUM = 0) is free mIL-12-ABP;
    # alum-anchored mANK-101 (FORM_MIL12ABP_ALUM = 1) applies exact log-ratio
    # shifts recovering ka,2 = 0.007 1/h and V2/F = 0.026 L.
    lka <- log(0.09); label("First-order absorption rate constant for free mIL-12-ABP ka,1 (1/h)") # Supplementary Table S2: ka,1 mIL-12-ABP = 0.09 (95% CI 0.07-0.10) 1/hour
    cov_form_mil12abp_alum_ka <- log(0.007 / 0.09); label("Log-ratio shift in absorption rate for alum-anchored mANK-101 vs free mIL-12-ABP (unitless)") # Supplementary Table S2: ka,2 mANK-101 = 0.007 (95% CI 0.005-0.007) 1/hour vs ka,1 = 0.09 1/hour
    lkel <- log(0.26); label("First-order elimination rate constant from central compartment ke (1/h)") # Supplementary Table S2: ke = 0.26 (95% CI 0.18-0.37) 1/hour
    lk12 <- log(0.01); label("Central-to-peripheral distribution rate constant k12 (1/h)") # Supplementary Table S2: k12 = 0.01 (95% CI 0.004-0.024) 1/hour
    lk21 <- log(0.02); label("Peripheral-to-central redistribution rate constant k21 (1/h)") # Supplementary Table S2: k21 = 0.02 (95% CI 0.01-0.04) 1/hour
    lvc <- log(0.003); label("Apparent central volume of distribution for free mIL-12-ABP V1/F (L)") # Supplementary Table S2: V/F mIL-12-ABP (SC/IT) = 0.003 (95% CI 0.002-0.004) L
    cov_form_mil12abp_alum_vc <- log(0.026 / 0.003); label("Log-ratio shift in apparent central volume for alum-anchored mANK-101 vs free mIL-12-ABP (unitless)") # Supplementary Table S2: V/F mANK-101 (SC/IT) = 0.026 (95% CI 0.020-0.034) L vs V1/F = 0.003 L

    # Deterministic nonlinear least-squares fit (minpack.lm): no IIV and no
    # residual error SD reported in the paper.
    propSd <- fixed(0); label("Proportional residual error; not published for NLS fit (fraction)") # Methods: fitted by Levenberg-Marquardt (minpack.lm); residual SD not reported
  })

  model({
    ka <- exp(lka + cov_form_mil12abp_alum_ka * FORM_MIL12ABP_ALUM)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    vc <- exp(lvc + cov_form_mil12abp_alum_vc * FORM_MIL12ABP_ALUM)

    # Methods 'Comparative PK analysis of mIL-12-ABP and mANK-101' & Figure 1.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (k12 + kel) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Amount in ug divided by apparent volume in L gives concentration in ug/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
