Mistry_2025_mANK101_tgi_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, female BALB/c bearing subcutaneous CT26 colorectal",
    "tumors). Deterministic sequential PK/PD tumor-growth-inhibition model",
    "linking intratumoral mANK-101 dose (ug) through a lagged two-transit",
    "cascade (depot -> transit1 -> transit2 -> ifng) to plasma IFN-gamma",
    "(pg/mL), an indirect-response immune-activation state (effect, baseline",
    "1), and spherical tumor radius (tumor_size, mm) with zero-order Mayneord",
    "growth and first-order immune-mediated kill. Keeps all eight printed",
    "Supplementary Table S4 estimates verbatim, corrects the printed tumor",
    "equation ('dR/dt = g - (CD8 - 1)') to first-order kill",
    "'d/dt(tumor_size) = kgrow - (effect - 1) * tumor_size' (Emax in 1/day),",
    "and carries four constants omitted from Table S4 (hill = 3, tlag = 0.1",
    "day, endogenous IFN-gamma baseline c0 = 2.394248 pg/mL, and dose scale",
    "1000 pg/mL per ug) as fixed() reconstructed from Supplement 5 PRED tables."
  )
  reference <- paste(
    "Mistry HB, Hodson D, Battula S, Schmidt MM, Tighe R, Kaufman HL,",
    "Chassagnole C. A Pharmacokinetic and Pharmacodynamic Model of an IL-12",
    "Anchored-Drug Conjugate for the Treatment of Solid Tumors. Mol Cancer",
    "Ther. 2025;24(7):1054-1062. doi:10.1158/1535-7163.MCT-24-1051.",
    "Methods 'Plasma biomarkers', Figures 5-6, Supplementary Table S4, and",
    "Supplement 5 raw prediction files (Figure5_data.csv, Figure6_data.csv).",
    sep = " "
  )
  vignette <- "Mistry_2025_mANK101"
  units <- list(time = "day", dosing = "ug", concentration = "pg/mL", tumor_size = "mm")
  dosing <- "depot"

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "mANK-101 (intratumoral dose pool scaled to IFN-gamma equivalents)",
      units = "pg/mL",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "mANK-101 intratumoral immune-signaling transit pool 1 (T1)",
      units = "pg/mL",
      specimen = "tumor",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "mANK-101 intratumoral IFN-gamma production pool 2 (T2)",
      units = "pg/mL",
      specimen = "tumor",
      verified = TRUE
    ),
    ifng = list(
      analyte = "interferon-gamma (plasma)",
      units = "pg/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    effect = list(
      analyte = "tumor-killing immune activation state I (relative, baseline 1)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_size = list(
      analyte = "CT26 tumor spherical radius R",
      units = "mm",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female BALB/c, subcutaneous CT26 colorectal carcinoma)",
    n_subjects = 80L,
    n_studies = 1L,
    sex_female_pct = 100,
    disease_state = "subcutaneous CT26 murine colorectal cancer tumor in right flank (randomized at mean 79 mm^3; fitted initial radius R(0) = 2.86 mm, corresponding to 98 mm^3)",
    dose_range = "Vehicle; single intratumoral dose 0.5, 2, 5, or 10 ug mANK-101; repeat intratumoral 5 ug mANK-101 every 7, 10, or 14 days",
    notes = paste(
      "Methods 'Mouse models', 'Cytokine analysis', and 'Plasma biomarkers';",
      "Figures 5-6 and Supplement 5 (Figure5_data.csv: 207 plasma IFN-gamma",
      "observations across 7 active arms; Figure6_data.csv: 1,161 tumor radius",
      "observations across 80 mice (10 per arm) in 8 arms over 0-43 days). Plasma",
      "IFN-gamma measured by Meso Scale Discovery V-PLEX kit (Cat. #K152A0H-4);",
      "tumor volume V = (L * W^2)/2 mapped to spherical radius",
      "R = (3 * V / (4 * pi))^(1/3). Fitted sequentially via Levenberg-Marquardt",
      "(minpack.lm in R) without IIV."
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # Plasma IFN-gamma kinetic cascade (Supplementary Table S4 verbatim).
    # ---------------------------------------------------------------------
    lktr <- log(2.19); label("Intratumoral mANK-101 signaling transit rate ka,1 (1/day)") # Supplementary Table S4: ka,1 = 2.19 (16% RSE) 1/day
    lkrel_ifng <- log(0.35); label("Release rate constant of tumor IFN-gamma into plasma ka,2 (1/day)") # Supplementary Table S4: ka,2 = 0.35 (15% RSE) 1/day
    lkel <- log(4.92); label("First-order plasma IFN-gamma elimination rate constant ke (1/day)") # Supplementary Table S4: ke = 4.92 (5% RSE) 1/day

    # Constants omitted from printed ODEs and Table S4, uniquely reconstructed
    # from Supplement 5 Figure5_data.csv PRED (all 7 active arms, SSE = 8e-14).
    ltlag <- fixed(log(0.1)); label("Onset lag time on intratumoral depot; Supplement 5 PRED-reconstructed (day)") # Reconstructed from Supplement 5 Figure5_data.csv PRED: tlag = 0.10000 day (2.4 h)
    lfdepot <- fixed(log(1000)); label("Dose-to-IFN-gamma concentration scale; Supplement 5 PRED-reconstructed (pg/mL/ug)") # Reconstructed from Supplement 5 Figure5_data.csv PRED: scale = 1000 pg/mL per ug (1 ug / 1 L = 1000 pg/mL)
    lc0 <- fixed(log(2.394248)); label("Endogenous baseline plasma IFN-gamma; Supplement 5 PRED-reconstructed (pg/mL)") # Reconstructed from Supplement 5 Figure5_data.csv PRED: additive baseline c0 = 2.394248 pg/mL

    # ---------------------------------------------------------------------
    # Immune-activation indirect response and Mayneord tumor-radius growth
    # inhibition (Supplementary Table S4 verbatim; Emax unit corrected from
    # printed 'mm/day' to '1/day' for first-order kill).
    # ---------------------------------------------------------------------
    lkout <- log(0.07); label("Turnover rate constant of immune activation state k1 (1/day)") # Supplementary Table S4: k1 = 0.07 (3% RSE) 1/day
    lec50 <- log(2.11); label("Plasma IFN-gamma concentration for half-maximal immune activation EC50 (pg/mL)") # Supplementary Table S4: EC50 = 2.11 (23% RSE) pg/mL
    lemax <- log(0.15); label("Maximal immune-mediated tumor-radius kill rate Emax (1/day)") # Supplementary Table S4: Emax = 0.15 (5% RSE); printed unit 'mm/day' corrected to '1/day' per first-order kill -(I - 1)*R
    hill <- fixed(3); label("Hill coefficient h of IFN-gamma immune activation; Supplement 5 PRED-reconstructed (unitless)") # Appears in Methods dI/dt equation but omitted from Table S4; reconstructed as h = 3 from Supplement 5 Figure6_data.csv PRED
    lrbase <- log(2.86); label("Initial tumor spherical radius R(0) (mm)") # Supplementary Table S4: R(0) = 2.86 (9% RSE) mm
    lkgrow <- log(0.43); label("Zero-order Mayneord tumor-radius growth rate g (mm/day)") # Supplementary Table S4: g = 0.43 (3% RSE) mm/day

    # Deterministic nonlinear least-squares fit (minpack.lm): no IIV and no
    # residual error SD reported in the paper.
    expSd_ifng <- fixed(0); label("Residual SD on the log scale, plasma IFN-gamma; not published for NLS fit (unitless)") # Methods: fitted to log-transformed IFN-gamma via minpack.lm; residual SD not reported
    addSd_tumor_size <- fixed(0); label("Additive residual error on tumor radius; not published for NLS fit (mm)") # Methods: fitted to tumor radius via minpack.lm; residual SD not reported
  })

  model({
    ktr <- exp(lktr)
    krel_ifng <- exp(lkrel_ifng)
    kel <- exp(lkel)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot)
    c0 <- exp(lc0)

    kout <- exp(lkout)
    ec50 <- exp(lec50)
    emax <- exp(lemax)
    rbase <- exp(lrbase)
    kgrow <- exp(lkgrow)

    # IFN-gamma cascade (Methods 'Plasma biomarkers' + Supplement 5 PRED).
    # Zero-order endogenous production kel * c0 maintains plasma ifng at c0
    # in the absence of mANK-101 dosing (mathematically identical to
    # ifng_obs = c0 + ifng_induced).
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - krel_ifng * transit2
    d/dt(ifng) <- kel * c0 + krel_ifng * transit2 - kel * ifng

    f(depot) <- fdepot
    alag(depot) <- tlag
    ifng(0) <- c0

    # Drug-induced plasma IFN-gamma above endogenous baseline drives immune
    # activation I (clamped >= 0 to protect the Hill term from tiny numeric
    # undershoot near baseline).
    ifng_induced <- max(ifng - c0, 0)
    d/dt(effect) <- kout * (1 + emax * ifng_induced^hill / (ec50^hill + ifng_induced^hill)) - kout * effect
    effect(0) <- 1

    # Tumor spherical radius R (Methods 'Plasma biomarkers', corrected from
    # printed 'dR/dt = g - (CD8 - 1)' to first-order kill '-(I - 1) * R' as
    # verified against Supplement 5 Figure6_data.csv PRED across all 8 arms).
    d/dt(tumor_size) <- kgrow - (effect - 1) * tumor_size
    tumor_size(0) <- rbase

    ifng ~ lnorm(expSd_ifng)
    tumor_size ~ add(addSd_tumor_size)
  })
}
