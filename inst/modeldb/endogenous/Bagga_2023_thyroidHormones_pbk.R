Bagga_2023_thyroidHormones_pbk <- function() {
  description <- paste(
    "PBK (physiologically based kinetic). Minimal human whole-body model of",
    "thyroxine (T4) and triiodothyronine (T3) kinetics with explicit",
    "reversible plasma binding to the three thyroid-hormone binding proteins",
    "(THBP): thyroxine-binding globulin (TBG), transthyretin (TTR) and albumin",
    "(ALB). Four overall compartments - Body Blood, Thyroid blood, Liver",
    "(blood + tissue) and Rest-of-Body/RB (blood + tissue). Zero-order thyroidal",
    "T4 and T3 release, first-order membrane influx/efflux between tissue blood",
    "and tissue proper, peripheral T4-to-T3 conversion and metabolic clearance.",
    "A hypothetical THBP-binding endocrine-disrupting chemical X (binds TBG and",
    "TTR, with zero-order production and first-order clearance in Body Blood) is",
    "included and inert by default. 57 ODE states plus 3 algebraic",
    "binding-protein mass-conservation equations, translated from the authors'",
    "published MATLAB code (github.com/pulsatility/2023-TH-PBK-Model).",
    "Endogenous steady-state model: no dosing, no between-subject variability,",
    "no residual error. Time in seconds, concentrations in pM, volumes in L.",
    sep = " "
  )
  reference <- paste(
    "Bagga AD, Johnson BP, Zhang Q. A minimal",
    "human physiologically based kinetic model of thyroid hormones and chemical",
    "disruption of plasma thyroid hormone binding proteins. Front Endocrinol",
    "(Lausanne). 2023;14:1168663. doi:10.3389/fendo.2023.1168663.",
    sep = " "
  )
  vignette <- "Bagga_2023_thyroidHormones"

  units <- list(
    time = "s",
    dosing = "none (endogenous steady-state model)",
    concentration = paste(
      "molecular-species state variables in pM (pmol/L of the compartment",
      "plasma or tissue-proper volume); tissue T4/T3 states (T4LT, T3LT, T4RBT,",
      "T3RBT) are total tissue-proper concentrations in pM",
      sep = " "
    )
  )

  covariateData <- list()

  # One entry per ODE state (and the 3 algebraically-derived Liver-blood free
  # binding proteins), named exactly as the authors' MATLAB state variables
  # (TH_PBK_Nonspatial_ODE.m, Table S4). Suffix: B = Body Blood, T = Thyroid
  # blood, RB = RB blood, L = Liver blood, RBT = RB tissue proper, LT = Liver
  # tissue proper.
  paper_specific_parameters <- c(
    "fm_other_t4_t3",
    "alb_conc_total",
    "fu_liver_t3",
    "fu_rest_of_body_t3",
    "fu_liver_t4",
    "fu_rest_of_body_t4",
    "ksyn_thyroid_t4",
    "kmet_rest_of_body_t4_base",
    "cl_liver_influx_t4",
    "kmet_liver_t4_base",
    "cl_liver_influx_t3",
    "cl_rest_of_body_efflux_t4_base",
    "cl_rest_of_body_efflux_t3_base",
    "cl_liver_efflux_t4_base",
    "cl_liver_efflux_t3_base",
    "kmet_rest_of_body_t3_base",
    "kmet_liver_t3_base",
    "r_xb",
    "kel_xb",
    "koff_x_ttr",
    "koff_t4_ttr",
    "koff_x_tbg",
    "koff_t4_albumin",
    "koff_t3_tbg",
    "kdt3alb",
    "kdt3tbg",
    "kdt3ttr",
    "kdt4alb",
    "kdt4tbg",
    "kdt4ttr",
    "kdxtbg",
    "kdxttr",
    "tbg_conc_total",
    "ttr_conc_total",
    "vrbbc"
  )

  compartmentData <- list(
    fT4B = list(analyte = "free T4", units = "pM", specimen = "plasma", verified = TRUE),
    T4TBGB = list(analyte = "T4-bound TBG", units = "pM", specimen = "plasma", verified = TRUE),
    T4TTRB = list(analyte = "T4-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    T4ALBB = list(analyte = "T4-bound ALB", units = "pM", specimen = "plasma", verified = TRUE),
    fT3B = list(analyte = "free T3", units = "pM", specimen = "plasma", verified = TRUE),
    T3TBGB = list(analyte = "T3-bound TBG", units = "pM", specimen = "plasma", verified = TRUE),
    T3TTRB = list(analyte = "T3-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    T3ALBB = list(analyte = "T3-bound ALB", units = "pM", specimen = "plasma", verified = TRUE),
    TBGB = list(analyte = "free TBG", units = "pM", specimen = "plasma", verified = TRUE),
    TTRB = list(analyte = "free TTR", units = "pM", specimen = "plasma", verified = TRUE),
    ALBB = list(analyte = "free ALB", units = "pM", specimen = "plasma", verified = TRUE),
    fT4T = list(analyte = "free T4", units = "pM", specimen = "plasma", verified = TRUE),
    T4TBGT = list(analyte = "T4-bound TBG", units = "pM", specimen = "plasma", verified = TRUE),
    T4TTRT = list(analyte = "T4-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    T4ALBT = list(analyte = "T4-bound ALB", units = "pM", specimen = "plasma", verified = TRUE),
    fT3T = list(analyte = "free T3", units = "pM", specimen = "plasma", verified = TRUE),
    T3TBGT = list(analyte = "T3-bound TBG", units = "pM", specimen = "plasma", verified = TRUE),
    T3TTRT = list(analyte = "T3-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    T3ALBT = list(analyte = "T3-bound ALB", units = "pM", specimen = "plasma", verified = TRUE),
    TBGT = list(analyte = "free TBG", units = "pM", specimen = "plasma", verified = TRUE),
    TTRT = list(analyte = "free TTR", units = "pM", specimen = "plasma", verified = TRUE),
    ALBT = list(analyte = "free ALB", units = "pM", specimen = "plasma", verified = TRUE),
    fT4RB = list(analyte = "free T4", units = "pM", specimen = "plasma", verified = TRUE),
    T4TBGRB = list(analyte = "T4-bound TBG", units = "pM", specimen = "plasma", verified = TRUE),
    T4TTRRB = list(analyte = "T4-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    T4ALBRB = list(analyte = "T4-bound ALB", units = "pM", specimen = "plasma", verified = TRUE),
    fT3RB = list(analyte = "free T3", units = "pM", specimen = "plasma", verified = TRUE),
    T3TBGRB = list(analyte = "T3-bound TBG", units = "pM", specimen = "plasma", verified = TRUE),
    T3TTRRB = list(analyte = "T3-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    T3ALBRB = list(analyte = "T3-bound ALB", units = "pM", specimen = "plasma", verified = TRUE),
    TBGRB = list(analyte = "free TBG", units = "pM", specimen = "plasma", verified = TRUE),
    TTRRB = list(analyte = "free TTR", units = "pM", specimen = "plasma", verified = TRUE),
    ALBRB = list(analyte = "free ALB", units = "pM", specimen = "plasma", verified = TRUE),
    T4RBT = list(analyte = "total T4 in RB tissue proper", units = "pM", specimen = "tissue", verified = TRUE),
    T3RBT = list(analyte = "total T3 in RB tissue proper", units = "pM", specimen = "tissue", verified = TRUE),
    fT4L = list(analyte = "free T4", units = "pM", specimen = "plasma", verified = TRUE),
    T4TBGL = list(analyte = "T4-bound TBG", units = "pM", specimen = "plasma", verified = TRUE),
    T4TTRL = list(analyte = "T4-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    T4ALBL = list(analyte = "T4-bound ALB", units = "pM", specimen = "plasma", verified = TRUE),
    fT3L = list(analyte = "free T3", units = "pM", specimen = "plasma", verified = TRUE),
    T3TBGL = list(analyte = "T3-bound TBG", units = "pM", specimen = "plasma", verified = TRUE),
    T3TTRL = list(analyte = "T3-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    T3ALBL = list(analyte = "T3-bound ALB", units = "pM", specimen = "plasma", verified = TRUE),
    T4LT = list(analyte = "total T4 in Liver tissue proper", units = "pM", specimen = "tissue", verified = TRUE),
    T3LT = list(analyte = "total T3 in Liver tissue proper", units = "pM", specimen = "tissue", verified = TRUE),
    XB = list(analyte = "free EDC X", units = "pM", specimen = "plasma", verified = TRUE),
    XTTRB = list(analyte = "X-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    XT = list(analyte = "free EDC X", units = "pM", specimen = "plasma", verified = TRUE),
    XTTRT = list(analyte = "X-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    XRB = list(analyte = "free EDC X", units = "pM", specimen = "plasma", verified = TRUE),
    XTTRRB = list(analyte = "X-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    XL = list(analyte = "free EDC X", units = "pM", specimen = "plasma", verified = TRUE),
    XTTRL = list(analyte = "X-bound TTR", units = "pM", specimen = "plasma", verified = TRUE),
    XTBGB = list(analyte = "X-bound TBG", units = "pM", specimen = "plasma", verified = TRUE),
    XTBGT = list(analyte = "X-bound TBG", units = "pM", specimen = "plasma", verified = TRUE),
    XTBGRB = list(analyte = "X-bound TBG", units = "pM", specimen = "plasma", verified = TRUE),
    XTBGL = list(analyte = "X-bound TBG", units = "pM", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    disease_state = "euthyroid",
    n_subjects = 1L,
    weight_range = "75 kg reference individual",
    notes = paste(
      "Single average euthyroid adult (75 kg, 1.75 m, BSA 1.91 m2).",
      "Physiological volumes and flows from Brown et al. 1997; binding affinities",
      "and rate constants, TH and THBP concentrations, and partitioning/half-life",
      "targets assembled from the literature (Tables S1-S3). The HPT negative",
      "feedback loop is deliberately excluded (steady-state model).",
      sep = " "
    )
  )

  ini({
    # --- Body size and hematocrit -----------------------------------------
    bw <- fixed(75)
    label("Body weight (kg)") # Table S1, 'Body weight' = 75 kg
    hct <- fixed(0.44)
    label("Hematocrit (fraction)") # Table S1, 'Hematocrit' = 0.44 (Davies and Morris 1993)
    # --- Fractional blood flows of cardiac output -------------------------
    fq_thyroid <- fixed(0.015)
    label("Thyroid fractional blood flow of QC (fraction)") # Table S1 (Brown 1997)
    fq_liver <- fixed(0.25)
    label("Liver fractional blood flow of QC (fraction)") # Table S1 (Brown 1997)
    # QRBC = 1 - QTC - QLC derived in model()
    # --- Fractional tissue volumes of body weight -------------------------
    fvol_thyroid <- fixed(0.0003)
    label("Thyroid fractional tissue volume of BW (fraction)") # Table S1 (Brown 1997)
    fvol_liver <- fixed(0.0257)
    label("Liver fractional tissue volume of BW (fraction)") # Table S1 (Brown 1997)
    fvol_plasma <- fixed(0.0424)
    label("Plasma fractional volume of BW (fraction)") # Table S1 (Poulin and Theil 2002)
    # VRBC = 0.91 - VTC - VLC - VPC derived in model()
    # --- Fractional blood volumes of each tissue --------------------------
    fvasc_thyroid <- fixed(0.18)
    label("Thyroid fractional blood volume of tissue (fraction)") # Table S1 (rat value, Brown 1997)
    fvasc_liver <- fixed(0.11)
    label("Liver fractional blood volume of tissue (fraction)") # Table S1 (Brown 1997)
    vrbbc <- fixed(0.0236)
    label("RB fractional blood volume of tissue (fraction)") # Table S1 (weighted tissue average)
    # --- Tissue free fractions (cancel out of the rate laws, footnote ff) --
    fu_rest_of_body_t4 <- fixed(0.1)
    label("Free fraction of T4 in RB tissue (fraction)") # MATLAB CMD; value immaterial (cancels, footnote ff)
    fu_rest_of_body_t3 <- fixed(0.01)
    label("Free fraction of T3 in RB tissue (fraction)") # MATLAB CMD; value immaterial (cancels, footnote ff)
    fu_liver_t4 <- fixed(0.1)
    label("Free fraction of T4 in Liver tissue (fraction)") # MATLAB CMD; value immaterial (cancels, footnote ff)
    fu_liver_t3 <- fixed(0.01)
    label("Free fraction of T3 in Liver tissue (fraction)") # MATLAB CMD; value immaterial (cancels, footnote ff)
    # --- Total plasma binding-protein concentrations ----------------------
    tbg_conc_total <- fixed(3.515e5)
    label("Total plasma TBG concentration (pM)") # Table S1, 3.515E5 pM (~19 ug/ml)
    ttr_conc_total <- fixed(5.35e6)
    label("Total plasma TTR concentration (pM)") # Table S1, 5.35E6 pM (~294 mg/L)
    alb_conc_total <- fixed(6.45e8)
    label("Total plasma ALB concentration (pM)") # Table S1, 6.45E8 pM (~42893 mg/L)
    # --- TH-THBP dissociation constants -----------------------------------
    kdt4tbg <- fixed(60)
    label("T4-TBG dissociation constant (pM)") # Table S1, set so T4TBG ~75% of total T4
    kdt4ttr <- fixed(5000)
    label("T4-TTR dissociation constant (pM)") # Table S1, set so T4TTR ~17% of total T4
    kdt4alb <- fixed(1.33e6)
    label("T4-ALB dissociation constant (pM)") # Table S1, set so T4ALB ~7.8% of total T4
    kdt3tbg <- fixed(1100)
    label("T3-TBG dissociation constant (pM)") # Table S1, set so T3TBG ~75% of total T3
    kdt3ttr <- fixed(3.25e5)
    label("T3-TTR dissociation constant (pM)") # Table S1, set so T3TTR ~5% of total T3
    kdt3alb <- fixed(9.75e6)
    label("T3-ALB dissociation constant (pM)") # Table S1, set so T3ALB ~20% of total T3
    # --- Dissociation rate constants; k_assoc = k_dissoc/Kd ----------------
    koff_t4_tbg <- fixed(0.018)
    label("T4-TBG dissociation rate constant (1/s)") # Table S1
    koff_t4_ttr <- fixed(0.0832)
    label("T4-TTR dissociation rate constant (1/s)") # Table S1, mean of 3 studies
    koff_t4_albumin <- fixed(1.3)
    label("T4-ALB dissociation rate constant (1/s)") # Table S1 (Mendel 1990)
    koff_t3_tbg <- fixed(0.165)
    label("T3-TBG dissociation rate constant (1/s)") # Table S1 (Hillier 1975)
    koff_t3_ttr <- fixed(0.69)
    label("T3-TTR dissociation rate constant (1/s)") # Table S1 (Richardson 2007)
    koff_t3_albumin <- fixed(2.2)
    label("T3-ALB dissociation rate constant (1/s)") # Table S1 (Mendel 1990)
    # --- Thyroidal production and tissue influx ---------------------------
    ksyn_thyroid_t4 <- fixed(1.6)
    label("Thyroidal T4 production rate (pmol/s)") # Table S1, 1.6 pmol/s (107 ug/day)
    cl_rest_of_body_influx_t4 <- fixed(1)
    label("RB tissue T4 influx rate constant (L/s)") # Table S1 (footnote p)
    cl_rest_of_body_influx_t3 <- fixed(0.15)
    label("RB tissue T3 influx rate constant (L/s)") # Table S1 (footnote r)
    cl_liver_influx_t4 <- fixed(4.243)
    label("Liver tissue T4 influx rate constant (L/s)") # Table S1 (footnote t)
    cl_liver_influx_t3 <- fixed(1.398)
    label("Liver tissue T3 influx rate constant (L/s)") # Table S1 (footnote v)
    # k22 (thyroidal T3 production) = k20/14 derived in model() (footnote q)
    # --- T4-to-T3 conversion fractions in tissue --------------------------
    fm_liver_t4_t3 <- fixed(0.25)
    label("Fraction of Liver T4 metabolism as T4-to-T3 conversion (fraction)") # Table S1 (footnote ee)
    fm_other_t4_t3 <- fixed(0.25)
    label("Fraction of RB T4 metabolism as T4-to-T3 conversion (fraction)") # Table S1 (footnote ee)
    # --- Lumped tissue rate constants (value x fu, scaled by 1/fu in model) -
    # Each is reported in Table S1 as <base>/fu; fu cancels in the rate laws.
    kmet_rest_of_body_t4_base <- fixed(1.7084e-6)
    label("RB tissue T4 metabolism base rate constant (1/s)") # footnote s, k24 = a2 * k24base / fuT4RBT
    kmet_liver_t4_base <- fixed(1.44e-6)
    label("Liver tissue T4 metabolism base rate constant (1/s)") # footnote u, k26 = a1 * k26base / fuT4LT
    cl_rest_of_body_efflux_t4_base <- fixed(0.00141)
    label("RB tissue T4 efflux base rate constant (L/s)") # footnote p/w, k28 = k28base / fuT4RBT
    cl_rest_of_body_efflux_t3_base <- fixed(8.9e-4)
    label("RB tissue T3 efflux base rate constant (L/s)") # footnote r/x, k29 = k29base / fuT3RBT
    cl_liver_efflux_t4_base <- fixed(2.786e-4)
    label("Liver tissue T4 efflux base rate constant (L/s)") # footnote y, k30 = k30base / fuT4LT
    cl_liver_efflux_t3_base <- fixed(1.9688e-3)
    label("Liver tissue T3 efflux base rate constant (L/s)") # footnote z, k31 = k31base / fuT3LT
    kmet_rest_of_body_t3_base <- fixed(6.3349e-6)
    label("RB tissue T3 metabolism base rate constant (1/s)") # footnote bb, k33 = k33base / fuT3RBT
    kmet_liver_t3_base <- fixed(3.4229e-5)
    label("Liver tissue T3 metabolism base rate constant (1/s)") # footnote dd, k35 = k35base / fuT3LT
    # --- Endocrine-disrupting chemical X (inert by default) ---------------
    # X binds TBG and TTR with the same affinities as T4; production (k36) and
    # clearance (k37) set >0 for an exposure scenario. Default = no X.
    kdxttr <- fixed(5000)
    label("X-TTR dissociation constant (pM)") # MATLAB CMD param.kdXTTR (same as KdT4TTR)
    kdxtbg <- fixed(60)
    label("X-TBG dissociation constant (pM)") # MATLAB CMD param.kdXTBG (same as KdT4TBG)
    r_xb <- fixed(0)
    label("X zero-order production rate in Body Blood (pmol/s)") # 0 = no EDC
    kel_xb <- fixed(0)
    label("X first-order clearance rate in Body Blood (1/s)") # 0 = no EDC
    koff_x_ttr <- fixed(0)
    label("X-TTR dissociation rate constant (1/s)") # set e.g. 0.0832 for a TTR-binding EDC
    koff_x_tbg <- fixed(0)
    label("X-TBG dissociation rate constant (1/s)") # set e.g. 0.018 for a TBG-binding EDC
  })

  model({
    # =====================================================================
    # Derived physiological quantities (MATLAB TH_PBK_Nonspatial_CMD.m)
    # =====================================================================
    QRBC <- 1 - fq_thyroid - fq_liver # Table S1, QRBC = 1 - QTC - QLC
    VRBC <- 0.91 - fvol_thyroid - fvol_liver - fvol_plasma # Table S1, VRBC = 0.91 - VTC - VLC - VPC
    QC <- 15 * bw^0.74 / 3600 * (1 - hct) # Table S1 footnote a, plasma cardiac output (L/s)
    QT <- fq_thyroid * QC # plasma flow to Thyroid (L/s)
    QL <- fq_liver * QC # plasma flow to Liver (L/s)
    QRB <- QRBC * QC # plasma flow to RB (L/s)
    VPtot <- fvol_plasma * bw # total plasma volume (L)
    VT <- fvol_thyroid * bw # thyroid tissue volume (L)
    VRB <- VRBC * bw # RB tissue volume (L)
    VL <- fvol_liver * bw # liver tissue volume (L)
    VTB <- VT * fvasc_thyroid * (1 - hct) # thyroid blood plasma volume (L)
    VRBB <- VRB * vrbbc * (1 - hct) # RB blood plasma volume (L)
    VRBT <- VRB * (1 - vrbbc) # RB tissue-proper volume (L)
    VLB <- VL * fvasc_liver * (1 - hct) # liver blood plasma volume (L)
    VLT <- VL * (1 - fvasc_liver) # liver tissue-proper volume (L)
    VB <- VPtot - VTB - VRBB - VLB # Body Blood plasma volume (L)

    # Total binding-protein amounts (pmol) = concentration x total plasma volume
    TBGtot <- tbg_conc_total * VPtot
    TTRtot <- ttr_conc_total * VPtot
    ALBtot <- alb_conc_total * VPtot

    # Association rate constants (1/pM/s): k_on = k_off / Kd
    kon_t4_tbg <- koff_t4_tbg / kdt4tbg
    kon_t4_ttr <- koff_t4_ttr / kdt4ttr
    kon_t4_albumin <- koff_t4_albumin / kdt4alb
    kon_t3_tbg <- koff_t3_tbg / kdt3tbg
    kon_t3_ttr <- koff_t3_ttr / kdt3ttr
    kon_t3_albumin <- koff_t3_albumin / kdt3alb

    # Thyroidal T3 production (footnote q): k22 = k20/14
    ksyn_thyroid_t3 <- ksyn_thyroid_t4 / 14

    # Tissue metabolism/conversion/efflux constants (Table S1 footnotes).
    # Written as <base>/fu * (split); fu cancels against the *fu factors in the
    # rate laws below, so the choice of fu is immaterial.
    kmet_rest_of_body_t4_t3 <- kmet_rest_of_body_t4_base / fu_rest_of_body_t4 * fm_other_t4_t3
    kmet_rest_of_body_t4_other <- kmet_rest_of_body_t4_base / fu_rest_of_body_t4 * (1 - fm_other_t4_t3)
    kmet_liver_t4_t3 <- kmet_liver_t4_base / fu_liver_t4 * fm_liver_t4_t3
    kmet_liver_t4_other <- kmet_liver_t4_base / fu_liver_t4 * (1 - fm_liver_t4_t3)
    cl_rest_of_body_efflux_t4 <- cl_rest_of_body_efflux_t4_base / fu_rest_of_body_t4
    cl_rest_of_body_efflux_t3 <- cl_rest_of_body_efflux_t3_base / fu_rest_of_body_t3
    cl_liver_efflux_t4 <- cl_liver_efflux_t4_base / fu_liver_t4
    cl_liver_efflux_t3 <- cl_liver_efflux_t3_base / fu_liver_t3
    kmet_rest_of_body_t3 <- kmet_rest_of_body_t3_base / fu_rest_of_body_t3
    kmet_liver_t3 <- kmet_liver_t3_base / fu_liver_t3

    # EDC X association rate constants
    kon_x_ttr <- koff_x_ttr / kdxttr
    kon_x_tbg <- koff_x_tbg / kdxtbg

    # =====================================================================
    # Algebraic Liver-blood free binding proteins (Table S4, Derived
    # Variables): total binding-protein mass conservation closes the system.
    # =====================================================================
    TBGL <- (TBGtot - (TBGB + T4TBGB + T3TBGB + XTBGB) * VB - (TBGT + T4TBGT + T3TBGT + XTBGT) * VTB - (TBGRB + T4TBGRB + T3TBGRB + XTBGRB) * VRBB - (T4TBGL + T3TBGL + XTBGL) * VLB) / VLB
    TTRL <- (TTRtot - (TTRB + T4TTRB + T3TTRB + XTTRB) * VB - (TTRT + T4TTRT + T3TTRT + XTTRT) * VTB - (TTRRB + T4TTRRB + T3TTRRB + XTTRRB) * VRBB - (T4TTRL + T3TTRL + XTTRL) * VLB) / VLB
    ALBL <- (ALBtot - (ALBB + T4ALBB + T3ALBB) * VB - (ALBT + T4ALBT + T3ALBT) * VTB - (ALBRB + T4ALBRB + T3ALBRB) * VRBB - (T4ALBL + T3ALBL) * VLB) / VLB

    # =====================================================================
    # Initial conditions (MATLAB CMD init.*). Free THs start at their targeted
    # plasma levels; free TBG/TTR/ALB start entirely in Body Blood; all bound
    # and EDC species start at 0. The system is run to steady state.
    # =====================================================================
    fT4B(0) <- 15 # Table S2, targeted free T4 = 15 pM
    fT3B(0) <- 5 # Table S2, targeted free T3 = 5 pM
    fT4T(0) <- 15
    fT3T(0) <- 5
    fT4RB(0) <- 15
    fT3RB(0) <- 5
    fT4L(0) <- 15
    fT3L(0) <- 5
    TBGB(0) <- TBGtot / VB # all free TBG placed in Body Blood at t0
    TTRB(0) <- TTRtot / VB # all free TTR placed in Body Blood at t0
    ALBB(0) <- ALBtot / VB # all free ALB placed in Body Blood at t0

    # =====================================================================
    # ODEs (Table S4 / TH_PBK_Nonspatial_ODE.m). Blood (sub)compartment
    # species: reversible binding + venous/arterial convective exchange.
    # =====================================================================
    # --- Body Blood ---
    d/dt(fT4B) <- -kon_t4_tbg * fT4B * TBGB + koff_t4_tbg * T4TBGB - kon_t4_ttr * fT4B * TTRB + koff_t4_ttr * T4TTRB - kon_t4_albumin * fT4B * ALBB + koff_t4_albumin * T4ALBB + (fT4T * QT + fT4RB * QRB + fT4L * QL - fT4B * QC) / VB
    d/dt(T4TBGB) <- kon_t4_tbg * fT4B * TBGB - koff_t4_tbg * T4TBGB + (T4TBGT * QT + T4TBGRB * QRB + T4TBGL * QL - T4TBGB * QC) / VB
    d/dt(T4TTRB) <- kon_t4_ttr * fT4B * TTRB - koff_t4_ttr * T4TTRB + (T4TTRT * QT + T4TTRRB * QRB + T4TTRL * QL - T4TTRB * QC) / VB
    d/dt(T4ALBB) <- kon_t4_albumin * fT4B * ALBB - koff_t4_albumin * T4ALBB + (T4ALBT * QT + T4ALBRB * QRB + T4ALBL * QL - T4ALBB * QC) / VB
    d/dt(fT3B) <- -kon_t3_tbg * fT3B * TBGB + koff_t3_tbg * T3TBGB - kon_t3_ttr * fT3B * TTRB + koff_t3_ttr * T3TTRB - kon_t3_albumin * fT3B * ALBB + koff_t3_albumin * T3ALBB + (fT3T * QT + fT3RB * QRB + fT3L * QL - fT3B * QC) / VB
    d/dt(T3TBGB) <- kon_t3_tbg * fT3B * TBGB - koff_t3_tbg * T3TBGB + (T3TBGT * QT + T3TBGRB * QRB + T3TBGL * QL - T3TBGB * QC) / VB
    d/dt(T3TTRB) <- kon_t3_ttr * fT3B * TTRB - koff_t3_ttr * T3TTRB + (T3TTRT * QT + T3TTRRB * QRB + T3TTRL * QL - T3TTRB * QC) / VB
    d/dt(T3ALBB) <- kon_t3_albumin * fT3B * ALBB - koff_t3_albumin * T3ALBB + (T3ALBT * QT + T3ALBRB * QRB + T3ALBL * QL - T3ALBB * QC) / VB
    d/dt(TBGB) <- -kon_t4_tbg * fT4B * TBGB + koff_t4_tbg * T4TBGB - kon_t3_tbg * fT3B * TBGB + koff_t3_tbg * T3TBGB - kon_x_tbg * XB * TBGB + koff_x_tbg * XTBGB + (TBGT * QT + TBGRB * QRB + TBGL * QL - TBGB * QC) / VB
    d/dt(TTRB) <- -kon_t4_ttr * fT4B * TTRB + koff_t4_ttr * T4TTRB - kon_t3_ttr * fT3B * TTRB + koff_t3_ttr * T3TTRB - kon_x_ttr * XB * TTRB + koff_x_ttr * XTTRB + (TTRT * QT + TTRRB * QRB + TTRL * QL - TTRB * QC) / VB
    d/dt(ALBB) <- -kon_t4_albumin * fT4B * ALBB + koff_t4_albumin * T4ALBB - kon_t3_albumin * fT3B * ALBB + koff_t3_albumin * T3ALBB + (ALBT * QT + ALBRB * QRB + ALBL * QL - ALBB * QC) / VB

    # --- Thyroid blood (k20/k22 = zero-order thyroidal T4/T3 release) ---
    d/dt(fT4T) <- -kon_t4_tbg * fT4T * TBGT + koff_t4_tbg * T4TBGT - kon_t4_ttr * fT4T * TTRT + koff_t4_ttr * T4TTRT - kon_t4_albumin * fT4T * ALBT + koff_t4_albumin * T4ALBT + ksyn_thyroid_t4 / VTB + (fT4B - fT4T) * QT / VTB
    d/dt(T4TBGT) <- kon_t4_tbg * fT4T * TBGT - koff_t4_tbg * T4TBGT + (T4TBGB - T4TBGT) * QT / VTB
    d/dt(T4TTRT) <- kon_t4_ttr * fT4T * TTRT - koff_t4_ttr * T4TTRT + (T4TTRB - T4TTRT) * QT / VTB
    d/dt(T4ALBT) <- kon_t4_albumin * fT4T * ALBT - koff_t4_albumin * T4ALBT + (T4ALBB - T4ALBT) * QT / VTB
    d/dt(fT3T) <- -kon_t3_tbg * fT3T * TBGT + koff_t3_tbg * T3TBGT - kon_t3_ttr * fT3T * TTRT + koff_t3_ttr * T3TTRT - kon_t3_albumin * fT3T * ALBT + koff_t3_albumin * T3ALBT + ksyn_thyroid_t3 / VTB + (fT3B - fT3T) * QT / VTB
    d/dt(T3TBGT) <- kon_t3_tbg * fT3T * TBGT - koff_t3_tbg * T3TBGT + (T3TBGB - T3TBGT) * QT / VTB
    d/dt(T3TTRT) <- kon_t3_ttr * fT3T * TTRT - koff_t3_ttr * T3TTRT + (T3TTRB - T3TTRT) * QT / VTB
    d/dt(T3ALBT) <- kon_t3_albumin * fT3T * ALBT - koff_t3_albumin * T3ALBT + (T3ALBB - T3ALBT) * QT / VTB
    d/dt(TBGT) <- -kon_t4_tbg * fT4T * TBGT + koff_t4_tbg * T4TBGT - kon_t3_tbg * fT3T * TBGT + koff_t3_tbg * T3TBGT - kon_x_tbg * XT * TBGT + koff_x_tbg * XTBGT + (TBGB - TBGT) * QT / VTB
    d/dt(TTRT) <- -kon_t4_ttr * fT4T * TTRT + koff_t4_ttr * T4TTRT - kon_t3_ttr * fT3T * TTRT + koff_t3_ttr * T3TTRT - kon_x_ttr * XT * TTRT + koff_x_ttr * XTTRT + (TTRB - TTRT) * QT / VTB
    d/dt(ALBT) <- -kon_t4_albumin * fT4T * ALBT + koff_t4_albumin * T4ALBT - kon_t3_albumin * fT3T * ALBT + koff_t3_albumin * T3ALBT + (ALBB - ALBT) * QT / VTB

    # --- RB blood (k21/k28 = T4 influx/efflux, k23/k29 = T3 influx/efflux) ---
    d/dt(fT4RB) <- -kon_t4_tbg * fT4RB * TBGRB + koff_t4_tbg * T4TBGRB - kon_t4_ttr * fT4RB * TTRRB + koff_t4_ttr * T4TTRRB - kon_t4_albumin * fT4RB * ALBRB + koff_t4_albumin * T4ALBRB + (-cl_rest_of_body_influx_t4 * fT4RB + cl_rest_of_body_efflux_t4 * T4RBT * fu_rest_of_body_t4) / VRBB + (fT4B - fT4RB) * QRB / VRBB
    d/dt(T4TBGRB) <- kon_t4_tbg * fT4RB * TBGRB - koff_t4_tbg * T4TBGRB + (T4TBGB - T4TBGRB) * QRB / VRBB
    d/dt(T4TTRRB) <- kon_t4_ttr * fT4RB * TTRRB - koff_t4_ttr * T4TTRRB + (T4TTRB - T4TTRRB) * QRB / VRBB
    d/dt(T4ALBRB) <- kon_t4_albumin * fT4RB * ALBRB - koff_t4_albumin * T4ALBRB + (T4ALBB - T4ALBRB) * QRB / VRBB
    d/dt(fT3RB) <- -kon_t3_tbg * fT3RB * TBGRB + koff_t3_tbg * T3TBGRB - kon_t3_ttr * fT3RB * TTRRB + koff_t3_ttr * T3TTRRB - kon_t3_albumin * fT3RB * ALBRB + koff_t3_albumin * T3ALBRB + (-cl_rest_of_body_influx_t3 * fT3RB + cl_rest_of_body_efflux_t3 * T3RBT * fu_rest_of_body_t3) / VRBB + (fT3B - fT3RB) * QRB / VRBB
    d/dt(T3TBGRB) <- kon_t3_tbg * fT3RB * TBGRB - koff_t3_tbg * T3TBGRB + (T3TBGB - T3TBGRB) * QRB / VRBB
    d/dt(T3TTRRB) <- kon_t3_ttr * fT3RB * TTRRB - koff_t3_ttr * T3TTRRB + (T3TTRB - T3TTRRB) * QRB / VRBB
    d/dt(T3ALBRB) <- kon_t3_albumin * fT3RB * ALBRB - koff_t3_albumin * T3ALBRB + (T3ALBB - T3ALBRB) * QRB / VRBB
    d/dt(TBGRB) <- -kon_t4_tbg * fT4RB * TBGRB + koff_t4_tbg * T4TBGRB - kon_t3_tbg * fT3RB * TBGRB + koff_t3_tbg * T3TBGRB - kon_x_tbg * XRB * TBGRB + koff_x_tbg * XTBGRB + (TBGB - TBGRB) * QRB / VRBB
    d/dt(TTRRB) <- -kon_t4_ttr * fT4RB * TTRRB + koff_t4_ttr * T4TTRRB - kon_t3_ttr * fT3RB * TTRRB + koff_t3_ttr * T3TTRRB - kon_x_ttr * XRB * TTRRB + koff_x_ttr * XTTRRB + (TTRB - TTRRB) * QRB / VRBB
    d/dt(ALBRB) <- -kon_t4_albumin * fT4RB * ALBRB + koff_t4_albumin * T4ALBRB - kon_t3_albumin * fT3RB * ALBRB + koff_t3_albumin * T3ALBRB + (ALBB - ALBRB) * QRB / VRBB
    # RB tissue proper: free-fraction-scaled influx/efflux, T4->T3 conversion and clearance
    d/dt(T4RBT) <- (cl_rest_of_body_influx_t4 * fT4RB - cl_rest_of_body_efflux_t4 * T4RBT * fu_rest_of_body_t4) / VRBT - kmet_rest_of_body_t4_t3 * T4RBT * fu_rest_of_body_t4 - kmet_rest_of_body_t4_other * T4RBT * fu_rest_of_body_t4
    d/dt(T3RBT) <- (cl_rest_of_body_influx_t3 * fT3RB - cl_rest_of_body_efflux_t3 * T3RBT * fu_rest_of_body_t3) / VRBT + kmet_rest_of_body_t4_t3 * T4RBT * fu_rest_of_body_t4 - kmet_rest_of_body_t3 * T3RBT * fu_rest_of_body_t3

    # --- Liver blood (k25/k30 = T4 influx/efflux, k27/k31 = T3 influx/efflux) ---
    d/dt(fT4L) <- -kon_t4_tbg * fT4L * TBGL + koff_t4_tbg * T4TBGL - kon_t4_ttr * fT4L * TTRL + koff_t4_ttr * T4TTRL - kon_t4_albumin * fT4L * ALBL + koff_t4_albumin * T4ALBL + (-cl_liver_influx_t4 * fT4L + cl_liver_efflux_t4 * T4LT * fu_liver_t4) / VLB + (fT4B - fT4L) * QL / VLB
    d/dt(T4TBGL) <- kon_t4_tbg * fT4L * TBGL - koff_t4_tbg * T4TBGL + (T4TBGB - T4TBGL) * QL / VLB
    d/dt(T4TTRL) <- kon_t4_ttr * fT4L * TTRL - koff_t4_ttr * T4TTRL + (T4TTRB - T4TTRL) * QL / VLB
    d/dt(T4ALBL) <- kon_t4_albumin * fT4L * ALBL - koff_t4_albumin * T4ALBL + (T4ALBB - T4ALBL) * QL / VLB
    d/dt(fT3L) <- -kon_t3_tbg * fT3L * TBGL + koff_t3_tbg * T3TBGL - kon_t3_ttr * fT3L * TTRL + koff_t3_ttr * T3TTRL - kon_t3_albumin * fT3L * ALBL + koff_t3_albumin * T3ALBL + (-cl_liver_influx_t3 * fT3L + cl_liver_efflux_t3 * T3LT * fu_liver_t3) / VLB + (fT3B - fT3L) * QL / VLB
    d/dt(T3TBGL) <- kon_t3_tbg * fT3L * TBGL - koff_t3_tbg * T3TBGL + (T3TBGB - T3TBGL) * QL / VLB
    d/dt(T3TTRL) <- kon_t3_ttr * fT3L * TTRL - koff_t3_ttr * T3TTRL + (T3TTRB - T3TTRL) * QL / VLB
    d/dt(T3ALBL) <- kon_t3_albumin * fT3L * ALBL - koff_t3_albumin * T3ALBL + (T3ALBB - T3ALBL) * QL / VLB
    # Liver tissue proper
    d/dt(T4LT) <- (cl_liver_influx_t4 * fT4L - cl_liver_efflux_t4 * T4LT * fu_liver_t4) / VLT - kmet_liver_t4_t3 * T4LT * fu_liver_t4 - kmet_liver_t4_other * T4LT * fu_liver_t4
    d/dt(T3LT) <- (cl_liver_influx_t3 * fT3L - cl_liver_efflux_t3 * T3LT * fu_liver_t3) / VLT + kmet_liver_t4_t3 * T4LT * fu_liver_t4 - kmet_liver_t3 * T3LT * fu_liver_t3

    # --- EDC X and X-TTR species ---
    d/dt(XB) <- r_xb / VB - kel_xb * XB - kon_x_ttr * XB * TTRB - kon_x_tbg * XB * TBGB + koff_x_ttr * XTTRB + koff_x_tbg * XTBGB + (XT * QT + XRB * QRB + XL * QL - XB * QC) / VB
    d/dt(XTTRB) <- kon_x_ttr * XB * TTRB - koff_x_ttr * XTTRB + (XTTRT * QT + XTTRRB * QRB + XTTRL * QL - XTTRB * QC) / VB
    d/dt(XT) <- -kon_x_ttr * XT * TTRT - kon_x_tbg * XT * TBGT + koff_x_ttr * XTTRT + koff_x_tbg * XTBGT + (XB - XT) * QT / VTB
    d/dt(XTTRT) <- kon_x_ttr * XT * TTRT - koff_x_ttr * XTTRT + (XTTRB - XTTRT) * QT / VTB
    d/dt(XRB) <- -kon_x_ttr * XRB * TTRRB - kon_x_tbg * XRB * TBGRB + koff_x_ttr * XTTRRB + koff_x_tbg * XTBGRB + (XB - XRB) * QRB / VRBB
    d/dt(XTTRRB) <- kon_x_ttr * XRB * TTRRB - koff_x_ttr * XTTRRB + (XTTRB - XTTRRB) * QRB / VRBB
    d/dt(XL) <- -kon_x_ttr * XL * TTRL - kon_x_tbg * XL * TBGL + koff_x_ttr * XTTRL + koff_x_tbg * XTBGL + (XB - XL) * QL / VLB
    d/dt(XTTRL) <- kon_x_ttr * XL * TTRL - koff_x_ttr * XTTRL + (XTTRB - XTTRL) * QL / VLB
    # --- X-TBG species ---
    d/dt(XTBGB) <- kon_x_tbg * XB * TBGB - koff_x_tbg * XTBGB + (XTBGT * QT + XTBGRB * QRB + XTBGL * QL - XTBGB * QC) / VB
    d/dt(XTBGT) <- kon_x_tbg * XT * TBGT - koff_x_tbg * XTBGT + (XTBGB - XTBGT) * QT / VTB
    d/dt(XTBGRB) <- kon_x_tbg * XRB * TBGRB - koff_x_tbg * XTBGRB + (XTBGB - XTBGRB) * QRB / VRBB
    d/dt(XTBGL) <- kon_x_tbg * XL * TBGL - koff_x_tbg * XTBGL + (XTBGB - XTBGL) * QL / VLB

    # =====================================================================
    # Derived outputs (plasma and tissue totals used for validation)
    # =====================================================================
    T4_blood_total <- fT4B + T4TBGB + T4TTRB + T4ALBB # total T4 in Body Blood (pM)
    T3_blood_total <- fT3B + T3TBGB + T3TTRB + T3ALBB # total T3 in Body Blood (pM)
    T4_blood_unbound <- fT4B # free T4 in Body Blood (pM)
    T3_blood_unbound <- fT3B # free T3 in Body Blood (pM)
    T4_liver_tissue <- T4LT # total T4 in Liver tissue proper (pM)
    T3_liver_tissue <- T3LT # total T3 in Liver tissue proper (pM)
    T4_RB_tissue <- T4RBT # total T4 in RB tissue proper (pM)
    T3_RB_tissue <- T3RBT # total T3 in RB tissue proper (pM)
    # Whole-body (extrathyroidal) T4 and T3 amounts (pmol); thyroid tissue is
    # not a modelled state, so these are the extrathyroidal totals (AT4WB/AT3WB
    # of Table S3) used for the mass-balance half-life check.
    AT4_body <- (fT4B + T4TBGB + T4TTRB + T4ALBB) * VB + (fT4T + T4TBGT + T4TTRT + T4ALBT) * VTB + (fT4RB + T4TBGRB + T4TTRRB + T4ALBRB) * VRBB + (fT4L + T4TBGL + T4TTRL + T4ALBL) * VLB + T4LT * VLT + T4RBT * VRBT
    AT3_body <- (fT3B + T3TBGB + T3TTRB + T3ALBB) * VB + (fT3T + T3TBGT + T3TTRT + T3ALBT) * VTB + (fT3RB + T3TBGRB + T3TTRRB + T3ALBRB) * VRBB + (fT3L + T3TBGL + T3TTRL + T3ALBL) * VLB + T3LT * VLT + T3RBT * VRBT
    # Total T3 production rate (pmol/s): thyroidal + peripheral T4->T3 conversion
    T3prod_total <- ksyn_thyroid_t3 + kmet_rest_of_body_t4_t3 * T4RBT * fu_rest_of_body_t4 * VRBT + kmet_liver_t4_t3 * T4LT * fu_liver_t4 * VLT
  })
}
