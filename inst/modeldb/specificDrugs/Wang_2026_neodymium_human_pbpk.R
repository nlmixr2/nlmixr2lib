# =====================================================================
# ERRATA AND PROVENANCE WARNING -- UNREPORTED REST-OF-BODY PARTITION
# COEFFICIENT (kp_other / Kprob)
# ---------------------------------------------------------------------
# The rest-of-body tissue-to-plasma partition coefficient (`kp_other`,
# denoted `Kprob` in Wang et al. 2026 Supporting Information S1.7) is
# NOT reported in Wang et al. (2026) or any of its supplements, cannot
# be back-solved because rest-of-body is an unmeasured lumped
# compartment, and its cited upstream mouse PBPK source is an
# unidentifiable placeholder "(reference)" (and the stated code
# repository is a placeholder link).
#
# The value `kp_other <- fixed(1)` below is a maintainer-chosen neutral
# value (assuming 1:1 rest-of-body-to-plasma equilibrium) and is NOT an
# author-reported value. Because `kp_other` appears directly in the
# plasma mass balance (`q_other * (Cother / kp_other - Cpl)`) and in
# the rest-of-body ODE (with the largest tissue volume, 63.5 L in a
# 70 kg adult), it is load-bearing rather than cosmetic: it governs how
# much neodymium partitions into the lumped rest-of-body reservoir and
# materially affects plasma and tissue concentration-time profiles.
#
# User guidance: `kp_other` is exposed in `ini()` so users can override
# it via `rxode2::rxSolve(..., params = c(kp_other = <value>))` or a
# sensitivity sweep. Rest-of-body exposure predictions (`Cc_other`) in
# particular should NOT be trusted quantitatively until the authors
# supply the true value.
# =====================================================================

Wang_2026_neodymium_human_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, 5-compartment perfusion-limited).",
    "Human-scaled projection (70 kg adult) from the mouse PBPK model.",
    "Five-compartment perfusion-limited PBPK model (plasma, liver,",
    "kidney, brain, rest of body) for neodymium (administered as",
    "neodymium nitrate, Nd(NO3)3) after a single oral dose, using",
    "human physiological volumes and blood flows (Table S13),",
    "allometric clearance scaling (BW^0.75 from mouse; Section S1.7),",
    "and mouse-derived chemical-specific partition coefficients and",
    "concentration-dependent plasma protein binding fu(C).",
    "Deterministic (no IIV, no residual error).",
    "NOTE: the rest-of-body partition coefficient kp_other is unreported",
    "in the paper and set to a maintainer-chosen neutral value of 1",
    "(exposed in ini() for override; see Errata/notes).",
    sep = " "
  )
  reference <- paste(
    "Wang N, Leng J, Zhang HM, Xu J, Qian KL, Chang XL, Sun NN, Xiao P,",
    "Hong XY, Lu DS. An Integrated AIVIVE-PBPK-QIVIVE Framework with HTTK",
    "Validation for Probabilistic Risk Assessment of Neodymium Nitrate.",
    "Chem Res Toxicol. 2026;39(5):993-1001. doi:10.1021/acs.chemrestox.6c00103.",
    "PMID 42083101; PMCID PMC13188159.",
    "ODEs and allometric scaling: Supporting Information S1.7. Human physiology:",
    "Table S13 (Brown et al. 1997). Partition coefficients: Table 1 / Table S10.",
    "Mouse clearances and oral absorption: Table S4. Nonlinear fu(C): S1.5 / Table S3.",
    sep = " "
  )
  vignette <- "Wang_2026_neodymium"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "neodymium", units = "mg", specimen = "plasma", verified = TRUE),
    liver   = list(analyte = "neodymium", units = "mg", specimen = "tissue", verified = TRUE),
    kidney  = list(analyte = "neodymium", units = "mg", specimen = "tissue", verified = TRUE),
    brain   = list(analyte = "neodymium", units = "mg", specimen = "tissue", verified = TRUE),
    other   = list(analyte = "neodymium", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human (allometrically scaled projection from mouse)",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult (70 kg reference adult)",
    weight_range = "70 kg (standard reference)",
    disease_state = "healthy reference adult (forward projection for risk assessment)",
    dose_range = "n/a (reverse-dosimetry / probabilistic risk-assessment projection; median HED 0.032 mg/kg/day)",
    regions = "China (Shanghai Municipal Center for Disease Control and Prevention)",
    notes = paste(
      "Forward allometric projection of Wang_2026_neodymium_mouse_pbpk to a 70 kg",
      "human adult (n_subjects = 0; not fit to human kinetic data). Human organ",
      "volumes and blood flows come from Table S13 (Brown et al. 1997); mouse renal",
      "and hepatic clearances (Table S4) are scaled allometrically as BW^0.75 per",
      "Section S1.7; partition coefficients and fu(C) are chemical-specific constants",
      "carried over from mouse. IMPORTANT ERRATA: (1) The rest-of-body:plasma",
      "partition coefficient kp_other (Kprob in S1.7) is NOT reported in Wang 2026",
      "or any of its supplements and cannot be back-solved (rest-of-body is unmeasured;",
      "the cited upstream model is a literal '(reference)' placeholder). The value",
      "kp_other = 1 is a maintainer-chosen neutral assumption (1:1 equilibrium with",
      "plasma), NOT an author value; it appears in the plasma mass balance",
      "q_other * (Cother / kp_other - Cpl) and is load-bearing, so it is exposed in",
      "ini() for user override and rest-of-body predictions (Cc_other) should not be",
      "trusted quantitatively. (2) Table S3 labels Bmax and Kd in uM, but Figure S2 /",
      "Figure 2A / Figure 3A match fu(C) = 1 / (1 + 150.2 / (12.5 + C)) only with C",
      "in ug/mL (= mg/L), which is implemented here; that empirical form is monotonic",
      "rather than U-shaped.",
      sep = " "
    )
  )

  ini({
    # ---- physiological volumes (L), human -- Table S13 (Brown et al. 1997)
    bw       <- fixed(70);  label("Body weight (kg)")            # Table S13, standard human adult 70 kg
    v_plasma <- fixed(3.0); label("Plasma volume (L)")           # Table S13, human plasma volume
    v_liver  <- fixed(1.8); label("Liver volume (L)")            # Table S13, human liver volume
    v_kidney <- fixed(0.3); label("Kidney volume (L)")           # Table S13, human kidney volume
    v_brain  <- fixed(1.4); label("Brain volume (L)")            # Table S13, human brain volume

    # ---- cardiac output and tissue blood flows (L/h), human -- Table S13
    qc       <- fixed(105); label("Cardiac output (L/h)")        # Table S13, human cardiac output
    q_liver  <- fixed(25);  label("Liver blood flow (L/h)")      # Table S13, human liver blood flow (~24% of cardiac output; Table S13 states 25%)
    q_kidney <- fixed(19);  label("Kidney blood flow (L/h)")     # Table S13, human kidney blood flow (~18% of cardiac output; Table S13 states 19%)
    q_brain  <- fixed(12);  label("Brain blood flow (L/h)")      # Table S13, human brain blood flow (~11% of cardiac output; Table S13 states 12%)

    # ---- tissue-to-plasma partition coefficients (unitless) -- Table 1 / Table S10
    kp_liver  <- fixed(8.2);  label("Liver:plasma partition coefficient (unitless)")  # Table 1 / Table S10, experimental from mouse data; carried to human
    kp_kidney <- fixed(5.6);  label("Kidney:plasma partition coefficient (unitless)") # Table 1 / Table S10, experimental from mouse data; carried to human
    kp_brain  <- fixed(0.12); label("Brain:plasma partition coefficient (unitless)")  # Table 1 / Table S10, experimental from mouse data; carried to human

    # Maintainer-chosen neutral value (NOT reported in Wang 2026 or supplements).
    # Load-bearing in plasma mass balance q_other * (Cother / kp_other - Cpl);
    # exposed here so users can override via params = c(kp_other = ...).
    # Rest-of-body predictions (Cc_other) should not be trusted quantitatively.
    kp_other  <- fixed(1);    label("Rest-of-body:plasma partition coefficient; unreported in source, maintainer-chosen neutral value (unitless)") # NOT reported in Wang 2026; maintainer-chosen neutral value = 1 (1:1 plasma equilibrium); override via params

    # ---- mouse-basis clearances and allometric scaling -- Table S4 / S1.7
    lcl_renal    <- fixed(log(0.15)); label("Mouse reference renal clearance per kg body weight (L/h/kg)")   # Table 1 / Table S10 experimental mean 0.15 +/- 0.05 (Table S4 MC Uniform 0.08-0.25); scaled to human by BW^0.75
    lcl_hepatic  <- fixed(log(0.10)); label("Mouse reference hepatic clearance per kg body weight (L/h/kg)") # Table S4 midpoint of assumed MC Uniform 0.05-0.15 L/h/kg; scaled to human by BW^0.75
    bw_mouse_ref <- fixed(0.025);     label("Mouse reference body weight for allometric clearance scaling (kg)") # Table S13 mouse body weight; basis for BW^0.75 scaling
    cov_wt_cl      <- fixed(0.75);      label("Allometric exponent for clearance scaling (unitless)")          # S1.7: 'body weight^0.75 for clearances'

    # ---- oral absorption fraction -- Table S4
    lfdepot <- fixed(log(0.8)); label("Oral absorbed fraction (fraction)") # Table S4 F_abs Triangular min 0.6 / mode 0.8 / max 1.0 (mode used)

    # ---- concentration-dependent plasma unbound fraction fu(C) -- S1.5 / Table S3A
    # Carried from mouse; C = Cpl in mg/L (= ug/mL).
    bmax_fu <- fixed(150.2); label("Plasma protein binding capacity term Bmax for fu(C) (mg/L)") # S1.5 / Table S3A Bmax1 = 150.2 +/- 18.5 (labelled uM; applied on ug/mL = mg/L scale)
    kd_fu   <- fixed(12.5);  label("Plasma protein binding dissociation constant Kd for fu(C) (mg/L)") # S1.5 / Table S3A Kd1 = 12.5 +/- 2.1 (labelled uM; applied on ug/mL = mg/L scale)
  })

  model({
    # ---- allometrically scaled human clearances (L/h) ------------------
    # S1.7: CL_human = (CL_mouse_per_kg * BW_mouse) * (BW_human / BW_mouse)^0.75
    cl_renal   <- exp(lcl_renal)   * bw_mouse_ref * (bw / bw_mouse_ref)^cov_wt_cl
    cl_hepatic <- exp(lcl_hepatic) * bw_mouse_ref * (bw / bw_mouse_ref)^cov_wt_cl
    fdepot     <- exp(lfdepot)

    # ---- rest-of-body volume and blood flow by mass balance (S1.7) -----
    # Vrob = BW (density 1 kg/L) minus named organ volumes (= 63.5 L)
    # Qrob = cardiac output minus named organ flows (= 49 L/h)
    v_other <- bw - v_plasma - v_liver - v_kidney - v_brain
    q_other <- qc - q_liver - q_kidney - q_brain

    # ---- concentrations (mg/L = ug/mL) ---------------------------------
    Cpl    <- central / v_plasma
    Cliv   <- liver   / v_liver
    Ckid   <- kidney  / v_kidney
    Cbr    <- brain   / v_brain
    Cother <- other   / v_other

    # ---- concentration-dependent plasma unbound fraction (S1.5) --------
    fu <- 1 / (1 + bmax_fu / (kd_fu + Cpl))

    # ---- mass-balance ODEs (S1.7, amount form in mg) -------------------
    d/dt(central) <- q_liver  * (Cliv   / kp_liver  - Cpl) +
      q_kidney * (Ckid   / kp_kidney - Cpl) +
      q_brain  * (Cbr    / kp_brain  - Cpl) +
      q_other  * (Cother / kp_other  - Cpl) -
      cl_renal * Cpl * fu
    d/dt(liver)   <- q_liver  * (Cpl - Cliv   / kp_liver) -
      cl_hepatic * Cliv * fu / kp_liver
    d/dt(kidney)  <- q_kidney * (Cpl - Ckid   / kp_kidney)
    d/dt(brain)   <- q_brain  * (Cpl - Cbr    / kp_brain)
    d/dt(other)   <- q_other  * (Cpl - Cother / kp_other)

    # ---- initial condition / oral bioavailability (S1.7) ---------------
    f(central) <- fdepot

    # ---- outputs (deterministic; no IIV or residual error reported) ----
    Cc        <- Cpl
    Cc_liver  <- Cliv
    Cc_kidney <- Ckid
    Cc_brain  <- Cbr
    Cc_other  <- Cother
  })
}
