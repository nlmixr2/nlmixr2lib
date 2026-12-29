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
# the rest-of-body ODE (with the largest tissue volume, 0.0216 L), it
# is load-bearing rather than cosmetic: it governs how much neodymium
# partitions into the lumped rest-of-body reservoir and materially
# affects plasma and tissue concentration-time profiles.
#
# User guidance: `kp_other` is exposed in `ini()` so users can override
# it via `rxode2::rxSolve(..., params = c(kp_other = <value>))` or a
# sensitivity sweep. Rest-of-body exposure predictions (`Cc_other`) in
# particular should NOT be trusted quantitatively until the authors
# supply the true value.
# =====================================================================

Wang_2026_neodymium_mouse_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, 5-compartment perfusion-limited).",
    "Preclinical (mouse, C57BL/6J).",
    "Five-compartment perfusion-limited PBPK model (plasma, liver,",
    "kidney, brain, rest of body) for neodymium (administered as",
    "neodymium nitrate, Nd(NO3)3) after a single oral dose.",
    "Each tissue is well-mixed and venous-equilibrium (perfusion-limited).",
    "Renal clearance leaves plasma and hepatic clearance leaves liver,",
    "both acting on unbound drug with concentration-dependent plasma",
    "protein binding fu(C). Deterministic (no IIV, no residual error).",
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
    "ODEs: Supporting Information S1.7. Physiology: Table S13 (Brown et al. 1997).",
    "Partition coefficients: Table 1 / Table S10. Clearances and oral absorption:",
    "Table S4. Nonlinear fu(C): Section S1.5 / Table S3.",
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
    species = "mouse (C57BL/6J, male)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "8-10 weeks",
    weight_range = "22-25 g (reference 0.025 kg)",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "Single oral gavage of 344, 688, and 1375 mg/kg neodymium nitrate",
      "(n = 6 per dose per time point over 0.083-24 h; PBPK validated at",
      "688 and 1375 mg/kg, as 688 mg/kg was the lowest dose yielding tissue",
      "concentrations consistently above the ICP-MS LOD of 0.01 ug/L)"
    ),
    regions = "China (Shanghai Municipal Center for Disease Control and Prevention)",
    notes = paste(
      "Deterministic mouse PBPK model (no IIV, no residual error) from Wang et al.",
      "(2026) Supporting Information S1.1, S1.5-S1.7, Table 1, Table S3, Table S4,",
      "Table S10, and Table S13. IMPORTANT ERRATA: (1) The rest-of-body:plasma",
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
      "rather than U-shaped. (3) Dosing 688 mg/kg x 0.025 kg = 17.2 mg with F = 0.8",
      "produces concentrations in mg/L numerically comparable to Figure S4's ug/L",
      "curves (a 1000-fold scale discrepancy relative to the Figure S4 y-axis label;",
      "see the validation vignette Errata).",
      sep = " "
    )
  )

  ini({
    # ---- physiological volumes (L), mouse -- Table S13 (Brown et al. 1997)
    bw       <- fixed(0.025);  label("Body weight (kg)")          # Table S13, mouse body weight (also Table S4 BW_mouse Normal 0.025 +/- 0.003 kg)
    v_plasma <- fixed(0.0012); label("Plasma volume (L)")         # Table S13, mouse plasma volume
    v_liver  <- fixed(0.0014); label("Liver volume (L)")          # Table S13, mouse liver volume
    v_kidney <- fixed(0.0004); label("Kidney volume (L)")         # Table S13, mouse kidney volume
    v_brain  <- fixed(0.0004); label("Brain volume (L)")          # Table S13, mouse brain volume

    # ---- cardiac output and tissue blood flows (L/h), mouse -- Table S13
    qc       <- fixed(0.35);   label("Cardiac output (L/h)")      # Table S13, mouse cardiac output
    q_liver  <- fixed(0.088);  label("Liver blood flow (L/h)")    # Table S13, mouse liver blood flow (~25% of cardiac output)
    q_kidney <- fixed(0.067);  label("Kidney blood flow (L/h)")   # Table S13, mouse kidney blood flow (~19% of cardiac output)
    q_brain  <- fixed(0.018);  label("Brain blood flow (L/h)")    # Table S13, mouse brain blood flow (~5.1% of mouse cardiac output; Table S13 notes 12% for human)

    # ---- tissue-to-plasma partition coefficients (unitless) -- Table 1 / Table S10
    kp_liver  <- fixed(8.2);   label("Liver:plasma partition coefficient (unitless)")  # Table 1 / Table S10, experimental from mouse tissue data (8.2 +/- 1.2)
    kp_kidney <- fixed(5.6);   label("Kidney:plasma partition coefficient (unitless)") # Table 1 / Table S10, experimental from mouse tissue data (5.6 +/- 0.9)
    kp_brain  <- fixed(0.12);  label("Brain:plasma partition coefficient (unitless)")  # Table 1 / Table S10, experimental from mouse tissue data (0.12 +/- 0.03)

    # Maintainer-chosen neutral value (NOT reported in Wang 2026 or supplements).
    # Load-bearing in plasma mass balance q_other * (Cother / kp_other - Cpl);
    # exposed here so users can override via params = c(kp_other = ...).
    # Rest-of-body predictions (Cc_other) should not be trusted quantitatively.
    kp_other  <- fixed(1);     label("Rest-of-body:plasma partition coefficient; unreported in source, maintainer-chosen neutral value (unitless)") # NOT reported in Wang 2026; maintainer-chosen neutral value = 1 (1:1 plasma equilibrium); override via params

    # ---- clearances (L/h/kg) -- Table 1 / Table S4 / Table S10
    lcl_renal   <- fixed(log(0.15)); label("Renal clearance per kg body weight (L/h/kg)")   # Table 1 / Table S10 experimental mean 0.15 +/- 0.05 (Table S4 MC Uniform 0.08-0.25)
    lcl_hepatic <- fixed(log(0.10)); label("Hepatic clearance per kg body weight (L/h/kg)") # Table S4 midpoint of assumed MC Uniform 0.05-0.15 L/h/kg

    # ---- oral absorption fraction -- Table S4
    lfdepot <- fixed(log(0.8)); label("Oral absorbed fraction (fraction)") # Table S4 F_abs Triangular min 0.6 / mode 0.8 / max 1.0 (mode used)

    # ---- concentration-dependent plasma unbound fraction fu(C) -- S1.5 / Table S3A
    # fu(C) = 1 / (1 + bmax_fu / (kd_fu + C)) with C = Cpl in mg/L (= ug/mL).
    # Table S3A labels Bmax1 and Kd1 as uM, but Figure S2 / Fig 2A / Fig 3A
    # match the equation only with C in ug/mL (= mg/L).
    bmax_fu <- fixed(150.2); label("Plasma protein binding capacity term Bmax for fu(C) (mg/L)") # S1.5 / Table S3A Bmax1 = 150.2 +/- 18.5 (labelled uM; applied on ug/mL = mg/L scale)
    kd_fu   <- fixed(12.5);  label("Plasma protein binding dissociation constant Kd for fu(C) (mg/L)") # S1.5 / Table S3A Kd1 = 12.5 +/- 2.1 (labelled uM; applied on ug/mL = mg/L scale)
  })

  model({
    # ---- back-transformed clearances and oral bioavailability ------------
    cl_renal   <- exp(lcl_renal) * bw       # L/h = (L/h/kg) * kg
    cl_hepatic <- exp(lcl_hepatic) * bw     # L/h = (L/h/kg) * kg
    fdepot     <- exp(lfdepot)

    # ---- rest-of-body volume and blood flow by mass balance (S1.7) -----
    # Vrob = BW (density 1 kg/L) minus named organ volumes (= 0.0216 L)
    # Qrob = cardiac output minus named organ flows (= 0.177 L/h)
    v_other <- bw - v_plasma - v_liver - v_kidney - v_brain
    q_other <- qc - q_liver - q_kidney - q_brain

    # ---- concentrations (mg/L = ug/mL) ---------------------------------
    Cpl    <- central / v_plasma
    Cliv   <- liver   / v_liver
    Ckid   <- kidney  / v_kidney
    Cbr    <- brain   / v_brain
    Cother <- other   / v_other

    # ---- concentration-dependent plasma unbound fraction (S1.5) --------
    # Pragmatic empirical form printed in S1.5 (strictly monotonic in Cpl;
    # does not reproduce the U-shape described in the prose; encoded as published).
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
    # S1.7 sets Cpl(0) = Dose * F / Vpl directly in plasma (no gut depot).
    f(central) <- fdepot

    # ---- outputs (deterministic; no IIV or residual error reported) ----
    Cc        <- Cpl
    Cc_liver  <- Cliv
    Cc_kidney <- Ckid
    Cc_brain  <- Cbr
    Cc_other  <- Cother
  })
}
