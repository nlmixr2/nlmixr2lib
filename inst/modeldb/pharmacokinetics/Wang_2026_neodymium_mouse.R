# =====================================================================
# WIP -- HELD -- DO NOT MERGE / DO NOT SHIP
# ---------------------------------------------------------------------
# This is a work-in-progress draft, committed to preserve a fully
# verified extraction while the model is HELD pending author
# correspondence. It is NOT a finished model and MUST NOT be built into
# the registry or merged into a release.
#
# Blocker: `kp_rob` -- the rest-of-body tissue-to-plasma partition
# coefficient -- appears in BOTH the plasma sink term and the
# rest-of-body ODE (verified against the S1.7 equation images) but is
# reported NOWHERE on disk (absent from the main text, Table 1,
# Table S3, Table S4, Table S10 and Table S13), is not derivable
# (rest-of-body is an unmeasured lumped compartment, so it cannot be
# back-solved from the steady-state tissue:plasma ratios that fixed the
# other three Kp values), and its only possible source -- the
# "previously validated mouse PBPK model" cited in S1.1 -- is a literal
# placeholder "(reference)" with no identifiable citation (the code repo
# is also marked "(Note: placeholder link)").
#
# Operator ruling 2026-12-23 (sidecar oasweep_PMC13188159 request-001,
# answer B): do NOT substitute a maintainer-chosen value (the rejected
# recommendation was kp_rob = 1); file an author query and hold the
# task. `kp_rob` below is a PARSE PLACEHOLDER only -- it is NOT from the
# paper and MUST be replaced with the author-supplied value before this
# model is validated or shipped.
#
# Other finalization items (none is the hold; see the report and the
# vignette-to-be Errata):
#   - residual-error / observation model: the paper reports a
#     deterministic PBPK with no IIV and no RUV, so the draft exposes
#     plasma and tissue concentrations as plain outputs with no error
#     model; confirm at finalization.
#   - unit consistency: dose (mg/kg x BW -> mg), vpl (L) give Cc in
#     mg/L (= ug/mL); the fu(C) numbers 150.2 / 12.5 reproduce Figure S2
#     only with C in ug/mL (the "uM" label in Table S3 is inconsistent
#     with the ug/mL x-axis); the validation tissue data (Figures S4/S8)
#     are in ug/L. Reconcile the 1000x scale at finalization.
#   - fu(C): the published "pragmatic empirical" single-site form does
#     not reproduce the claimed U-shape (Figure S2 shows a monotonic
#     curve missing the 1 and 100 ug/mL points); encoded as published.
#   - human sibling: Wang_2026_neodymium_human.R carries the same
#     structure with Table S13 human physiology and allometric scaling.
# =====================================================================

Wang_2026_neodymium_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, C57BL/6J). WIP/HELD -- NOT FINAL.",
    "Perfusion-limited whole-body PBPK (5 compartments: plasma, liver,",
    "kidney, brain, rest of body) for neodymium (from neodymium nitrate,",
    "Nd(NO3)3) after a single oral dose. Each tissue is well-mixed and",
    "venous-equilibrium (perfusion-limited). Renal clearance leaves",
    "plasma and hepatic clearance leaves liver, both of unbound drug;",
    "plasma protein binding (fu) is concentration-dependent. Deterministic:",
    "the paper reports no between-subject or residual variability. HELD on",
    "the unreported rest-of-body partition coefficient kp_rob (see header).",
    sep = " "
  )
  reference <- paste(
    "Wang N, Leng J, Zhang HM, Xu J, Qian KL, Chang XL, Sun NN, Xiao P,",
    "Hong XY, Lu DS. An Integrated AIVIVE-PBPK-QIVIVE Framework with HTTK",
    "Validation for Probabilistic Risk Assessment of Neodymium Nitrate.",
    "Chem Res Toxicol. 2026. doi:10.1021/acs.chemrestox.6c00103.",
    "PMID 42083101; PMCID PMC13188159.",
    "ODEs: Supporting Information S1.7 (equation images). Physiology:",
    "Table S13 (Brown et al. 1997). Partition coefficients: Table 1 /",
    "Table S10. Clearances / absorption: Table S4. fu(C): S1.5 / Table S3.",
    sep = " "
  )
  vignette <- "Wang_2026_neodymium"
  paper_specific_parameters <- c(
    "vpl",
    "f_abs"
  )

  units <- list(
    time = "h",
    dosing = "mg (single oral dose of neodymium; amount = mg/kg x body weight)",
    concentration = "mg/L (plasma); tissue concentrations are mg/L of tissue"
  )

  population <- list(
    species = "mouse (C57BL/6J, male)",
    n_subjects = NA_integer_,
    age_range = "8-10 weeks",
    weight_range = "22-25 g",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "single oral gavage 344, 688, 1375 mg/kg neodymium nitrate (PBPK validated at 688 and 1375 mg/kg; 688 was the lowest dose with tissue concentrations above ICP-MS LOD)",
    notes = paste(
      "Deterministic PBPK fit to a mouse oral tissue-distribution study",
      "(plasma, liver, kidney, brain; n=6 per time point at 0.083-24 h).",
      "No IIV and no residual error are reported. The partition",
      "coefficients were estimated from steady-state tissue:plasma ratios",
      "in the animal study. HELD: the rest-of-body partition coefficient",
      "kp_rob is reported nowhere on disk (see file header).",
      sep = " "
    )
  )

  ini({
    # ---- physiological volumes (L), mouse -- Table S13 (Brown et al. 1997)
    bw <- fixed(0.025)
    label("Body weight (kg)")  # Table S13, mouse body weight 0.025 kg (also Table S4 BW_mouse Normal 0.025 +/- 0.003)
    vpl <- fixed(0.0012)
    label("Plasma volume (L)")  # Table S13, mouse plasma volume
    v_liver <- fixed(0.0014)
    label("Liver volume (L)")  # Table S13, mouse liver volume
    v_kidney <- fixed(0.0004)
    label("Kidney volume (L)")  # Table S13, mouse kidney volume
    v_brain <- fixed(0.0004)
    label("Brain volume (L)")  # Table S13, mouse brain volume

    # ---- cardiac output and tissue blood flows (L/h), mouse -- Table S13
    qc <- fixed(0.35)
    label("Cardiac output (L/h)")  # Table S13, mouse cardiac output
    q_liver <- fixed(0.088)
    label("Liver blood flow (L/h)")  # Table S13, mouse liver blood flow (25% of cardiac output)
    q_kidney <- fixed(0.067)
    label("Kidney blood flow (L/h)")  # Table S13, mouse kidney blood flow (19% of cardiac output)
    q_brain <- fixed(0.018)
    label("Brain blood flow (L/h)")  # Table S13, mouse brain blood flow (12% of cardiac output)

    # ---- tissue-to-plasma partition coefficients -- Table 1 / Table S10
    kp_liver <- fixed(8.2)
    label("Liver:plasma partition coefficient (unitless)")  # Table 1 / Table S10, experimental (from mouse data)
    kp_kidney <- fixed(5.6)
    label("Kidney:plasma partition coefficient (unitless)")  # Table 1 / Table S10, experimental
    kp_brain <- fixed(0.12)
    label("Brain:plasma partition coefficient (unitless)")  # Table 1 / Table S10, experimental

    # !!! HELD PLACEHOLDER -- NOT FROM PAPER -- DO NOT SHIP !!!
    # Rest-of-body:plasma partition coefficient. Reported nowhere on disk
    # and not derivable; held pending author query (operator ruling
    # 2026-12-23, sidecar request-001 = B). The value 1 below is only so
    # this WIP file parses; replace with the author-supplied value before
    # validating or shipping. See the file header.
    kp_rob <- fixed(1)
    label("Rest-of-body:plasma partition coefficient, held placeholder not from the paper (unitless)")  # UNREPORTED; held for author query, see header

    # ---- clearances (L/h/kg) -- Table S4 / Table S10
    cl_renal <- fixed(0.15)
    label("Renal clearance (L/h/kg)")  # Table S10 experimental mean 0.15 (Table S4 Monte Carlo Uniform 0.08-0.25)
    cl_hepatic <- fixed(0.10)
    label("Hepatic clearance (L/h/kg)")  # Table S4 central of the 'assumed' Monte Carlo Uniform 0.05-0.15 L/h/kg

    # ---- oral absorption -- Table S4
    f_abs <- fixed(0.8)
    label("Oral absorption (bioavailable) fraction (unitless)")  # Table S4 F_abs Triangular min 0.6 / mode 0.8 / max 1.0 (mode used)

    # ---- concentration-dependent plasma unbound fraction fu(C) -- S1.5 / Table S3
    # fu(C) = 1 / (1 + bmax_fu / (kd_fu + C)) with C = plasma concentration.
    # C is in ug/mL (= mg/L): the fit reproduces Figure S2 with C in ug/mL,
    # not uM as Table S3 labels bmax_fu / kd_fu (see header).
    bmax_fu <- fixed(150.2)
    label("fu(C) total high-affinity binding-site term, Bmax on the ug/mL scale (ug/mL)")  # Table S3A Bmax1 = 150.2 (labelled uM; used with C in ug/mL)
    kd_fu <- fixed(12.5)
    label("fu(C) dissociation term, Kd on the ug/mL scale (ug/mL)")  # Table S3A Kd1 = 12.5 (labelled uM; used with C in ug/mL)
  })

  model({
    # ---- absolute clearances (L/h): per-kg values x body weight ---------
    cl_renal_abs <- cl_renal * bw
    cl_hepatic_abs <- cl_hepatic * bw

    # ---- rest-of-body volume and flow by mass balance (S1.7) ------------
    # Vrob = BW (density ~ 1 kg/L) minus the named tissue volumes;
    # Qrob = cardiac output minus the named tissue flows.
    v_rob <- bw - vpl - v_liver - v_kidney - v_brain
    q_rob <- qc - q_liver - q_kidney - q_brain

    # ---- concentrations (amount / volume) ------------------------------
    Cpl <- central / vpl
    Cliv <- liver / v_liver
    Ckid <- kidney / v_kidney
    Cbr <- brain / v_brain
    Crob <- rob / v_rob

    # ---- concentration-dependent plasma unbound fraction (S1.5) --------
    # Published "pragmatic empirical" single-site form (does not reproduce
    # the claimed U-shape; see header). C taken as plasma concentration.
    fu <- 1 / (1 + bmax_fu / (kd_fu + Cpl))

    # ---- mass balances (S1.7 equation images, amount form) -------------
    # Plasma: perfusion-limited return from each tissue minus renal
    # clearance of unbound drug.
    d/dt(central) <- q_liver * (Cliv / kp_liver - Cpl) +
      q_kidney * (Ckid / kp_kidney - Cpl) +
      q_brain * (Cbr / kp_brain - Cpl) +
      q_rob * (Crob / kp_rob - Cpl) -
      cl_renal_abs * Cpl * fu
    # Liver: perfusion plus hepatic clearance of unbound drug.
    d/dt(liver) <- q_liver * (Cpl - Cliv / kp_liver) -
      cl_hepatic_abs * Cliv * fu / kp_liver
    d/dt(kidney) <- q_kidney * (Cpl - Ckid / kp_kidney)
    d/dt(brain) <- q_brain * (Cpl - Cbr / kp_brain)
    d/dt(rob) <- q_rob * (Cpl - Crob / kp_rob)

    # Oral dose enters plasma directly with bioavailability f_abs; the
    # paper places Dose*F/Vpl as the plasma initial condition (no
    # absorption compartment).
    f(central) <- f_abs

    # ---- outputs (deterministic; no reported residual error) -----------
    Cc <- Cpl
    Cc_liver <- Cliv
    Cc_kidney <- Ckid
    Cc_brain <- Cbr
  })
}
