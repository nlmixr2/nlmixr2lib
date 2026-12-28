# =====================================================================
# WIP -- HELD -- DO NOT MERGE / DO NOT SHIP
# ---------------------------------------------------------------------
# Work-in-progress draft, committed to preserve a verified extraction
# while the model is HELD pending author correspondence. NOT a finished
# model; MUST NOT be built into the registry or merged.
#
# Blocker (same as the mouse sibling Wang_2026_neodymium_mouse.R):
# `kp_rob`, the rest-of-body tissue-to-plasma partition coefficient, is
# reported nowhere on disk and is not derivable. Operator ruling
# 2026-12-23 (sidecar oasweep_PMC13188159 request-001, answer B):
# file an author query and hold; do NOT substitute a maintainer-chosen
# value. `kp_rob` below is a PARSE PLACEHOLDER only.
#
# This is the human-scaled projection of the mouse model: same ODE
# structure and chemical-specific parameters (partition coefficients,
# fu(C)), with human physiology from Table S13 and allometric scaling of
# clearances (BW^0.75). The allometric clearance form below is a
# provisional finalization choice -- the paper states "body weight^0.75
# for clearances, body weight^1 for volumes" (S1.7) but gives clearances
# only as mouse per-kg values (Table S4); confirm the exact human CL
# derivation at finalization. See also the mouse file header for the
# other finalization items (residual error, unit consistency, fu(C)).
# =====================================================================

Wang_2026_neodymium_human <- function() {
  description <- paste(
    "Human-scaled projection. WIP/HELD -- NOT FINAL.",
    "Perfusion-limited whole-body PBPK (5 compartments: plasma, liver,",
    "kidney, brain, rest of body) for neodymium (from neodymium nitrate,",
    "Nd(NO3)3), scaled to a 70 kg adult from the mouse model of the same",
    "paper. Same ODE structure and chemical-specific parameters as the",
    "mouse fit; human physiology (Table S13) and allometric clearance",
    "scaling. Deterministic (no IIV, no residual error). HELD on the",
    "unreported rest-of-body partition coefficient kp_rob (see header).",
    sep = " "
  )
  reference <- paste(
    "Wang N, Leng J, Zhang HM, Xu J, Qian KL, Chang XL, Sun NN, Xiao P,",
    "Hong XY, Lu DS. An Integrated AIVIVE-PBPK-QIVIVE Framework with HTTK",
    "Validation for Probabilistic Risk Assessment of Neodymium Nitrate.",
    "Chem Res Toxicol. 2026. doi:10.1021/acs.chemrestox.6c00103.",
    "PMID 42083101; PMCID PMC13188159.",
    "ODEs: Supporting Information S1.7. Human physiology and allometric",
    "scaling: Table S13 and S1.7. Partition coefficients: Table 1 /",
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
    species = "human (scaled projection)",
    n_subjects = NA_integer_,
    age_range = "adult",
    weight_range = "70 kg (reference)",
    disease_state = "n/a (forward projection for risk assessment)",
    dose_range = "n/a (reverse-dosimetry / risk-assessment projection)",
    notes = paste(
      "Not a human fit: a forward projection of the mouse PBPK to human",
      "physiology (Table S13) with allometric scaling (volumes/flows BW^1,",
      "clearances BW^0.75; S1.7). Chemical-specific parameters (partition",
      "coefficients, fu(C)) are carried over from the mouse. HELD: the",
      "rest-of-body partition coefficient kp_rob is reported nowhere on",
      "disk (see file header).",
      sep = " "
    )
  )

  ini({
    # ---- physiological volumes (L), human -- Table S13 (Brown et al. 1997)
    bw <- fixed(70)
    label("Body weight (kg)")  # Table S13, human standard 70 kg
    vpl <- fixed(3.0)
    label("Plasma volume (L)")  # Table S13, human plasma volume
    v_liver <- fixed(1.8)
    label("Liver volume (L)")  # Table S13, human liver volume
    v_kidney <- fixed(0.3)
    label("Kidney volume (L)")  # Table S13, human kidney volume
    v_brain <- fixed(1.4)
    label("Brain volume (L)")  # Table S13, human brain volume

    # ---- cardiac output and tissue blood flows (L/h), human -- Table S13
    qc <- fixed(105)
    label("Cardiac output (L/h)")  # Table S13, human cardiac output
    q_liver <- fixed(25)
    label("Liver blood flow (L/h)")  # Table S13, human liver blood flow (25% of cardiac output)
    q_kidney <- fixed(19)
    label("Kidney blood flow (L/h)")  # Table S13, human kidney blood flow (19% of cardiac output)
    q_brain <- fixed(12)
    label("Brain blood flow (L/h)")  # Table S13, human brain blood flow (12% of cardiac output)

    # ---- tissue-to-plasma partition coefficients (chemical-specific) ----
    # Carried over from the mouse fit -- Table 1 / Table S10.
    kp_liver <- fixed(8.2)
    label("Liver:plasma partition coefficient (unitless)")  # Table 1 / Table S10, experimental (mouse data; chemical-specific, carried to human)
    kp_kidney <- fixed(5.6)
    label("Kidney:plasma partition coefficient (unitless)")  # Table 1 / Table S10, experimental
    kp_brain <- fixed(0.12)
    label("Brain:plasma partition coefficient (unitless)")  # Table 1 / Table S10, experimental

    # !!! HELD PLACEHOLDER -- NOT FROM PAPER -- DO NOT SHIP !!!
    # See header and the mouse sibling. Reported nowhere; held for author
    # query (operator ruling 2026-12-23, sidecar request-001 = B). The
    # value 1 is only so this WIP parses.
    kp_rob <- fixed(1)
    label("Rest-of-body:plasma partition coefficient, held placeholder not from the paper (unitless)")  # UNREPORTED; held for author query, see header

    # ---- clearances (mouse per-kg values; scaled allometrically below) --
    cl_renal <- fixed(0.15)
    label("Renal clearance, mouse basis (L/h/kg)")  # Table S10 experimental mean 0.15 (Table S4 Monte Carlo Uniform 0.08-0.25); scaled to human by BW^0.75
    cl_hepatic <- fixed(0.10)
    label("Hepatic clearance, mouse basis (L/h/kg)")  # Table S4 central of the 'assumed' Monte Carlo Uniform 0.05-0.15 L/h/kg; scaled to human by BW^0.75
    bw_mouse_ref <- fixed(0.025)
    label("Mouse reference body weight for allometric clearance scaling (kg)")  # Table S13 mouse BW; basis for BW^0.75 clearance scaling to human

    # ---- oral absorption -- Table S4
    f_abs <- fixed(0.8)
    label("Oral absorption (bioavailable) fraction (unitless)")  # Table S4 F_abs Triangular min 0.6 / mode 0.8 / max 1.0 (mode used)

    # ---- concentration-dependent plasma unbound fraction fu(C) ----------
    # Chemical-specific, carried from the mouse -- S1.5 / Table S3. C is in
    # ug/mL (= mg/L); see the mouse file header on the uM/ug/mL label.
    bmax_fu <- fixed(150.2)
    label("fu(C) total high-affinity binding-site term, Bmax on the ug/mL scale (ug/mL)")  # Table S3A Bmax1 = 150.2 (labelled uM; used with C in ug/mL)
    kd_fu <- fixed(12.5)
    label("fu(C) dissociation term, Kd on the ug/mL scale (ug/mL)")  # Table S3A Kd1 = 12.5 (labelled uM; used with C in ug/mL)
  })

  model({
    # ---- allometric clearances (L/h): mouse absolute CL scaled by BW^0.75
    # PROVISIONAL (see header): CL_human = CL_perkg * BW_mouse * (BW/BW_mouse)^0.75.
    cl_renal_abs <- cl_renal * bw_mouse_ref * (bw / bw_mouse_ref)^0.75
    cl_hepatic_abs <- cl_hepatic * bw_mouse_ref * (bw / bw_mouse_ref)^0.75

    # ---- rest-of-body volume and flow by mass balance (S1.7) ------------
    v_rob <- bw - vpl - v_liver - v_kidney - v_brain
    q_rob <- qc - q_liver - q_kidney - q_brain

    # ---- concentrations (amount / volume) ------------------------------
    Cpl <- central / vpl
    Cliv <- liver / v_liver
    Ckid <- kidney / v_kidney
    Cbr <- brain / v_brain
    Crob <- rob / v_rob

    # ---- concentration-dependent plasma unbound fraction (S1.5) --------
    fu <- 1 / (1 + bmax_fu / (kd_fu + Cpl))

    # ---- mass balances (S1.7 equation images, amount form) -------------
    d/dt(central) <- q_liver * (Cliv / kp_liver - Cpl) +
      q_kidney * (Ckid / kp_kidney - Cpl) +
      q_brain * (Cbr / kp_brain - Cpl) +
      q_rob * (Crob / kp_rob - Cpl) -
      cl_renal_abs * Cpl * fu
    d/dt(liver) <- q_liver * (Cpl - Cliv / kp_liver) -
      cl_hepatic_abs * Cliv * fu / kp_liver
    d/dt(kidney) <- q_kidney * (Cpl - Ckid / kp_kidney)
    d/dt(brain) <- q_brain * (Cpl - Cbr / kp_brain)
    d/dt(rob) <- q_rob * (Cpl - Crob / kp_rob)

    f(central) <- f_abs

    # ---- outputs (deterministic; no reported residual error) -----------
    Cc <- Cpl
    Cc_liver <- Cliv
    Cc_kidney <- Ckid
    Cc_brain <- Cbr
  })
}
