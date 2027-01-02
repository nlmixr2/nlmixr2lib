Park_2026_tigecycline_mouse_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, perfusion-rate-limited; Monolix 2024R1). Preclinical",
    "(mouse, C57BL/6). Base physiologically-based model of tigecycline developed",
    "by Park 2026 from pooled plasma and tissue concentration-time data after",
    "intravenous, subcutaneous and intrapulmonary-aerosol dosing in mice, to",
    "support a human inhaled-dose rationale for Mycobacterium abscessus pulmonary",
    "infection. Sixteen compartments hold CONCENTRATIONS (not amounts): venous and",
    "arterial plasma, lung tissue, lung epithelial lining fluid (ELF), heart,",
    "brain, muscle, adipose, bone, gastrointestinal tract, spleen, pancreas, liver,",
    "kidney, a lumped rest-of-body, and a subcutaneous depot. Each organ is a",
    "well-stirred blood/extravascular unit in instantaneous equilibrium; spleen,",
    "gut and pancreas drain into the liver through the portal vein, which also",
    "receives the hepatic artery. Tissue-to-plasma partitioning uses",
    "Rodgers-Rowland Kpu values scaled by the concentration-dependent unbound",
    "plasma fraction (tigecycline's atypical binding increases with concentration),",
    "with organ-specific adjustment factors estimated against the data; the lung",
    "uses a separate Imax unbound-fraction model. Elimination is split 65% hepatic",
    "/ 35% renal (FDA mass-balance). An intercompartmental clearance PSLE exchanges",
    "the unbound drug between lung tissue and ELF. The model has no between-subject",
    "variability (the mouse data were pooled into a single virtual animal); each",
    "measured matrix carries its own proportional residual error. The mouse base",
    "model is the only part reproducible from the on-disk sources; see the vignette",
    "for why the paper's rat and human scale-ups are not packaged. Companion in",
    "vitro models: Park_2026_tigecycline_invitro, Park_2026_tigecycline_invitro_media.",
    sep = " "
  )
  reference <- paste(
    "Park H, Singh A, Srivastava A, Thalluri B, Mathieu CJ, Gupta P, Pearce CM,",
    "Ali MZ, Alshiraihi IM, Maloney Norcross SE, Hickey AJ, Gonzalez-Juarrero M,",
    "Meibohm B. Dose optimization of inhaled tigecycline in humans to overcome",
    "inherent adverse events and maximize bacterial clearance using a",
    "physiologically-based pharmacokinetic modeling approach.",
    "Front Tuberc. 2026;4:1762713. doi:10.3389/ftubr.2026.1762713.",
    "PMID: 42232789. PMCID: PMC13225866.",
    "Mouse parameter estimates and proportional error terms: Table 2; mouse",
    "physiology: Supplementary Table S1 (mouse column); ODEs, partition-coefficient",
    "equations and the Mlxtran model code: Supplementary material (Model-Related",
    "Equations and Mlxtran Model Code).",
    sep = " "
  )
  vignette <- "Park_2026_tigecycline_pbpk"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  # Three administration routes supported by the base model: IV bolus into
  # venous plasma, SC into the subcutaneous depot, IPA directly into the ELF.
  dosing <- c("venous", "scdepot", "elf")

  # Non-canonical whole-body PBPK states: the subcutaneous administration
  # depot, the gastrointestinal tract, and the lumped rest-of-body.
  paper_specific_compartments <- c("scdepot", "gi", "rest")
  paper_specific_parameters <- c(
    "adj_partition_kidney",
    "adj_partition_liver",
    "adj_partition_lung",
    "f_hepatic_clearance",
    "f_intrapulmonary_aerosol"
  )

  # Every state holds a CONCENTRATION (ug/mL), as written in the authors'
  # Mlxtran code; model() therefore reads each state directly as a
  # concentration rather than dividing an amount by a volume.
  compartmentData <- list(
    venous = list(analyte = "tigecycline", units = "ug/mL", specimen = "plasma", verified = TRUE),
    arterial = list(analyte = "tigecycline", units = "ug/mL", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    elf = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    gi = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    pancreas = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    rest = list(analyte = "tigecycline", units = "ug/mL", specimen = "tissue", verified = TRUE),
    scdepot = list(analyte = "tigecycline", units = "ug/mL", specimen = "administration site", verified = TRUE)
  )

  # No covariates: species physiology enters as fixed constants, not data columns.
  covariateData <- list()

  population <- list(
    species = "mouse (C57BL/6)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_median = "0.025 kg (reference mouse body weight, Table S1)",
    disease_state = "Healthy C57BL/6 mice (Methods, in vivo pharmacokinetic studies in rodents).",
    dose_range = paste(
      "Single and repeated (QD x 5) doses of 10-100 mg/kg tigecycline;",
      "IV bolus and SC at 10 mg/kg, intrapulmonary aerosol (IPA) at 10, 50, 70",
      "and 100 mg/kg (Table 1, Experimental mouse rows)."
    ),
    regions = "University of Tennessee Health Science Center / Colorado State University, USA.",
    notes = paste(
      "Three or four mice were assigned per time point (0-24 h) without",
      "distinction of sex; one observation per animal per time point was pooled",
      "into a single concentration-time profile treated as one virtual animal, so",
      "the fit carries no between-subject variability (Methods, PBPK model",
      "development in mice). ELF concentrations were derived from",
      "bronchoalveolar-lavage fluid corrected by the urea dilution method.",
      sep = " "
    )
  )

  ini({
    # ===================================================================
    # Body size and blood (Table S1, mouse column).
    # ===================================================================
    bw <- fixed(0.025); label("Body weight (kg)") # Table S1 'Body weight' mouse = 0.025 kg
    hct <- fixed(0.45); label("Hematocrit (fraction)") # Table S1 'Hematocrit' mouse = 0.45

    # ===================================================================
    # Organ/tissue volumes (L) -- Table S1, mouse 'Organ/Tissue Volume'.
    # Venous and arterial values are plasma volumes (25%/75% split of the
    # intravascular space converted to plasma; Table S1 footnote).
    # ===================================================================
    v_venous_plasma <- fixed(0.000876563); label("Venous plasma volume (L)") # Table S1 'Venous Plasma' mouse
    v_pla <- fixed(0.000292188); label("Arterial plasma volume (L)") # Table S1 'Arterial Plasma' mouse
    v_lung <- fixed(0.0001825); label("Lung tissue volume (L)") # Table S1 'Lung' volume mouse
    v_elf <- fixed(0.0000164); label("ELF volume (L)") # Table S1 'ELF' mouse
    v_kidney <- fixed(0.0004175); label("Kidney volume (L)") # Table S1 'Kidney' volume mouse
    v_spleen <- fixed(0.0000875); label("Spleen volume (L)") # Table S1 'Spleen' volume mouse
    v_gut <- fixed(0.001055); label("GI tract volume (L)") # Table S1 'GI tract' volume mouse
    v_pancreas <- fixed(0.00015); label("Pancreas volume (L)") # Table S1 'Pancreas' volume mouse
    v_liver <- fixed(0.0013725); label("Liver volume (L)") # Table S1 'Liver' volume mouse
    v_bone <- fixed(0.00265); label("Bone volume (L)") # Table S1 'Bone' volume mouse
    v_adipose <- fixed(0.00175); label("Adipose volume (L)") # Table S1 'Adipose' volume mouse
    v_muscle <- fixed(0.0096); label("Muscle volume (L)") # Table S1 'Muscle' volume mouse
    v_brain <- fixed(0.0004125); label("Brain volume (L)") # Table S1 'Brain' volume mouse
    v_heart <- fixed(0.000125); label("Heart volume (L)") # Table S1 'Heart' volume mouse
    v_rest <- fixed(0.00602875); label("Rest-of-body volume (L)") # Table S1 'Others' volume mouse
    v_depot_subcutaneous <- fixed(0.00005); label("Subcutaneous depot volume (L)") # Mlxtran v_sc = 0.00005 L (administered volume)

    # ===================================================================
    # Organ blood (plasma) flows (L/hr) -- Table S1, mouse 'Blood flow'.
    # q_lu is the cardiac (plasma) output. q_hp is the hepatic artery; the
    # total liver flow q_li is hepatic artery + spleen + GI + pancreas.
    # ===================================================================
    qc <- fixed(0.570560419); label("Cardiac plasma output (L/h)") # Table S1 'Cardiac Output' mouse
    q_lung <- fixed(0.570560419); label("Lung blood flow (L/h)") # Table S1 'Lung' flow mouse
    q_kidney <- fixed(0.051920998); label("Kidney blood flow (L/h)") # Table S1 'Kidney' flow mouse
    q_hepatic_artery <- fixed(0.011411208); label("Hepatic artery blood flow (L/h)") # Table S1 'Hepatic artery' flow mouse
    q_spleen <- fixed(0.006418805); label("Spleen blood flow (L/h)") # Table S1 'Spleen' flow mouse
    q_gut <- fixed(0.064501855); label("GI tract blood flow (L/h)") # Table S1 'GI tract' flow mouse
    q_pancreas <- fixed(0.009528359); label("Pancreas blood flow (L/h)") # Table S1 'Pancreas' flow mouse
    q_liver <- fixed(0.091860227); label("Total liver blood flow (L/h)") # Table S1 'Liver' flow mouse (hepatic artery + portal)
    q_bone <- fixed(0.069608371); label("Bone blood flow (L/h)") # Table S1 'Bone' flow mouse
    q_adipose <- fixed(0.039939229); label("Adipose blood flow (L/h)") # Table S1 'Adipose' flow mouse
    q_muscle <- fixed(0.090719107); label("Muscle blood flow (L/h)") # Table S1 'Muscle' flow mouse
    q_brain <- fixed(0.018828494); label("Brain blood flow (L/h)") # Table S1 'Brain' flow mouse
    q_heart <- fixed(0.037656988); label("Heart blood flow (L/h)") # Table S1 'Heart' flow mouse
    q_rest <- fixed(0.170027005); label("Rest-of-body blood flow (L/h)") # Table S1 'Others' flow mouse

    # ===================================================================
    # Rodgers-Rowland unbound tissue:plasma partition coefficients Kpu
    # (Supplementary Mlxtran, 'Kpu_tissue, calculated based on RR method').
    # Pancreas is assigned the spleen value.
    # ===================================================================
    kpu_ad <- fixed(18.40); label("Adipose Kpu (unitless)") # Mlxtran Kpu_ad = 18.40
    kpu_bone <- fixed(31.12); label("Bone Kpu (unitless)") # Mlxtran Kpu_bn = 31.12
    kpu_brain <- fixed(332.7); label("Brain Kpu (unitless)") # Mlxtran Kpu_br = 332.7
    kpu_gi <- fixed(111.4); label("GI tract Kpu (unitless)") # Mlxtran Kpu_gi = 111.4
    kpu_heart <- fixed(121.5); label("Heart Kpu (unitless)") # Mlxtran Kpu_ht = 121.5
    kpu_kidney <- fixed(169.4); label("Kidney Kpu (unitless)") # Mlxtran Kpu_ki = 169.4
    kpu_liver <- fixed(150.8); label("Liver Kpu (unitless)") # Mlxtran Kpu_li = 150.8
    kpu_lung <- fixed(118.3); label("Lung Kpu (unitless)") # Mlxtran Kpu_lu = 118.3
    kpu_ms <- fixed(283.1); label("Muscle Kpu (unitless)") # Mlxtran Kpu_ms = 283.1
    kpu_sp <- fixed(96.02); label("Spleen Kpu (unitless)") # Mlxtran Kpu_sp = 96.02
    kpu_pc <- fixed(96.02); label("Pancreas Kpu (unitless)") # Mlxtran Kpu_pc = 96.02 (assigned spleen value)

    # ===================================================================
    # Concentration-dependent unbound plasma fraction and lung Imax model.
    # fu_pl = a * Cpl^b (atypical binding; a, b from the Mlxtran code);
    # fu_pl_lu = 1 - Imax * Cpl / (IC50 + Cpl) (Imax, IC50 from Supplement).
    # ===================================================================
    fu_plasma_coefficient <- fixed(0.0739); label("Unbound plasma fraction coefficient a (unitless)") # Mlxtran fu_pl = 0.0739*c_pl^(-0.373)
    fu_plasma_exponent <- fixed(-0.373); label("Unbound plasma fraction exponent b (unitless)") # Mlxtran fu_pl exponent = -0.373
    imax_lu <- fixed(0.94); label("Lung unbound-fraction Imax (unitless)") # Supplement: Imax model Imax = 0.94
    ic50_lu <- fixed(0.3); label("Lung unbound-fraction IC50 (ug/mL)") # Supplement: Imax model IC50 = 0.3 ug/mL

    # ===================================================================
    # Clearance (Supplementary Mlxtran, 'Metabolism'). Total plasma
    # clearance split into hepatic and renal fractions (FDA mass balance).
    # ===================================================================
    cl <- fixed(0.054); label("Total plasma clearance (L/h)") # Mlxtran CL_T = 0.054 L/hr (2.16 L/hr/kg x 0.025 kg)
    f_hepatic_clearance <- fixed(0.65); label("Hepatic fraction of clearance (fraction)") # Mlxtran Fh = 0.65 (FDA Clin Pharm Rev & mass balance)
    fe <- fixed(0.35); label("Renal fraction of clearance (fraction)") # Mlxtran Fr = 0.35 (FDA Clin Pharm Rev & mass balance)
    bpr <- fixed(1); label("Blood-to-plasma ratio (unitless)") # Mlxtran mo_bp = 1 (mouse)
    fu_elf <- fixed(1); label("Unbound fraction in ELF (fraction)") # Supplement: fu_elf = 1 (negligible ELF albumin)
    fdepot <- fixed(1); label("Subcutaneous bioavailability (fraction)") # Mlxtran F = 1 (SC bioavailability ~100%)

    # ===================================================================
    # Estimated structural parameters (Table 2, 'Parameter estimates').
    # ===================================================================
    lka <- log(6.46); label("SC first-order absorption rate constant (1/h)") # Table 2 ka.sc = 6.46 1/hr
    lps_le <- log(0.00095); label("Lung-ELF intercompartmental clearance PSLE (L/h)") # Table 2 PSLE = 0.00095 L/hr
    adj_partition_liver <- 0.66; label("Liver partition adjustment factor (unitless)") # Table 2 Kp.liver.adj = 0.66
    kp_sp_adj <- 0.65; label("Spleen partition adjustment factor (unitless)") # Table 2 Kp.spleen.adj = 0.65
    adj_partition_kidney <- 0.44; label("Kidney partition adjustment factor (unitless)") # Table 2 Kp.kidney.adj = 0.44
    adj_partition_lung <- 0.38; label("Lung partition adjustment factor (unitless)") # Table 2 Kp.lung.adj = 0.38
    kp_rest <- 3.34; label("Rest-of-body partition coefficient (unitless)") # Table 2 Kp.others = 3.34
    fu_lung <- 0.33; label("Unbound fraction in lung tissue (fraction)") # Table 2 fu.lung = 0.33
    f_intrapulmonary_aerosol <- 0.43; label("Bioavailability after IPA administration (fraction)") # Table 2 FIPA = 0.43

    # ===================================================================
    # Proportional residual error per measured matrix (Table 2, lower block).
    # ===================================================================
    propSd <- 0.65; label("Proportional residual error, plasma (fraction)") # Table 2 proportional error Plasma = 0.65
    propSd_Clung <- 0.90; label("Proportional residual error, lung (fraction)") # Table 2 proportional error Lung = 0.9
    propSd_Ckidney <- 0.86; label("Proportional residual error, kidney (fraction)") # Table 2 proportional error Kidney = 0.86
    propSd_Cspleen <- 0.68; label("Proportional residual error, spleen (fraction)") # Table 2 proportional error Spleen = 0.68
    propSd_Cliver <- 0.89; label("Proportional residual error, liver (fraction)") # Table 2 proportional error Liver = 0.89
    propSd_Celf <- 1.0; label("Proportional residual error, ELF (fraction)") # Table 2 proportional error ELF = 1
  })

  model({
    # Back-transform the estimated positive structural parameters.
    ka <- exp(lka)
    ps_le <- exp(lps_le)

    # Venous whole-blood volume used for the IV-dose concentration scaling
    # (the plasma compartment volume divided by the plasma fraction of blood).
    v_bl <- v_venous_plasma / (1 - hct)

    # Concentration-dependent unbound plasma fraction (tigecycline's atypical
    # binding: the unbound fraction falls as plasma concentration rises). The
    # power law exceeds 1 (unphysical) below ~1e-3 ug/mL, so it is capped at 1;
    # this guard, absent from the published Mlxtran, is what lets the IPA and SC
    # routes (which start from zero plasma) integrate instead of stalling.
    fu_plasma <- min(1, fu_plasma_coefficient * max(venous, 1e-6)^fu_plasma_exponent)
    # Lung unbound fraction, Imax model.
    fu_plasma_lung <- 1 - imax_lu * venous / (ic50_lu + venous)

    # Tissue:plasma partition coefficients. Non-eliminating/unadjusted organs
    # use fu_pl * Kpu; liver, spleen and kidney carry an estimated adjustment
    # factor; the lung uses the Imax unbound fraction; the lumped rest-of-body
    # uses a directly estimated partition coefficient.
    kp_ht <- fu_plasma * kpu_heart
    kp_br <- fu_plasma * kpu_brain
    kp_ms <- fu_plasma * kpu_ms
    kp_gi <- fu_plasma * kpu_gi
    kp_ad <- fu_plasma * kpu_ad
    kp_bn <- fu_plasma * kpu_bone
    kp_pc <- fu_plasma * kpu_pc
    kp_li <- fu_plasma * kpu_liver * adj_partition_liver
    kp_sp <- fu_plasma * kpu_sp * kp_sp_adj
    kp_ki <- fu_plasma * kpu_kidney * adj_partition_kidney
    kp_lu <- fu_plasma_lung * kpu_lung * adj_partition_lung

    # Hepatic and renal clearances (fractions of total plasma clearance).
    cl_h <- cl * f_hepatic_clearance
    cl_r <- cl * fe

    # ODE system (states are concentrations; each equation is the Mlxtran
    # amount-rate numerator divided by the compartment volume).
    d/dt(scdepot) <- -ka * scdepot
    d/dt(venous) <- (ka * scdepot * v_depot_subcutaneous +
      q_heart * (heart / kp_ht) + q_brain * (brain / kp_br) + q_muscle * (muscle / kp_ms) +
      q_adipose * (adipose / kp_ad) + q_bone * (bone / kp_bn) + q_liver * (liver / kp_li) +
      q_kidney * (kidney / kp_ki) + q_rest * (rest / kp_rest) - q_lung * venous) / v_venous_plasma
    d/dt(arterial) <- (q_lung * lung / kp_lu - qc * arterial) / v_pla
    d/dt(lung) <- (q_lung * (venous - lung / kp_lu) -
      ps_le * (fu_lung * lung - fu_elf * elf)) / v_lung
    d/dt(elf) <- (ps_le * (fu_lung * lung - fu_elf * elf)) / v_elf
    d/dt(heart) <- (q_heart * (arterial - heart / kp_ht)) / v_heart
    d/dt(brain) <- (q_brain * (arterial - brain / kp_br)) / v_brain
    d/dt(muscle) <- (q_muscle * (arterial - muscle / kp_ms)) / v_muscle
    d/dt(adipose) <- (q_adipose * (arterial - adipose / kp_ad)) / v_adipose
    d/dt(bone) <- (q_bone * (arterial - bone / kp_bn)) / v_bone
    d/dt(gi) <- (q_gut * (arterial - gi / kp_gi)) / v_gut
    d/dt(spleen) <- (q_spleen * (arterial - spleen / kp_sp)) / v_spleen
    d/dt(pancreas) <- (q_pancreas * (arterial - pancreas / kp_pc)) / v_pancreas
    d/dt(liver) <- (q_hepatic_artery * arterial + q_spleen * spleen / kp_sp + q_gut * gi / kp_gi +
      q_pancreas * pancreas / kp_pc - q_liver * liver / kp_li - cl_h * liver / kp_li) / v_liver
    d/dt(kidney) <- (q_kidney * (arterial - kidney / kp_ki) - cl_r * kidney / kp_ki) / v_kidney
    d/dt(rest) <- (q_rest * (arterial - rest / kp_rest)) / v_rest

    # Dose-to-concentration scaling (Mlxtran depot p-factors). Event-table
    # amounts are in mg/kg; multiplying by BW and dividing by the entry volume
    # (and, for IV, the blood:plasma ratio) yields a concentration increment.
    f(venous) <- bw / v_bl / bpr
    f(scdepot) <- fdepot * bw / v_depot_subcutaneous
    f(elf) <- f_intrapulmonary_aerosol * bw / v_elf

    # Observations: plasma concentration and the five measured tissue matrices.
    Cc <- venous
    Clung <- lung
    Ckidney <- kidney
    Cspleen <- spleen
    Cliver <- liver
    Celf <- elf

    Cc ~ prop(propSd)
    Clung ~ prop(propSd_Clung)
    Ckidney ~ prop(propSd_Ckidney)
    Cspleen ~ prop(propSd_Cspleen)
    Cliver ~ prop(propSd_Cliver)
    Celf ~ prop(propSd_Celf)
  })
}
