Zhao_2019_chlorpyrifos_chinese_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited, five lumped compartments: GI-tract,",
    "liver, fat, richly perfused and slowly perfused tissue, with blood as",
    "the mixing compartment) toxicokinetic model for the organophosphate",
    "insecticide chlorpyrifos (CPF) in the Chinese population (Zhao et al.",
    "2019), modified from Timchalk et al. 2002. Oral CPF is absorbed first",
    "order from the GI tract (fraction absorbed fa) into the liver, where",
    "cytochrome-P450 saturably bioactivates it to the toxic oxon",
    "chlorpyrifos-oxon (CPO, Vmax1/Km1) and saturably detoxifies it to",
    "3,5,6-trichloro-2-pyridinol (TCPy) plus diethylthiophosphate (DETP,",
    "Vmax2/Km2). A parallel CPO sub-model distributes CPO through the same",
    "tissues; CPO is detoxified to TCPy plus diethylphosphate (DEP) by",
    "A-esterase (PON1) in liver (Vmax3/Km3) and blood (Vmax4/Km4). TCPy and",
    "the dialkylphosphates (DAP = DETP + DEP) are excreted first order into",
    "urine. The toxicologically key output is the blood Cmax of CPO, which",
    "the authors fed through reverse dosimetry (an external in-vitro",
    "concentration-response curve for red-blood-cell AChE inhibition, Eyer",
    "et al. 2009, NOT reproduced here) to obtain in-vivo dose-response",
    "curves. Relative to the Caucasian model, Chinese liver microsomes give",
    "slower CPF bioactivation and faster CPO detoxification, so CPO blood",
    "Cmax is 5- to 8-fold lower. Deterministic typical-value model: no IIV,",
    "no residual error; every parameter is a measured constant (fixed()).",
    "Companion file: Zhao_2019_chlorpyrifos_caucasian_pbpk. See vignette",
    "Errata.",
    sep = " "
  )
  reference <- paste(
    "Zhao S, Kamelia L, Boonpawa R, Wesseling S, Spenkelink B, Rietjens IMCM.",
    "Physiologically Based Kinetic Modeling-Facilitated Reverse Dosimetry to",
    "Predict In Vivo Red Blood Cell Acetylcholinesterase Inhibition Following",
    "Exposure to Chlorpyrifos in the Caucasian and Chinese Population.",
    "Toxicol Sci. 2019 Nov 1;172(1):86-99. doi:10.1093/toxsci/kfz134.",
    "PMID:31214721; PMCID:PMC6736452.",
    "Physiological and partition parameters Table 1 (Chinese column);",
    "kinetic parameters (Km, scaled Vmax) Table 2 (Chinese column);",
    "differential equations Supplementary Data I.",
    sep = " "
  )
  vignette <- "Zhao_2019_chlorpyrifos"

  paper_specific_compartments <- c(
    "cpf_liver",
    "cpf_fat",
    "cpf_rich",
    "cpf_slow",
    "cpf_blood",
    "cpo_liver",
    "cpo_fat",
    "cpo_rich",
    "cpo_slow",
    "cpo_blood",
    "tcpy_body",
    "tcpy_urine",
    "detp_body",
    "dep_body",
    "dap_urine"
  )

  paper_specific_parameters <- c(
    "ke_dap",
    "ke_tcpy",
    "pf_cpf",
    "pf_cpo",
    "pl_cpf",
    "pl_cpo",
    "pr_cpf",
    "pr_cpo",
    "vmax4c"
  )
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L",
    amount = "umol",
    weight = "kg"
  )

  compartmentData <- list(
    depot = list(
      analyte = "Chlorpyrifos",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    cpf_liver = list(analyte = "Chlorpyrifos", units = "umol", specimen = "tissue", verified = TRUE),
    cpf_fat = list(analyte = "Chlorpyrifos", units = "umol", specimen = "tissue", verified = TRUE),
    cpf_rich = list(analyte = "Chlorpyrifos", units = "umol", specimen = "tissue", verified = TRUE),
    cpf_slow = list(analyte = "Chlorpyrifos", units = "umol", specimen = "tissue", verified = TRUE),
    cpf_blood = list(analyte = "Chlorpyrifos", units = "umol", specimen = "whole blood", verified = TRUE),
    cpo_liver = list(analyte = "Chlorpyrifos-oxon", units = "umol", specimen = "tissue", verified = TRUE),
    cpo_fat = list(analyte = "Chlorpyrifos-oxon", units = "umol", specimen = "tissue", verified = TRUE),
    cpo_rich = list(analyte = "Chlorpyrifos-oxon", units = "umol", specimen = "tissue", verified = TRUE),
    cpo_slow = list(analyte = "Chlorpyrifos-oxon", units = "umol", specimen = "tissue", verified = TRUE),
    cpo_blood = list(analyte = "Chlorpyrifos-oxon", units = "umol", specimen = "whole blood", verified = TRUE),
    tcpy_body = list(
      analyte = "3,5,6-trichloro-2-pyridinol (TCPy)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    tcpy_urine = list(
      analyte = "3,5,6-trichloro-2-pyridinol (TCPy), cumulative urinary excretion",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    ),
    detp_body = list(
      analyte = "Diethylthiophosphate (DETP)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    dep_body = list(
      analyte = "Diethylphosphate (DEP)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    dap_urine = list(
      analyte = "Dialkylphosphate (DAP = DETP + DEP), cumulative urinary excretion",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (Chinese)",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult",
    disease_state = "healthy",
    dose_range = paste(
      "Prediction doses: oral 0.5-2 mg CPF/kg bw and up to 180 mg CPF/kg bw",
      "(matching the Caucasian predictions). No in-vivo Chinese kinetic data",
      "were available for validation; the Chinese model is evaluated by",
      "analogy to the validated Caucasian model. Doses enter the model in",
      "umol (mg CPF/kg bw * bw / 350.59 g/mol * 1000).",
      sep = " "
    ),
    regions = "China (Chinese)",
    notes = paste(
      "Deterministic PBPK, not a population fit (n_subjects = 0). Kinetic",
      "Vmax/Km for CPF bioactivation and detoxification were measured in",
      "pooled Chinese liver microsomes (20 donors, mixed gender) in the",
      "present study (Table 2). Physiological parameters are Chinese",
      "reference values (Table 1, NHFPC 2007/2014). Blood PON1 Vmax4 was",
      "scaled from a plasma-enzyme Vmax4c of 4.4 umol/h/kg^0.75 bw (measured",
      "in Caucasian plasma; Chinese plasma unavailable) by the Chinese",
      "bw^0.75; Km4 was kept unchanged. The sensitivity analysis showed",
      "blood PON1 has negligible impact on CPO Cmax (Discussion).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table 1, Chinese column. Deterministic
    # model; every value is a reference constant, so all are fixed().
    # =====================================================================
    bw <- fixed(58.5)
    label("Body weight (kg)") # Table 1, Body weight, Chinese = 58.5 kg
    qc <- fixed(327)
    label("Cardiac output (L/h)") # Table 1, Cardiac output, Chinese = 327 l/h

    # ---- tissue volumes, fraction of body weight (Table 1) --------------
    fvol_liver <- fixed(0.023)
    label("Liver volume, fraction of body weight (fraction)") # Table 1, Liver, Chinese = 2.3%
    fvol_fat <- fixed(0.184)
    label("Fat volume, fraction of body weight (fraction)") # Table 1, Fat, Chinese = 18.4%
    fvol_rich <- fixed(0.069)
    label("Richly perfused volume, fraction of body weight (fraction)") # Table 1, Rapidly perfused, Chinese = 6.9%
    fvol_slow <- fixed(0.573)
    label("Slowly perfused volume, fraction of body weight (fraction)") # Table 1, Slowly perfused, Chinese = 57.3%
    fvol_blood <- fixed(0.079)
    label("Blood volume, fraction of body weight (fraction)") # Table 1, Blood, Chinese = 7.9%

    # ---- tissue blood flows, fraction of cardiac output (Table 1) -------
    fq_liver <- fixed(0.263)
    label("Liver blood flow, fraction of cardiac output (fraction)") # Table 1, Liver, Chinese = 26.3%
    fq_fat <- fixed(0.068)
    label("Fat blood flow, fraction of cardiac output (fraction)") # Table 1, Fat, Chinese = 6.8%
    fq_rich <- fixed(0.424)
    label("Richly perfused blood flow, fraction of cardiac output (fraction)") # Table 1, Rapidly perfused, Chinese = 42.4%
    fq_slow <- fixed(0.245)
    label("Slowly perfused blood flow, fraction of cardiac output (fraction)") # Table 1, Slowly perfused, Chinese = 24.5%

    # =====================================================================
    # Tissue:blood partition coefficients -- Table 1 (clogP-derived,
    # species-independent; identical in the Caucasian model).
    # =====================================================================
    pl_cpf <- fixed(8.1)
    label("CPF liver:blood partition coefficient (unitless)") # Table 1, CPF Liver = 8.1
    pf_cpf <- fixed(142)
    label("CPF fat:blood partition coefficient (unitless)") # Table 1, CPF Fat = 142
    pr_cpf <- fixed(8.1)
    label("CPF richly perfused:blood partition coefficient (unitless)") # Table 1, CPF Rapidly perfused = 8.1
    ps_cpf <- fixed(5.2)
    label("CPF slowly perfused:blood partition coefficient (unitless)") # Table 1, CPF Slowly perfused = 5.2
    pl_cpo <- fixed(4.9)
    label("CPO liver:blood partition coefficient (unitless)") # Table 1, CPO Liver = 4.9
    pf_cpo <- fixed(119.3)
    label("CPO fat:blood partition coefficient (unitless)") # Table 1, CPO Fat = 119.3
    pr_cpo <- fixed(4.9)
    label("CPO richly perfused:blood partition coefficient (unitless)") # Table 1, CPO Rapidly perfused = 4.9
    ps_cpo <- fixed(3.3)
    label("CPO slowly perfused:blood partition coefficient (unitless)") # Table 1, CPO Slowly perfused = 3.3

    # =====================================================================
    # Hepatic Michaelis-Menten kinetics -- Table 2, Chinese column.
    # In vivo scaled Vmax in umol/h/kg liver; Km in uM (= umol/L).
    # =====================================================================
    vmax_cpf_cpo <- fixed(106)
    label("Scaled Vmax for CPF to CPO bioactivation, per kg liver (umol/h/kg)") # Table 2, scaled Vmax1, Chinese = 106
    km_cpf_cpo <- fixed(44.91)
    label("Km for CPF to CPO bioactivation in liver (uM)") # Table 2, Km1, Chinese = 44.91
    vmax_cpf_tcpy <- fixed(179)
    label("Scaled Vmax for CPF to TCPy/DETP detoxification, per kg liver (umol/h/kg)") # Table 2, scaled Vmax2, Chinese = 179
    km_cpf_tcpy <- fixed(3.16)
    label("Km for CPF to TCPy/DETP detoxification in liver (uM)") # Table 2, Km2, Chinese = 3.16
    vmax_cpo_tcpy <- fixed(214848)
    label("Scaled Vmax for CPO to TCPy/DEP detoxification, per kg liver (umol/h/kg)") # Table 2, scaled Vmax3, Chinese = 214848
    km_cpo_tcpy <- fixed(660.70)
    label("Km for CPO to TCPy/DEP detoxification in liver (uM)") # Table 2, Km3, Chinese = 660.70

    # ---- blood A-esterase (PON1) CPO hydrolysis -- Table 2 --------------
    vmax4c <- fixed(4.4)
    label("Vmax4c for blood CPO to TCPy/DEP detoxification, per bw^0.75 (umol/h/kg^0.75)") # Table 2, Vmax4c = 4.4 (both populations)
    km_cpo_blood <- fixed(75)
    label("Km, CPO to TCPy/DEP detoxification, blood (uM)") # Table 2, Km4 = 75 (both populations)

    # =====================================================================
    # Absorption and first-order urinary elimination (literature, Bouchard
    # et al. 2005; identical in the Caucasian model).
    # =====================================================================
    lka <- fixed(log(0.46))
    label("First-order CPF GI absorption rate constant, log (1/h)") # Bouchard et al. 2005, ka = 0.46/h
    fa <- fixed(0.224)
    label("Fraction of oral CPF dose absorbed (fraction)") # Timchalk et al. 2002, fa = 0.224 (primary value; 0.462 and 0.70 also used)
    ke_tcpy <- fixed(0.026)
    label("First-order urinary elimination rate constant for TCPy (1/h)") # Bouchard et al. 2005, Ke TCPy = 0.026/h
    ke_dap <- fixed(0.199)
    label("First-order urinary elimination rate constant for DAP (1/h)") # Bouchard et al. 2005, Ke dialkylphosphate = 0.199/h
  })

  model({
    # -------------------------------------------------------------------
    # Scaled tissue volumes (L) and blood flows (L/h); density 1 kg/L.
    # -------------------------------------------------------------------
    vl <- fvol_liver * bw
    vf <- fvol_fat * bw
    vr <- fvol_rich * bw
    vs <- fvol_slow * bw
    vb <- fvol_blood * bw

    ql <- fq_liver * qc
    qf <- fq_fat * qc
    qr <- fq_rich * qc
    qs <- fq_slow * qc

    ka <- exp(lka)

    # -------------------------------------------------------------------
    # Hepatic Vmax scaled by liver weight (umol/h); blood Vmax4 by bw^0.75.
    # -------------------------------------------------------------------
    vmax1 <- vmax_cpf_cpo * vl
    vmax2 <- vmax_cpf_tcpy * vl
    vmax3 <- vmax_cpo_tcpy * vl
    vmax4 <- vmax4c * bw^0.75

    # -------------------------------------------------------------------
    # Tissue concentrations (umol/L). CPF.
    # -------------------------------------------------------------------
    clcpf <- cpf_liver / vl
    cfcpf <- cpf_fat / vf
    crcpf <- cpf_rich / vr
    cscpf <- cpf_slow / vs
    cbcpf <- cpf_blood / vb

    # CPO.
    clcpo <- cpo_liver / vl
    cfcpo <- cpo_fat / vf
    crcpo <- cpo_rich / vr
    cscpo <- cpo_slow / vs
    cbcpo <- cpo_blood / vb

    # -------------------------------------------------------------------
    # Saturable reaction rates (umol/h), Supplementary Data I. Hepatic
    # terms act on the free liver concentration C/partition.
    # -------------------------------------------------------------------
    r_cpf_cpo <- vmax1 * (clcpf / pl_cpf) / (km_cpf_cpo + clcpf / pl_cpf)
    r_cpf_tcpy <- vmax2 * (clcpf / pl_cpf) / (km_cpf_tcpy + clcpf / pl_cpf)
    r_cpo_tcpy <- vmax3 * (clcpo / pl_cpo) / (km_cpo_tcpy + clcpo / pl_cpo)
    r_cpo_blood <- vmax4 * cbcpo / (km_cpo_blood + cbcpo)

    # -------------------------------------------------------------------
    # CPF mass-balance ODEs (umol), Supplementary Data I.A.
    # GI tract -> liver (first pass); no intestinal metabolism.
    # -------------------------------------------------------------------
    d/dt(depot) <- -ka * depot
    d/dt(cpf_liver) <- ka * depot + ql * (cbcpf - clcpf / pl_cpf) -
      r_cpf_cpo - r_cpf_tcpy
    d/dt(cpf_fat) <- qf * (cbcpf - cfcpf / pf_cpf)
    d/dt(cpf_rich) <- qr * (cbcpf - crcpf / pr_cpf)
    d/dt(cpf_slow) <- qs * (cbcpf - cscpf / ps_cpf)
    d/dt(cpf_blood) <- qf * cfcpf / pf_cpf + ql * clcpf / pl_cpf +
      qs * cscpf / ps_cpf + qr * crcpf / pr_cpf - qc * cbcpf

    # -------------------------------------------------------------------
    # CPO sub-model ODEs (umol), Supplementary Data I.B. CPO is formed in
    # the liver from CPF bioactivation and detoxified in liver and blood.
    # -------------------------------------------------------------------
    d/dt(cpo_liver) <- ql * (cbcpo - clcpo / pl_cpo) + r_cpf_cpo - r_cpo_tcpy
    d/dt(cpo_fat) <- qf * (cbcpo - cfcpo / pf_cpo)
    d/dt(cpo_rich) <- qr * (cbcpo - crcpo / pr_cpo)
    d/dt(cpo_slow) <- qs * (cbcpo - cscpo / ps_cpo)
    d/dt(cpo_blood) <- qf * cfcpo / pf_cpo + ql * clcpo / pl_cpo +
      qs * cscpo / ps_cpo + qr * crcpo / pr_cpo - qc * cbcpo - r_cpo_blood

    # -------------------------------------------------------------------
    # Metabolite formation and first-order urinary excretion (umol).
    # TCPy comes from all three detoxification routes; DETP from the
    # hepatic CPF->TCPy reaction, DEP from the two CPO->TCPy reactions.
    # -------------------------------------------------------------------
    d/dt(tcpy_body) <- (r_cpf_tcpy + r_cpo_tcpy + r_cpo_blood) - ke_tcpy * tcpy_body
    d/dt(tcpy_urine) <- ke_tcpy * tcpy_body
    d/dt(detp_body) <- r_cpf_tcpy - ke_dap * detp_body
    d/dt(dep_body) <- (r_cpo_tcpy + r_cpo_blood) - ke_dap * dep_body
    d/dt(dap_urine) <- ke_dap * detp_body + ke_dap * dep_body

    # -------------------------------------------------------------------
    # Bioavailability: only fraction fa of the oral dose is absorbed.
    # -------------------------------------------------------------------
    f(depot) <- fa

    # -------------------------------------------------------------------
    # Outputs. Ccpo (blood CPO) is the toxicologically key output driving
    # reverse dosimetry. TCPy blood concentration uses Vd = blood volume
    # (the authors' physiological assumption; a fitted Vd = 15 L gives a
    # closer match to some data sets -- see vignette Errata).
    # -------------------------------------------------------------------
    Ccpf <- cbcpf
    Ccpo <- cbcpo
    Ctcpy <- tcpy_body / vb
    tcpy_cum_urine <- tcpy_urine
    dap_cum_urine <- dap_urine
  })
}
