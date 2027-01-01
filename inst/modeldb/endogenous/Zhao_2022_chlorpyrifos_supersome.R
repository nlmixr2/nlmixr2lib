Zhao_2022_chlorpyrifos_supersome <- function() {
  description <- paste(
    "PBK (whole-body, flow-limited; Berkeley Madonna). Supersome-based",
    "physiologically based kinetic model for the organophosphate insecticide",
    "CHLORPYRIFOS (CPF) and its toxic oxon metabolite CPO in the average",
    "adult Caucasian. CPF is absorbed from the GI tract into the liver and",
    "distributes to fat, richly-perfused and slowly-perfused tissue and",
    "blood; hepatic CYP450 bioactivates it to CPO (pathway 1) and detoxifies",
    "it to TCPy (pathway 2); CPO is detoxified to TCPy by PON1 in liver",
    "(pathway 3) and blood (pathway 4); TCPy is cleared first-order to urine.",
    "In this Supersome variant pathways 1 and 2 are the summed Michaelis-",
    "Menten velocities of four recombinant CYP isoforms (1A2, 2B6, 2C19,",
    "3A4), scaled to the whole liver with intersystem extrapolation factors",
    "(ISEFs). The free blood Cmax of CPO is the driver of the reverse-",
    "dosimetry step for red-blood-cell acetylcholinesterase inhibition. The",
    "whole-body structure, physiology and pathway 3/4 kinetics are inherited",
    "from Zhao 2019 (Toxicol Sci, on which this model is built); only the",
    "metabolism of pathways 1/2 and the plasma pathway-4 kinetics were",
    "updated here. Deterministic typical-adult parameterisation; the paper's",
    "inter-individual variability was a separate Monte Carlo layer (see the",
    "vignette). Sibling file Zhao_2022_chlorpyrifos_hlm.R is the human-liver-",
    "microsome (biphasic) variant of the same structure.",
    sep = " "
  )
  reference <- paste(
    "Zhao S, Wesseling S, Rietjens IMCM, Strikwold M. Inter-individual",
    "variation in chlorpyrifos toxicokinetics characterized by physiologically",
    "based kinetic (PBK) and Monte Carlo simulation comparing human liver",
    "microsome and Supersome cytochromes P450 (CYP)-specific kinetic data as",
    "model input. Arch Toxicol. 2022;96(5):1387-1409.",
    "doi:10.1007/s00204-022-03251-z. PMCID: PMC9013686. Kinetic equations:",
    "main-text Eq. 2-7. Supersome scaled Vmax and Km: Table 4 (pathway 1/2)",
    "and Table 2 (pathway 3/4). Physiological parameters, whole-body ODEs and",
    "pathway 3/4 structure inherited from Zhao S, Kamelia L, Boonpawa R,",
    "Wesseling S, Spenkelink B, Rietjens IMCM. Toxicol Sci. 2019;171(1):69-83.",
    "doi:10.1093/toxsci/kfz134 (PMCID: PMC6736452), Table 1 and Supplementary",
    "Data I (the Berkeley Madonna differential equations, which are the",
    "authoritative implementation).",
    sep = " "
  )
  vignette <- "Zhao_2022_chlorpyrifos"
  paper_specific_parameters <- c(
    "plcpf",
    "pfcpf",
    "prcpf",
    "pscpf",
    "plcpo",
    "pfcpo",
    "prcpo",
    "pscpo",
    "kacpf",
    "ketcpy",
    "bpcpo",
    "vmax1_cyp1a2",
    "km1_cyp1a2",
    "vmax1_cyp2b6",
    "km1_cyp2b6",
    "vmax2_cyp1a2",
    "km2_cyp1a2",
    "vmax2_cyp2b6",
    "km2_cyp2b6",
    "vmax2_cyp2c19",
    "km2_cyp2c19",
    "vmax3",
    "vmax4"
  )

  units <- list(
    time = "h",
    dosing = paste(
      "umol of CPF into compartment gi (GI tract). The paper doses mg/kg bw;",
      "convert to umol with amt = dose_mg_per_kg * bw / MW_CPF * 1000, with",
      "MW_CPF = 350.59 g/mol and bw = 70 kg. Fractional absorption fa (0.462)",
      "is applied as the gi bioavailability f(gi), reproducing Ast(0) = dose *",
      "fa of the source code."
    ),
    concentration = paste(
      "ODE states are amounts in umol; tissue volumes in L (density 1 kg/L).",
      "Output concentrations Ccpf, Ccpo, Ccpo_free and Ctcpy are umol/L (uM) =",
      "blood (total, or free for Ccpo_free) concentrations. tcpy_urine is a",
      "cumulative umol excreted."
    )
  )

  # CPF enters the GI tract as a single oral dose; every other state starts at
  # zero. Fractional absorption is applied as f(gi).
  dosing <- c("gi")

  # Every ODE state. CPF and CPO each have GI(CPF only)/liver/fat/richly-
  # perfused/slowly-perfused/blood pools; TCPy is a single lumped body pool
  # (Vd = blood volume) plus a cumulative urinary-excretion integrator.
  compartmentData <- list(
    gi = list(
      analyte = "Chlorpyrifos (CPF) in the GI tract (oral dosing compartment)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    cpf_liver = list(analyte = "CPF in liver", units = "umol", specimen = "tissue", verified = TRUE),
    cpf_fat = list(analyte = "CPF in fat", units = "umol", specimen = "tissue", verified = TRUE),
    cpf_rapid = list(
      analyte = "CPF in richly-perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    cpf_slow = list(
      analyte = "CPF in slowly-perfused tissue (muscle, skin, bone)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    cpf_blood = list(analyte = "CPF in blood", units = "umol", specimen = "whole blood", verified = TRUE),
    cpo_liver = list(
      analyte = "Chlorpyrifos-oxon (CPO) in liver",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    cpo_fat = list(analyte = "CPO in fat", units = "umol", specimen = "tissue", verified = TRUE),
    cpo_rapid = list(
      analyte = "CPO in richly-perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    cpo_slow = list(
      analyte = "CPO in slowly-perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    cpo_blood = list(analyte = "CPO in blood", units = "umol", specimen = "whole blood", verified = TRUE),
    tcpy_body = list(
      analyte = "3,5,6-trichloro-2-pyridinol (TCPy) in the body (Vd = blood volume)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    tcpy_urine = list(
      analyte = "TCPy cumulatively excreted in urine",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    )
  )

  # None of the ODE states are canonical PK compartments; declare them all so
  # checkModelConventions() treats them as paper-specific mechanistic
  # compartments (same mechanism as Scholze_2020_linuron_pbpk).
  paper_specific_compartments <- c(
    "gi",
    "cpf_liver",
    "cpf_fat",
    "cpf_rapid",
    "cpf_slow",
    "cpf_blood",
    "cpo_liver",
    "cpo_fat",
    "cpo_rapid",
    "cpo_slow",
    "cpo_blood",
    "tcpy_body",
    "tcpy_urine"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy; general adult population (toxicological risk assessment)",
    age_range = "adult",
    weight_range = "70 kg reference adult",
    race_ethnicity = "Caucasian",
    dose_range = "single oral CPF; evaluated 0.47-180 mg/kg bw (BMDL10 0.47 mg/kg bw)",
    notes = paste(
      "NOT a population fit -- a deterministic whole-body PBK model for the",
      "average adult. Physiological parameters (tissue-volume and blood-flow",
      "fractions, cardiac output, tissue:blood partition coefficients) are the",
      "Caucasian reference values of Zhao 2019 Table 1. Metabolism-related",
      "Vmax/Km and the CYP-abundance, body-weight and absorption CVs drove a",
      "10,000-run Monte Carlo analysis of inter-individual variability in the",
      "paper (chemical-specific adjustment factor HKAF); that layer is not",
      "part of the packaged ODE and is demonstrated in the vignette. The 25",
      "individual human-plasma donors used to derive the pathway-4 kinetics",
      "were Caucasian, 13 male / 12 female, aged 25-75 years."
    )
  )

  ini({
    # =====================================================================
    # Physiological constants -- Caucasian adult, Zhao 2019 Table 1. All
    # fixed(): the paper uses these as fixed means (variability was handled
    # by the Monte Carlo layer, not by the ODE).
    # =====================================================================
    bw <- fixed(70)
    label("Body weight (kg)") # Zhao 2019 Table 1 Caucasian = 70; Zhao 2022 Table 3 BW = 70
    fvol_liver <- fixed(0.026)
    label("Liver fraction of body weight (unitless)") # Zhao 2019 Table 1 liver 2.6%
    fvol_fat <- fixed(0.214)
    label("Fat fraction of body weight (unitless)") # Zhao 2019 Table 1 fat 21.4%
    fvol_richly_perfused <- fixed(0.054)
    label("Richly-perfused fraction of body weight (unitless)") # Zhao 2019 Table 1 rapidly perfused 5.4%
    fvol_slowly_perfused <- fixed(0.58)
    label("Slowly-perfused fraction of body weight (unitless)") # Zhao 2019 Table 1 slowly perfused 58%
    fvol_blood <- fixed(0.079)
    label("Blood fraction of body weight (unitless)") # Zhao 2019 Table 1 blood 7.9%
    qc <- fixed(347.9)
    label("Cardiac output (L/h)") # Zhao 2019 Table 1 Caucasian cardiac output 347.9
    fq_liver <- fixed(0.227)
    label("Fraction of cardiac output to liver (unitless)") # Zhao 2019 Table 1 liver 22.7%
    fq_fat <- fixed(0.052)
    label("Fraction of cardiac output to fat (unitless)") # Zhao 2019 Table 1 fat 5.2%
    fq_richly_perfused <- fixed(0.43)
    label("Fraction of cardiac output to richly-perfused tissue (unitless)") # Zhao 2019 Table 1 rapidly 43%
    fq_slowly_perfused <- fixed(0.291)
    label("Fraction of cardiac output to slowly-perfused tissue (unitless)") # Zhao 2019 Table 1 slowly 29.1%

    # Tissue:blood partition coefficients (Zhao 2019 Table 1).
    plcpf <- fixed(8.1)
    label("CPF liver:blood partition coefficient (unitless)") # Zhao 2019 Table 1 CPF liver 8.1
    pfcpf <- fixed(142)
    label("CPF fat:blood partition coefficient (unitless)") # Zhao 2019 Table 1 CPF fat 142
    prcpf <- fixed(8.1)
    label("CPF richly-perfused:blood partition coefficient (unitless)") # Zhao 2019 Table 1 CPF rapidly 8.1
    pscpf <- fixed(5.2)
    label("CPF slowly-perfused:blood partition coefficient (unitless)") # Zhao 2019 Table 1 CPF slowly 5.2
    plcpo <- fixed(4.9)
    label("CPO liver:blood partition coefficient (unitless)") # Zhao 2019 Table 1 CPO liver 4.9
    pfcpo <- fixed(119.3)
    label("CPO fat:blood partition coefficient (unitless)") # Zhao 2019 Table 1 CPO fat 119.3
    prcpo <- fixed(4.9)
    label("CPO richly-perfused:blood partition coefficient (unitless)") # Zhao 2019 Table 1 CPO rapidly 4.9
    pscpo <- fixed(3.3)
    label("CPO slowly-perfused:blood partition coefficient (unitless)") # Zhao 2019 Table 1 CPO slowly 3.3

    # Absorption and TCPy elimination.
    kacpf <- fixed(0.46)
    label("First-order CPF absorption rate constant from GI tract (1/h)") # Zhao 2022 Table 3 kacpf 0.46 (Bouchard 2005)
    fa <- fixed(0.462)
    label("Fractional oral absorption of CPF (unitless)") # Zhao 2022 model development fa 0.462 = mean of 0.224 and 0.70
    ketcpy <- fixed(0.026)
    label("First-order TCPy urinary elimination rate constant (1/h)") # Zhao 2019 model structure KeTCPy 0.026 (Bouchard 2005)

    # Free-fraction / blood:plasma for the free blood CPO output.
    fu_plasma_cpo <- fixed(0.15)
    label("Unbound fraction of CPO in plasma (unitless)") # Zhao 2022 Table 3 fuCPO 0.15 (Heilmair 2008)
    bpcpo <- fixed(2.7)
    label("CPO blood:plasma concentration ratio (unitless)") # Zhao 2022 Table 3 BPCPO 2.7 (Simcyp)

    # =====================================================================
    # Pathway 1 (CPF -> CPO, hepatic bioactivation): in-vivo-scaled Vmax
    # (umol/h) and apparent Km (uM) of the four recombinant CYP isoforms.
    # Scaled Vmax from Zhao 2022 Table 4 'Scaled Vmax(app)' row (Eq. 3,
    # embedding CYP abundance, ISEF, MPL = 32 mg/g and liver weight 1.82 kg).
    # Km = apparent Km (Table 4). Deterministic extensive-metabolizer values.
    # =====================================================================
    vmax1_cyp1a2 <- fixed(51.81)
    label("Pathway 1 CYP1A2 scaled Vmax, CPF->CPO (umol/h)") # Zhao 2022 Table 4 pathway 1 1A2 scaled Vmax 51.81
    km1_cyp1a2 <- fixed(0.61)
    label("Pathway 1 CYP1A2 Km, CPF->CPO (uM)") # Zhao 2022 Table 4 pathway 1 1A2 Km 0.61
    vmax1_cyp2b6 <- fixed(203.94)
    label("Pathway 1 CYP2B6 scaled Vmax, CPF->CPO (umol/h)") # Zhao 2022 Table 4 pathway 1 2B6 scaled Vmax 203.94
    km1_cyp2b6 <- fixed(0.14)
    label("Pathway 1 CYP2B6 Km, CPF->CPO (uM)") # Zhao 2022 Table 4 pathway 1 2B6 Km 0.14
    vmax1_cyp2c19 <- fixed(10.81)
    label("Pathway 1 CYP2C19 scaled Vmax, CPF->CPO (umol/h)") # Zhao 2022 Table 4 pathway 1 2C19 scaled Vmax 10.81
    km1_cyp2c19 <- fixed(1.89)
    label("Pathway 1 CYP2C19 Km, CPF->CPO (uM)") # Zhao 2022 Table 4 pathway 1 2C19 Km 1.89
    vmax1_cyp3a4 <- fixed(910.77)
    label("Pathway 1 CYP3A4 scaled Vmax, CPF->CPO (umol/h)") # Zhao 2022 Table 4 pathway 1 3A4 scaled Vmax 910.77
    km1_cyp3a4 <- fixed(29.77)
    label("Pathway 1 CYP3A4 Km, CPF->CPO (uM)") # Zhao 2022 Table 4 pathway 1 3A4 Km 29.77

    # =====================================================================
    # Pathway 2 (CPF -> TCPy, hepatic detoxification): scaled Vmax (umol/h)
    # and Km (uM) of the four CYP isoforms (Zhao 2022 Table 4 pathway 2).
    # =====================================================================
    vmax2_cyp1a2 <- fixed(38.73)
    label("Pathway 2 CYP1A2 scaled Vmax, CPF->TCPy (umol/h)") # Zhao 2022 Table 4 pathway 2 1A2 scaled Vmax 38.73
    km2_cyp1a2 <- fixed(1.25)
    label("Pathway 2 CYP1A2 Km, CPF->TCPy (uM)") # Zhao 2022 Table 4 pathway 2 1A2 Km 1.25
    vmax2_cyp2b6 <- fixed(144.28)
    label("Pathway 2 CYP2B6 scaled Vmax, CPF->TCPy (umol/h)") # Zhao 2022 Table 4 pathway 2 2B6 scaled Vmax 144.28
    km2_cyp2b6 <- fixed(1.28)
    label("Pathway 2 CYP2B6 Km, CPF->TCPy (uM)") # Zhao 2022 Table 4 pathway 2 2B6 Km 1.28
    vmax2_cyp2c19 <- fixed(69.06)
    label("Pathway 2 CYP2C19 scaled Vmax, CPF->TCPy (umol/h)") # Zhao 2022 Table 4 pathway 2 2C19 scaled Vmax 69.06
    km2_cyp2c19 <- fixed(1.37)
    label("Pathway 2 CYP2C19 Km, CPF->TCPy (uM)") # Zhao 2022 Table 4 pathway 2 2C19 Km 1.37
    vmax2_cyp3a4 <- fixed(1222.21)
    label("Pathway 2 CYP3A4 scaled Vmax, CPF->TCPy (umol/h)") # Zhao 2022 Table 4 pathway 2 3A4 scaled Vmax 1222.21
    km2_cyp3a4 <- fixed(18.13)
    label("Pathway 2 CYP3A4 Km, CPF->TCPy (uM)") # Zhao 2022 Table 4 pathway 2 3A4 Km 18.13

    # =====================================================================
    # Pathway 3 (CPO -> TCPy, hepatic PON1) and pathway 4 (CPO -> TCPy,
    # plasma PON1). Shared by both model variants. Vmax3 scaled from the
    # apparent 37.98 nmol/min/mg (Zhao 2019) via Eq. 6: 37.98*60*32*1.82 =
    # 132717 umol/h. Vmax4 is the paper's stated in-vivo value (Eq. 7).
    # =====================================================================
    vmax3 <- fixed(132717)
    label("Pathway 3 scaled Vmax, CPO->TCPy in liver (umol/h)") # Zhao 2022 Table 2 pathway 3 Vmax 37.98 nmol/min/mg -> Eq.6 132717
    km_cpo_tcpy_liver <- fixed(627.9)
    label("Pathway 3 Km, CPO->TCPy in liver (uM)") # Zhao 2022 Table 2 pathway 3 Km 627.9 (Zhao 2019)
    vmax4 <- fixed(320937)
    label("Pathway 4 scaled Vmax, CPO->TCPy in blood (umol/h)") # Zhao 2022 Results: 1844 nmol/min/ml plasma = 320937 umol/h (Eq.7)
    km_cpo_tcpy_blood <- fixed(290)
    label("Pathway 4 Km, CPO->TCPy in blood (uM)") # Zhao 2022 Table 2 pathway 4 Km 290 (25 individual HP samples)
  })

  model({
    # Tissue volumes (L; density 1) and blood flows (L/h) from the fixed
    # physiology. VdTCPy = blood volume (Zhao 2019). fuCPO(blood) = fuCPO
    # (plasma) / BPCPO (Zhao 2022 Eq. 12).
    vl <- fvol_liver * bw
    vf <- fvol_fat * bw
    vr <- fvol_richly_perfused * bw
    vs <- fvol_slowly_perfused * bw
    vb <- fvol_blood * bw
    ql <- fq_liver * qc
    qf <- fq_fat * qc
    qr <- fq_richly_perfused * qc
    qs <- fq_slowly_perfused * qc
    vdtcpy <- vb
    fu_blood_cpo <- fu_plasma_cpo / bpcpo

    # Compartment concentrations (uM). c*_blood are the single arterial =
    # venous blood pool; tissue venous effluent is c_tissue / partition.
    clcpf <- cpf_liver / vl
    cfcpf <- cpf_fat / vf
    crcpf <- cpf_rapid / vr
    cscpf <- cpf_slow / vs
    cbcpf <- cpf_blood / vb
    clcpo <- cpo_liver / vl
    cfcpo <- cpo_fat / vf
    crcpo <- cpo_rapid / vr
    cscpo <- cpo_slow / vs
    cbcpo <- cpo_blood / vb

    # Metabolic velocities (umol/h). Pathways 1 and 2: summed Michaelis-
    # Menten over the four CYP isoforms (Eq. 2), driven by liver CPF conc.
    v1 <- vmax1_cyp1a2 * clcpf / (km1_cyp1a2 + clcpf) +
      vmax1_cyp2b6 * clcpf / (km1_cyp2b6 + clcpf) +
      vmax1_cyp2c19 * clcpf / (km1_cyp2c19 + clcpf) +
      vmax1_cyp3a4 * clcpf / (km1_cyp3a4 + clcpf)
    v2 <- vmax2_cyp1a2 * clcpf / (km2_cyp1a2 + clcpf) +
      vmax2_cyp2b6 * clcpf / (km2_cyp2b6 + clcpf) +
      vmax2_cyp2c19 * clcpf / (km2_cyp2c19 + clcpf) +
      vmax2_cyp3a4 * clcpf / (km2_cyp3a4 + clcpf)
    # Pathway 3 (liver PON1, driven by liver CPO) and pathway 4 (blood PON1,
    # driven by blood CPO), single Michaelis-Menten each (Eq. 5).
    v3 <- vmax3 * clcpo / (km_cpo_tcpy_liver + clcpo)
    v4 <- vmax4 * cbcpo / (km_cpo_tcpy_blood + cbcpo)

    # CPF model (Zhao 2019 Supplementary Data I).
    d/dt(gi) <- -kacpf * gi
    d/dt(cpf_liver) <- kacpf * gi + ql * (cbcpf - clcpf / plcpf) - v1 - v2
    d/dt(cpf_fat) <- qf * (cbcpf - cfcpf / pfcpf)
    d/dt(cpf_rapid) <- qr * (cbcpf - crcpf / prcpf)
    d/dt(cpf_slow) <- qs * (cbcpf - cscpf / pscpf)
    d/dt(cpf_blood) <- qf * cfcpf / pfcpf + ql * clcpf / plcpf +
      qs * cscpf / pscpf + qr * crcpf / prcpf - qc * cbcpf

    # CPO submodel: formed from CPF in liver (v1), detoxified in liver (v3)
    # and blood (v4).
    d/dt(cpo_liver) <- ql * (cbcpo - clcpo / plcpo) + v1 - v3
    d/dt(cpo_fat) <- qf * (cbcpo - cfcpo / pfcpo)
    d/dt(cpo_rapid) <- qr * (cbcpo - crcpo / prcpo)
    d/dt(cpo_slow) <- qs * (cbcpo - cscpo / pscpo)
    d/dt(cpo_blood) <- qf * cfcpo / pfcpo + ql * clcpo / plcpo +
      qs * cscpo / pscpo + qr * crcpo / prcpo - qc * cbcpo - v4

    # TCPy: formed by pathways 2, 3 and 4; cleared first-order to urine.
    d/dt(tcpy_body) <- v2 + v3 + v4 - ketcpy * tcpy_body
    d/dt(tcpy_urine) <- ketcpy * tcpy_body

    # Fractional absorption applied as gi bioavailability (Ast(0) = dose*fa).
    f(gi) <- fa

    # Outputs (uM, except the cumulative urinary amount). Ccpo_free is the
    # free blood CPO that drives the reverse-dosimetry AChE-inhibition step.
    Ccpf <- cbcpf
    Ccpo <- cbcpo
    Ccpo_unbound <- cbcpo * fu_blood_cpo
    Ctcpy <- tcpy_body / vdtcpy
    # No residual-error or IIV model: deterministic typical-adult PBK; the
    # paper's inter-individual variation was a separate Monte Carlo layer.
  })
}
