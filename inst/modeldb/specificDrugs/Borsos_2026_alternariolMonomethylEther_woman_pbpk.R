Borsos_2026_alternariolMonomethylEther_woman_pbpk <- function() {
  description <- paste0(
    "PBPK (whole-body, oral; coded in Berkeley Madonna). Human adult female ",
    "internal exposure to the foodborne mycotoxin alternariol monomethyl ether (AME) after a ",
    "single oral dose (Borsos et al. 2026, Arch Toxicol). Compartments: ",
    "stomach, small- and large-intestine lumen, small-intestine (gut) tissue, ",
    "liver, kidney, portal-vein-perfused, rapidly-perfused, slowly-perfused, ",
    "fat, muscle and blood, with fecal, urinary, phase-I-metabolite and ",
    "glucuronide excretion pools. A uterus read-out compartment is included for the endocrine-disruption endpoint. Oral uptake is passive diffusion ",
    "from the gut lumen (QSAR permeability scaled from AOH (Fig 3) ); hepatic elimination is ",
    "saturable phase-I metabolism plus UGT glucuronidation (both ",
    "Michaelis-Menten on the liver venous-equilibrated concentration); renal ",
    "clearance is glomerular filtration of the unbound fraction. Amounts in ",
    "umol, time in h, blood output Cc in ng/mL. The ODE system is transcribed ",
    "from the authors' deposited Berkeley Madonna code (Supplementary S8); ",
    "physiological constants are ICRP reference values and chemical inputs are ",
    "QSAR / in-vitro values (see the vignette). Deterministic typical-value ",
    "model: no inter-individual variability or residual-error magnitude is ",
    "reported, so propSd is held at zero."
  )
  reference <- paste0(
    "Borsos E, Descamps B, Hetzschold N, Varga E, Marko D, Aichinger G. ",
    "Human internal exposures to alternariol and its monomethyl ether are ",
    "predicted below thresholds of in vitro toxicity by physiologically based ",
    "kinetic modeling. Arch Toxicol. 2026;100(11):5009-5025. ",
    "doi:10.1007/s00204-026-04485-x. Structural equations and parameters are ",
    "transcribed from the deposited Berkeley Madonna model code ",
    "(Supplementary Information S8); in-vitro glucuronidation kinetics are ",
    "Table 2 and phase-I kinetics are Borsos et al. 2024."
  )
  vignette <- "Borsos_2026_alternaria_mycotoxins"
  # Single oral dose is deposited into the stomach lumen.
  dosing <- "stomach"
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "ng/mL",
    weight = "kg"
  )

  covariateData <- list()

  # Whole-body PBPK amount states (umol). liver/kidney/urine are canonical;
  # the remaining tissue, lumen and excretion pools are paper-mechanistic and
  # declared here so checkModelConventions() does not flag them.
  paper_specific_compartments <- c(
    "stomach",
    "siLumen",
    "liLumen",
    "gut",
    "feces",
    "blood",
    "portal",
    "slow",
    "rapid",
    "fat",
    "muscle",
    "metabP1",
    "metabGluc",
    "uterus"
  )
  paper_specific_parameters <- c(
    "areali",
    "areasi",
    "gestc",
    "gfrate",
    "kmgluc",
    "kmp1",
    "logpapp",
    "tpassli",
    "tpasssi",
    "vlmp",
    "vls9",
    "vmaxglucc",
    "vmaxp1c"
  )

  # All PBPK states carry amounts in umol (issue #482).
  compartmentData <- list(
    stomach = list(analyte = "AME", units = "umol", specimen = "administration site", verified = TRUE),
    siLumen = list(analyte = "AME", units = "umol", specimen = "administration site", verified = TRUE),
    liLumen = list(analyte = "AME", units = "umol", specimen = "administration site", verified = TRUE),
    gut = list(analyte = "AME", units = "umol", specimen = "tissue", verified = TRUE),
    feces = list(analyte = "AME", units = "umol", specimen = "faeces", verified = TRUE),
    liver = list(analyte = "AME", units = "umol", specimen = "tissue", verified = TRUE),
    blood = list(analyte = "AME", units = "umol", specimen = "whole blood", verified = TRUE),
    portal = list(analyte = "AME", units = "umol", specimen = "tissue", verified = TRUE),
    slow = list(analyte = "AME", units = "umol", specimen = "tissue", verified = TRUE),
    rapid = list(analyte = "AME", units = "umol", specimen = "tissue", verified = TRUE),
    fat = list(analyte = "AME", units = "umol", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "AME", units = "umol", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "AME", units = "umol", specimen = "urine", verified = TRUE),
    muscle = list(analyte = "AME", units = "umol", specimen = "tissue", verified = TRUE),
    metabP1 = list(analyte = "AME phase-I metabolite", units = "umol", specimen = "tissue", verified = TRUE),
    metabGluc = list(analyte = "AME glucuronide", units = "umol", specimen = "tissue", verified = TRUE),
    uterus = list(analyte = "AME", units = "umol", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "adult",
    weight_range = "60 kg (ICRP reference adult female)",
    sex_female_pct = 100,
    disease_state = "Healthy general-population adult female (risk-assessment reference individual).",
    dose_range = "Single oral dietary exposure; EFSA (Arcella et al. 2016) mean and 95th-percentile AME intake.",
    regions = "European dietary exposure (EFSA)",
    notes = "Physiology is the ICRP reference adult female (Valentin 2002). A uterus compartment is included (ICRP uterus volume/flow fractions). Metabolic constants are human liver S9 (glucuronidation) and human microsomal (phase I) scaled to the whole liver. The in-vivo model was evaluated only in mice; the human scenarios are forward extrapolations."
  )

  ini({
    # Body weight and fractional tissue volumes (fraction of body weight;
    # ICRP reference individual, Valentin 2002). Deposited code S8 {Globals}.
    bw <- fixed(60)
    label("Body weight (kg)") # ICRP reference adult female
    fvol_liver <- fixed(0.0298)
    label("Liver fractional volume (unitless)") # ICRP
    fvol_portal_perfused <- fixed(0.0064)
    label("Portal-vein-perfused (spleen/stomach/pancreas) fractional volume (unitless)") # ICRP
    fvol_rapidly_perfused <- fixed(0.0199)
    label("Rapidly-perfused (heart/lung) fractional volume (unitless)") # ICRP
    fvol_slowly_perfused <- fixed(0.1748)
    label("Slowly-perfused (bone/skin) fractional volume (unitless)") # ICRP
    fvol_fat <- fixed(0.3055)
    label("Fat (adipose) fractional volume (unitless)") # ICRP
    fvol_muscle <- fixed(0.2985)
    label("Muscle fractional volume (unitless)") # ICRP
    fvol_kidney <- fixed(0.0059)
    label("Kidney fractional volume (unitless)") # ICRP
    fvol_small_intestine <- fixed(0.0125)
    label("Small-intestine-tissue fractional volume (unitless)") # ICRP
    fvol_blood <- fixed(0.065)
    label("Blood fractional volume (unitless)") # ICRP
    fvol_uterus <- fixed(0.0016)
    label("Uterus fractional volume (unitless)") # ICRP
    v_small_intestine_lumen <- fixed(4.13)
    label("Small-intestine lumen volume (L)") # ICRP, cylinder (Valentin 2002)
    v_large_intestine_lumen <- fixed(2.16)
    label("Large-intestine lumen volume (L)") # ICRP, cylinder (Valentin 2002)

    # Cardiac output and fractional blood flows (ICRP). Read from the code as
    # printed; the human 'fractions' are not normalised to sum to one (e.g. the
    # rapidly-perfused/lung flow exceeds cardiac output) - code governs.
    qcc <- fixed(5.9)
    label("Cardiac output (L/min)") # ICRP
    fq_portal_perfused <- fixed(0.05)
    label("Portal-perfused fractional blood flow (unitless)") # ICRP
    fq_liver <- fixed(0.065)
    label("Hepatic-arterial fractional blood flow (unitless)") # ICRP
    fq_rapidly_perfused <- fixed(1.05)
    label("Rapidly-perfused fractional blood flow (unitless)") # ICRP
    fq_slowly_perfused <- fixed(0.1)
    label("Slowly-perfused fractional blood flow (unitless)") # ICRP
    fq_fat <- fixed(0.085)
    label("Fat fractional blood flow (unitless)") # ICRP
    fq_muscle <- fixed(0.12)
    label("Muscle fractional blood flow (unitless)") # ICRP
    fq_kidney <- fixed(0.17)
    label("Kidney fractional blood flow (unitless)") # ICRP
    fq_small_intestine <- fixed(0.11)
    label("Small-intestine fractional blood flow (unitless)") # ICRP
    fq_uterus <- fixed(0.004)
    label("Uterus fractional blood flow (unitless)") # ICRP
    gfrate <- fixed(125)
    label("Glomerular filtration rate (mL/min)") # Levey et al. 2014

    # Gastrointestinal absorption geometry and transit (ICRP / Helander &
    # Fandriks 2014).
    areasi <- fixed(2709.066)
    label("Small-intestine lumen surface area (dm^2)") # Helander & Fandriks 2014
    areali <- fixed(98.018)
    label("Large-intestine lumen surface area (dm^2)") # Helander & Fandriks 2014
    gestc <- fixed(11.8)
    label("Gastric-emptying half-time (min)") # ICRP
    tpasssi <- fixed(4)
    label("Small-intestine transit time (h)") # ICRP
    tpassli <- fixed(48)
    label("Large-intestine transit time (h)") # ICRP

    # Physicochemical and partitioning parameters for AME (Chemaxon QSAR,
    # qivivetools Berezhkovskiy tissue:blood partition, Lobell & Sivarajah
    # plasma binding, Burkhardt et al. 2009 Caco-2 permeability scaled to AME).
    mw <- fixed(272.25)
    label("Molecular weight of AME (g/mol)") # Chemaxon
    pc_liver <- fixed(3.8)
    label("Liver:blood partition coefficient (unitless)") # qivivetools Berezhkovskiy
    pc_rapidly_perfused <- fixed(0.982)
    label("Rapidly-perfused:blood partition coefficient (unitless)") # qivivetools
    pc_slowly_perfused <- fixed(5.551)
    label("Slowly-perfused:blood partition coefficient (unitless)") # qivivetools
    pc_fat <- fixed(7.1)
    label("Fat:blood partition coefficient (unitless)") # qivivetools
    pc_muscle <- fixed(2.44)
    label("Muscle:blood partition coefficient (unitless)") # qivivetools
    pc_kidney <- fixed(2.41)
    label("Kidney:blood partition coefficient (unitless)") # qivivetools
    pc_gut <- fixed(4.72)
    label("Gut-tissue:blood partition coefficient (unitless)") # qivivetools
    fu <- fixed(0.058)
    label("Fraction unbound in plasma (unitless)") # Lobell & Sivarajah
    logpapp <- fixed(-5.11)
    label("log10 Caco-2 apparent permeability, cm/s (unitless)") # scaled from AOH (Fig 3)

    # Hepatic metabolism. Phase-I Michaelis-Menten (Borsos et al. 2024,
    # microsomal) and phase-II UGT glucuronidation (Table 2, human liver S9).
    # Scaling factors convert in-vitro per-mg rates to whole-liver clearance.
    vlmp <- fixed(32)
    label("Microsomal protein per gram liver (mg/g)") # Barter et al. 2007
    vls9 <- fixed(107.3)
    label("S9 protein per gram liver (mg/g)") # Wang et al. 2020
    kmp1 <- fixed(29.4)
    label("Phase-I Michaelis constant (umol/L)") # Borsos et al. 2024
    vmaxp1c <- fixed(0.000772)
    label("Phase-I Vmax per mg microsomal protein (umol/mg/min)") # Borsos et al. 2024
    kmgluc <- fixed(0.97)
    label("Glucuronidation Michaelis constant (umol/L)") # Table 2 human (Km 0.97)
    vmaxglucc <- fixed(0.0105)
    label("Glucuronidation Vmax per mg S9 protein (umol/mg/min)") # Table 2 human (Vmax 10.5 nmol/mg/min)

    # Residual error. Deterministic PBPK; no residual-error magnitude is
    # reported, so propSd is held at zero rather than invented.
    propSd <- fixed(0)
    label("Proportional residual error; ZERO - not reported in source (fraction)")
  })

  model({
    # ================================================================
    # Tissue volumes (L) and blood flows (L/h). Deposited code S8.
    # ================================================================
    vl <- fvol_liver * bw
    vport <- fvol_portal_perfused * bw
    vr <- fvol_rapidly_perfused * bw
    vs <- fvol_slowly_perfused * bw
    vf <- fvol_fat * bw
    vmus <- fvol_muscle * bw
    vk <- fvol_kidney * bw
    vb <- fvol_blood * bw
    vsi <- fvol_small_intestine * bw
    v_uterus <- fvol_uterus * bw

    qc <- qcc * 60
    qp <- fq_portal_perfused * qc
    ql <- fq_liver * qc
    qr <- fq_rapidly_perfused * qc
    qs <- fq_slowly_perfused * qc
    qf <- fq_fat * qc
    qm <- fq_muscle * qc
    qk <- fq_kidney * qc
    qsi <- fq_small_intestine * qc
    q_uterus <- fq_uterus * qc

    # Gastric emptying (first-order from the meal half-time), gut-lumen transit
    # constants, and passive effective permeability (Sun et al. 2002 regression
    # on log Papp) scaled to lumen->tissue transfer clearances (L/h).
    gest <- gestc / 60
    kelst <- 0.693147180559945 / gest
    ksi <- 1 / tpasssi
    kli <- 1 / tpassli
    peff <- 360 * 10^(0.6836 * logpapp - 0.5579)
    kupsi <- peff * areasi
    kupli <- peff * areali

    # Whole-liver maximum metabolic rates (umol/h).
    vmaxp1 <- vmaxp1c * vlmp * vl * 60 * 1000
    vmaxgluc <- vmaxglucc * vls9 * vl * 60 * 1000

    # ================================================================
    # Concentrations (umol/L). Tissue venous-equilibrated concentrations use
    # the tissue:blood partition coefficient; the portal pool equilibrates at
    # 1:1 (no partition in the deposited code).
    # ================================================================
    csi <- siLumen / v_small_intestine_lumen
    cli <- liLumen / v_large_intestine_lumen
    cgsi <- gut / vsi
    cvgsi <- cgsi / pc_gut
    cliv <- liver / vl
    cvliv <- cliv / pc_liver
    cport <- portal / vport
    cfat <- fat / vf
    cvfat <- cfat / pc_fat
    cmus <- muscle / vmus
    cvmus <- cmus / pc_muscle
    crap <- rapid / vr
    cvrap <- crap / pc_rapidly_perfused
    cslo <- slow / vs
    cvslo <- cslo / pc_slowly_perfused
    ckid <- kidney / vk
    cvkid <- ckid / pc_kidney
    cb <- blood / vb
    cbug <- cb * mw
    c_uterus <- uterus / v_uterus
    # Deposited code quirk: the uterus venous-equilibrated concentration
    # is CU * PM (muscle partition, multiplied), not CU / P - replicated
    # faithfully (code governs). See the vignette Errata.
    cv_uterus <- c_uterus * pc_muscle

    # ================================================================
    # Arterial (art) and venous (ven) blood flows (umol/h). The gut tissue
    # drains to the liver (venGS); portal and gut inflows reach the liver, not
    # the systemic blood pool.
    # ================================================================
    venL <- ql * cvliv
    artL <- (ql - qp) * cb
    venP <- qp * cport
    artP <- qp * cb
    venS <- qs * cvslo
    artS <- qs * cb
    venR <- qr * cvrap
    artR <- qr * cb
    venF <- qf * cvfat
    artF <- qf * cb
    venM <- qm * cvmus
    artM <- qm * cb
    venK <- qk * cvkid
    artK <- qk * cb
    venGS <- qsi * cvgsi
    ven_uterus <- q_uterus * cv_uterus
    art_uterus <- q_uterus * cb

    # Renal (glomerular filtration of unbound; mL/min -> L/h) and fecal
    # excretion (umol/h).
    urineRate <- gfrate * cvkid * 60 / 1000
    fecalex <- kli * liLumen

    # Gastrointestinal lumen/tissue transfers (umol/h).
    transSTtoSI <- kelst * stomach
    transSItoSIG <- kupsi * csi
    transSItoLI <- siLumen * ksi
    transLItoL <- kupli * cli

    # Saturable hepatic metabolism (umol/h) on the liver free concentration.
    phase1 <- vmaxp1 * cvliv / (kmp1 + cvliv)
    glucur <- vmaxgluc * cvliv / (kmgluc + cvliv)

    # ================================================================
    # Differential equations (umol). Single oral dose enters the stomach.
    # ================================================================
    d/dt(stomach) <- -transSTtoSI
    d/dt(siLumen) <- -transSItoSIG - transSItoLI + transSTtoSI
    d/dt(liLumen) <- transSItoLI - fecalex - transLItoL
    d/dt(gut) <- transSItoSIG - venGS
    d/dt(feces) <- fecalex
    d/dt(liver) <- -venL + artL + venP + venGS + transLItoL - phase1 - glucur
    d/dt(blood) <- venL + venS + venR + venF + venK + venM -
      artL - artP - artS - artR - artF - artK - artM
    d/dt(portal) <- artP - venP
    d/dt(slow) <- artS - venS
    d/dt(rapid) <- artR - venR
    d/dt(fat) <- artF - venF
    d/dt(kidney) <- artK - venK - urineRate
    d/dt(urine) <- urineRate
    d/dt(muscle) <- artM - venM
    d/dt(metabP1) <- phase1
    d/dt(metabGluc) <- glucur
    # Uterus is a one-way read-out compartment: it draws from and returns
    # to blood, but the deposited code's blood ODE does not carry the
    # uterus terms, so uterus exchange does not deplete blood (code
    # governs; a tiny mass-balance offset results - see the vignette).
    d/dt(uterus) <- art_uterus - ven_uterus

    # ================================================================
    # Target-tissue concentrations (umol/L = uM) for the QIVIVE risk
    # comparison, and the primary blood observation (ng/mL).
    # ================================================================
    Cliver <- cliv
    Ckidney <- ckid
    Ccolon <- cli
    Cfat <- cfat
    Cuterus <- c_uterus
    # Free (unbound) plasma concentration (umol/L); deposited code CVB =
    # C_blood * fu. In the code fu enters only this reported output, not the
    # GFR urine term, despite the Methods prose - see the vignette Errata.
    Cc_unbound <- cb * fu
    Cc <- cbug
    Cc ~ prop(propSd)
  })
}
