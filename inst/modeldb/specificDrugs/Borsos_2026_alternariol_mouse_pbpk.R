Borsos_2026_alternariol_mouse_pbpk <- function() {
  description <- paste0(
    "Preclinical (mouse). PBPK (whole-body, oral; coded in Berkeley Madonna). ",
    "Mouse internal exposure to the foodborne mycotoxin alternariol (AOH) ",
    "after a single oral dose (Borsos et al. 2026, Arch Toxicol). This is the ",
    "only Borsos scenario evaluated against in-vivo data (Schuchardt et al. ",
    "2014, single oral 200 mg/kg bw AOH in mice). Compartments: stomach, ",
    "small- and large-intestine lumen, small-intestine (gut) tissue, liver, ",
    "kidney, portal-vein-perfused, rapidly-perfused, slowly-perfused, fat, ",
    "muscle and blood, with fecal, urinary, phase-I-metabolite and glucuronide ",
    "excretion pools. Oral uptake is passive diffusion from the gut lumen; ",
    "hepatic elimination is saturable phase-I metabolism plus UGT ",
    "glucuronidation; renal clearance is glomerular filtration of the unbound ",
    "fraction. Amounts in umol, time in h, blood output Cc in ng/mL. ",
    "Physiology is mouse (Brown et al. 1997; cardiac output allometric) but ",
    "the phase-I and glucuronidation constants are RAT-derived (no ",
    "mouse-specific metabolism data exist) - see the vignette Errata. The ODE ",
    "system is transcribed from the authors' deposited Berkeley Madonna code ",
    "(Supplementary S2). Deterministic typical-value model: no ",
    "inter-individual variability or residual-error magnitude is reported, so ",
    "propSd is held at zero."
  )
  reference <- paste0(
    "Borsos E, Descamps B, Hetzschold N, Varga E, Marko D, Aichinger G. ",
    "Human internal exposures to alternariol and its monomethyl ether are ",
    "predicted below thresholds of in vitro toxicity by physiologically based ",
    "kinetic modeling. Arch Toxicol. 2026;100(11):5009-5025. ",
    "doi:10.1007/s00204-026-04485-x. Structural equations and parameters are ",
    "transcribed from the deposited Berkeley Madonna model code ",
    "(Supplementary Information S2, murine AOH); glucuronidation kinetics are ",
    "Table 2 (rat liver S9) and phase-I kinetics are Borsos et al. 2024 (rat). ",
    "In-vivo evaluation data are Schuchardt et al. 2014."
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
    "metabGluc"
  )
  paper_specific_parameters <- c(
    "areali",
    "areasi",
    "gestc",
    "gfrate",
    "kmgluc",
    "kmp1",
    "logpapp",
    "qcoef",
    "tpassli",
    "tpasssi",
    "vlmp",
    "vls9",
    "vmaxglucc",
    "vmaxp1c"
  )

  # All PBPK states carry AOH amounts in umol (issue #482).
  compartmentData <- list(
    stomach = list(analyte = "AOH", units = "umol", specimen = "administration site", verified = TRUE),
    siLumen = list(analyte = "AOH", units = "umol", specimen = "administration site", verified = TRUE),
    liLumen = list(analyte = "AOH", units = "umol", specimen = "administration site", verified = TRUE),
    gut = list(analyte = "AOH", units = "umol", specimen = "tissue", verified = TRUE),
    feces = list(analyte = "AOH", units = "umol", specimen = "faeces", verified = TRUE),
    liver = list(analyte = "AOH", units = "umol", specimen = "tissue", verified = TRUE),
    blood = list(analyte = "AOH", units = "umol", specimen = "whole blood", verified = TRUE),
    portal = list(analyte = "AOH", units = "umol", specimen = "tissue", verified = TRUE),
    slow = list(analyte = "AOH", units = "umol", specimen = "tissue", verified = TRUE),
    rapid = list(analyte = "AOH", units = "umol", specimen = "tissue", verified = TRUE),
    fat = list(analyte = "AOH", units = "umol", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "AOH", units = "umol", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "AOH", units = "umol", specimen = "urine", verified = TRUE),
    muscle = list(analyte = "AOH", units = "umol", specimen = "tissue", verified = TRUE),
    metabP1 = list(analyte = "AOH phase-I metabolite", units = "umol", specimen = "tissue", verified = TRUE),
    metabGluc = list(analyte = "AOH glucuronide", units = "umol", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = NULL,
    weight_range = "0.037 kg (mean body weight, Schuchardt et al. 2014 evaluation study)",
    sex_female_pct = NA_real_,
    disease_state = "Healthy mice.",
    dose_range = "Single oral 200 mg/kg bw AOH (Schuchardt et al. 2014).",
    regions = NULL,
    notes = "Mouse physiology (organ volume and blood-flow fractions, Brown et al. 1997; cardiac output QC = 0.275*BW^0.75 L/min); gut-lumen geometry Casteleyn et al. 2010. Hepatic metabolic constants are rat-derived (Vmax, Km) applied in the mouse framework because mouse-specific AOH metabolism data do not exist."
  )

  ini({
    # ------------------------------------------------------------------
    # Body weight and fractional tissue volumes (fraction of body weight;
    # mouse, Brown et al. 1997). Deposited code S2 {Globals}.
    # ------------------------------------------------------------------
    bw <- fixed(0.037)
    label("Body weight (kg)") # Schuchardt et al. 2014 mean mouse bw
    fvol_liver <- fixed(0.0549)
    label("Liver fractional volume (unitless)") # Brown et al. 1997
    fvol_portal_perfused <- fixed(0.0155)
    label("Portal-vein-perfused (spleen/stomach/pancreas) fractional volume (unitless)") # Brown et al. 1997
    fvol_rapidly_perfused <- fixed(0.0123)
    label("Rapidly-perfused (heart/lung) fractional volume (unitless)") # Brown et al. 1997
    fvol_slowly_perfused <- fixed(0.2726)
    label("Slowly-perfused (bone/skin) fractional volume (unitless)") # Brown et al. 1997
    fvol_fat <- fixed(0.0048)
    label("Fat (adipose) fractional volume (unitless)") # Brown et al. 1997
    fvol_muscle <- fixed(0.3840)
    label("Muscle fractional volume (unitless)") # Brown et al. 1997
    fvol_kidney <- fixed(0.0167)
    label("Kidney fractional volume (unitless)") # Brown et al. 1997
    fvol_small_intestine <- fixed(0.0253)
    label("Small-intestine-tissue fractional volume (unitless)") # Brown et al. 1997
    fvol_blood <- fixed(0.08)
    label("Blood fractional volume (unitless)") # Brown et al. 1997 (VB = 0.08*BW)
    v_small_intestine_lumen <- fixed(0.002851)
    label("Small-intestine lumen volume (L)") # Casteleyn et al. 2010, cylinder
    v_large_intestine_lumen <- fixed(0.001270)
    label("Large-intestine lumen volume (L)") # Casteleyn et al. 2010, cylinder

    # ------------------------------------------------------------------
    # Cardiac output (allometric QC = qcoef*BW^0.75 L/min) and fractional
    # blood flows (Brown et al. 1997; small-intestine flow Stott et al.).
    # ------------------------------------------------------------------
    qcoef <- fixed(0.275)
    label("Cardiac-output allometric coefficient, L/min/kg^0.75 (unitless)") # Brown et al. 1997
    fq_portal_perfused <- fixed(0.141)
    label("Portal-perfused fractional blood flow (unitless)") # Brown et al. 1997
    fq_liver <- fixed(0.162)
    label("Hepatic (total) fractional blood flow (unitless)") # Brown et al. 1997
    fq_rapidly_perfused <- fixed(0.071)
    label("Rapidly-perfused fractional blood flow (unitless)") # Brown et al. 1997
    fq_slowly_perfused <- fixed(0.18)
    label("Slowly-perfused fractional blood flow (unitless)") # Brown et al. 1997
    fq_fat <- fixed(0.07)
    label("Fat fractional blood flow (unitless)") # Brown et al. 1997
    fq_muscle <- fixed(0.159)
    label("Muscle fractional blood flow (unitless)") # Brown et al. 1997
    fq_kidney <- fixed(0.091)
    label("Kidney fractional blood flow (unitless)") # Brown et al. 1997
    fq_small_intestine <- fixed(0.135)
    label("Small-intestine fractional blood flow (unitless)") # Stott et al.

    gfrate <- fixed(0.28)
    label("Glomerular filtration rate (mL/min)") # Bivona et al. 2011

    # ------------------------------------------------------------------
    # Gastrointestinal absorption geometry and transit (Casteleyn et al. 2010;
    # gastric emptying Schwarz et al. 2002; transit Woting & Blaut 2018).
    # ------------------------------------------------------------------
    areasi <- fixed(0.3615)
    label("Small-intestine lumen surface area (dm^2)") # Casteleyn et al. 2010
    areali <- fixed(0.1234)
    label("Large-intestine lumen surface area (dm^2)") # Casteleyn et al. 2010
    gestc <- fixed(74)
    label("Gastric-emptying half-time (min)") # Schwarz et al. 2002
    tpasssi <- fixed(1.5)
    label("Small-intestine transit time (h)") # Woting & Blaut 2018
    tpassli <- fixed(8)
    label("Large-intestine transit time (h)") # Woting & Blaut 2018

    # ------------------------------------------------------------------
    # Physicochemical and partitioning parameters for AOH (Chemaxon QSAR,
    # qivivetools Berezhkovskiy tissue:blood partition, Lobell & Sivarajah
    # plasma binding, Burkhardt et al. 2009 Caco-2 permeability).
    # ------------------------------------------------------------------
    mw <- fixed(258.23)
    label("Molecular weight of AOH (g/mol)") # Chemaxon
    pc_liver <- fixed(2.2)
    label("Liver:blood partition coefficient (unitless)") # qivivetools Berezhkovskiy
    pc_rapidly_perfused <- fixed(2.215)
    label("Rapidly-perfused:blood partition coefficient (unitless)") # qivivetools
    pc_slowly_perfused <- fixed(2.621)
    label("Slowly-perfused:blood partition coefficient (unitless)") # qivivetools
    pc_fat <- fixed(7.9)
    label("Fat:blood partition coefficient (unitless)") # qivivetools
    pc_muscle <- fixed(1.39)
    label("Muscle:blood partition coefficient (unitless)") # qivivetools
    pc_kidney <- fixed(2.06)
    label("Kidney:blood partition coefficient (unitless)") # qivivetools
    pc_gut <- fixed(3.07)
    label("Gut-tissue:blood partition coefficient (unitless)") # qivivetools
    fu <- fixed(0.06)
    label("Fraction unbound in plasma (unitless)") # Lobell & Sivarajah
    logpapp <- fixed(-5.09)
    label("log10 Caco-2 apparent permeability, cm/s (unitless)") # Burkhardt et al. 2009

    # ------------------------------------------------------------------
    # Hepatic metabolism, RAT-derived constants in the mouse framework.
    # Phase-I Michaelis-Menten (Borsos et al. 2024, rat microsomal) and
    # phase-II UGT glucuronidation (Table 2, rat liver S9).
    # ------------------------------------------------------------------
    vlmp <- fixed(62)
    label("Microsomal protein per gram liver (mg/g)") # Smith et al. 2008 (rat)
    vls9 <- fixed(143)
    label("S9 protein per gram liver (mg/g)") # Wang et al. 2020 (rat)
    kmp1 <- fixed(78.7)
    label("Phase-I Michaelis constant (umol/L)") # Borsos et al. 2024 (rat)
    vmaxp1c <- fixed(0.00283)
    label("Phase-I Vmax per mg microsomal protein (umol/mg/min)") # Borsos et al. 2024 (rat)
    kmgluc <- fixed(8.5090)
    label("Glucuronidation Michaelis constant (umol/L)") # deposited code (Table 2 rat Km 8.70; code value used)
    vmaxglucc <- fixed(0.021437)
    label("Glucuronidation Vmax per mg S9 protein (umol/mg/min)") # Table 2 rat (Vmax 21.6 nmol/mg/min)

    # ------------------------------------------------------------------
    # Residual error. Deterministic PBPK; no residual-error magnitude is
    # reported, so propSd is held at zero rather than invented.
    # ------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual error; ZERO - not reported in source (fraction)")
  })

  model({
    # ================================================================
    # Tissue volumes (L) and blood flows (L/h). Deposited code S2. Cardiac
    # output is allometric (QC = qcoef*BW^0.75 L/min, then to L/h).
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

    qc <- qcoef * bw^0.75 * 60
    qp <- fq_portal_perfused * qc
    ql <- fq_liver * qc
    qr <- fq_rapidly_perfused * qc
    qs <- fq_slowly_perfused * qc
    qf <- fq_fat * qc
    qm <- fq_muscle * qc
    qk <- fq_kidney * qc
    qsi <- fq_small_intestine * qc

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

    # ================================================================
    # Target-tissue concentrations (umol/L = uM) and the primary blood
    # observation (ng/mL).
    # ================================================================
    Cliver <- cliv
    Ckidney <- ckid
    Ccolon <- cli
    Cfat <- cfat
    # Free (unbound) plasma concentration (umol/L); deposited code CVBAOH =
    # CBAOH * FUAOH. In the code fu enters only this reported output, not the
    # GFR urine term, despite the Methods prose - see the vignette Errata.
    Cc_unbound <- cb * fu
    Cc <- cbug
    Cc ~ prop(propSd)
  })
}
