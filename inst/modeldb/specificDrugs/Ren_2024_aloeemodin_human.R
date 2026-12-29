Ren_2024_aloeemodin_human <- function() {
  description <- paste(
    "PBK (whole-body, flow-limited) for the hydroxyanthraquinone aloe-emodin",
    "and its active metabolite rhein in the adult human. Seven flow-limited",
    "aloe-emodin tissue groups (GI-tract lumen, liver, kidney, fat, rapidly",
    "perfused, slowly perfused, blood) plus a coupled six-compartment rhein",
    "sub-model (liver, kidney, fat, rapidly/slowly perfused, blood). Hepatic",
    "metabolism of aloe-emodin is capacity-limited (Michaelis-Menten):",
    "conversion to rhein (microsomal) and glucuronidation to three",
    "aloe-emodin glucuronides AEG1, AEG2, AEG3 (liver S9). Aloe-emodin is also",
    "eliminated by first-order biliary excretion and by glomerular filtration;",
    "rhein is eliminated by glomerular filtration only (human hepatic rhein",
    "clearance is reported as zero). Oral aloe-emodin enters the GI lumen",
    "(bioavailability Fa) and is absorbed first-pass into liver; an intravenous",
    "route doses blood directly. All kinetic constants come from in vitro human",
    "liver microsome (aloe-emodin to rhein), human liver S9 (glucuronidation)",
    "and primary human hepatocyte (rhein clearance = 0) incubations, scaled to",
    "the whole body. The human model is used for the QIVIVE application; it",
    "could not be evaluated against human in vivo data (none available) and was",
    "assumed validated by adequate performance of the companion rat model.",
    "Deterministic: the publication reports no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Ren Q, Chen J, Wesseling S, Bouwmeester H, Rietjens IMCM. Physiologically",
    "based Kinetic Modeling-Facilitated Quantitative In Vitro to In Vivo",
    "Extrapolation to Predict the Effects of Aloe-Emodin in Rats and Humans.",
    "J Agric Food Chem. 2024;72(29):16163-16175. doi:10.1021/acs.jafc.4c00969.",
    "PMCID: PMC11273626. Microsomal aloe-emodin-to-rhein kinetics Table 1;",
    "glucuronidation kinetics Table 3 (human); physiological parameters",
    "Table S1; physicochemical/partition parameters Table S2; the complete",
    "Berkeley Madonna ODE listing (human) with all scaling factors is the",
    "Supporting Information PBK model code.",
    sep = " "
  )
  vignette <- "Ren_2024_aloeemodin"
  units <- list(
    time = "h",
    dosing = paste(
      "umol (aloe-emodin; an oral dose of D mg/kg body weight is",
      "amt = D * BW * 1000 / 270.24 umol into the GI lumen with",
      "bioavailability Fa, or into blood for an intravenous dose)"
    ),
    concentration = "umol/L (= uM) in blood; divide by the blood/plasma ratio for plasma"
  )

  # Oral aloe-emodin enters the GI lumen (code Init AStAE = ODOSEumol*Fa, i.e.
  # bioavailability Fa applied via f(gi)); an intravenous dose goes to blood
  # directly. The human application in the paper is oral only; the IV route is
  # retained from the model structure for generality.
  dosing <- c(
    "gi", # oral aloe-emodin into the GI lumen
    "blood" # intravenous aloe-emodin into blood
  )

  # Every ODE state is in amount units (umol). The a_* states are cumulative
  # amounts formed or excreted (integrators); they carry no volume and no
  # concentration and exist so the mass balance closes and the metabolite /
  # excretion outputs can be read.
  compartmentData <- list(
    gi = list(
      analyte = "Aloe-emodin remaining in the GI-tract lumen (unabsorbed)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    liver = list(
      analyte = "Aloe-emodin in liver tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_bile = list(
      analyte = "Aloe-emodin excreted via bile (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_rhein_formed = list(
      analyte = "Aloe-emodin metabolized to rhein in liver (cumulative; source term for the rhein sub-model)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_aeg1 = list(
      analyte = "Aloe-emodin glucuronide 1 (AEG1) formed in liver (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_aeg2 = list(
      analyte = "Aloe-emodin glucuronide 2 (AEG2) formed in liver (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_aeg3 = list(
      analyte = "Aloe-emodin glucuronide 3 (AEG3) formed in liver (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    kidney = list(
      analyte = "Aloe-emodin in kidney tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_urine_ae = list(
      analyte = "Aloe-emodin excreted to urine via glomerular filtration (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    fat = list(
      analyte = "Aloe-emodin in fat tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    rapid = list(
      analyte = "Aloe-emodin in rapidly perfused tissue (brain, heart, lung)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    slow = list(
      analyte = "Aloe-emodin in slowly perfused tissue (skin, muscle, bone)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    blood = list(
      analyte = "Aloe-emodin in blood",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    liver_rhein = list(
      analyte = "Rhein in liver tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_rhein = list(
      analyte = "Rhein in kidney tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_urine_rhein = list(
      analyte = "Rhein excreted to urine via glomerular filtration (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    fat_rhein = list(
      analyte = "Rhein in fat tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    rapid_rhein = list(
      analyte = "Rhein in rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    slow_rhein = list(
      analyte = "Rhein in slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    blood_rhein = list(
      analyte = "Rhein in blood",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  # All ODE states are paper-mechanistic PBK compartments. `liver`, `kidney`
  # and `blood` are canonical; the rest are declared here.
  paper_specific_compartments <- c(
    "gi",
    "a_bile",
    "a_rhein_formed",
    "a_aeg1",
    "a_aeg2",
    "a_aeg3",
    "a_urine_ae",
    "fat",
    "rapid",
    "slow",
    "liver_rhein",
    "kidney_rhein",
    "a_urine_rhein",
    "fat_rhein",
    "rapid_rhein",
    "slow_rhein",
    "blood_rhein"
  )
  paper_specific_parameters <- c(
    "bprae",
    "bprrh",
    "kmag1",
    "kmag2",
    "kmag3",
    "kmrh",
    "mppgl",
    "vls9"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy adults",
    weight_median = "60 kg (reference body weight)",
    dose_range = paste(
      "QIVIVE application for aloe-emodin intake from food supplements and",
      "herbal medicines; estimated daily intakes 0.00017-1.9 mg/kg bw per day",
      "(Tables S3, S4). No human in vivo kinetic data were available for",
      "evaluation."
    ),
    notes = paste(
      "NOT a population fit -- a deterministic in vitro-in silico PBK model",
      "coded in Berkeley Madonna. Physiological parameters are human reference",
      "values (Table S1); tissue/blood partition coefficients were predicted by",
      "the Rodgers & Rowland method via the QIVIVE tools v2.0 and divided by",
      "the blood/plasma ratio (Table S2). Aloe-emodin-to-rhein microsomal",
      "kinetics (Table 1) and glucuronidation S9 kinetics (Table 3) were",
      "measured in vitro in human matrices and scaled to the whole body. The",
      "in vitro hepatic clearance of rhein in primary human hepatocytes was",
      "reported as zero, so the human rhein sub-model has no hepatic clearance",
      "(CLintRH fixed at 0). The absorption ka = 0.14 /h and Fa = 0.36 come",
      "from the pkCSM/QSAR Log Papp prediction. The human model could not be",
      "evaluated against human in vivo data and was assumed validated by the",
      "companion rat model."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table S1 / SI PBK code (human)
    # =====================================================================
    bw <- fixed(60)
    label("Body weight (kg)") # SI code, BW = 60 {Kg}
    fvol_fat <- fixed(0.214)
    label("Fat volume as fraction of body weight (unitless)") # SI code, VFc; Table S1 fat 21.4%
    fvol_liver <- fixed(0.026)
    label("Liver volume as fraction of body weight (unitless)") # SI code, VLc; Table S1 liver 2.6%
    fvol_kidney <- fixed(0.004)
    label("Kidney volume as fraction of body weight (unitless)") # SI code, VKc; Table S1 kidney 0.4%
    fvol_blood <- fixed(0.079)
    label("Blood volume as fraction of body weight (unitless)") # SI code, VBc; Table S1 blood 7.9%
    fvol_rapidly_perfused <- fixed(0.064)
    label("Rapidly perfused tissue volume as fraction of body weight (unitless)") # SI code, VRc; Table S1 5.0% (code 0.064)
    fvol_slowly_perfused <- fixed(0.613)
    label("Slowly perfused tissue volume as fraction of body weight (unitless)") # SI code, VSc; Table S1 58% (code 0.613)

    # ---- blood-flow fractions (SI code; Table S1 % cardiac output) ------
    fq_fat <- fixed(0.052)
    label("Fraction of cardiac output to fat (unitless)") # SI code, QFc; Table S1 fat 5.2%
    fq_liver <- fixed(0.227)
    label("Fraction of cardiac output to liver (unitless)") # SI code, QLc; Table S1 liver 22.7%
    fq_kidney <- fixed(0.175)
    label("Fraction of cardiac output to kidney (unitless)") # SI code, QKc; Table S1 kidney 17.5%
    fq_rapidly_perfused <- fixed(0.255)
    label("Fraction of cardiac output to rapidly perfused tissue (unitless)") # SI code, QRc; Table S1 25.5%
    fq_slowly_perfused <- fixed(0.291)
    label("Fraction of cardiac output to slowly perfused tissue (unitless)") # SI code, QSc; Table S1 29.1%

    # =====================================================================
    # Physicochemical / partition parameters -- Table S2 / SI code
    # tissue/blood partition = tissue/plasma (Rodgers & Rowland) / BPR
    # =====================================================================
    bprae <- fixed(0.55)
    label("Aloe-emodin blood/plasma ratio (unitless)") # Table S2; SI code BPRAE = 0.55 (1 - hematocrit, assumed)
    pc_fat_ae <- fixed(6.42)
    label("Aloe-emodin fat/blood partition coefficient (unitless)") # Table S2; SI code PFAE
    pc_liver_ae <- fixed(1.89)
    label("Aloe-emodin liver/blood partition coefficient (unitless)") # Table S2; SI code PLAE
    pc_kidney_ae <- fixed(1.85)
    label("Aloe-emodin kidney/blood partition coefficient (unitless)") # Table S2; SI code PKAE
    pc_rapidly_perfused_ae <- fixed(2.44)
    label("Aloe-emodin rapidly perfused tissue/blood partition coefficient (unitless)") # Table S2; SI code PRAE
    pc_slowly_perfused_ae <- fixed(2.77)
    label("Aloe-emodin slowly perfused tissue/blood partition coefficient (unitless)") # Table S2; SI code PSAE

    bprrh <- fixed(0.96)
    label("Rhein blood/plasma ratio (unitless)") # Table S2 (human); SI code BPRRH = 0.96
    pc_fat_rh <- fixed(0.14)
    label("Rhein fat/blood partition coefficient (unitless)") # Table S2; SI code PFRH
    pc_liver_rh <- fixed(0.32)
    label("Rhein liver/blood partition coefficient (unitless)") # Table S2 (human); SI code PLRH = 0.32
    pc_kidney_rh <- fixed(0.41)
    label("Rhein kidney/blood partition coefficient (unitless)") # Table S2; SI code PKRH
    pc_rapidly_perfused_rh <- fixed(0.39)
    label("Rhein rapidly perfused tissue/blood partition coefficient (unitless)") # Table S2; SI code PRRH
    pc_slowly_perfused_rh <- fixed(0.34)
    label("Rhein slowly perfused tissue/blood partition coefficient (unitless)") # Table S2; SI code PSRH

    # =====================================================================
    # Absorption / excretion rate constants -- SI code (human)
    # =====================================================================
    ka <- fixed(0.14)
    label("Aloe-emodin oral absorption rate constant, GI lumen to liver (1/h)") # SI code, ka = 0.14 (pkCSM Log Papp QSAR)
    fa <- fixed(0.36)
    label("Aloe-emodin oral fraction of dose absorbed (unitless)") # SI code, Fa = 0.36 (pkCSM Log Papp QSAR)
    kb <- fixed(1)
    label("Aloe-emodin biliary excretion rate constant (1/h)") # SI code, kb = 1 (assumed)
    gfr <- fixed(1.8)
    label("Glomerular filtration rate; per kg body weight (mL/min/kg)") # SI code, GF = 1.8 (human)

    # =====================================================================
    # In vitro-to-in vivo Vmax scaling factors -- SI code (human)
    # =====================================================================
    mppgl <- fixed(40)
    label("Liver microsomal protein yield; mg microsomal protein per g liver (mg/g)") # SI code, MPL = 40 (human)
    vls9 <- fixed(120.7)
    label("Liver S9 protein yield; mg S9 protein per g liver, 40 microsomal + 80.7 cytosolic (mg/g)") # SI code, VLS9 = 120.7 (human)

    # =====================================================================
    # Hepatic conversion of aloe-emodin to rhein (microsomes) -- Table 1
    # unscaled Vmax {nmol/min/mg microsomal protein}; Km {uM}
    # =====================================================================
    vmax_rhc <- fixed(0.07859)
    label("Unscaled Vmax, aloe-emodin to rhein; per mg microsomal protein (nmol/min/mg)") # SI code VmaxRHc; Table 1 unscaled Vmax 0.0786 (human)
    kmrh <- fixed(16.88)
    label("Km, aloe-emodin to rhein (uM)") # SI code KmRH; Table 1 Km 16.9 (human)

    # =====================================================================
    # Hepatic glucuronidation of aloe-emodin (liver S9) -- Table 3 (human)
    # unscaled Vmax {nmol/min/mg S9 protein}; Km {uM}
    # =====================================================================
    vmax_ag1c <- fixed(0.1291)
    label("Unscaled Vmax, aloe-emodin glucuronide 1 (AEG1); per mg S9 (nmol/min/mg)") # SI code VmaxAG1c; Table 3 AEG1 Vmax 0.129 (human)
    vmax_ag2c <- fixed(0.1307)
    label("Unscaled Vmax, aloe-emodin glucuronide 2 (AEG2); per mg S9 (nmol/min/mg)") # SI code VmaxAG2c; Table 3 AEG2 Vmax 0.131 (human)
    vmax_ag3c <- fixed(0.09611)
    label("Unscaled Vmax, aloe-emodin glucuronide 3 (AEG3); per mg S9 (nmol/min/mg)") # SI code VmaxAG3c; Table 3 AEG3 Vmax 0.0961 (human)
    kmag1 <- fixed(11.37)
    label("Km, aloe-emodin glucuronide 1 (AEG1) (uM)") # SI code KmAG1; Table 3 AEG1 Km 11.4 (human)
    kmag2 <- fixed(9.776)
    label("Km, aloe-emodin glucuronide 2 (AEG2) (uM)") # SI code KmAG2; Table 3 AEG2 Km 9.78 (human)
    kmag3 <- fixed(11.39)
    label("Km, aloe-emodin glucuronide 3 (AEG3) (uM)") # SI code KmAG3; Table 3 AEG3 Km 11.4 (human)

    # =====================================================================
    # Hepatic intrinsic clearance of rhein -- 0 for humans (reported from
    # primary human hepatocyte incubations); the rhein sub-model therefore
    # has no hepatic clearance term.
    # =====================================================================
    clint_hepatic_rh <- fixed(0)
    label("Rhein scaled hepatic intrinsic clearance (L/h)") # SI code / Section 3.2: human in vitro clearance of rhein = 0
  })

  model({
    # =====================================================================
    # Scaling calculations (SI PBK code)
    # =====================================================================
    # ---- tissue volumes (L) ---------------------------------------------
    VF <- fvol_fat * bw
    VL <- fvol_liver * bw
    VK <- fvol_kidney * bw
    VB <- fvol_blood * bw
    VR <- fvol_rapidly_perfused * bw
    VS <- fvol_slowly_perfused * bw
    # ---- cardiac output and blood flows (L/h) ---------------------------
    QC <- 15 * bw^0.74
    QF <- fq_fat * QC
    QL <- fq_liver * QC
    QK <- fq_kidney * QC
    QR <- fq_rapidly_perfused * QC
    QS <- fq_slowly_perfused * QC
    # ---- scaled glomerular filtration rate (L/h) ------------------------
    GFR <- gfr / 1000 * bw * 60
    # ---- scaled Vmax values (umol/h) ------------------------------------
    # Microsomal: nmol/min/mg -> umol/h over the whole liver microsomal pool.
    VmaxRH <- vmax_rhc / 1000 * 60 * mppgl * VL * 1000
    # Liver S9: nmol/min/mg -> umol/h over the whole liver S9 pool.
    VmaxAG1 <- vmax_ag1c / 1000 * 60 * vls9 * VL * 1000
    VmaxAG2 <- vmax_ag2c / 1000 * 60 * vls9 * VL * 1000
    VmaxAG3 <- vmax_ag3c / 1000 * 60 * vls9 * VL * 1000

    # =====================================================================
    # Concentrations (umol/L). CV* are venous-equilibrium concentrations
    # leaving each tissue (tissue concentration / partition coefficient).
    # =====================================================================
    CLAE <- liver / VL
    CVLAE <- CLAE / pc_liver_ae
    CKAE <- kidney / VK
    CVKAE <- CKAE / pc_kidney_ae
    CFAE <- fat / VF
    CVFAE <- CFAE / pc_fat_ae
    CRAE <- rapid / VR
    CVRAE <- CRAE / pc_rapidly_perfused_ae
    CSAE <- slow / VS
    CVSAE <- CSAE / pc_slowly_perfused_ae
    CBAE <- blood / VB
    CPAE <- CBAE / bprae

    CLRH <- liver_rhein / VL
    CVLRH <- CLRH / pc_liver_rh
    CKRH <- kidney_rhein / VK
    CVKRH <- CKRH / pc_kidney_rh
    CFRH <- fat_rhein / VF
    CVFRH <- CFRH / pc_fat_rh
    CRRH <- rapid_rhein / VR
    CVRRH <- CRRH / pc_rapidly_perfused_rh
    CSRH <- slow_rhein / VS
    CVSRH <- CSRH / pc_slowly_perfused_rh
    CBRH <- blood_rhein / VB
    CPRH <- CBRH / bprrh

    # =====================================================================
    # Capacity-limited (Michaelis-Menten) hepatic rates and first-order
    # excretion rates (umol/h), all driven by the venous liver / kidney
    # equilibrium concentration.
    # =====================================================================
    rRHform <- VmaxRH * CVLAE / (kmrh + CVLAE)
    rAEG1 <- VmaxAG1 * CVLAE / (kmag1 + CVLAE)
    rAEG2 <- VmaxAG2 * CVLAE / (kmag2 + CVLAE)
    rAEG3 <- VmaxAG3 * CVLAE / (kmag3 + CVLAE)
    rBile <- kb * liver
    rGFae <- GFR * CVKAE
    rRHcl <- clint_hepatic_rh * CVLRH
    rGFrh <- GFR * CVKRH

    # =====================================================================
    # Aloe-emodin main-model ODEs (SI code 'Main model calculations: AE')
    # Oral dose enters gi (f = Fa); absorption ka moves it first-pass to
    # liver. IV dose enters blood directly.
    # =====================================================================
    d/dt(gi) <- -ka * gi
    f(gi) <- fa
    d/dt(liver) <- ka * gi + QL * (CBAE - CVLAE) -
      rBile - rRHform - rAEG1 - rAEG2 - rAEG3
    d/dt(a_bile) <- rBile
    d/dt(a_rhein_formed) <- rRHform
    d/dt(a_aeg1) <- rAEG1
    d/dt(a_aeg2) <- rAEG2
    d/dt(a_aeg3) <- rAEG3
    d/dt(kidney) <- QK * (CBAE - CVKAE) - rGFae
    d/dt(a_urine_ae) <- rGFae
    d/dt(fat) <- QF * (CBAE - CVFAE)
    d/dt(rapid) <- QR * (CBAE - CVRAE)
    d/dt(slow) <- QS * (CBAE - CVSAE)
    d/dt(blood) <- QF * CVFAE + QL * CVLAE + QK * CVKAE +
      QS * CVSAE + QR * CVRAE - (QF + QL + QK + QS + QR) * CBAE

    # =====================================================================
    # Rhein sub-model ODEs (SI code 'sub-model calculations: RH'). Rhein is
    # formed in liver by rRHform; human hepatic clearance (rRHcl) is zero.
    # =====================================================================
    d/dt(liver_rhein) <- QL * (CBRH - CVLRH) + rRHform - rRHcl
    d/dt(kidney_rhein) <- QK * (CBRH - CVKRH) - rGFrh
    d/dt(a_urine_rhein) <- rGFrh
    d/dt(fat_rhein) <- QF * (CBRH - CVFRH)
    d/dt(rapid_rhein) <- QR * (CBRH - CVRRH)
    d/dt(slow_rhein) <- QS * (CBRH - CVSRH)
    d/dt(blood_rhein) <- QF * CVFRH + QL * CVLRH + QK * CVKRH +
      QS * CVSRH + QR * CVRRH - (QF + QL + QK + QS + QR) * CBRH

    # =====================================================================
    # Observations: blood concentrations (umol/L = uM). CPAE / CPRH (plasma)
    # are also available as model outputs.
    # =====================================================================
    Cc <- CBAE
    Cc_rhein <- CBRH
    # No residual-error or IIV model: Ren 2024 is a deterministic
    # in vitro-in silico PBK model and reports neither.
  })
}
