Ren_2024_aloeemodin_rat <- function() {
  description <- paste(
    "Preclinical (rat, male Sprague-Dawley).",
    "PBK (whole-body, flow-limited) for the hydroxyanthraquinone aloe-emodin",
    "and its active metabolite rhein. Seven flow-limited aloe-emodin tissue",
    "groups (GI-tract lumen, liver, kidney, fat, rapidly perfused, slowly",
    "perfused, blood) plus a coupled six-compartment rhein sub-model (liver,",
    "kidney, fat, rapidly/slowly perfused, blood). Hepatic metabolism of",
    "aloe-emodin is capacity-limited (Michaelis-Menten): conversion to rhein",
    "(microsomal) and glucuronidation to three aloe-emodin glucuronides AEG1,",
    "AEG2, AEG3 (liver S9). Aloe-emodin is also eliminated by first-order",
    "biliary excretion and by glomerular filtration in the kidney; rhein is",
    "eliminated by first-order hepatic intrinsic clearance and glomerular",
    "filtration. Oral aloe-emodin enters the GI lumen (bioavailability Fa) and",
    "is absorbed first-pass into liver; an intravenous route doses blood",
    "directly. All kinetic constants come from in vitro rat liver microsome",
    "(aloe-emodin to rhein), rat liver S9 (glucuronidation) and primary rat",
    "hepatocyte (rhein clearance) incubations, scaled to the whole body.",
    "Deterministic: the publication reports no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Ren Q, Chen J, Wesseling S, Bouwmeester H, Rietjens IMCM. Physiologically",
    "based Kinetic Modeling-Facilitated Quantitative In Vitro to In Vivo",
    "Extrapolation to Predict the Effects of Aloe-Emodin in Rats and Humans.",
    "J Agric Food Chem. 2024;72(29):16163-16175. doi:10.1021/acs.jafc.4c00969.",
    "PMCID: PMC11273626. Microsomal aloe-emodin-to-rhein kinetics Table 1;",
    "glucuronidation kinetics Table 2 (rat); physiological parameters",
    "Table S1; physicochemical/partition parameters Table S2; the complete",
    "Berkeley Madonna ODE listing (rat) with all scaling factors is the",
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
  # directly (the deposited code routes IV through an instantaneous "needle"
  # compartment kn = 1e6, reproduced here by a bolus into blood).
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
    a_rhein_cleared = list(
      analyte = "Rhein cleared by hepatic intrinsic clearance (cumulative)",
      units = "umol",
      specimen = "not applicable",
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
    "a_rhein_cleared",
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
    "cell_dl",
    "kmag1",
    "kmag2",
    "kmag3",
    "kmrh",
    "mppgl",
    "vls9"
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = NA_integer_,
    disease_state = "healthy",
    weight_median = "0.25 kg (reference body weight; variable by study)",
    dose_range = paste(
      "Model evaluated against reported in vivo rat data: single intravenous",
      "5 mg/kg bw (Figure 6) and single oral 40 and 300 mg/kg bw (Table 4)"
    ),
    notes = paste(
      "NOT a population fit -- a deterministic in vitro-in silico PBK model",
      "coded in Berkeley Madonna. Physiological parameters are rat reference",
      "values (Table S1); tissue/blood partition coefficients were predicted by",
      "the Rodgers & Rowland method via the QIVIVE tools v2.0 and divided by",
      "the blood/plasma ratio (Table S2). Aloe-emodin-to-rhein microsomal",
      "kinetics (Table 1), glucuronidation S9 kinetics (Table 2) and rhein",
      "hepatocyte clearance (Figure 5) were all measured in vitro in rat",
      "matrices in the present study and scaled to the whole body. The",
      "absorption ka = 0.21 /h and Fa = 0.26 come from the pkCSM/QSAR",
      "Log Papp prediction (an alternative fitted set ka = 4 /h, Fa = 0.022",
      "reproduced the oral profile of Yu et al. but was not the default; see",
      "the vignette)."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table S1 / SI PBK code (rat)
    # =====================================================================
    bw <- fixed(0.25)
    label("Body weight (kg)") # SI code, BW = 0.250 {Kg} (variable by study)
    fvol_fat <- fixed(0.070)
    label("Fat volume as fraction of body weight (unitless)") # SI code, VFc; Table S1 fat 7.0%
    fvol_liver <- fixed(0.034)
    label("Liver volume as fraction of body weight (unitless)") # SI code, VLc; Table S1 liver 3.4%
    fvol_kidney <- fixed(0.007)
    label("Kidney volume as fraction of body weight (unitless)") # SI code, VKc; Table S1 kidney 0.7%
    fvol_blood <- fixed(0.074)
    label("Blood volume as fraction of body weight (unitless)") # SI code, VBc; Table S1 blood 7.4%
    fvol_rapidly_perfused <- fixed(0.091)
    label("Rapidly perfused tissue volume as fraction of body weight (unitless)") # SI code, VRc; Table S1 9.1%
    fvol_slowly_perfused <- fixed(0.724)
    label("Slowly perfused tissue volume as fraction of body weight (unitless)") # SI code, VSc; Table S1 72.4%

    # ---- blood-flow fractions (SI code; Table S1 % cardiac output) ------
    fq_fat <- fixed(0.090)
    label("Fraction of cardiac output to fat (unitless)") # SI code, QFc; Table S1 fat 9.0%
    fq_liver <- fixed(0.250)
    label("Fraction of cardiac output to liver (unitless)") # SI code, QLc; Table S1 liver 25.0%
    fq_kidney <- fixed(0.200)
    label("Fraction of cardiac output to kidney (unitless)") # SI code, QKc; Table S1 kidney 20.0%
    fq_rapidly_perfused <- fixed(0.316)
    label("Fraction of cardiac output to rapidly perfused tissue (unitless)") # SI code, QRc; Table S1 31.6%
    fq_slowly_perfused <- fixed(0.144)
    label("Fraction of cardiac output to slowly perfused tissue (unitless)") # SI code, QSc; Table S1 14.4%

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

    bprrh <- fixed(0.95)
    label("Rhein blood/plasma ratio (unitless)") # Table S2 (rat); SI code BPRRH = 0.95
    pc_fat_rh <- fixed(0.14)
    label("Rhein fat/blood partition coefficient (unitless)") # Table S2; SI code PFRH
    pc_liver_rh <- fixed(0.33)
    label("Rhein liver/blood partition coefficient (unitless)") # Table S2 (rat); SI code PLRH = 0.33
    pc_kidney_rh <- fixed(0.41)
    label("Rhein kidney/blood partition coefficient (unitless)") # Table S2; SI code PKRH
    pc_rapidly_perfused_rh <- fixed(0.39)
    label("Rhein rapidly perfused tissue/blood partition coefficient (unitless)") # Table S2; SI code PRRH
    pc_slowly_perfused_rh <- fixed(0.34)
    label("Rhein slowly perfused tissue/blood partition coefficient (unitless)") # Table S2; SI code PSRH

    # =====================================================================
    # Absorption / excretion rate constants -- SI code (rat)
    # =====================================================================
    ka <- fixed(0.21)
    label("Aloe-emodin oral absorption rate constant, GI lumen to liver (1/h)") # SI code, ka = 0.21 (pkCSM Log Papp QSAR)
    fa <- fixed(0.26)
    label("Aloe-emodin oral fraction of dose absorbed (unitless)") # SI code, Fa = 0.26 (pkCSM Log Papp QSAR)
    kb <- fixed(1)
    label("Aloe-emodin biliary excretion rate constant (1/h)") # SI code, kb = 1 (assumed)
    gfr <- fixed(5.2)
    label("Glomerular filtration rate; per kg body weight (mL/min/kg)") # SI code, GF = 5.2 (rat)

    # =====================================================================
    # In vitro-to-in vivo Vmax scaling factors -- SI code (rat)
    # =====================================================================
    mppgl <- fixed(46)
    label("Liver microsomal protein yield; mg microsomal protein per g liver (mg/g)") # SI code, MPL = 46 (rat)
    vls9 <- fixed(165)
    label("Liver S9 protein yield; mg S9 protein per g liver (mg/g)") # SI code, VLS9 = 165 (rat)

    # =====================================================================
    # Hepatic conversion of aloe-emodin to rhein (microsomes) -- Table 1
    # unscaled Vmax {nmol/min/mg microsomal protein}; Km {uM}
    # =====================================================================
    vmax_rhc <- fixed(0.4716)
    label("Unscaled Vmax, aloe-emodin to rhein; per mg microsomal protein (nmol/min/mg)") # SI code VmaxRHc; Table 1 unscaled Vmax 0.472 (rat)
    kmrh <- fixed(4.314)
    label("Km, aloe-emodin to rhein (uM)") # SI code KmRH; Table 1 Km 4.31 (rat)

    # =====================================================================
    # Hepatic glucuronidation of aloe-emodin (liver S9) -- Table 2 (rat)
    # unscaled Vmax {nmol/min/mg S9 protein}; Km {uM}
    # =====================================================================
    vmax_ag1c <- fixed(0.7993)
    label("Unscaled Vmax, aloe-emodin glucuronide 1 (AEG1); per mg S9 (nmol/min/mg)") # SI code VmaxAG1c; Table 2 AEG1 Vmax 0.799 (rat)
    vmax_ag2c <- fixed(0.2135)
    label("Unscaled Vmax, aloe-emodin glucuronide 2 (AEG2); per mg S9 (nmol/min/mg)") # SI code VmaxAG2c; Table 2 AEG2 Vmax 0.214 (rat)
    vmax_ag3c <- fixed(0.1259)
    label("Unscaled Vmax, aloe-emodin glucuronide 3 (AEG3); per mg S9 (nmol/min/mg)") # SI code VmaxAG3c; Table 2 AEG3 Vmax 0.126 (rat)
    kmag1 <- fixed(11.05)
    label("Km, aloe-emodin glucuronide 1 (AEG1) (uM)") # SI code KmAG1; Table 2 AEG1 Km 11.1 (rat)
    kmag2 <- fixed(9.914)
    label("Km, aloe-emodin glucuronide 2 (AEG2) (uM)") # SI code KmAG2; Table 2 AEG2 Km 9.91 (rat)
    kmag3 <- fixed(12.52)
    label("Km, aloe-emodin glucuronide 3 (AEG3) (uM)") # SI code KmAG3; Table 2 AEG3 Km 12.5 (rat)

    # =====================================================================
    # Hepatic intrinsic clearance of rhein (primary hepatocytes) -- Fig 5
    # =====================================================================
    clint_hepatic_rh <- fixed(0.003836)
    label("Rhein in vitro hepatic intrinsic clearance; per million cells (mL/min/1e6 cells)") # SI code CLintHepRH; Figure 5 (rat hepatocytes)
    cell_dl <- fixed(135000)
    label("Hepatocyte number; million cells per kg liver (1e6 cells/kg)") # SI code CellDL = 135*1000 (1.35e8 cells/g liver)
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
    # ---- scaled rhein hepatic intrinsic clearance (L/h) -----------------
    CLintRH <- cell_dl * VL * (clint_hepatic_rh * 60 * 1e-3)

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
    rRHcl <- CLintRH * CVLRH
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
    # formed in liver by rRHform and cleared by hepatic intrinsic clearance.
    # =====================================================================
    d/dt(liver_rhein) <- QL * (CBRH - CVLRH) + rRHform - rRHcl
    d/dt(a_rhein_cleared) <- rRHcl
    d/dt(kidney_rhein) <- QK * (CBRH - CVKRH) - rGFrh
    d/dt(a_urine_rhein) <- rGFrh
    d/dt(fat_rhein) <- QF * (CBRH - CVFRH)
    d/dt(rapid_rhein) <- QR * (CBRH - CVRRH)
    d/dt(slow_rhein) <- QS * (CBRH - CVSRH)
    d/dt(blood_rhein) <- QF * CVFRH + QL * CVLRH + QK * CVKRH +
      QS * CVSRH + QR * CVRRH - (QF + QL + QK + QS + QR) * CBRH

    # =====================================================================
    # Observations: blood concentrations (umol/L = uM), the quantities the
    # paper compares to in vivo data in Figure 6. CPAE / CPRH (plasma) are
    # also available as model outputs.
    # =====================================================================
    Cc <- CBAE
    Cc_rhein <- CBRH
    # No residual-error or IIV model: Ren 2024 is a deterministic
    # in vitro-in silico PBK model and reports neither.
  })
}
