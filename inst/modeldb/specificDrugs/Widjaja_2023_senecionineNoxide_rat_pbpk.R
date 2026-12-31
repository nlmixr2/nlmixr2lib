Widjaja_2023_senecionineNoxide_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBK (whole-body, flow-limited) for the pyrrolizidine",
    "alkaloid N-oxide senecionine N-oxide (SENO) with a coupled sub-model for",
    "its parent alkaloid senecionine (SEN) in the rat, coded in Berkeley",
    "Madonna. Each compound has six flow-limited tissue groups (blood, liver,",
    "fat, kidney, rapidly perfused, slowly perfused) plus a small-intestine",
    "lumen and a large-intestine lumen (the gut-microbiota compartment).",
    "SENO is reduced to SEN both anaerobically by gut microbiota in the",
    "large-intestine lumen (capacity-limited, Michaelis-Menten) and",
    "aerobically in the liver (first-order); the formed SEN feeds the SEN",
    "sub-model. SEN is cleared in the liver by capacity-limited overall",
    "metabolism and, in parallel, forms the glutathione conjugate 7-GS-DHP by",
    "first-order liver-S9 kinetics (the key endpoint of the study); both",
    "compounds are renally filtered. The 7-GS-DHP term is added to and",
    "subtracted from the SEN liver balance so it can be quantified without",
    "disturbing mass balance. Absorption is pre-systemic: oral bioavailability",
    "is applied as a bioavailability fraction on the small-intestine dose.",
    "The ODE system and all physiological, physicochemical and kinetic",
    "parameters are transcribed from the authors' deposited Berkeley Madonna",
    "code (Supplementary Material); the in vitro 7-GS-DHP kcat (Lslope2c) was",
    "newly measured in this study. Deterministic: no inter-individual",
    "variability or residual error is reported, so the model is for",
    "typical-value simulation. Dose SENO into si_seno and/or SEN into si_sen.",
    sep = " "
  )
  reference <- paste(
    "Widjaja F, Alhusainy W, Rietjens IMCM. Physiologically based kinetic",
    "modeling of senecionine N-oxide in rats as a new approach methodology to",
    "define the effects of dose and endpoint used on relative potency values",
    "of pyrrolizidine alkaloid N-oxides. Front Pharmacol. 2023;14:1125146.",
    "doi:10.3389/fphar.2023.1125146. PMCID: PMC10017778. The complete",
    "parameter list is Supplementary Table 1S and the complete Berkeley",
    "Madonna ODE listing is the Supplementary Material; the model extends",
    "the SENO/SEN rat PBK model of Widjaja et al. 2022 (Arch Toxicol) by",
    "adding 7-GS-DHP formation.",
    sep = " "
  )
  vignette <- "Widjaja_2023_senecionineNoxide"
  units <- list(
    time = "h",
    dosing = paste(
      "umol (SENO into si_seno and/or SEN into si_sen; an oral dose of",
      "D umol/kg bw is amt = D * BW umol, with bioavailability applied via",
      "f(si_seno)=F1 / f(si_sen)=F2)"
    ),
    concentration = "umol/L (= uM; blood concentration, blood used directly)"
  )

  # SENO enters the small-intestine lumen (si_seno) and/or SEN enters its own
  # small-intestine lumen (si_sen) as oral doses. All other states start at
  # zero. Running the SENO-dose scenario (dose si_seno only) and the
  # SEN-dose scenario (dose si_sen only) separately gives the two arms the
  # paper compares; the deposited code initialised both simultaneously.
  dosing <- c(
    "si_seno", # oral senecionine N-oxide into the small-intestine lumen
    "si_sen" # oral senecionine into the small-intestine lumen
  )

  covariateData <- list()

  # Every ODE state, in amount units (umol). The metabolite/excretion `a_*`
  # states are cumulative amounts formed or excreted (integrators); they carry
  # no volume and no concentration and exist so the mass balance closes and
  # the key outputs (7-GS-DHP amount, metabolite amount, urinary excretion)
  # can be read. The `auc_*` states integrate the blood concentration.
  compartmentData <- list(
    si_seno = list(
      analyte = "Senecionine N-oxide remaining in the small-intestine lumen (unabsorbed)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    li_seno = list(
      analyte = "Senecionine N-oxide in the large-intestine lumen (microbiota compartment)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_lim1_seno = list(
      analyte = "Senecionine N-oxide reduced to senecionine by gut microbiota in the large intestine (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    liver_seno = list(
      analyte = "Senecionine N-oxide in liver",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_lm1_seno = list(
      analyte = "Senecionine N-oxide reduced to senecionine in the liver, aerobic (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    fat_seno = list(
      analyte = "Senecionine N-oxide in fat tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_seno = list(
      analyte = "Senecionine N-oxide in kidney",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_gf_seno = list(
      analyte = "Senecionine N-oxide removed by glomerular filtration (cumulative urinary excretion)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    rapid_seno = list(
      analyte = "Senecionine N-oxide in rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    slow_seno = list(
      analyte = "Senecionine N-oxide in slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    blood_seno = list(
      analyte = "Senecionine N-oxide in blood",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    auc_seno = list(
      analyte = "Time integral of senecionine N-oxide blood concentration (AUC)",
      units = "umol*h/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    si_sen = list(
      analyte = "Senecionine remaining in the small-intestine lumen (unabsorbed)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    li_sen = list(
      analyte = "Senecionine in the large-intestine lumen (microbiota compartment)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    liver_sen = list(
      analyte = "Senecionine in liver",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_lm2_sen = list(
      analyte = "Senecionine cleared by overall hepatic metabolism (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_lm4_dhp = list(
      analyte = "7-GS-DHP (7-glutathionyl-dehydropyrrolizidine) formed from senecionine in the liver (cumulative); the Method-2 endpoint",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    fat_sen = list(
      analyte = "Senecionine in fat tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_sen = list(
      analyte = "Senecionine in kidney",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_gf_sen = list(
      analyte = "Senecionine removed by glomerular filtration (cumulative urinary excretion)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    rapid_sen = list(
      analyte = "Senecionine in rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    slow_sen = list(
      analyte = "Senecionine in slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    blood_sen = list(
      analyte = "Senecionine in blood",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    auc_sen = list(
      analyte = "Time integral of senecionine blood concentration (AUC); the Method-1 endpoint",
      units = "umol*h/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # All ODE states are paper-mechanistic PBK compartments named tissue + PA,
  # none in the canonical register; declared here so checkModelConventions()
  # does not flag them as non-canonical compartments.
  paper_specific_compartments <- c(
    "si_seno",
    "li_seno",
    "a_lim1_seno",
    "liver_seno",
    "a_lm1_seno",
    "fat_seno",
    "kidney_seno",
    "a_gf_seno",
    "rapid_seno",
    "slow_seno",
    "blood_seno",
    "auc_seno",
    "si_sen",
    "li_sen",
    "liver_sen",
    "a_lm2_sen",
    "a_lm4_dhp",
    "fat_sen",
    "kidney_sen",
    "a_gf_sen",
    "rapid_sen",
    "slow_sen",
    "blood_sen",
    "auc_sen"
  )
  paper_specific_parameters <- c(
    "f_oral_sen",
    "f_oral_seno",
    "f_feces_body_weight",
    "k_ileum_cecum_sen",
    "k_ileum_cecum_seno",
    "k_small_intestine_liver",
    "k_small_intestine_liver_sen",
    "kmlim1",
    "kmlm2",
    "lslope2c",
    "lslopec",
    "mwsen",
    "mwseno"
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = NA_integer_,
    disease_state = "healthy",
    weight_median = "0.25 kg (reference body weight)",
    dose_range = paste(
      "Simulated at an equimolar oral dose of 55 umol/kg bw (19.33 mg/kg SENO",
      "or 18.45 mg/kg SEN) matching the in vivo rat study of Yang et al. 2017;",
      "dose-dependence explored from 0.1 to 200 umol/kg bw"
    ),
    notes = paste(
      "NOT a population fit -- a deterministic in vitro-to-in silico PBK.",
      "Physiological parameters are rat reference values (Brown et al. 1997);",
      "tissue/blood partition coefficients and fractions unbound were computed",
      "with the QIVIVE tools of Wageningen Food Safety Research. Gut-microbial",
      "and hepatic SENO-reduction and SEN-depletion kinetics were inherited",
      "from Widjaja et al. 2022 (Arch Toxicol); the 7-GS-DHP formation kcat",
      "(Lslope2c, in vitro 0.0023 mL/min/mg S9, scaled to 0.1677 L/h) was newly",
      "measured here in pooled male Sprague-Dawley rat liver S9. The best fit",
      "to the in vivo REP values used oral bioavailability 0.082 (Wang et al.",
      "2011) and a fraction bioactivated of 0.20 (applied in the vignette's",
      "REP calculation, not in the ODEs). To mimic dose-dependent glutathione",
      "depletion when dosing SEN at high dose, the authors reduced Lslope2c to",
      "63% of its value (0.00145 mL/min/mg S9) at 55 umol/kg; the default here",
      "is the undepleted 0.0023 (see the vignette)."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Supplementary Table 1S / code block
    # 'Physiological parameters' (Brown et al. 1997)
    # =====================================================================
    bw <- fixed(0.250)
    label("Body weight of rat (kg)") # Table 1S, BW = 0.25
    fvol_fat <- fixed(0.070)
    label("Fat tissue volume as fraction of body weight (unitless)") # Table 1S, VFc
    fvol_liver <- fixed(0.034)
    label("Liver tissue volume as fraction of body weight (unitless)") # Table 1S, VLc
    fvol_blood <- fixed(0.074)
    label("Blood volume as fraction of body weight (unitless)") # Table 1S, VBc
    fvol_kidney <- fixed(0.007)
    label("Kidney volume as fraction of body weight (unitless)") # Table 1S, VKc
    fvol_rapidly_perfused <- fixed(0.041)
    label("Rapidly perfused tissue volume as fraction of body weight (unitless)") # Table 1S, VRc
    fvol_slowly_perfused <- fixed(0.774)
    label("Slowly perfused tissue volume as fraction of body weight (unitless)") # Table 1S, VSc

    qc <- fixed(5.380)
    label("Cardiac output (L/h)") # Table 1S, QC = 5.38 (= 15 * BW^0.74)
    fq_fat <- fixed(0.070)
    label("Fraction of cardiac output to fat (unitless)") # Table 1S, QFc
    fq_liver <- fixed(0.250)
    label("Fraction of cardiac output to liver (unitless)") # Table 1S, QLc
    fq_kidney <- fixed(0.141)
    label("Fraction of cardiac output to kidney (unitless)") # Table 1S, QKc
    fq_rapidly_perfused <- fixed(0.369)
    label("Fraction of cardiac output to rapidly perfused tissue (unitless)") # Table 1S, QRc (0.76 - QLc - QKc)
    fq_slowly_perfused <- fixed(0.170)
    label("Fraction of cardiac output to slowly perfused tissue (unitless)") # Table 1S, QSc (0.24 - QFc)

    # =====================================================================
    # Physicochemical parameters -- partition coefficients (QIVIVE tools,
    # WFSR); Table 1S. SENO Log P 0.5, SEN Log P 1.1 (XLogP3 3.0).
    # =====================================================================
    pc_fat_seno <- fixed(0.27)
    label("SENO fat/blood partition coefficient (unitless)") # Table 1S, PF_SENO
    pc_liver_seno <- fixed(0.82)
    label("SENO liver/blood partition coefficient (unitless)") # Table 1S, PL_SENO
    pc_kidney_seno <- fixed(0.88)
    label("SENO kidney/blood partition coefficient (unitless)") # Table 1S, PK_SENO
    pc_rapidly_perfused_seno <- fixed(0.91)
    label("SENO rapidly perfused tissue/blood partition coefficient (unitless)") # Table 1S, PR_SENO
    pc_slowly_perfused_seno <- fixed(0.72)
    label("SENO slowly perfused tissue/blood partition coefficient (unitless)") # Table 1S, PS_SENO
    pc_fat_sen <- fixed(0.42)
    label("SEN fat/blood partition coefficient (unitless)") # Table 1S, PF_SEN
    pc_liver_sen <- fixed(0.70)
    label("SEN liver/blood partition coefficient (unitless)") # Table 1S, PL_SEN
    pc_kidney_sen <- fixed(0.73)
    label("SEN kidney/blood partition coefficient (unitless)") # Table 1S, PK_SEN
    pc_rapidly_perfused_sen <- fixed(0.79)
    label("SEN rapidly perfused tissue/blood partition coefficient (unitless)") # Table 1S, PR_SEN
    pc_slowly_perfused_sen <- fixed(0.62)
    label("SEN slowly perfused tissue/blood partition coefficient (unitless)") # Table 1S, PS_SEN

    # =====================================================================
    # Kinetic parameters -- absorption/transfer rates (1/h), Table 1S
    # =====================================================================
    k_ileum_cecum_seno <- fixed(0.46)
    label("Transfer rate of SENO from lower ileum (small intestine) to cecum (large intestine) (1/h)") # Table 1S, kin1 (Kimura 2002)
    k_ileum_cecum_sen <- fixed(0.46)
    label("Transfer rate of SEN from lower ileum (small intestine) to cecum (large intestine) (1/h)") # Table 1S, kin2 (Kimura 2002)
    k_small_intestine_liver <- fixed(0.245)
    label("Transfer (absorption) rate of SENO from small intestine to liver (1/h)") # Table 1S, ka1 (Yang 2020; Chen 2018)
    k_large_intestine_liver <- fixed(0.245)
    label("Transfer (absorption) rate of SENO from large-intestine microbiota compartment to liver (1/h)") # Table 1S, ka2
    k_small_intestine_liver_sen <- fixed(1.552)
    label("Transfer (absorption) rate of SEN from small intestine to liver (1/h)") # Table 1S, kb1 (Yang 2020; Chen 2018)
    k_large_intestine_liver_sen <- fixed(1.552)
    label("Transfer (absorption) rate of SEN from large-intestine microbiota compartment to liver (1/h)") # Table 1S, kb2

    # =====================================================================
    # Kinetic parameters -- gut-microbial and hepatic metabolism, Table 1S
    # =====================================================================
    f_feces_body_weight <- fixed(0.0164)
    label("Fraction of feces to body weight; g feces per g bw (unitless)") # Table 1S, FBW (Hoskins & Zamcheck 1968)
    vmax_lim1c <- fixed(0.32)
    label("Unscaled Vmax for anaerobic SENO reduction to SEN by gut microbiota; per g feces (umol/h/g)") # Table 1S, VmaxLIM1c
    kmlim1 <- fixed(35.09)
    label("Km for anaerobic SENO reduction to SEN by gut microbiota (umol/L)") # Table 1S, KmLIM1
    s9pgl <- fixed(143)
    label("Liver S9 protein yield; S9 protein per g liver (mg/g)") # Table 1S, S9L (Punt 2008)
    lslopec <- fixed(0.0012)
    label("Unscaled slope (Vmax/Km) of aerobic SENO reduction to SEN by liver S9; per mg S9 (mL/min/mg)") # Table 1S, Lslopec
    vmax_lm2c <- fixed(0.56)
    label("Unscaled Vmax for aerobic SEN depletion (overall metabolism) by liver S9; per mg S9 (nmol/min/mg)") # Table 1S, VmaxLM2c
    kmlm2 <- fixed(24.39)
    label("Km for aerobic SEN depletion by liver S9 (umol/L)") # Table 1S, KmLM2
    lslope2c <- fixed(0.0023)
    label("Unscaled slope (Vmax/Km) of aerobic 7-GS-DHP formation from SEN by liver S9; per mg S9 (mL/min/mg)") # Table 1S, Lslope2c; in vitro kcat measured in this study (reduce to ~0.00145 to mimic GSH depletion when dosing SEN)

    # =====================================================================
    # Kinetic parameters -- renal excretion and plasma binding, Table 1S
    # =====================================================================
    gfr <- fixed(0.08)
    label("Glomerular filtration rate (L/h)") # Table 1S, GFR (0.0052 * BW * 60; Walton 2003)
    fu_blood_seno <- fixed(0.987)
    label("Fraction unbound of SENO (unitless)") # Table 1S, Fub_SENO (QIVIVE tools)
    fu_blood_sen <- fixed(0.491)
    label("Fraction unbound of SEN (unitless)") # Table 1S, Fub_SEN (QIVIVE tools)

    # =====================================================================
    # Run settings -- molecular weights and bioavailability, Table 1S
    # =====================================================================
    mwseno <- fixed(351.4)
    label("Molecular weight of SENO (g/mol)") # Table 1S, MWL_SENO
    mwsen <- fixed(335.4)
    label("Molecular weight of SEN (g/mol)") # Table 1S, MWL_SEN
    f_oral_seno <- fixed(0.082)
    label("Oral bioavailability of SENO; code toggles 1 or 0.082 (unitless)") # Table 1S, F1; default 0.082 (best fit to in vivo REP; Wang 2011)
    f_oral_sen <- fixed(0.082)
    label("Oral bioavailability of SEN; code toggles 1 or 0.082 (unitless)") # Table 1S, F2; default 0.082 (best fit to in vivo REP; Wang 2011)
  })

  model({
    # =====================================================================
    # Scaling calculations (Supplementary Material code)
    # =====================================================================
    # ---- tissue volumes (L) ---------------------------------------------
    VF <- fvol_fat * bw
    VL <- fvol_liver * bw
    VB <- fvol_blood * bw
    VK <- fvol_kidney * bw
    VR <- fvol_rapidly_perfused * bw
    VS <- fvol_slowly_perfused * bw
    # ---- grams of liver per kg bw, used in the S9 Vmax scaling ----------
    L <- fvol_liver * 1000
    # ---- blood flows (L/h) ----------------------------------------------
    QF <- fq_fat * qc
    QL <- fq_liver * qc
    QK <- fq_kidney * qc
    QR <- fq_rapidly_perfused * qc
    QS <- fq_slowly_perfused * qc
    # ---- scaled rate constants (umol/h, or L/h for first-order slopes) --
    # Gut microbiota: umol/h/g feces -> umol/h over the fecal mass.
    VmaxLIM1 <- vmax_lim1c * f_feces_body_weight * bw * 1000
    # Liver S9 first-order slopes: mL/min/mg -> L/h over the whole S9 pool.
    Lslope <- lslopec / 1000 * 60 * s9pgl * L * bw
    Lslope2 <- lslope2c / 1000 * 60 * s9pgl * L * bw
    # Liver S9 capacity-limited Vmax: nmol/min/mg -> umol/h over the S9 pool.
    VmaxLM2 <- vmax_lm2c / 1000 * 60 * s9pgl * L * bw

    # =====================================================================
    # Concentrations (umol/L). CV* are venous-equilibrium concentrations
    # leaving each tissue (tissue concentration / partition coefficient).
    # Lumen concentrations use the fecal mass FBW*BW.
    # =====================================================================
    CLI_seno <- li_seno / (f_feces_body_weight * bw)
    CL_seno <- liver_seno / VL
    CVL_seno <- CL_seno / pc_liver_seno
    CF_seno <- fat_seno / VF
    CVF_seno <- CF_seno / pc_fat_seno
    CK_seno <- kidney_seno / VK
    CVK_seno <- CK_seno / pc_kidney_seno
    CR_seno <- rapid_seno / VR
    CVR_seno <- CR_seno / pc_rapidly_perfused_seno
    CS_seno <- slow_seno / VS
    CVS_seno <- CS_seno / pc_slowly_perfused_seno
    CB_seno <- blood_seno / VB

    CL_sen <- liver_sen / VL
    CVL_sen <- CL_sen / pc_liver_sen
    CF_sen <- fat_sen / VF
    CVF_sen <- CF_sen / pc_fat_sen
    CK_sen <- kidney_sen / VK
    CVK_sen <- CK_sen / pc_kidney_sen
    CR_sen <- rapid_sen / VR
    CVR_sen <- CR_sen / pc_rapidly_perfused_sen
    CS_sen <- slow_sen / VS
    CVS_sen <- CS_sen / pc_slowly_perfused_sen
    CB_sen <- blood_sen / VB

    # =====================================================================
    # Reaction rates (umol/h)
    # =====================================================================
    # Anaerobic SENO reduction to SEN by gut microbiota (Michaelis-Menten).
    rLIM1 <- VmaxLIM1 * CLI_seno / (kmlim1 + CLI_seno)
    # Aerobic SENO reduction to SEN in liver (first-order).
    rLM1 <- Lslope * CVL_seno
    # Aerobic SEN overall metabolism in liver (Michaelis-Menten).
    rLM2 <- VmaxLM2 * CVL_sen / (kmlm2 + CVL_sen)
    # Aerobic 7-GS-DHP formation from SEN in liver (first-order).
    rLM4 <- Lslope2 * CVL_sen
    # Glomerular filtration (umol/h).
    rGF_seno <- gfr * CVK_seno * fu_blood_seno
    rGF_sen <- gfr * CVK_sen * fu_blood_sen

    # =====================================================================
    # Senecionine N-oxide (SENO) main-model ODEs
    # =====================================================================
    d/dt(si_seno) <- -k_ileum_cecum_seno * si_seno - k_small_intestine_liver * si_seno
    d/dt(li_seno) <- k_ileum_cecum_seno * si_seno - rLIM1 - k_large_intestine_liver * li_seno
    d/dt(a_lim1_seno) <- rLIM1
    d/dt(liver_seno) <- QL * (CB_seno - CVL_seno) - rLM1 +
      k_small_intestine_liver * si_seno + k_large_intestine_liver * li_seno
    d/dt(a_lm1_seno) <- rLM1
    d/dt(fat_seno) <- QF * (CB_seno - CVF_seno)
    d/dt(kidney_seno) <- QK * (CB_seno - CVK_seno) - rGF_seno
    d/dt(a_gf_seno) <- rGF_seno
    d/dt(rapid_seno) <- QR * (CB_seno - CVR_seno)
    d/dt(slow_seno) <- QS * (CB_seno - CVS_seno)
    d/dt(blood_seno) <- QL * CVL_seno + QF * CVF_seno + QK * CVK_seno +
      QR * CVR_seno + QS * CVS_seno - qc * CB_seno
    d/dt(auc_seno) <- CB_seno

    # =====================================================================
    # Senecionine (SEN) sub-model ODEs. SEN is fed by SENO reduction in the
    # large intestine (rLIM1) and liver (rLM1). The liver balance includes
    # the 7-GS-DHP term as -rLM4 + rLM4 (net zero) so 7-GS-DHP can be
    # quantified separately (a_lm4_dhp) without being double-counted in the
    # overall SEN clearance rLM2; the cancellation is kept implicit here by
    # simply not subtracting rLM4 from liver_sen.
    # =====================================================================
    d/dt(si_sen) <- -k_ileum_cecum_sen * si_sen - k_small_intestine_liver_sen * si_sen
    d/dt(li_sen) <- k_ileum_cecum_sen * si_sen - k_large_intestine_liver_sen * li_sen + rLIM1
    d/dt(liver_sen) <- QL * (CB_sen - CVL_sen) + k_small_intestine_liver_sen * si_sen + k_large_intestine_liver_sen * li_sen +
      rLM1 - rLM2
    d/dt(a_lm2_sen) <- rLM2
    d/dt(a_lm4_dhp) <- rLM4
    d/dt(fat_sen) <- QF * (CB_sen - CVF_sen)
    d/dt(kidney_sen) <- QK * (CB_sen - CVK_sen) - rGF_sen
    d/dt(a_gf_sen) <- rGF_sen
    d/dt(rapid_sen) <- QR * (CB_sen - CVR_sen)
    d/dt(slow_sen) <- QS * (CB_sen - CVS_sen)
    d/dt(blood_sen) <- QL * CVL_sen + QK * CVK_sen + QF * CVF_sen +
      QR * CVR_sen + QS * CVS_sen - qc * CB_sen
    d/dt(auc_sen) <- CB_sen

    # =====================================================================
    # Bioavailability: oral dose is pre-systemically reduced (deposited code
    # sets Init ASI = ODOSE * BW * F). Dose the nominal oral amount in umol.
    # =====================================================================
    f(si_seno) <- f_oral_seno
    f(si_sen) <- f_oral_sen

    # =====================================================================
    # Observations. Blood concentrations in umol/L; ng/mL = umol/L * g/mol.
    # Cc = administered N-oxide (SENO); Cc_sen = formed/administered SEN.
    # Deterministic model: no residual error or IIV is reported.
    # =====================================================================
    Cc <- CB_seno
    Cc_sen <- CB_sen
    Cc_ngml <- CB_seno * mwseno
    Cc_sen_ngml <- CB_sen * mwsen
  })
}
