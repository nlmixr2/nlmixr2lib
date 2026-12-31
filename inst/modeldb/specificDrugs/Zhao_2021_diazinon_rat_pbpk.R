Zhao_2021_diazinon_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBK (whole-body, flow-limited) toxicokinetic model",
    "for the organophosphate insecticide diazinon (DZN) with a submodel for",
    "its active oxon metabolite diazoxon (DZO), developed by Zhao et al. 2021",
    "for red-blood-cell acetylcholinesterase (AChE) risk assessment. Both DZN",
    "and DZO distribute through liver, fat, richly perfused and slowly",
    "perfused tissue and a single blood pool; oral dose enters a",
    "two-compartment (stomach + intestine) gut and is absorbed into the",
    "liver, iv dose enters the blood pool. CYP450 bioactivates DZN to DZO and",
    "detoxifies DZN to IMHP in the liver (Michaelis-Menten); PON1 detoxifies",
    "DZO to IMHP in liver and blood. Urinary metabolites IMHP and DAP (sum of",
    "DEP + DETP) are tracked as cumulative excreted amounts. A toxic",
    "equivalency factor (TEF) combines the free blood concentrations of DZN",
    "and DZO into DZO equivalents (DZOTEQ), which drive a Hill-type RBC-AChE",
    "inhibition readout built from the in vitro DZO concentration-response",
    "curve. In vitro metabolic Vmax values are scaled to the whole organ with",
    "the reported microsomal/plasma protein yields. Deterministic",
    "typical-value model: the publication reports no IIV and no residual",
    "error. The iv 'needle' release constant kn was not tabulated, so iv dose",
    "is a direct blood bolus; see vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Zhao S, Wesseling S, Spenkelink B, Rietjens IMCM.",
    "Physiologically based kinetic modelling based prediction of in vivo rat",
    "and human acetylcholinesterase (AChE) inhibition upon exposure to",
    "diazinon. Arch Toxicol. 2021 Apr;95(4):1281-1296.",
    "doi:10.1007/s00204-021-03015-1. PMID:33715020; PMCID:PMC8113213.",
    "Physiological and physicochemical parameters Table 1; biotransformation",
    "kinetics Table 2; in vitro AChE IC50 / TEF Fig 4 and text; absorption /",
    "elimination constants and scaling factors Methods ('PBK model for DZN');",
    "mass-balance ODEs Supplementary data II.",
    sep = " "
  )
  vignette <- "Zhao_2021_diazinon"

  dosing <- c("a_stomach", "a_blood_dzn")

  paper_specific_compartments <- c(
    "a_stomach",
    "a_intestine",
    "a_liver_dzn",
    "a_fat_dzn",
    "a_rich_dzn",
    "a_slow_dzn",
    "a_blood_dzn",
    "a_liver_dzo",
    "a_fat_dzo",
    "a_rich_dzo",
    "a_slow_dzo",
    "a_blood_dzo",
    "a_imhp",
    "a_imhp_urine",
    "a_detp",
    "a_dep",
    "a_dap_urine"
  )

  paper_specific_parameters <- c(
    "fv_liver",
    "fv_fat",
    "fv_rich",
    "fv_slow",
    "fv_blood",
    "vmax1c",
    "vmax2c",
    "vmax3c",
    "vmax4c",
    "conc_protein_plasma",
    "k_stomach_liver",
    "k_stomach_intestine",
    "ke_imhp",
    "ke_detp",
    "ke_dep",
    "hillslope_dzo",
    "tef_dzo"
  )

  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L",
    amount = "umol",
    weight = "kg"
  )

  compartmentData <- list(
    a_stomach = list(analyte = "Diazinon", units = "umol", specimen = "administration site", verified = TRUE),
    a_intestine = list(analyte = "Diazinon", units = "umol", specimen = "not applicable", verified = TRUE),
    a_liver_dzn = list(analyte = "Diazinon", units = "umol", specimen = "tissue", verified = TRUE),
    a_fat_dzn = list(analyte = "Diazinon", units = "umol", specimen = "tissue", verified = TRUE),
    a_rich_dzn = list(analyte = "Diazinon", units = "umol", specimen = "tissue", verified = TRUE),
    a_slow_dzn = list(analyte = "Diazinon", units = "umol", specimen = "tissue", verified = TRUE),
    a_blood_dzn = list(analyte = "Diazinon", units = "umol", specimen = "whole blood", verified = TRUE),
    a_liver_dzo = list(analyte = "Diazoxon", units = "umol", specimen = "tissue", verified = TRUE),
    a_fat_dzo = list(analyte = "Diazoxon", units = "umol", specimen = "tissue", verified = TRUE),
    a_rich_dzo = list(analyte = "Diazoxon", units = "umol", specimen = "tissue", verified = TRUE),
    a_slow_dzo = list(analyte = "Diazoxon", units = "umol", specimen = "tissue", verified = TRUE),
    a_blood_dzo = list(analyte = "Diazoxon", units = "umol", specimen = "whole blood", verified = TRUE),
    a_imhp = list(
      analyte = "2-isopropyl-4-methyl-6-hydroxypyrimidine (IMHP)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_imhp_urine = list(
      analyte = "IMHP, cumulative amount excreted in urine",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    ),
    a_detp = list(
      analyte = "Diethylthiophosphate (DETP)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_dep = list(analyte = "Diethylphosphate (DEP)", units = "umol", specimen = "not applicable", verified = TRUE),
    a_dap_urine = list(
      analyte = "Dialkylphosphate (DAP = DEP + DETP), cumulative amount excreted in urine",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "healthy",
    dose_range = paste(
      "Acute oral DZN; sensitivity analysis run at 3 mg/kg bw (low) and 300",
      "mg/kg bw (high). Reverse-dosimetry dose-response spans 0 to 300 mg/kg",
      "bw. Model evaluated against reported rat plasma DZN after iv (1, 10",
      "mg/kg) and oral (50, 80, 100 mg/kg) dosing (Fig 5).",
      sep = " "
    ),
    notes = paste(
      "Deterministic PBK/PD, not a population fit (n_subjects = 0). Metabolic",
      "Vmax/Km were measured in vitro with pooled rat liver microsomes and",
      "rat plasma (Table 2); apparent in vitro Km was used as in vivo Km. In",
      "vitro Vmax (nmol/min/mg protein) is scaled to the whole organ with 35",
      "mg microsomal protein/g liver and 60 mg plasma protein/mL plasma",
      "(plasma volume = 55% of blood volume). Partition coefficients were",
      "estimated from LogKow (DeJongh et al. 1997). Blood:plasma ratio assumed",
      "1 (both DZN and DZO basic), so blood and plasma concentrations are",
      "equal. Free fractions in vivo (fu_dzn 0.329, fu_dzo 0.302) predicted",
      "with pkCSM. AChE IC50 and hillslope measured on extracted rat RBC AChE",
      "(Fig 4).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table 1, Rat column. Deterministic model;
    # every value is a literature constant, so all are fixed().
    # =====================================================================
    bw <- fixed(0.25)
    label("Body weight (kg)") # Table 1, Body weight, rat = 0.25 kg

    # ---- tissue volumes, fraction of body weight (Table 1) --------------
    fv_liver <- fixed(0.034)
    label("Liver volume, fraction of body weight (fraction)") # Table 1, Liver, rat = 3.4%
    fv_fat <- fixed(0.070)
    label("Fat volume, fraction of body weight (fraction)") # Table 1, Fat, rat = 7.0%
    fv_rich <- fixed(0.048)
    label("Richly perfused volume, fraction of body weight (fraction)") # Table 1, Rapidly perfused, rat = 4.8%
    fv_slow <- fixed(0.667)
    label("Slowly perfused volume, fraction of body weight (fraction)") # Table 1, Slowly perfused, rat = 66.7%
    fv_blood <- fixed(0.074)
    label("Blood volume, fraction of body weight (fraction)") # Table 1, Blood, rat = 7.4%

    # ---- cardiac output coefficient (Table 1): QC = qc_coef * bw^0.74 ----
    qc_coef <- fixed(15.0)
    label("Cardiac output coefficient (L/h/kg^0.74)") # Table 1, Cardiac output, rat = 15.0 l/hr/kg^0.74

    # ---- tissue blood flows, fraction of cardiac output (Table 1) -------
    fq_liver <- fixed(0.250)
    label("Liver blood flow, fraction of cardiac output (fraction)") # Table 1, Liver, rat = 25.0%
    fq_fat <- fixed(0.090)
    label("Fat blood flow, fraction of cardiac output (fraction)") # Table 1, Fat, rat = 9.0%
    fq_rich <- fixed(0.516)
    label("Richly perfused blood flow, fraction of cardiac output (fraction)") # Table 1, Rapidly perfused, rat = 51.6%
    fq_slow <- fixed(0.144)
    label("Slowly perfused blood flow, fraction of cardiac output (fraction)") # Table 1, Slowly perfused, rat = 14.4%

    # =====================================================================
    # Partition coefficients -- Table 1, Rat columns (tissue:blood).
    # =====================================================================
    pc_liver_dzn <- fixed(13.7)
    label("Liver:blood partition coefficient, DZN (unitless)") # Table 1, DZN Liver, rat = 13.7
    pc_fat_dzn <- fixed(211.0)
    label("Fat:blood partition coefficient, DZN (unitless)") # Table 1, DZN Fat, rat = 211.0
    pc_rich_dzn <- fixed(13.7)
    label("Richly perfused:blood partition coefficient, DZN (unitless)") # Table 1, DZN Rapidly perfused, rat = 13.7
    pc_slow_dzn <- fixed(8.7)
    label("Slowly perfused:blood partition coefficient, DZN (unitless)") # Table 1, DZN Slowly perfused, rat = 8.7
    pc_liver_dzo <- fixed(3.9)
    label("Liver:blood partition coefficient, DZO (unitless)") # Table 1, DZO Liver, rat = 3.9
    pc_fat_dzo <- fixed(89.6)
    label("Fat:blood partition coefficient, DZO (unitless)") # Table 1, DZO Fat, rat = 89.6
    pc_rich_dzo <- fixed(3.9)
    label("Richly perfused:blood partition coefficient, DZO (unitless)") # Table 1, DZO Rapidly perfused, rat = 3.9
    pc_slow_dzo <- fixed(2.4)
    label("Slowly perfused:blood partition coefficient, DZO (unitless)") # Table 1, DZO Slowly perfused, rat = 2.4

    # =====================================================================
    # Biotransformation kinetics -- Table 2, Rat. In vitro Vmax in
    # nmol/min/mg protein (scaled to the organ in model()); Km in uM.
    # =====================================================================
    vmax1c <- fixed(0.288)
    label("In vitro Vmax DZN to DZO in liver per mg microsomal protein (nmol/min/mg)") # Table 2, Liver DZN to DZO Vmax, rat = 0.288
    km_liver_diazinon_diazoxon <- fixed(4.745)
    label("Km, DZN -> DZO, liver (uM)") # Table 2, Liver DZN to DZO Km, rat = 4.745
    vmax2c <- fixed(1.098)
    label("In vitro Vmax DZN to IMHP in liver per mg microsomal protein (nmol/min/mg)") # Table 2, Liver DZN to IMHP Vmax, rat = 1.098
    km_liver_diazinon_imhp <- fixed(1.764)
    label("Km, DZN -> IMHP, liver (uM)") # Table 2, Liver DZN to IMHP Km, rat = 1.764
    vmax3c <- fixed(691.100)
    label("In vitro Vmax DZO to IMHP in liver per mg microsomal protein (nmol/min/mg)") # Table 2, Liver DZO to IMHP Vmax, rat = 691.100
    km_liver_diazoxon_imhp <- fixed(668.000)
    label("Km, DZO -> IMHP, liver (uM)") # Table 2, Liver DZO to IMHP Km, rat = 668.000
    vmax4c <- fixed(431.400)
    label("In vitro Vmax DZO to IMHP in plasma per mg plasma protein (nmol/min/mg)") # Table 2, Plasma DZO to IMHP Vmax, rat = 431.400
    km_plasma_diazoxon_imhp <- fixed(535.600)
    label("Km, DZO -> IMHP, plasma (uM)") # Table 2, Plasma DZO to IMHP Km, rat = 535.600

    # ---- in vitro -> in vivo scaling factors (Methods) ------------------
    mppgl <- fixed(35.0)
    label("Liver microsomal protein yield per gram liver (mg/g)") # Methods: 35 mg microsomal protein/g liver for rat (Medinsky et al. 1994)
    conc_protein_plasma <- fixed(60.0)
    label("Plasma total protein concentration (mg/mL)") # Table 2 / Methods: 60 mg/mL for rat plasma

    # =====================================================================
    # Absorption and metabolite elimination -- Methods ('PBK model for DZN').
    # =====================================================================
    fa <- fixed(0.80)
    label("Fraction of oral dose absorbed (fraction)") # Methods: fa = 0.8 in rat (Poet et al. 2004)
    k_stomach_liver <- fixed(0.10)
    label("First-order absorption rate, stomach -> liver (1/h)") # Methods: KaS = 0.1 /h for rat (Poet et al. 2004)
    k_stomach_intestine <- fixed(0.48)
    label("First-order transfer rate, stomach -> intestine (1/h)") # Methods: KsI = 0.48 /h both species (Poet et al. 2004)
    ka_intestine <- fixed(0.59)
    label("First-order absorption rate, intestine -> liver (1/h)") # Methods: KaI = 0.59 /h both species (Poet et al. 2004)
    ke_imhp <- fixed(0.29)
    label("First-order urinary elimination rate, IMHP (1/h)") # Methods: Ke IMHP = 0.29 /h for rat (Poet et al. 2004)
    ke_detp <- fixed(0.29)
    label("First-order urinary elimination rate, DETP (1/h)") # Methods: Ke DETP = 0.29 /h for rat (Poet et al. 2004)
    ke_dep <- fixed(0.29)
    label("First-order urinary elimination rate, DEP (1/h)") # Methods: Ke DEP = 0.29 /h for rat (Poet et al. 2004)

    # =====================================================================
    # Free fractions in vivo (pkCSM prediction, species-independent) and
    # AChE toxicodynamics (Fig 4, Rat). TEFDZO fixed at 1.0; TEFDZN derived
    # in model() from the IC50 ratio (Eq 4).
    # =====================================================================
    fu_dzn <- fixed(0.329)
    label("Free fraction of DZN in vivo (fraction)") # Results: fuDZNinvivo = 0.329 (pkCSM)
    fu_dzo <- fixed(0.302)
    label("Free fraction of DZO in vivo (fraction)") # Results: fuDZOinvivo = 0.302 (pkCSM)
    ic50_dzo <- fixed(0.0515)
    label("In vitro IC50 of DZO for RBC-AChE inhibition (uM)") # Fig 4 / text: rat DZO IC50 = 0.0515 uM
    ic50_dzn <- fixed(14.66)
    label("In vitro IC50 of DZN for RBC-AChE inhibition (uM)") # Fig 4 / text: rat DZN IC50 = 14.66 uM
    hillslope_dzo <- fixed(-1.1240)
    label("Hill slope of the in vitro DZO AChE inhibition curve (unitless)") # text: rat DZO hillslope = -1.1240
    tef_dzo <- fixed(1.0)
    label("Toxic equivalency factor of DZO (unitless)") # text: TEF of DZO set at 1.0

    # ---- molecular weights (for mass<->molar dose and concentration) ----
    mw_dzn <- fixed(304.35)
    label("Molecular weight of DZN (g/mol)") # Diazinon C12H21N2O3PS = 304.35 g/mol
    mw_dzo <- fixed(288.29)
    label("Molecular weight of DZO (g/mol)") # Diazoxon C12H21N2O4P = 288.29 g/mol
  })

  model({
    # -------------------------------------------------------------------
    # 1. Scaled cardiac output (L/h), tissue volumes (L; density 1 kg/L)
    #    and blood flows (L/h). Table 1 gives volumes as % bw and flows as
    #    % cardiac output; QC = qc_coef * bw^0.74.
    # -------------------------------------------------------------------
    qc <- qc_coef * bw^0.74

    vl <- fv_liver * bw
    vf <- fv_fat * bw
    vr <- fv_rich * bw
    vs <- fv_slow * bw
    vb <- fv_blood * bw

    ql <- fq_liver * qc
    qf <- fq_fat * qc
    qr <- fq_rich * qc
    qs <- fq_slow * qc

    # -------------------------------------------------------------------
    # 2. In vitro -> in vivo Vmax scaling to umol/h. Liver terms:
    #    Vmaxc [nmol/min/mg] * mpl [mg/g] * (vl*1000) [g liver] * 60 [min/h]
    #    / 1000 [nmol/umol]. Plasma term uses plasma volume = 55% of blood
    #    (O'Neil 1999): mpb [mg/mL] * (0.55*vb*1000) [mL plasma].
    # -------------------------------------------------------------------
    vmax1 <- vmax1c * mppgl * (vl * 1000) * 60 / 1000
    vmax2 <- vmax2c * mppgl * (vl * 1000) * 60 / 1000
    vmax3 <- vmax3c * mppgl * (vl * 1000) * 60 / 1000
    vmax4 <- vmax4c * conc_protein_plasma * (0.55 * vb * 1000) * 60 / 1000

    # -------------------------------------------------------------------
    # 3. Concentrations (umol/L). Tissue concentration c = amount/volume;
    #    venous-effluent concentration cv = c / partition. Metabolism acts
    #    on the free venous concentration (* fu). Blood has no partition.
    # -------------------------------------------------------------------
    cl_dzn <- a_liver_dzn / vl
    cf_dzn <- a_fat_dzn / vf
    cr_dzn <- a_rich_dzn / vr
    cs_dzn <- a_slow_dzn / vs
    cb_dzn <- a_blood_dzn / vb
    cvl_dzn <- cl_dzn / pc_liver_dzn
    cvf_dzn <- cf_dzn / pc_fat_dzn
    cvr_dzn <- cr_dzn / pc_rich_dzn
    cvs_dzn <- cs_dzn / pc_slow_dzn

    cl_dzo <- a_liver_dzo / vl
    cf_dzo <- a_fat_dzo / vf
    cr_dzo <- a_rich_dzo / vr
    cs_dzo <- a_slow_dzo / vs
    cb_dzo <- a_blood_dzo / vb
    cvl_dzo <- cl_dzo / pc_liver_dzo
    cvf_dzo <- cf_dzo / pc_fat_dzo
    cvr_dzo <- cr_dzo / pc_rich_dzo
    cvs_dzo <- cs_dzo / pc_slow_dzo

    # free venous liver concentrations and free blood DZO drive metabolism
    cvl_dzn_unbound <- cvl_dzn * fu_dzn
    cvl_dzo_unbound <- cvl_dzo * fu_dzo
    cb_dzo_unbound <- cb_dzo * fu_dzo

    # -------------------------------------------------------------------
    # 4. Michaelis-Menten rates (umol/h). Supplementary data II.
    # -------------------------------------------------------------------
    r_dzn_dzo <- vmax1 * cvl_dzn_unbound / (km_liver_diazinon_diazoxon + cvl_dzn_unbound) # DZN -> DZO (liver)
    r_dzn_imhp <- vmax2 * cvl_dzn_unbound / (km_liver_diazinon_imhp + cvl_dzn_unbound) # DZN -> IMHP + DETP (liver)
    r_dzo_imhp_liv <- vmax3 * cvl_dzo_unbound / (km_liver_diazoxon_imhp + cvl_dzo_unbound) # DZO -> IMHP + DEP (liver)
    r_dzo_imhp_bld <- vmax4 * cb_dzo_unbound / (km_plasma_diazoxon_imhp + cb_dzo_unbound) # DZO -> IMHP + DEP (blood PON1)

    # -------------------------------------------------------------------
    # 5. Mass-balance ODEs (umol), Supplementary data II. Oral dose enters
    #    a_stomach (bioavailable fraction fa); iv dose enters a_blood_dzn.
    #    The DZO formation term uses the liver DZN concentration (matching
    #    the DZN loss term and the DZN->DZO reaction); the supplement's
    #    'CLDZO' in that term is a transcription typo (see vignette Errata).
    # -------------------------------------------------------------------
    d/dt(a_stomach) <- -(k_stomach_liver + k_stomach_intestine) * a_stomach
    f(a_stomach) <- fa
    d/dt(a_intestine) <- k_stomach_intestine * a_stomach - ka_intestine * a_intestine

    d/dt(a_liver_dzn) <- k_stomach_liver * a_stomach + ka_intestine * a_intestine +
      ql * (cb_dzn - cvl_dzn) - r_dzn_dzo - r_dzn_imhp
    d/dt(a_fat_dzn) <- qf * (cb_dzn - cvf_dzn)
    d/dt(a_rich_dzn) <- qr * (cb_dzn - cvr_dzn)
    d/dt(a_slow_dzn) <- qs * (cb_dzn - cvs_dzn)
    d/dt(a_blood_dzn) <- qf * cvf_dzn + ql * cvl_dzn + qs * cvs_dzn +
      qr * cvr_dzn - qc * cb_dzn

    d/dt(a_liver_dzo) <- ql * (cb_dzo - cvl_dzo) + r_dzn_dzo - r_dzo_imhp_liv
    d/dt(a_fat_dzo) <- qf * (cb_dzo - cvf_dzo)
    d/dt(a_rich_dzo) <- qr * (cb_dzo - cvr_dzo)
    d/dt(a_slow_dzo) <- qs * (cb_dzo - cvs_dzo)
    d/dt(a_blood_dzo) <- qf * cvf_dzo + ql * cvl_dzo + qs * cvs_dzo +
      qr * cvr_dzo - qc * cb_dzo - r_dzo_imhp_bld

    # Urinary metabolites. IMHP is produced by all three hydrolysis/
    # oxidation reactions; DETP tracks the DZN->IMHP pathway, DEP the two
    # DZO->IMHP pathways; DAP = DEP + DETP excreted in urine.
    d/dt(a_imhp) <- r_dzn_imhp + r_dzo_imhp_liv + r_dzo_imhp_bld - ke_imhp * a_imhp
    d/dt(a_imhp_urine) <- ke_imhp * a_imhp
    d/dt(a_detp) <- r_dzn_imhp - ke_detp * a_detp
    d/dt(a_dep) <- r_dzo_imhp_liv + r_dzo_imhp_bld - ke_dep * a_dep
    d/dt(a_dap_urine) <- ke_detp * a_detp + ke_dep * a_dep

    # -------------------------------------------------------------------
    # 6. Toxicodynamics. TEFDZN from the IC50 ratio (Eq 4). Free blood DZN
    #    and DZO combined into DZO equivalents DZOTEQ (Eq 3). The in vitro
    #    DZO concentration-response curve (4-parameter variable-slope Hill)
    #    evaluated at DZOTEQ gives RBC-AChE activity and inhibition.
    # -------------------------------------------------------------------
    tef_dzn <- ic50_dzo / ic50_dzn
    dzoteq <- cb_dzn * fu_dzn * tef_dzn + cb_dzo * fu_dzo * tef_dzo

    ache_activity <- 100 / (1 + (dzoteq / ic50_dzo)^(-hillslope_dzo))
    ache_inhibition <- 100 - ache_activity

    # -------------------------------------------------------------------
    # 7. Outputs. Cc is blood DZN (umol/L; B/P = 1 so blood = plasma).
    # -------------------------------------------------------------------
    Cc <- cb_dzn
    Cc_mass <- cb_dzn * mw_dzn / 1000 # DZN blood concentration (mg/L = ug/mL)
    Cdzo <- cb_dzo
    Cdzo_mass <- cb_dzo * mw_dzo / 1000 # DZO blood concentration (mg/L = ug/mL)
    Cdzoteq <- dzoteq # free blood DZO-equivalent concentration (umol/L)
    dap_urine <- a_dap_urine # cumulative urinary DAP (umol)
    ache_pct_inhibition <- ache_inhibition # predicted RBC-AChE inhibition (%)
  })
}
