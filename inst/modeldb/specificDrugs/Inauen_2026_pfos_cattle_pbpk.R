Inauen_2026_pfos_cattle_pbpk <- function() {
  description <- paste(
    "Preclinical (beef cattle). PBPK (whole-body, generic livestock; original",
    "implementation in rxode2). Perfluorooctanesulfonic acid (PFOS) in growing",
    "beef cattle, from the generic growth-integrated PBK model of Inauen et al.",
    "2026. Fourteen mass-balance states: a gut lumen and a gut-tissue",
    "sub-compartment that together carry the enterohepatic cycle (first-order",
    "absorption of a fraction Fa, fecal loss of 1 - Fa, and constant biliary",
    "return from liver to lumen), liver, kidney, adipose, bone, brain, heart,",
    "lung and muscle tissue compartments, a central blood pool, a urine",
    "reservoir fed by glomerular filtration and drained by saturable",
    "(Michaelis-Menten) tubular reabsorption back to the kidney plus urination,",
    "and feces/urine accumulators. All tissues are flow-limited. Body weight",
    "grows along a unified Richards curve (Inauen et al. 2025); every tissue",
    "volume, blood flow, cardiac output, renal clearance and bile flow is a",
    "fixed fraction of the time-varying body weight, so PFOS is diluted as the",
    "animal grows. Exposure is oral into the gut lumen. Deterministic",
    "typical-value model (no IIV, no residual error): the paper explored",
    "parameter uncertainty by sampling partition coefficients, not by estimated",
    "random effects."
  )
  reference <- paste(
    "Inauen N, Lautz LS, Hoogenboom RLAP, Dorne JLCM, Kass GEN, Fletcher T,",
    "Vlaanderen J, Bokkers BGH, Zeilmaker MJ, Swart E, Vermeulen R. (2026).",
    "Implementation of growth curves in a generic physiologically based kinetic",
    "model with a case study of perfluorooctanesulfonic acid (PFOS) in beef",
    "cattle, sheep, and chicken. Arch Toxicol. doi:10.1007/s00204-026-04421-z.",
    "PMID 42067648; PMCID PMC13379421. Structure and differential equations",
    "from Online Resource Table S1; physiological parameters from Table S2;",
    "physico-chemical, partition and growth parameters from Table 1. Growth",
    "curve parameters are from Inauen N, et al. (2025), BMC Vet Res,",
    "doi:10.1186/s12917-025-04982-8."
  )
  vignette <- "Inauen_2026_pfos_livestock"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    amount = "mg",
    weight = "kg"
  )
  dosing <- "lumen"

  paper_specific_compartments <- c(
    "lumen",
    "gut",
    "fecalex",
    "adipose",
    "bone",
    "brain",
    "heart",
    "lung",
    "urine",
    "urineex"
  )
  paper_specific_parameters <- c("dshape", "qbile", "age_study_start")

  compartmentData <- list(
    lumen = list(analyte = "PFOS", units = "mg", specimen = "administration site", verified = TRUE),
    gut = list(analyte = "PFOS", units = "mg", specimen = "tissue", verified = TRUE),
    fecalex = list(analyte = "PFOS", units = "mg", specimen = "faeces", verified = TRUE),
    liver = list(analyte = "PFOS", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "PFOS", units = "mg", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "PFOS", units = "mg", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "PFOS", units = "mg", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "PFOS", units = "mg", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "PFOS", units = "mg", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "PFOS", units = "mg", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "PFOS", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "PFOS", units = "mg", specimen = "whole blood", verified = TRUE),
    urine = list(analyte = "PFOS", units = "mg", specimen = "urine", verified = TRUE),
    urineex = list(analyte = "PFOS", units = "mg", specimen = "urine", verified = TRUE)
  )

  covariateData <- NULL

  population <- list(
    species = "beef cattle",
    n_subjects = 3L,
    n_studies = 1L,
    age_range = "estimated 320 days at study start (fitting study)",
    weight_range = "329 kg mean at study start; grows to a predicted 354 kg by day 28 (fitting study)",
    sex_female_pct = 0,
    disease_state = "healthy growing beef cattle",
    dose_range = paste(
      "Fitting study: single oral bolus 8000 ug/kg (Lupton et al. 2014).",
      "Validation studies: single oral bolus 98 or 9090 ug/kg (Lupton et al.",
      "2015). Exposure enters the gut lumen; dose amount = ug/kg * body weight",
      "at dosing / 1000 (mg)."
    ),
    regions = "not applicable (controlled feeding studies)",
    notes = paste(
      "Structural ka, Fa, Jmaxinvivo and Km were fitted to the fecal and",
      "urinary PFOS accumulation of 3 male beef cattle given a single 8000",
      "ug/kg oral bolus (Lupton et al. 2014); plasma data from that study were",
      "not used for fitting. ka and Fa were fitted first with a linear renal",
      "reabsorption, then ka and Fa fixed and the reabsorption replaced by the",
      "saturable Michaelis-Menten form while Jmaxinvivo and Km were fitted.",
      "No between-subject or residual-error model was estimated; the published",
      "prediction band came from sampling liver/kidney/muscle partition",
      "coefficients over their literature confidence intervals (Table S3)."
    )
  )

  ini({
    # =====================================================================
    # Deterministic PBPK: every parameter is a recoded literature constant,
    # so all are fixed(). Sources: Inauen et al. 2026 Table 1 (physico-
    # chemical, partition, growth), Table S2 (physiology), Table S1 (ODEs).
    # Tissue:plasma partition coefficients are carried on the log scale
    # (package convention; cf. Verner_2015_pfos_pbpk.R) and back-transformed
    # in model(). No IIV and no residual error were estimated.
    # =====================================================================

    # --- Physico-chemical and absorption (Table 1, beef cattle) ----------
    lka      <- fixed(log(0.012)) ; label("First-order gut absorption rate constant ka (1/h)")              # Table 1 cattle ka = 0.012, 'Fitted'
    fa       <- fixed(0.954)      ; label("Fraction of ingested PFOS absorbed from gut lumen (unitless)")    # Table 1 cattle Fa = 0.954, 'Fitted'
    bpr       <- fixed(0.45)       ; label("Blood-to-plasma concentration ratio BP (unitless)")              # Table 1 cattle BP = 0.45 (Ehresman et al. 2007)
    fu      <- fixed(0.006)      ; label("Fraction unbound in plasma fup (unitless)")                      # Table 1 cattle fup = 0.006 (Lobell and Sivarajah 2003)
    cl_glomerular_filtration  <- fixed(0.13)       ; label("Glomerular filtration clearance per body weight (L/h/kg)")       # Table 1 cattle CLrenal = 0.13 (Murayama et al. 2014)
    vmax_reab     <- fixed(4163)       ; label("Maximal tubular reabsorption rate at 70 kg Jmaxinvivo (mg/h)")   # Table 1 cattle Jmaxinvivo = 4163, 'Fitted'
    km       <- fixed(24.27)      ; label("Michaelis constant for tubular reabsorption Km (mg/L)")          # Table 1 cattle Km = 24.27, 'Fitted'

    # --- Tissue:plasma partition coefficients (Table 1, beef cattle) -----
    lkp_liver   <- fixed(log(1.25)) ; label("Liver:plasma partition coefficient Kliver (unitless)")         # Table 1 cattle Kliver = 1.25 (Vestergren 2013, Drew 2022, Lupton 2025)
    lkp_kidney  <- fixed(log(0.37)) ; label("Kidney:plasma partition coefficient Kkidney (unitless)")       # Table 1 cattle Kkidney = 0.37 (Drew 2022, Lupton 2025)
    lkp_muscle  <- fixed(log(0.06)) ; label("Muscle:plasma partition coefficient Kmuscle (unitless)")       # Table 1 cattle Kmuscle = 0.06 (Vestergren 2013, Drew 2022, Lupton 2025)
    lkp_adipose <- fixed(log(0.05)) ; label("Adipose:plasma partition coefficient Kadipose (unitless)")     # Table 1 cattle Kadipose = 0.05 (Rodgers and Rowland 2006)
    lkp_bone    <- fixed(log(0.1))  ; label("Bone:plasma partition coefficient Kbone (unitless)")           # Table 1 cattle Kbone = 0.1 (Rodgers and Rowland 2006)
    lkp_brain   <- fixed(log(0.05)) ; label("Brain:plasma partition coefficient Kbrain (unitless)")         # Table 1 cattle Kbrain = 0.05 (Rodgers and Rowland 2006)
    lkp_heart   <- fixed(log(0.16)) ; label("Heart:plasma partition coefficient Kheart (unitless)")         # Table 1 cattle Kheart = 0.16 (Rodgers and Rowland 2006)
    lkp_gut     <- fixed(log(0.16)) ; label("Gut:plasma partition coefficient Kgut (unitless)")             # Table 1 cattle Kgut = 0.16 (Rodgers and Rowland 2006)
    lkp_lung    <- fixed(log(0.21)) ; label("Lung:plasma partition coefficient Klung (unitless)")           # Table 1 cattle Klung = 0.21 (Rodgers and Rowland 2006)

    # --- Physiological fractions (Table S2, beef cattle) -----------------
    qc_per_kg       <- fixed(6.82)   ; label("Cardiac output per body weight (L/h/kg)")                 # Table S2 cattle CO = 6.82 (Dorne et al. 2023)
    fvol_blood   <- fixed(0.0440) ; label("Blood volume, fraction of body weight (fraction)")      # Table S2 cattle Vblood = 4.40 %BW
    fvol_adipose <- fixed(0.2125) ; label("Adipose volume, fraction of body weight (fraction)")    # Table S2 cattle Vadipose = 21.25 %BW
    fvol_brain   <- fixed(0.0012) ; label("Brain volume, fraction of body weight (fraction)")      # Table S2 cattle Vbrain = 0.12 %BW
    fvol_bone    <- fixed(0.1478) ; label("Bone volume, fraction of body weight (fraction)")       # Table S2 cattle Vbone = 14.78 %BW
    fvol_heart   <- fixed(0.0046) ; label("Heart volume, fraction of body weight (fraction)")      # Table S2 cattle Vheart = 0.46 %BW
    fvol_gut     <- fixed(0.0196) ; label("Gut volume, fraction of body weight (fraction)")        # Table S2 cattle Vgut = 1.96 %BW
    fvol_kidney  <- fixed(0.0028) ; label("Kidney volume, fraction of body weight (fraction)")     # Table S2 cattle Vkidney = 0.28 %BW
    fvol_liver   <- fixed(0.0150) ; label("Liver volume, fraction of body weight (fraction)")      # Table S2 cattle Vliver = 1.50 %BW
    fvol_lung    <- fixed(0.0096) ; label("Lung volume, fraction of body weight (fraction)")       # Table S2 cattle Vlung = 0.96 %BW
    fvol_muscle  <- fixed(0.5429) ; label("Muscle volume, fraction of body weight (fraction)")     # Table S2 cattle Vmuscle = 54.29 %BW
    fq_adipose <- fixed(0.0928) ; label("Adipose blood flow, fraction of cardiac output (fraction)")   # Table S2 cattle Qadipose = 9.28 %CO
    fq_bone    <- fixed(0.0409) ; label("Bone blood flow, fraction of cardiac output (fraction)")      # Table S2 cattle Qbone = 4.09 %CO
    fq_brain   <- fixed(0.0123) ; label("Brain blood flow, fraction of cardiac output (fraction)")     # Table S2 cattle Qbrain = 1.23 %CO
    fq_heart   <- fixed(0.0273) ; label("Heart blood flow, fraction of cardiac output (fraction)")     # Table S2 cattle Qheart = 2.73 %CO
    fq_gut     <- fixed(0.2933) ; label("Gut blood flow, fraction of cardiac output (fraction)")       # Table S2 cattle Qgut = 29.33 %CO
    fq_kidney  <- fixed(0.0955) ; label("Kidney blood flow, fraction of cardiac output (fraction)")    # Table S2 cattle Qkidney = 9.55 %CO
    fq_liver   <- fixed(0.0423) ; label("Liver (hepatic-artery) blood flow, fraction of cardiac output (fraction)")  # Table S2 cattle Qliver = 4.23 %CO
    fq_lung    <- fixed(0.0382) ; label("Lung blood flow, fraction of cardiac output (fraction)")      # Table S2 cattle Qlung = 3.82 %CO
    fq_muscle  <- fixed(0.3574) ; label("Muscle blood flow, fraction of cardiac output (fraction)")    # Table S2 cattle Qmuscle = 35.74 %CO
    q_urine   <- fixed(1.125)   ; label("Urine production rate (L/h)")                             # Table S2 cattle Qurine = 1.125 (Edwards et al. 2015)
    qbile    <- fixed(0.00084) ; label("Bile formation rate per body weight (L/h/kg)")           # Table S2 cattle Qbile = 0.00084 (Symonds et al. 1982)

    # --- Growth (unified Richards curve; Table 1, beef cattle) -----------
    # Body weight (kg) at study time t (hours): BW = Growth(t0 + t/24), with
    # the age t0 (days) chosen externally so Growth(t0) equals the study-start
    # body weight (root of Growth(t0) - BWstudy). Override t0 per study
    # through rxSolve(params = ...).
    bwmax       <- fixed(714)    ; label("Richards asymptotic (adult) body weight A (kg)")          # Table 1 cattle A = 714 (Inauen et al. 2025)
    bw0      <- fixed(38)     ; label("Richards birth weight W0 (kg)")                           # Table 1 cattle W0 = 38 (Inauen et al. 2025)
    kgrow_max_relative      <- fixed(0.0014) ; label("Richards slope at inflection kU (1/day)")                 # Table 1 cattle kU = 0.0014 (Inauen et al. 2025)
    dshape       <- fixed(0.67)   ; label("Richards shape parameter d (unitless)")                   # Table 1 cattle d = 0.67 (Inauen et al. 2025)
    age_study_start       <- fixed(320.30) ; label("Animal age at study start t0 (day)")                      # root of Growth(t0) = 329 kg (Lupton et al. 2014 study start; Table S5 estimated age 320 d)
  })

  model({
    # Back-transform the log-scale partition coefficients.
    kliver   <- exp(lkp_liver)
    kkidney  <- exp(lkp_kidney)
    kmuscle  <- exp(lkp_muscle)
    kadipose <- exp(lkp_adipose)
    kbone    <- exp(lkp_bone)
    kbrain   <- exp(lkp_brain)
    kheart   <- exp(lkp_heart)
    kgut     <- exp(lkp_gut)
    klung    <- exp(lkp_lung)
    ka       <- exp(lka)

    # Body weight (kg) along the unified Richards curve, evaluated at the
    # animal's absolute age t0 + t (days). Table S1 defines all physiological
    # quantities as fixed fractions of this time-varying body weight.
    tday <- age_study_start + time / 24
    bw <- bwmax * (1 + ((bw0 / bwmax)^(1 - dshape) - 1) *
      exp(-kgrow_max_relative * tday / dshape^(dshape / (1 - dshape))))^(1 / (1 - dshape))

    # Volumes (L) and flows (L/h) scaled to the current body weight.
    vblood   <- fvol_blood * bw
    vadipose <- fvol_adipose * bw
    vbrain   <- fvol_brain * bw
    vbone    <- fvol_bone * bw
    vheart   <- fvol_heart * bw
    vgut     <- fvol_gut * bw
    vkidney  <- fvol_kidney * bw
    vliver   <- fvol_liver * bw
    vlung    <- fvol_lung * bw
    vmuscle  <- fvol_muscle * bw
    qc       <- qc_per_kg * bw
    qadipose <- fq_adipose * qc
    qbone    <- fq_bone * qc
    qbrain   <- fq_brain * qc
    qheart   <- fq_heart * qc
    qgut     <- fq_gut * qc
    qkidney  <- fq_kidney * qc
    qliver   <- fq_liver * qc
    qlung    <- fq_lung * qc
    qmuscle  <- fq_muscle * qc
    qbileabs <- qbile * bw

    # Concentrations (mg/L). Cart is the arterial (central blood pool)
    # concentration; each venous outflow CV_tissue = C_tissue / K_tissue * BP
    # (Table S1). The urine-reservoir concentration uses the reservoir volume
    # = one hour of urine production (Table S1, timestep = 1 h).
    cart     <- central / vblood
    cvliver  <- (liver / vliver) / kliver * bpr
    cvgut    <- (gut / vgut) / kgut * bpr
    cvkidney <- (kidney / vkidney) / kkidney * bpr
    cvadipose <- (adipose / vadipose) / kadipose * bpr
    cvbone   <- (bone / vbone) / kbone * bpr
    cvbrain  <- (brain / vbrain) / kbrain * bpr
    cvheart  <- (heart / vheart) / kheart * bpr
    cvlung   <- (lung / vlung) / klung * bpr
    cvmuscle <- (muscle / vmuscle) / kmuscle * bpr

    # Venous return to the blood pool (Table S1). Gut drains through the
    # liver, so the liver term carries (qliver + qgut). cv is the mixed venous
    # concentration (venous return / cardiac output), used by the paper in the
    # renal filtration term. The arterial outflow in the blood ODE uses the
    # summed tissue flows (qsum) rather than qc = CO * BW so that mass is
    # conserved exactly: the Table S2 flow fractions are printed to two
    # decimals and need not sum to exactly 1 (cardiac output = sum of the
    # tissue flows in the source model).
    venousret <- (qliver + qgut) * cvliver + qkidney * cvkidney +
      qadipose * cvadipose + qbone * cvbone + qbrain * cvbrain +
      qheart * cvheart + qlung * cvlung + qmuscle * cvmuscle
    cv <- venousret / qc
    qsum <- qgut + qliver + qkidney + qadipose + qbone + qbrain +
      qheart + qlung + qmuscle

    vurine <- q_urine * 1
    curine <- urine / vurine
    reabs <- vmax_reab / (km + curine) * curine * (bw / 70)^0.75

    # Mass-balance ODE system (Table S1). Oral exposure enters lumen.
    d/dt(lumen)   <- -ka * lumen + qbileabs * cvliver
    d/dt(gut)     <- qgut * (cart - cvgut) + fa * ka * lumen
    d/dt(fecalex) <- (1 - fa) * ka * lumen
    d/dt(liver)   <- qliver * (cart - cvliver) + qgut * (cvgut - cvliver) -
      qbileabs * cvliver
    d/dt(adipose) <- qadipose * (cart - cvadipose)
    d/dt(bone)    <- qbone * (cart - cvbone)
    d/dt(brain)   <- qbrain * (cart - cvbrain)
    d/dt(heart)   <- qheart * (cart - cvheart)
    d/dt(lung)    <- qlung * (cart - cvlung)
    d/dt(muscle)  <- qmuscle * (cart - cvmuscle)
    d/dt(kidney)  <- qkidney * (cart - cvkidney) - cl_glomerular_filtration * bw * (cv / bpr) * fu + reabs
    d/dt(urine)   <- cl_glomerular_filtration * bw * (cv / bpr) * fu - reabs - curine * q_urine
    d/dt(urineex) <- curine * q_urine
    d/dt(central) <- venousret - qsum * cart

    # Outputs. Cc is plasma concentration (blood pool concentration / BP);
    # Cblood is whole-blood concentration (matches blood-matrix observations).
    Cc      <- cart / bpr
    Cblood  <- cart
    Cliver  <- liver / vliver
    Ckidney <- kidney / vkidney
    Cmuscle <- muscle / vmuscle
    BW      <- bw
    Feces   <- fecalex
    Urine   <- urineex
  })
}
