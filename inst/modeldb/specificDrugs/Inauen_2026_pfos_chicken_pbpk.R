Inauen_2026_pfos_chicken_pbpk <- function() {
  description <- paste(
    "Preclinical (chicken). PBPK (whole-body, generic livestock; original",
    "implementation in rxode2). Perfluorooctanesulfonic acid (PFOS) in growing",
    "chickens, from the generic growth-integrated PBK model of Inauen et al.",
    "2026. Fourteen mass-balance states (the cattle generic structure, no",
    "mammary): a gut lumen and gut-tissue sub-compartment carrying the",
    "enterohepatic cycle (first-order absorption of a fraction Fa, fecal loss",
    "of 1 - Fa, constant biliary return from liver to lumen), liver, kidney,",
    "adipose, bone, brain, heart, lung and muscle tissue, a central blood",
    "pool, a urine reservoir fed by glomerular filtration and drained by",
    "saturable (Michaelis-Menten) tubular reabsorption plus urination, and",
    "feces/urine accumulators. All tissues are flow-limited. Body weight grows",
    "along a growth curve selected by isGompertz (Inauen et al. 2025): the",
    "Gompertz curve for broilers (the default and the fitting breed) or the",
    "unified Richards curve for laying chickens; every tissue volume, blood",
    "flow, cardiac output, renal clearance and bile flow is a fixed fraction",
    "of the time-varying body weight. Exposure is oral into the gut lumen.",
    "Deterministic typical-value model (no IIV, no residual error)."
  )
  reference <- paste(
    "Inauen N, Lautz LS, Hoogenboom RLAP, Dorne JLCM, Kass GEN, Fletcher T,",
    "Vlaanderen J, Bokkers BGH, Zeilmaker MJ, Swart E, Vermeulen R. (2026).",
    "Implementation of growth curves in a generic physiologically based kinetic",
    "model with a case study of perfluorooctanesulfonic acid (PFOS) in beef",
    "cattle, sheep, and chicken. Arch Toxicol. doi:10.1007/s00204-026-04421-z.",
    "PMID 42067648; PMCID PMC13379421. Structure and differential equations",
    "from Online Resource Table S1; physiological parameters from Table S2",
    "(chicken column); physico-chemical, partition and growth parameters from",
    "Table 1. Growth curve parameters are from Inauen N, et al. (2025),",
    "BMC Vet Res, doi:10.1186/s12917-025-04982-8."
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
  paper_specific_parameters <- c("dshape", "is_gompertz", "qbile", "age_study_start")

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
    species = "chicken (broiler and laying)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "estimated 25 days at study start (broiler fitting study)",
    weight_range = "1.5 kg at start, grows to a predicted 5.06 kg (broiler, Table S5)",
    sex_female_pct = 0,
    disease_state = "healthy growing chicken",
    dose_range = paste(
      "Fitting study (male broiler): oral 0.085 ug/kg/day for 102 days",
      "(Tarazona et al. 2015). Validation study (male laying chicken): oral",
      "100 or 1000 ug/kg/dose for 10 doses over 21 days (Yeung et al. 2009).",
      "Exposure enters the gut lumen; dose amount = ug/kg * body weight at",
      "dosing / 1000 (mg)."
    ),
    regions = "not applicable (controlled feeding studies)",
    notes = paste(
      "ka and Jmaxinvivo were fitted to plasma (originally serum) PFOS of 6",
      "male broiler chickens dosed 0.085 ug/kg/day (Tarazona et al. 2015),",
      "assuming linear renal reabsorption to fit ka first, then fitting",
      "Jmaxinvivo with the saturable reabsorption and ka fixed. Km was reused",
      "from cattle. Fa was set to 0.99 (Kowalczyk et al. 2020). Liver, kidney",
      "and brain partition coefficients are from Yoo et al. 2009; the",
      "remaining tissues from QIVIVE Tools. The default growth curve is the",
      "broiler Gompertz (isGompertz = 1); set isGompertz = 0 with the laying",
      "chicken Richards parameters (A = 1.91, W0 = 0.03, kU = 0.0075, d = 0.75)",
      "to simulate laying chickens. No between-subject or residual-error model",
      "was estimated."
    )
  )

  ini({
    # =====================================================================
    # Deterministic PBPK: every parameter is a recoded literature constant,
    # so all are fixed(). Sources: Inauen et al. 2026 Table 1 (physico-
    # chemical, partition, growth), Table S2 chicken column (physiology),
    # Table S1 (ODEs). Tissue:plasma partition coefficients are carried on
    # the log scale and back-transformed in model().
    # =====================================================================

    # --- Physico-chemical and absorption (Table 1, chicken) --------------
    lka      <- fixed(log(0.005)) ; label("First-order gut absorption rate constant ka (1/h)")              # Table 1 chicken ka = 0.005, 'Fitted'
    fa       <- fixed(0.990)      ; label("Fraction of ingested PFOS absorbed from gut lumen (unitless)")    # Table 1 chicken Fa = 0.990 (Kowalczyk et al. 2020)
    bpr       <- fixed(0.45)       ; label("Blood-to-plasma concentration ratio BP (unitless)")              # Table 1 chicken BP = 0.45 (Ehresman et al. 2007, as cattle)
    fu      <- fixed(0.006)      ; label("Fraction unbound in plasma fup (unitless)")                      # Table 1 chicken fup = 0.006 (Lobell and Sivarajah 2003, as cattle)
    cl_glomerular_filtration  <- fixed(0.15)       ; label("Glomerular filtration clearance per body weight (L/h/kg)")       # Table 1 chicken CLrenal = 0.15 (Gasthuys et al. 2019)
    vmax_reab     <- fixed(64)         ; label("Maximal tubular reabsorption rate at 70 kg Jmaxinvivo (mg/h)")   # Table 1 chicken Jmaxinvivo = 64, 'Fitted'
    km       <- fixed(24.27)      ; label("Michaelis constant for tubular reabsorption Km (mg/L)")          # Table 1 chicken Km = 24.27 ('Cattle fitted value')

    # --- Tissue:plasma partition coefficients (Table 1, chicken) ---------
    lkp_liver   <- fixed(log(4.256))  ; label("Liver:plasma partition coefficient Kliver (unitless)")       # Table 1 chicken Kliver = 4.256 (Yoo et al. 2009)
    lkp_kidney  <- fixed(log(0.325))  ; label("Kidney:plasma partition coefficient Kkidney (unitless)")     # Table 1 chicken Kkidney = 0.325 (Yoo et al. 2009)
    lkp_muscle  <- fixed(log(0.07))   ; label("Muscle:plasma partition coefficient Kmuscle (unitless)")     # Table 1 chicken Kmuscle = 0.07 (Rodgers and Rowland 2006)
    lkp_adipose <- fixed(log(0.05))   ; label("Adipose:plasma partition coefficient Kadipose (unitless)")   # Table 1 chicken Kadipose = 0.05 (Rodgers and Rowland 2006)
    lkp_bone    <- fixed(log(0.1))    ; label("Bone:plasma partition coefficient Kbone (unitless)")         # Table 1 chicken Kbone = 0.1 (Rodgers and Rowland 2006)
    lkp_brain   <- fixed(log(0.0468)) ; label("Brain:plasma partition coefficient Kbrain (unitless)")       # Table 1 chicken Kbrain = 0.0468 (Yoo et al. 2009)
    lkp_heart   <- fixed(log(0.16))   ; label("Heart:plasma partition coefficient Kheart (unitless)")       # Table 1 chicken Kheart = 0.16 (Rodgers and Rowland 2006)
    lkp_gut     <- fixed(log(0.16))   ; label("Gut:plasma partition coefficient Kgut (unitless)")           # Table 1 chicken Kgut = 0.16 (Rodgers and Rowland 2006)
    lkp_lung    <- fixed(log(0.21))   ; label("Lung:plasma partition coefficient Klung (unitless)")         # Table 1 chicken Klung = 0.21 (Rodgers and Rowland 2006)

    # --- Physiological fractions (Table S2, chicken) ---------------------
    qc_per_kg       <- fixed(9.95)   ; label("Cardiac output per body weight (L/h/kg)")                 # Table S2 chicken CO = 9.95 (Dorne et al. 2023)
    fvol_blood   <- fixed(0.0806) ; label("Blood volume, fraction of body weight (fraction)")      # Table S2 chicken Vblood = 8.06 %BW
    fvol_adipose <- fixed(0.1214) ; label("Adipose volume, fraction of body weight (fraction)")    # Table S2 chicken Vadipose = 12.14 %BW
    fvol_brain   <- fixed(0.0030) ; label("Brain volume, fraction of body weight (fraction)")      # Table S2 chicken Vbrain = 0.30 %BW
    fvol_bone    <- fixed(0.2315) ; label("Bone volume, fraction of body weight (fraction)")       # Table S2 chicken Vbone = 23.15 %BW
    fvol_heart   <- fixed(0.0068) ; label("Heart volume, fraction of body weight (fraction)")      # Table S2 chicken Vheart = 0.68 %BW
    fvol_gut     <- fixed(0.0454) ; label("Gut volume, fraction of body weight (fraction)")        # Table S2 chicken Vgut = 4.54 %BW
    fvol_kidney  <- fixed(0.0095) ; label("Kidney volume, fraction of body weight (fraction)")     # Table S2 chicken Vkidney = 0.95 %BW
    fvol_liver   <- fixed(0.0272) ; label("Liver volume, fraction of body weight (fraction)")      # Table S2 chicken Vliver = 2.72 %BW
    fvol_lung    <- fixed(0.0093) ; label("Lung volume, fraction of body weight (fraction)")       # Table S2 chicken Vlung = 0.93 %BW
    fvol_muscle  <- fixed(0.4650) ; label("Muscle volume, fraction of body weight (fraction)")     # Table S2 chicken Vmuscle = 46.50 %BW
    fq_adipose <- fixed(0.0192) ; label("Adipose blood flow, fraction of cardiac output (fraction)")   # Table S2 chicken Qadipose = 1.92 %CO
    fq_bone    <- fixed(0.1584) ; label("Bone blood flow, fraction of cardiac output (fraction)")      # Table S2 chicken Qbone = 15.84 %CO
    fq_brain   <- fixed(0.0050) ; label("Brain blood flow, fraction of cardiac output (fraction)")     # Table S2 chicken Qbrain = 0.50 %CO
    fq_heart   <- fixed(0.0702) ; label("Heart blood flow, fraction of cardiac output (fraction)")     # Table S2 chicken Qheart = 7.02 %CO
    fq_gut     <- fixed(0.2261) ; label("Gut blood flow, fraction of cardiac output (fraction)")       # Table S2 chicken Qgut = 22.61 %CO
    fq_kidney  <- fixed(0.1460) ; label("Kidney blood flow, fraction of cardiac output (fraction)")    # Table S2 chicken Qkidney = 14.6 %CO
    fq_liver   <- fixed(0.0843) ; label("Liver (hepatic-artery) blood flow, fraction of cardiac output (fraction)")  # Table S2 chicken Qliver = 8.43 %CO
    fq_lung    <- fixed(0.0383) ; label("Lung blood flow, fraction of cardiac output (fraction)")      # Table S2 chicken Qlung = 3.83 %CO
    fq_muscle  <- fixed(0.2529) ; label("Muscle blood flow, fraction of cardiac output (fraction)")    # Table S2 chicken Qmuscle = 25.29 %CO
    q_urine   <- fixed(0.0228)  ; label("Urine production rate (L/h)")                             # Table S2 chicken Qurine = 0.0228 (Sommerville and Fox 1987)
    qbile    <- fixed(0.00047) ; label("Bile formation rate per body weight (L/h/kg)")           # Table S2 chicken Qbile = 0.00047 (Lisbona et al. 1981)

    # --- Growth (broiler Gompertz by default; Table 1, chicken) ----------
    # BW = Growth(t0 + t/24), with t0 (days) the age chosen so Growth(t0)
    # equals the study-start body weight. isGompertz = 1 selects the broiler
    # Gompertz curve BW = A*(W0/A)^exp(-e*kU*t); isGompertz = 0 selects the
    # unified Richards curve (laying chicken). Override through
    # rxSolve(params = ...).
    is_gompertz <- fixed(1)      ; label("Growth-curve selector, 1 = Gompertz broiler / 0 = Richards laying (unitless)")  # Table 1 chicken d = 'Gompertz (Broiler)', '0.75 (Laying chicken)'
    bwmax       <- fixed(5.06)    ; label("Growth asymptotic (adult) body weight A (kg)")           # Table 1 chicken A = 5.06 (Broiler) (Inauen et al. 2025)
    bw0      <- fixed(0.04)    ; label("Growth birth weight W0 (kg)")                            # Table 1 chicken W0 = 0.04 (Broiler) (Inauen et al. 2025)
    kgrow_max_relative      <- fixed(0.0207)  ; label("Growth slope at inflection kU (1/day)")                  # Table 1 chicken kU = 0.0207 (Broiler) (Inauen et al. 2025)
    dshape       <- fixed(0.75)    ; label("Richards shape parameter d, used only when isGompertz = 0 (unitless)")  # Table 1 chicken d = 0.75 (Laying chicken)
    age_study_start       <- fixed(25.0)    ; label("Animal age at study start t0 (day)")                     # root of Growth(t0) = 1.5 kg (Tarazona et al. 2015 broiler; Table S5 estimated age 25 d)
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

    # Body weight (kg): broiler Gompertz or laying Richards, selected by
    # isGompertz, evaluated at absolute age t0 + t (days).
    tday <- age_study_start + time / 24
    if (is_gompertz == 1) {
      bw <- bwmax * (bw0 / bwmax)^(exp(-exp(1) * kgrow_max_relative * tday))
    } else {
      bw <- bwmax * (1 + ((bw0 / bwmax)^(1 - dshape) - 1) *
        exp(-kgrow_max_relative * tday / dshape^(dshape / (1 - dshape))))^(1 / (1 - dshape))
    }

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

    # Concentrations (mg/L).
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
    # decimals and sum to 1.0004 rather than exactly 1 for chicken (cardiac
    # output = sum of the tissue flows in the source model).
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
    # Cblood is whole-blood concentration (matches the Yeung et al. 2009
    # blood-matrix observations).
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
