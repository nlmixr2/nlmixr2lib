Inauen_2026_pfos_sheep_pbpk <- function() {
  description <- paste(
    "Preclinical (dairy sheep). PBPK (whole-body, generic livestock; original",
    "implementation in rxode2). Perfluorooctanesulfonic acid (PFOS) in growing",
    "dairy sheep, from the generic growth-integrated PBK model of Inauen et al.",
    "2026. This is the cattle/chicken generic structure with an added mammary",
    "tissue compartment and a milk reservoir: seventeen mass-balance states, a",
    "gut lumen and gut-tissue sub-compartment carrying the enterohepatic cycle",
    "(first-order absorption of a fraction Fa, fecal loss of 1 - Fa, constant",
    "biliary return from liver to lumen), liver, kidney, adipose, bone, brain,",
    "heart, lung, muscle and mammary tissue, a central blood pool, a urine",
    "reservoir fed by glomerular filtration and drained by saturable",
    "(Michaelis-Menten) tubular reabsorption plus urination, a milk reservoir",
    "drained by milk secretion, and feces/urine/milk accumulators. All tissues",
    "are flow-limited. Body weight grows along a unified Richards curve at the",
    "d = 0 (monomolecular) special case (Inauen et al. 2025); every tissue",
    "volume, blood flow, cardiac output, renal clearance and bile flow is a",
    "fixed fraction of the time-varying body weight. Exposure is oral into the",
    "gut lumen. Deterministic typical-value model (no IIV, no residual error).",
    "A non-dairy sheep is obtained by setting Qmilk to 0 and rescaling the",
    "tissue volume and blood flow fractions without the mammary (see vignette)."
  )
  reference <- paste(
    "Inauen N, Lautz LS, Hoogenboom RLAP, Dorne JLCM, Kass GEN, Fletcher T,",
    "Vlaanderen J, Bokkers BGH, Zeilmaker MJ, Swart E, Vermeulen R. (2026).",
    "Implementation of growth curves in a generic physiologically based kinetic",
    "model with a case study of perfluorooctanesulfonic acid (PFOS) in beef",
    "cattle, sheep, and chicken. Arch Toxicol. doi:10.1007/s00204-026-04421-z.",
    "PMID 42067648; PMCID PMC13379421. Structure and differential equations",
    "from Online Resource Table S1; physiological parameters from Table S2",
    "(dairy sheep column); physico-chemical, partition and growth parameters",
    "from Table 1. Growth curve parameters are from Inauen N, et al. (2025),",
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
    "mammary",
    "milk",
    "milkex",
    "urine",
    "urineex"
  )
  paper_specific_parameters <- c("qbile", "age_study_start")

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
    mammary = list(analyte = "PFOS", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "PFOS", units = "mg", specimen = "whole blood", verified = TRUE),
    urine = list(analyte = "PFOS", units = "mg", specimen = "urine", verified = TRUE),
    urineex = list(analyte = "PFOS", units = "mg", specimen = "urine", verified = TRUE),
    milk = list(analyte = "PFOS", units = "mg", specimen = "milk", verified = TRUE),
    milkex = list(analyte = "PFOS", units = "mg", specimen = "milk", verified = TRUE)
  )

  covariateData <- NULL

  population <- list(
    species = "dairy sheep",
    n_subjects = 2L,
    n_studies = 1L,
    age_range = "estimated 264 days (sheep 1) and 404 days (sheep 2) at study start",
    weight_range = "50 kg (sheep 1) and 63 kg (sheep 2) at study start (Table S5)",
    sex_female_pct = 100,
    disease_state = "healthy lactating dairy sheep",
    dose_range = paste(
      "Fitting study: oral 1.16 ug/kg/day (sheep 1) and 1.45 ug/kg/day",
      "(sheep 2) for 21 days (Kowalczyk et al. 2012). Validation study",
      "(non-dairy sheep): oral 0.0208 ug/kg/day for 56 or 112 days",
      "(Zafeiraki et al. 2016). Exposure enters the gut lumen; daily dose",
      "amount = ug/kg/day * body weight at dosing / 1000 (mg)."
    ),
    regions = "not applicable (controlled feeding studies)",
    notes = paste(
      "ka, Fa and the mammary partition coefficient Kmammary were fitted to",
      "plasma, fecal and milk PFOS data of 2 lactating dairy sheep dosed 1.16",
      "and 1.45 ug/kg/day for 21 days (Kowalczyk et al. 2012). Jmaxinvivo was",
      "not identifiable (urinary PFOS not quantifiable) so the cattle fitted",
      "value was reused; Km and the liver/kidney/muscle partition coefficients",
      "were also taken from cattle given the phylogenetic and tissue-",
      "composition similarity. No between-subject or residual-error model was",
      "estimated. The dairy-sheep mammary compartment volume is the Table S2",
      "'Vother' fraction (2.19 %BW); see the vignette Assumptions and",
      "deviations."
    )
  )

  ini({
    # =====================================================================
    # Deterministic PBPK: every parameter is a recoded literature constant,
    # so all are fixed(). Sources: Inauen et al. 2026 Table 1 (physico-
    # chemical, partition, growth), Table S2 dairy-sheep column (physiology),
    # Table S1 (ODEs). Tissue:plasma partition coefficients are carried on
    # the log scale and back-transformed in model().
    # =====================================================================

    # --- Physico-chemical and absorption (Table 1, sheep) ----------------
    lka      <- fixed(log(0.098)) ; label("First-order gut absorption rate constant ka (1/h)")              # Table 1 sheep ka = 0.098, 'Fitted'
    fa       <- fixed(0.974)      ; label("Fraction of ingested PFOS absorbed from gut lumen (unitless)")    # Table 1 sheep Fa = 0.974, 'Fitted'
    bpr       <- fixed(0.45)       ; label("Blood-to-plasma concentration ratio BP (unitless)")              # Table 1 sheep BP = 0.45 (Ehresman et al. 2007, as cattle)
    fu      <- fixed(0.006)      ; label("Fraction unbound in plasma fup (unitless)")                      # Table 1 sheep fup = 0.006 (Lobell and Sivarajah 2003, as cattle)
    cl_glomerular_filtration  <- fixed(0.108)      ; label("Glomerular filtration clearance per body weight (L/h/kg)")       # Table 1 sheep CLrenal = 0.108 (Nesje et al. 1997)
    vmax_reab     <- fixed(4163)       ; label("Maximal tubular reabsorption rate at 70 kg Jmaxinvivo (mg/h)")   # Table 1 sheep Jmaxinvivo = 4163 ('Cattle fitted value')
    km       <- fixed(24.27)      ; label("Michaelis constant for tubular reabsorption Km (mg/L)")          # Table 1 sheep Km = 24.27 ('Cattle fitted value')

    # --- Tissue:plasma partition coefficients (Table 1, sheep) -----------
    lkp_liver   <- fixed(log(1.25))   ; label("Liver:plasma partition coefficient Kliver (unitless)")       # Table 1 sheep Kliver = 1.25 ('Cattle value')
    lkp_kidney  <- fixed(log(0.37))   ; label("Kidney:plasma partition coefficient Kkidney (unitless)")     # Table 1 sheep Kkidney = 0.37 ('Cattle value')
    lkp_muscle  <- fixed(log(0.06))   ; label("Muscle:plasma partition coefficient Kmuscle (unitless)")     # Table 1 sheep Kmuscle = 0.06 ('Cattle value')
    lkp_adipose <- fixed(log(0.05))   ; label("Adipose:plasma partition coefficient Kadipose (unitless)")   # Table 1 sheep Kadipose = 0.05 (Rodgers and Rowland 2006)
    lkp_bone    <- fixed(log(0.1))    ; label("Bone:plasma partition coefficient Kbone (unitless)")         # Table 1 sheep Kbone = 0.1 (Rodgers and Rowland 2006)
    lkp_brain   <- fixed(log(0.05))   ; label("Brain:plasma partition coefficient Kbrain (unitless)")       # Table 1 sheep Kbrain = 0.05 (Rodgers and Rowland 2006)
    lkp_heart   <- fixed(log(0.16))   ; label("Heart:plasma partition coefficient Kheart (unitless)")       # Table 1 sheep Kheart = 0.16 (Rodgers and Rowland 2006)
    lkp_gut     <- fixed(log(0.16))   ; label("Gut:plasma partition coefficient Kgut (unitless)")           # Table 1 sheep Kgut = 0.16 (Rodgers and Rowland 2006)
    lkp_lung    <- fixed(log(0.21))   ; label("Lung:plasma partition coefficient Klung (unitless)")         # Table 1 sheep Klung = 0.21 (Rodgers and Rowland 2006)
    lkp_mammary <- fixed(log(0.0031)) ; label("Mammary:plasma partition coefficient Kmammary (unitless)")   # Table 1 sheep Kmammary = 0.0031, 'Fitted (female dairy sheep)'

    # --- Physiological fractions (Table S2, dairy sheep) -----------------
    qc_per_kg       <- fixed(6.60)   ; label("Cardiac output per body weight (L/h/kg)")                 # Table S2 dairy sheep CO = 6.60 (Dorne et al. 2023)
    fvol_blood   <- fixed(0.0585) ; label("Blood volume, fraction of body weight (fraction)")      # Table S2 dairy sheep Vblood = 5.85 %BW
    fvol_adipose <- fixed(0.2405) ; label("Adipose volume, fraction of body weight (fraction)")    # Table S2 dairy sheep Vadipose = 24.05 %BW
    fvol_brain   <- fixed(0.0031) ; label("Brain volume, fraction of body weight (fraction)")      # Table S2 dairy sheep Vbrain = 0.31 %BW
    fvol_bone    <- fixed(0.1233) ; label("Bone volume, fraction of body weight (fraction)")       # Table S2 dairy sheep Vbone = 12.33 %BW
    fvol_heart   <- fixed(0.0057) ; label("Heart volume, fraction of body weight (fraction)")      # Table S2 dairy sheep Vheart = 0.57 %BW
    fvol_gut     <- fixed(0.0680) ; label("Gut volume, fraction of body weight (fraction)")        # Table S2 dairy sheep Vgut = 6.80 %BW
    fvol_kidney  <- fixed(0.0031) ; label("Kidney volume, fraction of body weight (fraction)")     # Table S2 dairy sheep Vkidney = 0.31 %BW
    fvol_liver   <- fixed(0.0189) ; label("Liver volume, fraction of body weight (fraction)")      # Table S2 dairy sheep Vliver = 1.89 %BW
    fvol_lung    <- fixed(0.0138) ; label("Lung volume, fraction of body weight (fraction)")       # Table S2 dairy sheep Vlung = 1.38 %BW
    fvol_muscle  <- fixed(0.4432) ; label("Muscle volume, fraction of body weight (fraction)")     # Table S2 dairy sheep Vmuscle = 44.32 %BW
    fvol_mammary <- fixed(0.0219) ; label("Mammary volume, fraction of body weight (fraction)")    # Table S2 dairy sheep Vother = 2.19 %BW (the dairy-specific mammary mass; see Errata)
    fq_adipose <- fixed(0.0202) ; label("Adipose blood flow, fraction of cardiac output (fraction)")   # Table S2 dairy sheep Qadipose = 2.02 %CO
    fq_bone    <- fixed(0.0579) ; label("Bone blood flow, fraction of cardiac output (fraction)")      # Table S2 dairy sheep Qbone = 5.79 %CO
    fq_brain   <- fixed(0.0165) ; label("Brain blood flow, fraction of cardiac output (fraction)")     # Table S2 dairy sheep Qbrain = 1.65 %CO
    fq_heart   <- fixed(0.0395) ; label("Heart blood flow, fraction of cardiac output (fraction)")     # Table S2 dairy sheep Qheart = 3.95 %CO
    fq_gut     <- fixed(0.3369) ; label("Gut blood flow, fraction of cardiac output (fraction)")       # Table S2 dairy sheep Qgut = 33.69 %CO
    fq_kidney  <- fixed(0.1246) ; label("Kidney blood flow, fraction of cardiac output (fraction)")    # Table S2 dairy sheep Qkidney = 12.46 %CO
    fq_liver   <- fixed(0.0228) ; label("Liver (hepatic-artery) blood flow, fraction of cardiac output (fraction)")  # Table S2 dairy sheep Qliver = 2.28 %CO
    fq_lung    <- fixed(0.0254) ; label("Lung blood flow, fraction of cardiac output (fraction)")      # Table S2 dairy sheep Qlung = 2.54 %CO
    fq_muscle  <- fixed(0.2913) ; label("Muscle blood flow, fraction of cardiac output (fraction)")    # Table S2 dairy sheep Qmuscle = 29.13 %CO
    fq_mammary <- fixed(0.0649) ; label("Mammary blood flow, fraction of cardiac output (fraction)")   # Table S2 dairy sheep Qmammaries = 6.49 %CO
    q_urine   <- fixed(0.115)   ; label("Urine production rate (L/h)")                             # Table S2 dairy sheep Qurine = 0.115 (Marsden et al. 2020)
    qbile    <- fixed(0.00044) ; label("Bile formation rate per body weight (L/h/kg)")           # Table S2 dairy sheep Qbile = 0.00044 (Heath et al. 1970)
    q_milk    <- fixed(0.054)   ; label("Milk production rate (L/h)")                              # Table S2 dairy sheep Qmilk = 0.054 (Sinclair et al. 2010 and others)

    # --- Growth (unified Richards curve at d = 0; Table 1, sheep) --------
    # Sheep use d = 0, where the unified Richards curve reduces to the
    # monomolecular form BW = A*(1 + (W0/A - 1)*exp(-kU*t)). BW = Growth(t0 + t/24)
    # with t0 (days) the age chosen so Growth(t0) equals the study-start body
    # weight. Override t0 per study/animal through rxSolve(params = ...).
    bwmax       <- fixed(88)     ; label("Richards asymptotic (adult) body weight A (kg)")          # Table 1 sheep A = 88 (Inauen et al. 2025)
    bw0      <- fixed(4)      ; label("Richards birth weight W0 (kg)")                           # Table 1 sheep W0 = 4 (Inauen et al. 2025)
    kgrow_max_relative      <- fixed(0.003)  ; label("Richards slope at inflection kU (1/day)")                 # Table 1 sheep kU = 0.003 (Inauen et al. 2025)
    age_study_start       <- fixed(404.0)  ; label("Animal age at study start t0 (day)")                      # root of Growth(t0) = 63 kg (Kowalczyk et al. 2012 sheep 2; Table S5 estimated age 404 d)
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
    kmammary <- exp(lkp_mammary)
    ka       <- exp(lka)

    # Body weight (kg) along the unified Richards curve at the d = 0
    # (monomolecular) special case, evaluated at absolute age t0 + t (days).
    tday <- age_study_start + time / 24
    bw <- bwmax * (1 + (bw0 / bwmax - 1) * exp(-kgrow_max_relative * tday))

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
    vmammary <- fvol_mammary * bw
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
    qmammary <- fq_mammary * qc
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
    cmammary <- mammary / vmammary
    cvmammary <- cmammary / kmammary * bpr

    # Venous return to the blood pool (Table S1), including the mammary venous
    # outflow for the dairy sheep. Gut drains through the liver, so the liver
    # term carries (qliver + qgut). cv is the mixed venous concentration
    # (venous return / cardiac output), used by the paper in the renal
    # filtration term. The arterial outflow in the blood ODE uses the summed
    # tissue flows (qsum) rather than qc = CO * BW so that mass is conserved
    # exactly: the Table S2 flow fractions are printed to two decimals and need
    # not sum to exactly 1 (cardiac output = sum of the tissue flows in the
    # source model).
    venousret <- (qliver + qgut) * cvliver + qkidney * cvkidney +
      qadipose * cvadipose + qbone * cvbone + qbrain * cvbrain +
      qheart * cvheart + qlung * cvlung + qmuscle * cvmuscle +
      qmammary * cvmammary
    cv <- venousret / qc
    qsum <- qgut + qliver + qkidney + qadipose + qbone + qbrain +
      qheart + qlung + qmuscle + qmammary

    vurine <- q_urine * 1
    curine <- urine / vurine
    reabs <- vmax_reab / (km + curine) * curine * (bw / 70)^0.75

    vmilk <- q_milk * 1
    cmilk <- milk / vmilk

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
    d/dt(mammary) <- qmammary * (cart - cvmammary) - q_milk * cmammary
    d/dt(kidney)  <- qkidney * (cart - cvkidney) - cl_glomerular_filtration * bw * (cv / bpr) * fu + reabs
    d/dt(urine)   <- cl_glomerular_filtration * bw * (cv / bpr) * fu - reabs - curine * q_urine
    d/dt(urineex) <- curine * q_urine
    d/dt(milk)    <- q_milk * cmammary - q_milk * cmilk
    d/dt(milkex)  <- q_milk * cmilk
    d/dt(central) <- venousret - qsum * cart

    # Outputs. Cc is plasma concentration (blood pool concentration / BP).
    Cc      <- cart / bpr
    Cblood  <- cart
    Cliver  <- liver / vliver
    Ckidney <- kidney / vkidney
    Cmuscle <- muscle / vmuscle
    Cmilk   <- cmilk
    BW      <- bw
    Feces   <- fecalex
    Urine   <- urineex
    Milk    <- milkex
  })
}
