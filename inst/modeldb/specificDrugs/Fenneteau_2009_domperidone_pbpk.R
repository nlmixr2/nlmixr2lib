Fenneteau_2009_domperidone_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse). PBPK (whole-body, flow-limited with a",
    "mechanistic transport-based brain and heart) model of the",
    "P-glycoprotein substrate DOMPERIDONE after a 5 mg/kg IV bolus in a",
    "30 g mouse. All non-eliminating tissues (adipose, bone+rest-of-body,",
    "gut, kidney, lung, muscle, skin, spleen) and the eliminating liver",
    "are well-stirred, perfusion-limited compartments connected through",
    "arterial blood, venous blood and lung; the splanchnic organs (gut,",
    "spleen) drain into the liver. Brain and heart are refined into a",
    "mechanistic transport-based (MTB) tissue model: each is split into a",
    "vascular-blood and an extravascular-tissue sub-compartment separated",
    "by a capillary membrane across which the drug undergoes apparent",
    "passive diffusion (permeability-surface-area product PSA), apparent",
    "P-gp-mediated efflux (CLPgp) and, for brain, an additional apparent",
    "efflux (CLout,OT, the single parameter fitted to the in vivo brain",
    "data). Hepatic metabolism is a well-stirred intrinsic clearance",
    "derived from mouse microsomal Michaelis-Menten CYP450 kinetics.",
    "P-glycoprotein knockout (mdr1a/1b -/-) is encoded through the",
    "STRAIN_ABCB1A_ABCB1B_KO covariate, which zeroes the P-gp efflux",
    "clearances.",
    "Deterministic: the model is built prior to in vivo data from in",
    "vitro-in vivo extrapolation of Caco-2 permeability, so the paper",
    "reports no between-subject variability and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Fenneteau F, Turgeon J, Couture L, Michaud V, Li J, Nekka F.",
    "Assessing drug distribution in tissues expressing P-glycoprotein",
    "through physiologically based pharmacokinetic modeling: model",
    "structure and parameters determination. Theor Biol Med Model.",
    "2009;6:2. doi:10.1186/1742-4682-6-2. PMCID: PMC2661039.",
    "Structural equations: main text Equations 1-25. Tissue composition,",
    "blood flows and volumes: Table 1. MTB brain/heart parameters",
    "(vascular blood volume, PSA, CLPgp, CLout,OT): Table 3. Domperidone",
    "physico-chemical parameters: Table 4. Metabolic parameters: Results",
    "'Estimation of metabolic parameters'.",
    sep = " "
  )
  vignette <- "Fenneteau_2009_domperidone_pbpk"
  paper_specific_parameters <- c(
    "clpgp_brain",
    "clpgp_heart",
    "amount_cyp450_liver",
    "psa_brain",
    "psa_heart",
    "ptp_adipose",
    "ptp_bone",
    "ptp_gut",
    "ptp_kidney",
    "ptp_liver",
    "ptp_lung",
    "ptp_muscle",
    "ptp_skin",
    "ptp_spleen",
    "qco_coef",
    "qco_exp",
    "vblfrac_brain",
    "vblfrac_heart"
  )
  units <- list(
    time = "min",
    dosing = paste(
      "mg into venous blood (compartment venous). A 5 mg/kg IV bolus to a",
      "30 g mouse is amt = 0.15 mg."
    ),
    concentration = paste(
      "The ODE states are amounts in mg and tissue volumes are in L",
      "(density 1 kg/L), so every tissue concentration C = A / V is in",
      "mg/L. Plasma concentration is the venous blood concentration",
      "divided by the blood:plasma ratio BP."
    )
  )

  # A single 5 mg/kg IV bolus enters venous blood; all other states start at
  # zero.
  dosing <- c("venous")

  # Every ODE state holds an amount of domperidone in mg. The well-stirred
  # tissues and the three blood pools each carry one state; brain and heart
  # each carry two (an extravascular tissue state and a vascular blood
  # state) under the mechanistic transport-based (MTB) model.
  compartmentData <- list(
    arterial = list(analyte = "domperidone", units = "mg", specimen = "whole blood", verified = TRUE),
    venous = list(analyte = "domperidone", units = "mg", specimen = "whole blood", verified = TRUE),
    lung = list(analyte = "domperidone", units = "mg", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "domperidone", units = "mg", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "domperidone", units = "mg", specimen = "tissue", verified = TRUE),
    gut = list(analyte = "domperidone", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "domperidone", units = "mg", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "domperidone", units = "mg", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "domperidone", units = "mg", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "domperidone", units = "mg", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "domperidone", units = "mg", specimen = "tissue", verified = TRUE),
    brain_tissue = list(
      analyte = "domperidone in extravascular brain tissue (MTB)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    brain_blood = list(
      analyte = "domperidone in brain vascular blood (MTB)",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    heart_tissue = list(
      analyte = "domperidone in extravascular heart tissue (MTB)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_blood = list(
      analyte = "domperidone in heart vascular blood (MTB)",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  # None of the ODE states are canonical PK compartments; declare them all so
  # checkModelConventions() treats them as paper-specific PBPK compartments
  # (same mechanism as Scholze_2020_linuron_pbpk).
  paper_specific_compartments <- c(
    "arterial",
    "venous",
    "lung",
    "adipose",
    "bone",
    "gut",
    "kidney",
    "liver",
    "muscle",
    "skin",
    "spleen",
    "brain_tissue",
    "brain_blood",
    "heart_tissue",
    "heart_blood"
  )

  covariateData <- list(
    STRAIN_ABCB1A_ABCB1B_KO = list(
      description = "P-glycoprotein (Abcb1a/Abcb1b, mdr1a/1b) double-knockout indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = wild-type FVB",
      notes = paste(
        "0 = wild-type FVB mouse (P-gp active); 1 = mdr1a/1b (-/-)",
        "double-knockout mouse (no P-gp). In the KO the P-gp efflux",
        "clearances CLPgp of brain and heart are set to zero via",
        "(1 - STRAIN_ABCB1A_ABCB1B_KO). Fenneteau used the FVB mdr1a/1b",
        "double knockout, which lacks both Abcb1a (Mdr1a) and Abcb1b",
        "(Mdr1b); this is a distinct canonical from the single-gene",
        "STRAIN_ABCB1A_KO, whose register entry directs double knockouts to",
        "register their own member."
      ),
      source_name = "mouse strain (WT vs mdr1a/1b -/-)"
    )
  )

  population <- list(
    species = "mouse (FVB wild-type and mdr1a/1b (-/-) knockout)",
    n_subjects = NA_integer_,
    disease_state = "healthy; P-gp tissue-distribution study",
    age_range = "adult male",
    weight_range = "30 g reference body weight",
    sex_female_pct = 0,
    dose_range = "5 mg/kg single IV bolus of 3H-domperidone",
    notes = paste(
      "NOT a population fit -- a deterministic whole-body PBPK built prior",
      "to the in vivo data. Physiological parameters (tissue composition,",
      "volumes, blood flows) are mouse reference values (Table 1); tissue",
      "partition coefficients and tissue unbound fractions were computed",
      "with the Rodgers & Rowland tissue-composition approach (Table 1).",
      "Transport parameters (PSA, CLPgp) were obtained by a three-step in",
      "vitro-in vivo extrapolation of Caco-2 and brain-endothelial",
      "permeability (Table 3); only the additional brain efflux CLout,OT",
      "was fitted to the measured brain concentrations. Tissue",
      "concentrations of 3H-domperidone were measured at 4 and 120 min in",
      "blood, plasma, brain and heart, and at 4, 7, 15, 30, 60 and 120 min",
      "in liver, in wild-type and knockout mice."
    )
  )

  ini({
    # =====================================================================
    # Whole-body / physiological constants. All fixed() -- a deterministic
    # PBPK with no estimated between-subject or residual variability.
    # =====================================================================
    bw_kg <- fixed(0.030)
    label("Mouse body weight (kg)") # Figure 1 / Table 1 '30 g body weight mouse'
    qco_coef <- fixed(0.235)
    label("Cardiac-output allometric coefficient (L/min/kg^0.75)") # Table 1 footnote a 'Qc = 0.235 x BW^0.75'
    qco_exp <- fixed(0.75)
    label("Cardiac-output allometric exponent (unitless)") # Table 1 footnote a 'Qc = 0.235 x BW^0.75'

    # Blood-flow fractions (fraction of cardiac output Qc) -- Table 1.
    fq_adipose <- fixed(0.07)
    label("Fraction of Qc to adipose (unitless)") # Table 1 adipose blood flow 0.07
    fq_bone <- fixed(0.218)
    label("Fraction of Qc to bone + rest-of-body (unitless)") # Table 1 'Bone + ROB' 0.218
    fq_brain <- fixed(0.031)
    label("Fraction of Qc to brain (unitless)") # Table 1 brain 0.031
    fq_gut <- fixed(0.141)
    label("Fraction of Qc to gut (unitless)") # Table 1 gut 0.141
    fq_heart <- fixed(0.066)
    label("Fraction of Qc to heart (unitless)") # Table 1 heart 0.066
    fq_kidney <- fixed(0.110)
    label("Fraction of Qc to kidney (unitless)") # Table 1 kidney 0.110
    fq_liver <- fixed(0.161)
    label("Fraction of Qc total hepatic flow (unitless)") # Table 1 liver 0.161
    fq_muscle <- fixed(0.159)
    label("Fraction of Qc to muscle (unitless)") # Table 1 muscle 0.159
    fq_skin <- fixed(0.058)
    label("Fraction of Qc to skin (unitless)") # Table 1 skin 0.058
    fq_spleen <- fixed(0.002)
    label("Fraction of Qc to spleen (unitless)") # Table 1 spleen 0.002

    # Tissue-volume fractions (fraction of body weight) -- Table 1.
    fvol_adipose <- fixed(0.0700)
    label("Adipose volume fraction of body weight (unitless)") # Table 1 adipose volume 0.0700
    fvol_bone <- fixed(0.0799)
    label("Bone + rest-of-body volume fraction of body weight (unitless)") # Table 1 'Bone + ROB' 0.0799
    fvol_brain <- fixed(0.0165)
    label("Brain volume fraction of body weight (unitless)") # Table 1 brain 0.0165
    fvol_gut <- fixed(0.0253)
    label("Gut volume fraction of body weight (unitless)") # Table 1 gut 0.0253
    fvol_heart <- fixed(0.0038)
    label("Heart volume fraction of body weight (unitless)") # Table 1 heart 0.0038
    fvol_kidney <- fixed(0.0135)
    label("Kidney volume fraction of body weight (unitless)") # Table 1 kidney 0.0135
    fvol_liver <- fixed(0.042)
    label("Liver volume fraction of body weight (unitless)") # Table 1 liver 0.042
    fvol_lung <- fixed(0.0073)
    label("Lung volume fraction of body weight (unitless)") # Table 1 lung 0.0073
    fvol_muscle <- fixed(0.384)
    label("Muscle volume fraction of body weight (unitless)") # Table 1 muscle 0.384
    fvol_skin <- fixed(0.1653)
    label("Skin volume fraction of body weight (unitless)") # Table 1 skin 0.1653
    fvol_spleen <- fixed(0.0035)
    label("Spleen volume fraction of body weight (unitless)") # Table 1 spleen 0.0035
    fvol_arterial <- fixed(0.0272)
    label("Arterial blood volume fraction of body weight (unitless)") # Table 1 arterial blood 0.0272
    fvol_venous <- fixed(0.0544)
    label("Venous blood volume fraction of body weight (unitless)") # Table 1 venous blood 0.0544

    # Tissue:plasma partition coefficients Ptp -- Table 1 (Rodgers & Rowland).
    ptp_adipose <- fixed(1.7258)
    label("Adipose:plasma partition coefficient (unitless)") # Table 1 adipose Ptp 1.7258
    ptp_bone <- fixed(2.0582)
    label("Bone + rest-of-body:plasma partition coefficient (unitless)") # Table 1 'Bone + ROB' Ptp 2.0582
    ptp_gut <- fixed(6.2541)
    label("Gut:plasma partition coefficient (unitless)") # Table 1 gut Ptp 6.2541
    ptp_kidney <- fixed(10.019)
    label("Kidney:plasma partition coefficient (unitless)") # Table 1 kidney Ptp 10.019
    ptp_liver <- fixed(9.2366)
    label("Liver:plasma partition coefficient (unitless)") # Table 1 liver Ptp 9.2366
    ptp_lung <- fixed(8.2560)
    label("Lung:plasma partition coefficient (unitless)") # Table 1 lung Ptp 8.2560
    ptp_muscle <- fixed(3.9387)
    label("Muscle:plasma partition coefficient (unitless)") # Table 1 muscle Ptp 3.9387
    ptp_skin <- fixed(5.1585)
    label("Skin:plasma partition coefficient (unitless)") # Table 1 skin Ptp 5.1585
    ptp_spleen <- fixed(6.3008)
    label("Spleen:plasma partition coefficient (unitless)") # Table 1 spleen Ptp 6.3008

    # Tissue unbound fractions fut for the MTB tissues -- Table 1.
    fu_brain <- fixed(0.0463)
    label("Brain tissue unbound fraction (unitless)") # Table 1 brain unbound fraction to tissue 0.0463
    fu_heart <- fixed(0.0212)
    label("Heart tissue unbound fraction (unitless)") # Table 1 heart unbound fraction to tissue 0.0212

    # =====================================================================
    # Domperidone physico-chemical parameters -- Table 4.
    # =====================================================================
    mw <- fixed(426)
    label("Domperidone molecular weight (g/mol)") # Table 4 molecular weight 426
    fu_plasma <- fixed(0.08)
    label("Fraction unbound in plasma (unitless)") # Table 4 fup 0.08
    bpr <- fixed(0.92)
    label("Blood:plasma concentration ratio (unitless)") # Table 4 BP 0.92
    logp <- fixed(3.35)
    label("Octanol:water log partition coefficient LogP (unitless)") # Table 4 LogP 3.35

    # =====================================================================
    # Hepatic-metabolism parameters -- Results 'Estimation of metabolic
    # parameters' and Equations 2-3. Intrinsic clearance is built from
    # microsomal Michaelis-Menten CYP450 kinetics; fumic from Equation 3.
    # =====================================================================
    vmax_cyp <- fixed(4.6)
    label("Domperidone CYP450 Vmax per nmol P450 (nmol/nmol/min)") # Results: Vmax(P450) = 4.6 nmol/nmolP450/min
    km_cyp <- fixed(130)
    label("Domperidone CYP450 Km (uM)") # Results: Km(P450) = 130 uM
    amount_cyp450_liver <- fixed(14)
    label("Hepatic CYP450 amount in a 30 g mouse (nmol)") # Results / Figure 3: NCYP450 = 14 nmol
    prot_inc <- fixed(20)
    label("Microsomal protein concentration for fumic (mg/mL)") # Eq. 3: Cmic = 20 mg microsomal protein/mL

    # =====================================================================
    # Mechanistic transport-based (MTB) brain and heart parameters -- Table 3.
    # Vascular blood volume is tabulated per 100 g of tissue; PSA and the
    # efflux clearances are in L/min. Only clout_ot_brain was fitted.
    # =====================================================================
    vblfrac_brain <- fixed(0.02)
    label("Brain vascular blood volume as a fraction of brain volume (fraction)") # Table 3 brain Vbl 2 mL/100 g tissue -> 0.02 of tissue volume (density 1)
    vblfrac_heart <- fixed(0.20)
    label("Heart vascular blood volume as a fraction of heart volume (fraction)") # Table 3 heart Vbl 20 mL/100 g tissue -> 0.20 of tissue volume (density 1)
    psa_brain <- fixed(3.56e-5)
    label("Brain permeability-surface-area product PSA (L/min)") # Table 3 brain PSA 3.56e-5 L/min
    psa_heart <- fixed(1.2e-3)
    label("Heart permeability-surface-area product PSA (L/min)") # Table 3 heart PSA 1.2e-3 L/min
    clpgp_brain <- fixed(3.71e-4)
    label("Brain P-gp-mediated efflux clearance (L/min)") # Table 3 brain ClP-gp 3.71e-4 L/min
    clpgp_heart <- fixed(2.61e-4)
    label("Heart P-gp-mediated efflux clearance (L/min)") # Table 3 heart ClP-gp 2.61e-4 L/min
    cl_efflux_brain_other_transporters <- fixed(2.8e-4)
    label("Brain additional (non-P-gp) efflux clearance; fitted (L/min)") # Table 3 brain Clout,OT 2.8e-4 L/min (footnote f: fitted to in vivo brain data)
    cl_efflux_heart_other_transporters <- fixed(0)
    label("Heart additional (non-P-gp) efflux clearance (L/min)") # Table 3 heart Clout,OT '--' (none)
    cl_influx_brain_other_transporters <- fixed(0)
    label("Brain influx clearance of other transporters (L/min)") # Methods: CLin,OT set to 0 (only passive + P-gp + additional efflux considered)
    cl_influx_heart_other_transporters <- fixed(0)
    label("Heart influx clearance of other transporters (L/min)") # Methods: CLin,OT set to 0
  })

  model({
    # ==================================================================
    # Cardiac output (L/min) and tissue volumes (L; tissue density 1 kg/L,
    # so volume fraction of BW in kg gives L).
    # ==================================================================
    qco <- qco_coef * bw_kg^qco_exp # Table 1 footnote a

    v_adipose <- fvol_adipose * bw_kg
    v_bone <- fvol_bone * bw_kg
    v_brain <- fvol_brain * bw_kg
    v_gut <- fvol_gut * bw_kg
    v_heart <- fvol_heart * bw_kg
    v_kidney <- fvol_kidney * bw_kg
    v_liver <- fvol_liver * bw_kg
    v_lung <- fvol_lung * bw_kg
    v_muscle <- fvol_muscle * bw_kg
    v_skin <- fvol_skin * bw_kg
    v_spleen <- fvol_spleen * bw_kg
    v_arterial <- fvol_arterial * bw_kg
    v_venous <- fvol_venous * bw_kg

    # Brain and heart split into a vascular-blood and an extravascular-tissue
    # sub-compartment; the per-100 g blood volume is a fraction of the tissue
    # volume (2 mL/100 g = 0.02 of tissue volume; 20 mL/100 g = 0.20).
    vbl_brain <- vblfrac_brain * v_brain
    vbl_heart <- vblfrac_heart * v_heart
    v_brain_ev <- v_brain - vbl_brain
    v_heart_ev <- v_heart - vbl_heart

    # ==================================================================
    # Blood flows (L/min). q_liver is total hepatic flow; the hepatic
    # artery carries q_liver - q_gut - q_spleen while gut and spleen drain
    # into the liver (portal). The arterial/lung/venous series carries the
    # sum of the tissue flows that return to venous blood (= 0.873 x Qco
    # from the Table-1 fractions); this is the mass-conserving reading of
    # Equations 6-8 (see the vignette for why Qco is not used literally).
    # ==================================================================
    q_adipose <- fq_adipose * qco
    q_bone <- fq_bone * qco
    q_brain <- fq_brain * qco
    q_gut <- fq_gut * qco
    q_heart <- fq_heart * qco
    q_kidney <- fq_kidney * qco
    q_liver <- fq_liver * qco
    q_muscle <- fq_muscle * qco
    q_skin <- fq_skin * qco
    q_spleen <- fq_spleen * qco
    q_series <- q_adipose + q_bone + q_brain + q_heart + q_kidney +
      q_muscle + q_skin + q_liver

    # ==================================================================
    # Hepatic intrinsic clearance (L/min) and microsomal unbound fraction.
    # CLint = Vmax/Km x NCYP450; the nmol/min-per-uM product is 1e-3 L/min
    # (1 nmol/uM = 1e-3 L). fumic from Eq. 3. Equation 5 scales CLint by
    # fup/fumic.
    # ==================================================================
    clint <- (vmax_cyp / km_cyp) * amount_cyp450_liver * 1e-3 # Eq. 2
    fu_microsomes <- 1 / (prot_inc * 10^(0.56 * logp - 1.41) + 1) # Eq. 3
    clh <- fu_plasma / fu_microsomes * clint # Eq. 5 metabolic-clearance coefficient on Cv,li

    # P-gp efflux is abolished in the mdr1a/1b knockout.
    clpgp_brain_eff <- clpgp_brain * (1 - STRAIN_ABCB1A_ABCB1B_KO)
    clpgp_heart_eff <- clpgp_heart * (1 - STRAIN_ABCB1A_ABCB1B_KO)

    # ==================================================================
    # Concentrations (mg/L). Well-stirred tissue effluent-blood
    # concentration Cv,t = Ct x BP / Ptp (Eq. 9). Blood pools are blood
    # concentrations; plasma = blood / BP.
    # ==================================================================
    c_adipose <- adipose / v_adipose
    cv_adipose <- c_adipose * bpr / ptp_adipose
    c_bone <- bone / v_bone
    cv_bone <- c_bone * bpr / ptp_bone
    c_gut <- gut / v_gut
    cv_gut <- c_gut * bpr / ptp_gut
    c_kidney <- kidney / v_kidney
    cv_kidney <- c_kidney * bpr / ptp_kidney
    c_liver <- liver / v_liver
    cv_liver <- c_liver * bpr / ptp_liver
    c_muscle <- muscle / v_muscle
    cv_muscle <- c_muscle * bpr / ptp_muscle
    c_skin <- skin / v_skin
    cv_skin <- c_skin * bpr / ptp_skin
    c_spleen <- spleen / v_spleen
    cv_spleen <- c_spleen * bpr / ptp_spleen

    cab <- arterial / v_arterial
    cvb <- venous / v_venous
    c_lung <- lung / v_lung
    cv_lung <- c_lung * bpr / ptp_lung

    # MTB brain and heart: extravascular tissue concentration, vascular
    # blood concentration, and the vascular plasma concentration (Cv/BP)
    # used at the membrane.
    c_brain_ev <- brain_tissue / v_brain_ev
    cv_brain <- brain_blood / vbl_brain
    cp_brain <- cv_brain / bpr
    c_heart_ev <- heart_tissue / v_heart_ev
    cv_heart <- heart_blood / vbl_heart
    cp_heart <- cv_heart / bpr

    # ==================================================================
    # Well-stirred non-eliminating tissues (Eq. 4) and liver (Eq. 5).
    # ==================================================================
    d/dt(adipose) <- q_adipose * (cab - cv_adipose)
    d/dt(bone) <- q_bone * (cab - cv_bone)
    d/dt(gut) <- q_gut * (cab - cv_gut)
    d/dt(kidney) <- q_kidney * (cab - cv_kidney)
    d/dt(muscle) <- q_muscle * (cab - cv_muscle)
    d/dt(skin) <- q_skin * (cab - cv_skin)
    d/dt(spleen) <- q_spleen * (cab - cv_spleen)
    d/dt(liver) <- (q_liver - q_spleen - q_gut) * cab +
      q_spleen * cv_spleen + q_gut * cv_gut -
      clh * cv_liver - q_liver * cv_liver # Eq. 5

    # ==================================================================
    # Arterial blood (Eq. 6), venous blood (Eq. 7), lung (Eq. 8). The
    # series carries q_series (the mass-conserving circulating flow).
    # ==================================================================
    d/dt(arterial) <- q_series * (cv_lung - cab) # Eq. 6
    d/dt(venous) <- q_adipose * cv_adipose + q_bone * cv_bone +
      q_kidney * cv_kidney + q_muscle * cv_muscle + q_skin * cv_skin +
      q_liver * cv_liver + q_brain * cv_brain + q_heart * cv_heart -
      q_series * cvb # Eq. 7
    d/dt(lung) <- q_series * (cvb - cv_lung) # Eq. 8

    # ==================================================================
    # MTB brain: extravascular tissue (Eq. 16) and vascular blood (Eq. 17).
    # Passive diffusion PSA x (fup*Cp - fut*Ct); P-gp and additional efflux
    # move unbound drug tissue -> blood; influx moves plasma -> tissue.
    # ==================================================================
    d/dt(brain_tissue) <- psa_brain * (fu_plasma * cp_brain - fu_brain * c_brain_ev) -
      fu_brain * c_brain_ev * (clpgp_brain_eff + cl_efflux_brain_other_transporters) +
      fu_plasma * cp_brain * cl_influx_brain_other_transporters # Eq. 16
    d/dt(brain_blood) <- q_brain * (cab - cv_brain) +
      psa_brain * (fu_brain * c_brain_ev - fu_plasma * cp_brain) +
      fu_brain * c_brain_ev * (clpgp_brain_eff + cl_efflux_brain_other_transporters) -
      fu_plasma * cp_brain * cl_influx_brain_other_transporters # Eq. 17

    # ==================================================================
    # MTB heart: extravascular tissue (Eq. 16) and vascular blood (Eq. 17).
    # No additional efflux or influx transporters for heart.
    # ==================================================================
    d/dt(heart_tissue) <- psa_heart * (fu_plasma * cp_heart - fu_heart * c_heart_ev) -
      fu_heart * c_heart_ev * (clpgp_heart_eff + cl_efflux_heart_other_transporters) +
      fu_plasma * cp_heart * cl_influx_heart_other_transporters # Eq. 16
    d/dt(heart_blood) <- q_heart * (cab - cv_heart) +
      psa_heart * (fu_heart * c_heart_ev - fu_plasma * cp_heart) +
      fu_heart * c_heart_ev * (clpgp_heart_eff + cl_efflux_heart_other_transporters) -
      fu_plasma * cp_heart * cl_influx_heart_other_transporters # Eq. 17

    # ==================================================================
    # Output concentrations (mg/L). Plasma = venous blood / BP. The brain
    # and heart total tissue concentrations (homogenate, including vascular
    # blood) are the amount-weighted average over the whole tissue volume;
    # the extravascular concentrations are also exposed.
    # ==================================================================
    c_plasma <- cvb / bpr
    c_plasma_uM <- 1000 * c_plasma / mw # mg/L -> umol/L via molecular weight
    c_blood_venous <- cvb
    c_blood_arterial <- cab
    # Brain and heart tissue concentrations are the extravascular Ct states of
    # Eq. 16 -- the "tissue concentration" the MTB model plots and compares
    # with the measured brain/heart data (Figures 6-7). The homogenate-
    # equivalent totals (including the vascular-blood sub-compartment: brain
    # 2%, heart 20% of tissue volume) are exposed separately.
    c_brain <- c_brain_ev
    c_heart <- c_heart_ev
    c_brain_total <- (brain_tissue + brain_blood) / v_brain
    c_heart_total <- (heart_tissue + heart_blood) / v_heart
    # No residual-error or IIV model: Fenneteau 2009 is a deterministic
    # whole-body PBPK built prior to the in vivo data and reports neither.
  })
}
