Zake_2021_metformin_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse). PBPK (whole-body, 20 compartments, COPASI/SBML).",
    "Metformin in a 27.5 g mouse, fitted by Zake et al. (2021) to the tissue",
    "concentration-time data of Wilcock and Bailey (1994) after 50 mg/kg",
    "oral and intravenous doses. Oral metformin enters the stomach lumen,",
    "empties first-order into the small-intestine lumen and is absorbed by",
    "four parallel routes taken from Caco-2 data (saturable PMAT/OCT3 uptake",
    "into enterocytes followed by saturable OCT1 efflux, saturable",
    "paracellular transport, and two passive diffusion terms); the rest of",
    "the lumen content goes to faeces. Distribution is perfusion-driven",
    "through stomach, intestine, portal vein, liver, lung, brain, heart,",
    "muscle, adipose and a lumped remainder, each with an estimated",
    "tissue:plasma partition coefficient. Elimination is renal only:",
    "glomerular filtration plus saturable OCT2 uptake into tubular cells and",
    "saturable MATE1 secretion into the tubular lumen, then first-order urine",
    "flow. One parameter set serves both routes. Deterministic",
    "typical-individual model: no between-subject variability or residual",
    "error was estimated. The human scale-up is",
    "Zake_2021_metformin_human_pbpk."
  )
  reference <- paste(
    "Zake DM, Kurlovics J, Zaharenko L, Komasilovs V, Klovins J, Stalidzans E.",
    "Physiologically based metformin pharmacokinetics model of mice and",
    "scale-up to humans for the estimation of concentrations in various",
    "tissues. PLoS One. 2021;16(4):e0249594. doi:10.1371/journal.pone.0249594.",
    "Parameter values from S1 Table; rate laws, events and the exact as-run",
    "values from the deposited SBML models 'Zake2021 - PBPK Metformin Mice PO",
    "single dose.xml' and '... Mice IV single dose.xml' (S1 Data; BioModels",
    "MODEL2103020001 and MODEL2103020002), which differ only in the dose.",
    "Data: Wilcock C, Bailey CJ. Xenobiotica. 1994;24:49-57.",
    "doi:10.3109/00498259409043220."
  )
  vignette <- "Zake_2021_metformin_pbpk"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/mL")

  # Oral doses enter the stomach lumen (`depot`); intravenous doses are a
  # bolus into venous plasma (`a_venous`). Both as metformin base (mg).
  dosing <- c("depot", "a_venous")

  paper_specific_compartments <- c(
    "a_enterocytes",
    "a_gut_vascular",
    "a_stomach",
    "a_kidney_plasma",
    "a_kidney_tissue",
    "a_kidney_tubule"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales every tissue and plasma volume (fraction of body weight x",
        "WT, with 1 mL = 1 g; S1 Table 'Volumes of compartments'). Cardiac",
        "output, the regional blood flows, GFR and the luminal volumes are",
        "absolute values in the source model and do NOT scale with weight.",
        "The deposited models use 27.5 g (WT = 0.0275 kg) and a 1.375 mg",
        "dose, i.e. 50 mg/kg; S1 Table tabulates volumes for a 25 g mouse",
        "(vignette Errata)."
      ),
      source_name = "Body Weight"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "metformin", units = "mg", specimen = "administration site", verified = TRUE),
    gut_lumen = list(analyte = "metformin", units = "mg", specimen = "administration site", verified = TRUE),
    a_enterocytes = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    a_gut_vascular = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    a_stomach = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    a_portal = list(analyte = "metformin", units = "mg", specimen = "plasma", verified = TRUE),
    a_liver = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    a_venous = list(analyte = "metformin", units = "mg", specimen = "plasma", verified = TRUE),
    a_lung = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    a_arterial = list(analyte = "metformin", units = "mg", specimen = "plasma", verified = TRUE),
    a_brain = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    a_heart = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    a_muscle = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    a_remainder = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    a_kidney_plasma = list(analyte = "metformin", units = "mg", specimen = "plasma", verified = TRUE),
    a_kidney_tissue = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    a_kidney_tubule = list(analyte = "metformin", units = "mg", specimen = "urine", verified = TRUE),
    a_urine = list(analyte = "metformin", units = "mg", specimen = "urine", verified = TRUE),
    a_feces = list(analyte = "metformin", units = "mg", specimen = "faeces", verified = TRUE)
  )

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "not reported in the source",
    weight_range = "27.5 g in the deposited models (S1 Table tabulates a 25 g mouse)",
    sex_female_pct = NA_real_,
    disease_state = "Normal (non-diabetic) mice",
    dose_range = "50 mg/kg metformin, single oral (gavage) or intravenous dose",
    regions = NA_character_,
    notes = paste(
      "Fit to the group-mean tissue data of Wilcock and Bailey (1994):",
      "after the oral dose, venous plasma, portal vein, small intestine,",
      "liver, kidney, heart, muscle, adipose and brain at 0.5, 1, 2, 4, 8",
      "and 24 h plus cumulative urine (61% of dose) and faeces (39%); after",
      "the intravenous dose, venous plasma, small intestine, stomach and",
      "liver at 0.5, 1, 2 and 4 h (Sections 4.3, 4.3.1). Partition",
      "coefficients and the renal and faecal rate constants were estimated;",
      "physiology came from the literature (S1 Table). The model was not",
      "externally validated (Section 2.1.1)."
    )
  )

  ini({
    # ---- Physiology (S1 Table; SBML 'PBPK model of metformin in mice') ----
    mw <- fixed(129.16); label("Molecular weight of metformin base (g/mol)") # SBML mg-amount rules: 129.16 * amount / 1e6
    lqc <- fixed(log(838.8)); label("Cardiac output (mL/h)") # S1 Table 'Blood flow' Total cardiac output = 838.8 mL/h (Brown 1997)
    lgfr <- fixed(log(20)); label("Glomerular filtration rate (mL/h)") # S1 Table 'Blood flow' Qgfr = 20 mL/h (Davies and Morris 1993)

    fq_brain <- fixed(0.033); label("Brain blood flow; fraction of cardiac output (fraction)") # S1 Table 'Blood flow' Brain 0.033
    fq_fat <- fixed(0.005); label("Adipose blood flow; fraction of cardiac output (fraction)") # S1 Table 'Blood flow' Adipose 0.005
    fq_heart <- fixed(0.066); label("Heart blood flow; fraction of cardiac output (fraction)") # S1 Table 'Blood flow' Heart 0.066
    fq_gut <- fixed(0.135); label("Small-intestine wall blood flow; fraction of cardiac output (fraction)") # S1 Table 'Blood flow' Intestinal wall 0.135
    fq_kidney <- fixed(0.091); label("Renal blood flow; fraction of cardiac output (fraction)") # S1 Table 'Blood flow' Kidney 0.091
    fq_hepatic_artery <- fixed(0.02); label("Hepatic arterial blood flow; fraction of cardiac output (fraction)") # S1 Table 'Blood flow' Liver 0.02
    fq_muscle <- fixed(0.159); label("Skeletal muscle blood flow; fraction of cardiac output (fraction)") # S1 Table 'Blood flow' Skeletal muscle 0.159
    fq_remainder <- fixed(0.411); label("Remainder blood flow; fraction of cardiac output (fraction)") # S1 Table 'Blood flow' All other organs 0.411
    fq_portal <- fixed(0.06); label("Direct arterial-to-portal-vein blood flow; fraction of cardiac output (fraction)") # S1 Table 'Blood flow' Portal vein 0.06
    fq_stomach <- fixed(0.02); label("Stomach wall blood flow; fraction of cardiac output (fraction)") # S1 Table 'Blood flow' Stomach 0.02

    fvol_brain <- fixed(0.0165); label("Brain volume; fraction of body weight (fraction)") # S1 Table 'Volumes' Brain 0.0165
    fvol_fat <- fixed(0.07); label("Adipose volume; fraction of body weight (fraction)") # S1 Table 'Volumes' Adipose 0.07
    fvol_heart <- fixed(0.005); label("Heart volume; fraction of body weight (fraction)") # S1 Table 'Volumes' Heart 0.005
    fvol_enterocytes <- fixed(0.0025); label("Enterocyte volume; fraction of body weight (fraction)") # S1 Table 'Volumes' IntestineEnterocytes 0.0025
    fvol_gut_vascular <- fixed(0.0228); label("Small-intestine vascular and interstitial volume; fraction of body weight (fraction)") # S1 Table 'Volumes' IntestineVascular 0.0228
    fvol_kidney_plasma <- fixed(0.0056); label("Renal plasma volume; fraction of body weight (fraction)") # S1 Table 'Volumes' KidneyPlasma 0.0056
    fvol_kidney_tissue <- fixed(0.0056); label("Renal tissue volume; fraction of body weight (fraction)") # S1 Table 'Volumes' KidneyTissue 0.0056
    fvol_kidney_tubule <- fixed(0.0056); label("Proximal tubular lumen volume; fraction of body weight (fraction)") # S1 Table 'Volumes' KidneyTubular 0.0056
    fvol_liver <- fixed(0.0549); label("Liver volume; fraction of body weight (fraction)") # S1 Table 'Volumes' Liver 0.0549
    fvol_lung <- fixed(0.0073); label("Lung volume; fraction of body weight (fraction)") # S1 Table 'Volumes' Lungs 0.0073
    fvol_muscle <- fixed(0.384); label("Skeletal muscle volume; fraction of body weight (fraction)") # S1 Table 'Volumes' Skeletal muscle 0.384
    fvol_remainder <- fixed(0.3585); label("Remainder volume; fraction of body weight (fraction)") # S1 Table 'Volumes' All other organs 0.3585
    fvol_arterial <- fixed(0.0125); label("Arterial plasma volume; fraction of body weight (fraction)") # S1 Table 'Volumes' Arterial plasma 0.0125
    fvol_venous <- fixed(0.0375); label("Venous plasma volume; fraction of body weight (fraction)") # S1 Table 'Volumes' Venous plasma 0.0375
    fvol_portal <- fixed(0.0058); label("Portal vein volume; fraction of body weight (fraction)") # S1 Table 'Volumes' Portal vein 0.0058
    fvol_stomach <- fixed(0.006); label("Stomach wall volume; fraction of body weight (fraction)") # S1 Table 'Volumes' Stomach wall 0.006
    v_stomach_lumen <- fixed(0.4); label("Stomach lumen volume (mL)") # S1 Table 'Volumes' Stomach lumen 0.4 mL (McConnell 2008)
    v_gut_lumen <- fixed(0.6); label("Small-intestine lumen volume (mL)") # S1 Table 'Volumes' Intestinal lumen 0.6 mL (McConnell 2008)

    # ---- Tissue:plasma partition coefficients (Table 3; S1 Table; estimated) ----
    lkp_liver <- fixed(log(5.5)); label("Liver:plasma partition coefficient (unitless)") # Table 3 / S1 Table 06.3 Ktp = 5.5
    lkp_brain <- fixed(log(0.8)); label("Brain:plasma partition coefficient (unitless)") # Table 3 / S1 Table 08.2 Ktp = 0.8
    lkp_fat <- fixed(log(0.73)); label("Adipose:plasma partition coefficient (unitless)") # S1 Table 10.2 Ktp = 0.73 (Table 3 rounds to 0.7)
    lkp_heart <- fixed(log(2.50008880523789)); label("Heart:plasma partition coefficient (unitless)") # SBML Ktp_Heart = 2.50008880523789; Table 3 / S1 Table 11.2 = 2.5
    lkp_kidney <- fixed(log(4.5)); label("Kidney:plasma partition coefficient (unitless)") # Table 3 / S1 Table 13.2 Ktp = 4.5
    lkp_muscle <- fixed(log(4.1)); label("Muscle:plasma partition coefficient (unitless)") # Table 3 / S1 Table 09.2 Ktp = 4.1
    lkp_remainder <- fixed(log(0.8)); label("Remainder:plasma partition coefficient (unitless)") # Table 3 / S1 Table 12.2 Ktp = 0.8
    lkp_lung <- fixed(log(3)); label("Lung:plasma partition coefficient (unitless)") # Table 3 / S1 Table 07.2 Ktp = 3
    lkp_stomach <- fixed(log(3.20000000001417)); label("Stomach:plasma partition coefficient (unitless)") # SBML Ktp_Stomach = 3.20000000001417; Table 3 / S1 Table 05.2 = 3.2
    lkp_gut <- fixed(log(4.6)); label("Small-intestine:plasma partition coefficient (unitless)") # Table 3 / S1 Table 03.5 Ktp = 4.6

    # ---- Gastrointestinal transit (S1 Table, estimated) ----
    lq_stomach_lumen_gut_lumen <- fixed(log(3.16214)); label("Stomach-lumen-to-intestine-lumen emptying clearance (mL/h)") # SBML 01. k1 = 3.16214; S1 Table 01. k1 = 3.16 mL/h
    lq_gut_lumen_feces <- fixed(log(0.177684)); label("Intestine-lumen-to-faeces transit clearance (mL/h)") # SBML 02. k1 = 0.177684; S1 Table 02. k1 = 0.178 mL/h

    # ---- Intestinal absorption (S1 Table; Proctor 2008 Caco-2 values) ----
    lvmax_pmat <- fixed(log(1271)); label("Vmax, lumen-to-enterocyte PMAT/OCT3 uptake (nmol/h)") # S1 Table 03.2 V = 1271 (Proctor 2008)
    lkm_pmat <- fixed(log(900)); label("Km, lumen-to-enterocyte PMAT/OCT3 uptake (nmol/mL)") # S1 Table 03.2 Km = 900
    lvmax_oct1_gut <- fixed(log(495)); label("Vmax, enterocyte-to-vascular OCT1 efflux (nmol/h)") # S1 Table 03.3 V = 495 (estimated; Discussion 3.1)
    lkm_oct1_gut <- fixed(log(12300)); label("Km, enterocyte-to-vascular OCT1 efflux (nmol/mL)") # S1 Table 03.3 Km = 12300
    lvmax_paracellular <- fixed(log(19.2)); label("Vmax, saturable lumen-to-vascular paracellular transport (nmol/h)") # S1 Table 03.4 V = 19.2 (Proctor 2008)
    lkm_paracellular <- fixed(log(60)); label("Km, saturable lumen-to-vascular paracellular transport (nmol/mL)") # S1 Table 03.4 Km = 60
    lps_enterocyte <- fixed(log(0.14)); label("Lumen-enterocyte passive diffusion clearance (mL/h)") # S1 Table 03.6 k1 = 0.14 (Proctor 2008)
    lps_paracellular <- fixed(log(0.26)); label("Lumen-vascular passive paracellular diffusion clearance (mL/h)") # S1 Table 03.7 k1 = 0.26 (Proctor 2008)

    # ---- Renal elimination (S1 Table) ----
    lvmax_oct2 <- fixed(log(87339.5)); label("Vmax, renal-plasma-to-tubular-cell OCT2 uptake (nmol/h)") # SBML 13.4 V = 87339.5; S1 Table 13.4 V = 87339 (estimated)
    lkm_oct2 <- fixed(log(1380)); label("Km, renal OCT2 uptake (nmol/mL)") # S1 Table 13.4 Km = 1380 (Kimura 2005)
    lvmax_mate1 <- fixed(log(3000)); label("Vmax, tubular-cell-to-lumen MATE1 secretion (nmol/h)") # S1 Table 13.5 V = 3000 (estimated)
    lkm_mate1 <- fixed(log(230)); label("Km, renal MATE1 secretion (nmol/mL)") # S1 Table 13.5 Km = 230 (Chen 2010)
    lq_urine <- fixed(log(1.6)); label("Tubular-lumen-to-urine flow clearance (mL/h)") # S1 Table 13.6 k1 = 1.6 mL/h (estimated)

    propSd <- fixed(0); label("Proportional residual error; zero, not reported by the source (fraction)") # deterministic model, no residual error estimated
  })

  model({
    # ---- Volumes (mL; 1 mL = 1 g, body weight in g = WT * 1000) ----
    bw <- WT * 1000
    v_brain <- bw * fvol_brain
    v_fat <- bw * fvol_fat
    v_heart <- bw * fvol_heart
    v_enterocytes <- bw * fvol_enterocytes
    v_gut_vascular <- bw * fvol_gut_vascular
    v_kidney_plasma <- bw * fvol_kidney_plasma
    v_kidney_tissue <- bw * fvol_kidney_tissue
    v_kidney_tubule <- bw * fvol_kidney_tubule
    v_liver <- bw * fvol_liver
    v_lung <- bw * fvol_lung
    v_muscle <- bw * fvol_muscle
    v_remainder <- bw * fvol_remainder
    v_arterial <- bw * fvol_arterial
    v_venous <- bw * fvol_venous
    v_portal <- bw * fvol_portal
    v_stomach <- bw * fvol_stomach

    # ---- Blood flows (mL/h); absolute, not weight-scaled, as in the source ----
    qc <- exp(lqc)
    gfr <- exp(lgfr)
    q_brain <- qc * fq_brain
    q_fat <- qc * fq_fat
    q_heart <- qc * fq_heart
    q_gut <- qc * fq_gut
    q_kidney <- qc * fq_kidney
    q_hepatic_artery <- qc * fq_hepatic_artery
    q_muscle <- qc * fq_muscle
    q_remainder <- qc * fq_remainder
    q_portal <- qc * fq_portal
    q_stomach <- qc * fq_stomach
    q_portal_out <- q_stomach + q_portal + q_gut
    q_liver_out <- q_portal_out + q_hepatic_artery

    kp_liver <- exp(lkp_liver)
    kp_brain <- exp(lkp_brain)
    kp_fat <- exp(lkp_fat)
    kp_heart <- exp(lkp_heart)
    kp_kidney <- exp(lkp_kidney)
    kp_muscle <- exp(lkp_muscle)
    kp_remainder <- exp(lkp_remainder)
    kp_lung <- exp(lkp_lung)
    kp_stomach <- exp(lkp_stomach)
    kp_gut <- exp(lkp_gut)

    q_stomach_lumen_gut_lumen <- exp(lq_stomach_lumen_gut_lumen)
    q_gut_lumen_feces <- exp(lq_gut_lumen_feces)
    q_urine <- exp(lq_urine)

    vmax_pmat <- exp(lvmax_pmat)
    vmax_oct1_gut <- exp(lvmax_oct1_gut)
    vmax_paracellular <- exp(lvmax_paracellular)
    ps_enterocyte <- exp(lps_enterocyte)
    ps_paracellular <- exp(lps_paracellular)
    km_pmat <- exp(lkm_pmat)
    km_oct1_gut <- exp(lkm_oct1_gut)
    km_paracellular <- exp(lkm_paracellular)
    vmax_oct2 <- exp(lvmax_oct2)
    vmax_mate1 <- exp(lvmax_mate1)
    km_oct2 <- exp(lkm_oct2)
    km_mate1 <- exp(lkm_mate1)

    # ---- Concentrations (nmol/mL); states are mg, 1 mg = 1e6 / mw nmol ----
    nmol_per_mg <- 1e6 / mw
    c_stomach_lumen <- depot * nmol_per_mg / v_stomach_lumen
    c_gut_lumen <- gut_lumen * nmol_per_mg / v_gut_lumen
    c_enterocytes <- a_enterocytes * nmol_per_mg / v_enterocytes
    c_gut_vascular <- a_gut_vascular * nmol_per_mg / v_gut_vascular
    c_stomach <- a_stomach * nmol_per_mg / v_stomach
    c_portal <- a_portal * nmol_per_mg / v_portal
    c_liver <- a_liver * nmol_per_mg / v_liver
    c_venous <- a_venous * nmol_per_mg / v_venous
    c_lung <- a_lung * nmol_per_mg / v_lung
    c_arterial <- a_arterial * nmol_per_mg / v_arterial
    c_brain <- a_brain * nmol_per_mg / v_brain
    c_heart <- a_heart * nmol_per_mg / v_heart
    c_muscle <- a_muscle * nmol_per_mg / v_muscle
    c_fat <- a_fat * nmol_per_mg / v_fat
    c_remainder <- a_remainder * nmol_per_mg / v_remainder
    c_kidney_plasma <- a_kidney_plasma * nmol_per_mg / v_kidney_plasma
    c_kidney_tissue <- a_kidney_tissue * nmol_per_mg / v_kidney_tissue
    c_kidney_tubule <- a_kidney_tubule * nmol_per_mg / v_kidney_tubule

    # ---- Reaction fluxes (nmol/h), numbered as in the source model ----
    r01 <- q_stomach_lumen_gut_lumen * c_stomach_lumen
    r02 <- q_gut_lumen_feces * c_gut_lumen
    r031 <- q_gut * c_arterial
    r032 <- vmax_pmat * c_gut_lumen / (km_pmat + c_gut_lumen)
    r033 <- vmax_oct1_gut * c_enterocytes / (km_oct1_gut + c_enterocytes)
    r034 <- vmax_paracellular * c_gut_lumen / (km_paracellular + c_gut_lumen)
    r035 <- q_gut * c_gut_vascular / kp_gut
    r036 <- ps_enterocyte * (c_gut_lumen - c_enterocytes)
    r037 <- ps_paracellular * (c_gut_lumen - c_gut_vascular)
    r04 <- q_portal * c_arterial
    r051 <- q_stomach * c_arterial
    r052 <- q_stomach * c_stomach / kp_stomach
    r061 <- q_hepatic_artery * c_arterial
    r062 <- q_portal_out * c_portal
    r063 <- q_liver_out * c_liver / kp_liver
    r071 <- qc * c_venous
    r072 <- qc * c_lung / kp_lung
    r081 <- q_brain * c_arterial
    r082 <- q_brain * c_brain / kp_brain
    r091 <- q_muscle * c_arterial
    r092 <- q_muscle * c_muscle / kp_muscle
    r101 <- q_fat * c_arterial
    r102 <- q_fat * c_fat / kp_fat
    r111 <- q_heart * c_arterial
    r112 <- q_heart * c_heart / kp_heart
    r121 <- q_remainder * c_arterial
    r122 <- q_remainder * c_remainder / kp_remainder
    r131 <- q_kidney * c_arterial
    r132 <- q_kidney * c_kidney_plasma / kp_kidney
    # Glomerular filtration (13.3) moves metformin from renal plasma to the
    # tubular lumen at GFR times the ARTERIAL plasma concentration, as in the
    # source model.
    r133 <- gfr * c_arterial
    r134 <- vmax_oct2 * c_kidney_plasma / (km_oct2 + c_kidney_plasma)
    r135 <- vmax_mate1 * c_kidney_tissue / (km_mate1 + c_kidney_tissue)
    r136 <- q_urine * c_kidney_tubule

    # ---- Mass balance (mg/h) ----
    d/dt(depot) <- -r01 / nmol_per_mg
    d/dt(gut_lumen) <- (r01 - r02 - r032 - r034 - r036 - r037) / nmol_per_mg
    d/dt(a_enterocytes) <- (r032 + r036 - r033) / nmol_per_mg
    d/dt(a_gut_vascular) <- (r031 + r033 + r034 + r037 - r035) / nmol_per_mg
    d/dt(a_stomach) <- (r051 - r052) / nmol_per_mg
    d/dt(a_portal) <- (r035 + r04 + r052 - r062) / nmol_per_mg
    d/dt(a_liver) <- (r061 + r062 - r063) / nmol_per_mg
    d/dt(a_venous) <- (r063 + r082 + r092 + r102 + r112 + r122 + r132 - r071) / nmol_per_mg
    d/dt(a_lung) <- (r071 - r072) / nmol_per_mg
    d/dt(a_arterial) <- (r072 - r031 - r04 - r051 - r061 - r081 - r091 - r101 - r111 - r121 - r131) / nmol_per_mg
    d/dt(a_brain) <- (r081 - r082) / nmol_per_mg
    d/dt(a_heart) <- (r111 - r112) / nmol_per_mg
    d/dt(a_muscle) <- (r091 - r092) / nmol_per_mg
    d/dt(a_fat) <- (r101 - r102) / nmol_per_mg
    d/dt(a_remainder) <- (r121 - r122) / nmol_per_mg
    d/dt(a_kidney_plasma) <- (r131 - r132 - r133 - r134) / nmol_per_mg
    d/dt(a_kidney_tissue) <- (r134 - r135) / nmol_per_mg
    d/dt(a_kidney_tubule) <- (r133 + r135 - r136) / nmol_per_mg
    d/dt(a_urine) <- r136 / nmol_per_mg
    d/dt(a_feces) <- r02 / nmol_per_mg

    # ---- Outputs (nmol/mL), as plotted in Figs 1-2 ----
    Carterial <- c_arterial
    Cportal <- c_portal
    Cliver <- c_liver
    Cstomach <- c_stomach
    Clung <- c_lung
    Cbrain <- c_brain
    Cheart <- c_heart
    Cmuscle <- c_muscle
    Cadipose <- c_fat
    Cremainder <- c_remainder
    # 'Intestine' and 'kidney' in the paper are the volume-weighted means of
    # the intestinal wall (enterocytes + vascular) and of the three renal
    # sub-compartments (SBML mIntestineSum, mKidneySum).
    Cintestine <- (a_enterocytes + a_gut_vascular) * nmol_per_mg / (v_enterocytes + v_gut_vascular)
    Ckidney <- (a_kidney_plasma + a_kidney_tissue + a_kidney_tubule) * nmol_per_mg /
      (v_kidney_plasma + v_kidney_tissue + v_kidney_tubule)
    # Venous plasma (inferior vena cava) is the paper's 'plasma' (Table 1-2, Fig 1-2).
    Cc <- c_venous
    Cc ~ prop(propSd)
  })
}
