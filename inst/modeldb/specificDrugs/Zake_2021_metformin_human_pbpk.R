Zake_2021_metformin_human_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, 21 compartments, COPASI/SBML). Metformin in a",
    "70 kg healthy adult, scaled up by Zake et al. (2021) from their mouse",
    "PBPK model (Zake_2021_metformin_mouse_pbpk). Oral metformin enters the",
    "stomach lumen, empties first-order into the small-intestine lumen and is",
    "absorbed by four parallel routes taken from Caco-2 data (saturable",
    "PMAT/OCT3 uptake into enterocytes followed by saturable OCT1 efflux,",
    "saturable paracellular transport, and two passive diffusion terms); the",
    "rest of the lumen content goes to faeces. Distribution is perfusion-",
    "driven through stomach, intestine, portal vein, liver, lung, brain,",
    "heart, muscle, adipose and a lumped remainder, each with a",
    "tissue:plasma partition coefficient carried over unchanged from the",
    "mouse fit, plus first-order exchange with red blood cells. Elimination is",
    "renal only: glomerular filtration plus saturable OCT2 uptake into",
    "tubular cells and saturable MATE1 secretion into the tubular lumen,",
    "then first-order urine flow. Two scale-up coefficients, estimated on",
    "human data, multiply the mouse intestinal (0.7) and renal (320)",
    "transport capacities. Deterministic typical-individual model: no",
    "between-subject variability or residual error was estimated."
  )
  reference <- paste(
    "Zake DM, Kurlovics J, Zaharenko L, Komasilovs V, Klovins J, Stalidzans E.",
    "Physiologically based metformin pharmacokinetics model of mice and",
    "scale-up to humans for the estimation of concentrations in various",
    "tissues. PLoS One. 2021;16(4):e0249594. doi:10.1371/journal.pone.0249594.",
    "Parameter values from S2 Table; rate laws, events and the exact as-run",
    "values from the deposited SBML model 'Zake2021 - PBPK Metformin Human",
    "single PO dose.xml' (S1 Data; BioModels MODEL2103020003). See the",
    "vignette Errata for three places where S2 Table and the deposit differ."
  )
  vignette <- "Zake_2021_metformin_pbpk"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/mL")

  # Oral doses enter the stomach lumen (`depot`) as metformin base (mg).
  dosing <- c("depot")

  paper_specific_compartments <- c(
    "a_enterocytes",
    "a_gut_vascular",
    "a_stomach",
    "a_kidney_plasma",
    "a_kidney_tissue",
    "a_kidney_tubule",
    "a_rbc"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales every tissue and plasma volume (fraction of body weight x",
        "WT, with 1 mL = 1 g; S2 Table 'Volumes of compartments'). Cardiac",
        "output, the regional blood flows, GFR and the luminal volumes are",
        "absolute values in the source model and do NOT scale with weight.",
        "Every simulation in the paper uses 70 kg (Section 4.5: 'weight is",
        "an adjustable parameter in the model')."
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
    a_feces = list(analyte = "metformin", units = "mg", specimen = "faeces", verified = TRUE),
    a_rbc = list(analyte = "metformin", units = "mg", specimen = "blood cell", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 2L,
    age_range = "adults; not tabulated in the source",
    weight_range = "70 kg reference individual (Section 4.5)",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Healthy volunteers. Fit to mean plasma, red-blood-cell and urine",
      "data of 9 volunteers after 500 mg metformin hydrochloride (Zaharenko",
      "2016; S3 Table) and mean plasma data of the 1000 mg arm of Chung 2018",
      "(10 healthy men randomised between 1000 mg and 250 mg)."
    ),
    dose_range = paste(
      "Oral metformin hydrochloride 250-1500 mg single dose and 500-1500 mg",
      "every 12 h; the model is dosed as metformin base (1000 mg",
      "hydrochloride = 778.4 mg base, Section 4.3)."
    ),
    regions = "Latvia (Zaharenko); South Korea (Chung)",
    notes = paste(
      "Deterministic typical-individual model; no IIV or residual error.",
      "Validated without refitting against four further mean plasma datasets",
      "(Chung 2018 250 mg, Gusler 2001 500 mg, Wen 2018 750 mg, El Messaoudi",
      "2016 500 mg twice daily; Table 5, Fig 4). Partition coefficients",
      "come from the mouse model (Section 4.5)."
    )
  )

  paper_specific_parameters <- c("f_surface", "f_intestine", "f_kidney")

  ini({
    # ---- Physiology (S2 Table; SBML 'PBPK model of metformin in humans') ----
    mw <- fixed(129.16); label("Molecular weight of metformin base (g/mol)") # SBML mg-amount rules: 129.16 * amount / 1e6
    lqc <- fixed(log(312000)); label("Cardiac output (mL/h)") # S2 Table 'Blood flow' Total cardiac output = 312000 mL/h
    lgfr <- fixed(log(5600)); label("Glomerular filtration rate (mL/h)") # S2 Table 'Blood flow' Qgfr = 5600 mL/h (Schlender 2016)

    fq_brain <- fixed(0.114); label("Brain blood flow; fraction of cardiac output (fraction)") # S2 Table 'Blood flow' Brain 0.114
    fq_fat <- fixed(0.052); label("Adipose blood flow; fraction of cardiac output (fraction)") # S2 Table 'Blood flow' Adipose 0.052
    fq_heart <- fixed(0.04); label("Heart blood flow; fraction of cardiac output (fraction)") # S2 Table 'Blood flow' Heart 0.04
    fq_gut <- fixed(0.106); label("Small-intestine wall blood flow; fraction of cardiac output (fraction)") # S2 Table 'Blood flow' Intestinal wall 0.106
    fq_kidney <- fixed(0.175); label("Renal blood flow; fraction of cardiac output (fraction)") # S2 Table 'Blood flow' Kidney 0.175
    fq_hepatic_artery <- fixed(0.046); label("Hepatic arterial blood flow; fraction of cardiac output (fraction)") # S2 Table 'Blood flow' Liver 0.046
    fq_muscle <- fixed(0.191); label("Skeletal muscle blood flow; fraction of cardiac output (fraction)") # S2 Table 'Blood flow' Skeletal muscle 0.191
    fq_remainder <- fixed(0.201); label("Remainder blood flow; fraction of cardiac output (fraction)") # S2 Table 'Blood flow' All other organs 0.201
    fq_portal <- fixed(0.064); label("Direct arterial-to-portal-vein blood flow; fraction of cardiac output (fraction)") # S2 Table 'Blood flow' Portal vein 0.064
    fq_stomach <- fixed(0.011); label("Stomach wall blood flow; fraction of cardiac output (fraction)") # S2 Table 'Blood flow' Stomach 0.011

    fvol_brain <- fixed(0.02); label("Brain volume; fraction of body weight (fraction)") # S2 Table 'Volumes' Brain 0.02
    fvol_fat <- fixed(0.215); label("Adipose volume; fraction of body weight (fraction)") # S2 Table 'Volumes' Adipose 0.215
    fvol_heart <- fixed(0.005); label("Heart volume; fraction of body weight (fraction)") # S2 Table 'Volumes' Heart 0.005
    fvol_enterocytes <- fixed(0.0012); label("Enterocyte volume; fraction of body weight (fraction)") # S2 Table 'Volumes' IntestineEnterocytes 0.0012
    fvol_gut_vascular <- fixed(0.009); label("Small-intestine vascular and interstitial volume; fraction of body weight (fraction)") # S2 Table 'Volumes' IntestineVascular 0.009
    fvol_kidney_plasma <- fixed(0.00146); label("Renal plasma volume; fraction of body weight (fraction)") # S2 Table 'Volumes' KidneyPlasma 0.00146
    fvol_kidney_tissue <- fixed(0.00146); label("Renal tissue volume; fraction of body weight (fraction)") # S2 Table 'Volumes' KidneyTissue 0.00146
    fvol_kidney_tubule <- fixed(0.00146); label("Proximal tubular lumen volume; fraction of body weight (fraction)") # S2 Table 'Volumes' KidneyTubular 0.00146
    fvol_liver <- fixed(0.0257); label("Liver volume; fraction of body weight (fraction)") # S2 Table 'Volumes' Liver 0.0257
    fvol_lung <- fixed(0.0076); label("Lung volume; fraction of body weight (fraction)") # S2 Table 'Volumes' Lungs 0.0076
    fvol_muscle <- fixed(0.4); label("Skeletal muscle volume; fraction of body weight (fraction)") # S2 Table 'Volumes' Skeletal muscle 0.4
    fvol_remainder <- fixed(0.233); label("Remainder volume; fraction of body weight (fraction)") # S2 Table 'Volumes' All other organs 0.233
    fvol_rbc <- fixed(0.0314); label("Red blood cell volume; fraction of body weight (fraction)") # S2 Table 'Volumes' Red blood cells 0.0314
    fvol_arterial <- fixed(0.0107); label("Arterial plasma volume; fraction of body weight (fraction)") # S2 Table 'Volumes' Arterial plasma 0.0107
    fvol_venous <- fixed(0.0321); label("Venous plasma volume; fraction of body weight (fraction)") # S2 Table 'Volumes' Venous plasma 0.0321
    fvol_portal <- fixed(0.0028); label("Portal vein volume; fraction of body weight (fraction)") # S2 Table 'Volumes' Portal vein 0.0028
    fvol_stomach <- fixed(0.0021); label("Stomach wall volume; fraction of body weight (fraction)") # S2 Table 'Volumes' Stomach 0.0021
    v_stomach_lumen <- fixed(350); label("Stomach lumen volume (mL)") # SBML compartment StomachLumen = 350 mL; S2 Table prints 300 (vignette Errata)
    v_gut_lumen <- fixed(500); label("Small-intestine lumen volume (mL)") # S2 Table 'Volumes' Intestinal lumen 500 mL

    # ---- Tissue:plasma partition coefficients, from the mouse fit (Table 3; S2 Table) ----
    lkp_liver <- fixed(log(5.5)); label("Liver:plasma partition coefficient (unitless)") # Table 3 / S2 Table 06.3 Ktp = 5.5
    lkp_brain <- fixed(log(0.8)); label("Brain:plasma partition coefficient (unitless)") # Table 3 / S2 Table 08.2 Ktp = 0.8
    lkp_fat <- fixed(log(0.73)); label("Adipose:plasma partition coefficient (unitless)") # S2 Table 10.2 Ktp = 0.73 (Table 3 rounds to 0.7)
    lkp_heart <- fixed(log(2.5)); label("Heart:plasma partition coefficient (unitless)") # Table 3 / S2 Table 11.2 Ktp = 2.5
    lkp_kidney <- fixed(log(4.5)); label("Kidney:plasma partition coefficient (unitless)") # Table 3 / S2 Table 13.2 Ktp = 4.5
    lkp_muscle <- fixed(log(4.1)); label("Muscle:plasma partition coefficient (unitless)") # Table 3 / S2 Table 09.2 Ktp = 4.1
    lkp_remainder <- fixed(log(0.8)); label("Remainder:plasma partition coefficient (unitless)") # Table 3 / S2 Table 12.2 Ktp = 0.8
    lkp_lung <- fixed(log(3)); label("Lung:plasma partition coefficient (unitless)") # Table 3 / S2 Table 07.2 Ktp = 3
    lkp_stomach <- fixed(log(3.2)); label("Stomach:plasma partition coefficient (unitless)") # Table 3 / S2 Table 05.2 Ktp = 3.2
    lkp_gut <- fixed(log(4.6)); label("Small-intestine:plasma partition coefficient (unitless)") # Table 3 / S2 Table 03.5 Ktp = 4.6

    # ---- Gastrointestinal transit (S2 Table, estimated) ----
    lq_stomach_lumen_gut_lumen <- fixed(log(350)); label("Stomach-lumen-to-intestine-lumen emptying clearance (mL/h)") # S2 Table 01. k1 = 350 mL/h
    lq_gut_lumen_feces <- fixed(log(650)); label("Intestine-lumen-to-faeces transit clearance (mL/h)") # S2 Table 02. k1 = 650 mL/h

    # ---- Intestinal absorption, mouse (Caco-2) values before scale-up (S1/S2 Table) ----
    lvmax_pmat <- fixed(log(1271)); label("Vmax, lumen-to-enterocyte PMAT/OCT3 uptake before scale-up (nmol/h)") # S2 Table 03.2 V: 1271 (Proctor 2008)
    lkm_pmat <- fixed(log(900)); label("Km, lumen-to-enterocyte PMAT/OCT3 uptake (nmol/mL)") # S2 Table 03.2 Km = 900
    lvmax_oct1_gut <- fixed(log(495)); label("Vmax, enterocyte-to-vascular OCT1 efflux before scale-up (nmol/h)") # S2 Table 03.3 V: 495 (estimated; Discussion 3.1)
    lkm_oct1_gut <- fixed(log(12300)); label("Km, enterocyte-to-vascular OCT1 efflux (nmol/mL)") # S2 Table 03.3 Km = 12300
    lvmax_paracellular <- fixed(log(19.2)); label("Vmax, saturable lumen-to-vascular paracellular transport before scale-up (nmol/h)") # S2 Table 03.4 V: 19.2 (Proctor 2008)
    lkm_paracellular <- fixed(log(60)); label("Km, saturable lumen-to-vascular paracellular transport (nmol/mL)") # S2 Table 03.4 Km = 60
    lps_enterocyte <- fixed(log(0.14)); label("Lumen-enterocyte passive diffusion clearance before scale-up (mL/h)") # S2 Table 03.6 k: 0.14 (Proctor 2008)
    lps_paracellular <- fixed(log(0.26)); label("Lumen-vascular passive paracellular diffusion clearance before scale-up (mL/h)") # S2 Table 03.7 k: 0.26 (Proctor 2008)
    f_surface <- fixed(2187.5); label("Human-to-mouse intestinal surface-area ratio (unitless)") # S1 Text 5.2 IntestineSurfaceCoefficient = 70/0.032 = 2187.5
    f_intestine <- fixed(0.7); label("Scale-up coefficient on intestinal transport (unitless)") # Section 2.2.1 / S2 Table Intestine coefficient = 0.7 (estimated)

    # ---- Renal elimination (S2 Table) ----
    lvmax_oct2 <- fixed(log(87339)); label("Vmax, renal-plasma-to-tubular-cell OCT2 uptake before scale-up (nmol/h)") # S2 Table 13.4 V = 87339 * Kidney coefficient
    lkm_oct2 <- fixed(log(1380)); label("Km, renal OCT2 uptake (nmol/mL)") # S2 Table 13.4 Km = 1380 (Kimura 2005)
    lvmax_mate1 <- fixed(log(3000)); label("Vmax, tubular-cell-to-lumen MATE1 secretion before scale-up (nmol/h)") # S2 Table 13.5 V = 3000 * Kidney coefficient
    lkm_mate1 <- fixed(log(230)); label("Km, renal MATE1 secretion (nmol/mL)") # S2 Table 13.5 Km = 230 (Chen 2010)
    f_kidney <- fixed(320); label("Scale-up coefficient on renal active transport (unitless)") # Section 2.2.1 / S2 Table Kidney coefficient = 320 (estimated)
    lq_urine <- fixed(log(70)); label("Tubular-lumen-to-urine flow clearance (mL/h)") # S2 Table 13.6 k1 = 70 mL/h

    # ---- Red blood cell exchange (S2 Table) ----
    lq_rbc_in <- fixed(log(84)); label("Venous-plasma-to-red-blood-cell clearance (mL/h)") # S2 Table 14.1 k1 = 84 mL/h
    lq_rbc_out <- fixed(log(96)); label("Red-blood-cell-to-venous-plasma clearance (mL/h)") # S2 Table 14.2 k1 = 96 mL/h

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
    v_rbc <- bw * fvol_rbc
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
    q_rbc_in <- exp(lq_rbc_in)
    q_rbc_out <- exp(lq_rbc_out)

    # Human intestinal transport = mouse value x intestine coefficient x
    # surface-area ratio (Section 4.5, reactions 03.2, 03.3, 03.4, 03.6, 03.7).
    f_gut_scale <- f_intestine * f_surface
    vmax_pmat <- exp(lvmax_pmat) * f_gut_scale
    vmax_oct1_gut <- exp(lvmax_oct1_gut) * f_gut_scale
    vmax_paracellular <- exp(lvmax_paracellular) * f_gut_scale
    ps_enterocyte <- exp(lps_enterocyte) * f_gut_scale
    ps_paracellular <- exp(lps_paracellular) * f_gut_scale
    km_pmat <- exp(lkm_pmat)
    km_oct1_gut <- exp(lkm_oct1_gut)
    km_paracellular <- exp(lkm_paracellular)
    # Human renal active transport = mouse value x kidney coefficient
    # (Section 4.5, reactions 13.4 and 13.5).
    vmax_oct2 <- exp(lvmax_oct2) * f_kidney
    vmax_mate1 <- exp(lvmax_mate1) * f_kidney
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
    c_rbc <- a_rbc * nmol_per_mg / v_rbc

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
    r141 <- q_rbc_in * c_venous
    r142 <- q_rbc_out * c_rbc

    # ---- Mass balance (mg/h) ----
    d/dt(depot) <- -r01 / nmol_per_mg
    d/dt(gut_lumen) <- (r01 - r02 - r032 - r034 - r036 - r037) / nmol_per_mg
    d/dt(a_enterocytes) <- (r032 + r036 - r033) / nmol_per_mg
    d/dt(a_gut_vascular) <- (r031 + r033 + r034 + r037 - r035) / nmol_per_mg
    d/dt(a_stomach) <- (r051 - r052) / nmol_per_mg
    d/dt(a_portal) <- (r035 + r04 + r052 - r062) / nmol_per_mg
    d/dt(a_liver) <- (r061 + r062 - r063) / nmol_per_mg
    d/dt(a_venous) <- (r063 + r082 + r092 + r102 + r112 + r122 + r132 + r142 - r071 - r141) / nmol_per_mg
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
    d/dt(a_rbc) <- (r141 - r142) / nmol_per_mg

    # ---- Outputs (nmol/mL), as plotted in Figs 3-8 ----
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
    Crbc <- c_rbc
    # 'Intestine' and 'kidney' in the paper are the volume-weighted means of
    # the intestinal wall (enterocytes + vascular) and of the three renal
    # sub-compartments (SBML mIntestineTotal, mKidneyTotal).
    Cintestine <- (a_enterocytes + a_gut_vascular) * nmol_per_mg / (v_enterocytes + v_gut_vascular)
    Ckidney <- (a_kidney_plasma + a_kidney_tissue + a_kidney_tubule) * nmol_per_mg /
      (v_kidney_plasma + v_kidney_tissue + v_kidney_tubule)
    # Venous plasma is the paper's 'plasma' (Table 4-7, Fig 3-5).
    Cc <- c_venous
    Cc ~ prop(propSd)
  })
}
