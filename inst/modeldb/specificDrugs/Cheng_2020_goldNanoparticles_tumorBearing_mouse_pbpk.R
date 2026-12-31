Cheng_2020_goldNanoparticles_tumorBearing_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse, tumor-bearing). PBPK (whole-body, permeability-limited,",
    "Berkeley Madonna) model of intravenous nanoparticle delivery to a",
    "subcutaneous solid tumor: the Cheng 2020 tumor-bearing framework with its",
    "published representative parameterisation for 31 nm PPAA-cetuximab gold",
    "nanoparticles (Karmani 2013, 8.17 mg/kg IV). Venous and arterial plasma plus",
    "lungs, liver, spleen, kidneys, brain, muscle, rest of body and tumor; each",
    "organ except the brain is split into capillary blood, interstitium and an",
    "endocytic/phagocytic (tumor-cell in the tumor) pool with a Hill function",
    "of time since dose for uptake and first-order release; the liver Kupffer",
    "cells phagocytose from capillary blood, the liver excretes into bile and",
    "the kidneys into urine. Non-tumor nanoparticle parameters are inherited",
    "from the Cheng 2020 healthy-mouse model; the tumor parameters are",
    "dataset-specific (Table S2 lists PT, PATC, Kmax,T and Kre,T for all 376",
    "datasets).",
    sep = " "
  )
  reference <- paste(
    "Cheng Y-H, He C, Riviere JE, Monteiro-Riviere NA, Lin Z (2020).",
    "Meta-analysis of nanoparticle delivery to tumors using a physiologically",
    "based pharmacokinetic modeling and simulation approach.",
    "ACS Nano 14(3):3075-3095. doi:10.1021/acsnano.9b08142.",
    "Model code and parameter values from the Supporting Information",
    "(nn9b08142_si_001.pdf, 'Berkeley Madonna example code for PBPK modeling in",
    "tumor-bearing mice (Karmani et al., 2013)', pp. 101-108; Table S2 row",
    "INM-13); simulated tumor profile from Supporting Information Excel file E3",
    "(nn9b08142_si_004.xlsx, sheet '31 nm AuNP (13)').",
    sep = " "
  )
  vignette <- "Cheng_2020_nanoparticle_tumor_delivery"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "venous"

  # `bile` is the cumulative amount excreted into bile; it is a bookkeeping
  # accumulator rather than a distribution compartment (same role as the
  # canonical `urine` state). Precedent: Kutumova_2024_albuminNanoparticles_mouse_pbpk.R.
  paper_specific_compartments <- c("bile")
  paper_specific_parameters <- c(
    "kres_50_muscle",
    "kres_max_muscle",
    "kres_n_muscle",
    "kres_rel_muscle",
    "pa_brain",
    "pa_muscle"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales cardiac output and the biliary and urinary clearances",
        "allometrically (BW^0.75) and every organ, plasma and tumor volume",
        "linearly (V = BW * VC). The published code fixes BW = 0.0345 kg",
        "(Cho 2009/2010) for the Karmani 2013 simulation; supply WT = 0.0345 to",
        "reproduce it."
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    venous = list(analyte = "gold nanoparticles", units = "mg", specimen = "plasma", verified = TRUE),
    arterial = list(analyte = "gold nanoparticles", units = "mg", specimen = "plasma", verified = TRUE),
    vp_lung = list(analyte = "gold nanoparticles", units = "mg", specimen = "plasma", verified = TRUE),
    is_lung = list(analyte = "gold nanoparticles", units = "mg", specimen = "tissue", verified = TRUE),
    int_lung = list(analyte = "gold nanoparticles", units = "mg", specimen = "endosome", verified = TRUE),
    vp_brain = list(analyte = "gold nanoparticles", units = "mg", specimen = "plasma", verified = TRUE),
    is_brain = list(analyte = "gold nanoparticles", units = "mg", specimen = "tissue", verified = TRUE),
    vp_muscle = list(analyte = "gold nanoparticles", units = "mg", specimen = "plasma", verified = TRUE),
    is_muscle = list(analyte = "gold nanoparticles", units = "mg", specimen = "tissue", verified = TRUE),
    int_muscle = list(analyte = "gold nanoparticles", units = "mg", specimen = "endosome", verified = TRUE),
    vp_other = list(analyte = "gold nanoparticles", units = "mg", specimen = "plasma", verified = TRUE),
    is_other = list(analyte = "gold nanoparticles", units = "mg", specimen = "tissue", verified = TRUE),
    int_other = list(analyte = "gold nanoparticles", units = "mg", specimen = "endosome", verified = TRUE),
    vp_kidney = list(analyte = "gold nanoparticles", units = "mg", specimen = "plasma", verified = TRUE),
    is_kidney = list(analyte = "gold nanoparticles", units = "mg", specimen = "tissue", verified = TRUE),
    int_kidney = list(analyte = "gold nanoparticles", units = "mg", specimen = "endosome", verified = TRUE),
    vp_spleen = list(analyte = "gold nanoparticles", units = "mg", specimen = "plasma", verified = TRUE),
    is_spleen = list(analyte = "gold nanoparticles", units = "mg", specimen = "tissue", verified = TRUE),
    int_spleen = list(analyte = "gold nanoparticles", units = "mg", specimen = "endosome", verified = TRUE),
    vp_liver = list(analyte = "gold nanoparticles", units = "mg", specimen = "plasma", verified = TRUE),
    is_liver = list(analyte = "gold nanoparticles", units = "mg", specimen = "tissue", verified = TRUE),
    int_liver = list(analyte = "gold nanoparticles", units = "mg", specimen = "endosome", verified = TRUE),
    vp_tumor = list(analyte = "gold nanoparticles", units = "mg", specimen = "plasma", verified = TRUE),
    is_tumor = list(analyte = "gold nanoparticles", units = "mg", specimen = "tissue", verified = TRUE),
    int_tumor = list(analyte = "gold nanoparticles", units = "mg", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "gold nanoparticles", units = "mg", specimen = "urine", verified = TRUE),
    bile = list(analyte = "gold nanoparticles", units = "mg", specimen = "bile", verified = TRUE)
  )

  population <- list(
    species = "mouse (tumor-bearing; representative study: nude mice with subcutaneous tumors)",
    n_studies = 200,
    disease_state = paste(
      "Mice bearing subcutaneous (and, in some source studies, orthotopic)",
      "solid tumors. The packaged parameter set is the representative Karmani",
      "2013 study: 31 nm PPAA-cetuximab gold nanoparticles, active (EGFR)",
      "targeting."
    ),
    dose_range = paste(
      "Single intravenous bolus (modelled as a 0.005 h infusion) of 8.17 mg/kg",
      "for the packaged Karmani 2013 parameterisation; the 376 analysed",
      "datasets span the doses listed in Supporting Information Table S1."
    ),
    notes = paste(
      "Framework calibrated by visual fitting and the Berkeley Madonna Curve",
      "Fitting Module, one tumor parameter set per dataset, to 376 tumor",
      "pharmacokinetic datasets from 200 studies in tumor-bearing mice published",
      "2005-2018 (main text Methods; Table S1). Only the Karmani 2013 dataset",
      "(NM ID INM-13) has its complete parameter set published (as the example",
      "code); for the other datasets Table S2 reports PT, PATC, Kmax,T and Kre,T",
      "but not QTC, VTC, BVT, t50,T or nT."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Physiology -- SI code '{Physiological parameters}' block (p. 101).
    # Literature values, not estimated, hence fixed().
    # ------------------------------------------------------------------
    qcc <- fixed(16.5) ; label("Cardiac output coefficient (L/h/kg^0.75)") # SI code QCC = 16.5 (Brown 1997)

    # Fractions of cardiac output (unitless). The lungs receive the whole
    # cardiac output (QLuC = 1 is printed but enters no equation); the rest of
    # body takes the remainder.
    qc_liver  <- fixed(0.02)  ; label("Fraction of cardiac output to liver (hepatic artery) (unitless)") # SI code QLC = 0.02 (Brown 1997 Table 23)
    qc_brain  <- fixed(0.033) ; label("Fraction of cardiac output to brain (unitless)")                 # SI code QBRC = 0.033 (Brown 1997 Table 23)
    qc_kidney <- fixed(0.091) ; label("Fraction of cardiac output to kidneys (unitless)")               # SI code QKC = 0.091 (Brown 1997 Table 23)
    qc_spleen <- fixed(0.011) ; label("Fraction of cardiac output to spleen (unitless)")                # SI code QSC = 0.011 (Lin 2008; Davies and Morris 1993)
    qc_muscle <- fixed(0.159) ; label("Fraction of cardiac output to muscle (unitless)")                # SI code QMC = 0.159 (Brown 1997 Tables 23 and 24)

    # Fractions of body weight (unitless)
    fvol_liver  <- fixed(0.055)  ; label("Liver volume as a fraction of body weight (unitless)")   # SI code VLC = 0.055 (Brown 1997 Table 21)
    fvol_brain  <- fixed(0.017)  ; label("Brain volume as a fraction of body weight (unitless)")   # SI code VBRC = 0.017 (Brown 1997 Table 21)
    fvol_kidney <- fixed(0.017)  ; label("Kidney volume as a fraction of body weight (unitless)")  # SI code VKC = 0.017 (Brown 1997 Table 21)
    fvol_spleen <- fixed(0.005)  ; label("Spleen volume as a fraction of body weight (unitless)")  # SI code VSC = 0.005 (Lin 2008; Davies and Morris 1993)
    fvol_lung   <- fixed(0.007)  ; label("Lung volume as a fraction of body weight (unitless)")    # SI code VLuC = 0.007 (Brown 1997 Table 21)
    fvol_plasma <- fixed(0.0355) ; label("Plasma volume as a fraction of body weight (unitless)")  # SI code VPlasmaC = 0.0355 (Davies and Morris 1993, haematocrit 0.41)
    fvol_muscle <- fixed(0.384)  ; label("Muscle volume as a fraction of body weight (unitless)")  # SI code VMC = 0.384 (Brown 1997 Table 21)

    # Capillary blood fractions of organ volume (unitless)
    fvasc_liver  <- fixed(0.31) ; label("Capillary blood fraction of liver volume (unitless)")         # SI code BVL = 0.31 (Brown 1997 Table 30)
    fvasc_brain  <- fixed(0.03) ; label("Capillary blood fraction of brain volume (unitless)")         # SI code BVBR = 0.03 (Brown 1997 Table 30)
    fvasc_kidney <- fixed(0.24) ; label("Capillary blood fraction of kidney volume (unitless)")        # SI code BVK = 0.24 (Brown 1997 Table 30)
    fvasc_spleen <- fixed(0.17) ; label("Capillary blood fraction of spleen volume (unitless)")        # SI code BVS = 0.17 (Brown 1997 Table 30)
    fvasc_lung   <- fixed(0.5)  ; label("Capillary blood fraction of lung volume (unitless)")          # SI code BVLu = 0.5 (Brown 1997 Table 30)
    fvasc_muscle <- fixed(0.04) ; label("Capillary blood fraction of muscle volume (unitless)")        # SI code BVM = 0.04 (Brown 1997 Table 30)
    fvasc_other  <- fixed(0.04) ; label("Capillary blood fraction of rest-of-body volume (unitless)")  # SI code BVR = 0.04 (Brown 1997 Table 30, assumed equal to muscle)

    # ------------------------------------------------------------------
    # Non-tumor nanoparticle parameters -- calibrated in the healthy-mouse
    # model (13 nm PEG-AuNP, Cho 2010) and carried unchanged into the
    # tumor-bearing model (main text Methods: 'Except for tumor-related
    # parameters, all physiological as well as NM-specific parameters for
    # other organs/tissues remained the same'), hence fixed() here.
    # ------------------------------------------------------------------
    # Tissue:plasma distribution coefficients P (unitless)
    kp_liver  <- fixed(0.08) ; label("Liver tissue:plasma distribution coefficient (unitless)")        # SI code PL = 0.08
    kp_brain  <- fixed(0.15) ; label("Brain tissue:plasma distribution coefficient (unitless)")        # SI code PBR = 0.15
    kp_kidney <- fixed(0.15) ; label("Kidney tissue:plasma distribution coefficient (unitless)")       # SI code PK = 0.15
    kp_spleen <- fixed(0.15) ; label("Spleen tissue:plasma distribution coefficient (unitless)")       # SI code PS = 0.15
    kp_lung   <- fixed(0.15) ; label("Lung tissue:plasma distribution coefficient (unitless)")         # SI code PLu = 0.15
    kp_muscle <- fixed(0.15) ; label("Muscle tissue:plasma distribution coefficient (unitless)")       # SI code PM = 0.15
    kp_other  <- fixed(0.15) ; label("Rest-of-body tissue:plasma distribution coefficient (unitless)") # SI code PR = 0.15

    # Membrane-limited permeability coefficients PAC (unitless); PA = PAC * Q
    pa_liver  <- fixed(0.001) ; label("Liver permeability coefficient (unitless)")        # SI code PALC = 0.001
    pa_brain  <- fixed(1e-06) ; label("Brain permeability coefficient (unitless)")        # SI code PABRC = 0.000001
    pa_kidney <- fixed(0.01)  ; label("Kidney permeability coefficient (unitless)")       # SI code PAKC = 0.01
    pa_spleen <- fixed(0.15)  ; label("Spleen permeability coefficient (unitless)")       # SI code PASC = 0.15
    pa_lung   <- fixed(0.001) ; label("Lung permeability coefficient (unitless)")         # SI code PALuC = 0.001
    pa_muscle <- fixed(5e-05) ; label("Muscle permeability coefficient (unitless)")       # SI code PAMC = 0.00005
    pa_other  <- fixed(5e-05) ; label("Rest-of-body permeability coefficient (unitless)") # SI code PARC = 0.00005

    # Endocytic/phagocytic uptake (Hill function of time since dose, main-text
    # Eq. 1) and first-order release, per organ
    kres_rel_liver <- fixed(0.0015) ; label("Liver phagocytic release rate constant (1/h)")      # SI code KLRESrelease = 0.0015
    kres_max_liver <- fixed(0.3)    ; label("Liver maximum phagocytic uptake rate constant (1/h)") # SI code KLRESmax = 0.3
    kres_50_liver  <- fixed(48)     ; label("Liver time to half-maximum uptake rate (h)")          # SI code KLRES50 = 48
    kres_n_liver   <- fixed(5)      ; label("Liver uptake Hill coefficient (unitless)")            # SI code KLRESn = 5

    kres_rel_spleen <- fixed(0.001) ; label("Spleen phagocytic release rate constant (1/h)")      # SI code KSRESrelease = 0.001
    kres_max_spleen <- fixed(5)     ; label("Spleen maximum phagocytic uptake rate constant (1/h)") # SI code KSRESmax = 5
    kres_50_spleen  <- fixed(36)    ; label("Spleen time to half-maximum uptake rate (h)")          # SI code KSRES50 = 36
    kres_n_spleen   <- fixed(5)     ; label("Spleen uptake Hill coefficient (unitless)")            # SI code KSRESn = 5

    kres_rel_kidney <- fixed(0.001) ; label("Kidney phagocytic release rate constant (1/h)")      # SI code KKRESrelease = 0.001
    kres_max_kidney <- fixed(0.12)  ; label("Kidney maximum phagocytic uptake rate constant (1/h)") # SI code KKRESmax = 0.12
    kres_50_kidney  <- fixed(48)    ; label("Kidney time to half-maximum uptake rate (h)")          # SI code KKRES50 = 48
    kres_n_kidney   <- fixed(5)     ; label("Kidney uptake Hill coefficient (unitless)")            # SI code KKRESn = 5

    kres_rel_lung <- fixed(0.003) ; label("Lung phagocytic release rate constant (1/h)")      # SI code KLuRESrelease = 0.003
    kres_max_lung <- fixed(0.085) ; label("Lung maximum phagocytic uptake rate constant (1/h)") # SI code KLuRESmax = 0.085
    kres_50_lung  <- fixed(48)    ; label("Lung time to half-maximum uptake rate (h)")          # SI code KLuRES50 = 48
    kres_n_lung   <- fixed(5)     ; label("Lung uptake Hill coefficient (unitless)")            # SI code KLuRESn = 5

    kres_rel_muscle <- fixed(0.005) ; label("Muscle phagocytic release rate constant (1/h)")      # SI code KMRESrelease = 0.005
    kres_max_muscle <- fixed(0.4)   ; label("Muscle maximum phagocytic uptake rate constant (1/h)") # SI code KMRESmax = 0.4
    kres_50_muscle  <- fixed(48)    ; label("Muscle time to half-maximum uptake rate (h)")          # SI code KMRES50 = 48
    kres_n_muscle   <- fixed(5)     ; label("Muscle uptake Hill coefficient (unitless)")            # SI code KMRESn = 5

    kres_rel_other <- fixed(0.005) ; label("Rest-of-body phagocytic release rate constant (1/h)")      # SI code KRRESrelease = 0.005
    kres_max_other <- fixed(0.4)   ; label("Rest-of-body maximum phagocytic uptake rate constant (1/h)") # SI code KRRESmax = 0.4
    kres_50_other  <- fixed(48)    ; label("Rest-of-body time to half-maximum uptake rate (h)")          # SI code KRRES50 = 48
    kres_n_other   <- fixed(5)     ; label("Rest-of-body uptake Hill coefficient (unitless)")            # SI code KRRESn = 5

    # Excretion clearances, scaled by BW^0.75 in the model
    kbile_c  <- fixed(3e-05) ; label("Biliary clearance coefficient (L/h/kg^0.75)") # SI code KbileC = 0.00003
    kurine_c <- fixed(3e-06) ; label("Urinary clearance coefficient (L/h/kg^0.75)") # SI code KurineC = 0.000003

    # ------------------------------------------------------------------
    # Tumor parameters -- Karmani 2013 dataset (NM ID INM-13). PT, PATC,
    # Kmax,T and Kre,T are also printed in Table S2 row INM-13 (0.065, 0.03,
    # 0.065, 0.0009), which agrees with the code. VTC was derived from the
    # source study's tumor weight (main text Methods), so it is fixed(); the
    # others were fitted.
    # ------------------------------------------------------------------
    qc_tumor <- 0.01         ; label("Fraction of cardiac output to tumor (unitless)")            # SI code QTC = 0.01 (fitted)
    fvol_tumor <- fixed(0.021) ; label("Tumor volume as a fraction of body weight (unitless)")      # SI code VTC = 0.021 (Sykes 2014; Wilhelm 2016)
    fvasc_tumor <- 0.01         ; label("Capillary blood fraction of tumor volume (unitless)")       # SI code BVT = 0.01 (fitted)
    kp_tumor <- 0.065        ; label("Tumor tissue:plasma distribution coefficient (unitless)")   # SI code PT = 0.065; Table S2 INM-13 PT = 0.065
    pa_tumor <- 0.03         ; label("Tumor permeability coefficient (unitless)")                 # SI code PATC = 0.03; Table S2 INM-13 PATC = 0.03
    kres_rel_tumor <- 0.0009 ; label("Tumor-cell release rate constant (1/h)")                    # SI code KTRESrelease = 0.0009; Table S2 INM-13 Kre,T = 0.0009
    kres_max_tumor <- 0.065  ; label("Tumor-cell maximum uptake rate constant (1/h)")             # SI code KTRESmax = 0.065; Table S2 INM-13 Kmax,T = 0.065
    kres_50_tumor  <- 4.2    ; label("Tumor-cell time to half-maximum uptake rate (h)")           # SI code KTRES50 = 4.2
    kres_n_tumor   <- 5      ; label("Tumor-cell uptake Hill coefficient (unitless)")             # SI code KTRESn = 5

    # ------------------------------------------------------------------
    # IV input -- SI code '; IV Dosing' (p. 103)
    # ------------------------------------------------------------------
    dur_iv <- fixed(0.005) ; label("Intravenous infusion duration (h)") # SI code Timeiv = 0.005 h ('approximately 15-20 seconds, on average 18 sec')
  })

  model({
    # ================================================================
    # Scaled physiology -- SI code '; Scaled parameters' (pp. 102-103)
    # ================================================================
    q_co     <- qcc * WT^0.75
    q_liver  <- q_co * qc_liver
    q_brain  <- q_co * qc_brain
    q_kidney <- q_co * qc_kidney
    q_spleen <- q_co * qc_spleen
    q_muscle <- q_co * qc_muscle
    q_tumor  <- q_co * qc_tumor
    q_other  <- q_co * (1 - (qc_liver + qc_spleen + qc_kidney + qc_brain + qc_muscle + qc_tumor))

    v_liver  <- WT * fvol_liver
    v_brain  <- WT * fvol_brain
    v_kidney <- WT * fvol_kidney
    v_spleen <- WT * fvol_spleen
    v_lung   <- WT * fvol_lung
    v_plasma <- WT * fvol_plasma
    v_muscle <- WT * fvol_muscle
    v_tumor  <- WT * fvol_tumor
    v_other  <- WT * (1 - (fvol_liver + fvol_spleen + fvol_kidney + fvol_lung + fvol_brain + fvol_muscle + fvol_plasma + fvol_tumor))

    vb_liver  <- v_liver * fvasc_liver
    vt_liver  <- v_liver - vb_liver
    vb_brain  <- v_brain * fvasc_brain
    vt_brain  <- v_brain - vb_brain
    vb_kidney <- v_kidney * fvasc_kidney
    vt_kidney <- v_kidney - vb_kidney
    vb_spleen <- v_spleen * fvasc_spleen
    vt_spleen <- v_spleen - vb_spleen
    vb_lung   <- v_lung * fvasc_lung
    vt_lung   <- v_lung - vb_lung
    vb_muscle <- v_muscle * fvasc_muscle
    vt_muscle <- v_muscle - vb_muscle
    vb_other  <- v_other * fvasc_other
    vt_other  <- v_other - vb_other
    vb_tumor  <- v_tumor * fvasc_tumor
    vt_tumor  <- v_tumor - vb_tumor

    # Permeability-surface area products (L/h). The lung uses the whole
    # cardiac output (PALu = PALuC * QC).
    pas_liver  <- pa_liver * q_liver
    pas_brain  <- pa_brain * q_brain
    pas_kidney <- pa_kidney * q_kidney
    pas_spleen <- pa_spleen * q_spleen
    pas_lung   <- pa_lung * q_co
    pas_muscle <- pa_muscle * q_muscle
    pas_other  <- pa_other * q_other
    pas_tumor  <- pa_tumor * q_tumor

    # Endocytic uptake rate constants (1/h), main-text Eq. 1. `t` is time
    # since the nanoparticle dose, so the dose must be given at t = 0.
    kup_liver  <- kres_max_liver * t^kres_n_liver / (kres_50_liver^kres_n_liver + t^kres_n_liver)
    kup_spleen <- kres_max_spleen * t^kres_n_spleen / (kres_50_spleen^kres_n_spleen + t^kres_n_spleen)
    kup_kidney <- kres_max_kidney * t^kres_n_kidney / (kres_50_kidney^kres_n_kidney + t^kres_n_kidney)
    kup_lung   <- kres_max_lung * t^kres_n_lung / (kres_50_lung^kres_n_lung + t^kres_n_lung)
    kup_muscle <- kres_max_muscle * t^kres_n_muscle / (kres_50_muscle^kres_n_muscle + t^kres_n_muscle)
    kup_other  <- kres_max_other * t^kres_n_other / (kres_50_other^kres_n_other + t^kres_n_other)
    kup_tumor  <- kres_max_tumor * t^kres_n_tumor / (kres_50_tumor^kres_n_tumor + t^kres_n_tumor)

    # Excretion clearances (L/h)
    cl_bile  <- kbile_c * WT^0.75
    cl_urine <- kurine_c * WT^0.75

    # ================================================================
    # Concentrations (mg/L, numerically ug/g for tissues)
    # ================================================================
    # Arterial plasma holds 20% and venous plasma 80% of the plasma volume.
    c_arterial <- arterial / (v_plasma * 0.2)
    c_venous   <- venous / (v_plasma * 0.8)

    cv_lung   <- vp_lung / vb_lung
    ct_lung   <- is_lung / vt_lung
    cv_brain  <- vp_brain / vb_brain
    ct_brain  <- is_brain / vt_brain
    cv_muscle <- vp_muscle / vb_muscle
    ct_muscle <- is_muscle / vt_muscle
    cv_other  <- vp_other / vb_other
    ct_other  <- is_other / vt_other
    cv_kidney <- vp_kidney / vb_kidney
    ct_kidney <- is_kidney / vt_kidney
    cv_spleen <- vp_spleen / vb_spleen
    ct_spleen <- is_spleen / vt_spleen
    cv_liver  <- vp_liver / vb_liver
    ct_liver  <- is_liver / vt_liver
    cv_tumor  <- vp_tumor / vb_tumor
    ct_tumor  <- is_tumor / vt_tumor

    r_urine <- cl_urine * cv_kidney
    r_bile  <- cl_bile * ct_liver

    # ================================================================
    # ODEs -- SI code compartment blocks (pp. 103-108); main-text Eqs. 2-4
    # ================================================================
    # Venous plasma: outflow of every parallel organ except the spleen,
    # which drains into the liver capillary blood. The IV dose enters here.
    d/dt(venous) <- q_liver * cv_liver + q_brain * cv_brain + q_kidney * cv_kidney +
      q_muscle * cv_muscle + q_other * cv_other + q_tumor * cv_tumor - q_co * c_venous
    # Arterial plasma: filled by the lungs, supplies every parallel organ.
    d/dt(arterial) <- q_co * cv_lung - q_co * c_arterial

    # Lungs (in series; receive the venous return)
    d/dt(vp_lung) <- q_co * (c_venous - cv_lung) - pas_lung * cv_lung + pas_lung * ct_lung / kp_lung
    d/dt(is_lung) <- pas_lung * cv_lung - pas_lung * ct_lung / kp_lung - kup_lung * is_lung +
      kres_rel_lung * int_lung
    d/dt(int_lung) <- kup_lung * is_lung - kres_rel_lung * int_lung

    # Brain (no phagocytic pool)
    d/dt(vp_brain) <- q_brain * (c_arterial - cv_brain) - pas_brain * cv_brain + pas_brain * ct_brain / kp_brain
    d/dt(is_brain) <- pas_brain * cv_brain - pas_brain * ct_brain / kp_brain

    # Muscle
    d/dt(vp_muscle) <- q_muscle * (c_arterial - cv_muscle) - pas_muscle * cv_muscle +
      pas_muscle * ct_muscle / kp_muscle
    d/dt(is_muscle) <- pas_muscle * cv_muscle - pas_muscle * ct_muscle / kp_muscle -
      kup_muscle * is_muscle + kres_rel_muscle * int_muscle
    d/dt(int_muscle) <- kup_muscle * is_muscle - kres_rel_muscle * int_muscle

    # Rest of body
    d/dt(vp_other) <- q_other * (c_arterial - cv_other) - pas_other * cv_other + pas_other * ct_other / kp_other
    d/dt(is_other) <- pas_other * cv_other - pas_other * ct_other / kp_other -
      kup_other * is_other + kres_rel_other * int_other
    d/dt(int_other) <- kup_other * is_other - kres_rel_other * int_other

    # Kidneys (urinary excretion from capillary blood)
    d/dt(vp_kidney) <- q_kidney * (c_arterial - cv_kidney) - pas_kidney * cv_kidney +
      pas_kidney * ct_kidney / kp_kidney - r_urine
    d/dt(is_kidney) <- pas_kidney * cv_kidney - pas_kidney * ct_kidney / kp_kidney -
      kup_kidney * is_kidney + kres_rel_kidney * int_kidney
    d/dt(int_kidney) <- kup_kidney * is_kidney - kres_rel_kidney * int_kidney

    # Spleen
    d/dt(vp_spleen) <- q_spleen * (c_arterial - cv_spleen) - pas_spleen * cv_spleen +
      pas_spleen * ct_spleen / kp_spleen
    d/dt(is_spleen) <- pas_spleen * cv_spleen - pas_spleen * ct_spleen / kp_spleen -
      kup_spleen * is_spleen + kres_rel_spleen * int_spleen
    d/dt(int_spleen) <- kup_spleen * is_spleen - kres_rel_spleen * int_spleen

    # Liver: receives the splenic outflow; Kupffer cells take up from
    # capillary blood; biliary excretion from the interstitium.
    d/dt(vp_liver) <- q_liver * (c_arterial - cv_liver) + q_spleen * cv_spleen - pas_liver * cv_liver +
      pas_liver * ct_liver / kp_liver - kup_liver * vp_liver + kres_rel_liver * int_liver
    d/dt(is_liver) <- pas_liver * cv_liver - pas_liver * ct_liver / kp_liver - r_bile
    d/dt(int_liver) <- kup_liver * vp_liver - kres_rel_liver * int_liver

    # Tumor: capillary blood, interstitium, tumor cells. The published code
    # writes the interstitial loss term as KTRESUP1*ATt with KTRESUP1 never
    # defined; KTRESUP (the tumor-cell gain term) is used here, which conserves
    # mass and reproduces the authors' simulated profile (vignette).
    d/dt(vp_tumor) <- q_tumor * (c_arterial - cv_tumor) - pas_tumor * cv_tumor + pas_tumor * ct_tumor / kp_tumor
    d/dt(is_tumor) <- pas_tumor * cv_tumor - pas_tumor * ct_tumor / kp_tumor -
      kup_tumor * is_tumor + kres_rel_tumor * int_tumor
    d/dt(int_tumor) <- kup_tumor * is_tumor - kres_rel_tumor * int_tumor

    # Cumulative excretion
    d/dt(urine) <- r_urine
    d/dt(bile) <- r_bile

    # IV dose given as a zero-order infusion over Timeiv; dose rows need
    # rate = -2 so the duration is taken from the model.
    dur(venous) <- dur_iv

    # ================================================================
    # Outputs
    # ================================================================
    # Venous plasma concentration CV (mg/L = ug/mL)
    Cc <- c_venous
    # Plasma concentration over both arterial and venous plasma (CPlasma)
    Cplasma <- (arterial + venous) / v_plasma

    # Tissue concentrations excluding capillary blood, (interstitium +
    # phagocytic pool) / tissue volume, the quantity the authors compared with
    # the measured organ data (CLungt, CLivert, CSpleent, CKidneyt; ug/g).
    Clung   <- (is_lung + int_lung) / vt_lung
    Cliver  <- (is_liver + int_liver) / vt_liver
    Cspleen <- (is_spleen + int_spleen) / vt_spleen
    Ckidney <- (is_kidney + int_kidney) / vt_kidney

    # Whole-organ concentrations including capillary blood (CLung, CLiver,
    # CSpleen, CKidney in the SI code; the liver and spleen AUCs of the
    # Table S3 sensitivity analysis integrate these).
    Clung_total   <- (vp_lung + is_lung + int_lung) / v_lung
    Cliver_total  <- (vp_liver + is_liver + int_liver) / v_liver
    Cspleen_total <- (vp_spleen + is_spleen + int_spleen) / v_spleen
    Ckidney_total <- (vp_kidney + is_kidney + int_kidney) / v_kidney

    # Tumor: tissue concentration (CTumort, ug/g) and delivery efficiency
    # (ATumort = interstitium + tumor cells) as percent of injected dose
    # (TumorpercID, %ID) and percent of injected dose per gram of tumor tissue
    # (Tumorperc, %ID/g). podo() is the amount of the most recent dose, i.e.
    # DOSEiv for the single-dose design the time-since-dose uptake requires.
    Ctumor <- (is_tumor + int_tumor) / vt_tumor
    tumor_pct_dose <- 100 * (is_tumor + int_tumor) / podo(venous)
    tumor_pct_dose_g <- tumor_pct_dose / vt_tumor / 1000

    # Total nanoparticle mass in the body plus excreta, for the mass-balance
    # check (equals the administered dose once the infusion ends).
    amt_total <- venous + arterial + vp_lung + is_lung + int_lung + vp_brain + is_brain +
      vp_muscle + is_muscle + int_muscle + vp_other + is_other + int_other +
      vp_kidney + is_kidney + int_kidney + vp_spleen + is_spleen + int_spleen +
      vp_liver + is_liver + int_liver + vp_tumor + is_tumor + int_tumor + urine + bile
  })
}
