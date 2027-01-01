Zhang_2019_rgdGoldNanorod_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c nude, H1299 xenograft, 0.02 kg).",
    "PBPK (whole-body, membrane-limited, Berkeley Madonna 8.3.18) model for the",
    "biodistribution of a single intravenous dose of rod-shaped gold",
    "nanoparticle theranostic probes (RGD-125I-Pt-AuNRs: ~22 x 56 nm, aspect",
    "ratio ~2.5, polydopamine-coated, PEGylated, c(RGDyC)-conjugated,",
    "cisplatin-loaded, iodine-125 labelled gold nanorods) in tumour-bearing mice.",
    "Eight compartments: venous and arterial blood plus lung, liver, spleen,",
    "kidneys, tumour and rest of body. Each organ carries a vascular space,",
    "a tissue space and a phagocytic-cell (PC) pool; transfer from vascular",
    "space to tissue is permeability limited, and PC uptake is a",
    "time-dependent Hill function of time after dose with first-order release.",
    "The structure follows the authors' published Berkeley Madonna code",
    "(Supplementary 3), which differs from the simplified printed Equations",
    "6-8: outside the liver the PC uptake term is computed from the vascular",
    "amount but subtracted from the tissue amount, and the tumour vascular",
    "space carries an urinary-loss term that is not added to the urine.",
    "Both are reproduced as coded. The authors report no between-subject",
    "variability and no residual error model, so the model is for",
    "typical-value simulation only. Amounts are in percent of injected dose",
    "and concentrations in %ID/mL. The spherical sibling is",
    "Zhang_2019_rgdGoldNanosphere_mouse_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Zhang L, Su H, Wang H, Li Q, Li X, Zhou C, Xu J, Chai Y, Liang X,",
    "Xiong L, Zhang C (2019). Tumor Chemo-Radiotherapy with Rod-Shaped and",
    "Spherical Gold Nano Probes: Shape and Active Targeting Both Matter.",
    "Theranostics 9(7):1893-1908. doi:10.7150/thno.30523.",
    "Parameter values and model structure are taken from the authors'",
    "Berkeley Madonna code for RGD-125I-Pt-AuNRs (Supplementary 3,",
    "http://www.thno.org/v09p1893s3.pdf) and cross-checked against",
    "Supplementary Table S5.",
    sep = " "
  )
  vignette <- "Zhang_2019_goldNanoprobes"
  units <- list(time = "h", dosing = "%ID", concentration = "%ID/mL")
  dosing <- "venous"

  paper_specific_parameters <- c("bv_tumor", "bv_other")

  compartmentData <- list(
    venous = list(
      analyte = "125I-labelled gold nanoparticles",
      units = "%ID",
      specimen = "whole blood",
      verified = TRUE
    ),
    arterial = list(
      analyte = "125I-labelled gold nanoparticles",
      units = "%ID",
      specimen = "whole blood",
      verified = TRUE
    ),
    vp_lung = list(
      analyte = "125I-labelled gold nanoparticles",
      units = "%ID",
      specimen = "whole blood",
      verified = TRUE
    ),
    is_lung = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    int_lung = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    vp_liver = list(
      analyte = "125I-labelled gold nanoparticles",
      units = "%ID",
      specimen = "whole blood",
      verified = TRUE
    ),
    a_bile = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "bile", verified = TRUE),
    is_liver = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    int_liver = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    vp_spleen = list(
      analyte = "125I-labelled gold nanoparticles",
      units = "%ID",
      specimen = "whole blood",
      verified = TRUE
    ),
    is_spleen = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    int_spleen = list(
      analyte = "125I-labelled gold nanoparticles",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    vp_kidney = list(
      analyte = "125I-labelled gold nanoparticles",
      units = "%ID",
      specimen = "whole blood",
      verified = TRUE
    ),
    a_urine = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "urine", verified = TRUE),
    is_kidney = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    int_kidney = list(
      analyte = "125I-labelled gold nanoparticles",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    vp_tumor = list(
      analyte = "125I-labelled gold nanoparticles",
      units = "%ID",
      specimen = "whole blood",
      verified = TRUE
    ),
    is_tumor = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    int_tumor = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    vp_other = list(
      analyte = "125I-labelled gold nanoparticles",
      units = "%ID",
      specimen = "whole blood",
      verified = TRUE
    ),
    is_other = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    int_other = list(analyte = "125I-labelled gold nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales cardiac output allometrically (QC = QCC * BW^0.75) and every",
        "organ volume linearly (V = VC * BW). The authors' code fixes",
        "BW = 0.02 kg, matching the 20 g nude mice of the Experimental",
        "section. Tissue density is taken as 1 g/mL so that volume fractions",
        "of body weight give volumes in mL."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "mouse (BALB/c nude, H1299 human lung cancer xenograft)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "about 0.02 kg",
    disease_state = paste(
      "Subcutaneous H1299 (alphavbeta3-integrin positive human non-small-cell",
      "lung cancer) xenograft in the right flank, about 5 mm at 2-3 weeks",
      "after inoculation."
    ),
    dose_range = paste(
      "Single intravenous injection of RGD-125I-Pt-AuNRs, 300 uCi in 0.15 mL",
      "(biodistribution); modelled as 100 % of injected dose into venous blood."
    ),
    regions = "China (Shanghai Jiao Tong University)",
    notes = paste(
      "Biodistribution in heart, lung, kidney, spleen, liver, intestine,",
      "stomach, muscle, blood and tumour at 1, 3, 6, 12, 17 and 24 h after",
      "injection, three mice per group per time point, measured by well-type",
      "scintillation counting as %ID/g (Experimental section and Figure S4).",
      "The PBPK parameters were obtained by curve fitting in Berkeley Madonna",
      "(no likelihood, no variance components); the paper reports an overall",
      "R2 of 0.92 (Figure S9)."
    )
  )

  ini({
    # ==================================================================
    # Physiology -- Supplementary 3 (Madonna code); not estimated
    # ==================================================================
    qcc <- fixed(16.5) ; label("Cardiac output constant QCC (L/h/kg^0.75)")  # Supp 3, QCC = 16.5 (Brown 1997)

    qc_liver  <- fixed(0.161)   ; label("Fraction of cardiac output to liver (unitless)")   # Supp 3, QLC = 0.161
    qc_kidney <- fixed(0.091)   ; label("Fraction of cardiac output to kidneys (unitless)") # Supp 3, QKC = 0.091
    qc_spleen <- fixed(0.01125) ; label("Fraction of cardiac output to spleen (unitless)")  # Supp 3, QSC = 0.01125
    qc_tumor  <- fixed(0.0225)  ; label("Fraction of cardiac output to tumour (unitless)")  # Supp 3, QTC = 0.0225

    fvol_lung   <- fixed(0.007)  ; label("Lung volume as a fraction of body weight (unitless)")    # Supp 3, VLuC = 0.007
    fvol_liver  <- fixed(0.0549) ; label("Liver volume as a fraction of body weight (unitless)")   # Supp 3, VLC = 0.0549
    fvol_spleen <- fixed(0.005)  ; label("Spleen volume as a fraction of body weight (unitless)")  # Supp 3, VSC = 0.005
    fvol_kidney <- fixed(0.0167) ; label("Kidney volume as a fraction of body weight (unitless)")  # Supp 3, VKC = 0.0167
    fvol_tumor  <- fixed(0.015)  ; label("Tumour volume as a fraction of body weight (unitless)")  # Supp 3, VTC = 0.015
    fvol_blood  <- fixed(0.085)  ; label("Blood volume as a fraction of body weight (unitless)")   # Supp 3, VBloodC = 0.085
    f_arterial <- fixed(0.2)   ; label("Arterial fraction of total blood volume (unitless)")    # Supp 3, VA = 0.2*VBloodC*BW (VV = 0.8*VBloodC*BW)

    # Vascular (VES) fraction of each organ volume. The code's tissue
    # fractions (VLuT = 0.5, VLT = 0.69, VST = 0.83, VKT = 0.76, VTT = 0.93,
    # VBoT = 0.96) are exactly 1 minus these in every organ.
    fvasc_lung   <- fixed(0.5)  ; label("Vascular fraction of lung volume (unitless)")          # Supp 3, VLuVES = 0.5*VLu
    fvasc_liver  <- fixed(0.31) ; label("Vascular fraction of liver volume (unitless)")         # Supp 3, VLVES = 0.31*VL
    fvasc_spleen <- fixed(0.17) ; label("Vascular fraction of spleen volume (unitless)")        # Supp 3, VSVES = 0.17*VS
    fvasc_kidney <- fixed(0.24) ; label("Vascular fraction of kidney volume (unitless)")        # Supp 3, VKVES = 0.24*VK
    bv_tumor  <- fixed(0.07) ; label("Vascular fraction of tumour volume (unitless)")        # Supp 3, VTVES = 0.07*VT
    bv_other  <- fixed(0.04) ; label("Vascular fraction of rest-of-body volume (unitless)")  # Supp 3, VBoVES = 0.04*VBo

    # ==================================================================
    # Nanoparticle-specific parameters -- Supplementary 3 and Table S5
    # (RGD-125IPt-AuNRs column). Obtained by curve fitting; no uncertainty
    # is reported, so every value is entered as fixed().
    # ==================================================================
    lkp_lung   <- fixed(log(0.15)) ; label("Lung distribution coefficient P (unitless)")          # Supp 3, PLu = 0.15; Table S5
    lkp_liver  <- fixed(log(0.50)) ; label("Liver distribution coefficient P (unitless)")         # Supp 3, PL = 0.50; Table S5
    lkp_spleen <- fixed(log(0.30)) ; label("Spleen distribution coefficient P (unitless)")        # Supp 3, PS = 0.30; Table S5
    lkp_kidney <- fixed(log(0.01)) ; label("Kidney distribution coefficient P (unitless)")        # Supp 3, PK = 0.01; Table S5
    lkp_tumor  <- fixed(log(0.25)) ; label("Tumour distribution coefficient P (unitless)")        # Supp 3, PT = 0.25; Table S5
    lkp_other  <- fixed(log(0.15)) ; label("Rest-of-body distribution coefficient P (unitless)")  # Supp 3, PBo = 0.15; Table S5

    # Permeability-surface area product = PAC * organ blood flow.
    pa_lung   <- fixed(0.001)   ; label("Lung diffusion limitation coefficient PAC (unitless)")          # Supp 3, PALuC = 0.001; Table S5
    pa_liver  <- fixed(0.001)   ; label("Liver diffusion limitation coefficient PAC (unitless)")         # Supp 3, PALC = 0.001; Table S5
    pa_spleen <- fixed(0.001)   ; label("Spleen diffusion limitation coefficient PAC (unitless)")        # Supp 3, PASC = 0.001; Table S5
    pa_kidney <- fixed(0.0001)  ; label("Kidney diffusion limitation coefficient PAC (unitless)")        # Supp 3, PAKC = 0.0001; Table S5
    pa_tumor  <- fixed(0.001)   ; label("Tumour diffusion limitation coefficient PAC (unitless)")        # Supp 3, PATC = 0.001; Table S5
    pa_other  <- fixed(0.00001) ; label("Rest-of-body diffusion limitation coefficient PAC (unitless)")  # Supp 3, PABoC = 0.00001; Table S5

    # Phagocytic-cell uptake, Hill function of time (Equation 9):
    # kup = kres_max * t^n / (kres_50^n + t^n). kres_50 and kres_n appear
    # only in the code; Table S5 lists kres_max and the release constant.
    kres_max_lung <- fixed(0.075) ; label("Lung maximum PC uptake rate constant Kupmax (1/h)")      # Supp 3, KupLumax = 0.075; Table S5
    kres_50_lung  <- fixed(24)    ; label("Lung time to half-maximum PC uptake (h)")                # Supp 3, KupLu50 = 24
    kres_n_lung   <- fixed(5)     ; label("Lung PC uptake Hill coefficient (unitless)")             # Supp 3, KupLun = 5
    kres_rel_lung <- fixed(0.003) ; label("Lung PC release rate constant Kout (1/h)")               # Supp 3, KoutLu = 0.003; Table S5

    kres_max_liver <- fixed(30)    ; label("Liver maximum PC uptake rate constant Kupmax (1/h)")    # Supp 3, KupLmax = 30; Table S5
    kres_50_liver  <- fixed(48)    ; label("Liver time to half-maximum PC uptake (h)")              # Supp 3, KupL50 = 48
    kres_n_liver   <- fixed(5)     ; label("Liver PC uptake Hill coefficient (unitless)")           # Supp 3, KupLn = 5
    kres_rel_liver <- fixed(0.001) ; label("Liver PC release rate constant Kout (1/h)")             # Supp 3, KoutL = 0.001; Table S5

    kres_max_spleen <- fixed(60)    ; label("Spleen maximum PC uptake rate constant Kupmax (1/h)")  # Supp 3, KupSmax = 60; Table S5
    kres_50_spleen  <- fixed(48)    ; label("Spleen time to half-maximum PC uptake (h)")            # Supp 3, KupS50 = 48
    kres_n_spleen   <- fixed(5)     ; label("Spleen PC uptake Hill coefficient (unitless)")         # Supp 3, KupSn = 5
    kres_rel_spleen <- fixed(0.001) ; label("Spleen PC release rate constant Kout (1/h)")           # Supp 3, KoutS = 0.001; Table S5

    kres_max_kidney <- fixed(0.005)  ; label("Kidney maximum PC uptake rate constant Kupmax (1/h)") # Supp 3, KupKmax = 0.005; Table S5
    kres_50_kidney  <- fixed(48)     ; label("Kidney time to half-maximum PC uptake (h)")           # Supp 3, KupK50 = 48
    kres_n_kidney   <- fixed(5)      ; label("Kidney PC uptake Hill coefficient (unitless)")        # Supp 3, KupKn = 5
    kres_rel_kidney <- fixed(0.0004) ; label("Kidney PC release rate constant Kout (1/h)")          # Supp 3, KoutK = 0.0004; Table S5

    kres_max_tumor <- fixed(20)    ; label("Tumour maximum PC uptake rate constant Kupmax (1/h)")   # Supp 3, KupTmax = 20; Table S5
    kres_50_tumor  <- fixed(36)    ; label("Tumour time to half-maximum PC uptake (h)")             # Supp 3, KupT50 = 36
    kres_n_tumor   <- fixed(5)     ; label("Tumour PC uptake Hill coefficient (unitless)")          # Supp 3, KupTn = 5
    kres_rel_tumor <- fixed(0.001) ; label("Tumour PC release rate constant Kout (1/h)")            # Supp 3, KoutT = 0.001; Table S5

    kres_max_other <- fixed(0.2)    ; label("Rest-of-body maximum PC uptake rate constant Kupmax (1/h)")  # Supp 3, KupBomax = 0.2; Table S5
    kres_50_other  <- fixed(24)     ; label("Rest-of-body time to half-maximum PC uptake (h)")            # Supp 3, KupBo50 = 24
    kres_n_other   <- fixed(5)      ; label("Rest-of-body PC uptake Hill coefficient (unitless)")         # Supp 3, KupBon = 5
    kres_rel_other <- fixed(0.0001) ; label("Rest-of-body PC release rate constant Kout (1/h)")           # Supp 3, KoutBo = 0.0001; Table S5

    # Excretion clearances from the kidney and liver vascular spaces.
    lcl_renal <- fixed(log(0.00003)) ; label("Urinary excretion clearance Kurine (L/h)")  # Supp 3, Kurine = 0.00003
    lcl_bile  <- fixed(log(0.00003)) ; label("Biliary excretion clearance Kbile (L/h)")   # Supp 3, Kbile = 0.00003
  })

  model({
    kp_lung <- exp(lkp_lung)
    kp_liver <- exp(lkp_liver)
    kp_spleen <- exp(lkp_spleen)
    kp_kidney <- exp(lkp_kidney)
    kp_tumor <- exp(lkp_tumor)
    kp_other <- exp(lkp_other)

    # ================================================================
    # 1. Physiology (mL and mL/h; the code works in L and L/h with a dose
    #    of 0.1, which gives the same %ID/mL concentrations)
    # ================================================================
    q_co     <- 1000 * qcc * WT^0.75
    q_lung   <- q_co
    q_liver  <- qc_liver * q_co
    q_spleen <- qc_spleen * q_co
    q_kidney <- qc_kidney * q_co
    q_tumor  <- qc_tumor * q_co
    # Supp 3, QBoC = 1 - (QLC + QSC + QKC + QTC)
    q_other  <- (1 - (qc_liver + qc_spleen + qc_kidney + qc_tumor)) * q_co

    # Supp 3, VBoC = 1 - (VLC + VKC + VSC + VTC + VBloodC); the lung volume
    # is not subtracted in the code and is not subtracted here.
    vc_other <- 1 - (fvol_liver + fvol_kidney + fvol_spleen + fvol_tumor + fvol_blood)

    v_venous   <- 1000 * (1 - f_arterial) * fvol_blood * WT
    v_arterial <- 1000 * f_arterial * fvol_blood * WT
    v_lung   <- 1000 * fvol_lung * WT
    v_liver  <- 1000 * fvol_liver * WT
    v_spleen <- 1000 * fvol_spleen * WT
    v_kidney <- 1000 * fvol_kidney * WT
    v_tumor  <- 1000 * fvol_tumor * WT
    v_other  <- 1000 * vc_other * WT

    vb_lung   <- fvasc_lung * v_lung
    vb_liver  <- fvasc_liver * v_liver
    vb_spleen <- fvasc_spleen * v_spleen
    vb_kidney <- fvasc_kidney * v_kidney
    vb_tumor  <- bv_tumor * v_tumor
    vb_other  <- bv_other * v_other

    vt_lung   <- (1 - fvasc_lung) * v_lung
    vt_liver  <- (1 - fvasc_liver) * v_liver
    vt_spleen <- (1 - fvasc_spleen) * v_spleen
    vt_kidney <- (1 - fvasc_kidney) * v_kidney
    vt_tumor  <- (1 - bv_tumor) * v_tumor
    vt_other  <- (1 - bv_other) * v_other

    # Permeability coefficient-surface area cross-products (mL/h)
    ps_lung   <- pa_lung * q_lung
    ps_liver  <- pa_liver * q_liver
    ps_spleen <- pa_spleen * q_spleen
    ps_kidney <- pa_kidney * q_kidney
    ps_tumor  <- pa_tumor * q_tumor
    ps_other  <- pa_other * q_other

    clr_urine <- 1000 * exp(lcl_renal)
    clr_bile  <- 1000 * exp(lcl_bile)

    # ================================================================
    # 2. Time-dependent phagocytic-cell uptake (Equation 9). Time is
    #    measured from the single intravenous dose at t = 0.
    # ================================================================
    kup_lung   <- kres_max_lung * t^kres_n_lung / (kres_50_lung^kres_n_lung + t^kres_n_lung)
    kup_liver  <- kres_max_liver * t^kres_n_liver / (kres_50_liver^kres_n_liver + t^kres_n_liver)
    kup_spleen <- kres_max_spleen * t^kres_n_spleen / (kres_50_spleen^kres_n_spleen + t^kres_n_spleen)
    kup_kidney <- kres_max_kidney * t^kres_n_kidney / (kres_50_kidney^kres_n_kidney + t^kres_n_kidney)
    kup_tumor  <- kres_max_tumor * t^kres_n_tumor / (kres_50_tumor^kres_n_tumor + t^kres_n_tumor)
    kup_other  <- kres_max_other * t^kres_n_other / (kres_50_other^kres_n_other + t^kres_n_other)

    # ================================================================
    # 3. Concentrations
    # ================================================================
    c_venous   <- venous / v_venous
    c_arterial <- arterial / v_arterial
    cv_lung   <- vp_lung / vb_lung
    cv_liver  <- vp_liver / vb_liver
    cv_spleen <- vp_spleen / vb_spleen
    cv_kidney <- vp_kidney / vb_kidney
    cv_tumor  <- vp_tumor / vb_tumor
    cv_other  <- vp_other / vb_other
    ct_lung   <- is_lung / vt_lung
    ct_liver  <- is_liver / vt_liver
    ct_spleen <- is_spleen / vt_spleen
    ct_kidney <- is_kidney / vt_kidney
    ct_tumor  <- is_tumor / vt_tumor
    ct_other  <- is_other / vt_other

    # ================================================================
    # 4. ODE system -- term by term from Supplementary 3
    # ================================================================
    # Venous blood: the spleen drains through the liver, so the liver
    # outflow carries QL + QS (code: QL*CVL + QS*CVL).
    d/dt(venous) <- (q_liver + q_spleen) * cv_liver + q_kidney * cv_kidney +
      q_tumor * cv_tumor + q_other * cv_other - q_co * c_venous
    d/dt(arterial) <- q_co * (cv_lung - c_arterial)

    # Lung. Outside the liver, the code computes PC uptake from the VASCULAR
    # amount (Kup * AVES) but debits it from the TISSUE amount, and the PC
    # release returns to the tissue. Reproduced as coded.
    d/dt(vp_lung) <- q_lung * (c_venous - cv_lung) - ps_lung * cv_lung + ps_lung * ct_lung / kp_lung
    d/dt(is_lung) <- ps_lung * cv_lung - ps_lung * ct_lung / kp_lung +
      kres_rel_lung * int_lung - kup_lung * vp_lung
    d/dt(int_lung) <- kup_lung * vp_lung - kres_rel_lung * int_lung

    # Liver: arterial plus splenic (portal) inflow; PC uptake from and
    # release to the vascular space; biliary excretion from the vascular
    # space.
    d/dt(vp_liver) <- q_liver * c_arterial + q_spleen * cv_spleen -
      (q_liver + q_spleen) * cv_liver - ps_liver * cv_liver +
      ps_liver * ct_liver / kp_liver + kres_rel_liver * int_liver -
      kup_liver * vp_liver - clr_bile * cv_liver
    d/dt(a_bile) <- clr_bile * cv_liver
    d/dt(is_liver) <- ps_liver * cv_liver - ps_liver * ct_liver / kp_liver
    d/dt(int_liver) <- kup_liver * vp_liver - kres_rel_liver * int_liver

    # Spleen
    d/dt(vp_spleen) <- q_spleen * (c_arterial - cv_spleen) - ps_spleen * cv_spleen +
      ps_spleen * ct_spleen / kp_spleen
    d/dt(is_spleen) <- ps_spleen * cv_spleen - ps_spleen * ct_spleen / kp_spleen +
      kres_rel_spleen * int_spleen - kup_spleen * vp_spleen
    d/dt(int_spleen) <- kup_spleen * vp_spleen - kres_rel_spleen * int_spleen

    # Kidneys, with urinary excretion from the vascular space
    d/dt(vp_kidney) <- q_kidney * (c_arterial - cv_kidney) - ps_kidney * cv_kidney +
      ps_kidney * ct_kidney / kp_kidney - clr_urine * cv_kidney
    d/dt(a_urine) <- clr_urine * cv_kidney
    d/dt(is_kidney) <- ps_kidney * cv_kidney - ps_kidney * ct_kidney / kp_kidney +
      kres_rel_kidney * int_kidney - kup_kidney * vp_kidney
    d/dt(int_kidney) <- kup_kidney * vp_kidney - kres_rel_kidney * int_kidney

    # Tumour. The code's tumour vascular equation carries a
    # `- Kurine*CVT` loss that is not credited to any compartment.
    d/dt(vp_tumor) <- q_tumor * (c_arterial - cv_tumor) - ps_tumor * cv_tumor +
      ps_tumor * ct_tumor / kp_tumor - clr_urine * cv_tumor
    d/dt(is_tumor) <- ps_tumor * cv_tumor - ps_tumor * ct_tumor / kp_tumor +
      kres_rel_tumor * int_tumor - kup_tumor * vp_tumor
    d/dt(int_tumor) <- kup_tumor * vp_tumor - kres_rel_tumor * int_tumor

    # Rest of body
    d/dt(vp_other) <- q_other * (c_arterial - cv_other) - ps_other * cv_other +
      ps_other * ct_other / kp_other
    d/dt(is_other) <- ps_other * cv_other - ps_other * ct_other / kp_other +
      kres_rel_other * int_other - kup_other * vp_other
    d/dt(int_other) <- kup_other * vp_other - kres_rel_other * int_other

    # ================================================================
    # 5. Outputs (%ID/mL; the paper plots them as %ID/g)
    # ================================================================
    Cc      <- c_venous
    Clung   <- (vp_lung + is_lung + int_lung) / v_lung
    Cliver  <- (vp_liver + is_liver + int_liver) / v_liver
    Cspleen <- (vp_spleen + is_spleen + int_spleen) / v_spleen
    Ckidney <- (vp_kidney + is_kidney + int_kidney) / v_kidney
    Ctumor  <- (vp_tumor + is_tumor + int_tumor) / v_tumor
    Cother  <- (vp_other + is_other + int_other) / v_other
  })
}
