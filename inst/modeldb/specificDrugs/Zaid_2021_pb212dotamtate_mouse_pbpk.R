Zaid_2021_pb212dotamtate_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse). PBPK (whole-body, SAAM II / SimBiology). Whole-body",
    "physiologically based pharmacokinetic model of the in vivo alpha-particle",
    "generator [212Pb]Pb-DOTAMTATE, a somatostatin analogue targeting sst2, and",
    "of its radioactive decay products in athymic nude mice bearing AR42J",
    "neuroendocrine tumour xenografts. 308 ODE states, amounts in nmol and time",
    "in min. The labelled system carries 212Pb-peptide, 212Bi-peptide (from",
    "beta decay of 212Pb to the 212Bi ground state), free 212Bi (released when",
    "212Pb decays to an excited 212Bi state, dissociation fraction 0.16),",
    "free 212Bi bound to high-molecular-weight plasma proteins and to red",
    "blood cells, and free 208Tl (from the alpha branch of 212Bi); a second,",
    "unlabelled-peptide system competes for the same sst2 sites and is fed by",
    "the decays that strip the radionuclide from the peptide. Seven",
    "sst2-expressing tissues (tumour, liver, spleen, pancreas, GI tract,",
    "adrenal, lung) carry vascular, interstitial, receptor-bound, early-",
    "endosomal and sorting compartments; the kidneys bind the peptide from",
    "their vascular space (glomerular podocytes) and add a proximal tubule,",
    "a non-specific tubular uptake compartment and urinary excretion; six",
    "sst2-negative tissues (muscle, skin, heart, bone, fat, remainder) carry",
    "vascular, interstitial and a free-212Bi cellular compartment; the brain",
    "is vascular-only. Spleen, pancreas and GI tract drain into the liver.",
    "Six sst2 densities, tumour perfusion, the sorting rate and the pancreas",
    "and kidney release rates were fitted to %ID/g biodistribution data; no",
    "interindividual or residual variability was estimated. The blood pools",
    "and the unlabelled system are not written out in the source and are",
    "reconstructed by flow balance and by the cited two-system framework.",
    sep = " "
  )
  reference <- paste(
    "Zaid NRR, Kletting P, Winter G, Prasad V, Beer AJ, Glatting G.",
    "A Physiologically Based Pharmacokinetic Model for In Vivo Alpha Particle",
    "Generators Targeting Neuroendocrine Tumors in Mice. Pharmaceutics.",
    "2021;13(12):2132. doi:10.3390/pharmaceutics13122132. Model equations",
    "(Eqs 1-64) and parameters (Table S1) are in Supplement A. Remainder-of-body",
    "flow and red-cell volume definitions follow the same authors' 212Bi rat",
    "PBPK (Zaid NRR et al. Cancer Biother Radiopharm 2021,",
    "doi:10.1089/cbr.2021.0028, Table A1); the two-system labelled/unlabelled",
    "structure follows Kletting P et al.",
    "J Nucl Med 2016;57(4):503-8, doi:10.2967/jnumed.115.164699.",
    sep = " "
  )
  vignette <- "Zaid_2021_pb212dotamtate_mouse_pbpk"
  units <- list(time = "min", dosing = "nmol", concentration = "nmol/g")
  # The intravenous dose enters the venous serum pool, as in the source
  # (Methods 2.3). Give the radiolabelled [212Pb]Pb-DOTAMTATE amount to
  # pb_ven and the co-injected unlabelled peptide to cold_ven; the
  # non-generator comparator [212Bi]Bi-DOTAMTATE is dosed to bis_ven.
  dosing <- c("pb_ven", "cold_ven", "bis_ven")

  paper_specific_compartment_pattern <- "^(pb|bis|bi|bihwpp|birbc|tl|cold)_"

  population <- list(
    species = "mouse (athymic nude, AR42J rat pancreatic tumour xenograft)",
    n_subjects = NA,
    n_studies = 1,
    disease_state = "AR42J (sst2-expressing) subcutaneous xenograft, 300 uL tumour volume assumed in the model.",
    dose_range = "0.0013 nmol [212Pb]Pb-DOTAMTATE (185 kBq, 5 uCi at 2.4 uCi/ng) intravenous bolus for the fitted study; 0.017e-3 to 0.079 nmol simulated for dosimetry.",
    regions = "Fitted to the published biodistribution of Stallons et al. (Mol Cancer Ther 2019), United States.",
    notes = paste(
      "A standard 30 g mouse; every physiological volume and flow is a",
      "literature value scaled to body weight (Table S1). The fitted data are",
      "the non-decay-corrected %ID/g in kidneys, liver, spleen, pancreas,",
      "tumour and lung at 1, 4 and 24 h (Table S2), one mean per time point.",
      "The number of animals per time point is not reported in the source.",
      sep = " "
    )
  )

  # Every state is an amount in nmol. The specimen follows the
  # sub-compartment: vascular and blood-pool states are serum (or the
  # red-cell fraction for red-cell-bound 212Bi), early-endosomal and sorting
  # states are endosomes, urinary excretion is urine, and everything else is
  # tissue (tumour for the tumour).
  paper_specific_parameters <- c(
    "sf_volume_red_cell",
    "k_recycling_endosome",
    "lrdens_kidney",
    "lrdens_liver",
    "lrdens_spleen",
    "lrdens_tumor",
    "rratio_gi",
    "lrdens_lung",
    "lrdens_pancreas",
    "lfperf_tumor",
    "lksort",
    "f_diss",
    "rratio_adrenal",
    "kass_rbc",
    "kdiss_rbc",
    "kass_hwpp",
    "kdiss_hwpp",
    "ratio_sieving_peptide",
    "fexc_p",
    "ratio_sieving_free_radionuclide",
    "fexc_f",
    "kendo_kidney",
    "vfrac_tumor_int"
  )

  compartmentData <- local({
    vsp <- c("pb", "bis", "bi", "bihwpp", "birbc", "tl", "cold")
    isp <- c("pb", "bis", "bi", "tl", "cold")
    bsp <- c("pb", "bis", "cold")
    sstr2 <- c("tumor", "liver", "spleen", "pancreas", "gi", "adrenal", "lung")
    nonsstr2 <- c("muscle", "skin", "heart", "bone", "fat", "rb")
    nm <- c(
      paste0(vsp, "_art"),
      paste0(vsp, "_ven"),
      as.vector(outer(vsp, c(sstr2, "kidney", nonsstr2), paste, sep = "_v_")),
      as.vector(outer(isp, c(sstr2, nonsstr2), paste, sep = "_int_")),
      paste0(rep(c(sstr2, "kidney"), each = length(bsp)), "_", bsp, "_bound"),
      as.vector(outer(isp, c(sstr2, "kidney"), paste, sep = "_endo_")),
      as.vector(outer(isp, c(sstr2, "kidney"), paste, sep = "_sort_")),
      paste0(isp, "_tub_kidney"),
      paste0(isp, "_nsp_kidney"),
      paste0(isp, "_exc_kidney"),
      as.vector(outer(c("bi", "tl"), nonsstr2, paste, sep = "_cell_"))
    )
    analyteMap <- c(
      pb = "[212Pb]Pb-DOTAMTATE",
      bis = "[212Bi]Bi-DOTAMTATE",
      bi = "free 212Bi",
      bihwpp = "212Bi bound to high-molecular-weight plasma proteins",
      birbc = "212Bi bound to red blood cells",
      tl = "free 208Tl",
      cold = "unlabelled DOTAMTATE"
    )
    specimen <- ifelse(
      grepl("^birbc_", nm),
      "blood cell",
      ifelse(
        grepl("(_v_|_art$|_ven$)", nm),
        "serum",
        ifelse(
          grepl("_(endo|sort)_", nm),
          "endosome",
          ifelse(
            grepl("_exc_", nm),
            "urine",
            ifelse(grepl("(_tumor$|^tumor_)", nm), "tumor", "tissue")
          )
        )
      )
    )
    stats::setNames(
      Map(
        list,
        # A bound state is `<organ>_<species>_bound`; every other state leads with the species.
        analyte = unname(analyteMap[ifelse(
          grepl("_bound$", nm),
          sub("^[^_]+_(.*)_bound$", "\\1", nm),
          sub("_.*$", "", nm)
        )]),
        units = "nmol",
        specimen = specimen,
        verified = TRUE
      ),
      nm
    )
  })

  ini({
    # =====================================================================
    # Fitted parameters, Table 1. SAAM II and SimBiology agree to the
    # printed precision except the liver sst2 density (0.17 SAAM II, 0.16
    # SimBiology); the SimBiology value is used because the dosimetry of
    # Table 2 and Figures 5-6 was computed in SimBiology.
    # =====================================================================
    lrdens_kidney   <- log(3.52)     ; label("Log sst2 density, kidneys (nmol/L)")             # Table 1, 3.52 +/- 0.07
    lrdens_liver    <- log(0.16)     ; label("Log sst2 density, liver (nmol/L)")               # Table 1, SimBiology 0.16 (SAAM II 0.17 +/- 0.04)
    lrdens_spleen   <- log(0.73)     ; label("Log sst2 density, spleen (nmol/L)")              # Table 1, 0.73 +/- 0.07
    lrdens_lung     <- log(1.77)     ; label("Log sst2 density, lung (nmol/L)")                # Table 1, 1.77 +/- 0.14
    lrdens_pancreas <- log(6.18)     ; label("Log sst2 density, pancreas (nmol/L)")            # Table 1, 6.18 +/- 0.94
    lrdens_tumor    <- log(11.73)    ; label("Log sst2 density, tumour (nmol/L)")              # Table 1, 11.73 +/- 2.97
    lfperf_tumor    <- log(0.09)     ; label("Log tumour serum perfusion (mL/min/g)")          # Table 1, 0.09 +/- 0.03
    lksort          <- log(0.0076)   ; label("Log sorting rate, sst2-expressing tissues (1/min)") # Table 1, 0.0076 +/- 0.0003
    lkrel_pancreas  <- log(0.0011)   ; label("Log release rate, pancreas (1/min)")             # Table 1, 0.0011 +/- 0.0002
    lkrel_kidney    <- log(0.000380) ; label("Log release rate, kidneys (1/min)")              # Table 1, 0.000380 +/- 0.000001

    # =====================================================================
    # Peptide- and radionuclide-specific parameters, Table S1.
    # =====================================================================
    koff     <- fixed(0.04)    ; label("sst2 dissociation rate (1/min)")                          # Table S1, k_off = 0.04
    kd       <- fixed(1)       ; label("sst2 dissociation constant (nmol/L)")                     # Table S1, KD = 1; k_on = k_off / KD
    kdecay_pb212   <- fixed(0.00109) ; label("Physical decay rate of 212Pb (1/min)")                    # Table S1, lambda_phy(212Pb) = 0.00109
    f_diss   <- fixed(0.16)    ; label("Fraction of 212Pb decays to excited 212Bi that free the 212Bi from the chelator (fraction)") # Table S1, f = 0.16
    kdecay_bi212_beta  <- fixed(0.00732) ; label("Beta decay rate of 212Bi (1/min)")                        # Table S1, lambda_phy,beta(212Bi) = 0.00732
    kdecay_bi212_alpha  <- fixed(0.00412) ; label("Alpha decay rate of 212Bi (1/min)")                       # Table S1, lambda_phy,alpha(212Bi) = 0.00412
    kdecay_tl208   <- fixed(0.22360) ; label("Beta decay rate of 208Tl (1/min)")                        # Table S1, lambda_phy,beta(208Tl) = 0.22360
    kint     <- fixed(0.17)    ; label("Internalisation rate of the bound peptide (1/min)")       # Table S1, lambda_intern = 0.17; Methods 2.1
    k_recycling_endosome     <- fixed(0.05)    ; label("Recycling rate from early endosomes (1/min)")             # Table S1, lambda_rec = 0.05; Methods 2.1
    krel_nt  <- fixed(0)       ; label("Release rate, normal tissues other than pancreas and kidneys (1/min)") # Table S1, lambda_rel,NT = 0.0 (preliminary fit)
    krel_tum <- fixed(0)       ; label("Release rate, tumour (1/min)")                            # Table S1, lambda_rel,T = 0.0 (preliminary fit)
    rratio_adrenal <- fixed(0.4)  ; label("Adrenal sst2 density relative to pancreas (unitless)")            # Table S1, [R_Ad] = 0.4 * [R_pan]
    rratio_gi      <- fixed(0.75) ; label("GI sst2 density relative to pancreas (unitless)")                 # Table S1, [R_GI] = 0.75 * [R_pan]

    # ---- Free 212Bi binding in blood (Table S1, from the rat 212Bi PBPK) --
    kass_rbc   <- fixed(0.01)  ; label("Association rate of free 212Bi with red blood cells (1/min)") # Table S1, Bi-RBC-ass = 0.01
    kdiss_rbc  <- fixed(0.017) ; label("Dissociation rate of red-cell-bound 212Bi (1/min)")           # Table S1, Bi-RBC-diss = 0.017
    kass_hwpp  <- fixed(0.20)  ; label("Association rate of free 212Bi with HWPP (1/min)")            # Table S1, Bi-HWPP-ass = 0.20
    kdiss_hwpp <- fixed(0.20)  ; label("Dissociation rate of HWPP-bound 212Bi (1/min)")               # Table S1, Bi-HWPP-diss = 0.20 (cited rat source prints 0.11; see vignette)

    # ---- Free 212Bi cellular uptake (Table S1) -----------------------------
    kup_liver  <- fixed(0.86)  ; label("Free 212Bi uptake rate, liver cells (1/min)")                 # Table S1, lambda_up,liv = 0.86
    kup_gi     <- fixed(0.27)  ; label("Free 212Bi uptake rate, GI cells; spleen, pancreas and lung share it (1/min)") # Table S1, lambda_up,GI = 0.27
    kup_bone   <- fixed(3.85)  ; label("Free 212Bi uptake rate, bone cells (1/min)")                  # Table S1, lambda_up,Bone = 3.85
    kup_skin   <- fixed(0.04)  ; label("Free 212Bi uptake rate, skin cells (1/min)")                  # Table S1, lambda_up,Skin = 0.04
    kup_muscle <- fixed(0.007) ; label("Free 212Bi uptake rate, muscle cells; fat, heart and remainder share it (1/min)") # Table S1, lambda_up,Mus = 0.007
    kup_kidney <- fixed(1)     ; label("Free 212Bi uptake rate, proximal tubule epithelium (1/min)")  # Table S1, lambda_up,K = 1
    kup_tumor  <- fixed(0)     ; label("Free 212Bi uptake rate, tumour cells (1/min)")                # not tabulated in Table S1; set to 0 by the maintainers (see vignette)
    kup_adrenal <- fixed(0)    ; label("Free 212Bi uptake rate, adrenal cells (1/min)")               # not tabulated in Table S1; set to 0 by the maintainers (see vignette)

    # ---- Permeability-surface densities (Table S1) -------------------------
    ps_muscle_density_p <- fixed(0.02) ; label("Peptide permeability-surface density, muscle (mL/min/g)")          # Table S1, k_Mus,p = 0.02
    ps_muscle_density_f <- fixed(0.22) ; label("Free-nuclide permeability-surface density, muscle (mL/min/g)")     # Table S1, k_Mus,f = 0.22
    ps_tumor_density_p  <- fixed(0.31) ; label("Peptide permeability-surface density, tumour (mL/min/g)")          # Table S1, k_T = 0.31

    # ---- Kidney (Table S1) -------------------------------------------------
    gfr          <- fixed(0.0001)    ; label("Glomerular filtration rate (L/min)")                  # Table S1, GFR = 0.0001
    ratio_sieving_peptide      <- fixed(0.97)      ; label("Sieving coefficient ratio, peptide (unitless)")                  # Table S1, Theta_p = 0.97
    fexc_p       <- fixed(0.98)      ; label("Excretion fraction, peptide (fraction)")                         # Table S1, f_exc,p = 0.98
    ratio_sieving_free_radionuclide      <- fixed(1)         ; label("Sieving coefficient ratio, free radionuclides (unitless)")       # Table S1, Theta_f = 1
    fexc_f       <- fixed(0)         ; label("Excretion fraction, free radionuclides (fraction)")              # Table S1, f_exc,f = 0.0
    v_kidney_proximal_tubule        <- fixed(0.0001449) ; label("Volume of the kidney proximal tubules (L)")           # Table S1, V_K_Prox_Tub = 0.0001449
    kendo_kidney <- fixed(0.03)      ; label("Renal non-specific tubular uptake rate (1/min)")      # Table S1, lambda_Endo,k = 0.03; Methods 2.1

    # ---- Mouse physiology (Table S1) ---------------------------------------
    bw              <- fixed(0.03)  ; label("Body weight of the standard mouse (kg)")         # Table S1, BW = 0.03
    hct             <- fixed(0.45)  ; label("Hematocrit (fraction)")                          # Table S1, H = 0.45
    sf_volume_red_cell             <- fixed(0.86)  ; label("Red-cell volume scaling factor (unitless)")                 # Table S1, f_sc = 0.86
    v_tumor      <- fixed(300e-6); label("Total tumour volume (L)")                        # Table S1, V_T,total = 300e-6
    vfrac_tumor_int <- fixed(0.4)   ; label("Tumour interstitial volume fraction (fraction)")            # Table S1, v_t,int = 0.4
    fvasc_tumor   <- fixed(0.1)   ; label("Tumour vascular volume fraction (fraction)")                # Table S1, v_t,v = 0.1
  })

  model({
    # =====================================================================
    # 1. Fitted and derived kinetic parameters
    # =====================================================================
    rdens_kidney   <- exp(lrdens_kidney)
    rdens_liver    <- exp(lrdens_liver)
    rdens_spleen   <- exp(lrdens_spleen)
    rdens_lung     <- exp(lrdens_lung)
    rdens_pancreas <- exp(lrdens_pancreas)
    rdens_tumor    <- exp(lrdens_tumor)
    rdens_adrenal  <- rratio_adrenal * rdens_pancreas   # Table S1
    rdens_gi       <- rratio_gi * rdens_pancreas        # Table S1
    fperf_tumor    <- exp(lfperf_tumor)
    ksort          <- exp(lksort)
    krel_pancreas  <- exp(lkrel_pancreas)
    krel_kidney    <- exp(lkrel_kidney)
    krel_tumor     <- krel_tum
    krel_liver     <- krel_nt
    krel_spleen    <- krel_nt
    krel_gi        <- krel_nt
    krel_adrenal   <- krel_nt
    krel_lung      <- krel_nt

    kon    <- koff / kd                 # Table S1, k_on = k_off / KD (L/nmol/min)
    lam_ex <- f_diss * kdecay_pb212           # Table S1, decay of 212Pb to excited 212Bi states (Bi leaves the chelator)
    lam_gr <- (1 - f_diss) * kdecay_pb212     # Table S1, decay of 212Pb to the 212Bi ground state (Bi stays chelated)
    lam_bi <- kdecay_bi212_beta + kdecay_bi212_alpha         # total 212Bi decay rate

    kup_spleen   <- kup_gi              # Table S1, lambda_up,Sp = lambda_up,GI
    kup_pancreas <- kup_gi              # Table S1, lambda_up,Panc = lambda_up,GI
    kup_lung     <- kup_gi              # Table S1, lambda_up,Lung = lambda_up,GI
    kup_fat      <- kup_muscle          # Table S1, lambda_up,Fat = lambda_up,Mus
    kup_heart    <- kup_muscle          # Table S1, lambda_up,Hrt = lambda_up,Mus
    kup_rb       <- kup_muscle          # Table S1, lambda_up,RB = lambda_up,Mus

    # =====================================================================
    # 2. Physiology, Table S1. Volumes in L, flows in L/min. Table S1 gives
    #    perfusion and permeability densities in mL/min/g with 1 mL = 1 g,
    #    so a density times a volume in L is already a flow in L/min.
    # =====================================================================
    vp     <- 0.059 * bw                # total body serum
    co     <- 0.275 * bw^0.75           # cardiac output (blood)
    qp_total <- (1 - hct) * co            # total serum flow
    qr_total <- hct * co                  # total red-cell flow
    vrbc   <- 0.0276 * bw               # total red-cell volume

    # ---- Total tissue volumes -------------------------------------------
    v_kidney_total   <- 0.019 * bw
    v_liver_total    <- 0.069 * bw
    v_spleen_total   <- 0.005 * bw
    v_pancreas_total <- 0.003 * bw
    v_gi_total       <- 0.037 * bw
    v_adrenal_total  <- 0.0005 * bw
    v_lung_total     <- 0.007 * bw
    v_muscle_total   <- 0.403 * bw
    v_skin_total     <- 0.188 * bw
    v_heart_total    <- 0.005 * bw
    v_brain_total    <- 0.017 * bw
    v_bone_total     <- (0.054 / 1.92) * bw    # marrow-free bone density 1.92 g/cm^3
    v_fat_total      <- (0.071 / 0.92) * bw    # fat density 0.92 g/cm^3
    # Remainder: body volume (1 mL = 1 g) minus every tissue except the tumour.
    v_rb_total <- bw - v_kidney_total - v_liver_total - v_spleen_total - v_pancreas_total -
      v_gi_total - v_adrenal_total - v_lung_total - v_muscle_total - v_skin_total -
      v_heart_total - v_brain_total - v_bone_total - v_fat_total

    # ---- Vascular serum volumes -------------------------------------------
    vv_tumor    <- fvasc_tumor * v_tumor * (1 - hct)
    vv_kidney   <- 0.055 * v_kidney_total
    vv_liver    <- 0.085 * v_liver_total
    vv_spleen   <- 0.121 * v_spleen_total
    vv_pancreas <- 0.055 * v_pancreas_total
    vv_gi       <- 0.032 * v_gi_total
    vv_adrenal  <- 0.03 * (1 - hct) * v_adrenal_total
    vv_lung     <- 0.145 * v_lung_total
    vv_muscle   <- 0.022 * v_muscle_total
    vv_skin     <- 0.037 * v_skin_total
    vv_heart    <- 0.038 * v_heart_total
    vv_brain    <- 0.022 * v_brain_total
    vv_bone     <- 0.11 * (1 - hct) * v_bone_total
    vv_fat      <- 0.011 * v_fat_total
    vv_art      <- 0.06 * vp + 0.045 * vp   # arterial serum plus half the cardiac serum
    vv_ven      <- 0.18 * vp + 0.045 * vp   # venous serum plus half the cardiac serum
    # Remainder serum: total serum less the blood pools and every tissue
    # except the tumour (Kletting 2016 framework; see vignette).
    vv_rb <- vp - vv_art - vv_ven - vv_kidney - vv_liver - vv_spleen -
      vv_pancreas - vv_gi - vv_adrenal - vv_lung - vv_muscle - vv_skin -
      vv_heart - vv_brain - vv_bone - vv_fat

    # ---- Vascular red-cell volumes --------------------------------------
    vr_tumor    <- fvasc_tumor * v_tumor * (hct / (1 - hct))   # as printed in Table S1
    vr_kidney   <- sf_volume_red_cell * 0.045 * v_kidney_total
    vr_liver    <- sf_volume_red_cell * 0.069 * v_liver_total
    vr_spleen   <- sf_volume_red_cell * 0.099 * v_spleen_total
    vr_pancreas <- sf_volume_red_cell * 0.045 * v_pancreas_total
    vr_gi       <- sf_volume_red_cell * 0.01 * v_gi_total
    vr_adrenal  <- sf_volume_red_cell * 0.03 * hct * v_adrenal_total
    vr_lung     <- sf_volume_red_cell * 0.118 * v_lung_total
    vr_muscle   <- sf_volume_red_cell * 0.018 * v_muscle_total
    vr_skin     <- sf_volume_red_cell * 0.031 * v_skin_total
    vr_heart    <- sf_volume_red_cell * 0.032 * v_heart_total
    vr_brain    <- sf_volume_red_cell * 0.018 * v_brain_total
    vr_bone     <- sf_volume_red_cell * 0.01 * hct * v_bone_total
    vr_fat      <- sf_volume_red_cell * 0.008 * v_fat_total
    vr_art      <- sf_volume_red_cell * (0.06 * vp + 0.045 * vp)
    vr_ven      <- sf_volume_red_cell * (0.18 * vp + 0.045 * vp)
    # Remainder red cells: total red-cell volume less every tissue except
    # the tumour (rat Table A1 definition; the blood pools are not
    # subtracted -- see vignette).
    vr_rb <- vrbc - vr_kidney - vr_liver - vr_spleen - vr_pancreas - vr_gi -
      vr_adrenal - vr_lung - vr_muscle - vr_skin - vr_heart - vr_brain -
      vr_bone - vr_fat

    # ---- Interstitial volumes ---------------------------------------------
    vi_tumor    <- vfrac_tumor_int * v_tumor
    vi_liver    <- 0.2 * v_liver_total
    vi_spleen   <- 0.2 * v_spleen_total
    vi_pancreas <- 0.17 * v_pancreas_total
    vi_gi       <- 0.35 * v_gi_total
    vi_adrenal  <- 0.2 * v_adrenal_total
    vi_lung     <- 0.19 * v_lung_total
    vi_muscle   <- 0.13 * v_muscle_total
    vi_skin     <- 0.33 * v_skin_total
    vi_heart    <- 0.14 * v_heart_total
    vi_bone     <- 0.19 * v_bone_total
    vi_fat      <- 0.17 * v_fat_total
    vi_rb       <- 0.17 * v_rb_total

    # ---- Serum and red-cell flows (F_i,p = (1-H) CO f_i; F_i,RBC = H CO f_i)
    qp_kidney   <- 0.184 * qp_total
    qp_liver    <- 0.028 * qp_total    # hepatic artery
    qp_spleen   <- 0.022 * qp_total
    qp_pancreas <- 0.017 * qp_total
    qp_gi       <- 0.135 * qp_total
    qp_adrenal  <- 0.0027 * qp_total
    qp_muscle   <- 0.231 * qp_total
    qp_skin     <- 0.075 * qp_total
    qp_heart    <- 0.098 * qp_total
    qp_bone     <- 0.041 * qp_total
    qp_fat      <- 0.036 * qp_total
    qp_lung     <- qp_total             # f_Lun = 1
    qp_tumor    <- fperf_tumor * v_tumor   # F_T = f_T * V_T,total (serum)
    qp_rb <- qp_total - qp_kidney - qp_liver - qp_spleen - qp_pancreas - qp_gi -
      qp_adrenal - qp_muscle - qp_skin - qp_heart - qp_bone - qp_fat - qp_tumor
    qp_livout <- qp_liver + qp_spleen + qp_pancreas + qp_gi   # portal drainage

    qr_kidney   <- 0.184 * qr_total
    qr_liver    <- 0.028 * qr_total
    qr_spleen   <- 0.022 * qr_total
    qr_pancreas <- 0.017 * qr_total
    qr_gi       <- 0.135 * qr_total
    qr_adrenal  <- 0.0027 * qr_total
    qr_muscle   <- 0.231 * qr_total
    qr_skin     <- 0.075 * qr_total
    qr_heart    <- 0.098 * qr_total
    qr_bone     <- 0.041 * qr_total
    qr_fat      <- 0.036 * qr_total
    qr_lung     <- qr_total
    qr_tumor    <- qp_tumor * hct / (1 - hct)
    qr_rb <- qr_total - qr_kidney - qr_liver - qr_spleen - qr_pancreas - qr_gi -
      qr_adrenal - qr_muscle - qr_skin - qr_heart - qr_bone - qr_fat - qr_tumor
    qr_livout <- qr_liver + qr_spleen + qr_pancreas + qr_gi

    # ---- Permeability-surface products, PS_i = k_i * V_i,total (L/min) ----
    psp_tumor    <- ps_tumor_density_p * v_tumor
    psp_liver    <- 500 * ps_muscle_density_p * v_liver_total
    psp_spleen   <- 500 * ps_muscle_density_p * v_spleen_total
    psp_pancreas <- 100 * ps_muscle_density_p * v_pancreas_total
    psp_gi       <- ps_muscle_density_p * v_gi_total
    psp_adrenal  <- 100 * ps_muscle_density_p * v_adrenal_total
    psp_lung     <- 100 * ps_muscle_density_p * v_lung_total
    psp_muscle   <- ps_muscle_density_p * v_muscle_total
    psp_skin     <- ps_muscle_density_p * v_skin_total
    psp_heart    <- ps_muscle_density_p * v_heart_total
    psp_bone     <- ps_muscle_density_p * v_bone_total
    psp_fat      <- ps_muscle_density_p * v_fat_total
    psp_rb       <- ps_muscle_density_p * v_rb_total
    # Table S1 gives no free-nuclide value for the tumour; every tabulated
    # tissue has k_i,f / k_i,p = k_Mus,f / k_Mus,p, which is applied to k_T.
    psf_tumor    <- ps_tumor_density_p * (ps_muscle_density_f / ps_muscle_density_p) * v_tumor
    psf_liver    <- 500 * ps_muscle_density_f * v_liver_total
    psf_spleen   <- 500 * ps_muscle_density_f * v_spleen_total
    psf_pancreas <- 100 * ps_muscle_density_f * v_pancreas_total
    psf_gi       <- ps_muscle_density_f * v_gi_total
    psf_adrenal  <- 100 * ps_muscle_density_f * v_adrenal_total
    psf_lung     <- 100 * ps_muscle_density_f * v_lung_total
    psf_muscle   <- ps_muscle_density_f * v_muscle_total
    psf_skin     <- ps_muscle_density_f * v_skin_total
    psf_heart    <- ps_muscle_density_f * v_heart_total
    psf_bone     <- ps_muscle_density_f * v_bone_total
    psf_fat      <- ps_muscle_density_f * v_fat_total
    psf_rb       <- ps_muscle_density_f * v_rb_total

    # ---- Free sst2 sites, shared by the labelled and unlabelled systems:
    #      total minus the surface-bound and the early-endosomal peptide.
    #      Methods 2.1 has the receptor travel with the internalised complex
    #      and recycle to the surface after sorting, so early-endosomal
    #      complexes still occupy a site (Kletting 2016 Eq 1 subtracts only
    #      the surface-bound peptide; see vignette). ------------------------
    tumor_target_unbound    <- rdens_tumor * v_tumor - tumor_pb_bound - tumor_bis_bound - tumor_cold_bound -
      pb_endo_tumor - bis_endo_tumor - cold_endo_tumor
    liver_target_unbound    <- rdens_liver * v_liver_total - liver_pb_bound - liver_bis_bound - liver_cold_bound -
      pb_endo_liver - bis_endo_liver - cold_endo_liver
    spleen_target_unbound   <- rdens_spleen * v_spleen_total - spleen_pb_bound - spleen_bis_bound - spleen_cold_bound -
      pb_endo_spleen - bis_endo_spleen - cold_endo_spleen
    pancreas_target_unbound <- rdens_pancreas * v_pancreas_total - pancreas_pb_bound - pancreas_bis_bound - pancreas_cold_bound -
      pb_endo_pancreas - bis_endo_pancreas - cold_endo_pancreas
    gi_target_unbound       <- rdens_gi * v_gi_total - gi_pb_bound - gi_bis_bound - gi_cold_bound -
      pb_endo_gi - bis_endo_gi - cold_endo_gi
    adrenal_target_unbound  <- rdens_adrenal * v_adrenal_total - adrenal_pb_bound - adrenal_bis_bound - adrenal_cold_bound -
      pb_endo_adrenal - bis_endo_adrenal - cold_endo_adrenal
    lung_target_unbound     <- rdens_lung * v_lung_total - lung_pb_bound - lung_bis_bound - lung_cold_bound -
      pb_endo_lung - bis_endo_lung - cold_endo_lung
    kidney_target_unbound   <- rdens_kidney * v_kidney_total - kidney_pb_bound - kidney_bis_bound - kidney_cold_bound -
      pb_endo_kidney - bis_endo_kidney - cold_endo_kidney

    # =====================================================================
    # 3. ODEs (Supplement A, Eqs 1-64). State names are
    #    <species>_<sub-compartment>_<tissue>: species pb = [212Pb]Pb-peptide,
    #    bis = [212Bi]Bi-peptide, bi = free 212Bi, bihwpp / birbc = free 212Bi
    #    bound to plasma proteins / red cells, tl = free 208Tl, cold =
    #    unlabelled peptide; sub-compartments v (vascular), int
    #    (interstitial), bnd (sst2-bound), endo (early endosome), sort
    #    (sorting), cell (free-212Bi cellular), tub / nsp / exc (kidney
    #    tubule, non-specific uptake, urine). Stable 208Pb is not carried: it
    #    feeds back into nothing. Each tissue repeats the same equations;
    #    corrections to the printed equations are listed in the vignette.
    # =====================================================================
    # ---- Arterial pool: fed by the lung, drains to every perfused tissue --
    d/dt(pb_art) <- qp_lung * pb_v_lung / vv_lung - qp_total * pb_art / vv_art -
      kdecay_pb212 * pb_art
    d/dt(bis_art) <- qp_lung * bis_v_lung / vv_lung - qp_total * bis_art / vv_art +
      lam_gr * pb_art - lam_bi * bis_art
    d/dt(bi_art) <- qp_lung * bi_v_lung / vv_lung - qp_total * bi_art / vv_art +
      kdiss_hwpp * bihwpp_art - kass_hwpp * bi_art +
      kdiss_rbc * birbc_art - kass_rbc * bi_art -
      lam_bi * bi_art + lam_ex * pb_art
    d/dt(bihwpp_art) <- qp_lung * bihwpp_v_lung / vv_lung - qp_total * bihwpp_art / vv_art +
      kass_hwpp * bi_art - kdiss_hwpp * bihwpp_art - lam_bi * bihwpp_art
    d/dt(birbc_art) <- qr_lung * birbc_v_lung / vr_lung - qr_total * birbc_art / vr_art +
      kass_rbc * bi_art - kdiss_rbc * birbc_art - lam_bi * birbc_art
    d/dt(tl_art) <- qp_lung * tl_v_lung / vv_lung - qp_total * tl_art / vv_art +
      kdecay_bi212_alpha * (bis_art + bi_art + bihwpp_art + birbc_art) - kdecay_tl208 * tl_art
    d/dt(cold_art) <- qp_lung * cold_v_lung / vv_lung - qp_total * cold_art / vv_art +
      lam_ex * pb_art + lam_bi * bis_art
    # ---- Venous pool: collects every tissue outflow (portal organs via the
    #      liver), drains to the lung; the intravenous dose enters here -----
    d/dt(pb_ven) <- qp_tumor * pb_v_tumor / vv_tumor +
      qp_kidney * pb_v_kidney / vv_kidney +
      qp_livout * pb_v_liver / vv_liver +
      qp_adrenal * pb_v_adrenal / vv_adrenal +
      qp_muscle * pb_v_muscle / vv_muscle +
      qp_skin * pb_v_skin / vv_skin +
      qp_heart * pb_v_heart / vv_heart +
      qp_bone * pb_v_bone / vv_bone +
      qp_fat * pb_v_fat / vv_fat +
      qp_rb * pb_v_rb / vv_rb -
      qp_total * pb_ven / vv_ven -
      kdecay_pb212 * pb_ven
    d/dt(bis_ven) <- qp_tumor * bis_v_tumor / vv_tumor +
      qp_kidney * bis_v_kidney / vv_kidney +
      qp_livout * bis_v_liver / vv_liver +
      qp_adrenal * bis_v_adrenal / vv_adrenal +
      qp_muscle * bis_v_muscle / vv_muscle +
      qp_skin * bis_v_skin / vv_skin +
      qp_heart * bis_v_heart / vv_heart +
      qp_bone * bis_v_bone / vv_bone +
      qp_fat * bis_v_fat / vv_fat +
      qp_rb * bis_v_rb / vv_rb -
      qp_total * bis_ven / vv_ven +
      lam_gr * pb_ven - lam_bi * bis_ven
    d/dt(bi_ven) <- qp_tumor * bi_v_tumor / vv_tumor +
      qp_kidney * bi_v_kidney / vv_kidney +
      qp_livout * bi_v_liver / vv_liver +
      qp_adrenal * bi_v_adrenal / vv_adrenal +
      qp_muscle * bi_v_muscle / vv_muscle +
      qp_skin * bi_v_skin / vv_skin +
      qp_heart * bi_v_heart / vv_heart +
      qp_bone * bi_v_bone / vv_bone +
      qp_fat * bi_v_fat / vv_fat +
      qp_rb * bi_v_rb / vv_rb -
      qp_total * bi_ven / vv_ven +
      kdiss_hwpp * bihwpp_ven - kass_hwpp * bi_ven +
      kdiss_rbc * birbc_ven - kass_rbc * bi_ven -
      lam_bi * bi_ven + lam_ex * pb_ven
    d/dt(bihwpp_ven) <- qp_tumor * bihwpp_v_tumor / vv_tumor +
      qp_kidney * bihwpp_v_kidney / vv_kidney +
      qp_livout * bihwpp_v_liver / vv_liver +
      qp_adrenal * bihwpp_v_adrenal / vv_adrenal +
      qp_muscle * bihwpp_v_muscle / vv_muscle +
      qp_skin * bihwpp_v_skin / vv_skin +
      qp_heart * bihwpp_v_heart / vv_heart +
      qp_bone * bihwpp_v_bone / vv_bone +
      qp_fat * bihwpp_v_fat / vv_fat +
      qp_rb * bihwpp_v_rb / vv_rb -
      qp_total * bihwpp_ven / vv_ven +
      kass_hwpp * bi_ven - kdiss_hwpp * bihwpp_ven - lam_bi * bihwpp_ven
    d/dt(birbc_ven) <- qr_tumor * birbc_v_tumor / vr_tumor +
      qr_kidney * birbc_v_kidney / vr_kidney +
      qr_livout * birbc_v_liver / vr_liver +
      qr_adrenal * birbc_v_adrenal / vr_adrenal +
      qr_muscle * birbc_v_muscle / vr_muscle +
      qr_skin * birbc_v_skin / vr_skin +
      qr_heart * birbc_v_heart / vr_heart +
      qr_bone * birbc_v_bone / vr_bone +
      qr_fat * birbc_v_fat / vr_fat +
      qr_rb * birbc_v_rb / vr_rb -
      qr_total * birbc_ven / vr_ven +
      kass_rbc * bi_ven - kdiss_rbc * birbc_ven - lam_bi * birbc_ven
    d/dt(tl_ven) <- qp_tumor * tl_v_tumor / vv_tumor +
      qp_kidney * tl_v_kidney / vv_kidney +
      qp_livout * tl_v_liver / vv_liver +
      qp_adrenal * tl_v_adrenal / vv_adrenal +
      qp_muscle * tl_v_muscle / vv_muscle +
      qp_skin * tl_v_skin / vv_skin +
      qp_heart * tl_v_heart / vv_heart +
      qp_bone * tl_v_bone / vv_bone +
      qp_fat * tl_v_fat / vv_fat +
      qp_rb * tl_v_rb / vv_rb -
      qp_total * tl_ven / vv_ven +
      kdecay_bi212_alpha * (bis_ven + bi_ven + bihwpp_ven + birbc_ven) - kdecay_tl208 * tl_ven
    d/dt(cold_ven) <- qp_tumor * cold_v_tumor / vv_tumor +
      qp_kidney * cold_v_kidney / vv_kidney +
      qp_livout * cold_v_liver / vv_liver +
      qp_adrenal * cold_v_adrenal / vv_adrenal +
      qp_muscle * cold_v_muscle / vv_muscle +
      qp_skin * cold_v_skin / vv_skin +
      qp_heart * cold_v_heart / vv_heart +
      qp_bone * cold_v_bone / vv_bone +
      qp_fat * cold_v_fat / vv_fat +
      qp_rb * cold_v_rb / vv_rb -
      qp_total * cold_ven / vv_ven +
      lam_ex * pb_ven + lam_bi * bis_ven
    # ---- tumor (sst2-expressing) ----
    d/dt(pb_v_tumor) <- qp_tumor * pb_art / vv_art -
      qp_tumor * pb_v_tumor / vv_tumor +
      psp_tumor * (pb_int_tumor / vi_tumor - pb_v_tumor / vv_tumor) -
      kdecay_pb212 * pb_v_tumor
    d/dt(bis_v_tumor) <- qp_tumor * bis_art / vv_art -
      qp_tumor * bis_v_tumor / vv_tumor +
      psp_tumor * (bis_int_tumor / vi_tumor - bis_v_tumor / vv_tumor) +
      lam_gr * pb_v_tumor - lam_bi * bis_v_tumor
    d/dt(bi_v_tumor) <- qp_tumor * bi_art / vv_art -
      qp_tumor * bi_v_tumor / vv_tumor +
      psf_tumor * (bi_int_tumor / vi_tumor - bi_v_tumor / vv_tumor) +
      kdiss_hwpp * bihwpp_v_tumor - kass_hwpp * bi_v_tumor +
      kdiss_rbc * birbc_v_tumor - kass_rbc * bi_v_tumor -
      lam_bi * bi_v_tumor + lam_ex * pb_v_tumor
    d/dt(bihwpp_v_tumor) <- qp_tumor * bihwpp_art / vv_art -
      qp_tumor * bihwpp_v_tumor / vv_tumor +
      kass_hwpp * bi_v_tumor - kdiss_hwpp * bihwpp_v_tumor - lam_bi * bihwpp_v_tumor
    d/dt(birbc_v_tumor) <- qr_tumor * birbc_art / vr_art -
      qr_tumor * birbc_v_tumor / vr_tumor +
      kass_rbc * bi_v_tumor - kdiss_rbc * birbc_v_tumor - lam_bi * birbc_v_tumor
    d/dt(tl_v_tumor) <- qp_tumor * tl_art / vv_art -
      qp_tumor * tl_v_tumor / vv_tumor +
      psf_tumor * (tl_int_tumor / vi_tumor - tl_v_tumor / vv_tumor) +
      kdecay_bi212_alpha * (bis_v_tumor + bi_v_tumor + bihwpp_v_tumor + birbc_v_tumor) - kdecay_tl208 * tl_v_tumor
    d/dt(cold_v_tumor) <- qp_tumor * cold_art / vv_art -
      qp_tumor * cold_v_tumor / vv_tumor +
      psp_tumor * (cold_int_tumor / vi_tumor - cold_v_tumor / vv_tumor) +
      lam_ex * pb_v_tumor + lam_bi * bis_v_tumor
    d/dt(pb_int_tumor) <- psp_tumor * (pb_v_tumor / vv_tumor - pb_int_tumor / vi_tumor) +
      k_recycling_endosome * pb_endo_tumor + koff * tumor_pb_bound -
      kon / vi_tumor * tumor_target_unbound * pb_int_tumor -
      kdecay_pb212 * pb_int_tumor
    d/dt(bis_int_tumor) <- psp_tumor * (bis_v_tumor / vv_tumor - bis_int_tumor / vi_tumor) +
      k_recycling_endosome * bis_endo_tumor + koff * tumor_bis_bound -
      kon / vi_tumor * tumor_target_unbound * bis_int_tumor +
      lam_gr * pb_int_tumor - lam_bi * bis_int_tumor
    d/dt(bi_int_tumor) <- psf_tumor * (bi_v_tumor / vv_tumor - bi_int_tumor / vi_tumor) -
      kup_tumor * bi_int_tumor - lam_bi * bi_int_tumor + lam_ex * (pb_int_tumor + tumor_pb_bound)
    d/dt(tl_int_tumor) <- psf_tumor * (tl_v_tumor / vv_tumor - tl_int_tumor / vi_tumor) +
      kdecay_bi212_alpha * (bis_int_tumor + bi_int_tumor + tumor_bis_bound) - kdecay_tl208 * tl_int_tumor
    d/dt(cold_int_tumor) <- psp_tumor * (cold_v_tumor / vv_tumor - cold_int_tumor / vi_tumor) +
      k_recycling_endosome * cold_endo_tumor + koff * tumor_cold_bound -
      kon / vi_tumor * tumor_target_unbound * cold_int_tumor +
      lam_ex * pb_int_tumor + lam_bi * bis_int_tumor
    d/dt(tumor_pb_bound) <- -koff * tumor_pb_bound + kon / vi_tumor * tumor_target_unbound * pb_int_tumor -
      kint * tumor_pb_bound - kdecay_pb212 * tumor_pb_bound
    d/dt(tumor_bis_bound) <- -koff * tumor_bis_bound + kon / vi_tumor * tumor_target_unbound * bis_int_tumor -
      kint * tumor_bis_bound +
      lam_gr * tumor_pb_bound - lam_bi * tumor_bis_bound
    d/dt(tumor_cold_bound) <- -koff * tumor_cold_bound + kon / vi_tumor * tumor_target_unbound * cold_int_tumor -
      kint * tumor_cold_bound +
      lam_ex * tumor_pb_bound + lam_bi * tumor_bis_bound
    d/dt(pb_endo_tumor) <- kint * tumor_pb_bound - k_recycling_endosome * pb_endo_tumor - ksort * pb_endo_tumor -
      kdecay_pb212 * pb_endo_tumor
    d/dt(bis_endo_tumor) <- kint * tumor_bis_bound - k_recycling_endosome * bis_endo_tumor - ksort * bis_endo_tumor +
      lam_gr * pb_endo_tumor - lam_bi * bis_endo_tumor
    d/dt(bi_endo_tumor) <- kup_tumor * bi_int_tumor + lam_ex * pb_endo_tumor - lam_bi * bi_endo_tumor
    d/dt(tl_endo_tumor) <- kdecay_bi212_alpha * (bis_endo_tumor + bi_endo_tumor) - kdecay_tl208 * tl_endo_tumor
    d/dt(cold_endo_tumor) <- kint * tumor_cold_bound - k_recycling_endosome * cold_endo_tumor - ksort * cold_endo_tumor +
      lam_ex * pb_endo_tumor + lam_bi * bis_endo_tumor
    d/dt(pb_sort_tumor) <- ksort * pb_endo_tumor - krel_tumor * pb_sort_tumor - kdecay_pb212 * pb_sort_tumor
    d/dt(bis_sort_tumor) <- ksort * bis_endo_tumor - krel_tumor * bis_sort_tumor +
      lam_gr * pb_sort_tumor - lam_bi * bis_sort_tumor
    d/dt(bi_sort_tumor) <- lam_ex * pb_sort_tumor - lam_bi * bi_sort_tumor
    d/dt(tl_sort_tumor) <- kdecay_bi212_alpha * (bis_sort_tumor + bi_sort_tumor) - kdecay_tl208 * tl_sort_tumor
    d/dt(cold_sort_tumor) <- ksort * cold_endo_tumor - krel_tumor * cold_sort_tumor +
      lam_ex * pb_sort_tumor + lam_bi * bis_sort_tumor
    # ---- liver (sst2-expressing) ----
    d/dt(pb_v_liver) <- qp_liver * pb_art / vv_art +
      qp_spleen * pb_v_spleen / vv_spleen +
      qp_pancreas * pb_v_pancreas / vv_pancreas +
      qp_gi * pb_v_gi / vv_gi -
      qp_livout * pb_v_liver / vv_liver +
      psp_liver * (pb_int_liver / vi_liver - pb_v_liver / vv_liver) -
      kdecay_pb212 * pb_v_liver
    d/dt(bis_v_liver) <- qp_liver * bis_art / vv_art +
      qp_spleen * bis_v_spleen / vv_spleen +
      qp_pancreas * bis_v_pancreas / vv_pancreas +
      qp_gi * bis_v_gi / vv_gi -
      qp_livout * bis_v_liver / vv_liver +
      psp_liver * (bis_int_liver / vi_liver - bis_v_liver / vv_liver) +
      lam_gr * pb_v_liver - lam_bi * bis_v_liver
    d/dt(bi_v_liver) <- qp_liver * bi_art / vv_art +
      qp_spleen * bi_v_spleen / vv_spleen +
      qp_pancreas * bi_v_pancreas / vv_pancreas +
      qp_gi * bi_v_gi / vv_gi -
      qp_livout * bi_v_liver / vv_liver +
      psf_liver * (bi_int_liver / vi_liver - bi_v_liver / vv_liver) +
      kdiss_hwpp * bihwpp_v_liver - kass_hwpp * bi_v_liver +
      kdiss_rbc * birbc_v_liver - kass_rbc * bi_v_liver -
      lam_bi * bi_v_liver + lam_ex * pb_v_liver
    d/dt(bihwpp_v_liver) <- qp_liver * bihwpp_art / vv_art +
      qp_spleen * bihwpp_v_spleen / vv_spleen +
      qp_pancreas * bihwpp_v_pancreas / vv_pancreas +
      qp_gi * bihwpp_v_gi / vv_gi -
      qp_livout * bihwpp_v_liver / vv_liver +
      kass_hwpp * bi_v_liver - kdiss_hwpp * bihwpp_v_liver - lam_bi * bihwpp_v_liver
    d/dt(birbc_v_liver) <- qr_liver * birbc_art / vr_art +
      qr_spleen * birbc_v_spleen / vr_spleen +
      qr_pancreas * birbc_v_pancreas / vr_pancreas +
      qr_gi * birbc_v_gi / vr_gi -
      qr_livout * birbc_v_liver / vr_liver +
      kass_rbc * bi_v_liver - kdiss_rbc * birbc_v_liver - lam_bi * birbc_v_liver
    d/dt(tl_v_liver) <- qp_liver * tl_art / vv_art +
      qp_spleen * tl_v_spleen / vv_spleen +
      qp_pancreas * tl_v_pancreas / vv_pancreas +
      qp_gi * tl_v_gi / vv_gi -
      qp_livout * tl_v_liver / vv_liver +
      psf_liver * (tl_int_liver / vi_liver - tl_v_liver / vv_liver) +
      kdecay_bi212_alpha * (bis_v_liver + bi_v_liver + bihwpp_v_liver + birbc_v_liver) - kdecay_tl208 * tl_v_liver
    d/dt(cold_v_liver) <- qp_liver * cold_art / vv_art +
      qp_spleen * cold_v_spleen / vv_spleen +
      qp_pancreas * cold_v_pancreas / vv_pancreas +
      qp_gi * cold_v_gi / vv_gi -
      qp_livout * cold_v_liver / vv_liver +
      psp_liver * (cold_int_liver / vi_liver - cold_v_liver / vv_liver) +
      lam_ex * pb_v_liver + lam_bi * bis_v_liver
    d/dt(pb_int_liver) <- psp_liver * (pb_v_liver / vv_liver - pb_int_liver / vi_liver) +
      k_recycling_endosome * pb_endo_liver + koff * liver_pb_bound -
      kon / vi_liver * liver_target_unbound * pb_int_liver -
      kdecay_pb212 * pb_int_liver
    d/dt(bis_int_liver) <- psp_liver * (bis_v_liver / vv_liver - bis_int_liver / vi_liver) +
      k_recycling_endosome * bis_endo_liver + koff * liver_bis_bound -
      kon / vi_liver * liver_target_unbound * bis_int_liver +
      lam_gr * pb_int_liver - lam_bi * bis_int_liver
    d/dt(bi_int_liver) <- psf_liver * (bi_v_liver / vv_liver - bi_int_liver / vi_liver) -
      kup_liver * bi_int_liver - lam_bi * bi_int_liver + lam_ex * (pb_int_liver + liver_pb_bound)
    d/dt(tl_int_liver) <- psf_liver * (tl_v_liver / vv_liver - tl_int_liver / vi_liver) +
      kdecay_bi212_alpha * (bis_int_liver + bi_int_liver + liver_bis_bound) - kdecay_tl208 * tl_int_liver
    d/dt(cold_int_liver) <- psp_liver * (cold_v_liver / vv_liver - cold_int_liver / vi_liver) +
      k_recycling_endosome * cold_endo_liver + koff * liver_cold_bound -
      kon / vi_liver * liver_target_unbound * cold_int_liver +
      lam_ex * pb_int_liver + lam_bi * bis_int_liver
    d/dt(liver_pb_bound) <- -koff * liver_pb_bound + kon / vi_liver * liver_target_unbound * pb_int_liver -
      kint * liver_pb_bound - kdecay_pb212 * liver_pb_bound
    d/dt(liver_bis_bound) <- -koff * liver_bis_bound + kon / vi_liver * liver_target_unbound * bis_int_liver -
      kint * liver_bis_bound +
      lam_gr * liver_pb_bound - lam_bi * liver_bis_bound
    d/dt(liver_cold_bound) <- -koff * liver_cold_bound + kon / vi_liver * liver_target_unbound * cold_int_liver -
      kint * liver_cold_bound +
      lam_ex * liver_pb_bound + lam_bi * liver_bis_bound
    d/dt(pb_endo_liver) <- kint * liver_pb_bound - k_recycling_endosome * pb_endo_liver - ksort * pb_endo_liver -
      kdecay_pb212 * pb_endo_liver
    d/dt(bis_endo_liver) <- kint * liver_bis_bound - k_recycling_endosome * bis_endo_liver - ksort * bis_endo_liver +
      lam_gr * pb_endo_liver - lam_bi * bis_endo_liver
    d/dt(bi_endo_liver) <- kup_liver * bi_int_liver + lam_ex * pb_endo_liver - lam_bi * bi_endo_liver
    d/dt(tl_endo_liver) <- kdecay_bi212_alpha * (bis_endo_liver + bi_endo_liver) - kdecay_tl208 * tl_endo_liver
    d/dt(cold_endo_liver) <- kint * liver_cold_bound - k_recycling_endosome * cold_endo_liver - ksort * cold_endo_liver +
      lam_ex * pb_endo_liver + lam_bi * bis_endo_liver
    d/dt(pb_sort_liver) <- ksort * pb_endo_liver - krel_liver * pb_sort_liver - kdecay_pb212 * pb_sort_liver
    d/dt(bis_sort_liver) <- ksort * bis_endo_liver - krel_liver * bis_sort_liver +
      lam_gr * pb_sort_liver - lam_bi * bis_sort_liver
    d/dt(bi_sort_liver) <- lam_ex * pb_sort_liver - lam_bi * bi_sort_liver
    d/dt(tl_sort_liver) <- kdecay_bi212_alpha * (bis_sort_liver + bi_sort_liver) - kdecay_tl208 * tl_sort_liver
    d/dt(cold_sort_liver) <- ksort * cold_endo_liver - krel_liver * cold_sort_liver +
      lam_ex * pb_sort_liver + lam_bi * bis_sort_liver
    # ---- spleen (sst2-expressing) ----
    d/dt(pb_v_spleen) <- qp_spleen * pb_art / vv_art -
      qp_spleen * pb_v_spleen / vv_spleen +
      psp_spleen * (pb_int_spleen / vi_spleen - pb_v_spleen / vv_spleen) -
      kdecay_pb212 * pb_v_spleen
    d/dt(bis_v_spleen) <- qp_spleen * bis_art / vv_art -
      qp_spleen * bis_v_spleen / vv_spleen +
      psp_spleen * (bis_int_spleen / vi_spleen - bis_v_spleen / vv_spleen) +
      lam_gr * pb_v_spleen - lam_bi * bis_v_spleen
    d/dt(bi_v_spleen) <- qp_spleen * bi_art / vv_art -
      qp_spleen * bi_v_spleen / vv_spleen +
      psf_spleen * (bi_int_spleen / vi_spleen - bi_v_spleen / vv_spleen) +
      kdiss_hwpp * bihwpp_v_spleen - kass_hwpp * bi_v_spleen +
      kdiss_rbc * birbc_v_spleen - kass_rbc * bi_v_spleen -
      lam_bi * bi_v_spleen + lam_ex * pb_v_spleen
    d/dt(bihwpp_v_spleen) <- qp_spleen * bihwpp_art / vv_art -
      qp_spleen * bihwpp_v_spleen / vv_spleen +
      kass_hwpp * bi_v_spleen - kdiss_hwpp * bihwpp_v_spleen - lam_bi * bihwpp_v_spleen
    d/dt(birbc_v_spleen) <- qr_spleen * birbc_art / vr_art -
      qr_spleen * birbc_v_spleen / vr_spleen +
      kass_rbc * bi_v_spleen - kdiss_rbc * birbc_v_spleen - lam_bi * birbc_v_spleen
    d/dt(tl_v_spleen) <- qp_spleen * tl_art / vv_art -
      qp_spleen * tl_v_spleen / vv_spleen +
      psf_spleen * (tl_int_spleen / vi_spleen - tl_v_spleen / vv_spleen) +
      kdecay_bi212_alpha * (bis_v_spleen + bi_v_spleen + bihwpp_v_spleen + birbc_v_spleen) - kdecay_tl208 * tl_v_spleen
    d/dt(cold_v_spleen) <- qp_spleen * cold_art / vv_art -
      qp_spleen * cold_v_spleen / vv_spleen +
      psp_spleen * (cold_int_spleen / vi_spleen - cold_v_spleen / vv_spleen) +
      lam_ex * pb_v_spleen + lam_bi * bis_v_spleen
    d/dt(pb_int_spleen) <- psp_spleen * (pb_v_spleen / vv_spleen - pb_int_spleen / vi_spleen) +
      k_recycling_endosome * pb_endo_spleen + koff * spleen_pb_bound -
      kon / vi_spleen * spleen_target_unbound * pb_int_spleen -
      kdecay_pb212 * pb_int_spleen
    d/dt(bis_int_spleen) <- psp_spleen * (bis_v_spleen / vv_spleen - bis_int_spleen / vi_spleen) +
      k_recycling_endosome * bis_endo_spleen + koff * spleen_bis_bound -
      kon / vi_spleen * spleen_target_unbound * bis_int_spleen +
      lam_gr * pb_int_spleen - lam_bi * bis_int_spleen
    d/dt(bi_int_spleen) <- psf_spleen * (bi_v_spleen / vv_spleen - bi_int_spleen / vi_spleen) -
      kup_spleen * bi_int_spleen - lam_bi * bi_int_spleen + lam_ex * (pb_int_spleen + spleen_pb_bound)
    d/dt(tl_int_spleen) <- psf_spleen * (tl_v_spleen / vv_spleen - tl_int_spleen / vi_spleen) +
      kdecay_bi212_alpha * (bis_int_spleen + bi_int_spleen + spleen_bis_bound) - kdecay_tl208 * tl_int_spleen
    d/dt(cold_int_spleen) <- psp_spleen * (cold_v_spleen / vv_spleen - cold_int_spleen / vi_spleen) +
      k_recycling_endosome * cold_endo_spleen + koff * spleen_cold_bound -
      kon / vi_spleen * spleen_target_unbound * cold_int_spleen +
      lam_ex * pb_int_spleen + lam_bi * bis_int_spleen
    d/dt(spleen_pb_bound) <- -koff * spleen_pb_bound + kon / vi_spleen * spleen_target_unbound * pb_int_spleen -
      kint * spleen_pb_bound - kdecay_pb212 * spleen_pb_bound
    d/dt(spleen_bis_bound) <- -koff * spleen_bis_bound + kon / vi_spleen * spleen_target_unbound * bis_int_spleen -
      kint * spleen_bis_bound +
      lam_gr * spleen_pb_bound - lam_bi * spleen_bis_bound
    d/dt(spleen_cold_bound) <- -koff * spleen_cold_bound + kon / vi_spleen * spleen_target_unbound * cold_int_spleen -
      kint * spleen_cold_bound +
      lam_ex * spleen_pb_bound + lam_bi * spleen_bis_bound
    d/dt(pb_endo_spleen) <- kint * spleen_pb_bound - k_recycling_endosome * pb_endo_spleen - ksort * pb_endo_spleen -
      kdecay_pb212 * pb_endo_spleen
    d/dt(bis_endo_spleen) <- kint * spleen_bis_bound - k_recycling_endosome * bis_endo_spleen - ksort * bis_endo_spleen +
      lam_gr * pb_endo_spleen - lam_bi * bis_endo_spleen
    d/dt(bi_endo_spleen) <- kup_spleen * bi_int_spleen + lam_ex * pb_endo_spleen - lam_bi * bi_endo_spleen
    d/dt(tl_endo_spleen) <- kdecay_bi212_alpha * (bis_endo_spleen + bi_endo_spleen) - kdecay_tl208 * tl_endo_spleen
    d/dt(cold_endo_spleen) <- kint * spleen_cold_bound - k_recycling_endosome * cold_endo_spleen - ksort * cold_endo_spleen +
      lam_ex * pb_endo_spleen + lam_bi * bis_endo_spleen
    d/dt(pb_sort_spleen) <- ksort * pb_endo_spleen - krel_spleen * pb_sort_spleen - kdecay_pb212 * pb_sort_spleen
    d/dt(bis_sort_spleen) <- ksort * bis_endo_spleen - krel_spleen * bis_sort_spleen +
      lam_gr * pb_sort_spleen - lam_bi * bis_sort_spleen
    d/dt(bi_sort_spleen) <- lam_ex * pb_sort_spleen - lam_bi * bi_sort_spleen
    d/dt(tl_sort_spleen) <- kdecay_bi212_alpha * (bis_sort_spleen + bi_sort_spleen) - kdecay_tl208 * tl_sort_spleen
    d/dt(cold_sort_spleen) <- ksort * cold_endo_spleen - krel_spleen * cold_sort_spleen +
      lam_ex * pb_sort_spleen + lam_bi * bis_sort_spleen
    # ---- pancreas (sst2-expressing) ----
    d/dt(pb_v_pancreas) <- qp_pancreas * pb_art / vv_art -
      qp_pancreas * pb_v_pancreas / vv_pancreas +
      psp_pancreas * (pb_int_pancreas / vi_pancreas - pb_v_pancreas / vv_pancreas) -
      kdecay_pb212 * pb_v_pancreas
    d/dt(bis_v_pancreas) <- qp_pancreas * bis_art / vv_art -
      qp_pancreas * bis_v_pancreas / vv_pancreas +
      psp_pancreas * (bis_int_pancreas / vi_pancreas - bis_v_pancreas / vv_pancreas) +
      lam_gr * pb_v_pancreas - lam_bi * bis_v_pancreas
    d/dt(bi_v_pancreas) <- qp_pancreas * bi_art / vv_art -
      qp_pancreas * bi_v_pancreas / vv_pancreas +
      psf_pancreas * (bi_int_pancreas / vi_pancreas - bi_v_pancreas / vv_pancreas) +
      kdiss_hwpp * bihwpp_v_pancreas - kass_hwpp * bi_v_pancreas +
      kdiss_rbc * birbc_v_pancreas - kass_rbc * bi_v_pancreas -
      lam_bi * bi_v_pancreas + lam_ex * pb_v_pancreas
    d/dt(bihwpp_v_pancreas) <- qp_pancreas * bihwpp_art / vv_art -
      qp_pancreas * bihwpp_v_pancreas / vv_pancreas +
      kass_hwpp * bi_v_pancreas - kdiss_hwpp * bihwpp_v_pancreas - lam_bi * bihwpp_v_pancreas
    d/dt(birbc_v_pancreas) <- qr_pancreas * birbc_art / vr_art -
      qr_pancreas * birbc_v_pancreas / vr_pancreas +
      kass_rbc * bi_v_pancreas - kdiss_rbc * birbc_v_pancreas - lam_bi * birbc_v_pancreas
    d/dt(tl_v_pancreas) <- qp_pancreas * tl_art / vv_art -
      qp_pancreas * tl_v_pancreas / vv_pancreas +
      psf_pancreas * (tl_int_pancreas / vi_pancreas - tl_v_pancreas / vv_pancreas) +
      kdecay_bi212_alpha * (bis_v_pancreas + bi_v_pancreas + bihwpp_v_pancreas + birbc_v_pancreas) - kdecay_tl208 * tl_v_pancreas
    d/dt(cold_v_pancreas) <- qp_pancreas * cold_art / vv_art -
      qp_pancreas * cold_v_pancreas / vv_pancreas +
      psp_pancreas * (cold_int_pancreas / vi_pancreas - cold_v_pancreas / vv_pancreas) +
      lam_ex * pb_v_pancreas + lam_bi * bis_v_pancreas
    d/dt(pb_int_pancreas) <- psp_pancreas * (pb_v_pancreas / vv_pancreas - pb_int_pancreas / vi_pancreas) +
      k_recycling_endosome * pb_endo_pancreas + koff * pancreas_pb_bound -
      kon / vi_pancreas * pancreas_target_unbound * pb_int_pancreas -
      kdecay_pb212 * pb_int_pancreas
    d/dt(bis_int_pancreas) <- psp_pancreas * (bis_v_pancreas / vv_pancreas - bis_int_pancreas / vi_pancreas) +
      k_recycling_endosome * bis_endo_pancreas + koff * pancreas_bis_bound -
      kon / vi_pancreas * pancreas_target_unbound * bis_int_pancreas +
      lam_gr * pb_int_pancreas - lam_bi * bis_int_pancreas
    d/dt(bi_int_pancreas) <- psf_pancreas * (bi_v_pancreas / vv_pancreas - bi_int_pancreas / vi_pancreas) -
      kup_pancreas * bi_int_pancreas - lam_bi * bi_int_pancreas + lam_ex * (pb_int_pancreas + pancreas_pb_bound)
    d/dt(tl_int_pancreas) <- psf_pancreas * (tl_v_pancreas / vv_pancreas - tl_int_pancreas / vi_pancreas) +
      kdecay_bi212_alpha * (bis_int_pancreas + bi_int_pancreas + pancreas_bis_bound) - kdecay_tl208 * tl_int_pancreas
    d/dt(cold_int_pancreas) <- psp_pancreas * (cold_v_pancreas / vv_pancreas - cold_int_pancreas / vi_pancreas) +
      k_recycling_endosome * cold_endo_pancreas + koff * pancreas_cold_bound -
      kon / vi_pancreas * pancreas_target_unbound * cold_int_pancreas +
      lam_ex * pb_int_pancreas + lam_bi * bis_int_pancreas
    d/dt(pancreas_pb_bound) <- -koff * pancreas_pb_bound + kon / vi_pancreas * pancreas_target_unbound * pb_int_pancreas -
      kint * pancreas_pb_bound - kdecay_pb212 * pancreas_pb_bound
    d/dt(pancreas_bis_bound) <- -koff * pancreas_bis_bound + kon / vi_pancreas * pancreas_target_unbound * bis_int_pancreas -
      kint * pancreas_bis_bound +
      lam_gr * pancreas_pb_bound - lam_bi * pancreas_bis_bound
    d/dt(pancreas_cold_bound) <- -koff * pancreas_cold_bound + kon / vi_pancreas * pancreas_target_unbound * cold_int_pancreas -
      kint * pancreas_cold_bound +
      lam_ex * pancreas_pb_bound + lam_bi * pancreas_bis_bound
    d/dt(pb_endo_pancreas) <- kint * pancreas_pb_bound - k_recycling_endosome * pb_endo_pancreas - ksort * pb_endo_pancreas -
      kdecay_pb212 * pb_endo_pancreas
    d/dt(bis_endo_pancreas) <- kint * pancreas_bis_bound - k_recycling_endosome * bis_endo_pancreas - ksort * bis_endo_pancreas +
      lam_gr * pb_endo_pancreas - lam_bi * bis_endo_pancreas
    d/dt(bi_endo_pancreas) <- kup_pancreas * bi_int_pancreas + lam_ex * pb_endo_pancreas - lam_bi * bi_endo_pancreas
    d/dt(tl_endo_pancreas) <- kdecay_bi212_alpha * (bis_endo_pancreas + bi_endo_pancreas) - kdecay_tl208 * tl_endo_pancreas
    d/dt(cold_endo_pancreas) <- kint * pancreas_cold_bound - k_recycling_endosome * cold_endo_pancreas - ksort * cold_endo_pancreas +
      lam_ex * pb_endo_pancreas + lam_bi * bis_endo_pancreas
    d/dt(pb_sort_pancreas) <- ksort * pb_endo_pancreas - krel_pancreas * pb_sort_pancreas - kdecay_pb212 * pb_sort_pancreas
    d/dt(bis_sort_pancreas) <- ksort * bis_endo_pancreas - krel_pancreas * bis_sort_pancreas +
      lam_gr * pb_sort_pancreas - lam_bi * bis_sort_pancreas
    d/dt(bi_sort_pancreas) <- lam_ex * pb_sort_pancreas - lam_bi * bi_sort_pancreas
    d/dt(tl_sort_pancreas) <- kdecay_bi212_alpha * (bis_sort_pancreas + bi_sort_pancreas) - kdecay_tl208 * tl_sort_pancreas
    d/dt(cold_sort_pancreas) <- ksort * cold_endo_pancreas - krel_pancreas * cold_sort_pancreas +
      lam_ex * pb_sort_pancreas + lam_bi * bis_sort_pancreas
    # ---- gi (sst2-expressing) ----
    d/dt(pb_v_gi) <- qp_gi * pb_art / vv_art -
      qp_gi * pb_v_gi / vv_gi +
      psp_gi * (pb_int_gi / vi_gi - pb_v_gi / vv_gi) -
      kdecay_pb212 * pb_v_gi
    d/dt(bis_v_gi) <- qp_gi * bis_art / vv_art -
      qp_gi * bis_v_gi / vv_gi +
      psp_gi * (bis_int_gi / vi_gi - bis_v_gi / vv_gi) +
      lam_gr * pb_v_gi - lam_bi * bis_v_gi
    d/dt(bi_v_gi) <- qp_gi * bi_art / vv_art -
      qp_gi * bi_v_gi / vv_gi +
      psf_gi * (bi_int_gi / vi_gi - bi_v_gi / vv_gi) +
      kdiss_hwpp * bihwpp_v_gi - kass_hwpp * bi_v_gi +
      kdiss_rbc * birbc_v_gi - kass_rbc * bi_v_gi -
      lam_bi * bi_v_gi + lam_ex * pb_v_gi
    d/dt(bihwpp_v_gi) <- qp_gi * bihwpp_art / vv_art -
      qp_gi * bihwpp_v_gi / vv_gi +
      kass_hwpp * bi_v_gi - kdiss_hwpp * bihwpp_v_gi - lam_bi * bihwpp_v_gi
    d/dt(birbc_v_gi) <- qr_gi * birbc_art / vr_art -
      qr_gi * birbc_v_gi / vr_gi +
      kass_rbc * bi_v_gi - kdiss_rbc * birbc_v_gi - lam_bi * birbc_v_gi
    d/dt(tl_v_gi) <- qp_gi * tl_art / vv_art -
      qp_gi * tl_v_gi / vv_gi +
      psf_gi * (tl_int_gi / vi_gi - tl_v_gi / vv_gi) +
      kdecay_bi212_alpha * (bis_v_gi + bi_v_gi + bihwpp_v_gi + birbc_v_gi) - kdecay_tl208 * tl_v_gi
    d/dt(cold_v_gi) <- qp_gi * cold_art / vv_art -
      qp_gi * cold_v_gi / vv_gi +
      psp_gi * (cold_int_gi / vi_gi - cold_v_gi / vv_gi) +
      lam_ex * pb_v_gi + lam_bi * bis_v_gi
    d/dt(pb_int_gi) <- psp_gi * (pb_v_gi / vv_gi - pb_int_gi / vi_gi) +
      k_recycling_endosome * pb_endo_gi + koff * gi_pb_bound -
      kon / vi_gi * gi_target_unbound * pb_int_gi -
      kdecay_pb212 * pb_int_gi
    d/dt(bis_int_gi) <- psp_gi * (bis_v_gi / vv_gi - bis_int_gi / vi_gi) +
      k_recycling_endosome * bis_endo_gi + koff * gi_bis_bound -
      kon / vi_gi * gi_target_unbound * bis_int_gi +
      lam_gr * pb_int_gi - lam_bi * bis_int_gi
    d/dt(bi_int_gi) <- psf_gi * (bi_v_gi / vv_gi - bi_int_gi / vi_gi) -
      kup_gi * bi_int_gi - lam_bi * bi_int_gi + lam_ex * (pb_int_gi + gi_pb_bound)
    d/dt(tl_int_gi) <- psf_gi * (tl_v_gi / vv_gi - tl_int_gi / vi_gi) +
      kdecay_bi212_alpha * (bis_int_gi + bi_int_gi + gi_bis_bound) - kdecay_tl208 * tl_int_gi
    d/dt(cold_int_gi) <- psp_gi * (cold_v_gi / vv_gi - cold_int_gi / vi_gi) +
      k_recycling_endosome * cold_endo_gi + koff * gi_cold_bound -
      kon / vi_gi * gi_target_unbound * cold_int_gi +
      lam_ex * pb_int_gi + lam_bi * bis_int_gi
    d/dt(gi_pb_bound) <- -koff * gi_pb_bound + kon / vi_gi * gi_target_unbound * pb_int_gi -
      kint * gi_pb_bound - kdecay_pb212 * gi_pb_bound
    d/dt(gi_bis_bound) <- -koff * gi_bis_bound + kon / vi_gi * gi_target_unbound * bis_int_gi -
      kint * gi_bis_bound +
      lam_gr * gi_pb_bound - lam_bi * gi_bis_bound
    d/dt(gi_cold_bound) <- -koff * gi_cold_bound + kon / vi_gi * gi_target_unbound * cold_int_gi -
      kint * gi_cold_bound +
      lam_ex * gi_pb_bound + lam_bi * gi_bis_bound
    d/dt(pb_endo_gi) <- kint * gi_pb_bound - k_recycling_endosome * pb_endo_gi - ksort * pb_endo_gi -
      kdecay_pb212 * pb_endo_gi
    d/dt(bis_endo_gi) <- kint * gi_bis_bound - k_recycling_endosome * bis_endo_gi - ksort * bis_endo_gi +
      lam_gr * pb_endo_gi - lam_bi * bis_endo_gi
    d/dt(bi_endo_gi) <- kup_gi * bi_int_gi + lam_ex * pb_endo_gi - lam_bi * bi_endo_gi
    d/dt(tl_endo_gi) <- kdecay_bi212_alpha * (bis_endo_gi + bi_endo_gi) - kdecay_tl208 * tl_endo_gi
    d/dt(cold_endo_gi) <- kint * gi_cold_bound - k_recycling_endosome * cold_endo_gi - ksort * cold_endo_gi +
      lam_ex * pb_endo_gi + lam_bi * bis_endo_gi
    d/dt(pb_sort_gi) <- ksort * pb_endo_gi - krel_gi * pb_sort_gi - kdecay_pb212 * pb_sort_gi
    d/dt(bis_sort_gi) <- ksort * bis_endo_gi - krel_gi * bis_sort_gi +
      lam_gr * pb_sort_gi - lam_bi * bis_sort_gi
    d/dt(bi_sort_gi) <- lam_ex * pb_sort_gi - lam_bi * bi_sort_gi
    d/dt(tl_sort_gi) <- kdecay_bi212_alpha * (bis_sort_gi + bi_sort_gi) - kdecay_tl208 * tl_sort_gi
    d/dt(cold_sort_gi) <- ksort * cold_endo_gi - krel_gi * cold_sort_gi +
      lam_ex * pb_sort_gi + lam_bi * bis_sort_gi
    # ---- adrenal (sst2-expressing) ----
    d/dt(pb_v_adrenal) <- qp_adrenal * pb_art / vv_art -
      qp_adrenal * pb_v_adrenal / vv_adrenal +
      psp_adrenal * (pb_int_adrenal / vi_adrenal - pb_v_adrenal / vv_adrenal) -
      kdecay_pb212 * pb_v_adrenal
    d/dt(bis_v_adrenal) <- qp_adrenal * bis_art / vv_art -
      qp_adrenal * bis_v_adrenal / vv_adrenal +
      psp_adrenal * (bis_int_adrenal / vi_adrenal - bis_v_adrenal / vv_adrenal) +
      lam_gr * pb_v_adrenal - lam_bi * bis_v_adrenal
    d/dt(bi_v_adrenal) <- qp_adrenal * bi_art / vv_art -
      qp_adrenal * bi_v_adrenal / vv_adrenal +
      psf_adrenal * (bi_int_adrenal / vi_adrenal - bi_v_adrenal / vv_adrenal) +
      kdiss_hwpp * bihwpp_v_adrenal - kass_hwpp * bi_v_adrenal +
      kdiss_rbc * birbc_v_adrenal - kass_rbc * bi_v_adrenal -
      lam_bi * bi_v_adrenal + lam_ex * pb_v_adrenal
    d/dt(bihwpp_v_adrenal) <- qp_adrenal * bihwpp_art / vv_art -
      qp_adrenal * bihwpp_v_adrenal / vv_adrenal +
      kass_hwpp * bi_v_adrenal - kdiss_hwpp * bihwpp_v_adrenal - lam_bi * bihwpp_v_adrenal
    d/dt(birbc_v_adrenal) <- qr_adrenal * birbc_art / vr_art -
      qr_adrenal * birbc_v_adrenal / vr_adrenal +
      kass_rbc * bi_v_adrenal - kdiss_rbc * birbc_v_adrenal - lam_bi * birbc_v_adrenal
    d/dt(tl_v_adrenal) <- qp_adrenal * tl_art / vv_art -
      qp_adrenal * tl_v_adrenal / vv_adrenal +
      psf_adrenal * (tl_int_adrenal / vi_adrenal - tl_v_adrenal / vv_adrenal) +
      kdecay_bi212_alpha * (bis_v_adrenal + bi_v_adrenal + bihwpp_v_adrenal + birbc_v_adrenal) - kdecay_tl208 * tl_v_adrenal
    d/dt(cold_v_adrenal) <- qp_adrenal * cold_art / vv_art -
      qp_adrenal * cold_v_adrenal / vv_adrenal +
      psp_adrenal * (cold_int_adrenal / vi_adrenal - cold_v_adrenal / vv_adrenal) +
      lam_ex * pb_v_adrenal + lam_bi * bis_v_adrenal
    d/dt(pb_int_adrenal) <- psp_adrenal * (pb_v_adrenal / vv_adrenal - pb_int_adrenal / vi_adrenal) +
      k_recycling_endosome * pb_endo_adrenal + koff * adrenal_pb_bound -
      kon / vi_adrenal * adrenal_target_unbound * pb_int_adrenal -
      kdecay_pb212 * pb_int_adrenal
    d/dt(bis_int_adrenal) <- psp_adrenal * (bis_v_adrenal / vv_adrenal - bis_int_adrenal / vi_adrenal) +
      k_recycling_endosome * bis_endo_adrenal + koff * adrenal_bis_bound -
      kon / vi_adrenal * adrenal_target_unbound * bis_int_adrenal +
      lam_gr * pb_int_adrenal - lam_bi * bis_int_adrenal
    d/dt(bi_int_adrenal) <- psf_adrenal * (bi_v_adrenal / vv_adrenal - bi_int_adrenal / vi_adrenal) -
      kup_adrenal * bi_int_adrenal - lam_bi * bi_int_adrenal + lam_ex * (pb_int_adrenal + adrenal_pb_bound)
    d/dt(tl_int_adrenal) <- psf_adrenal * (tl_v_adrenal / vv_adrenal - tl_int_adrenal / vi_adrenal) +
      kdecay_bi212_alpha * (bis_int_adrenal + bi_int_adrenal + adrenal_bis_bound) - kdecay_tl208 * tl_int_adrenal
    d/dt(cold_int_adrenal) <- psp_adrenal * (cold_v_adrenal / vv_adrenal - cold_int_adrenal / vi_adrenal) +
      k_recycling_endosome * cold_endo_adrenal + koff * adrenal_cold_bound -
      kon / vi_adrenal * adrenal_target_unbound * cold_int_adrenal +
      lam_ex * pb_int_adrenal + lam_bi * bis_int_adrenal
    d/dt(adrenal_pb_bound) <- -koff * adrenal_pb_bound + kon / vi_adrenal * adrenal_target_unbound * pb_int_adrenal -
      kint * adrenal_pb_bound - kdecay_pb212 * adrenal_pb_bound
    d/dt(adrenal_bis_bound) <- -koff * adrenal_bis_bound + kon / vi_adrenal * adrenal_target_unbound * bis_int_adrenal -
      kint * adrenal_bis_bound +
      lam_gr * adrenal_pb_bound - lam_bi * adrenal_bis_bound
    d/dt(adrenal_cold_bound) <- -koff * adrenal_cold_bound + kon / vi_adrenal * adrenal_target_unbound * cold_int_adrenal -
      kint * adrenal_cold_bound +
      lam_ex * adrenal_pb_bound + lam_bi * adrenal_bis_bound
    d/dt(pb_endo_adrenal) <- kint * adrenal_pb_bound - k_recycling_endosome * pb_endo_adrenal - ksort * pb_endo_adrenal -
      kdecay_pb212 * pb_endo_adrenal
    d/dt(bis_endo_adrenal) <- kint * adrenal_bis_bound - k_recycling_endosome * bis_endo_adrenal - ksort * bis_endo_adrenal +
      lam_gr * pb_endo_adrenal - lam_bi * bis_endo_adrenal
    d/dt(bi_endo_adrenal) <- kup_adrenal * bi_int_adrenal + lam_ex * pb_endo_adrenal - lam_bi * bi_endo_adrenal
    d/dt(tl_endo_adrenal) <- kdecay_bi212_alpha * (bis_endo_adrenal + bi_endo_adrenal) - kdecay_tl208 * tl_endo_adrenal
    d/dt(cold_endo_adrenal) <- kint * adrenal_cold_bound - k_recycling_endosome * cold_endo_adrenal - ksort * cold_endo_adrenal +
      lam_ex * pb_endo_adrenal + lam_bi * bis_endo_adrenal
    d/dt(pb_sort_adrenal) <- ksort * pb_endo_adrenal - krel_adrenal * pb_sort_adrenal - kdecay_pb212 * pb_sort_adrenal
    d/dt(bis_sort_adrenal) <- ksort * bis_endo_adrenal - krel_adrenal * bis_sort_adrenal +
      lam_gr * pb_sort_adrenal - lam_bi * bis_sort_adrenal
    d/dt(bi_sort_adrenal) <- lam_ex * pb_sort_adrenal - lam_bi * bi_sort_adrenal
    d/dt(tl_sort_adrenal) <- kdecay_bi212_alpha * (bis_sort_adrenal + bi_sort_adrenal) - kdecay_tl208 * tl_sort_adrenal
    d/dt(cold_sort_adrenal) <- ksort * cold_endo_adrenal - krel_adrenal * cold_sort_adrenal +
      lam_ex * pb_sort_adrenal + lam_bi * bis_sort_adrenal
    # ---- lung (sst2-expressing) ----
    d/dt(pb_v_lung) <- qp_lung * pb_ven / vv_ven -
      qp_lung * pb_v_lung / vv_lung +
      psp_lung * (pb_int_lung / vi_lung - pb_v_lung / vv_lung) -
      kdecay_pb212 * pb_v_lung
    d/dt(bis_v_lung) <- qp_lung * bis_ven / vv_ven -
      qp_lung * bis_v_lung / vv_lung +
      psp_lung * (bis_int_lung / vi_lung - bis_v_lung / vv_lung) +
      lam_gr * pb_v_lung - lam_bi * bis_v_lung
    d/dt(bi_v_lung) <- qp_lung * bi_ven / vv_ven -
      qp_lung * bi_v_lung / vv_lung +
      psf_lung * (bi_int_lung / vi_lung - bi_v_lung / vv_lung) +
      kdiss_hwpp * bihwpp_v_lung - kass_hwpp * bi_v_lung +
      kdiss_rbc * birbc_v_lung - kass_rbc * bi_v_lung -
      lam_bi * bi_v_lung + lam_ex * pb_v_lung
    d/dt(bihwpp_v_lung) <- qp_lung * bihwpp_ven / vv_ven -
      qp_lung * bihwpp_v_lung / vv_lung +
      kass_hwpp * bi_v_lung - kdiss_hwpp * bihwpp_v_lung - lam_bi * bihwpp_v_lung
    d/dt(birbc_v_lung) <- qr_lung * birbc_ven / vr_ven -
      qr_lung * birbc_v_lung / vr_lung +
      kass_rbc * bi_v_lung - kdiss_rbc * birbc_v_lung - lam_bi * birbc_v_lung
    d/dt(tl_v_lung) <- qp_lung * tl_ven / vv_ven -
      qp_lung * tl_v_lung / vv_lung +
      psf_lung * (tl_int_lung / vi_lung - tl_v_lung / vv_lung) +
      kdecay_bi212_alpha * (bis_v_lung + bi_v_lung + bihwpp_v_lung + birbc_v_lung) - kdecay_tl208 * tl_v_lung
    d/dt(cold_v_lung) <- qp_lung * cold_ven / vv_ven -
      qp_lung * cold_v_lung / vv_lung +
      psp_lung * (cold_int_lung / vi_lung - cold_v_lung / vv_lung) +
      lam_ex * pb_v_lung + lam_bi * bis_v_lung
    d/dt(pb_int_lung) <- psp_lung * (pb_v_lung / vv_lung - pb_int_lung / vi_lung) +
      k_recycling_endosome * pb_endo_lung + koff * lung_pb_bound -
      kon / vi_lung * lung_target_unbound * pb_int_lung -
      kdecay_pb212 * pb_int_lung
    d/dt(bis_int_lung) <- psp_lung * (bis_v_lung / vv_lung - bis_int_lung / vi_lung) +
      k_recycling_endosome * bis_endo_lung + koff * lung_bis_bound -
      kon / vi_lung * lung_target_unbound * bis_int_lung +
      lam_gr * pb_int_lung - lam_bi * bis_int_lung
    d/dt(bi_int_lung) <- psf_lung * (bi_v_lung / vv_lung - bi_int_lung / vi_lung) -
      kup_lung * bi_int_lung - lam_bi * bi_int_lung + lam_ex * (pb_int_lung + lung_pb_bound)
    d/dt(tl_int_lung) <- psf_lung * (tl_v_lung / vv_lung - tl_int_lung / vi_lung) +
      kdecay_bi212_alpha * (bis_int_lung + bi_int_lung + lung_bis_bound) - kdecay_tl208 * tl_int_lung
    d/dt(cold_int_lung) <- psp_lung * (cold_v_lung / vv_lung - cold_int_lung / vi_lung) +
      k_recycling_endosome * cold_endo_lung + koff * lung_cold_bound -
      kon / vi_lung * lung_target_unbound * cold_int_lung +
      lam_ex * pb_int_lung + lam_bi * bis_int_lung
    d/dt(lung_pb_bound) <- -koff * lung_pb_bound + kon / vi_lung * lung_target_unbound * pb_int_lung -
      kint * lung_pb_bound - kdecay_pb212 * lung_pb_bound
    d/dt(lung_bis_bound) <- -koff * lung_bis_bound + kon / vi_lung * lung_target_unbound * bis_int_lung -
      kint * lung_bis_bound +
      lam_gr * lung_pb_bound - lam_bi * lung_bis_bound
    d/dt(lung_cold_bound) <- -koff * lung_cold_bound + kon / vi_lung * lung_target_unbound * cold_int_lung -
      kint * lung_cold_bound +
      lam_ex * lung_pb_bound + lam_bi * lung_bis_bound
    d/dt(pb_endo_lung) <- kint * lung_pb_bound - k_recycling_endosome * pb_endo_lung - ksort * pb_endo_lung -
      kdecay_pb212 * pb_endo_lung
    d/dt(bis_endo_lung) <- kint * lung_bis_bound - k_recycling_endosome * bis_endo_lung - ksort * bis_endo_lung +
      lam_gr * pb_endo_lung - lam_bi * bis_endo_lung
    d/dt(bi_endo_lung) <- kup_lung * bi_int_lung + lam_ex * pb_endo_lung - lam_bi * bi_endo_lung
    d/dt(tl_endo_lung) <- kdecay_bi212_alpha * (bis_endo_lung + bi_endo_lung) - kdecay_tl208 * tl_endo_lung
    d/dt(cold_endo_lung) <- kint * lung_cold_bound - k_recycling_endosome * cold_endo_lung - ksort * cold_endo_lung +
      lam_ex * pb_endo_lung + lam_bi * bis_endo_lung
    d/dt(pb_sort_lung) <- ksort * pb_endo_lung - krel_lung * pb_sort_lung - kdecay_pb212 * pb_sort_lung
    d/dt(bis_sort_lung) <- ksort * bis_endo_lung - krel_lung * bis_sort_lung +
      lam_gr * pb_sort_lung - lam_bi * bis_sort_lung
    d/dt(bi_sort_lung) <- lam_ex * pb_sort_lung - lam_bi * bi_sort_lung
    d/dt(tl_sort_lung) <- kdecay_bi212_alpha * (bis_sort_lung + bi_sort_lung) - kdecay_tl208 * tl_sort_lung
    d/dt(cold_sort_lung) <- ksort * cold_endo_lung - krel_lung * cold_sort_lung +
      lam_ex * pb_sort_lung + lam_bi * bis_sort_lung
    # ---- kidney: vascular, receptor-bound, endosomal and sorting ----
    d/dt(pb_v_kidney) <- qp_kidney * pb_art / vv_art -
      qp_kidney * pb_v_kidney / vv_kidney +
      k_recycling_endosome * pb_endo_kidney + koff * kidney_pb_bound -
      kon / vv_kidney * kidney_target_unbound * pb_v_kidney -
      gfr * ratio_sieving_peptide * pb_v_kidney / vv_kidney -
      kdecay_pb212 * pb_v_kidney
    d/dt(bis_v_kidney) <- qp_kidney * bis_art / vv_art -
      qp_kidney * bis_v_kidney / vv_kidney +
      k_recycling_endosome * bis_endo_kidney + koff * kidney_bis_bound -
      kon / vv_kidney * kidney_target_unbound * bis_v_kidney -
      gfr * ratio_sieving_peptide * bis_v_kidney / vv_kidney +
      lam_gr * pb_v_kidney - lam_bi * bis_v_kidney
    d/dt(bi_v_kidney) <- qp_kidney * bi_art / vv_art -
      qp_kidney * bi_v_kidney / vv_kidney -
      gfr * ratio_sieving_free_radionuclide * bi_v_kidney / vv_kidney +
      lam_ex * kidney_pb_bound +
      kdiss_hwpp * bihwpp_v_kidney - kass_hwpp * bi_v_kidney +
      kdiss_rbc * birbc_v_kidney - kass_rbc * bi_v_kidney -
      lam_bi * bi_v_kidney + lam_ex * pb_v_kidney
    d/dt(bihwpp_v_kidney) <- qp_kidney * bihwpp_art / vv_art -
      qp_kidney * bihwpp_v_kidney / vv_kidney +
      kass_hwpp * bi_v_kidney - kdiss_hwpp * bihwpp_v_kidney - lam_bi * bihwpp_v_kidney
    d/dt(birbc_v_kidney) <- qr_kidney * birbc_art / vr_art -
      qr_kidney * birbc_v_kidney / vr_kidney +
      kass_rbc * bi_v_kidney - kdiss_rbc * birbc_v_kidney - lam_bi * birbc_v_kidney
    d/dt(tl_v_kidney) <- qp_kidney * tl_art / vv_art -
      qp_kidney * tl_v_kidney / vv_kidney -
      gfr * ratio_sieving_free_radionuclide * tl_v_kidney / vv_kidney +
      kdecay_bi212_alpha * kidney_bis_bound +
      kdecay_bi212_alpha * (bis_v_kidney + bi_v_kidney + bihwpp_v_kidney + birbc_v_kidney) - kdecay_tl208 * tl_v_kidney
    d/dt(cold_v_kidney) <- qp_kidney * cold_art / vv_art -
      qp_kidney * cold_v_kidney / vv_kidney +
      k_recycling_endosome * cold_endo_kidney + koff * kidney_cold_bound -
      kon / vv_kidney * kidney_target_unbound * cold_v_kidney -
      gfr * ratio_sieving_peptide * cold_v_kidney / vv_kidney +
      lam_ex * pb_v_kidney + lam_bi * bis_v_kidney
    d/dt(kidney_pb_bound) <- -koff * kidney_pb_bound + kon / vv_kidney * kidney_target_unbound * pb_v_kidney -
      kint * kidney_pb_bound - kdecay_pb212 * kidney_pb_bound
    d/dt(kidney_bis_bound) <- -koff * kidney_bis_bound + kon / vv_kidney * kidney_target_unbound * bis_v_kidney -
      kint * kidney_bis_bound +
      lam_gr * kidney_pb_bound - lam_bi * kidney_bis_bound
    d/dt(kidney_cold_bound) <- -koff * kidney_cold_bound + kon / vv_kidney * kidney_target_unbound * cold_v_kidney -
      kint * kidney_cold_bound +
      lam_ex * kidney_pb_bound + lam_bi * kidney_bis_bound
    d/dt(pb_endo_kidney) <- kint * kidney_pb_bound - k_recycling_endosome * pb_endo_kidney - ksort * pb_endo_kidney -
      kdecay_pb212 * pb_endo_kidney
    d/dt(bis_endo_kidney) <- kint * kidney_bis_bound - k_recycling_endosome * bis_endo_kidney - ksort * bis_endo_kidney +
      lam_gr * pb_endo_kidney - lam_bi * bis_endo_kidney
    d/dt(bi_endo_kidney) <- lam_ex * pb_endo_kidney - lam_bi * bi_endo_kidney
    d/dt(tl_endo_kidney) <- kdecay_bi212_alpha * (bis_endo_kidney + bi_endo_kidney) - kdecay_tl208 * tl_endo_kidney
    d/dt(cold_endo_kidney) <- kint * kidney_cold_bound - k_recycling_endosome * cold_endo_kidney - ksort * cold_endo_kidney +
      lam_ex * pb_endo_kidney + lam_bi * bis_endo_kidney
    d/dt(pb_sort_kidney) <- ksort * pb_endo_kidney - krel_kidney * pb_sort_kidney - kdecay_pb212 * pb_sort_kidney
    d/dt(bis_sort_kidney) <- ksort * bis_endo_kidney - krel_kidney * bis_sort_kidney +
      lam_gr * pb_sort_kidney - lam_bi * bis_sort_kidney
    d/dt(bi_sort_kidney) <- lam_ex * pb_sort_kidney - lam_bi * bi_sort_kidney
    d/dt(tl_sort_kidney) <- kdecay_bi212_alpha * (bis_sort_kidney + bi_sort_kidney) - kdecay_tl208 * tl_sort_kidney
    d/dt(cold_sort_kidney) <- ksort * cold_endo_kidney - krel_kidney * cold_sort_kidney +
      lam_ex * pb_sort_kidney + lam_bi * bis_sort_kidney
    # Proximal tubule (Eqs 51-55): filtered peptide and free nuclides;
    # a fraction f_exc leaves to the urine, the rest is taken up
    # non-specifically (peptide) or by the tubular cells (free 212Bi).
    d/dt(pb_tub_kidney) <- gfr * ratio_sieving_peptide * pb_v_kidney / vv_kidney -
      gfr * ratio_sieving_peptide * fexc_p * pb_tub_kidney / v_kidney_proximal_tubule - kendo_kidney * pb_tub_kidney -
      kdecay_pb212 * pb_tub_kidney
    d/dt(bis_tub_kidney) <- gfr * ratio_sieving_peptide * bis_v_kidney / vv_kidney -
      gfr * ratio_sieving_peptide * fexc_p * bis_tub_kidney / v_kidney_proximal_tubule - kendo_kidney * bis_tub_kidney +
      lam_gr * pb_tub_kidney - lam_bi * bis_tub_kidney
    d/dt(bi_tub_kidney) <- gfr * ratio_sieving_free_radionuclide * bi_v_kidney / vv_kidney -
      gfr * ratio_sieving_free_radionuclide * fexc_f * bi_tub_kidney / v_kidney_proximal_tubule - kup_kidney * bi_tub_kidney +
      lam_ex * pb_tub_kidney - lam_bi * bi_tub_kidney
    d/dt(tl_tub_kidney) <- gfr * ratio_sieving_free_radionuclide * tl_v_kidney / vv_kidney -
      gfr * ratio_sieving_free_radionuclide * fexc_f * tl_tub_kidney / v_kidney_proximal_tubule +
      kdecay_bi212_alpha * (bis_tub_kidney + bi_tub_kidney) - kdecay_tl208 * tl_tub_kidney
    d/dt(cold_tub_kidney) <- gfr * ratio_sieving_peptide * cold_v_kidney / vv_kidney -
      gfr * ratio_sieving_peptide * fexc_p * cold_tub_kidney / v_kidney_proximal_tubule - kendo_kidney * cold_tub_kidney +
      lam_ex * pb_tub_kidney + lam_bi * bis_tub_kidney
    # Renal non-specific uptake compartment (Eqs 56-59)
    d/dt(pb_nsp_kidney) <- kendo_kidney * pb_tub_kidney - kdecay_pb212 * pb_nsp_kidney
    d/dt(bis_nsp_kidney) <- kendo_kidney * bis_tub_kidney + lam_gr * pb_nsp_kidney -
      lam_bi * bis_nsp_kidney
    d/dt(bi_nsp_kidney) <- kup_kidney * bi_tub_kidney + lam_ex * pb_nsp_kidney -
      lam_bi * bi_nsp_kidney
    d/dt(tl_nsp_kidney) <- kdecay_bi212_alpha * (bis_nsp_kidney + bi_nsp_kidney) - kdecay_tl208 * tl_nsp_kidney
    d/dt(cold_nsp_kidney) <- kendo_kidney * cold_tub_kidney + lam_ex * pb_nsp_kidney +
      lam_bi * bis_nsp_kidney
    # Urinary excretion (Eqs 60-64); cumulative amounts, decaying in place
    d/dt(pb_exc_kidney) <- gfr * ratio_sieving_peptide * fexc_p * pb_tub_kidney / v_kidney_proximal_tubule - kdecay_pb212 * pb_exc_kidney
    d/dt(bis_exc_kidney) <- gfr * ratio_sieving_peptide * fexc_p * bis_tub_kidney / v_kidney_proximal_tubule +
      lam_gr * pb_exc_kidney - lam_bi * bis_exc_kidney
    d/dt(bi_exc_kidney) <- gfr * ratio_sieving_free_radionuclide * fexc_f * bi_tub_kidney / v_kidney_proximal_tubule +
      lam_ex * pb_exc_kidney - lam_bi * bi_exc_kidney
    d/dt(tl_exc_kidney) <- gfr * ratio_sieving_free_radionuclide * fexc_f * tl_tub_kidney / v_kidney_proximal_tubule +
      kdecay_bi212_alpha * (bis_exc_kidney + bi_exc_kidney) - kdecay_tl208 * tl_exc_kidney
    d/dt(cold_exc_kidney) <- gfr * ratio_sieving_peptide * fexc_p * cold_tub_kidney / v_kidney_proximal_tubule +
      lam_ex * pb_exc_kidney + lam_bi * bis_exc_kidney
    # ---- muscle (no sst2) ----
    d/dt(pb_v_muscle) <- qp_muscle * pb_art / vv_art -
      qp_muscle * pb_v_muscle / vv_muscle +
      psp_muscle * (pb_int_muscle / vi_muscle - pb_v_muscle / vv_muscle) -
      kdecay_pb212 * pb_v_muscle
    d/dt(bis_v_muscle) <- qp_muscle * bis_art / vv_art -
      qp_muscle * bis_v_muscle / vv_muscle +
      psp_muscle * (bis_int_muscle / vi_muscle - bis_v_muscle / vv_muscle) +
      lam_gr * pb_v_muscle - lam_bi * bis_v_muscle
    d/dt(bi_v_muscle) <- qp_muscle * bi_art / vv_art -
      qp_muscle * bi_v_muscle / vv_muscle +
      psf_muscle * (bi_int_muscle / vi_muscle - bi_v_muscle / vv_muscle) +
      kdiss_hwpp * bihwpp_v_muscle - kass_hwpp * bi_v_muscle +
      kdiss_rbc * birbc_v_muscle - kass_rbc * bi_v_muscle -
      lam_bi * bi_v_muscle + lam_ex * pb_v_muscle
    d/dt(bihwpp_v_muscle) <- qp_muscle * bihwpp_art / vv_art -
      qp_muscle * bihwpp_v_muscle / vv_muscle +
      kass_hwpp * bi_v_muscle - kdiss_hwpp * bihwpp_v_muscle - lam_bi * bihwpp_v_muscle
    d/dt(birbc_v_muscle) <- qr_muscle * birbc_art / vr_art -
      qr_muscle * birbc_v_muscle / vr_muscle +
      kass_rbc * bi_v_muscle - kdiss_rbc * birbc_v_muscle - lam_bi * birbc_v_muscle
    d/dt(tl_v_muscle) <- qp_muscle * tl_art / vv_art -
      qp_muscle * tl_v_muscle / vv_muscle +
      psf_muscle * (tl_int_muscle / vi_muscle - tl_v_muscle / vv_muscle) +
      kdecay_bi212_alpha * (bis_v_muscle + bi_v_muscle + bihwpp_v_muscle + birbc_v_muscle) - kdecay_tl208 * tl_v_muscle
    d/dt(cold_v_muscle) <- qp_muscle * cold_art / vv_art -
      qp_muscle * cold_v_muscle / vv_muscle +
      psp_muscle * (cold_int_muscle / vi_muscle - cold_v_muscle / vv_muscle) +
      lam_ex * pb_v_muscle + lam_bi * bis_v_muscle
    d/dt(pb_int_muscle) <- psp_muscle * (pb_v_muscle / vv_muscle - pb_int_muscle / vi_muscle) -
      kdecay_pb212 * pb_int_muscle
    d/dt(bis_int_muscle) <- psp_muscle * (bis_v_muscle / vv_muscle - bis_int_muscle / vi_muscle) +
      lam_gr * pb_int_muscle - lam_bi * bis_int_muscle
    d/dt(bi_int_muscle) <- psf_muscle * (bi_v_muscle / vv_muscle - bi_int_muscle / vi_muscle) -
      kup_muscle * bi_int_muscle - lam_bi * bi_int_muscle + lam_ex * pb_int_muscle
    d/dt(tl_int_muscle) <- psf_muscle * (tl_v_muscle / vv_muscle - tl_int_muscle / vi_muscle) +
      kdecay_bi212_alpha * (bis_int_muscle + bi_int_muscle) - kdecay_tl208 * tl_int_muscle
    d/dt(cold_int_muscle) <- psp_muscle * (cold_v_muscle / vv_muscle - cold_int_muscle / vi_muscle) +
      lam_ex * pb_int_muscle + lam_bi * bis_int_muscle
    d/dt(bi_cell_muscle) <- kup_muscle * bi_int_muscle - lam_bi * bi_cell_muscle
    d/dt(tl_cell_muscle) <- kdecay_bi212_alpha * bi_cell_muscle - kdecay_tl208 * tl_cell_muscle
    # ---- skin (no sst2) ----
    d/dt(pb_v_skin) <- qp_skin * pb_art / vv_art -
      qp_skin * pb_v_skin / vv_skin +
      psp_skin * (pb_int_skin / vi_skin - pb_v_skin / vv_skin) -
      kdecay_pb212 * pb_v_skin
    d/dt(bis_v_skin) <- qp_skin * bis_art / vv_art -
      qp_skin * bis_v_skin / vv_skin +
      psp_skin * (bis_int_skin / vi_skin - bis_v_skin / vv_skin) +
      lam_gr * pb_v_skin - lam_bi * bis_v_skin
    d/dt(bi_v_skin) <- qp_skin * bi_art / vv_art -
      qp_skin * bi_v_skin / vv_skin +
      psf_skin * (bi_int_skin / vi_skin - bi_v_skin / vv_skin) +
      kdiss_hwpp * bihwpp_v_skin - kass_hwpp * bi_v_skin +
      kdiss_rbc * birbc_v_skin - kass_rbc * bi_v_skin -
      lam_bi * bi_v_skin + lam_ex * pb_v_skin
    d/dt(bihwpp_v_skin) <- qp_skin * bihwpp_art / vv_art -
      qp_skin * bihwpp_v_skin / vv_skin +
      kass_hwpp * bi_v_skin - kdiss_hwpp * bihwpp_v_skin - lam_bi * bihwpp_v_skin
    d/dt(birbc_v_skin) <- qr_skin * birbc_art / vr_art -
      qr_skin * birbc_v_skin / vr_skin +
      kass_rbc * bi_v_skin - kdiss_rbc * birbc_v_skin - lam_bi * birbc_v_skin
    d/dt(tl_v_skin) <- qp_skin * tl_art / vv_art -
      qp_skin * tl_v_skin / vv_skin +
      psf_skin * (tl_int_skin / vi_skin - tl_v_skin / vv_skin) +
      kdecay_bi212_alpha * (bis_v_skin + bi_v_skin + bihwpp_v_skin + birbc_v_skin) - kdecay_tl208 * tl_v_skin
    d/dt(cold_v_skin) <- qp_skin * cold_art / vv_art -
      qp_skin * cold_v_skin / vv_skin +
      psp_skin * (cold_int_skin / vi_skin - cold_v_skin / vv_skin) +
      lam_ex * pb_v_skin + lam_bi * bis_v_skin
    d/dt(pb_int_skin) <- psp_skin * (pb_v_skin / vv_skin - pb_int_skin / vi_skin) -
      kdecay_pb212 * pb_int_skin
    d/dt(bis_int_skin) <- psp_skin * (bis_v_skin / vv_skin - bis_int_skin / vi_skin) +
      lam_gr * pb_int_skin - lam_bi * bis_int_skin
    d/dt(bi_int_skin) <- psf_skin * (bi_v_skin / vv_skin - bi_int_skin / vi_skin) -
      kup_skin * bi_int_skin - lam_bi * bi_int_skin + lam_ex * pb_int_skin
    d/dt(tl_int_skin) <- psf_skin * (tl_v_skin / vv_skin - tl_int_skin / vi_skin) +
      kdecay_bi212_alpha * (bis_int_skin + bi_int_skin) - kdecay_tl208 * tl_int_skin
    d/dt(cold_int_skin) <- psp_skin * (cold_v_skin / vv_skin - cold_int_skin / vi_skin) +
      lam_ex * pb_int_skin + lam_bi * bis_int_skin
    d/dt(bi_cell_skin) <- kup_skin * bi_int_skin - lam_bi * bi_cell_skin
    d/dt(tl_cell_skin) <- kdecay_bi212_alpha * bi_cell_skin - kdecay_tl208 * tl_cell_skin
    # ---- heart (no sst2) ----
    d/dt(pb_v_heart) <- qp_heart * pb_art / vv_art -
      qp_heart * pb_v_heart / vv_heart +
      psp_heart * (pb_int_heart / vi_heart - pb_v_heart / vv_heart) -
      kdecay_pb212 * pb_v_heart
    d/dt(bis_v_heart) <- qp_heart * bis_art / vv_art -
      qp_heart * bis_v_heart / vv_heart +
      psp_heart * (bis_int_heart / vi_heart - bis_v_heart / vv_heart) +
      lam_gr * pb_v_heart - lam_bi * bis_v_heart
    d/dt(bi_v_heart) <- qp_heart * bi_art / vv_art -
      qp_heart * bi_v_heart / vv_heart +
      psf_heart * (bi_int_heart / vi_heart - bi_v_heart / vv_heart) +
      kdiss_hwpp * bihwpp_v_heart - kass_hwpp * bi_v_heart +
      kdiss_rbc * birbc_v_heart - kass_rbc * bi_v_heart -
      lam_bi * bi_v_heart + lam_ex * pb_v_heart
    d/dt(bihwpp_v_heart) <- qp_heart * bihwpp_art / vv_art -
      qp_heart * bihwpp_v_heart / vv_heart +
      kass_hwpp * bi_v_heart - kdiss_hwpp * bihwpp_v_heart - lam_bi * bihwpp_v_heart
    d/dt(birbc_v_heart) <- qr_heart * birbc_art / vr_art -
      qr_heart * birbc_v_heart / vr_heart +
      kass_rbc * bi_v_heart - kdiss_rbc * birbc_v_heart - lam_bi * birbc_v_heart
    d/dt(tl_v_heart) <- qp_heart * tl_art / vv_art -
      qp_heart * tl_v_heart / vv_heart +
      psf_heart * (tl_int_heart / vi_heart - tl_v_heart / vv_heart) +
      kdecay_bi212_alpha * (bis_v_heart + bi_v_heart + bihwpp_v_heart + birbc_v_heart) - kdecay_tl208 * tl_v_heart
    d/dt(cold_v_heart) <- qp_heart * cold_art / vv_art -
      qp_heart * cold_v_heart / vv_heart +
      psp_heart * (cold_int_heart / vi_heart - cold_v_heart / vv_heart) +
      lam_ex * pb_v_heart + lam_bi * bis_v_heart
    d/dt(pb_int_heart) <- psp_heart * (pb_v_heart / vv_heart - pb_int_heart / vi_heart) -
      kdecay_pb212 * pb_int_heart
    d/dt(bis_int_heart) <- psp_heart * (bis_v_heart / vv_heart - bis_int_heart / vi_heart) +
      lam_gr * pb_int_heart - lam_bi * bis_int_heart
    d/dt(bi_int_heart) <- psf_heart * (bi_v_heart / vv_heart - bi_int_heart / vi_heart) -
      kup_heart * bi_int_heart - lam_bi * bi_int_heart + lam_ex * pb_int_heart
    d/dt(tl_int_heart) <- psf_heart * (tl_v_heart / vv_heart - tl_int_heart / vi_heart) +
      kdecay_bi212_alpha * (bis_int_heart + bi_int_heart) - kdecay_tl208 * tl_int_heart
    d/dt(cold_int_heart) <- psp_heart * (cold_v_heart / vv_heart - cold_int_heart / vi_heart) +
      lam_ex * pb_int_heart + lam_bi * bis_int_heart
    d/dt(bi_cell_heart) <- kup_heart * bi_int_heart - lam_bi * bi_cell_heart
    d/dt(tl_cell_heart) <- kdecay_bi212_alpha * bi_cell_heart - kdecay_tl208 * tl_cell_heart
    # ---- bone (no sst2) ----
    d/dt(pb_v_bone) <- qp_bone * pb_art / vv_art -
      qp_bone * pb_v_bone / vv_bone +
      psp_bone * (pb_int_bone / vi_bone - pb_v_bone / vv_bone) -
      kdecay_pb212 * pb_v_bone
    d/dt(bis_v_bone) <- qp_bone * bis_art / vv_art -
      qp_bone * bis_v_bone / vv_bone +
      psp_bone * (bis_int_bone / vi_bone - bis_v_bone / vv_bone) +
      lam_gr * pb_v_bone - lam_bi * bis_v_bone
    d/dt(bi_v_bone) <- qp_bone * bi_art / vv_art -
      qp_bone * bi_v_bone / vv_bone +
      psf_bone * (bi_int_bone / vi_bone - bi_v_bone / vv_bone) +
      kdiss_hwpp * bihwpp_v_bone - kass_hwpp * bi_v_bone +
      kdiss_rbc * birbc_v_bone - kass_rbc * bi_v_bone -
      lam_bi * bi_v_bone + lam_ex * pb_v_bone
    d/dt(bihwpp_v_bone) <- qp_bone * bihwpp_art / vv_art -
      qp_bone * bihwpp_v_bone / vv_bone +
      kass_hwpp * bi_v_bone - kdiss_hwpp * bihwpp_v_bone - lam_bi * bihwpp_v_bone
    d/dt(birbc_v_bone) <- qr_bone * birbc_art / vr_art -
      qr_bone * birbc_v_bone / vr_bone +
      kass_rbc * bi_v_bone - kdiss_rbc * birbc_v_bone - lam_bi * birbc_v_bone
    d/dt(tl_v_bone) <- qp_bone * tl_art / vv_art -
      qp_bone * tl_v_bone / vv_bone +
      psf_bone * (tl_int_bone / vi_bone - tl_v_bone / vv_bone) +
      kdecay_bi212_alpha * (bis_v_bone + bi_v_bone + bihwpp_v_bone + birbc_v_bone) - kdecay_tl208 * tl_v_bone
    d/dt(cold_v_bone) <- qp_bone * cold_art / vv_art -
      qp_bone * cold_v_bone / vv_bone +
      psp_bone * (cold_int_bone / vi_bone - cold_v_bone / vv_bone) +
      lam_ex * pb_v_bone + lam_bi * bis_v_bone
    d/dt(pb_int_bone) <- psp_bone * (pb_v_bone / vv_bone - pb_int_bone / vi_bone) -
      kdecay_pb212 * pb_int_bone
    d/dt(bis_int_bone) <- psp_bone * (bis_v_bone / vv_bone - bis_int_bone / vi_bone) +
      lam_gr * pb_int_bone - lam_bi * bis_int_bone
    d/dt(bi_int_bone) <- psf_bone * (bi_v_bone / vv_bone - bi_int_bone / vi_bone) -
      kup_bone * bi_int_bone - lam_bi * bi_int_bone + lam_ex * pb_int_bone
    d/dt(tl_int_bone) <- psf_bone * (tl_v_bone / vv_bone - tl_int_bone / vi_bone) +
      kdecay_bi212_alpha * (bis_int_bone + bi_int_bone) - kdecay_tl208 * tl_int_bone
    d/dt(cold_int_bone) <- psp_bone * (cold_v_bone / vv_bone - cold_int_bone / vi_bone) +
      lam_ex * pb_int_bone + lam_bi * bis_int_bone
    d/dt(bi_cell_bone) <- kup_bone * bi_int_bone - lam_bi * bi_cell_bone
    d/dt(tl_cell_bone) <- kdecay_bi212_alpha * bi_cell_bone - kdecay_tl208 * tl_cell_bone
    # ---- fat (no sst2) ----
    d/dt(pb_v_fat) <- qp_fat * pb_art / vv_art -
      qp_fat * pb_v_fat / vv_fat +
      psp_fat * (pb_int_fat / vi_fat - pb_v_fat / vv_fat) -
      kdecay_pb212 * pb_v_fat
    d/dt(bis_v_fat) <- qp_fat * bis_art / vv_art -
      qp_fat * bis_v_fat / vv_fat +
      psp_fat * (bis_int_fat / vi_fat - bis_v_fat / vv_fat) +
      lam_gr * pb_v_fat - lam_bi * bis_v_fat
    d/dt(bi_v_fat) <- qp_fat * bi_art / vv_art -
      qp_fat * bi_v_fat / vv_fat +
      psf_fat * (bi_int_fat / vi_fat - bi_v_fat / vv_fat) +
      kdiss_hwpp * bihwpp_v_fat - kass_hwpp * bi_v_fat +
      kdiss_rbc * birbc_v_fat - kass_rbc * bi_v_fat -
      lam_bi * bi_v_fat + lam_ex * pb_v_fat
    d/dt(bihwpp_v_fat) <- qp_fat * bihwpp_art / vv_art -
      qp_fat * bihwpp_v_fat / vv_fat +
      kass_hwpp * bi_v_fat - kdiss_hwpp * bihwpp_v_fat - lam_bi * bihwpp_v_fat
    d/dt(birbc_v_fat) <- qr_fat * birbc_art / vr_art -
      qr_fat * birbc_v_fat / vr_fat +
      kass_rbc * bi_v_fat - kdiss_rbc * birbc_v_fat - lam_bi * birbc_v_fat
    d/dt(tl_v_fat) <- qp_fat * tl_art / vv_art -
      qp_fat * tl_v_fat / vv_fat +
      psf_fat * (tl_int_fat / vi_fat - tl_v_fat / vv_fat) +
      kdecay_bi212_alpha * (bis_v_fat + bi_v_fat + bihwpp_v_fat + birbc_v_fat) - kdecay_tl208 * tl_v_fat
    d/dt(cold_v_fat) <- qp_fat * cold_art / vv_art -
      qp_fat * cold_v_fat / vv_fat +
      psp_fat * (cold_int_fat / vi_fat - cold_v_fat / vv_fat) +
      lam_ex * pb_v_fat + lam_bi * bis_v_fat
    d/dt(pb_int_fat) <- psp_fat * (pb_v_fat / vv_fat - pb_int_fat / vi_fat) -
      kdecay_pb212 * pb_int_fat
    d/dt(bis_int_fat) <- psp_fat * (bis_v_fat / vv_fat - bis_int_fat / vi_fat) +
      lam_gr * pb_int_fat - lam_bi * bis_int_fat
    d/dt(bi_int_fat) <- psf_fat * (bi_v_fat / vv_fat - bi_int_fat / vi_fat) -
      kup_fat * bi_int_fat - lam_bi * bi_int_fat + lam_ex * pb_int_fat
    d/dt(tl_int_fat) <- psf_fat * (tl_v_fat / vv_fat - tl_int_fat / vi_fat) +
      kdecay_bi212_alpha * (bis_int_fat + bi_int_fat) - kdecay_tl208 * tl_int_fat
    d/dt(cold_int_fat) <- psp_fat * (cold_v_fat / vv_fat - cold_int_fat / vi_fat) +
      lam_ex * pb_int_fat + lam_bi * bis_int_fat
    d/dt(bi_cell_fat) <- kup_fat * bi_int_fat - lam_bi * bi_cell_fat
    d/dt(tl_cell_fat) <- kdecay_bi212_alpha * bi_cell_fat - kdecay_tl208 * tl_cell_fat
    # ---- rb (no sst2) ----
    d/dt(pb_v_rb) <- qp_rb * pb_art / vv_art -
      qp_rb * pb_v_rb / vv_rb +
      psp_rb * (pb_int_rb / vi_rb - pb_v_rb / vv_rb) -
      kdecay_pb212 * pb_v_rb
    d/dt(bis_v_rb) <- qp_rb * bis_art / vv_art -
      qp_rb * bis_v_rb / vv_rb +
      psp_rb * (bis_int_rb / vi_rb - bis_v_rb / vv_rb) +
      lam_gr * pb_v_rb - lam_bi * bis_v_rb
    d/dt(bi_v_rb) <- qp_rb * bi_art / vv_art -
      qp_rb * bi_v_rb / vv_rb +
      psf_rb * (bi_int_rb / vi_rb - bi_v_rb / vv_rb) +
      kdiss_hwpp * bihwpp_v_rb - kass_hwpp * bi_v_rb +
      kdiss_rbc * birbc_v_rb - kass_rbc * bi_v_rb -
      lam_bi * bi_v_rb + lam_ex * pb_v_rb
    d/dt(bihwpp_v_rb) <- qp_rb * bihwpp_art / vv_art -
      qp_rb * bihwpp_v_rb / vv_rb +
      kass_hwpp * bi_v_rb - kdiss_hwpp * bihwpp_v_rb - lam_bi * bihwpp_v_rb
    d/dt(birbc_v_rb) <- qr_rb * birbc_art / vr_art -
      qr_rb * birbc_v_rb / vr_rb +
      kass_rbc * bi_v_rb - kdiss_rbc * birbc_v_rb - lam_bi * birbc_v_rb
    d/dt(tl_v_rb) <- qp_rb * tl_art / vv_art -
      qp_rb * tl_v_rb / vv_rb +
      psf_rb * (tl_int_rb / vi_rb - tl_v_rb / vv_rb) +
      kdecay_bi212_alpha * (bis_v_rb + bi_v_rb + bihwpp_v_rb + birbc_v_rb) - kdecay_tl208 * tl_v_rb
    d/dt(cold_v_rb) <- qp_rb * cold_art / vv_art -
      qp_rb * cold_v_rb / vv_rb +
      psp_rb * (cold_int_rb / vi_rb - cold_v_rb / vv_rb) +
      lam_ex * pb_v_rb + lam_bi * bis_v_rb
    d/dt(pb_int_rb) <- psp_rb * (pb_v_rb / vv_rb - pb_int_rb / vi_rb) -
      kdecay_pb212 * pb_int_rb
    d/dt(bis_int_rb) <- psp_rb * (bis_v_rb / vv_rb - bis_int_rb / vi_rb) +
      lam_gr * pb_int_rb - lam_bi * bis_int_rb
    d/dt(bi_int_rb) <- psf_rb * (bi_v_rb / vv_rb - bi_int_rb / vi_rb) -
      kup_rb * bi_int_rb - lam_bi * bi_int_rb + lam_ex * pb_int_rb
    d/dt(tl_int_rb) <- psf_rb * (tl_v_rb / vv_rb - tl_int_rb / vi_rb) +
      kdecay_bi212_alpha * (bis_int_rb + bi_int_rb) - kdecay_tl208 * tl_int_rb
    d/dt(cold_int_rb) <- psp_rb * (cold_v_rb / vv_rb - cold_int_rb / vi_rb) +
      lam_ex * pb_int_rb + lam_bi * bis_int_rb
    d/dt(bi_cell_rb) <- kup_rb * bi_int_rb - lam_bi * bi_cell_rb
    d/dt(tl_cell_rb) <- kdecay_bi212_alpha * bi_cell_rb - kdecay_tl208 * tl_cell_rb

    # =====================================================================
    # 4. Outputs. <x>tot_<tissue> are tissue amounts (nmol) of 212Pb-peptide
    #    (pbtot), 212Bi-peptide (bistot), free 212Bi in any form (bitot) and
    #    208Tl (tltot), summed over every sub-compartment of the tissue
    #    (kidney excludes the urine). cpb_<tissue> = pbtot / tissue mass
    #    (nmol/g): divided by the injected 212Pb-peptide amount and times
    #    100 it is the non-decay-corrected %ID/g of 212Pb that Table S2
    #    reports. The brain is vascular-only and at arterial concentration.
    # =====================================================================
    tumor_pb_total <- pb_v_tumor + pb_int_tumor + tumor_pb_bound + pb_endo_tumor +
      pb_sort_tumor
    tumor_bis_total <- bis_v_tumor + bis_int_tumor + tumor_bis_bound + bis_endo_tumor +
      bis_sort_tumor
    tumor_bi_total <- bi_v_tumor + bihwpp_v_tumor + birbc_v_tumor + bi_int_tumor +
      bi_endo_tumor + bi_sort_tumor
    tumor_tl_total <- tl_v_tumor + tl_int_tumor + tl_endo_tumor + tl_sort_tumor
    cpb_tumor <- tumor_pb_total / (v_tumor * 1000)
    kidney_pb_total <- pb_v_kidney + kidney_pb_bound + pb_endo_kidney + pb_sort_kidney +
      pb_tub_kidney + pb_nsp_kidney
    kidney_bis_total <- bis_v_kidney + kidney_bis_bound + bis_endo_kidney + bis_sort_kidney +
      bis_tub_kidney + bis_nsp_kidney
    kidney_bi_total <- bi_v_kidney + bihwpp_v_kidney + birbc_v_kidney + bi_endo_kidney +
      bi_sort_kidney + bi_tub_kidney + bi_nsp_kidney
    kidney_tl_total <- tl_v_kidney + tl_endo_kidney + tl_sort_kidney + tl_tub_kidney +
      tl_nsp_kidney
    cpb_kidney <- kidney_pb_total / (v_kidney_total * 1000)
    liver_pb_total <- pb_v_liver + pb_int_liver + liver_pb_bound + pb_endo_liver +
      pb_sort_liver
    liver_bis_total <- bis_v_liver + bis_int_liver + liver_bis_bound + bis_endo_liver +
      bis_sort_liver
    liver_bi_total <- bi_v_liver + bihwpp_v_liver + birbc_v_liver + bi_int_liver +
      bi_endo_liver + bi_sort_liver
    liver_tl_total <- tl_v_liver + tl_int_liver + tl_endo_liver + tl_sort_liver
    cpb_liver <- liver_pb_total / (v_liver_total * 1000)
    spleen_pb_total <- pb_v_spleen + pb_int_spleen + spleen_pb_bound + pb_endo_spleen +
      pb_sort_spleen
    spleen_bis_total <- bis_v_spleen + bis_int_spleen + spleen_bis_bound + bis_endo_spleen +
      bis_sort_spleen
    spleen_bi_total <- bi_v_spleen + bihwpp_v_spleen + birbc_v_spleen + bi_int_spleen +
      bi_endo_spleen + bi_sort_spleen
    spleen_tl_total <- tl_v_spleen + tl_int_spleen + tl_endo_spleen + tl_sort_spleen
    cpb_spleen <- spleen_pb_total / (v_spleen_total * 1000)
    pancreas_pb_total <- pb_v_pancreas + pb_int_pancreas + pancreas_pb_bound +
      pb_endo_pancreas + pb_sort_pancreas
    pancreas_bis_total <- bis_v_pancreas + bis_int_pancreas + pancreas_bis_bound +
      bis_endo_pancreas + bis_sort_pancreas
    pancreas_bi_total <- bi_v_pancreas + bihwpp_v_pancreas + birbc_v_pancreas +
      bi_int_pancreas + bi_endo_pancreas + bi_sort_pancreas
    pancreas_tl_total <- tl_v_pancreas + tl_int_pancreas + tl_endo_pancreas +
      tl_sort_pancreas
    cpb_pancreas <- pancreas_pb_total / (v_pancreas_total * 1000)
    gi_pb_total <- pb_v_gi + pb_int_gi + gi_pb_bound + pb_endo_gi + pb_sort_gi
    gi_bis_total <- bis_v_gi + bis_int_gi + gi_bis_bound + bis_endo_gi + bis_sort_gi
    gi_bi_total <- bi_v_gi + bihwpp_v_gi + birbc_v_gi + bi_int_gi + bi_endo_gi + bi_sort_gi
    gi_tl_total <- tl_v_gi + tl_int_gi + tl_endo_gi + tl_sort_gi
    cpb_gi <- gi_pb_total / (v_gi_total * 1000)
    adrenal_pb_total <- pb_v_adrenal + pb_int_adrenal + adrenal_pb_bound + pb_endo_adrenal +
      pb_sort_adrenal
    adrenal_bis_total <- bis_v_adrenal + bis_int_adrenal + adrenal_bis_bound +
      bis_endo_adrenal + bis_sort_adrenal
    adrenal_bi_total <- bi_v_adrenal + bihwpp_v_adrenal + birbc_v_adrenal + bi_int_adrenal +
      bi_endo_adrenal + bi_sort_adrenal
    adrenal_tl_total <- tl_v_adrenal + tl_int_adrenal + tl_endo_adrenal + tl_sort_adrenal
    cpb_adrenal <- adrenal_pb_total / (v_adrenal_total * 1000)
    lung_pb_total <- pb_v_lung + pb_int_lung + lung_pb_bound + pb_endo_lung + pb_sort_lung
    lung_bis_total <- bis_v_lung + bis_int_lung + lung_bis_bound + bis_endo_lung +
      bis_sort_lung
    lung_bi_total <- bi_v_lung + bihwpp_v_lung + birbc_v_lung + bi_int_lung + bi_endo_lung +
      bi_sort_lung
    lung_tl_total <- tl_v_lung + tl_int_lung + tl_endo_lung + tl_sort_lung
    cpb_lung <- lung_pb_total / (v_lung_total * 1000)
    muscle_pb_total <- pb_v_muscle + pb_int_muscle
    muscle_bis_total <- bis_v_muscle + bis_int_muscle
    muscle_bi_total <- bi_v_muscle + bihwpp_v_muscle + birbc_v_muscle + bi_int_muscle +
      bi_cell_muscle
    muscle_tl_total <- tl_v_muscle + tl_int_muscle + tl_cell_muscle
    cpb_muscle <- muscle_pb_total / (v_muscle_total * 1000)
    skin_pb_total <- pb_v_skin + pb_int_skin
    skin_bis_total <- bis_v_skin + bis_int_skin
    skin_bi_total <- bi_v_skin + bihwpp_v_skin + birbc_v_skin + bi_int_skin + bi_cell_skin
    skin_tl_total <- tl_v_skin + tl_int_skin + tl_cell_skin
    cpb_skin <- skin_pb_total / (v_skin_total * 1000)
    heart_pb_total <- pb_v_heart + pb_int_heart
    heart_bis_total <- bis_v_heart + bis_int_heart
    heart_bi_total <- bi_v_heart + bihwpp_v_heart + birbc_v_heart + bi_int_heart +
      bi_cell_heart
    heart_tl_total <- tl_v_heart + tl_int_heart + tl_cell_heart
    cpb_heart <- heart_pb_total / (v_heart_total * 1000)
    bone_pb_total <- pb_v_bone + pb_int_bone
    bone_bis_total <- bis_v_bone + bis_int_bone
    bone_bi_total <- bi_v_bone + bihwpp_v_bone + birbc_v_bone + bi_int_bone + bi_cell_bone
    bone_tl_total <- tl_v_bone + tl_int_bone + tl_cell_bone
    cpb_bone <- bone_pb_total / (v_bone_total * 1000)
    fat_pb_total <- pb_v_fat + pb_int_fat
    fat_bis_total <- bis_v_fat + bis_int_fat
    fat_bi_total <- bi_v_fat + bihwpp_v_fat + birbc_v_fat + bi_int_fat + bi_cell_fat
    fat_tl_total <- tl_v_fat + tl_int_fat + tl_cell_fat
    cpb_fat <- fat_pb_total / (v_fat_total * 1000)
    rb_pb_total <- pb_v_rb + pb_int_rb
    rb_bis_total <- bis_v_rb + bis_int_rb
    rb_bi_total <- bi_v_rb + bihwpp_v_rb + birbc_v_rb + bi_int_rb + bi_cell_rb
    rb_tl_total <- tl_v_rb + tl_int_rb + tl_cell_rb
    cpb_rb <- rb_pb_total / (v_rb_total * 1000)
    brain_pb_total <- pb_art / vv_art * vv_brain
    brain_bis_total <- bis_art / vv_art * vv_brain
    brain_bi_total <- (bi_art + bihwpp_art) / vv_art * vv_brain + birbc_art / vr_art * vr_brain
    brain_tl_total <- tl_art / vv_art * vv_brain
    cpb_brain <- brain_pb_total / (v_brain_total * 1000)

    # Total peptide, labelled plus unlabelled, in every state. Decay only
    # moves peptide between the labelled and unlabelled systems, so this
    # equals the injected amount whenever the release rates are zero.
    peptide_total <- pb_art + bis_art + cold_art + pb_ven + bis_ven + cold_ven +
      pb_v_tumor + bis_v_tumor + cold_v_tumor + pb_int_tumor + bis_int_tumor +
      cold_int_tumor + tumor_pb_bound + tumor_bis_bound + tumor_cold_bound + pb_endo_tumor +
      bis_endo_tumor + cold_endo_tumor + pb_sort_tumor + bis_sort_tumor +
      cold_sort_tumor + pb_v_liver + bis_v_liver + cold_v_liver + pb_int_liver +
      bis_int_liver + cold_int_liver + liver_pb_bound + liver_bis_bound + liver_cold_bound +
      pb_endo_liver + bis_endo_liver + cold_endo_liver + pb_sort_liver + bis_sort_liver +
      cold_sort_liver + pb_v_spleen + bis_v_spleen + cold_v_spleen + pb_int_spleen +
      bis_int_spleen + cold_int_spleen + spleen_pb_bound + spleen_bis_bound +
      spleen_cold_bound + pb_endo_spleen + bis_endo_spleen + cold_endo_spleen +
      pb_sort_spleen + bis_sort_spleen + cold_sort_spleen + pb_v_pancreas +
      bis_v_pancreas + cold_v_pancreas + pb_int_pancreas + bis_int_pancreas +
      cold_int_pancreas + pancreas_pb_bound + pancreas_bis_bound + pancreas_cold_bound +
      pb_endo_pancreas + bis_endo_pancreas + cold_endo_pancreas + pb_sort_pancreas +
      bis_sort_pancreas + cold_sort_pancreas + pb_v_gi + bis_v_gi + cold_v_gi +
      pb_int_gi + bis_int_gi + cold_int_gi + gi_pb_bound + gi_bis_bound + gi_cold_bound +
      pb_endo_gi + bis_endo_gi + cold_endo_gi + pb_sort_gi + bis_sort_gi + cold_sort_gi +
      pb_v_adrenal + bis_v_adrenal + cold_v_adrenal + pb_int_adrenal + bis_int_adrenal +
      cold_int_adrenal + adrenal_pb_bound + adrenal_bis_bound + adrenal_cold_bound +
      pb_endo_adrenal + bis_endo_adrenal + cold_endo_adrenal + pb_sort_adrenal +
      bis_sort_adrenal + cold_sort_adrenal + pb_v_lung + bis_v_lung + cold_v_lung +
      pb_int_lung + bis_int_lung + cold_int_lung + lung_pb_bound + lung_bis_bound +
      lung_cold_bound + pb_endo_lung + bis_endo_lung + cold_endo_lung + pb_sort_lung +
      bis_sort_lung + cold_sort_lung + pb_v_kidney + bis_v_kidney + cold_v_kidney +
      kidney_pb_bound + kidney_bis_bound + kidney_cold_bound + pb_endo_kidney +
      bis_endo_kidney + cold_endo_kidney + pb_sort_kidney + bis_sort_kidney +
      cold_sort_kidney + pb_tub_kidney + bis_tub_kidney + cold_tub_kidney +
      pb_nsp_kidney + bis_nsp_kidney + cold_nsp_kidney + pb_exc_kidney + bis_exc_kidney +
      cold_exc_kidney + pb_v_muscle + bis_v_muscle + cold_v_muscle + pb_int_muscle +
      bis_int_muscle + cold_int_muscle + pb_v_skin + bis_v_skin + cold_v_skin +
      pb_int_skin + bis_int_skin + cold_int_skin + pb_v_heart + bis_v_heart +
      cold_v_heart + pb_int_heart + bis_int_heart + cold_int_heart + pb_v_bone +
      bis_v_bone + cold_v_bone + pb_int_bone + bis_int_bone + cold_int_bone + pb_v_fat +
      bis_v_fat + cold_v_fat + pb_int_fat + bis_int_fat + cold_int_fat + pb_v_rb +
      bis_v_rb + cold_v_rb + pb_int_rb + bis_int_rb + cold_int_rb
  })
}
