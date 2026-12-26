Shi_2020_methadone_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited, 9 tissue/blood compartments per analyte",
    "plus GI depot and metabolic/excretory accumulators; recoded from Berkeley",
    "Madonna 8.3.18). Human physiologically based kinetic model for oral",
    "methadone and its primary hepatic metabolite EDDP",
    "(2-ethylidene-1,5-dimethyl-3,3-diphenylpyrrolidine), developed by Shi et",
    "al. (2020, Arch Toxicol) for quantitative in vitro to in vivo",
    "extrapolation (QIVIVE) of methadone-induced QTc prolongation. Oral",
    "methadone enters the GI depot with fraction absorbed Fa = 0.88 and",
    "first-order absorption rate constant ka = 0.59 1/h into the liver, where",
    "saturable Michaelis-Menten conversion to EDDP is scaled from pooled human",
    "liver microsomal incubations (Vmaxc = 0.8156 nmol/min/mg protein,",
    "Km = 275 umol/L, MPL = 32 mg protein/g liver). Both analytes distribute",
    "across flow-limited liver, fat, lung, kidney, heart, rapidly perfused,",
    "slowly perfused, arterial blood, and venous blood compartments using",
    "Brown et al. (1997) human physiology and Berezhkovskiy tissue:blood",
    "partition coefficients. Methadone is eliminated by hepatic metabolism to",
    "EDDP and renal clearance; EDDP is eliminated by renal clearance and",
    "first-order biliary excretion from the liver. Deterministic typical-value",
    "model (no IIV, no residual error): RCLeddp and Kbile were fitted in",
    "Berkeley Madonna to steady-state EDDP blood Cmax from De Vos et al.",
    "(1995) and all remaining parameters are fixed literature, in silico, or",
    "in vitro values. Doses are entered in mg of methadone free base into",
    "depot and converted internally to umol via f(depot) = Fa / MWmet * 1000;",
    "outputs Cc (venous blood methadone), Cc_eddp (venous blood EDDP),",
    "Cheart_venous, and Cheart_venous_eddp are in ng/mL (= ug/L).",
    sep = " "
  )
  reference <- paste(
    "Shi M, Bouwmeester H, Rietjens IMCM, Strikwold M (2020).",
    "Integrating in vitro data and physiologically based kinetic",
    "modeling-facilitated reverse dosimetry to predict human cardiotoxicity",
    "of methadone. Archives of Toxicology 94(8):2809-2827.",
    "doi:10.1007/s00204-020-02766-7. PMID 32367273. PMCID PMC7395048.",
    "Model equations and full-precision parameters from Supplementary",
    "materials 2 (Berkeley Madonna code) and Tables 1-3.",
    sep = " "
  )
  vignette <- "Shi_2020_methadone"
  dosing <- "depot"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL",
    weight = "kg"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference adult body weight is 70 kg (Brown et al. 1997; Table 1 and",
        "Supplementary materials 2, BW = 70). All nine tissue and blood",
        "volumes and the scaled hepatic Vmax scale linearly with WT; cardiac",
        "output scales as 15 * WT^0.74. Evaluated against clinical studies",
        "with mean body weights of 64.7, 70, 74, and 90 kg (Table 4).",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    depot                  = list(analyte = "methadone", units = "umol", specimen = "administration site", verified = TRUE),
    a_slowly_perfused      = list(analyte = "methadone", units = "umol", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused     = list(analyte = "methadone", units = "umol", specimen = "tissue", verified = TRUE),
    a_fat                  = list(analyte = "methadone", units = "umol", specimen = "tissue", verified = TRUE),
    a_liver                = list(analyte = "methadone", units = "umol", specimen = "tissue", verified = TRUE),
    a_kidney               = list(analyte = "methadone", units = "umol", specimen = "tissue", verified = TRUE),
    a_heart                = list(analyte = "methadone", units = "umol", specimen = "tissue", verified = TRUE),
    a_lung                 = list(analyte = "methadone", units = "umol", specimen = "tissue", verified = TRUE),
    a_arterial             = list(analyte = "methadone", units = "umol", specimen = "whole blood", verified = TRUE),
    a_venous               = list(analyte = "methadone", units = "umol", specimen = "whole blood", verified = TRUE),
    a_metabolized          = list(analyte = "methadone", units = "umol", specimen = "not applicable", verified = TRUE),
    a_urine                = list(analyte = "methadone", units = "umol", specimen = "urine", verified = TRUE),
    a_slowly_perfused_eddp  = list(analyte = "EDDP", units = "umol", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused_eddp = list(analyte = "EDDP", units = "umol", specimen = "tissue", verified = TRUE),
    a_fat_eddp              = list(analyte = "EDDP", units = "umol", specimen = "tissue", verified = TRUE),
    a_liver_eddp            = list(analyte = "EDDP", units = "umol", specimen = "tissue", verified = TRUE),
    a_kidney_eddp           = list(analyte = "EDDP", units = "umol", specimen = "tissue", verified = TRUE),
    a_heart_eddp            = list(analyte = "EDDP", units = "umol", specimen = "tissue", verified = TRUE),
    a_lung_eddp             = list(analyte = "EDDP", units = "umol", specimen = "tissue", verified = TRUE),
    a_arterial_eddp         = list(analyte = "EDDP", units = "umol", specimen = "whole blood", verified = TRUE),
    a_venous_eddp           = list(analyte = "EDDP", units = "umol", specimen = "whole blood", verified = TRUE),
    a_bile_eddp             = list(analyte = "EDDP", units = "umol", specimen = "bile", verified = TRUE),
    a_urine_eddp            = list(analyte = "EDDP", units = "umol", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 4L,
    age_range = "adult (70 kg reference physiology; clinical evaluation cohorts on methadone maintenance treatment)",
    weight_range = "64.7-90 kg (study means in Table 4; 70 kg reference adult in Table 1)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Opioid-dependent patients on methadone maintenance treatment (MMT); in vitro HLM from 150 donors",
    dose_range = "57.5-100 mg/day repeated oral methadone free base (Table 4 evaluation); 20 and 200 mg/day (sensitivity analysis)",
    regions = "The Netherlands (in vitro / modeling); clinical evaluation cohorts from literature (Australia, Taiwan, Malaysia, The Netherlands)",
    notes = paste(
      "Human physiological parameters are for a 70 kg reference adult from",
      "Brown et al. (1997) (Table 1). Hepatic methadone-to-EDDP kinetics were",
      "measured in pooled human liver microsomes from 150 donors (Table 3).",
      "EDDP renal clearance (RCLeddp) and biliary excretion rate constant",
      "(Kbile) were fitted to steady-state EDDP blood Cmax in n = 20 opiate",
      "addicts receiving 57.5 mg/day methadone (De Vos et al. 1995). Methadone",
      "predictions were evaluated against four published MMT clinical studies",
      "(Table 4: Foster et al. 2000, Liu et al. 2007, Diong et al. 2014, De",
      "Vos et al. 1995). No IIV or residual error was estimated.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Brown et al. (1997), Table 1 &
    # Supplementary materials 2 (Berkeley Madonna code).
    # =====================================================================
    qc_per_kg           <- fixed(15)     ; label("Cardiac output allometric coefficient (L/h/kg^0.74)")                         # Supplementary materials 2, QC = 15 * BW^0.74 (Table 1: 347.9 L/h at 70 kg)
    e_wt_flow           <- fixed(0.74)   ; label("Allometric exponent on cardiac output (unitless)")                            # Supplementary materials 2, QC = 15 * BW^0.74 (Brown et al. 1997)

    # Tissue and blood volume fractions of body weight (L/kg). Note that
    # fv_rapidly_perfused (0.09) and fv_slowly_perfused (0.746) are the
    # top-level group fractions in the Berkeley Madonna code from which the
    # explicit organs are subtracted: VRc = 0.09 - VLc - VLuc - VKc - VHc
    # (= 0.0480) and VSc = 0.746 - VFc (= 0.5318). Total = 0.9151.
    fvol_liver            <- fixed(0.0257) ; label("Liver volume fraction of body weight (fraction)")                             # Table 1 & Supplementary materials 2, VLc = 0.0257
    fvol_fat              <- fixed(0.2142) ; label("Fat volume fraction of body weight (fraction)")                               # Table 1 & Supplementary materials 2, VFc = 0.2142
    fvol_lung             <- fixed(0.0076) ; label("Lung volume fraction of body weight (fraction)")                              # Table 1 & Supplementary materials 2, VLuc = 0.0076
    fvol_arterial         <- fixed(0.0198) ; label("Arterial blood volume fraction of body weight (fraction)")                    # Table 1 & Supplementary materials 2, VAc = 0.0198
    fvol_venous           <- fixed(0.0593) ; label("Venous blood volume fraction of body weight (fraction)")                      # Table 1 & Supplementary materials 2, VVc = 0.0593
    fvol_kidney           <- fixed(0.004)  ; label("Kidney volume fraction of body weight (fraction)")                            # Table 1 & Supplementary materials 2, VKc = 0.004
    fvol_heart            <- fixed(0.0047) ; label("Heart volume fraction of body weight (fraction)")                             # Table 1 & Supplementary materials 2, VHc = 0.0047
    fvol_rapidly_perfused <- fixed(0.09)   ; label("Rapidly-perfused group volume fraction before organ carve-out (fraction)")    # Supplementary materials 2, VRc = 0.09 - VLc - VLuc - VKc - VHc (= 0.048; Table 1 lists 0.052)
    fvol_slowly_perfused  <- fixed(0.746)  ; label("Slowly-perfused group volume fraction before fat carve-out (fraction)")       # Supplementary materials 2, VSc = 0.746 - VFc (= 0.5318; matches Table 1)

    # Blood flow fractions of cardiac output (unitless; sum = 1). As with
    # volumes, fq_rapidly_perfused (0.76) and fq_slowly_perfused (0.24) are
    # top-level group splits: QRc = 0.76 - QLc - QKc - QHc (= 0.318) and
    # QSc = 0.24 - QFc (= 0.188).
    fq_liver            <- fixed(0.227)  ; label("Liver blood flow fraction of cardiac output (fraction)")                      # Table 1 & Supplementary materials 2, QLc = 0.227
    fq_fat              <- fixed(0.052)  ; label("Fat blood flow fraction of cardiac output (fraction)")                        # Table 1 & Supplementary materials 2, QFc = 0.052
    fq_kidney           <- fixed(0.175)  ; label("Kidney blood flow fraction of cardiac output (fraction)")                     # Table 1 & Supplementary materials 2, QKc = 0.175
    fq_heart            <- fixed(0.04)   ; label("Heart blood flow fraction of cardiac output (fraction)")                      # Table 1 & Supplementary materials 2, QHc = 0.04
    fq_rapidly_perfused <- fixed(0.76)   ; label("Rapidly-perfused group blood flow fraction before organ carve-out (fraction)") # Supplementary materials 2, QRc = 0.76 - QLc - QKc - QHc (= 0.318; matches Table 1)
    fq_slowly_perfused  <- fixed(0.24)   ; label("Slowly-perfused group blood flow fraction before fat carve-out (fraction)")   # Supplementary materials 2, QSc = 0.24 - QFc (= 0.188; matches Table 1)

    # Hepatic microsomal scaling factor
    mppgl               <- fixed(32)     ; label("Liver microsomal protein yield MPL (mg/g)")                                   # Methods & Supplementary materials 2, MPL = 32 (Barter et al. 2007)

    # =====================================================================
    # Physicochemical parameters and tissue:blood partition coefficients --
    # Table 2 & Supplementary materials 2 (full precision from deposited
    # code governs over 2-decimal rounded Table 2 values).
    # =====================================================================
    mw                  <- fixed(309.4)  ; label("Methadone molecular weight (g/mol)")                                          # Supplementary materials 2, MWmet = 309.4
    mw_eddp             <- fixed(277.41) ; label("EDDP molecular weight (g/mol)")                                               # Supplementary materials 2, MWeddp = 277.41
    bpr                 <- fixed(0.70)   ; label("Methadone blood-to-plasma concentration ratio (unitless)")                    # Table 2 & Supplementary materials 2, BPr = 0.70 (Hsu et al. 2013)
    bpr_eddp            <- fixed(0.87)   ; label("EDDP blood-to-plasma concentration ratio (unitless)")                         # Table 2 & Supplementary materials 2, BPr = 0.87 (Hsu et al. 2013)

    # Methadone tissue:blood partition coefficients (Berezhkovskiy / BPr)
    lkp_liver            <- fixed(log(12.448)) ; label("Methadone liver-to-blood partition coefficient (unitless)")             # Supplementary materials 2, PLmet = 12.448 (Table 2: 12.45)
    lkp_fat              <- fixed(log(0.461))  ; label("Methadone fat-to-blood partition coefficient (unitless)")               # Supplementary materials 2, PFmet = 0.461 (Table 2: 0.46)
    lkp_rapidly_perfused <- fixed(log(12.448)) ; label("Methadone rapidly-perfused tissue-to-blood partition coefficient (unitless)") # Supplementary materials 2, PRmet = 12.448 (Table 2: 12.45)
    lkp_slowly_perfused  <- fixed(log(7.668))  ; label("Methadone slowly-perfused tissue-to-blood partition coefficient (unitless)")  # Supplementary materials 2, PSmet = 7.668 (Table 2: 7.67)
    lkp_lung             <- fixed(log(1.768))  ; label("Methadone lung-to-blood partition coefficient (unitless)")              # Supplementary materials 2, PLumet = 1.768 (Table 2: 1.77)
    lkp_kidney           <- fixed(log(7.555))  ; label("Methadone kidney-to-blood partition coefficient (unitless)")            # Supplementary materials 2, PKmet = 7.555 (Table 2: 7.56)
    lkp_heart            <- fixed(log(4.904))  ; label("Methadone heart-to-blood partition coefficient (unitless)")             # Supplementary materials 2, PHmet = 4.904 (Table 2: 4.9)

    # EDDP tissue:blood partition coefficients (Berezhkovskiy / BPr)
    lkp_liver_eddp            <- fixed(log(11.51)) ; label("EDDP liver-to-blood partition coefficient (unitless)")              # Table 2 & Supplementary materials 2, PLeddp = 11.51
    lkp_fat_eddp              <- fixed(log(0.18))  ; label("EDDP fat-to-blood partition coefficient (unitless)")                # Table 2 & Supplementary materials 2, PFeddp = 0.18
    lkp_rapidly_perfused_eddp <- fixed(log(11.51)) ; label("EDDP rapidly-perfused tissue-to-blood partition coefficient (unitless)") # Table 2 & Supplementary materials 2, PReddp = 11.51
    lkp_slowly_perfused_eddp  <- fixed(log(7.06))  ; label("EDDP slowly-perfused tissue-to-blood partition coefficient (unitless)")  # Table 2 & Supplementary materials 2, PSeddp = 7.06
    lkp_lung_eddp             <- fixed(log(1.56))  ; label("EDDP lung-to-blood partition coefficient (unitless)")               # Table 2 & Supplementary materials 2, PLueddp = 1.56
    lkp_kidney_eddp           <- fixed(log(6.95))  ; label("EDDP kidney-to-blood partition coefficient (unitless)")             # Table 2 & Supplementary materials 2, PKeddp = 6.95
    lkp_heart_eddp            <- fixed(log(4.48))  ; label("EDDP heart-to-blood partition coefficient (unitless)")              # Table 2 & Supplementary materials 2, PHeddp = 4.48

    # =====================================================================
    # Biochemical and ADME parameters -- Table 1, Table 3 & Supplementary
    # materials 2. RCLeddp and Kbile were fitted in Berkeley Madonna to
    # steady-state EDDP blood Cmax (De Vos et al. 1995); all other ADME
    # parameters are literature values or in vitro HLM inputs held constant.
    # =====================================================================
    lka                 <- fixed(log(0.59))   ; label("Methadone first-order oral absorption rate constant (1/h)")              # Table 1 & Supplementary materials 2, ka = 0.59 (Foster 2000; Wolff 2000)
    lfdepot             <- fixed(log(0.88))   ; label("Methadone oral fraction absorbed from GI tract (fraction)")              # Table 1 & Supplementary materials 2, Fa = 0.88 (Ke et al. 2014)
    lcl_renal           <- fixed(log(1.45))   ; label("Methadone renal clearance (L/h)")                                        # Table 1 & Supplementary materials 2, RCLmet = 1.45 (Boulton 2001; Foster 2000; Kharasch 2009)
    lvmax               <- fixed(log(0.8156)) ; label("Unscaled hepatic methadone-to-EDDP Vmax in human liver microsomes (nmol/min/mg)") # Supplementary materials 2, Vmaxc = 0.8156 (Table 3: 0.82 +/- 0.026)
    lkm                 <- fixed(log(275))    ; label("Michaelis-Menten constant for hepatic methadone metabolism (umol/L)")    # Table 3 (275 +/- 26.78 uM) & Supplementary materials 2, Km = 275

    # Fitted EDDP elimination parameters (Berkeley Madonna curve fit to De Vos 1995)
    lcl_renal_eddp      <- log(19.99)         ; label("EDDP renal clearance; fitted to De Vos 1995 (L/h)")                      # Table 1 (19.99, footnote a) & Supplementary materials 2, RCLeddp = 19.99
    lkbile_eddp         <- log(1.64883)       ; label("EDDP biliary excretion rate constant; fitted to De Vos 1995 (1/h)")      # Supplementary materials 2, Kbile = 1.64883 (Table 1: 1.65, footnote a)

    # =====================================================================
    # No IIV and no residual error: deterministic PBK model in Berkeley
    # Madonna; inter-individual variability in cardiotoxicity sensitivity
    # was evaluated externally across four fu,p values in Eq. 5.
    # =====================================================================
  })

  model({
    # -------------------------------------------------------------------
    # 1. Back-transforms of log-scale parameters
    # -------------------------------------------------------------------
    kp_liver                 <- exp(lkp_liver)
    kp_fat                   <- exp(lkp_fat)
    kp_rapidly_perfused      <- exp(lkp_rapidly_perfused)
    kp_slowly_perfused       <- exp(lkp_slowly_perfused)
    kp_lung                  <- exp(lkp_lung)
    kp_kidney                <- exp(lkp_kidney)
    kp_heart                 <- exp(lkp_heart)

    kp_liver_eddp            <- exp(lkp_liver_eddp)
    kp_fat_eddp              <- exp(lkp_fat_eddp)
    kp_rapidly_perfused_eddp <- exp(lkp_rapidly_perfused_eddp)
    kp_slowly_perfused_eddp  <- exp(lkp_slowly_perfused_eddp)
    kp_lung_eddp             <- exp(lkp_lung_eddp)
    kp_kidney_eddp           <- exp(lkp_kidney_eddp)
    kp_heart_eddp            <- exp(lkp_heart_eddp)

    ka                       <- exp(lka)
    fdepot                   <- exp(lfdepot)
    cl_renal                 <- exp(lcl_renal)
    vmax_invitro             <- exp(lvmax)
    km                       <- exp(lkm)
    cl_renal_eddp            <- exp(lcl_renal_eddp)
    kbile_eddp               <- exp(lkbile_eddp)

    # -------------------------------------------------------------------
    # 2. Physiological volumes (L), blood flows (L/h), and scaled Vmax
    #    (umol/h) -- Supplementary materials 2.
    # -------------------------------------------------------------------
    v_liver                  <- fvol_liver * WT
    v_fat                    <- fvol_fat * WT
    v_lung                   <- fvol_lung * WT
    v_kidney                 <- fvol_kidney * WT
    v_heart                  <- fvol_heart * WT
    v_rapidly_perfused       <- (fvol_rapidly_perfused - fvol_liver - fvol_lung - fvol_kidney - fvol_heart) * WT
    v_slowly_perfused        <- (fvol_slowly_perfused - fvol_fat) * WT
    v_arterial               <- fvol_arterial * WT
    v_venous                 <- fvol_venous * WT

    qc                       <- qc_per_kg * WT^e_wt_flow
    q_liver                  <- fq_liver * qc
    q_fat                    <- fq_fat * qc
    q_kidney                 <- fq_kidney * qc
    q_heart                  <- fq_heart * qc
    q_slowly_perfused        <- (fq_slowly_perfused - fq_fat) * qc
    q_rapidly_perfused       <- (fq_rapidly_perfused - fq_liver - fq_kidney - fq_heart) * qc

    # Scaled whole-liver Vmax (umol/h):
    # (nmol/min/mg) / 1000 * 60 [umol/h/mg] * MPL [mg/g] * (VLc * 1000) [g/kg] * WT [kg]
    liver_g_per_kg           <- fvol_liver * 1000
    vmax                     <- vmax_invitro / 1000 * 60 * mppgl * liver_g_per_kg * WT

    # -------------------------------------------------------------------
    # 3. Methadone tissue and venous-effluent blood concentrations (umol/L)
    # -------------------------------------------------------------------
    c_slowly_perfused        <- a_slowly_perfused / v_slowly_perfused
    cv_slowly_perfused       <- c_slowly_perfused / kp_slowly_perfused
    c_rapidly_perfused       <- a_rapidly_perfused / v_rapidly_perfused
    cv_rapidly_perfused      <- c_rapidly_perfused / kp_rapidly_perfused
    c_fat                    <- a_fat / v_fat
    cv_fat                   <- c_fat / kp_fat
    c_liver                  <- a_liver / v_liver
    cv_liver                 <- c_liver / kp_liver
    c_kidney                 <- a_kidney / v_kidney
    cv_kidney                <- c_kidney / kp_kidney
    c_heart                  <- a_heart / v_heart
    cv_heart                 <- c_heart / kp_heart
    c_lung                   <- a_lung / v_lung
    ca_lung                  <- c_lung / kp_lung
    c_arterial               <- a_arterial / v_arterial
    c_venous                 <- a_venous / v_venous

    # Methadone hepatic metabolism (umol/h) and renal clearance (umol/h)
    r_met                    <- vmax * cv_liver / (km + cv_liver)
    r_renal                  <- cl_renal * cv_kidney

    # -------------------------------------------------------------------
    # 4. EDDP tissue and venous-effluent blood concentrations (umol/L)
    # -------------------------------------------------------------------
    c_slowly_perfused_eddp   <- a_slowly_perfused_eddp / v_slowly_perfused
    cv_slowly_perfused_eddp  <- c_slowly_perfused_eddp / kp_slowly_perfused_eddp
    c_rapidly_perfused_eddp  <- a_rapidly_perfused_eddp / v_rapidly_perfused
    cv_rapidly_perfused_eddp <- c_rapidly_perfused_eddp / kp_rapidly_perfused_eddp
    c_fat_eddp               <- a_fat_eddp / v_fat
    cv_fat_eddp              <- c_fat_eddp / kp_fat_eddp
    c_liver_eddp             <- a_liver_eddp / v_liver
    cv_liver_eddp            <- c_liver_eddp / kp_liver_eddp
    c_kidney_eddp            <- a_kidney_eddp / v_kidney
    cv_kidney_eddp           <- c_kidney_eddp / kp_kidney_eddp
    c_heart_eddp             <- a_heart_eddp / v_heart
    cv_heart_eddp            <- c_heart_eddp / kp_heart_eddp
    c_lung_eddp              <- a_lung_eddp / v_lung
    ca_lung_eddp             <- c_lung_eddp / kp_lung_eddp
    c_arterial_eddp          <- a_arterial_eddp / v_arterial
    c_venous_eddp            <- a_venous_eddp / v_venous

    # EDDP biliary excretion (umol/h) and renal clearance (umol/h)
    r_bile_eddp              <- kbile_eddp * a_liver_eddp
    r_renal_eddp             <- cl_renal_eddp * cv_kidney_eddp

    # -------------------------------------------------------------------
    # 5. Mass-balance ODE system (umol/h) -- Supplementary materials 2
    # -------------------------------------------------------------------
    # Methadone (parent)
    d/dt(depot)                   <- -ka * depot
    d/dt(a_slowly_perfused)       <- q_slowly_perfused * (c_arterial - cv_slowly_perfused)
    d/dt(a_rapidly_perfused)      <- q_rapidly_perfused * (c_arterial - cv_rapidly_perfused)
    d/dt(a_fat)                   <- q_fat * (c_arterial - cv_fat)
    d/dt(a_liver)                 <- q_liver * (c_arterial - cv_liver) + ka * depot - r_met
    d/dt(a_kidney)                <- q_kidney * (c_arterial - cv_kidney) - r_renal
    d/dt(a_heart)                 <- q_heart * (c_arterial - cv_heart)
    d/dt(a_lung)                  <- qc * (c_venous - ca_lung)
    d/dt(a_arterial)              <- qc * (ca_lung - c_arterial)
    d/dt(a_venous)                <- (q_fat * cv_fat + q_rapidly_perfused * cv_rapidly_perfused +
                                      q_slowly_perfused * cv_slowly_perfused + q_liver * cv_liver +
                                      q_kidney * cv_kidney + q_heart * cv_heart) - qc * c_venous
    d/dt(a_metabolized)           <- r_met
    d/dt(a_urine)                 <- r_renal

    # EDDP (primary hepatic metabolite, 1:1 molar formation from methadone)
    d/dt(a_slowly_perfused_eddp)  <- q_slowly_perfused * (c_arterial_eddp - cv_slowly_perfused_eddp)
    d/dt(a_rapidly_perfused_eddp) <- q_rapidly_perfused * (c_arterial_eddp - cv_rapidly_perfused_eddp)
    d/dt(a_fat_eddp)              <- q_fat * (c_arterial_eddp - cv_fat_eddp)
    d/dt(a_liver_eddp)            <- q_liver * (c_arterial_eddp - cv_liver_eddp) + r_met - r_bile_eddp
    d/dt(a_kidney_eddp)           <- q_kidney * (c_arterial_eddp - cv_kidney_eddp) - r_renal_eddp
    d/dt(a_heart_eddp)            <- q_heart * (c_arterial_eddp - cv_heart_eddp)
    d/dt(a_lung_eddp)             <- qc * (c_venous_eddp - ca_lung_eddp)
    d/dt(a_arterial_eddp)         <- qc * (ca_lung_eddp - c_arterial_eddp)
    d/dt(a_venous_eddp)           <- (q_fat * cv_fat_eddp + q_rapidly_perfused * cv_rapidly_perfused_eddp +
                                      q_slowly_perfused * cv_slowly_perfused_eddp + q_liver * cv_liver_eddp +
                                      q_kidney * cv_kidney_eddp + q_heart * cv_heart_eddp) - qc * c_venous_eddp
    d/dt(a_bile_eddp)             <- r_bile_eddp
    d/dt(a_urine_eddp)            <- r_renal_eddp

    # -------------------------------------------------------------------
    # 6. Oral dose scaling into depot: mg methadone -> umol bioavailable
    #    methadone (DOSE * Fa = TDOSE / MWmet * 1000 * Fa).
    # -------------------------------------------------------------------
    f(depot) <- fdepot / mw * 1000

    # -------------------------------------------------------------------
    # 7. Observations (ng/mL = ug/L) and mass-balance totals (umol)
    # -------------------------------------------------------------------
    Cc                  <- c_venous * mw               # venous blood methadone (ng/mL; BM code CVmetW)
    Cc_eddp             <- c_venous_eddp * mw_eddp     # venous blood EDDP (ng/mL; BM code CVeddpW)
    Cheart_venous       <- cv_heart * mw               # heart venous blood methadone (ng/mL; BM code CVheartmet)
    Cheart_venous_eddp  <- cv_heart_eddp * mw_eddp     # heart venous blood EDDP (ng/mL; BM code CVhearteddp)
    Cplasma             <- Cc / bpr                    # venous plasma methadone (ng/mL)
    Cplasma_eddp        <- Cc_eddp / bpr_eddp          # venous plasma EDDP (ng/mL)

    Amass               <- depot + a_fat + a_slowly_perfused + a_rapidly_perfused +
                           a_liver + a_venous + a_arterial + a_metabolized +
                           a_lung + a_kidney + a_heart + a_urine
    Amass_eddp          <- a_fat_eddp + a_slowly_perfused_eddp + a_rapidly_perfused_eddp +
                           a_liver_eddp + a_venous_eddp + a_arterial_eddp +
                           a_lung_eddp + a_kidney_eddp + a_heart_eddp +
                           a_urine_eddp + a_bile_eddp
  })
}
