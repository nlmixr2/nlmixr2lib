GilbertSandoval_2020_aflatoxinB1_rat_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited; recoded from Berkeley Madonna 8.3.18).",
    "Preclinical (rat). Whole-body physiologically based kinetic (PBK) model",
    "for oral aflatoxin B1 (AFB1) in the rat (Gilbert-Sandoval et al. 2020,",
    "Mol Nutr Food Res 64:2000063), built for quantitative in vitro-to-in vivo",
    "extrapolation (QIVIVE) of acute hepatotoxicity via reverse dosimetry.",
    "Comprises a stomach dosing compartment emptying first-order into a",
    "7-subcompartment small-intestine transit chain with first-order absorption",
    "from each subcompartment into the liver via the hepatic portal vein, a",
    "colon compartment with first-order faecal excretion, and six flow-limited",
    "systemic compartments (liver, fat, kidney, rapidly perfused tissue,",
    "slowly perfused tissue, and a single well-mixed blood pool). Hepatic",
    "clearance follows Michaelis-Menten kinetics parameterized from in vitro",
    "F344 rat liver S9 substrate depletion scaled to whole liver. Deterministic",
    "typical-value model (no IIV, no residual error); companion human model:",
    "GilbertSandoval_2020_aflatoxinB1_human_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Gilbert-Sandoval I, Wesseling S, Rietjens IMCM. (2020).",
    "Predicting the Acute Liver Toxicity of Aflatoxin B1 in Rats and Humans",
    "by an In Vitro-In Silico Testing Strategy.",
    "Molecular Nutrition & Food Research 64(13):2000063.",
    "doi:10.1002/mnfr.202000063. PMID 32421213. PMCID PMC7379280.",
    "Model code: Supplementary Material 1 (Berkeley Madonna rat PBK listing);",
    "physiological/partition parameters: Supporting Information 2, Table S1;",
    "hepatic kinetic constants: Table 1.",
    sep = " "
  )
  vignette <- "GilbertSandoval_2020_aflatoxinB1"

  paper_specific_parameters <- c("fub_blood")
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L",
    amount = "umol",
    weight = "kg"
  )
  dosing <- "stomach"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference rat body weight is 0.250 kg (Table S1 and Supplementary",
        "Material 1, BW = 0.250). Scales all six systemic tissue volumes",
        "linearly (V = fv * WT), cardiac output allometrically (QC = 15 *",
        "WT^0.74), and whole-liver S9 Vmax via liver volume (VL = fv_liver *",
        "WT, assuming 1 kg liver = 1 L liver). An oral dose of D mg/kg bw",
        "corresponds to amt = D * 1000 / 312.27 * WT umol into stomach.",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    stomach = list(analyte = "Aflatoxin B1", units = "umol", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "Aflatoxin B1", units = "umol", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "Aflatoxin B1", units = "umol", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "Aflatoxin B1", units = "umol", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "Aflatoxin B1", units = "umol", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "Aflatoxin B1", units = "umol", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "Aflatoxin B1", units = "umol", specimen = "administration site", verified = TRUE),
    transit7 = list(analyte = "Aflatoxin B1", units = "umol", specimen = "administration site", verified = TRUE),
    colon = list(analyte = "Aflatoxin B1", units = "umol", specimen = "administration site", verified = TRUE),
    a_feces = list(analyte = "Aflatoxin B1", units = "umol", specimen = "faeces", verified = TRUE),
    a_liver = list(analyte = "Aflatoxin B1", units = "umol", specimen = "tissue", verified = TRUE),
    a_metabolized = list(analyte = "Aflatoxin B1", units = "umol", specimen = "not applicable", verified = TRUE),
    a_fat = list(analyte = "Aflatoxin B1", units = "umol", specimen = "tissue", verified = TRUE),
    a_kidney = list(analyte = "Aflatoxin B1", units = "umol", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "Aflatoxin B1", units = "umol", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "Aflatoxin B1", units = "umol", specimen = "tissue", verified = TRUE),
    a_blood = list(analyte = "Aflatoxin B1", units = "umol", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley / F344)",
    n_subjects = 0L,
    n_studies = 2L,
    age_range = "28 days (F344 liver S9 donors); 49-63 days (in vivo evaluation rats, Table S2)",
    weight_range = "0.250 kg reference rat (Table S1); 200-245 g in vivo evaluation rats (Table S2)",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "0.5 mg/kg bw oral evaluation (Figure 3A); 0.4 ug/kg and 5 mg/kg sensitivity analysis (Figure 4A); 0.074-269.6 mg/kg bw reverse dosimetry (Table S7)",
    regions = "The Netherlands (Wageningen University)",
    notes = paste(
      "Deterministic bottom-up IVIVE PBK model (n_subjects = 0; not fitted to",
      "individual in vivo data). Physiological volumes and blood flows are",
      "reference rat values from Brown et al. (1997) (Table S1); tissue:blood",
      "partition coefficients were calculated by the QPPR of DeJongh et al.",
      "(1997) using log(KD) = 1.15667 (Chem3D v18); hepatic S9 Michaelis-Menten",
      "constants are from 28-day-old F344 rat liver S9 incubations (Roebuck",
      "and Wogan 1977, Table 1) scaled with 125 mg S9 protein/g liver (Chiu",
      "and Ginsberg 2011). Evaluated against male Sprague-Dawley oral plasma",
      "data (converted to blood by factor 0.6) from Han et al. (2012, 0.5",
      "mg/kg bw) and Coulombe and Sharma (1985, 0.6 mg/kg bw) (Table S2).",
      "No IIV or residual error is reported.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table S1 and Supplementary Material 1
    # (Brown et al. 1997). All values are literature constants -> fixed().
    # =====================================================================
    fvol_liver            <- fixed(0.034)   ; label("Liver volume, fraction of body weight (fraction)")                 # Table S1 (3.4%) / SI1 'VLc = 0.034'
    fvol_fat              <- fixed(0.07)    ; label("Fat volume, fraction of body weight (fraction)")                   # Table S1 (7.0%) / SI1 'VFc = 0.07'
    fvol_kidney           <- fixed(0.007)   ; label("Kidney volume, fraction of body weight (fraction)")                # Table S1 (0.7%) / SI1 'VKc = 0.007'
    fvol_rapidly_perfused <- fixed(0.088)   ; label("Rapidly perfused tissue volume, fraction of body weight (fraction)") # Table S1 (8.8%) / SI1 'VRc = 0.088'
    fvol_slowly_perfused  <- fixed(0.727)   ; label("Slowly perfused tissue volume, fraction of body weight (fraction)")  # Table S1 (72.7%) / SI1 'VSc = 0.727'
    fvol_blood            <- fixed(0.074)   ; label("Blood volume, fraction of body weight (fraction)")                 # Table S1 (7.4%) / SI1 'VBc = 0.074'

    qc_per_kg           <- fixed(15)      ; label("Cardiac output allometric coefficient (L/h/kg^0.74)")              # Table S1 (15) / SI1 'QC = 15*BW^0.74'
    cov_wt_flow           <- fixed(0.74)    ; label("Allometric exponent on cardiac output (unitless)")                 # Table S1 / SI1 'BW^0.74'
    fq_liver            <- fixed(0.25)    ; label("Liver blood flow, fraction of cardiac output (fraction)")          # Table S1 (25.0%) / SI1 'QLc = 0.25'
    fq_fat              <- fixed(0.07)    ; label("Fat blood flow, fraction of cardiac output (fraction)")            # Table S1 (7.0%) / SI1 'QFc = 0.07'
    fq_kidney           <- fixed(0.141)   ; label("Kidney blood flow, fraction of cardiac output (fraction)")         # Table S1 (14.1%) / SI1 'QKc = 0.141'
    fq_rapidly_perfused <- fixed(0.371)   ; label("Rapidly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table S1 (37.1%) / SI1 'QRc = 0.371'
    fq_slowly_perfused  <- fixed(0.168)   ; label("Slowly perfused tissue blood flow, fraction of cardiac output (fraction)")  # Table S1 (16.8%) / SI1 'QSc = 0.168'

    # =====================================================================
    # Gastrointestinal transit and absorption -- Methods and SI1
    # =====================================================================
    lkst                <- fixed(log(2.8))    ; label("Stomach emptying rate constant (1/h)")                         # SI1 'ksto = 2.8 {/hr}' (Louisse et al. 2015)
    lktr                <- fixed(log(4.17))   ; label("Small-intestine subcompartment transit rate constant (1/h)")   # SI1 'kin = 4.17 {/hr}' (Louisse et al. 2015)
    lka                 <- fixed(log(5.84))   ; label("Small-intestine first-order absorption rate constant (1/h)")   # Methods p. 2 / SI1 'ka = 5.84 {/hr}' (Ramos & Hernandez 1996)
    lkfeces               <- fixed(log(0.0198)) ; label("Colon-to-faeces transfer rate constant (1/h)")                 # SI1 'kfe = 0.0198 {/hr}' (Zhang et al. 2018)
    v_intestine_sub     <- fixed(0.0012)      ; label("Volume of each small-intestine lumen subcompartment (L)")      # SI1 'Vdd = 0.0012 {L}' (Louisse et al. 2015)

    # =====================================================================
    # Tissue:blood partition coefficients -- Table S1 and SI1
    # (DeJongh et al. 1997 QPPR using log(KD) = 1.15667)
    # =====================================================================
    lkp_liver            <- fixed(log(0.98)) ; label("Liver:blood partition coefficient (unitless)")                  # Table S1 / SI1 'PL = 0.98'
    lkp_fat              <- fixed(log(5.23)) ; label("Fat:blood partition coefficient (unitless)")                    # Table S1 / SI1 'PF = 5.23'
    lkp_kidney           <- fixed(log(0.98)) ; label("Kidney:blood partition coefficient (unitless)")                 # Table S1 / SI1 'PK = 0.98'
    lkp_rapidly_perfused <- fixed(log(0.98)) ; label("Rapidly perfused tissue:blood partition coefficient (unitless)") # Table S1 / SI1 'PR = 0.98'
    lkp_slowly_perfused  <- fixed(log(0.51)) ; label("Slowly perfused tissue:blood partition coefficient (unitless)")  # Table S1 / SI1 'PS = 0.51'

    # =====================================================================
    # Hepatic metabolism (Michaelis-Menten, rat liver S9) -- Table 1 & SI1
    # =====================================================================
    s9pgl         <- fixed(125)        ; label("Liver S9 protein yield per gram liver tissue (mg/g)")                  # Methods / SI1 'S9PL = 125*1000 {mg S9/kg liver}' (Chiu & Ginsberg 2011)
    vmax_afb1_s9 <- fixed(0.0027)     ; label("In vitro rat liver S9 Vmax for total AFB1 conversion (umol/min/mg)")   # Table 1 / SI1 'VmaxAFB1c = 0.0027 {umol/mg S9 protein/min}' (Roebuck & Wogan 1977)
    lkm          <- fixed(log(13))    ; label("Michaelis-Menten Km for total AFB1 conversion (umol/L)")               # Table 1 / SI1 'KmAFB1 = 13 {uM}' (Roebuck & Wogan 1977)

    # =====================================================================
    # Physicochemical conversion and protein binding -- Methods Eq. 1 & SI1
    # =====================================================================
    mw           <- fixed(312.27)     ; label("Molecular weight of aflatoxin B1 (g/mol)")                             # SI1 'MW = 312.27'
    fub_blood    <- fixed(0.16)       ; label("Fraction unbound of AFB1 in blood (fraction)")                         # Methods Eq. 1 'fub,blood = 0.16' (fu,p Predictor)

    # No IIV and no residual error: Gilbert-Sandoval et al. (2020) is a
    # deterministic in vitro-in silico PBK model and reports neither.
  })

  model({
    # -------------------------------------------------------------------
    # 1. Tissue volumes (L, assuming 1 kg = 1 L) and blood flows (L/h)
    # -------------------------------------------------------------------
    v_liver            <- fvol_liver            * WT
    v_fat              <- fvol_fat              * WT
    v_kidney           <- fvol_kidney           * WT
    v_rapidly_perfused <- fvol_rapidly_perfused * WT
    v_slowly_perfused  <- fvol_slowly_perfused  * WT
    v_blood            <- fvol_blood            * WT

    qc                 <- qc_per_kg * WT^cov_wt_flow
    q_liver            <- fq_liver            * qc
    q_fat              <- fq_fat              * qc
    q_kidney           <- fq_kidney           * qc
    q_rapidly_perfused <- fq_rapidly_perfused * qc
    q_slowly_perfused  <- fq_slowly_perfused  * qc

    # -------------------------------------------------------------------
    # 2. Back-transformed kinetic, GI and partition parameters
    # -------------------------------------------------------------------
    kst                <- exp(lkst)
    ktr                <- exp(lktr)
    ka                 <- exp(lka)
    kfeces               <- exp(lkfeces)
    kabin              <- ka * v_intestine_sub   # L/h; SI1 'kabin1..7 = ka*Vdd'

    kp_liver            <- exp(lkp_liver)
    kp_fat              <- exp(lkp_fat)
    kp_kidney           <- exp(lkp_kidney)
    kp_rapidly_perfused <- exp(lkp_rapidly_perfused)
    kp_slowly_perfused  <- exp(lkp_slowly_perfused)

    # Scaled whole-liver Vmax (umol/h): VmaxAFB1c [umol/min/mg S9] *
    # 60 [min/h] * (s9pl * 1000) [mg S9/kg liver] * v_liver [kg liver]
    vmax_afb1          <- vmax_afb1_s9 * 60 * (s9pgl * 1000) * v_liver
    km_afb1            <- exp(lkm)

    # -------------------------------------------------------------------
    # 3. Concentrations (umol/L = uM)
    # -------------------------------------------------------------------
    c_in1              <- transit1 / v_intestine_sub
    c_in2              <- transit2 / v_intestine_sub
    c_in3              <- transit3 / v_intestine_sub
    c_in4              <- transit4 / v_intestine_sub
    c_in5              <- transit5 / v_intestine_sub
    c_in6              <- transit6 / v_intestine_sub
    c_in7              <- transit7 / v_intestine_sub

    c_liver            <- a_liver            / v_liver
    cv_liver           <- c_liver            / kp_liver
    c_fat              <- a_fat              / v_fat
    cv_fat             <- c_fat              / kp_fat
    c_kidney           <- a_kidney           / v_kidney
    cv_kidney          <- c_kidney           / kp_kidney
    c_rapidly_perfused <- a_rapidly_perfused / v_rapidly_perfused
    cv_rapidly_perfused <- c_rapidly_perfused / kp_rapidly_perfused
    c_slowly_perfused  <- a_slowly_perfused  / v_slowly_perfused
    cv_slowly_perfused <- c_slowly_perfused  / kp_slowly_perfused
    c_blood            <- a_blood            / v_blood

    # Michaelis-Menten hepatic metabolic clearance rate (umol/h; Eq. 2 & SI1)
    r_metab            <- vmax_afb1 * cv_liver / (km_afb1 + cv_liver)

    # -------------------------------------------------------------------
    # 4. Mass-balance ODE system (Supplementary Material 1, Rat PBK)
    # -------------------------------------------------------------------
    d/dt(stomach)            <- -kst * stomach
    d/dt(transit1)           <- kst * stomach  - ktr * transit1 - kabin * c_in1
    d/dt(transit2)           <- ktr * transit1 - ktr * transit2 - kabin * c_in2
    d/dt(transit3)           <- ktr * transit2 - ktr * transit3 - kabin * c_in3
    d/dt(transit4)           <- ktr * transit3 - ktr * transit4 - kabin * c_in4
    d/dt(transit5)           <- ktr * transit4 - ktr * transit5 - kabin * c_in5
    d/dt(transit6)           <- ktr * transit5 - ktr * transit6 - kabin * c_in6
    d/dt(transit7)           <- ktr * transit6 - ktr * transit7 - kabin * c_in7
    d/dt(colon)              <- ktr * transit7 - kfeces * colon
    d/dt(a_feces)            <- kfeces * colon

    d/dt(a_liver)            <- q_liver * (c_blood - cv_liver) +
                                kabin * (c_in1 + c_in2 + c_in3 + c_in4 + c_in5 + c_in6 + c_in7) -
                                r_metab
    d/dt(a_metabolized)      <- r_metab
    d/dt(a_fat)              <- q_fat              * (c_blood - cv_fat)
    d/dt(a_kidney)           <- q_kidney           * (c_blood - cv_kidney)
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused * (c_blood - cv_rapidly_perfused)
    d/dt(a_slowly_perfused)  <- q_slowly_perfused  * (c_blood - cv_slowly_perfused)
    d/dt(a_blood)            <- q_liver * cv_liver + q_fat * cv_fat + q_kidney * cv_kidney +
                                q_rapidly_perfused * cv_rapidly_perfused +
                                q_slowly_perfused * cv_slowly_perfused -
                                qc * c_blood

    # -------------------------------------------------------------------
    # 5. Outputs
    #    Cc: total whole-blood AFB1 concentration (umol/L = uM)
    #    Cc_ngml: total whole-blood AFB1 concentration (ng/mL = ug/L)
    #    Cliver_venous: hepatic venous blood concentration CVL (umol/L),
    #      whose peak CVLmax is the dose metric for reverse dosimetry
    #    Cliver_venous_free: unbound hepatic venous concentration (umol/L),
    #      equated to serum-free in vitro concentration (Eq. 1)
    #    Amass: total mass balance sum across all 17 compartments (umol)
    # -------------------------------------------------------------------
    Cc                 <- c_blood
    Cc_ngml            <- c_blood * mw
    Cliver             <- c_liver
    Cliver_venous      <- cv_liver
    Cliver_venous_free <- cv_liver * fub_blood
    Cfat               <- c_fat
    Ckidney            <- c_kidney
    Crapid             <- c_rapidly_perfused
    Cslow              <- c_slowly_perfused
    Amass              <- stomach + transit1 + transit2 + transit3 + transit4 +
                          transit5 + transit6 + transit7 + colon + a_feces +
                          a_liver + a_metabolized + a_fat + a_kidney +
                          a_rapidly_perfused + a_slowly_perfused + a_blood
  })
}
