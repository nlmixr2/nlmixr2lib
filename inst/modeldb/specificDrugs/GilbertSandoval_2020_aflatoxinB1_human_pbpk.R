GilbertSandoval_2020_aflatoxinB1_human_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited; recoded from Berkeley Madonna 8.3.18).",
    "Human physiologically based kinetic (PBK) model for oral aflatoxin B1",
    "(AFB1) (Gilbert-Sandoval et al. 2020, Mol Nutr Food Res 64:2000063),",
    "built for quantitative in vitro-to-in vivo extrapolation (QIVIVE) of",
    "acute hepatotoxicity via reverse dosimetry. Comprises a stomach dosing",
    "compartment emptying first-order into a 7-subcompartment small-intestine",
    "transit chain with first-order absorption from each subcompartment into",
    "the liver via the hepatic portal vein, a colon compartment with",
    "first-order faecal excretion, and six flow-limited systemic compartments",
    "(liver, fat, kidney, rapidly perfused tissue, slowly perfused tissue,",
    "and a single well-mixed blood pool). Hepatic clearance follows two",
    "parallel sigmoidal (Hill) pathways -- detoxification to aflatoxin Q1",
    "(AFQ1) and bioactivation to AFB1-8,9-epoxide (AFBO) -- parameterized",
    "from the geometric mean of 13 human liver microsome donors scaled to",
    "whole liver. Uses fv_rapidly_perfused = 0.005 verbatim from the",
    "published Berkeley Madonna code (Supplementary Material 1; Table S1",
    "prints 5.0%), which reproduces the published Figure 3B blood profile",
    "and Table S7 reverse-dosimetry doses. Deterministic typical-value model",
    "(no IIV, no residual error); companion rat model:",
    "GilbertSandoval_2020_aflatoxinB1_rat_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Gilbert-Sandoval I, Wesseling S, Rietjens IMCM. (2020).",
    "Predicting the Acute Liver Toxicity of Aflatoxin B1 in Rats and Humans",
    "by an In Vitro-In Silico Testing Strategy.",
    "Molecular Nutrition & Food Research 64(13):2000063.",
    "doi:10.1002/mnfr.202000063. PMID 32421213. PMCID PMC7379280.",
    "Model code: Supplementary Material 1 (Berkeley Madonna human PBK listing);",
    "physiological/partition parameters: Supporting Information 2, Table S1;",
    "hepatic kinetic constants: Table 1.",
    sep = " "
  )
  vignette <- "GilbertSandoval_2020_aflatoxinB1"

  # Cumulative pathway-specific metabolic integrators for AFQ1 and AFBO
  # formation (SI1 AMAFQ1 and AMAFBO); all other 16 states are canonical.
  paper_specific_compartments <- c("a_afq1", "a_afbo")

  paper_specific_parameters <- c("fub_blood", "s50_afbo", "s50_afq1")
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
        "Reference adult human body weight is 70 kg for reverse dosimetry and",
        "sensitivity analysis (Table S1 and Supplementary Material 1, BW = 70);",
        "set WT = 82.4 kg for model evaluation against the mean body weight of",
        "the 4 volunteers in Jubert et al. (2009) (Table S1 footnote c, Table S3).",
        "Scales all six systemic tissue volumes linearly (V = fv * WT), cardiac",
        "output allometrically (QC = 15 * WT^0.74), and whole-liver microsomal",
        "Vmax via liver volume (VL = fv_liver * WT, assuming 1 kg = 1 L). An",
        "oral dose of D mg/kg bw corresponds to amt = D * 1000 / 312.27 * WT",
        "umol into stomach.",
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
    a_afq1 = list(
      analyte = "Aflatoxin Q1 (cumulative hepatic formation)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_afbo = list(
      analyte = "Aflatoxin B1-8,9-epoxide (cumulative hepatic formation)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_fat = list(analyte = "Aflatoxin B1", units = "umol", specimen = "tissue", verified = TRUE),
    a_kidney = list(analyte = "Aflatoxin B1", units = "umol", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "Aflatoxin B1", units = "umol", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "Aflatoxin B1", units = "umol", specimen = "tissue", verified = TRUE),
    a_blood = list(analyte = "Aflatoxin B1", units = "umol", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 1L,
    age_range = "32-65 years (in vivo evaluation volunteers, Table S3)",
    weight_range = "70 kg reference adult (Table S1); 62.6-96.2 kg (mean 82.4 kg) in vivo evaluation volunteers (Table S3)",
    sex_female_pct = 25,
    disease_state = "healthy adults",
    dose_range = "30 ng (0.374 ng/kg bw) oral low-dose evaluation (Figure 3B, Table S3); 0.374 ng/kg and 120 ug/kg sensitivity analysis (Figure 4B); 0.005-229.9 mg/kg bw reverse dosimetry (Table S7)",
    regions = "The Netherlands (Wageningen University); evaluation cohort US volunteers (Jubert et al. 2009)",
    notes = paste(
      "Deterministic bottom-up IVIVE PBK model (n_subjects = 0; not fitted to",
      "individual in vivo data). Physiological volumes and blood flows are",
      "human reference values from Brown et al. (1997) (Table S1; note SI1",
      "code sets VRc = 0.005 vs 5.0% in Table S1). Tissue:blood partition",
      "coefficients were calculated by the QPPR of DeJongh et al. (1997)",
      "using log(KD) = 1.15667 (Chem3D v18). Hepatic Hill kinetic constants",
      "for AFQ1 and AFBO formation are geometric means across 13 human liver",
      "microsome donors (Kamdem et al. 2006, Table 1) scaled with 39.46 mg",
      "microsomal protein/g liver (Zhang et al. 2015). Evaluated against 4",
      "healthy adult volunteers (3 male, 1 female; 32-65 y; mean 82.4 kg)",
      "given 30 ng 14C-AFB1 orally (Jubert et al. 2009, Table S3; plasma",
      "converted to blood by factor 0.55). No IIV or residual error is",
      "reported (Discussion notes interindividual variation is not reflected).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table S1 and Supplementary Material 1
    # (Brown et al. 1997). All values are literature constants -> fixed().
    # Note: SI1 Berkeley Madonna code sets VRc = 0.005 (volume fractions
    # sum to 0.955), whereas Table S1 prints 5.0% (0.05, sum = 1.00). The
    # code value 0.005 is retained verbatim because it reproduces Figure 3B
    # and Table S7 reverse-dosimetry doses (see vignette Errata).
    # =====================================================================
    fvol_liver            <- fixed(0.026)   ; label("Liver volume, fraction of body weight (fraction)")                 # Table S1 (2.6%) / SI1 'VLc = 0.026'
    fvol_fat              <- fixed(0.214)   ; label("Fat volume, fraction of body weight (fraction)")                   # Table S1 (21.4%) / SI1 'VFc = 0.214'
    fvol_kidney           <- fixed(0.004)   ; label("Kidney volume, fraction of body weight (fraction)")                # Table S1 (0.4%) / SI1 'VKc = 0.004'
    fvol_rapidly_perfused <- fixed(0.005)   ; label("Rapidly perfused tissue volume, fraction of body weight; SI1 code (fraction)") # SI1 'VRc = 0.005' (Table S1 prints 5.0%; see vignette Errata)
    fvol_slowly_perfused  <- fixed(0.627)   ; label("Slowly perfused tissue volume, fraction of body weight (fraction)")  # Table S1 (62.7%) / SI1 'VSc = 0.627'
    fvol_blood            <- fixed(0.079)   ; label("Blood volume, fraction of body weight (fraction)")                 # Table S1 (7.9%) / SI1 'VBc = 0.079'

    qc_per_kg           <- fixed(15)      ; label("Cardiac output allometric coefficient (L/h/kg^0.74)")              # Table S1 (15) / SI1 'QC = 15*BW^0.74'
    cov_wt_flow           <- fixed(0.74)    ; label("Allometric exponent on cardiac output (unitless)")                 # Table S1 / SI1 'BW^0.74'
    fq_liver            <- fixed(0.227)   ; label("Liver blood flow, fraction of cardiac output (fraction)")          # Table S1 (22.7%) / SI1 'QLc = 0.227'
    fq_fat              <- fixed(0.052)   ; label("Fat blood flow, fraction of cardiac output (fraction)")            # Table S1 (5.2%) / SI1 'QFc = 0.052'
    fq_kidney           <- fixed(0.175)   ; label("Kidney blood flow, fraction of cardiac output (fraction)")         # Table S1 (17.5%) / SI1 'QKc = 0.175'
    fq_rapidly_perfused <- fixed(0.298)   ; label("Rapidly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table S1 (29.8%) / SI1 'QRc = 0.298'
    fq_slowly_perfused  <- fixed(0.248)   ; label("Slowly perfused tissue blood flow, fraction of cardiac output (fraction)")  # Table S1 (24.8%) / SI1 'QSc = 0.248'

    # =====================================================================
    # Gastrointestinal transit and absorption -- Methods and SI1
    # =====================================================================
    lkst                <- fixed(log(2.8))  ; label("Stomach emptying rate constant (1/h)")                           # SI1 'ksto = 2.8 {/hr}' (Louisse et al. 2015)
    lktr                <- fixed(log(2.19)) ; label("Small-intestine subcompartment transit rate constant (1/h)")     # SI1 'kin = 2.19 {/hr}' (Louisse et al. 2015)
    lka                 <- fixed(log(5.05)) ; label("Small-intestine first-order absorption rate constant (1/h)")     # Methods p. 2 / SI1 'ka = 5.05 {/hr}' (Jubert et al. 2009)
    lkfeces               <- fixed(log(0.02)) ; label("Colon-to-faeces transfer rate constant (1/h)")                   # SI1 'kfe = 0.02 {/hr}' (Louisse et al. 2015)
    v_intestine_sub     <- fixed(1.29)      ; label("Volume of each small-intestine lumen subcompartment (L)")        # SI1 'Vdd = 1.29 {L}' (Louisse et al. 2015)

    # =====================================================================
    # Tissue:blood partition coefficients -- Table S1 and SI1
    # (DeJongh et al. 1997 QPPR using log(KD) = 1.15667)
    # =====================================================================
    lkp_liver            <- fixed(log(1.07))  ; label("Liver:blood partition coefficient (unitless)")                  # Table S1 / SI1 'PL = 1.07'
    lkp_fat              <- fixed(log(11.08)) ; label("Fat:blood partition coefficient (unitless)")                    # Table S1 / SI1 'PF = 11.08'
    lkp_kidney           <- fixed(log(0.99))  ; label("Kidney:blood partition coefficient (unitless)")                 # Table S1 / SI1 'PK = 0.99'
    lkp_rapidly_perfused <- fixed(log(1.07))  ; label("Rapidly perfused tissue:blood partition coefficient (unitless)") # Table S1 / SI1 'PR = 1.07'
    lkp_slowly_perfused  <- fixed(log(1.02))  ; label("Slowly perfused tissue:blood partition coefficient (unitless)")  # Table S1 / SI1 'PS = 1.02'

    # =====================================================================
    # Hepatic metabolism (Hill sigmoidal kinetics, human liver microsomes)
    # Table 1 and SI1 (geometric mean of 13 donors, Kamdem et al. 2006)
    # =====================================================================
    mppgl           <- fixed(39.46)     ; label("Liver microsomal protein yield per gram liver tissue (mg/g)")          # Methods / SI1 'MPL = 39.46*1000 {mg/kg liver}' (Zhang et al. 2015)
    vmax_afq1_mic <- fixed(0.003469)  ; label("In vitro microsomal Vmax for AFQ1 formation (umol/min/mg)")            # Table 1 / SI1 'VmaxAFQ1c = 0.003469' (Kamdem et al. 2006)
    s50_afq1      <- fixed(427)       ; label("Half-saturation concentration S50 for AFQ1 formation (umol/L)")        # Table 1 / SI1 'S50AFQ1 = 427 {umol/L}'
    hill_afq1     <- fixed(1.2)       ; label("Hill coefficient for AFQ1 formation (unitless)")                       # Table 1 / SI1 'nAFQ1 = 1.2'
    vmax_afbo_mic <- fixed(0.000542)  ; label("In vitro microsomal Vmax for AFBO formation (umol/min/mg)")            # Table 1 / SI1 'VmaxAFBOc = 0.000542' (Kamdem et al. 2006)
    s50_afbo      <- fixed(197)       ; label("Half-saturation concentration S50 for AFBO formation (umol/L)")        # Table 1 / SI1 'S50AFBO = 197 {umol/L}'
    hill_afbo     <- fixed(1.1)       ; label("Hill coefficient for AFBO formation (unitless)")                       # Table 1 / SI1 'nAFBO = 1.1'

    # =====================================================================
    # Physicochemical conversion and protein binding -- Methods Eq. 1 & SI1
    # =====================================================================
    mw            <- fixed(312.27)    ; label("Molecular weight of aflatoxin B1 (g/mol)")                             # SI1 'MW = 312.27'
    fub_blood     <- fixed(0.16)      ; label("Fraction unbound of AFB1 in blood (fraction)")                         # Methods Eq. 1 'fub,blood = 0.16' (fu,p Predictor)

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
    kabin              <- ka * v_intestine_sub   # L/h; SI1 'kabin1..7 = ka*vdd'

    kp_liver            <- exp(lkp_liver)
    kp_fat              <- exp(lkp_fat)
    kp_kidney           <- exp(lkp_kidney)
    kp_rapidly_perfused <- exp(lkp_rapidly_perfused)
    kp_slowly_perfused  <- exp(lkp_slowly_perfused)

    # Scaled whole-liver Vmax (umol/h): Vmax*c [umol/min/mg microsomal] *
    # 60 [min/h] * (mpl * 1000) [mg/kg liver] * v_liver [kg liver]
    vmax_afq1          <- vmax_afq1_mic * 60 * (mppgl * 1000) * v_liver
    vmax_afbo          <- vmax_afbo_mic * 60 * (mppgl * 1000) * v_liver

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

    # Numerical guard for non-integer Hill exponents (1.2 and 1.1):
    # LSODA can produce tiny negative excursions (~-1e-20) near t = 0 or in
    # the tail, where pow(x, 1.2) returns NaN. Clamping cv_liver at 0 leaves
    # the equations bit-identical on the entire physical domain cv_liver >= 0.
    cv_liver_nonneg    <- max(cv_liver, 0)

    # Sigmoidal (Hill) hepatic metabolic formation rates (umol/h; Eq. 3 & SI1)
    r_afq1             <- vmax_afq1 * (cv_liver_nonneg^hill_afq1) /
                          ((s50_afq1^hill_afq1) + (cv_liver_nonneg^hill_afq1))
    r_afbo             <- vmax_afbo * (cv_liver_nonneg^hill_afbo) /
                          ((s50_afbo^hill_afbo) + (cv_liver_nonneg^hill_afbo))

    # -------------------------------------------------------------------
    # 4. Mass-balance ODE system (Supplementary Material 1, Human PBK)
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
                                r_afq1 - r_afbo
    d/dt(a_afq1)             <- r_afq1
    d/dt(a_afbo)             <- r_afbo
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
    #    Cc_pgml: total whole-blood AFB1 concentration (pg/mL = ng/L),
    #      matching Figure 3B low-dose volunteer evaluation
    #    Cliver_venous: hepatic venous blood concentration CVL (umol/L),
    #      whose peak CVLmax is the dose metric for reverse dosimetry
    #    Cliver_venous_free: unbound hepatic venous concentration (umol/L),
    #      equated to serum-free in vitro concentration (Eq. 1)
    #    Amass: total mass balance sum across all 18 compartments (umol)
    # -------------------------------------------------------------------
    Cc                 <- c_blood
    Cc_ngml            <- c_blood * mw
    Cc_pgml            <- c_blood * mw * 1000
    Cliver             <- c_liver
    Cliver_venous      <- cv_liver
    Cliver_venous_free <- cv_liver * fub_blood
    Cfat               <- c_fat
    Ckidney            <- c_kidney
    Crapid             <- c_rapidly_perfused
    Cslow              <- c_slowly_perfused
    Amass              <- stomach + transit1 + transit2 + transit3 + transit4 +
                          transit5 + transit6 + transit7 + colon + a_feces +
                          a_liver + a_afq1 + a_afbo + a_fat + a_kidney +
                          a_rapidly_perfused + a_slowly_perfused + a_blood
  })
}
