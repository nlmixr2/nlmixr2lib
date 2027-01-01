Noorlander_2022_tetrodotoxin_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (whole-body, flow-limited, 6 perfused compartments",
    "plus oral stomach and intramuscular injection-site depots; recoded from",
    "Berkeley Madonna 8.0.1). Whole-body physiologically based kinetic model",
    "for tetrodotoxin (TTX) in rats developed by Noorlander et al. (2022) for",
    "quantitative in vitro-in vivo extrapolation (QIVIVE) of acute neurotoxicity.",
    "Includes stomach (oral dosing with 6.7% bioavailability), intramuscular",
    "injection site (depot_im), flow-limited liver, kidney, fat, rapidly",
    "perfused tissue, slowly perfused tissue, and a single well-mixed whole-blood",
    "compartment (which also receives IV bolus doses directly, equivalent to the",
    "published needle compartment at kn = 1e6/h). Elimination comprises negligible",
    "hepatic metabolism scaled from primary rat hepatocyte substrate depletion",
    "and predominant renal excretion combining passive glomerular filtration with",
    "saturable Michaelis-Menten active tubular secretion (OCT2-like transport).",
    "Deterministic typical-value model (no IIV, no residual error): oral and IM",
    "absorption rates and active renal transport constants were fitted to",
    "published rat plasma concentration-time profiles converted to whole blood",
    "using a blood:plasma ratio of 0.42; all physiological parameters and",
    "Rodgers-Rowland partition coefficients are literature/QSAR constants.",
    "Companion models: Noorlander_2022_tetrodotoxin_mouse_pbpk,",
    "Noorlander_2022_tetrodotoxin_human_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Noorlander A, Zhang M, van Ravenzwaay B, Rietjens IMCM. (2022).",
    "Use of Physiologically Based Kinetic Modeling-Facilitated Reverse Dosimetry",
    "to Predict In Vivo Acute Toxicity of Tetrodotoxin in Rodents.",
    "Toxicol Sci 187(1):127-138. doi:10.1093/toxsci/kfac022.",
    "PMID:35218365; PMCID:PMC9041554.",
    "Model code: Supplementary Material A (Berkeley Madonna 8.0.1).",
    sep = " "
  )
  vignette <- "Noorlander_2022_tetrodotoxin"

  paper_specific_parameters <- c(
    "fv_fat",
    "fv_liver",
    "fv_kidney",
    "fv_blood",
    "fv_rapidly_perfused",
    "fv_slowly_perfused",
    "cell_dl",
    "sf_kidney"
  )

  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L",
    amount = "umol",
    weight = "kg"
  )
  dosing <- c("stomach", "depot_im", "a_blood")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Rat body weight. Supplementary Material A sets BW = 0.240 kg",
        "(from the Hong et al. 2017 in vivo kinetic study). Scales all tissue",
        "volumes linearly (density 1 kg/L), cardiac output allometrically as",
        "15 * WT^0.74 L/h, hepatic intrinsic clearance via liver volume, active",
        "renal Vmax via kidney volume, and GFR linearly.",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    stomach = list(analyte = "Tetrodotoxin", units = "umol", specimen = "administration site", verified = TRUE),
    depot_im = list(analyte = "Tetrodotoxin", units = "umol", specimen = "administration site", verified = TRUE),
    a_liver = list(analyte = "Tetrodotoxin", units = "umol", specimen = "tissue", verified = TRUE),
    a_kidney = list(analyte = "Tetrodotoxin", units = "umol", specimen = "tissue", verified = TRUE),
    a_fat = list(analyte = "Tetrodotoxin", units = "umol", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "Tetrodotoxin", units = "umol", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "Tetrodotoxin", units = "umol", specimen = "tissue", verified = TRUE),
    a_blood = list(analyte = "Tetrodotoxin", units = "umol", specimen = "whole blood", verified = TRUE),
    a_metabolized = list(analyte = "Tetrodotoxin", units = "umol", specimen = "not applicable", verified = TRUE),
    a_urine = list(analyte = "Tetrodotoxin", units = "umol", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley for hepatocytes; adult rat 0.24 kg for in vivo kinetic evaluation)",
    n_subjects = 0L,
    n_studies = 2L,
    age_range = "adult (not reported numerically)",
    weight_range = "0.24 kg (reference rat from Hong et al. 2017)",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "Model evaluation against published rat PK data (Hong et al. 2017, 2018):",
      "100 ug/kg oral (6.7% bioavailability), 6 ug/kg IM, and 6 ug/kg IV.",
      "Reverse dosimetry for rat MEA in vitro data spans 0.0001-1 uM.",
      sep = " "
    ),
    regions = "The Netherlands (Wageningen University; in vivo validation data from Hong et al. 2017, 2018)",
    notes = paste(
      "Deterministic PBPK model fitted manually to mean whole-blood",
      "concentration-time curves (derived from Hong et al. 2017, 2018 plasma",
      "data multiplied by blood:plasma ratio 0.42), not a population mixed-effects",
      "fit (n_subjects = 0, no IIV or residual error reported). Physiological",
      "parameters from Brown et al. (1997); hepatocyte cellularity from Houston",
      "(1994); GFR from Walton et al. (2004); kidney cortex protein scaling from",
      "Kumar et al. (2018); partition coefficients from Rodgers and Rowland",
      "(2006) via the Punt et al. (2020) QIVIVE toolbox (MW = 319.27 g/mol,",
      "logP = -6.2, pKa1 = 8.76, pKa2 = 11).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table 1 (Rat) & Supplementary Material A.
    # All from Brown et al. (1997); fixed literature constants.
    # =====================================================================
    fv_fat              <- fixed(0.070) ; label("Fat volume, fraction of body weight (fraction)")                # Table 1 & Supp A, VFc = 0.070
    fv_liver            <- fixed(0.034) ; label("Liver volume, fraction of body weight (fraction)")              # Table 1 & Supp A, VLc = 0.034
    fv_kidney           <- fixed(0.007) ; label("Kidney volume, fraction of body weight (fraction)")             # Table 1 & Supp A, VKc = 0.007
    fv_blood            <- fixed(0.074) ; label("Whole blood volume, fraction of body weight (fraction)")        # Table 1 & Supp A, VBc = 0.074
    fv_rapidly_perfused <- fixed(0.091) ; label("Rapidly perfused tissue volume, fraction of body weight (fraction)") # Table 1 & Supp A, VRc = 0.091
    fv_slowly_perfused  <- fixed(0.724) ; label("Slowly perfused tissue volume, fraction of body weight (fraction)")  # Table 1 & Supp A, VSc = 0.724

    qc_coef             <- fixed(15)    ; label("Cardiac output allometric coefficient (L/h/kg^0.74)")           # Table 1 & Supp A, QC = 15*BW^0.74
    cov_wt_qc             <- fixed(0.74)  ; label("Allometric exponent on cardiac output (unitless)")              # Table 1 & Supp A, QC = 15*BW^0.74

    fq_fat              <- fixed(0.070) ; label("Fat blood flow, fraction of cardiac output (fraction)")         # Table 1 & Supp A, QFc = 0.070
    fq_liver            <- fixed(0.174) ; label("Liver blood flow, fraction of cardiac output (fraction)")       # Table 1 & Supp A, QLc = 0.174
    fq_kidney           <- fixed(0.141) ; label("Kidney blood flow, fraction of cardiac output (fraction)")      # Table 1 & Supp A, QKc = 0.141
    fq_rapidly_perfused <- fixed(0.093) ; label("Rapidly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table 1 & Supp A, QRc = 0.093
    # Supp A rat code uses QSc = 0.522 so blood-flow fractions sum to 1.000;
    # Table 1 prints 0.512 (sum 0.990). Published code takes precedence.
    fq_slowly_perfused  <- fixed(0.522) ; label("Slowly perfused tissue blood flow, fraction of cardiac output (fraction)")  # Supp A, QSc = 0.522 (Table 1 prints 0.512; see vignette Errata)

    # =====================================================================
    # Tissue:blood partition coefficients -- Table 1 & Supp A.
    # Predicted via Rodgers & Rowland (2006) in Punt et al. (2020) toolbox.
    # =====================================================================
    lkp_fat              <- fixed(log(0.46)) ; label("Fat:blood partition coefficient (unitless)")               # Table 1 & Supp A, PF = 0.46
    lkp_liver            <- fixed(log(4.29)) ; label("Liver:blood partition coefficient (unitless)")             # Table 1 & Supp A, PL = 4.29
    lkp_kidney           <- fixed(log(4.70)) ; label("Kidney:blood partition coefficient (unitless)")            # Table 1 & Supp A, PK = 4.70
    lkp_rapidly_perfused <- fixed(log(4.29)) ; label("Rapidly perfused tissue:blood partition coefficient (unitless)") # Table 1 & Supp A, PR = 4.29
    lkp_slowly_perfused  <- fixed(log(0.95)) ; label("Slowly perfused tissue:blood partition coefficient (unitless)")  # Table 1 & Supp A, PS = 0.95

    # =====================================================================
    # Absorption parameters -- Results ('PBK Model Evaluation') & Supp A.
    # ka and kb (lka_im) were fitted to rat in vivo PK data (not fixed);
    # oral bioavailability 6.7% was fixed from Hong et al. (2018).
    # =====================================================================
    lka     <- log(0.18)         ; label("First-order oral absorption rate constant from stomach (1/h)")         # Results p. 131 & Supp A, ka = 0.18 /h (fitted)
    lfdepot <- fixed(log(0.067)) ; label("Oral bioavailability fraction from Hong et al. 2018 (fraction)")       # Fig 5 caption & Supp A, 6.7% oral bioavailability
    lka_im  <- log(50)           ; label("First-order intramuscular absorption rate constant (1/h)")             # Results p. 131 & Supp A, kb = 50 /h (fitted)

    # =====================================================================
    # Hepatic clearance -- measured in primary male Sprague-Dawley rat
    # hepatocytes (Results p. 131) and scaled via Houston (1994).
    # =====================================================================
    clint_hepatic <- fixed(1.6e-7)  ; label("In vitro rat hepatocyte intrinsic clearance (mL/min/10^6 cells)")       # Results p. 131 & Supp A, CLintHep = 0.00000016
    cell_dl   <- fixed(135000)  ; label("Rat hepatocellularity (10^6 cells/kg)")                                 # Methods p. 128 & Supp A, CellDL = 135*1000

    # =====================================================================
    # Renal excretion -- passive glomerular filtration (Walton et al. 2004)
    # plus saturable OCT2-mediated active secretion (fitted to rat PK).
    # =====================================================================
    gfr_coef   <- fixed(0.0052) ; label("Glomerular filtration rate per body weight (L/min/kg)")                 # Methods p. 129 & Supp A, GFR = 0.0052*BW*60 (5.2 mL/min/kg)
    fu         <- fixed(1)      ; label("Fraction of tetrodotoxin unbound in blood (fraction)")                  # Methods p. 130 & Supp A, Fub = 1
    vmax_ttx_c <- 180           ; label("Maximum active renal transport rate per mg kidney cortex protein (pmol/min/mg)") # Results p. 131 & Supp A, VmaxTTXc = 180 (fitted)
    km         <- 2             ; label("Michaelis-Menten constant for active renal transport (umol/L)")         # Results p. 131 & Supp A, Km = 2 uM (fitted)
    sf_kidney  <- fixed(210)    ; label("Kidney cortex protein scaling factor, 300*0.7 from Kumar et al. 2018 (mg/g)") # Supp A, SF = 210 mg protein/g kidney
  })

  model({
    # -------------------------------------------------------------------
    # 1. Tissue volumes (L, density 1 kg/L) and blood flows (L/h).
    # -------------------------------------------------------------------
    v_fat              <- fv_fat              * WT
    v_liver            <- fv_liver            * WT
    v_kidney           <- fv_kidney           * WT
    v_blood            <- fv_blood            * WT
    v_rapidly_perfused <- fv_rapidly_perfused * WT
    v_slowly_perfused  <- fv_slowly_perfused  * WT

    qc                 <- qc_coef * WT^cov_wt_qc
    q_fat              <- fq_fat              * qc
    q_liver            <- fq_liver            * qc
    q_kidney           <- fq_kidney           * qc
    q_rapidly_perfused <- fq_rapidly_perfused * qc
    q_slowly_perfused  <- fq_slowly_perfused  * qc

    # -------------------------------------------------------------------
    # 2. Partition coefficients and kinetic parameters.
    # -------------------------------------------------------------------
    kp_fat              <- exp(lkp_fat)
    kp_liver            <- exp(lkp_liver)
    kp_kidney           <- exp(lkp_kidney)
    kp_rapidly_perfused <- exp(lkp_rapidly_perfused)
    kp_slowly_perfused  <- exp(lkp_slowly_perfused)

    ka    <- exp(lka)
    ka_im <- exp(lka_im)

    # Hepatic intrinsic clearance (L/h):
    # CellDL (10^6 cells/kg) * VL (kg) * CLintHep (mL/min/10^6 cells) * 60 min/h * 1e-3 L/mL
    clint <- cell_dl * v_liver * (clint_hepatic * 60 * 1e-3)

    # Glomerular filtration rate (L/h) and whole-kidney active Vmax (umol/h):
    # VmaxTTX = (VmaxTTXc / 1e6 umol/pmol) * 60 min/h * SF (mg/g) * VK (L ~ kg) * 1000 g/kg
    gfr      <- gfr_coef * WT * 60
    vmax_ttx <- (vmax_ttx_c / 1e6) * 60 * sf_kidney * v_kidney * 1000

    # -------------------------------------------------------------------
    # 3. Tissue and venous-effluent concentrations (umol/L = uM).
    # -------------------------------------------------------------------
    c_blood            <- a_blood            / v_blood
    c_liver            <- a_liver            / v_liver
    cv_liver           <- c_liver            / kp_liver
    c_kidney           <- a_kidney           / v_kidney
    cv_kidney          <- c_kidney           / kp_kidney
    c_fat              <- a_fat              / v_fat
    cv_fat             <- c_fat              / kp_fat
    c_rapidly_perfused <- a_rapidly_perfused / v_rapidly_perfused
    cv_rapidly_perfused <- c_rapidly_perfused / kp_rapidly_perfused
    c_slowly_perfused  <- a_slowly_perfused  / v_slowly_perfused
    cv_slowly_perfused <- c_slowly_perfused  / kp_slowly_perfused

    # -------------------------------------------------------------------
    # 4. Elimination rates (umol/h).
    # -------------------------------------------------------------------
    r_met    <- clint * cv_liver
    r_gf     <- gfr * (cv_kidney * fu)
    r_active <- vmax_ttx * (cv_kidney * fu) / (km + (cv_kidney * fu))

    # -------------------------------------------------------------------
    # 5. Mass-balance ODE system (umol), Supplementary Material A.
    #    IV bolus doses enter a_blood directly (matching ANe at kn = 1e6/h).
    # -------------------------------------------------------------------
    d/dt(stomach)            <- -ka * stomach
    d/dt(depot_im)           <- -ka_im * depot_im
    d/dt(a_liver)            <- ka * stomach + q_liver * (c_blood - cv_liver) - r_met
    d/dt(a_kidney)           <- q_kidney * (c_blood - cv_kidney) - r_gf - r_active
    d/dt(a_fat)              <- q_fat * (c_blood - cv_fat)
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused * (c_blood - cv_rapidly_perfused)
    d/dt(a_slowly_perfused)  <- q_slowly_perfused * (c_blood - cv_slowly_perfused)
    d/dt(a_blood)            <- q_fat * cv_fat +
                                q_liver * cv_liver +
                                q_kidney * cv_kidney +
                                q_slowly_perfused * cv_slowly_perfused +
                                q_rapidly_perfused * cv_rapidly_perfused +
                                ka_im * depot_im -
                                qc * c_blood
    d/dt(a_metabolized)      <- r_met
    d/dt(a_urine)            <- r_gf + r_active

    # Oral bioavailability applied to doses entering stomach
    f(stomach) <- exp(lfdepot)

    # -------------------------------------------------------------------
    # 6. Observations: whole-blood TTX concentration (umol/L = uM) plus
    #    tissue concentrations and renal elimination rates.
    # -------------------------------------------------------------------
    Cc      <- c_blood
    Cliver  <- c_liver
    Ckidney <- c_kidney
    Cfat    <- c_fat
    Crapid  <- c_rapidly_perfused
    Cslow   <- c_slowly_perfused
    Rgf     <- r_gf
    Ractive <- r_active
  })
}
