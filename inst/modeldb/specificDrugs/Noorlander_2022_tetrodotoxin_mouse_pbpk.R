Noorlander_2022_tetrodotoxin_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse). PBPK (whole-body, flow-limited, 6 perfused",
    "compartments plus oral stomach and intramuscular injection-site depots;",
    "recoded from Berkeley Madonna 8.0.1). Mouse physiologically based kinetic",
    "model for tetrodotoxin (TTX) developed by Noorlander et al. (2022) for",
    "QIVIVE reverse dosimetry of in vitro mouse neuro-2a cytotoxicity inhibition",
    "data. Structurally identical to the rat companion model, with mouse",
    "anatomical and physiological parameters from Hall et al. (2012) and cardiac",
    "output from Brown et al. (1997), mouse GFR from Walton et al. (2004), and",
    "partition coefficients, absorption rates (ka, kb), oral bioavailability",
    "(6.7%), hepatic clearance, and active renal transport constants carried",
    "over from the evaluated rat model. Deterministic typical-value model (no",
    "IIV, no residual error). Companion models:",
    "Noorlander_2022_tetrodotoxin_rat_pbpk,",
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
        "Mouse body weight. Table 1 and Supplementary Material A set",
        "BW = 0.03 kg. Scales all tissue volumes linearly (density 1 kg/L),",
        "cardiac output allometrically as 15.4 * WT^0.75 L/h, hepatic clearance",
        "via liver volume, active renal Vmax via kidney volume, and GFR linearly.",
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
    species = "mouse (reference 30 g adult mouse)",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult (reference mouse)",
    weight_range = "0.03 kg (Table 1 and Supplementary Material A)",
    sex_female_pct = NA_real_,
    disease_state = "healthy",
    dose_range = paste(
      "Reverse dosimetry for mouse neuro-2a in vitro concentration-response",
      "data (0.0001-1.3 uM) compared against published mouse parenteral",
      "(Marcil et al. 2006; Finch et al. 2018) and oral (Abal et al. 2017)",
      "acute neurotoxicity studies.",
      sep = " "
    ),
    regions = "The Netherlands (Wageningen University)",
    notes = paste(
      "Forward cross-species extrapolation from the evaluated rat PBK model",
      "using mouse physiology (Hall et al. 2012; Brown et al. 1997) and mouse",
      "GFR (Walton et al. 2004). No mouse in vivo kinetic data were fitted",
      "(n_subjects = 0, no IIV or residual error).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table 1 (Mouse) & Supplementary Material A.
    # Tissue volumes and blood flows from Hall et al. (2012); cardiac output
    # from Brown et al. (1997). All fixed literature constants.
    # =====================================================================
    fv_fat              <- fixed(0.070) ; label("Fat volume, fraction of body weight (fraction)")                # Table 1 & Supp A, VFc = 0.07
    fv_liver            <- fixed(0.055) ; label("Liver volume, fraction of body weight (fraction)")              # Table 1 & Supp A, VLc = 0.055
    fv_kidney           <- fixed(0.017) ; label("Kidney volume, fraction of body weight (fraction)")             # Table 1 & Supp A, VKc = 0.017
    fv_blood            <- fixed(0.067) ; label("Whole blood volume, fraction of body weight (fraction)")        # Table 1 & Supp A, VBc = 0.067
    fv_rapidly_perfused <- fixed(0.137) ; label("Rapidly perfused tissue volume, fraction of body weight (fraction)") # Table 1 & Supp A, VRc = 0.137
    fv_slowly_perfused  <- fixed(0.654) ; label("Slowly perfused tissue volume, fraction of body weight (fraction)")  # Table 1 & Supp A, VSc = 0.654

    qc_coef             <- fixed(15.4)  ; label("Cardiac output allometric coefficient (L/h/kg^0.75)")           # Table 1 & Supp A, QC = 15.4*BW^0.75
    cov_wt_qc             <- fixed(0.75)  ; label("Allometric exponent on cardiac output (unitless)")              # Table 1 & Supp A, QC = 15.4*BW^0.75

    fq_fat              <- fixed(0.070) ; label("Fat blood flow, fraction of cardiac output (fraction)")         # Table 1 & Supp A, QFc = 0.070
    fq_liver            <- fixed(0.158) ; label("Liver blood flow, fraction of cardiac output (fraction)")       # Table 1 & Supp A, QLc = 0.158
    fq_kidney           <- fixed(0.114) ; label("Kidney blood flow, fraction of cardiac output (fraction)")      # Table 1 & Supp A, QKc = 0.114
    fq_rapidly_perfused <- fixed(0.516) ; label("Rapidly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table 1 & Supp A, QRc = 0.516
    fq_slowly_perfused  <- fixed(0.142) ; label("Slowly perfused tissue blood flow, fraction of cardiac output (fraction)")  # Table 1 & Supp A, QSc = 0.142

    # =====================================================================
    # Tissue:blood partition coefficients -- Table 1 & Supp A (assumed equal
    # to rat; Rodgers & Rowland 2006 via Punt et al. 2020 toolbox).
    # =====================================================================
    lkp_fat              <- fixed(log(0.46)) ; label("Fat:blood partition coefficient (unitless)")               # Table 1 & Supp A, PF = 0.46
    lkp_liver            <- fixed(log(4.29)) ; label("Liver:blood partition coefficient (unitless)")             # Table 1 & Supp A, PL = 4.29
    lkp_kidney           <- fixed(log(4.70)) ; label("Kidney:blood partition coefficient (unitless)")            # Table 1 & Supp A, PK = 4.70
    lkp_rapidly_perfused <- fixed(log(4.29)) ; label("Rapidly perfused tissue:blood partition coefficient (unitless)") # Table 1 & Supp A, PR = 4.29
    lkp_slowly_perfused  <- fixed(log(0.95)) ; label("Slowly perfused tissue:blood partition coefficient (unitless)")  # Table 1 & Supp A, PS = 0.95

    # =====================================================================
    # Absorption parameters -- carried over from the evaluated rat model.
    # =====================================================================
    lka     <- fixed(log(0.18))  ; label("First-order oral absorption rate constant, taken from rat (1/h)")      # Supp A mouse, ka = 0.18 /h
    lfdepot <- fixed(log(0.067)) ; label("Oral bioavailability fraction from Hong et al. 2018 (fraction)")       # Supp A mouse, 6.7% oral bioavailability (see vignette Errata)
    lka_im  <- fixed(log(50))    ; label("First-order intramuscular absorption rate constant, taken from rat (1/h)") # Supp A mouse, kb = 50 /h

    # =====================================================================
    # Hepatic clearance -- rat hepatocyte clearance carried over to mouse.
    # Supp A mouse writes CLintHep in uL/min/10^6 cells (0.00016) with 1e-6.
    # =====================================================================
    clint_hepatic <- fixed(0.00016) ; label("In vitro hepatocyte intrinsic clearance, taken from rat (uL/min/10^6 cells)") # Supp A mouse, CLintHep = 0.00016
    cell_dl   <- fixed(135000)  ; label("Hepatocellularity, taken from rat (10^6 cells/kg)")                     # Supp A mouse, CellDL = 135*1000

    # =====================================================================
    # Renal excretion -- mouse GFR (Walton et al. 2004) plus active OCT2
    # transport constants carried over from the rat model.
    # =====================================================================
    gfr_coef   <- fixed(0.014)  ; label("Glomerular filtration rate per body weight (L/min/kg)")                 # Methods p. 129 & Supp A mouse, GFR = 0.014*BW*60 (14 mL/min/kg)
    fu         <- fixed(1)      ; label("Fraction of tetrodotoxin unbound in blood (fraction)")                  # Supp A mouse, Fub = 1
    vmax_ttx_c <- fixed(180)    ; label("Maximum active renal transport rate per mg protein, taken from rat (pmol/min/mg)") # Supp A mouse, VmaxTTXc = 180
    km         <- fixed(2)      ; label("Michaelis-Menten constant for active renal transport, taken from rat (umol/L)")    # Supp A mouse, Km = 2 uM
    sf_kidney  <- fixed(210)    ; label("Kidney cortex protein scaling factor, 300*0.7 from Kumar et al. 2018 (mg/g)")      # Supp A mouse, SF = 210 mg/g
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
    # CellDL (10^6 cells/kg) * VL (kg) * CLintHep (uL/min/10^6 cells) * 60 min/h * 1e-6 L/uL
    clint <- cell_dl * v_liver * (clint_hepatic * 60 * 1e-6)

    # Glomerular filtration rate (L/h) and whole-kidney active Vmax (umol/h)
    gfr      <- gfr_coef * WT * 60
    vmax_ttx <- (vmax_ttx_c / 1e6) * 60 * sf_kidney * v_kidney * 1000

    # -------------------------------------------------------------------
    # 3. Tissue and venous-effluent concentrations (umol/L = uM).
    # -------------------------------------------------------------------
    c_blood             <- a_blood            / v_blood
    c_liver             <- a_liver            / v_liver
    cv_liver            <- c_liver            / kp_liver
    c_kidney            <- a_kidney           / v_kidney
    cv_kidney           <- c_kidney           / kp_kidney
    c_fat               <- a_fat              / v_fat
    cv_fat              <- c_fat              / kp_fat
    c_rapidly_perfused  <- a_rapidly_perfused / v_rapidly_perfused
    cv_rapidly_perfused <- c_rapidly_perfused / kp_rapidly_perfused
    c_slowly_perfused   <- a_slowly_perfused  / v_slowly_perfused
    cv_slowly_perfused  <- c_slowly_perfused  / kp_slowly_perfused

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
