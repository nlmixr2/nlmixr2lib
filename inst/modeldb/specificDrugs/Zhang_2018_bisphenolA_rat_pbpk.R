Zhang_2018_bisphenolA_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (whole-body, flow-limited; Berkeley Madonna).",
    "Physiologically based kinetic (PBK) model for bisphenol A (BPA) in male",
    "and female rats, developed for reverse dosimetry of in vitro estrogenicity",
    "data to predict in vivo uterotrophic responses (Zhang et al. 2018, Arch",
    "Toxicol). Includes five flow-limited compartments (well-mixed blood,",
    "liver, fat, rapidly perfused tissue, slowly perfused tissue) parameterized",
    "from Brown et al. (1997) with DeJongh et al. (1997) QPPR tissue:blood",
    "partition coefficients, a seven-compartment intestinal lumen transit and",
    "Caco-2 Papp-driven absorption sub-model draining through the colon to",
    "faeces (matching the published Berkeley Madonna code, where the first",
    "intestinal sub-compartment empties without absorption and sub-compartments",
    "2-7 absorb into the liver), and linear hepatic metabolic clearance scaled",
    "from male or female Sprague-Dawley rat liver S9 substrate-depletion",
    "measurements (selected via SEXF). Supports oral dosing into transit1 and",
    "intravenous bolus dosing into a_blood in umol (a dose of D mg/kg",
    "corresponds to D * WT * 1000 / 228.29 umol). Outputs total blood",
    "concentration Cc and unbound blood/serum concentration Cc_free (umol/L =",
    "uM). Deterministic typical-value model with no IIV and no residual error.",
    "Companion model: Zhang_2018_estradiol_rat_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Zhang M, van Ravenzwaay B, Fabian E, Rietjens IMCM, Louisse J.",
    "Towards a generic physiologically based kinetic model to predict in vivo",
    "uterotrophic responses in rats by reverse dosimetry of in vitro",
    "estrogenicity data. Arch Toxicol. 2018;92(3):1075-1088.",
    "doi:10.1007/s00204-017-2140-5. PMID:29234833. PMCID:PMC5866837.",
    "Physiological parameters and partition coefficients in Supplementary",
    "material 1; complete Berkeley Madonna model code in Supplementary",
    "material 2 (Section 2.2).",
    sep = " "
  )
  vignette <- "Zhang_2018_estradiol_bisphenolA_rat_pbpk"
  paper_specific_parameters <- c("s9p", "sa_int_sub")
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")
  dosing <- c("transit1", "a_blood")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Rat body weight. Reference value in Supplement 1 Table 1 and",
        "Supplement 2 is 0.250 kg ('variable, dependent on study'). Scales",
        "tissue volumes linearly and cardiac output as 15 * WT^0.74 L/h;",
        "hepatic intrinsic clearance scales linearly through liver volume VL.",
        "Intestinal sub-compartment volume (0.0012 L) and surface area",
        "(0.134 dm^2) are held constant per Supplement 2.",
        sep = " "
      ),
      source_name = "BW"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "1 = female rat, 0 = male rat. Selects between sex-specific",
        "Sprague-Dawley rat liver S9 in vitro intrinsic clearance values",
        "(Table 2 and Supplement 2.2: 431.6 uL/min/mg protein for female,",
        "392 uL/min/mg protein for male).",
        sep = " "
      ),
      source_name = "CLintS9 sex (male vs female)"
    )
  )

  compartmentData <- list(
    transit1 = list(analyte = "Bisphenol A", units = "umol", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "Bisphenol A", units = "umol", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "Bisphenol A", units = "umol", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "Bisphenol A", units = "umol", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "Bisphenol A", units = "umol", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "Bisphenol A", units = "umol", specimen = "administration site", verified = TRUE),
    transit7 = list(analyte = "Bisphenol A", units = "umol", specimen = "administration site", verified = TRUE),
    colon = list(analyte = "Bisphenol A", units = "umol", specimen = "administration site", verified = TRUE),
    a_feces = list(analyte = "Bisphenol A", units = "umol", specimen = "faeces", verified = TRUE),
    a_liver = list(analyte = "Bisphenol A", units = "umol", specimen = "tissue", verified = TRUE),
    a_metabolized = list(analyte = "Bisphenol A", units = "umol", specimen = "not applicable", verified = TRUE),
    a_fat = list(analyte = "Bisphenol A", units = "umol", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "Bisphenol A", units = "umol", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "Bisphenol A", units = "umol", specimen = "tissue", verified = TRUE),
    a_blood = list(analyte = "Bisphenol A", units = "umol", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley, Fischer 344, DA/Han, AP)",
    n_subjects = 0L,
    n_studies = 4L,
    weight_median = "0.250 kg (reference rat body weight, Supplement 1 Table 1 and Supplement 2.2)",
    sex_female_pct = NA_real_,
    disease_state = "healthy rats (deterministic in vitro-in silico PBK model)",
    dose_range = paste(
      "PK evaluation (Table 3): 10 mg/kg IV (female DA/Han rats), 10 and",
      "100 mg/kg oral (male Fischer 344 rats); uterotrophic evaluation",
      "(Table 5): 10-1000 mg/kg oral gavage (female SD and AP rats)",
      sep = " "
    ),
    regions = "Wageningen University, the Netherlands; BASF SE, Germany",
    notes = paste(
      "Deterministic in vitro-in silico PBK model (no population fit, no IIV,",
      "no residual error; n_subjects = 0). Physiological parameters from Brown",
      "et al. (1997) (Supplement 1 Table 1); tissue:blood partition coefficients",
      "from the QPPR of DeJongh et al. (1997) (Supplement 1 Table 2); Caco-2",
      "permeability from Yoshikawa et al. (2002) scaled via Sun et al. (2002);",
      "hepatic CLint measured by substrate depletion in pooled male and female",
      "Sprague-Dawley rat liver S9 (Tables 1-2) and scaled with 87 g S9 protein",
      "per kg liver (Chiu and Ginsberg 2011); serum fub measured by RED assay.",
      "Evaluated against Pottenger et al. (2000), Upmeier et al. (2000), Kanno",
      "et al. (2003), and Tinwell and Ashby (2004).",
      sep = " "
    )
  )

  ini({
    # Physiological tissue volume fractions -- Brown et al. (1997); Supp 1 Table 1; Supp 2.2
    fvol_fat           <- fixed(0.07)   ; label("Fat tissue volume fraction of body weight (fraction)") # Supp 1 Table 1; Supp 2.2, VFc = 0.07
    fvol_liver         <- fixed(0.034)  ; label("Liver tissue volume fraction of body weight (fraction)") # Supp 1 Table 1; Supp 2.2, VLc = 0.034
    fvol_blood         <- fixed(0.074)  ; label("Blood volume fraction of body weight (fraction)") # Supp 1 Table 1; Supp 2.2, VBc = 0.074
    fvol_rapidly_total <- fixed(0.09)   ; label("Combined liver plus rapidly perfused volume fraction (fraction)") # Supp 2.2, VRc = 0.09 - VLc (0.056 in Supp 1 Table 1)
    fvol_slowly_total  <- fixed(0.746)  ; label("Combined fat plus slowly perfused volume fraction (fraction)") # Supp 2.2, VSc = 0.746 - VFc (0.676; Supp 1 Table 1 prints 67.6)

    # Cardiac output and regional blood flow fractions -- Brown et al. (1997); Supp 1 Table 1; Supp 2.2
    qc_coef          <- fixed(15)     ; label("Cardiac output allometric coefficient (L/h/kg^0.74)") # Supp 1 Table 1; Supp 2.2, QC = 15*BW^0.74
    qc_exp           <- fixed(0.74)   ; label("Allometric body-weight exponent on cardiac output (unitless)") # Supp 1 Table 1; Supp 2.2, QC = 15*BW^0.74
    fq_fat           <- fixed(0.07)   ; label("Fat blood flow fraction of cardiac output (fraction)") # Supp 1 Table 1; Supp 2.2, QFc = 0.07
    fq_liver         <- fixed(0.25)   ; label("Liver blood flow fraction of cardiac output (fraction)") # Supp 1 Table 1; Supp 2.2, QLc = 0.25
    fq_rapidly_total <- fixed(0.76)   ; label("Combined liver plus rapidly perfused blood flow fraction (fraction)") # Supp 2.2, QRc = 0.76 - QLc (0.51 in Supp 1 Table 1)
    fq_slowly_total  <- fixed(0.24)   ; label("Combined fat plus slowly perfused blood flow fraction (fraction)") # Supp 2.2, QSc = 0.24 - QFc (0.17 in Supp 1 Table 1)

    # Intestinal transit and absorption -- Sun et al. (2002); Yoshikawa et al. (2002); Supp 2.2
    papp_caco2 <- fixed(20e-6)   ; label("Caco-2 apparent permeability coefficient (cm/s)") # Main text Methods; Supp 2.2, Papp,Caco-2 = 20e-6 cm/s (PappCaco2 = -4.69897)
    papp_slope <- fixed(0.6836)  ; label("In vitro-to-in vivo log10 Papp regression slope (unitless)") # Main text Methods; Supp 2.2, Sun et al. 2002
    papp_int   <- fixed(-0.5579) ; label("In vitro-to-in vivo log10 Papp regression intercept (unitless)") # Main text Methods; Supp 2.2, Sun et al. 2002
    v_int_sub  <- fixed(0.0012)  ; label("Volume of each intestinal lumen sub-compartment (L)") # Supp 2.2, Vin = 0.0012 L
    sa_int_sub <- fixed(0.134)   ; label("Surface area of each intestinal lumen sub-compartment (dm^2)") # Supp 2.2, SAin = 0.134 dm^2
    lktr       <- fixed(log(4.17))   ; label("Intestinal inter-compartmental transit rate constant (1/h)") # Supp 2.2, kin = 4.17 /h
    lkfeces      <- fixed(log(0.0198)) ; label("Colon-to-faeces excretion rate constant (1/h)") # Supp 2.2, kfe = 0.0198 /h

    # Tissue:blood partition coefficients -- DeJongh et al. (1997) QPPR; Supp 1 Table 2; Supp 2.2
    lkp_fat              <- fixed(log(91.7956))  ; label("Fat-to-blood partition coefficient (unitless)") # Supp 2.2, PF = 91.7956 (Supp 1 Table 2 rounds to 92)
    lkp_liver            <- fixed(log(2.74221))  ; label("Liver-to-blood partition coefficient (unitless)") # Supp 2.2, PL = 2.74221 (Supp 1 Table 2 rounds to 2.7)
    lkp_rapidly_perfused <- fixed(log(2.74221))  ; label("Rapidly perfused tissue-to-blood partition coefficient (unitless)") # Supp 2.2, PR = 2.74221 (Supp 1 Table 2 rounds to 2.7)
    lkp_slowly_perfused  <- fixed(log(0.861839)) ; label("Slowly perfused tissue-to-blood partition coefficient (unitless)") # Supp 2.2, PS = 0.861839 (Supp 1 Table 2 rounds to 0.86)

    # Hepatic metabolism -- rat liver S9 substrate depletion; Table 2; Supp 2.2
    s9p             <- fixed(87000) ; label("Rat liver S9 protein concentration; mg S9 protein per kg liver (mg/kg)") # Main text Methods (87 g/kg); Supp 2.2, S9P = 87*1000 mg/kg
    clint_s9_male   <- fixed(392)   ; label("In vitro hepatic S9 intrinsic clearance, male SD rat; per mg protein (uL/min/mg)") # Table 2 (392 +/- 6.7); Supp 2.2 comment 'male: 392'
    clint_s9_female <- fixed(431.6) ; label("In vitro hepatic S9 intrinsic clearance, female SD rat; per mg protein (uL/min/mg)") # Table 2 (431.6 +/- 12.5); Supp 2.2, CLintS9 = 431.6

    # Protein binding -- RED assay in rat serum (used for unbound concentration output Cc_free)
    fu <- fixed(0.040) ; label("Fraction unbound in rat serum (fraction)") # Main text Results, RED assay fub = 0.040 +/- 0.001
  })

  model({
    # 1. Tissue volumes (L, assuming tissue density 1 kg/L per Supplement 2.2)
    fv_rapidly_perfused <- fvol_rapidly_total - fvol_liver
    fv_slowly_perfused  <- fvol_slowly_total - fvol_fat
    v_fat               <- fvol_fat * WT
    v_liver             <- fvol_liver * WT
    v_blood             <- fvol_blood * WT
    v_rapidly_perfused  <- fv_rapidly_perfused * WT
    v_slowly_perfused   <- fv_slowly_perfused * WT

    # 2. Cardiac output and regional blood flows (L/h)
    qc                 <- qc_coef * WT^qc_exp
    fq_rapidly_perfused <- fq_rapidly_total - fq_liver
    fq_slowly_perfused  <- fq_slowly_total - fq_fat
    q_fat              <- fq_fat * qc
    q_liver            <- fq_liver * qc
    q_rapidly_perfused <- fq_rapidly_perfused * qc
    q_slowly_perfused  <- fq_slowly_perfused * qc

    # 3. Intestinal permeability and transit rate constants
    # Sun et al. (2002) scaling from Caco-2 Papp (cm/s) to in vivo Papp (dm/h):
    # 3600 s/h / 10 cm/dm converts cm/s to dm/h so Papp (dm/h) * SA (dm^2) = L/h.
    papp_invivo <- 10^(papp_slope * log10(papp_caco2) + papp_int) * 3600 / 10
    kab_int     <- papp_invivo * sa_int_sub
    ktr         <- exp(lktr)
    kfeces        <- exp(lkfeces)

    # 4. Partition coefficients and sex-specific hepatic intrinsic clearance (L/h)
    kp_fat              <- exp(lkp_fat)
    kp_liver            <- exp(lkp_liver)
    kp_rapidly_perfused <- exp(lkp_rapidly_perfused)
    kp_slowly_perfused  <- exp(lkp_slowly_perfused)
    clint_s9            <- SEXF * clint_s9_female + (1 - SEXF) * clint_s9_male
    clint_liver         <- s9p * v_liver * (clint_s9 * 60 * 1e-6)

    # 5. Luminal and tissue concentrations (umol/L = uM)
    c_int2 <- transit2 / v_int_sub
    c_int3 <- transit3 / v_int_sub
    c_int4 <- transit4 / v_int_sub
    c_int5 <- transit5 / v_int_sub
    c_int6 <- transit6 / v_int_sub
    c_int7 <- transit7 / v_int_sub

    c_blood            <- a_blood / v_blood
    cv_liver           <- (a_liver / v_liver) / kp_liver
    cv_fat             <- (a_fat / v_fat) / kp_fat
    cv_rapidly_perfused <- (a_rapidly_perfused / v_rapidly_perfused) / kp_rapidly_perfused
    cv_slowly_perfused  <- (a_slowly_perfused / v_slowly_perfused) / kp_slowly_perfused

    # 6. Hepatic metabolic rate (umol/h)
    r_metab <- clint_liver * cv_liver

    # 7. ODE system (amounts in umol; fluxes in umol/h)
    # Oral dose enters transit1 (Ain1), which transfers to transit2 without
    # absorption exactly as coded in Supplement 2.2; transit2-transit7 absorb
    # into the liver.
    d/dt(transit1) <- -ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2 - kab_int * c_int2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3 - kab_int * c_int3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4 - kab_int * c_int4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5 - kab_int * c_int5
    d/dt(transit6) <- ktr * transit5 - ktr * transit6 - kab_int * c_int6
    d/dt(transit7) <- ktr * transit6 - ktr * transit7 - kab_int * c_int7
    d/dt(colon)    <- ktr * transit7 - kfeces * colon
    d/dt(a_feces)  <- kfeces * colon

    d/dt(a_liver) <- q_liver * (c_blood - cv_liver) +
      kab_int * (c_int2 + c_int3 + c_int4 + c_int5 + c_int6 + c_int7) - r_metab
    d/dt(a_metabolized) <- r_metab
    d/dt(a_fat) <- q_fat * (c_blood - cv_fat)
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused * (c_blood - cv_rapidly_perfused)
    d/dt(a_slowly_perfused) <- q_slowly_perfused * (c_blood - cv_slowly_perfused)
    d/dt(a_blood) <- q_fat * cv_fat + q_liver * cv_liver +
      q_slowly_perfused * cv_slowly_perfused +
      q_rapidly_perfused * cv_rapidly_perfused - qc * c_blood

    # 8. Observations (umol/L = uM); deterministic model (no residual error)
    Cc      <- c_blood
    Cc_unbound <- c_blood * fu
  })
}
