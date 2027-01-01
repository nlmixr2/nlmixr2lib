Zhang_2020_methoxychlor_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (whole-body, 6-compartment flow-limited generic",
    "model with a 7-subcompartment intestinal transit chain, originally coded",
    "in Berkeley Madonna). Methoxychlor (MXC) in Sprague-Dawley rats after",
    "intravenous or oral administration (Zhang et al. 2020, Toxicol Sci).",
    "Five perfused tissue/blood pools (blood, liver, fat, rapidly perfused,",
    "slowly perfused) plus seven equal-volume intestinal lumen",
    "subcompartments (transit1-transit7), colon, feces, and a cumulative",
    "hepatic metabolism sink. Following the deposited Berkeley Madonna code",
    "(Supplementary material 2), intestinal absorption into the liver driven",
    "by QSAR-predicted in vivo permeability occurs from subcompartments 2",
    "through 7 while subcompartment 1 is a transit-only entry pool. Hepatic",
    "clearance is linear and scaled from sex-specific male or female",
    "Sprague-Dawley rat liver S9 substrate depletion via the SEXF covariate",
    "(1 = female, default used for uterotrophic QIVIVE and Figure 5;",
    "0 = male). Also reports unbound blood concentration (Cfree) using the",
    "measured rat serum fraction unbound (Table 4) for reverse dosimetry.",
    "Deterministic: no inter-individual variability or residual error is",
    "reported in the publication."
  )
  reference <- paste(
    "Zhang M, van Ravenzwaay B, Rietjens IMCM. Development of a Generic",
    "Physiologically Based Kinetic Model to Predict In Vivo Uterotrophic",
    "Responses Induced by Estrogenic Chemicals in Rats Based on In Vitro",
    "Bioassays. Toxicol Sci. 2020;173(1):19-31. doi:10.1093/toxsci/kfz216.",
    "PMID: 31626307. PMCID: PMC9186316. Hepatic S9 clearance Table 2;",
    "unbound fraction Table 4; physiology, partition coefficients and TPSA/",
    "Papp Supplementary material 1 Tables 1-3; generic Berkeley Madonna ODE",
    "structure Supplementary material 2. Physiological fractions from Brown",
    "et al. (1997); tissue/blood partition coefficients via DeJongh et al.",
    "(1997) QPPR; Caco-2 permeability via Hou et al. (2004) and Sun et al.",
    "(2002); liver S9 protein yield from Chiu and Ginsberg (2011).",
    sep = " "
  )
  vignette <- "Zhang_2020_estrogenic_chemicals_rat_pbpk"

  paper_specific_parameters <- c("sa_in", "log10_papp_caco2")

  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L",
    amount = "umol",
    weight = "kg"
  )

  # Oral dose (umol) enters transit1 (SI2 Init Ain1 = ODOSEumol);
  # IV bolus dose (umol) enters a_blood (SI2 ANe needle bolus with kd = 1e6/h).
  # To convert a dose D in mg/kg bw to umol: amt = D * WT * 1000 / 345.65.
  dosing <- c("transit1", "a_blood")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Rat body weight (SI1 Table 1 and SI2 reference value 0.25 kg,",
        "variable by study). Scales all five tissue/blood volumes linearly",
        "(v_tissue = fvol * WT) and cardiac output allometrically as",
        "15 * WT^0.74 L/h. Intestinal subcompartment volume (0.0012 L) and",
        "surface area (0.134 dm^2) are absolute and do not scale with WT."
      ),
      source_name = "BW"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Selects the sex-specific Sprague-Dawley rat liver S9 intrinsic",
        "clearance (Table 2: female 313 uL/min/mg protein vs male 448",
        "uL/min/mg protein; p < 0.0001). Set SEXF = 1 for female rat",
        "uterotrophic QIVIVE and to reproduce Figure 5; set SEXF = 0 for",
        "male rat hepatic S9 clearance."
      ),
      source_name = "Gender (Table 2 male vs female CLintS9)"
    )
  )

  compartmentData <- list(
    transit1 = list(analyte = "methoxychlor", units = "umol", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "methoxychlor", units = "umol", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "methoxychlor", units = "umol", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "methoxychlor", units = "umol", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "methoxychlor", units = "umol", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "methoxychlor", units = "umol", specimen = "administration site", verified = TRUE),
    transit7 = list(analyte = "methoxychlor", units = "umol", specimen = "administration site", verified = TRUE),
    colon = list(analyte = "methoxychlor", units = "umol", specimen = "faeces", verified = TRUE),
    a_feces = list(analyte = "methoxychlor", units = "umol", specimen = "faeces", verified = TRUE),
    a_liver = list(analyte = "methoxychlor", units = "umol", specimen = "tissue", verified = TRUE),
    a_metabolized = list(analyte = "methoxychlor", units = "umol", specimen = "not applicable", verified = TRUE),
    a_fat = list(analyte = "methoxychlor", units = "umol", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "methoxychlor", units = "umol", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "methoxychlor", units = "umol", specimen = "tissue", verified = TRUE),
    a_blood = list(analyte = "methoxychlor", units = "umol", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = NA_integer_,
    n_studies = 0L,
    age_range = "adult (reference rat physiology; literature uterotrophic studies include immature and ovariectomized adult females)",
    weight_median = "0.25 kg (reference body weight, SI1 Table 1 / SI2)",
    sex_female_pct = 50,
    disease_state = "healthy Sprague-Dawley rats",
    dose_range = "20 mg/kg bw oral (Figure 5 sensitivity analysis); 0.1-500 mg/kg bw/day oral and 3-10 mg/kg bw/day IP uterotrophic (Table 5)",
    regions = "Wageningen University, The Netherlands (in vitro S9 and RED assays); literature in vivo uterotrophic datasets",
    notes = paste(
      "Deterministic in vitro-in silico generic PBK model, not a population",
      "fit. Pooled male and female Sprague-Dawley rat liver S9 incubations",
      "(n = 3 independent studies in triplicate) provided CLintS9 (Table 2);",
      "rat serum RED assays provided fub (Table 4). No in vivo rat PK",
      "concentration-time data were available in Zhang 2020; evaluated via",
      "sensitivity analysis at 20 mg/kg bw (Figure 5) and QIVIVE against",
      "three rat uterotrophic studies (Table 5, Figures 7e and 8)."
    )
  )

  ini({
    # =====================================================================
    # Rat physiological and anatomical parameters -- SI1 Table 1 and SI2
    # (Brown et al. 1997)
    # =====================================================================
    qcc <- fixed(15)
    label("Cardiac output allometric coefficient (L/h/kg^0.74)") # SI1 Table 1 & SI2, QC = 15*BW^0.74

    fvol_fat <- fixed(0.070)
    label("Fat tissue volume; fraction of body weight (fraction)") # SI1 Table 1 & SI2, VFc = 0.07
    fvol_liver <- fixed(0.034)
    label("Liver tissue volume; fraction of body weight (fraction)") # SI1 Table 1 & SI2, VLc = 0.034
    fvol_blood <- fixed(0.074)
    label("Blood volume; fraction of body weight (fraction)") # SI1 Table 1 & SI2, VBc = 0.074
    fvol_rapidly_perfused <- fixed(0.098)
    label("Rapidly perfused tissue volume; fraction of body weight (fraction)") # SI1 Table 1 & SI2, VRc = 0.098
    fvol_slowly_perfused <- fixed(0.724)
    label("Slowly perfused tissue volume; fraction of body weight (fraction)") # SI1 Table 1 & SI2, VSc = 0.724

    fq_fat <- fixed(0.07)
    label("Fat blood flow; fraction of cardiac output (fraction)") # SI1 Table 1 & SI2, QFc = 0.07
    fq_liver <- fixed(0.25)
    label("Liver blood flow; fraction of cardiac output (fraction)") # SI1 Table 1 & SI2, QLc = 0.25
    fq_rapidly_perfused <- fixed(0.51)
    label("Rapidly perfused tissue blood flow; fraction of cardiac output (fraction)") # SI1 Table 1 & SI2, QRc = 0.51
    fq_slowly_perfused <- fixed(0.17)
    label("Slowly perfused tissue blood flow; fraction of cardiac output (fraction)") # SI1 Table 1 & SI2, QSc = 0.17

    # =====================================================================
    # Intestinal lumen geometry and transit parameters -- SI2
    # =====================================================================
    v_intestine_segment <- fixed(0.0012)
    label("Volume of each intestinal subcompartment (L)") # SI2, Vin = 0.0012 L
    sa_in <- fixed(0.134)
    label("Surface area of each intestinal subcompartment (dm^2)") # SI2, SAin = 0.134 dm^2
    lktr <- fixed(log(4.17))
    label("Transfer rate constant between intestinal subcompartments (1/h)") # SI2, kin = 4.17 /hr
    lkfeces <- fixed(log(0.0198))
    label("Transfer rate constant from colon to feces (1/h)") # SI2, kfe = 0.0198 /hr

    # =====================================================================
    # Hepatic S9 scaling -- Methods and SI2 (Chiu and Ginsberg 2011)
    # =====================================================================
    s9pgl <- fixed(87)
    label("Rat liver S9 protein yield per kg liver (g/kg)") # Methods (87 g/kg liver) & SI2, S9P = 87*1000 mg/kg

    # =====================================================================
    # Compound-specific parameters for methoxychlor (MXC)
    # =====================================================================
    log10_papp_caco2 <- fixed(-4.545)
    label("Log10 Caco-2 apparent permeability in cm/s (unitless)") # SI1 Table 3, TPSA = 18.5 A^2, Papp,Caco-2 = 28.51e-6 cm/s; -4.36 - 0.010*18.5 = -4.545

    lkp_fat <- fixed(log(187.0))
    label("Methoxychlor fat:blood partition coefficient (unitless)") # SI1 Table 2, MXC fat/blood = 187.0 (LogPow = 5.08)
    lkp_liver <- fixed(log(8.6))
    label("Methoxychlor liver:blood partition coefficient (unitless)") # SI1 Table 2, MXC liver/blood = 8.6
    lkp_rapidly_perfused <- fixed(log(8.6))
    label("Methoxychlor rapidly perfused tissue:blood partition coefficient (unitless)") # SI1 Table 2, MXC rapidly perfused/blood = 8.6
    lkp_slowly_perfused <- fixed(log(1.8))
    label("Methoxychlor slowly perfused tissue:blood partition coefficient (unitless)") # SI1 Table 2, MXC slowly perfused/blood = 1.8

    lclint_s9_female <- fixed(log(313))
    label("Methoxychlor female rat liver S9 intrinsic clearance (uL/min/mg)") # Table 2, MXC female CLint = 313 +/- 5 uL/min/mg protein
    lclint_s9_male <- fixed(log(448))
    label("Methoxychlor male rat liver S9 intrinsic clearance (uL/min/mg)") # Table 2, MXC male CLint = 448 +/- 8 uL/min/mg protein

    fu <- fixed(0.27)
    label("Methoxychlor fraction unbound in rat serum (fraction)") # Table 4, MXC rat serum fub = 0.27 +/- 0.04
  })

  model({
    # =====================================================================
    # 1. Tissue volumes (L) and blood flows (L/h) -- SI2
    # =====================================================================
    v_fat <- fvol_fat * WT
    v_liver <- fvol_liver * WT
    v_blood <- fvol_blood * WT
    v_rapidly_perfused <- fvol_rapidly_perfused * WT
    v_slowly_perfused <- fvol_slowly_perfused * WT

    qc <- qcc * WT^0.74
    q_fat <- fq_fat * qc
    q_liver <- fq_liver * qc
    q_rapidly_perfused <- fq_rapidly_perfused * qc
    q_slowly_perfused <- fq_slowly_perfused * qc

    # =====================================================================
    # 2. Absorption, partition and hepatic clearance parameters -- SI2
    # =====================================================================
    papp_invivo <- 10^(0.6836 * log10_papp_caco2 - 0.5579) * 3600 / 10
    kabin <- papp_invivo * sa_in

    ktr <- exp(lktr)
    kfeces <- exp(lkfeces)

    kp_fat <- exp(lkp_fat)
    kp_liver <- exp(lkp_liver)
    kp_rapidly_perfused <- exp(lkp_rapidly_perfused)
    kp_slowly_perfused <- exp(lkp_slowly_perfused)

    clint_s9 <- SEXF * exp(lclint_s9_female) + (1 - SEXF) * exp(lclint_s9_male)
    clint <- (s9pgl * 1000) * v_liver * (clint_s9 * 60 * 1e-6)

    # =====================================================================
    # 3. Concentrations (umol/L = uM) and venous-equilibrium outflows
    # =====================================================================
    c_in2 <- transit2 / v_intestine_segment
    c_in3 <- transit3 / v_intestine_segment
    c_in4 <- transit4 / v_intestine_segment
    c_in5 <- transit5 / v_intestine_segment
    c_in6 <- transit6 / v_intestine_segment
    c_in7 <- transit7 / v_intestine_segment

    c_liver <- a_liver / v_liver
    cv_liver <- c_liver / kp_liver
    c_fat <- a_fat / v_fat
    cv_fat <- c_fat / kp_fat
    c_rapidly_perfused <- a_rapidly_perfused / v_rapidly_perfused
    cv_rapidly_perfused <- c_rapidly_perfused / kp_rapidly_perfused
    c_slowly_perfused <- a_slowly_perfused / v_slowly_perfused
    cv_slowly_perfused <- c_slowly_perfused / kp_slowly_perfused
    c_blood <- a_blood / v_blood

    r_met <- clint * cv_liver

    # =====================================================================
    # 4. ODE system (umol/h) -- SI2 'Model calculations'
    # =====================================================================
    d/dt(transit1) <- -ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2 - kabin * c_in2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3 - kabin * c_in3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4 - kabin * c_in4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5 - kabin * c_in5
    d/dt(transit6) <- ktr * transit5 - ktr * transit6 - kabin * c_in6
    d/dt(transit7) <- ktr * transit6 - ktr * transit7 - kabin * c_in7

    d/dt(colon) <- ktr * transit7 - kfeces * colon
    d/dt(a_feces) <- kfeces * colon

    d/dt(a_liver) <- q_liver * (c_blood - cv_liver) +
      kabin * (c_in2 + c_in3 + c_in4 + c_in5 + c_in6 + c_in7) - r_met
    d/dt(a_metabolized) <- r_met

    d/dt(a_fat) <- q_fat * (c_blood - cv_fat)
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused * (c_blood - cv_rapidly_perfused)
    d/dt(a_slowly_perfused) <- q_slowly_perfused * (c_blood - cv_slowly_perfused)

    d/dt(a_blood) <- q_fat * cv_fat + q_liver * cv_liver +
      q_slowly_perfused * cv_slowly_perfused +
      q_rapidly_perfused * cv_rapidly_perfused - qc * c_blood

    # =====================================================================
    # 5. Observations (umol/L = uM). No residual error reported in source.
    # =====================================================================
    Cc <- c_blood
    Cc_unbound <- fu * c_blood
  })
}
