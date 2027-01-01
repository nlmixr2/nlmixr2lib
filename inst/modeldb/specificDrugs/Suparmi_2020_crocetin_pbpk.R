Suparmi_2020_crocetin_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited, Berkeley Madonna). Human six-compartment",
    "physiologically based kinetic model for the dietary carotenoid crocetin",
    "after oral intake (Suparmi et al. 2020). Perfusion-limited compartments",
    "for liver, fat, rapidly perfused tissues, slowly perfused tissues, and",
    "blood, plus a first-order oral absorption compartment (stomach / GI tract",
    "draining into liver). Hepatic metabolic depletion was not observed during",
    "60-min incubations with pooled primary human hepatocytes (HEP10), so",
    "hepatic clearance was set to zero (CLint,in vivo = 0 L/h) in the paper.",
    "Tissue:blood partition coefficients were predicted by Berezhkovskiy (2004);",
    "human physiological parameters follow Brown et al. (1997). Deterministic",
    "typical-value model: the source reports no IIV and no residual error.",
    "Companion model: Suparmi_2020_bixin_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Suparmi S, de Haan L, Spenkelink A, Louisse J, Beekmann K, Rietjens IMCM.",
    "Combining In Vitro Data and Physiologically Based Kinetic Modeling",
    "Facilitates Reverse Dosimetry to Define In Vivo Dose-Response Curves for",
    "Bixin- and Crocetin-Induced Activation of PPARgamma in Humans.",
    "Mol Nutr Food Res. 2020;64(2):1900880.",
    "doi:10.1002/mnfr.201900880. PMID:31846197; PMCID:PMC7003908.",
    "Human physiology Table S1; crocetin physicochemical parameters and",
    "partition coefficients Table S2; ODE structure Supporting Information 3;",
    "negligible hepatic clearance (CLint,in vivo = 0) Results.",
    sep = " "
  )
  vignette <- "Suparmi_2020_bixin_crocetin_pbpk"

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
      default_value = 70,
      notes = paste(
        "Scales every tissue volume linearly (L, unit tissue density) and",
        "cardiac output allometrically (15 * WT^0.74 L/h; Brown et al. 1997).",
        "Reference adult Caucasian body weight is 70 kg (Table S1 and SI3).",
        "An oral dose of D mg/kg bw enters stomach as D * WT * 1000 / 328.4 umol."
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    stomach = list(
      analyte = "crocetin",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    a_liver = list(
      analyte = "crocetin",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_fat = list(
      analyte = "crocetin",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_rapidly_perfused = list(
      analyte = "crocetin",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_slowly_perfused = list(
      analyte = "crocetin",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_blood = list(
      analyte = "crocetin",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult (reference 70 kg Caucasian adult)",
    weight_median = "70 kg (reference human body weight, Table S1)",
    disease_state = "healthy reference adult",
    dose_range = paste(
      "Model evaluation at 0.125, 0.25, and 0.374 mg/kg bw single oral doses",
      "(Umigai et al. 2011 human kinetic study); sensitivity analysis at",
      "0.25 mg/kg bw; reverse dosimetry span up to ~5,000 mg/kg bw (Figure 6)"
    ),
    regions = "The Netherlands (Wageningen University); reference physiology Brown et al. 1997",
    notes = paste(
      "Deterministic in vitro-in silico PBK model, not fitted to individual",
      "clinical data (n_subjects = 0). Human physiological parameters are from",
      "Brown et al. (1997) (Table S1); tissue:blood partition coefficients were",
      "calculated by Berezhkovskiy (2004) (Table S2). Crocetin showed no clear",
      "depletion over 60 min in pooled mixed-gender primary human hepatocytes",
      "(HEP10, 3 uM, n = 3 replicates; Figure 4), so hepatic clearance was set",
      "to zero (CLint,in vivo = 0) in the PBK model."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table S1 and SI3 (Brown et al. 1997).
    # Deterministic PBK model: all literature constants are wrapped in fixed().
    # =====================================================================
    qcc <- fixed(15)
    label("Cardiac output allometric coefficient (L/h/kg^0.74)") # Table S1 QC = 15 L/h/kg0.74; SI3 QC = 15*BW^0.74
    cov_wt_qc <- fixed(0.74)
    label("Allometric exponent on cardiac output (unitless)") # Table S1 kg0.74; SI3 QC = 15*BW^0.74

    # Tissue volumes as fractions of body weight (Table S1 % BW; SI3 V*c)
    fvol_fat <- fixed(0.214)
    label("Fat tissue volume; fraction of body weight (fraction)") # Table S1 VFc = 21.4%; SI3 VFc = 0.214
    fvol_liver <- fixed(0.026)
    label("Liver tissue volume; fraction of body weight (fraction)") # Table S1 VLc = 2.6%; SI3 VLc = 0.026
    fvol_blood <- fixed(0.079)
    label("Blood volume; fraction of body weight (fraction)") # Table S1 VBc = 7.9%; SI3 VBc = 0.079
    fvol_rapidly_perfused <- fixed(0.05)
    label("Rapidly perfused tissue volume; fraction of body weight (fraction)") # Table S1 VRc = 5.0%; SI3 VRc = 0.05
    fvol_slowly_perfused <- fixed(0.596)
    label("Slowly perfused tissue volume; fraction of body weight (fraction)") # Table S1 VSc = 59.6%; SI3 VSc = 0.596

    # Tissue blood flows as fractions of cardiac output (Table S1 %; SI3 Q*c)
    fq_fat <- fixed(0.052)
    label("Fat blood flow; fraction of cardiac output (fraction)") # Table S1 QFc = 5.2%; SI3 QFc = 0.052
    fq_liver <- fixed(0.227)
    label("Liver blood flow; fraction of cardiac output (fraction)") # Table S1 QLc = 22.7%; SI3 QLc = 0.227
    fq_rapidly_perfused <- fixed(0.473)
    label("Rapidly perfused tissue blood flow; fraction of cardiac output (fraction)") # Table S1 QRc = 47.3%; SI3 QRc = 0.473
    fq_slowly_perfused <- fixed(0.248)
    label("Slowly perfused tissue blood flow; fraction of cardiac output (fraction)") # Table S1 QSc = 24.8%; SI3 QSc = 0.248

    # =====================================================================
    # Physicochemical parameters -- Table S2 (Berezhkovskiy 2004).
    # Tissue:blood partition coefficients (unitless).
    # =====================================================================
    lkp_fat <- fixed(log(1.5))
    label("Crocetin fat:blood partition coefficient (unitless)") # Table S2 Crocetin Fat = 1.5
    lkp_liver <- fixed(log(10))
    label("Crocetin liver:blood partition coefficient (unitless)") # Table S2 Crocetin Liver = 10
    lkp_rapidly_perfused <- fixed(log(10))
    label("Crocetin rapidly perfused tissue:blood partition coefficient (unitless)") # Table S2 Crocetin Rapidly perfused = 10
    lkp_slowly_perfused <- fixed(log(6.1))
    label("Crocetin slowly perfused tissue:blood partition coefficient (unitless)") # Table S2 Crocetin Slowly perfused = 6.1

    # =====================================================================
    # Kinetic parameters -- Methods and Results.
    # Hepatic clearance was assumed negligible (CLint,in vivo = 0) based on
    # 60-min HEP10 incubations (Figure 4), so no hepatic elimination sink
    # is included in the ODEs.
    # =====================================================================
    lka <- fixed(log(1))
    label("First-order oral absorption rate constant from GI tract to liver (1/h)") # Methods & SI3 ka = 1 /h (assumed fast and complete uptake)
  })

  model({
    # ---------------------------------------------------------------------
    # 1. Tissue volumes (L) and blood flows (L/h) -- SI3
    # ---------------------------------------------------------------------
    v_fat <- fvol_fat * WT
    v_liver <- fvol_liver * WT
    v_blood <- fvol_blood * WT
    v_rapidly_perfused <- fvol_rapidly_perfused * WT
    v_slowly_perfused <- fvol_slowly_perfused * WT

    qc <- qcc * WT^cov_wt_qc
    q_fat <- fq_fat * qc
    q_liver <- fq_liver * qc
    q_rapidly_perfused <- fq_rapidly_perfused * qc
    q_slowly_perfused <- fq_slowly_perfused * qc

    # ---------------------------------------------------------------------
    # 2. Partition coefficients and absorption rate
    # ---------------------------------------------------------------------
    kp_fat <- exp(lkp_fat)
    kp_liver <- exp(lkp_liver)
    kp_rapidly_perfused <- exp(lkp_rapidly_perfused)
    kp_slowly_perfused <- exp(lkp_slowly_perfused)
    ka <- exp(lka)

    # ---------------------------------------------------------------------
    # 3. Concentrations (umol/L = uM) and venous-equilibrium outflows
    # ---------------------------------------------------------------------
    c_blood <- a_blood / v_blood
    cv_liver <- (a_liver / v_liver) / kp_liver
    cv_fat <- (a_fat / v_fat) / kp_fat
    cv_rapidly_perfused <- (a_rapidly_perfused / v_rapidly_perfused) / kp_rapidly_perfused
    cv_slowly_perfused <- (a_slowly_perfused / v_slowly_perfused) / kp_slowly_perfused

    # ---------------------------------------------------------------------
    # 4. Mass-balance ODE system (umol, umol/h) -- SI3 with CLint = 0
    # ---------------------------------------------------------------------
    d/dt(stomach) <- -ka * stomach
    d/dt(a_liver) <- ka * stomach + q_liver * (c_blood - cv_liver)
    d/dt(a_fat) <- q_fat * (c_blood - cv_fat)
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused * (c_blood - cv_rapidly_perfused)
    d/dt(a_slowly_perfused) <- q_slowly_perfused * (c_blood - cv_slowly_perfused)
    d/dt(a_blood) <- q_fat * cv_fat + q_liver * cv_liver +
      q_slowly_perfused * cv_slowly_perfused +
      q_rapidly_perfused * cv_rapidly_perfused - qc * c_blood

    # ---------------------------------------------------------------------
    # 5. Observation variable: whole-blood crocetin concentration (umol/L = uM)
    # ---------------------------------------------------------------------
    Cc <- c_blood
  })
}
