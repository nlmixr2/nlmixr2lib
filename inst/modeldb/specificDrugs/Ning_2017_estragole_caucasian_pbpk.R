Ning_2017_estragole_caucasian_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited, Berkeley Madonna). Six-compartment",
    "physiologically based kinetic model for the food-borne alkenylbenzene",
    "estragole and its hepatic bioactivation and detoxification pathways in",
    "the adult Caucasian human population (Ning et al. 2017, Arch Toxicol).",
    "Oral estragole enters the gastrointestinal tract (depot) and is absorbed",
    "by a first-order process directly into the liver, where five parallel",
    "saturable Michaelis-Menten microsomal reactions convert it to",
    "1'-hydroxyestragole (proximate carcinogen), 4-allylphenol,",
    "estragole-2',3'-oxide, 3'-hydroxyanethole, and minor metabolite M5.",
    "Estragole distributes via flow-limited perfusion across liver, fat,",
    "rapidly perfused tissue, slowly perfused tissue, and venous blood",
    "(with arterial blood set equal to venous blood). A coupled hepatic",
    "sub-model tracks liver 1'-hydroxyestragole and its three competing",
    "Michaelis-Menten phase-II conversions to 1'-hydroxyestragole",
    "glucuronide (detoxification, microsomal), 1'-oxoestragole (major",
    "detoxification, S9), and 1'-sulfooxyestragole (ultimate carcinogenic",
    "metabolite, S9). Physiological fractions come from Caucasian reference",
    "values (BW = 70 kg; Brown et al. 1997, Table 1), partition coefficients",
    "from the DeJongh et al. (1997) log Kow QPPR, and all 16 hepatic Vmax/Km",
    "constants from in vitro incubations with pooled mixed-gender Caucasian",
    "liver microsomes and S9 (Table 2). Deterministic model (no IIV, no",
    "residual error). Companion to Ning_2017_estragole_chinese_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Ning J, Louisse J, Spenkelink B, Wesseling S, Rietjens IMCM. (2017).",
    "Study on inter-ethnic human differences in bioactivation and",
    "detoxification of estragole using physiologically based kinetic",
    "modeling. Arch Toxicol 91(9):3093-3108.",
    "doi:10.1007/s00204-017-1941-x. PMID 28357488. PMCID PMC5562778.",
    "Model equations from Materials and methods and Supporting materials 6",
    "(structural Berkeley Madonna code); Caucasian physiological parameters",
    "from Table 1 (Brown et al. 1997); in vitro hepatic kinetic constants",
    "from Table 2.",
    sep = " "
  )
  vignette <- "Ning_2017_estragole"

  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L"
  )

  # Oral estragole enters the GI tract (`depot`; Supporting materials 6:
  # Init AGI = DOSE, where DOSE = (GDOSE * 1e-3 / 148.2) * 1e6 * BW umol).
  dosing <- "depot"

  # Parent estragole anatomical compartments (`depot`, `a_slowly_perfused`,
  # `a_rapidly_perfused`, `a_fat`, `a_liver`, `a_venous`) are canonical.
  # The nine hepatic metabolite states below are paper-mechanistic states
  # tracking 1'-hydroxyestragole in liver tissue and cumulative amounts
  # formed by each hepatic metabolic pathway (Supporting materials 6).
  paper_specific_compartments <- c(
    "a_met_he",
    "a_met_ap",
    "a_met_ee",
    "a_met_ha",
    "a_met_m5",
    "a_liver_he",
    "a_met_heg",
    "a_met_oe",
    "a_met_hes"
  )

  compartmentData <- list(
    depot = list(
      analyte = "estragole",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    a_slowly_perfused = list(
      analyte = "estragole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_rapidly_perfused = list(
      analyte = "estragole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_fat = list(
      analyte = "estragole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_liver = list(
      analyte = "estragole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_venous = list(
      analyte = "estragole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    a_met_he = list(
      analyte = "1'-hydroxyestragole (cumulative hepatic formation)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_met_ap = list(
      analyte = "4-allylphenol (cumulative hepatic formation)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_met_ee = list(
      analyte = "estragole-2',3'-oxide (cumulative hepatic formation)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_met_ha = list(
      analyte = "3'-hydroxyanethole (cumulative hepatic formation)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_met_m5 = list(
      analyte = "metabolite M5 (cumulative hepatic formation)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_liver_he = list(
      analyte = "1'-hydroxyestragole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_met_heg = list(
      analyte = "1'-hydroxyestragole glucuronide (cumulative hepatic formation)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_met_oe = list(
      analyte = "1'-oxoestragole (cumulative hepatic formation)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_met_hes = list(
      analyte = "1'-sulfooxyestragole (cumulative hepatic formation)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table 1 sets BW = 70 kg for the reference adult Caucasian",
        "individual (Brown et al. 1997). Carried here as a covariate so the",
        "model can be rescaled: all tissue volumes and scaled hepatic Vmax",
        "values scale linearly with WT, and cardiac output scales as",
        "15 * WT^0.74.",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 1L,
    age_range = "adult (reference 70 kg adult; donor ages and pool size not reported for commercial Caucasian fractions)",
    weight_median = "70 kg (Caucasian reference adult, Table 1)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Caucasian (100%)",
    disease_state = "healthy reference adult (pooled mixed-gender Caucasian liver microsomes from BD Gentest and liver S9 from Corning)",
    dose_range = "Simulated oral doses of 0.01 mg/kg bw (realistic dietary intake), 5 mg/kg bw (supplement intake), 150 mg/kg bw, and up to 300 mg/kg bw over 24 h (Figures 5-6; molecular weight of estragole = 148.2 g/mol)",
    regions = "Europe / North America (physiological reference values Brown et al. 1997; commercial Caucasian liver fractions)",
    notes = paste(
      "Deterministic in vitro-in silico PBK model (no clinical PK dataset fitted,",
      "no IIV, no residual error). Hepatic metabolic constants (Table 2) were",
      "determined in triplicate in vitro incubations using pooled mixed-gender",
      "Caucasian liver microsomes (BD Gentest) and S9 (Corning); pool donor",
      "count is not reported in the paper. Companion Chinese model:",
      "Ning_2017_estragole_chinese_pbpk.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table 1 (Caucasian, Brown et al. 1997)
    # using the structural carve-out form of Supporting materials 6.
    # All parameters are fixed constants (deterministic PBK model).
    # =====================================================================
    fvol_liver <- fixed(0.026)
    label("Liver volume, fraction of body weight (fraction)") # Table 1 (Caucasian, 2.6%)
    fvol_fat <- fixed(0.214)
    label("Fat volume, fraction of body weight (fraction)") # Table 1 (Caucasian, 21.4%)
    fvol_arterial <- fixed(0.02)
    label("Arterial blood volume, fraction of body weight (fraction)") # Supp 6 split of Table 1 blood 7.9% (0.079 * 1/4)
    fvol_venous <- fixed(0.059)
    label("Venous blood volume, fraction of body weight (fraction)") # Supp 6 split of Table 1 blood 7.9% (0.079 * 3/4; VAc + VVc = 0.079)
    fvol_rapidly_perfused_total <- fixed(0.076)
    label("Combined rapidly perfused tissue and liver volume, fraction of body weight (fraction)") # Supp 6, VRc = 0.076 - VLc (= 0.050, matching Table 1 Caucasian 5%)
    fvol_slowly_perfused_total <- fixed(0.81)
    label("Combined slowly perfused tissue, fat, and blood volume, fraction of body weight (fraction)") # Supp 6, VSc = 0.81 - VFc - VAc - VVc (= 0.517, matching Table 1 Caucasian 51.7%)

    qc_per_kg <- fixed(15)
    label("Cardiac output scaling coefficient (L/h/kg^0.74)") # Table 1 (15 L/h/kg bw^0.74) and Supp 6, QC = 15*BW**0.74
    cov_wt_flow <- fixed(0.74)
    label("Allometric exponent on cardiac output (unitless)") # Table 1 and Supp 6, QC = 15*BW**0.74
    fq_liver <- fixed(0.227)
    label("Liver blood flow, fraction of cardiac output (fraction)") # Table 1 (Caucasian, 22.7%)
    fq_fat <- fixed(0.052)
    label("Fat blood flow, fraction of cardiac output (fraction)") # Table 1 (Caucasian, 5.2%)
    fq_rapidly_perfused_total <- fixed(0.70)
    label("Combined rapidly perfused and liver blood flow, fraction of cardiac output (fraction)") # Supp 6, QRc = 0.70 - QLc (= 0.473, matching Table 1 Caucasian 47.3%)
    fq_slowly_perfused_total <- fixed(0.30)
    label("Combined slowly perfused and fat blood flow, fraction of cardiac output (fraction)") # Supp 6, QSc = 0.30 - QFc (= 0.248, matching Table 1 Caucasian 24.8%)

    # =====================================================================
    # Tissue:blood partition coefficients -- Table 1 and Supp 6
    # (DeJongh et al. 1997 QPPR from ChemBio 3D log Kow)
    # =====================================================================
    lkp_liver <- fixed(log(6.5))
    label("Estragole liver:blood partition coefficient (unitless)") # Table 1 (Caucasian, 6.5) and Supp 6, PLE = 6.5
    lkp_fat <- fixed(log(105))
    label("Estragole fat:blood partition coefficient (unitless)") # Table 1 (Caucasian, 105) and Supp 6, PFE = 105
    lkp_rapidly_perfused <- fixed(log(6.5))
    label("Estragole rapidly perfused tissue:blood partition coefficient (unitless)") # Table 1 (Caucasian, 6.5) and Supp 6, PRE = 6.5
    lkp_slowly_perfused <- fixed(log(4.1))
    label("Estragole slowly perfused tissue:blood partition coefficient (unitless)") # Table 1 (Caucasian, 4.1) and Supp 6, PSE = 4.1
    lkp_liver_he <- fixed(log(1.6))
    label("1'-Hydroxyestragole liver:blood partition coefficient (unitless)") # Table 1 (Caucasian, 1.6) and Supp 6, PLHE = 1.6

    # =====================================================================
    # Absorption and in vitro-to-in vivo scaling constants -- Methods,
    # Table 3 footnote a, and Supp 6
    # =====================================================================
    lka <- fixed(log(1))
    label("First-order GI tract absorption rate constant (1/h)") # Methods p.3096 (Ka = 1.0 h^-1) and Supp 6, Ka = 1
    mppgl <- fixed(35)
    label("Liver microsomal protein yield (mg/g)") # Methods, Table 3 footnote a, and Supp 6, MPL = 35 mg/g liver
    s9pgl <- fixed(143)
    label("Liver S9 protein yield (mg/g)") # Methods, Table 3 footnote a, and Supp 6, S9PL = 143 mg/g liver

    # =====================================================================
    # Hepatic microsomal conversion of estragole -- Table 2 (Caucasian).
    # Unscaled Vmax in nmol/min/(mg microsomal protein); Km in uM.
    # =====================================================================
    vmax_l_he_c <- fixed(1.19)
    label("Unscaled Vmax, estragole to 1'-hydroxyestragole; per mg microsomal protein (nmol/min/mg)") # Table 2 (Caucasian, 1.19 +/- 0.04)
    vmax_l_ap_c <- fixed(0.74)
    label("Unscaled Vmax, estragole to 4-allylphenol; per mg microsomal protein (nmol/min/mg)") # Table 2 (Caucasian, 0.74 +/- 0.07)
    vmax_l_ee_c <- fixed(1.85)
    label("Unscaled Vmax, estragole to estragole-2',3'-oxide; per mg microsomal protein (nmol/min/mg)") # Table 2 (Caucasian, 1.85 +/- 0.06)
    vmax_l_ha_c <- fixed(0.99)
    label("Unscaled Vmax, estragole to 3'-hydroxyanethole; per mg microsomal protein (nmol/min/mg)") # Table 2 (Caucasian, 0.99 +/- 0.08)
    vmax_l_m5_c <- fixed(1.18)
    label("Unscaled Vmax, estragole to metabolite M5; per mg microsomal protein (nmol/min/mg)") # Table 2 (Caucasian, 1.18 +/- 0.34)

    km_l_he <- fixed(62)
    label("Km, estragole to 1'-hydroxyestragole (umol/L)") # Table 2 (Caucasian, 62 +/- 9)
    km_l_ap <- fixed(308)
    label("Km, estragole to 4-allylphenol (umol/L)") # Table 2 (Caucasian, 308 +/- 71)
    km_l_ee <- fixed(146)
    label("Km, estragole to estragole-2',3'-oxide (umol/L)") # Table 2 (Caucasian, 146 +/- 15)
    km_l_ha <- fixed(429)
    label("Km, estragole to 3'-hydroxyanethole (umol/L)") # Table 2 (Caucasian, 429 +/- 80)
    km_l_m5 <- fixed(1451)
    label("Km, estragole to metabolite M5 (umol/L)") # Table 2 (Caucasian, 1451 +/- 615)

    # =====================================================================
    # Hepatic metabolism of 1'-hydroxyestragole -- Table 2 (Caucasian).
    # HEG is microsomal (scaled with mpl); OE and HES are S9 (scaled with
    # s9pl). Unscaled Vmax in nmol/min/(mg protein); Km in uM.
    # =====================================================================
    vmax_l_heg_c <- fixed(4.29)
    label("Unscaled Vmax, 1'-hydroxyestragole glucuronidation; per mg microsomal protein (nmol/min/mg)") # Table 2 (Caucasian, 4.29 +/- 0.61)
    vmax_l_oe_c <- fixed(2.8)
    label("Unscaled Vmax, 1'-hydroxyestragole oxidation to 1'-oxoestragole; per mg S9 protein (nmol/min/mg)") # Table 2 (Caucasian, 2.8 +/- 0.70)
    vmax_l_hes_c <- fixed(0.004)
    label("Unscaled Vmax, 1'-hydroxyestragole sulfation to 1'-sulfooxyestragole; per mg S9 protein (nmol/min/mg)") # Table 2 (Caucasian, 0.004 +/- 0.0005)

    km_l_heg <- fixed(4607)
    label("Km, 1'-hydroxyestragole glucuronidation (umol/L)") # Table 2 (Caucasian, 4607 +/- 878)
    km_l_oe <- fixed(521)
    label("Km, 1'-hydroxyestragole oxidation to 1'-oxoestragole (umol/L)") # Table 2 (Caucasian, 521 +/- 265)
    km_l_hes <- fixed(423)
    label("Km, 1'-hydroxyestragole sulfation to 1'-sulfooxyestragole (umol/L)") # Table 2 (Caucasian, 423 +/- 159)
  })

  model({
    # -------------------------------------------------------------------
    # 1. Back-transformations
    # -------------------------------------------------------------------
    ka <- exp(lka)
    kp_liver <- exp(lkp_liver)
    kp_fat <- exp(lkp_fat)
    kp_rapidly_perfused <- exp(lkp_rapidly_perfused)
    kp_slowly_perfused <- exp(lkp_slowly_perfused)
    kp_liver_he <- exp(lkp_liver_he)

    # -------------------------------------------------------------------
    # 2. Tissue volumes (L) and blood flows (L/h) -- Supporting materials 6
    #    Rapidly and slowly perfused tissue fractions are computed by
    #    carving out explicitly modelled compartments so total tissue
    #    volume (0.886 * WT) and cardiac output fractions (1.0) remain
    #    conserved under single-parameter sensitivity perturbations.
    # -------------------------------------------------------------------
    fv_rapidly_perfused <- fvol_rapidly_perfused_total - fvol_liver
    fv_slowly_perfused <- fvol_slowly_perfused_total - fvol_fat - fvol_arterial - fvol_venous

    v_liver <- fvol_liver * WT
    v_fat <- fvol_fat * WT
    v_rapidly_perfused <- fv_rapidly_perfused * WT
    v_slowly_perfused <- fv_slowly_perfused * WT
    v_venous <- fvol_venous * WT

    qc <- qc_per_kg * WT^cov_wt_flow
    fq_rapidly_perfused <- fq_rapidly_perfused_total - fq_liver
    fq_slowly_perfused <- fq_slowly_perfused_total - fq_fat

    q_liver <- fq_liver * qc
    q_fat <- fq_fat * qc
    q_rapidly_perfused <- fq_rapidly_perfused * qc
    q_slowly_perfused <- fq_slowly_perfused * qc

    # -------------------------------------------------------------------
    # 3. Scaled whole-liver Vmax values (umol/h) -- Supporting materials 6
    #    L = fv_liver * 1000 (g liver / kg bw).
    #    Vmax_scaled = (Vmax_c / 1000) * 60 * protein_yield * L * WT.
    # -------------------------------------------------------------------
    liver_g_per_kg <- fvol_liver * 1000
    scale_microsomal <- (60 / 1000) * mppgl * liver_g_per_kg * WT
    scale_s9 <- (60 / 1000) * s9pgl * liver_g_per_kg * WT

    vmax_l_he <- vmax_l_he_c * scale_microsomal
    vmax_l_ap <- vmax_l_ap_c * scale_microsomal
    vmax_l_ee <- vmax_l_ee_c * scale_microsomal
    vmax_l_ha <- vmax_l_ha_c * scale_microsomal
    vmax_l_m5 <- vmax_l_m5_c * scale_microsomal

    vmax_l_heg <- vmax_l_heg_c * scale_microsomal
    vmax_l_oe <- vmax_l_oe_c * scale_s9
    vmax_l_hes <- vmax_l_hes_c * scale_s9

    # -------------------------------------------------------------------
    # 4. Tissue and venous-effluent concentrations (umol/L = nmol/g liver)
    # -------------------------------------------------------------------
    c_slowly_perfused <- a_slowly_perfused / v_slowly_perfused
    cv_slowly_perfused <- c_slowly_perfused / kp_slowly_perfused

    c_rapidly_perfused <- a_rapidly_perfused / v_rapidly_perfused
    cv_rapidly_perfused <- c_rapidly_perfused / kp_rapidly_perfused

    c_fat <- a_fat / v_fat
    cv_fat <- c_fat / kp_fat

    c_liver <- a_liver / v_liver
    cv_liver <- c_liver / kp_liver

    c_venous <- a_venous / v_venous
    c_arterial <- c_venous # Supp 6, CA = CV (no pulmonary loss)

    c_liver_he <- a_liver_he / v_liver
    cv_liver_he <- c_liver_he / kp_liver_he

    # -------------------------------------------------------------------
    # 5. Saturable Michaelis-Menten hepatic metabolic rates (umol/h)
    # -------------------------------------------------------------------
    r_he <- vmax_l_he * cv_liver / (km_l_he + cv_liver)
    r_ap <- vmax_l_ap * cv_liver / (km_l_ap + cv_liver)
    r_ee <- vmax_l_ee * cv_liver / (km_l_ee + cv_liver)
    r_ha <- vmax_l_ha * cv_liver / (km_l_ha + cv_liver)
    r_m5 <- vmax_l_m5 * cv_liver / (km_l_m5 + cv_liver)

    r_heg <- vmax_l_heg * cv_liver_he / (km_l_heg + cv_liver_he)
    r_oe <- vmax_l_oe * cv_liver_he / (km_l_oe + cv_liver_he)
    r_hes <- vmax_l_hes * cv_liver_he / (km_l_hes + cv_liver_he)

    # -------------------------------------------------------------------
    # 6. Mass-balance ODE system (umol/h) -- Supporting materials 6
    # -------------------------------------------------------------------
    d/dt(depot) <- -ka * depot
    d/dt(a_slowly_perfused) <- q_slowly_perfused * (c_arterial - cv_slowly_perfused)
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused * (c_arterial - cv_rapidly_perfused)
    d/dt(a_fat) <- q_fat * (c_arterial - cv_fat)
    d/dt(a_liver) <- q_liver * (c_arterial - cv_liver) + ka * depot -
      r_he - r_ap - r_ee - r_ha - r_m5
    d/dt(a_venous) <- q_fat * cv_fat + q_rapidly_perfused * cv_rapidly_perfused +
      q_slowly_perfused * cv_slowly_perfused + q_liver * cv_liver - qc * c_venous

    # Cumulative hepatic formation of primary estragole metabolites
    d/dt(a_met_he) <- r_he
    d/dt(a_met_ap) <- r_ap
    d/dt(a_met_ee) <- r_ee
    d/dt(a_met_ha) <- r_ha
    d/dt(a_met_m5) <- r_m5

    # Hepatic 1'-hydroxyestragole sub-model and cumulative secondary metabolites
    d/dt(a_liver_he) <- r_he - r_heg - r_hes - r_oe
    d/dt(a_met_heg) <- r_heg
    d/dt(a_met_oe) <- r_oe
    d/dt(a_met_hes) <- r_hes

    # -------------------------------------------------------------------
    # 7. Outputs
    #    Cc is venous (= arterial) blood estragole concentration (umol/L).
    #    Liver metabolite concentrations/formations in umol/L are
    #    numerically equal to nmol/(g liver) at liver density 1 g/mL
    #    (Figure 5 of Ning et al. 2017).
    # -------------------------------------------------------------------
    Cc <- c_venous
    Cliver <- c_liver
    Cliver_he <- c_liver_he
    Cmet_he <- a_met_he / v_liver
    Cmet_heg <- a_met_heg / v_liver
    Cmet_oe <- a_met_oe / v_liver
    Cmet_hes <- a_met_hes / v_liver
    Amass <- a_fat + a_slowly_perfused + a_rapidly_perfused + a_liver +
      a_venous + depot + a_met_ee + a_met_ha + a_met_he + a_met_ap + a_met_m5
  })
}
