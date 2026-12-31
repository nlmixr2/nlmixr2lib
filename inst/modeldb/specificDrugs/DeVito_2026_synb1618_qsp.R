DeVito_2026_synb1618_qsp <- function() {
  description <- paste(
    "QSP. Bacterial Compartmental Absorption and Transit (BCAT) model for",
    "SYNB1618 (engineered E. coli Nissle expressing phenylalanine ammonia",
    "lyase, PAL) in human phenylketonuria (PKU) validation (DeVito and",
    "Karamched 2026). 34 mass-balance ODEs track dietary phenylalanine (Phe),",
    "PAL-produced trans-cinnamic acid (TCA), passive SYNB1618 probiotic",
    "transit across stomach, 7 small intestinal, and 3 colonic compartments,",
    "and cumulative urinary hippuric acid (HA) derived from absorbed TCA.",
    "Small intestinal Phe absorption incorporates the dynamic bidirectional",
    "epithelial transport factor beta = JBL/JAP of Hu and Borchardt (1992)",
    "as formulated in Mays and Nair (2021). Deterministic mechanistic model",
    "with no IIV or residual error. Time in hours; Phe, TCA, and HA in umol;",
    "SYNB1618 probiotic in CFU.",
    sep = " "
  )
  reference <- paste(
    "DeVito VL, Karamched BR (2026).",
    "Signed, sealed, delivered: a generalizable model for living",
    "biotherapeutic dosing and metabolism.",
    "npj Systems Biology and Applications, 2026.",
    "doi:10.1038/s41540-026-00685-4. PMID: 41872195. PMCID: PMC13053713.",
    "Tables 1, 4, and 5; Fig. 7.",
    "Bidirectional Phe transport factor beta = JBL/JAP inherited from",
    "Mays ZJ, Nair NU (2021) Biotechnol Prog 37:e3125 (doi:10.1002/btpr.3125,",
    "PMCID: PMC8271086, Table 1 and ALT-CAT aCAT.m), based on Hu M and",
    "Borchardt RT (1992) Biochim Biophys Acta 1135:233-244.",
    "Clinical validation data and PAL kinetics from Charbonneau MR et al.",
    "(2021) Commun Biol 4:898 (doi:10.1038/s42003-021-02183-1,",
    "PMCID: PMC8298439).",
    sep = " "
  )
  vignette <- "DeVito_2026_bcat_probiotic_qsp"

  units <- list(time = "h", dosing = "umol", concentration = "uM")
  dosing <- c("phe_stomach", "probiotic_stomach")

  paper_specific_compartments <- c(
    "phe_stomach",
    "phe_si1",
    "phe_si2",
    "phe_si3",
    "phe_si4",
    "phe_si5",
    "phe_si6",
    "phe_si7",
    "phe_co1",
    "phe_co2",
    "phe_co3",
    "tca_stomach",
    "tca_si1",
    "tca_si2",
    "tca_si3",
    "tca_si4",
    "tca_si5",
    "tca_si6",
    "tca_si7",
    "tca_co1",
    "tca_co2",
    "tca_co3",
    "ha_urine",
    "probiotic_stomach",
    "probiotic_si1",
    "probiotic_si2",
    "probiotic_si3",
    "probiotic_si4",
    "probiotic_si5",
    "probiotic_si6",
    "probiotic_si7",
    "probiotic_co1",
    "probiotic_co2",
    "probiotic_co3"
  )
  paper_specific_parameters <- c(
    "c_phe_blood",
    "ci_max",
    "j_uptake_ap_max",
    "j_uptake_bl_max",
    "k_colon_transit",
    "k_gastric_emptying",
    "vol_co1",
    "vol_co2",
    "vol_co3",
    "k_uptake_ap",
    "k_uptake_bl",
    "k_small_intestine_transit"
  )

  compartmentData <- list(
    phe_stomach = list(analyte = "phenylalanine", units = "umol", specimen = "administration site", verified = TRUE),
    phe_si1 = list(analyte = "phenylalanine", units = "umol", specimen = "administration site", verified = TRUE),
    phe_si2 = list(analyte = "phenylalanine", units = "umol", specimen = "administration site", verified = TRUE),
    phe_si3 = list(analyte = "phenylalanine", units = "umol", specimen = "administration site", verified = TRUE),
    phe_si4 = list(analyte = "phenylalanine", units = "umol", specimen = "administration site", verified = TRUE),
    phe_si5 = list(analyte = "phenylalanine", units = "umol", specimen = "administration site", verified = TRUE),
    phe_si6 = list(analyte = "phenylalanine", units = "umol", specimen = "administration site", verified = TRUE),
    phe_si7 = list(analyte = "phenylalanine", units = "umol", specimen = "administration site", verified = TRUE),
    phe_co1 = list(analyte = "phenylalanine", units = "umol", specimen = "administration site", verified = TRUE),
    phe_co2 = list(analyte = "phenylalanine", units = "umol", specimen = "administration site", verified = TRUE),
    phe_co3 = list(analyte = "phenylalanine", units = "umol", specimen = "administration site", verified = TRUE),
    tca_stomach = list(
      analyte = "trans-cinnamic acid",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    tca_si1 = list(analyte = "trans-cinnamic acid", units = "umol", specimen = "administration site", verified = TRUE),
    tca_si2 = list(analyte = "trans-cinnamic acid", units = "umol", specimen = "administration site", verified = TRUE),
    tca_si3 = list(analyte = "trans-cinnamic acid", units = "umol", specimen = "administration site", verified = TRUE),
    tca_si4 = list(analyte = "trans-cinnamic acid", units = "umol", specimen = "administration site", verified = TRUE),
    tca_si5 = list(analyte = "trans-cinnamic acid", units = "umol", specimen = "administration site", verified = TRUE),
    tca_si6 = list(analyte = "trans-cinnamic acid", units = "umol", specimen = "administration site", verified = TRUE),
    tca_si7 = list(analyte = "trans-cinnamic acid", units = "umol", specimen = "administration site", verified = TRUE),
    tca_co1 = list(analyte = "trans-cinnamic acid", units = "umol", specimen = "administration site", verified = TRUE),
    tca_co2 = list(analyte = "trans-cinnamic acid", units = "umol", specimen = "administration site", verified = TRUE),
    tca_co3 = list(analyte = "trans-cinnamic acid", units = "umol", specimen = "administration site", verified = TRUE),
    ha_urine = list(analyte = "hippuric acid", units = "umol", specimen = "urine", verified = TRUE),
    probiotic_stomach = list(analyte = "SYNB1618", units = "CFU", specimen = "administration site", verified = TRUE),
    probiotic_si1 = list(analyte = "SYNB1618", units = "CFU", specimen = "administration site", verified = TRUE),
    probiotic_si2 = list(analyte = "SYNB1618", units = "CFU", specimen = "administration site", verified = TRUE),
    probiotic_si3 = list(analyte = "SYNB1618", units = "CFU", specimen = "administration site", verified = TRUE),
    probiotic_si4 = list(analyte = "SYNB1618", units = "CFU", specimen = "administration site", verified = TRUE),
    probiotic_si5 = list(analyte = "SYNB1618", units = "CFU", specimen = "administration site", verified = TRUE),
    probiotic_si6 = list(analyte = "SYNB1618", units = "CFU", specimen = "administration site", verified = TRUE),
    probiotic_si7 = list(analyte = "SYNB1618", units = "CFU", specimen = "administration site", verified = TRUE),
    probiotic_co1 = list(analyte = "SYNB1618", units = "CFU", specimen = "administration site", verified = TRUE),
    probiotic_co2 = list(analyte = "SYNB1618", units = "CFU", specimen = "administration site", verified = TRUE),
    probiotic_co3 = list(analyte = "SYNB1618", units = "CFU", specimen = "administration site", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "adult",
    disease_state = paste(
      "Healthy adult volunteers administered a standardized phenylalanine meal",
      "for SYNB1618 (phenylketonuria live biotherapeutic) validation.",
      sep = " "
    ),
    dose_range = paste(
      "SYNB1618 oral doses of 1e10, 5e10, 7e10, and 1e11 CFU co-administered",
      "with a standardized meal replacement shake containing 1.017 g Phe",
      "(6156.5 umol; Charbonneau et al. 2021). 6-h cumulative urinary hippuric",
      "acid (HA) is the clinical validation endpoint (Fig. 7).",
      sep = " "
    ),
    notes = paste(
      "Deterministic mechanistic QSP model parameterized from DeVito and",
      "Karamched (2026) Tables 1 and 4, with bidirectional epithelial Phe",
      "transport constants (beta = JBL/JAP) inherited from the cited Mays and",
      "Nair (2021) ALT-CAT implementation (Hu and Borchardt 1992). Achieves",
      "~5% mean prediction error against the 4-dose Charbonneau et al. (2021)",
      "clinical urinary HA dataset (Fig. 7). No IIV or residual error reported.",
      sep = " "
    )
  )

  ini({
    # ---- Gastrointestinal transit rate constants (DeVito 2026 Table 1) ----
    k_gastric_emptying <- fixed(0.984); label("Gastric emptying rate constant, Ke (1/h)") # Table 1, row Ke = 0.984 h^-1 (ref 79)
    k_small_intestine_transit <- fixed(2.069); label("Small intestinal transit rate constant, Kt (1/h)") # Table 1, row Kt = 2.069 h^-1 (ref 33)
    k_colon_transit <- fixed(0.086); label("Colonic transit rate constant, Kct = 3 / 35 h (1/h)") # Table 1, row Kct = 0.086 h^-1 (ref 64)

    # ---- Phe, TCA, and SYNB1618 PAL parameters (DeVito 2026 Table 4) ------
    ka_phe_si <- fixed(2.88); label("Phenylalanine absorption rate constant in small intestine, ka,Phe (1/h)") # Table 4, row ka,Phe = 2.88 h^-1 (ref 42, Mays & Nair 2021)
    ka_tca_si <- fixed(2.7); label("Trans-cinnamic acid absorption rate constant in small intestine, ka,TCA (1/h)") # Table 4, row ka,TCA = 2.7 h^-1 (ref 42, Mays & Nair 2021)
    ka_tca_co <- fixed(1.35); label("Trans-cinnamic acid absorption rate constant in colon, ka,TCA,colon (1/h)") # Table 4, row ka,TCA,colon = 1.35 h^-1 (50% of SI rate)
    km_pal <- fixed(18.4); label("SYNB1618 PAL Michaelis constant for Phe, Km (uM)") # Table 4, row Km = 18.4 uM (ref 40, Charbonneau et al. 2021)
    vmax_pal <- fixed(9.72e-10); label("SYNB1618 PAL max reaction velocity, 0.972 fmol/h/CFU (umol/(h*CFU))") # Table 4, row Vmax = 0.972 fmol h^-1 CFU^-1 = 9.72e-10 umol h^-1 CFU^-1 (ref 40)

    # ---- Bidirectional Phe epithelial transport beta = JBL/JAP ------------
    # Inherited from Mays & Nair 2021 Table 1 and ALT-CAT aCAT.m (Hu & Borchardt 1992),
    # explicitly cited in DeVito 2026 Table 4 footnote.
    j_uptake_ap_max <- fixed(16.1); label("Max apical Phe uptake flux, taken from Mays and Nair 2021 (nmol/(min*mg))") # Mays & Nair 2021 Table 1 & aCAT.m JuAPmax = 16.1 nmol/(min*mg)
    km_ap <- fixed(2.7); label("Half-maximal apical Phe uptake concentration, taken from Mays and Nair 2021 (mM)") # Mays & Nair 2021 Table 1 & aCAT.m KmAP = 2.7 mM
    k_uptake_ap <- fixed(0.2); label("Nonsaturable apical Phe uptake constant, taken from Mays and Nair 2021 (nmol/(min*mg*mM))") # Mays & Nair 2021 Table 1 & aCAT.m fuAP = 0.2
    fe_ap <- fixed(0.289); label("Apical Phe efflux constant, taken from Mays and Nair 2021 (nmol/(min*mg*mM))") # Mays & Nair 2021 Table 1 & aCAT.m feAP = 0.289
    j_uptake_bl_max <- fixed(1.07); label("Max basolateral Phe uptake flux, taken from Mays and Nair 2021 (nmol/(min*mg))") # Mays & Nair 2021 Table 1 & aCAT.m JuBLmax = 1.07 nmol/(min*mg)
    km_bl <- fixed(0.18); label("Half-maximal basolateral Phe uptake concentration, taken from Mays and Nair 2021 (mM)") # Mays & Nair 2021 Table 1 & aCAT.m KmBL = 0.18 mM
    k_uptake_bl <- fixed(0.2); label("Nonsaturable basolateral Phe uptake constant, taken from Mays and Nair 2021 (nmol/(min*mg*mM))") # Mays & Nair 2021 Table 1 & aCAT.m fuBL = 0.2
    fe_bl <- fixed(0.476); label("Basolateral Phe efflux constant, taken from Mays and Nair 2021 (nmol/(min*mg*mM))") # Mays & Nair 2021 Table 1 & aCAT.m feBL = 0.476
    ci_max <- fixed(13.26); label("Max intracellular-to-luminal Phe concentration, taken from Mays and Nair 2021 (mM)") # Mays & Nair 2021 Table 1 & aCAT.m Cimax = 13.26 mM
    km_ci <- fixed(4.203); label("Luminal Phe at half-max intracellular Phe, taken from Mays and Nair 2021 (mM)") # Mays & Nair 2021 Table 1 & aCAT.m KmCi = 4.203 mM
    c_phe_blood <- fixed(0.06); label("Healthy baseline blood Phe concentration, taken from Charbonneau 2021 (mM)") # Charbonneau et al. 2021 Fig. 3d: 0.06 mmol/L healthy baseline blood Phe

    # ---- Compartment fluid volumes ----------------------------------------
    v_stomach <- fixed(0.25); label("Stomach fluid volume; assumed, not stated in source (L)") # Assumed 250 mL postprandial gastric fluid volume
    v_small_intestine <- fixed(0.417); label("Adult small intestinal compartment volume, taken from Mays and Nair 2021 (L)") # Mays & Nair 2021 Table 1 adult SI: pi*(1.25 cm)^2 * 595.5 cm / 7 = 417 mL
    vol_co1 <- fixed(0.05); label("Ascending colon luminal fluid volume, 50 mL (L)") # DeVito 2026 Methods 'Extending BCAT to the colon': 50 mL
    vol_co2 <- fixed(0.03); label("Transverse colon luminal fluid volume, 30 mL (L)") # DeVito 2026 Methods 'Extending BCAT to the colon': 30 mL
    vol_co3 <- fixed(0.02); label("Descending colon luminal fluid volume, 20 mL (L)") # DeVito 2026 Methods 'Extending BCAT to the colon': 20 mL
  })

  model({
    # Basolateral blood-to-enterocyte Phe uptake flux (nmol/(min*mg)); constant for fixed c_phe_blood
    j_bl_in <- j_uptake_bl_max * c_phe_blood / (km_bl + c_phe_blood) + k_uptake_bl * c_phe_blood

    # ---- Stomach (Table 5, Eq. 30) ----------------------------------------
    phe_s_uM <- max(phe_stomach, 0) / v_stomach
    f_s <- vmax_pal * max(probiotic_stomach, 0) * phe_s_uM / (km_pal + phe_s_uM)
    d/dt(phe_stomach) <- -k_gastric_emptying * phe_stomach - f_s
    d/dt(tca_stomach) <- f_s - k_gastric_emptying * tca_stomach
    d/dt(probiotic_stomach) <- -k_gastric_emptying * probiotic_stomach

    # ---- Small intestine compartments 1-7 (Table 5, Eq. 30) ---------------
    # Dynamic beta_i = JBL / JAP per Hu & Borchardt (1992) / Mays & Nair (2021).
    phe_si1_uM <- max(phe_si1, 0) / v_small_intestine
    clum_1 <- phe_si1_uM / 1000
    cinter_1 <- ci_max * clum_1 / (km_ci + clum_1)
    jap_1 <- (j_uptake_ap_max * clum_1 / (km_ap + clum_1) + k_uptake_ap * clum_1) - fe_ap * cinter_1
    jbl_1 <- fe_bl * cinter_1 - j_bl_in
    beta_1 <- ifelse(jap_1 > 1e-12, max(jbl_1 / jap_1, 0), 0)
    f_si1 <- vmax_pal * max(probiotic_si1, 0) * phe_si1_uM / (km_pal + phe_si1_uM)
    d/dt(phe_si1) <- k_gastric_emptying * phe_stomach - k_small_intestine_transit * phe_si1 - beta_1 * ka_phe_si * phe_si1 - f_si1
    d/dt(tca_si1) <- k_gastric_emptying * tca_stomach + f_si1 - k_small_intestine_transit * tca_si1 - ka_tca_si * tca_si1
    d/dt(probiotic_si1) <- k_gastric_emptying * probiotic_stomach - k_small_intestine_transit * probiotic_si1

    phe_si2_uM <- max(phe_si2, 0) / v_small_intestine
    clum_2 <- phe_si2_uM / 1000
    cinter_2 <- ci_max * clum_2 / (km_ci + clum_2)
    jap_2 <- (j_uptake_ap_max * clum_2 / (km_ap + clum_2) + k_uptake_ap * clum_2) - fe_ap * cinter_2
    jbl_2 <- fe_bl * cinter_2 - j_bl_in
    beta_2 <- ifelse(jap_2 > 1e-12, max(jbl_2 / jap_2, 0), 0)
    f_si2 <- vmax_pal * max(probiotic_si2, 0) * phe_si2_uM / (km_pal + phe_si2_uM)
    d/dt(phe_si2) <- k_small_intestine_transit * (phe_si1 - phe_si2) - beta_2 * ka_phe_si * phe_si2 - f_si2
    d/dt(tca_si2) <- k_small_intestine_transit * (tca_si1 - tca_si2) + f_si2 - ka_tca_si * tca_si2
    d/dt(probiotic_si2) <- k_small_intestine_transit * (probiotic_si1 - probiotic_si2)

    phe_si3_uM <- max(phe_si3, 0) / v_small_intestine
    clum_3 <- phe_si3_uM / 1000
    cinter_3 <- ci_max * clum_3 / (km_ci + clum_3)
    jap_3 <- (j_uptake_ap_max * clum_3 / (km_ap + clum_3) + k_uptake_ap * clum_3) - fe_ap * cinter_3
    jbl_3 <- fe_bl * cinter_3 - j_bl_in
    beta_3 <- ifelse(jap_3 > 1e-12, max(jbl_3 / jap_3, 0), 0)
    f_si3 <- vmax_pal * max(probiotic_si3, 0) * phe_si3_uM / (km_pal + phe_si3_uM)
    d/dt(phe_si3) <- k_small_intestine_transit * (phe_si2 - phe_si3) - beta_3 * ka_phe_si * phe_si3 - f_si3
    d/dt(tca_si3) <- k_small_intestine_transit * (tca_si2 - tca_si3) + f_si3 - ka_tca_si * tca_si3
    d/dt(probiotic_si3) <- k_small_intestine_transit * (probiotic_si2 - probiotic_si3)

    phe_si4_uM <- max(phe_si4, 0) / v_small_intestine
    clum_4 <- phe_si4_uM / 1000
    cinter_4 <- ci_max * clum_4 / (km_ci + clum_4)
    jap_4 <- (j_uptake_ap_max * clum_4 / (km_ap + clum_4) + k_uptake_ap * clum_4) - fe_ap * cinter_4
    jbl_4 <- fe_bl * cinter_4 - j_bl_in
    beta_4 <- ifelse(jap_4 > 1e-12, max(jbl_4 / jap_4, 0), 0)
    f_si4 <- vmax_pal * max(probiotic_si4, 0) * phe_si4_uM / (km_pal + phe_si4_uM)
    d/dt(phe_si4) <- k_small_intestine_transit * (phe_si3 - phe_si4) - beta_4 * ka_phe_si * phe_si4 - f_si4
    d/dt(tca_si4) <- k_small_intestine_transit * (tca_si3 - tca_si4) + f_si4 - ka_tca_si * tca_si4
    d/dt(probiotic_si4) <- k_small_intestine_transit * (probiotic_si3 - probiotic_si4)

    phe_si5_uM <- max(phe_si5, 0) / v_small_intestine
    clum_5 <- phe_si5_uM / 1000
    cinter_5 <- ci_max * clum_5 / (km_ci + clum_5)
    jap_5 <- (j_uptake_ap_max * clum_5 / (km_ap + clum_5) + k_uptake_ap * clum_5) - fe_ap * cinter_5
    jbl_5 <- fe_bl * cinter_5 - j_bl_in
    beta_5 <- ifelse(jap_5 > 1e-12, max(jbl_5 / jap_5, 0), 0)
    f_si5 <- vmax_pal * max(probiotic_si5, 0) * phe_si5_uM / (km_pal + phe_si5_uM)
    d/dt(phe_si5) <- k_small_intestine_transit * (phe_si4 - phe_si5) - beta_5 * ka_phe_si * phe_si5 - f_si5
    d/dt(tca_si5) <- k_small_intestine_transit * (tca_si4 - tca_si5) + f_si5 - ka_tca_si * tca_si5
    d/dt(probiotic_si5) <- k_small_intestine_transit * (probiotic_si4 - probiotic_si5)

    phe_si6_uM <- max(phe_si6, 0) / v_small_intestine
    clum_6 <- phe_si6_uM / 1000
    cinter_6 <- ci_max * clum_6 / (km_ci + clum_6)
    jap_6 <- (j_uptake_ap_max * clum_6 / (km_ap + clum_6) + k_uptake_ap * clum_6) - fe_ap * cinter_6
    jbl_6 <- fe_bl * cinter_6 - j_bl_in
    beta_6 <- ifelse(jap_6 > 1e-12, max(jbl_6 / jap_6, 0), 0)
    f_si6 <- vmax_pal * max(probiotic_si6, 0) * phe_si6_uM / (km_pal + phe_si6_uM)
    d/dt(phe_si6) <- k_small_intestine_transit * (phe_si5 - phe_si6) - beta_6 * ka_phe_si * phe_si6 - f_si6
    d/dt(tca_si6) <- k_small_intestine_transit * (tca_si5 - tca_si6) + f_si6 - ka_tca_si * tca_si6
    d/dt(probiotic_si6) <- k_small_intestine_transit * (probiotic_si5 - probiotic_si6)

    phe_si7_uM <- max(phe_si7, 0) / v_small_intestine
    clum_7 <- phe_si7_uM / 1000
    cinter_7 <- ci_max * clum_7 / (km_ci + clum_7)
    jap_7 <- (j_uptake_ap_max * clum_7 / (km_ap + clum_7) + k_uptake_ap * clum_7) - fe_ap * cinter_7
    jbl_7 <- fe_bl * cinter_7 - j_bl_in
    beta_7 <- ifelse(jap_7 > 1e-12, max(jbl_7 / jap_7, 0), 0)
    f_si7 <- vmax_pal * max(probiotic_si7, 0) * phe_si7_uM / (km_pal + phe_si7_uM)
    d/dt(phe_si7) <- k_small_intestine_transit * (phe_si6 - phe_si7) - beta_7 * ka_phe_si * phe_si7 - f_si7
    d/dt(tca_si7) <- k_small_intestine_transit * (tca_si6 - tca_si7) + f_si7 - ka_tca_si * tca_si7
    d/dt(probiotic_si7) <- k_small_intestine_transit * (probiotic_si6 - probiotic_si7)

    # ---- Colon compartments 1-3 (Table 5, Eq. 30) -------------------------
    phe_co1_uM <- max(phe_co1, 0) / vol_co1
    f_co1 <- vmax_pal * max(probiotic_co1, 0) * phe_co1_uM / (km_pal + phe_co1_uM)
    d/dt(phe_co1) <- k_small_intestine_transit * phe_si7 - k_colon_transit * phe_co1 - f_co1
    d/dt(tca_co1) <- k_small_intestine_transit * tca_si7 + f_co1 - (k_colon_transit + ka_tca_co) * tca_co1
    d/dt(probiotic_co1) <- k_small_intestine_transit * probiotic_si7 - k_colon_transit * probiotic_co1

    phe_co2_uM <- max(phe_co2, 0) / vol_co2
    f_co2 <- vmax_pal * max(probiotic_co2, 0) * phe_co2_uM / (km_pal + phe_co2_uM)
    d/dt(phe_co2) <- k_colon_transit * (phe_co1 - phe_co2) - f_co2
    d/dt(tca_co2) <- k_colon_transit * (tca_co1 - tca_co2) + f_co2 - ka_tca_co * tca_co2
    d/dt(probiotic_co2) <- k_colon_transit * (probiotic_co1 - probiotic_co2)

    phe_co3_uM <- max(phe_co3, 0) / vol_co3
    f_co3 <- vmax_pal * max(probiotic_co3, 0) * phe_co3_uM / (km_pal + phe_co3_uM)
    d/dt(phe_co3) <- k_colon_transit * (phe_co2 - phe_co3) - f_co3
    d/dt(tca_co3) <- k_colon_transit * (tca_co2 - tca_co3) + f_co3 - ka_tca_co * tca_co3
    d/dt(probiotic_co3) <- k_colon_transit * (probiotic_co2 - probiotic_co3)

    # ---- Cumulative urinary hippuric acid (Table 5) -----------------------
    d/dt(ha_urine) <- ka_tca_si * (tca_si1 + tca_si2 + tca_si3 + tca_si4 + tca_si5 + tca_si6 + tca_si7) +
      ka_tca_co * (tca_co1 + tca_co2 + tca_co3)

    # Urinary hippuric acid expressed in mg (MW of hippuric acid = 179.17 g/mol)
    ha_urine_mg <- ha_urine * 0.17917
  })
}
