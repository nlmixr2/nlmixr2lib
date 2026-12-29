Himstedt_2020_lung_retention_rat <- function() {
  description <- paste(
    "Preclinical (rat). Semi-mechanistic regional lung-distribution PK",
    "model for four intravenously infused drugs -- salmeterol, fluticasone",
    "propionate, linezolid and indomethacin -- in anaesthetised male Han",
    "Wistar rats (Himstedt et al. 2020). Each drug has an empirical",
    "systemic disposition model (two-compartment for salmeterol,",
    "fluticasone propionate and linezolid; one-compartment for",
    "indomethacin) feeding three perfusion-limited 'virtual' lung tissue",
    "compartments (trachea, bronchi, alveolar parenchyma) that do not",
    "return mass to the systemic model. Tissue uptake is driven by",
    "unbound plasma drug: flux = Q_tissue * fu * (Cplasma - Ctissue / Kp).",
    "The three tissue blood flows were estimated jointly across all four",
    "drugs and are shared here; the tissue-to-plasma partition",
    "coefficients are drug- and tissue-specific. The four drugs are",
    "independent parallel subsystems in one file (dose the drug's own",
    "central compartment). A salmeterol Emax layer driven by the unbound",
    "bronchial concentration reproduces the paper's EC50 simulation.",
    "Amounts are per kg body weight (nmol/kg) and concentrations are nM.",
    "Naive pooled two-stage fit in Phoenix: no between-animal variability",
    "and no reported residual-error estimates."
  )
  reference <- paste(
    "Himstedt A, Braun C, Wicha SG, Borghardt JM. Towards a Quantitative",
    "Mechanistic Understanding of Localized Pulmonary Tissue Retention-A",
    "Combined In Vivo/In Silico Approach Based on Four Model Drugs.",
    "Pharmaceutics. 2020;12(5):408. doi:10.3390/pharmaceutics12050408."
  )
  vignette <- "Himstedt_2020_lung_retention_rat"
  units <- list(time = "h", dosing = "nmol/kg", concentration = "nM")
  dosing <- c("central_salmeterol", "central_fluticasonepropionate", "central_linezolid", "central_indomethacin")

  # No covariates: every volume, flow and tissue weight is normalised to
  # body weight (L/kg, L/h/kg, kg tissue per kg body weight), so the model
  # is simulated per kg and body weight does not enter as a covariate.
  covariateData <- list()

  compartmentData <- list(
    central_salmeterol = list(analyte = "salmeterol", units = "nmol/kg", specimen = "plasma", verified = TRUE),
    peripheral1_salmeterol = list(analyte = "salmeterol", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    trachea_salmeterol = list(analyte = "salmeterol", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    bronchi_salmeterol = list(analyte = "salmeterol", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    alveolar_salmeterol = list(analyte = "salmeterol", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    central_fluticasonepropionate = list(
      analyte = "fluticasone propionate",
      units = "nmol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_fluticasonepropionate = list(
      analyte = "fluticasone propionate",
      units = "nmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    trachea_fluticasonepropionate = list(
      analyte = "fluticasone propionate",
      units = "nmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    bronchi_fluticasonepropionate = list(
      analyte = "fluticasone propionate",
      units = "nmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    alveolar_fluticasonepropionate = list(
      analyte = "fluticasone propionate",
      units = "nmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_linezolid = list(analyte = "linezolid", units = "nmol/kg", specimen = "plasma", verified = TRUE),
    peripheral1_linezolid = list(analyte = "linezolid", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    trachea_linezolid = list(analyte = "linezolid", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    bronchi_linezolid = list(analyte = "linezolid", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    alveolar_linezolid = list(analyte = "linezolid", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    central_indomethacin = list(analyte = "indomethacin", units = "nmol/kg", specimen = "plasma", verified = TRUE),
    trachea_indomethacin = list(analyte = "indomethacin", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    bronchi_indomethacin = list(analyte = "indomethacin", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    alveolar_indomethacin = list(analyte = "indomethacin", units = "nmol/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat (male Han Wistar, Janvier Labs)",
    n_subjects = 50L,
    n_studies = 5L,
    age_range = "adult",
    weight_range = "250-332 g (pooled mean 281 g, 9.3% CV; model reference 0.28 kg)",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy rats under isoflurane anaesthesia, intubated and",
      "spontaneously breathing, with carotid-artery (sampling) and",
      "jugular-vein (infusion) catheters."
    ),
    dose_range = paste(
      "Constant i.v. infusion for up to 1 h at 10 mL/h/kg: salmeterol",
      "2 mg/kg/h, fluticasone propionate 2 mg/kg/h, linezolid 4 mg/kg/h,",
      "indomethacin 0.5 mg/kg/h (Table S4). Infusions were stopped at",
      "0.25 h or 0.75 h in the animals sacrificed at those times. An",
      "additional salmeterol i.v. bolus study (4.81 umol/kg, n = 4)",
      "supported the systemic salmeterol model."
    ),
    regions = "Germany (Boehringer Ingelheim, Biberach)",
    notes = paste(
      "Destructive tissue sampling: trachea, bronchi (to the third airway",
      "generation) and alveolar parenchyma at 0.25, 0.75, 2 and 4 h after",
      "the start of infusion, 3 rats per time point and drug (one",
      "salmeterol and one fluticasone propionate 0.25-h rat excluded for",
      "para-venous administration), giving 46 infused rats (Table S4 N",
      "11 + 11 + 12 + 12) plus 4 rats in the salmeterol bolus study (50 in",
      "total; one study per drug plus the bolus study); dense plasma sampling",
      "averaging 67 samples per drug (Table S4). Fraction unbound in",
      "plasma measured in house (Supplementary Table S1)."
    )
  )

  ini({
    # Systemic disposition. Stage 1 of the authors' two-stage fit
    # estimated these from plasma data per drug; stage 2 froze them
    # (Supplementary Material 2, 'fixef(...(freeze))'). Values are the
    # unrounded frozen values of the authors' Phoenix code, which round
    # to Himstedt 2020 Table 1.

    # --- Salmeterol (two-compartment) ---
    lcl_salmeterol <- log(3.86488)
    label("Salmeterol systemic clearance CL (L/h/kg)") # Table 1 CL 3.86 (6.07% CV); code tvClsal = 3.86488
    lvc_salmeterol <- log(0.12328)
    label("Salmeterol central volume VC (L/kg)") # Table 1 VC 0.123 (16.2% CV); code tvVsal = 0.12328
    lq_salmeterol <- log(3.24267)
    label("Salmeterol intercompartmental clearance Q (L/h/kg)") # Table 1 Q 3.24 (21.1% CV); code tvCl2sal = 3.24267
    lvp_salmeterol <- log(3.76907)
    label("Salmeterol peripheral volume VP (L/kg)") # Table 1 VP 3.77 (14.6% CV); code tvV2sal = 3.76907

    # --- Fluticasone propionate (two-compartment) ---
    lcl_fluticasonepropionate <- log(3.37369)
    label("Fluticasone propionate systemic clearance CL (L/h/kg)") # Table 1 CL 3.37 (3.42% CV); code tvClfp = 3.37369
    lvc_fluticasonepropionate <- log(0.223336)
    label("Fluticasone propionate central volume VC (L/kg)") # Table 1 VC 0.223 (56.0% CV); code tvVfp = 0.223336
    lq_fluticasonepropionate <- log(4.71991)
    label("Fluticasone propionate intercompartmental clearance Q (L/h/kg)") # Table 1 Q 4.72 (12.8% CV); code tvCl2fp = 4.71991
    lvp_fluticasonepropionate <- log(2.40999)
    label("Fluticasone propionate peripheral volume VP (L/kg)") # Table 1 VP 2.41 (8.18% CV); code tvV2fp = 2.40999

    # --- Linezolid (two-compartment) ---
    lcl_linezolid <- log(0.279411)
    label("Linezolid systemic clearance CL (L/h/kg)") # Table 1 CL 0.279 (2.22% CV); code tvCllin = 0.279411
    lvc_linezolid <- log(0.32044)
    label("Linezolid central volume VC (L/kg)") # Table 1 VC 0.320 (19.7% CV); code tvVlin = 0.32044
    lq_linezolid <- log(2.79208)
    label("Linezolid intercompartmental clearance Q (L/h/kg)") # Table 1 Q 2.79 (34.9% CV); code tvCl2lin = 2.79208
    lvp_linezolid <- log(0.627917)
    label("Linezolid peripheral volume VP (L/kg)") # Table 1 VP 0.628 (9.96% CV); code tvV2lin = 0.627917

    # --- Indomethacin (one-compartment) ---
    lcl_indomethacin <- log(0.0691472)
    label("Indomethacin systemic clearance CL (L/h/kg)") # Table 1 CL 0.0691 (11.0% CV); code tvClind = 0.0691472
    lvc_indomethacin <- log(0.153778)
    label("Indomethacin central volume VC (L/kg)") # Table 1 VC 0.154 (5.27% CV); code tvVind = 0.153778

    # Fraction unbound in plasma, measured in house and held constant
    # (Supplementary Material 2 constants Ff_*; Supplementary Table S1
    # lists the matching plasma protein binding 1 - fu).
    fu_salmeterol <- fixed(0.0139)
    label("Salmeterol fraction unbound in rat plasma (fraction)") # Suppl. Material 2 Ff_sal = 0.0139; Table S1 PPB 98.6%
    fu_fluticasonepropionate <- fixed(0.0153)
    label("Fluticasone propionate fraction unbound in rat plasma (fraction)") # Suppl. Material 2 Ff_fp = 0.0153; Table S1 PPB 98.5%
    fu_linezolid <- fixed(0.732)
    label("Linezolid fraction unbound in rat plasma (fraction)") # Suppl. Material 2 Ff_lin = 0.732; Table S1 PPB 26.8%
    fu_indomethacin <- fixed(0.024)
    label("Indomethacin fraction unbound in rat plasma (fraction)") # Suppl. Material 2 Ff_ind = 0.024; Table S1 PPB 97.6%

    # Tissue blood flows, estimated simultaneously across all four drugs
    # (Table 1 footnote 1) and therefore shared by every drug subsystem.
    lq_trachea <- log(0.054)
    label("Tracheal blood flow QT (L/h/kg)") # Table 1 QT 0.054 (14.3% CV)
    lq_bronchi <- log(0.777)
    label("Bronchial blood flow QB (L/h/kg)") # Table 1 QB 0.777 (21.5% CV)
    lq_alveolar <- log(10.6)
    label("Alveolar-parenchyma blood flow QA (L/h/kg)") # Table 1 QA 10.6 (10.7% CV)

    # Tissue-to-plasma partition coefficients (Table 1, stage 2).
    lkp_trachea_salmeterol <- log(6.52)
    label("Salmeterol trachea-to-plasma partition coefficient Kp,T (unitless)") # Table 1 Kp,T 6.52 (7.04% CV)
    lkp_bronchi_salmeterol <- log(18.6)
    label("Salmeterol bronchi-to-plasma partition coefficient Kp,B (unitless)") # Table 1 Kp,B 18.6 (12.2% CV)
    lkp_alveolar_salmeterol <- log(39.3)
    label("Salmeterol alveolar-parenchyma-to-plasma partition coefficient Kp,A (unitless)") # Table 1 Kp,A 39.3 (8.10% CV)

    lkp_trachea_fluticasonepropionate <- log(5.21)
    label("Fluticasone propionate trachea-to-plasma partition coefficient Kp,T (unitless)") # Table 1 Kp,T 5.21 (16.9% CV)
    lkp_bronchi_fluticasonepropionate <- log(6.64)
    label("Fluticasone propionate bronchi-to-plasma partition coefficient Kp,B (unitless)") # Table 1 Kp,B 6.64 (13.2% CV)
    lkp_alveolar_fluticasonepropionate <- log(5.84)
    label("Fluticasone propionate alveolar-parenchyma-to-plasma partition coefficient Kp,A (unitless)") # Table 1 Kp,A 5.84 (10.6% CV)

    lkp_trachea_linezolid <- log(0.404)
    label("Linezolid trachea-to-plasma partition coefficient Kp,T (unitless)") # Table 1 Kp,T 0.404 (11.2% CV)
    lkp_bronchi_linezolid <- log(0.534)
    label("Linezolid bronchi-to-plasma partition coefficient Kp,B (unitless)") # Table 1 Kp,B 0.534 (6.52% CV)
    lkp_alveolar_linezolid <- log(0.785)
    label("Linezolid alveolar-parenchyma-to-plasma partition coefficient Kp,A (unitless)") # Table 1 Kp,A 0.785 (5.11% CV)

    lkp_trachea_indomethacin <- log(0.356)
    label("Indomethacin trachea-to-plasma partition coefficient Kp,T (unitless)") # Table 1 Kp,T 0.356 (20.2% CV)
    lkp_bronchi_indomethacin <- log(0.249)
    label("Indomethacin bronchi-to-plasma partition coefficient Kp,B (unitless)") # Table 1 Kp,B 0.249 (16.0% CV)
    lkp_alveolar_indomethacin <- log(0.384)
    label("Indomethacin alveolar-parenchyma-to-plasma partition coefficient Kp,A (unitless)") # Table 1 Kp,A 0.384 (35.5% CV)

    # Salmeterol Emax layer (Equations 5-6). Not fitted: Emax is set to
    # 100% and the unbound EC50 is the total-lung EC50 of 36 nM
    # (Hendrickx et al., methacholine-induced bronchoconstriction)
    # scaled by fu / Kp,B; the paper quotes the result as 0.0271 nM.
    lemax_salmeterol <- fixed(log(100))
    label("Salmeterol maximum effect Emax (%)") # Section 2.6, 'Emax represents the maximum attainable effect (here 100%)'
    lec50_salmeterol <- fixed(log(0.0271))
    label("Salmeterol unbound bronchial EC50,free (nM)") # Section 3.6, 'the true value (0.0271 nM)'; Eq. 6 with 36 nM x fu / Kp,B

    # Residual error. The authors' code declares one proportional error
    # for plasma (CEps) and one for all lung tissues (CEps_t), each with
    # initial value 0.1; the final estimates are not reported. nlmixr2
    # needs a separate parameter per endpoint, so each output carries a
    # fixed 0.1 placeholder for syntactic completeness only.
    propSd_salmeterol <- fixed(0.1)
    label("Salmeterol plasma proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps = 0.1), initial value; final not reported
    propSd_Ctrachea_salmeterol <- fixed(0.1)
    label("Salmeterol trachea proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
    propSd_Cbronchi_salmeterol <- fixed(0.1)
    label("Salmeterol bronchi proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
    propSd_Calveolar_salmeterol <- fixed(0.1)
    label("Salmeterol alveolar proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
    propSd_fluticasonepropionate <- fixed(0.1)
    label("Fluticasone propionate plasma proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps = 0.1), initial value; final not reported
    propSd_Ctrachea_fluticasonepropionate <- fixed(0.1)
    label("Fluticasone propionate trachea proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
    propSd_Cbronchi_fluticasonepropionate <- fixed(0.1)
    label("Fluticasone propionate bronchi proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
    propSd_Calveolar_fluticasonepropionate <- fixed(0.1)
    label("Fluticasone propionate alveolar proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
    propSd_linezolid <- fixed(0.1)
    label("Linezolid plasma proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps = 0.1), initial value; final not reported
    propSd_Ctrachea_linezolid <- fixed(0.1)
    label("Linezolid trachea proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
    propSd_Cbronchi_linezolid <- fixed(0.1)
    label("Linezolid bronchi proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
    propSd_Calveolar_linezolid <- fixed(0.1)
    label("Linezolid alveolar proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
    propSd_indomethacin <- fixed(0.1)
    label("Indomethacin plasma proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps = 0.1), initial value; final not reported
    propSd_Ctrachea_indomethacin <- fixed(0.1)
    label("Indomethacin trachea proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
    propSd_Cbronchi_indomethacin <- fixed(0.1)
    label("Indomethacin bronchi proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
    propSd_Calveolar_indomethacin <- fixed(0.1)
    label("Indomethacin alveolar proportional residual error placeholder (fraction)") # Suppl. Material 2 error(CEps_t = 0.1), initial value; final not reported
  })

  model({
    # Lung tissue weights as fractions of body weight (kg tissue per kg
    # body weight), fixed in the authors' code (Supplementary Material 2)
    # and Section 2.6: alveolar parenchyma 80% of a lung that is 0.5% of
    # body weight; trachea from the measured sample weights; bronchi the
    # remaining conducting-airway 20%. Tissue density is taken as 1 kg/L,
    # so nmol per kg tissue reads as nM.
    v_trachea <- 0.0002 # Suppl. Material 2 Trachea_weight; Section 2.6 (0.0002 kg/kg)
    v_bronchi <- 0.0008 # Suppl. Material 2 Bronchi_weight; Section 2.6 (0.0008 kg/kg)
    v_alveolar <- 0.004 # Suppl. Material 2 Parenchyma_weight; Section 2.6 (0.004 kg/kg)

    q_trachea <- exp(lq_trachea)
    q_bronchi <- exp(lq_bronchi)
    q_alveolar <- exp(lq_alveolar)

    # ===== Salmeterol =====
    cl_salmeterol <- exp(lcl_salmeterol)
    vc_salmeterol <- exp(lvc_salmeterol)
    q_salmeterol <- exp(lq_salmeterol)
    vp_salmeterol <- exp(lvp_salmeterol)
    kp_trachea_salmeterol <- exp(lkp_trachea_salmeterol)
    kp_bronchi_salmeterol <- exp(lkp_bronchi_salmeterol)
    kp_alveolar_salmeterol <- exp(lkp_alveolar_salmeterol)

    Cc_salmeterol <- central_salmeterol / vc_salmeterol
    Cp_salmeterol <- peripheral1_salmeterol / vp_salmeterol
    Ctrachea_salmeterol <- trachea_salmeterol / v_trachea
    Cbronchi_salmeterol <- bronchi_salmeterol / v_bronchi
    Calveolar_salmeterol <- alveolar_salmeterol / v_alveolar

    d/dt(central_salmeterol) <- -cl_salmeterol * Cc_salmeterol -
      q_salmeterol * (Cc_salmeterol - Cp_salmeterol)
    d/dt(peripheral1_salmeterol) <- q_salmeterol * (Cc_salmeterol - Cp_salmeterol)
    # Virtual lung compartments: the flux into the tissue is not removed
    # from central (Section 2.6; Suppl. Material 2 deriv(Trachea = QT *
    # (C - 1/KPT * CT)) with QT = tvQT * Ff).
    d/dt(trachea_salmeterol) <- q_trachea * fu_salmeterol *
      (Cc_salmeterol - Ctrachea_salmeterol / kp_trachea_salmeterol)
    d/dt(bronchi_salmeterol) <- q_bronchi * fu_salmeterol *
      (Cc_salmeterol - Cbronchi_salmeterol / kp_bronchi_salmeterol)
    d/dt(alveolar_salmeterol) <- q_alveolar * fu_salmeterol *
      (Cc_salmeterol - Calveolar_salmeterol / kp_alveolar_salmeterol)

    # Salmeterol Emax layer driven by the unbound bronchial concentration
    # (Equations 5 and 6: fu,bronchi = fu,plasma / Kp,B).
    emax_salmeterol <- exp(lemax_salmeterol)
    ec50_salmeterol <- exp(lec50_salmeterol)
    Cc_salmeterol_unbound <- fu_salmeterol * Cc_salmeterol
    Cbronchi_salmeterol_unbound <- Cbronchi_salmeterol * fu_salmeterol / kp_bronchi_salmeterol
    bronchoprotection_salmeterol <- emax_salmeterol * Cbronchi_salmeterol_unbound /
      (ec50_salmeterol + Cbronchi_salmeterol_unbound)

    # ===== Fluticasone propionate =====
    cl_fluticasonepropionate <- exp(lcl_fluticasonepropionate)
    vc_fluticasonepropionate <- exp(lvc_fluticasonepropionate)
    q_fluticasonepropionate <- exp(lq_fluticasonepropionate)
    vp_fluticasonepropionate <- exp(lvp_fluticasonepropionate)
    kp_trachea_fluticasonepropionate <- exp(lkp_trachea_fluticasonepropionate)
    kp_bronchi_fluticasonepropionate <- exp(lkp_bronchi_fluticasonepropionate)
    kp_alveolar_fluticasonepropionate <- exp(lkp_alveolar_fluticasonepropionate)

    Cc_fluticasonepropionate <- central_fluticasonepropionate / vc_fluticasonepropionate
    Cp_fluticasonepropionate <- peripheral1_fluticasonepropionate / vp_fluticasonepropionate
    Ctrachea_fluticasonepropionate <- trachea_fluticasonepropionate / v_trachea
    Cbronchi_fluticasonepropionate <- bronchi_fluticasonepropionate / v_bronchi
    Calveolar_fluticasonepropionate <- alveolar_fluticasonepropionate / v_alveolar

    d/dt(central_fluticasonepropionate) <- -cl_fluticasonepropionate * Cc_fluticasonepropionate -
      q_fluticasonepropionate * (Cc_fluticasonepropionate - Cp_fluticasonepropionate)
    d/dt(peripheral1_fluticasonepropionate) <- q_fluticasonepropionate *
      (Cc_fluticasonepropionate - Cp_fluticasonepropionate)
    d/dt(trachea_fluticasonepropionate) <- q_trachea * fu_fluticasonepropionate *
      (Cc_fluticasonepropionate - Ctrachea_fluticasonepropionate / kp_trachea_fluticasonepropionate)
    d/dt(bronchi_fluticasonepropionate) <- q_bronchi * fu_fluticasonepropionate *
      (Cc_fluticasonepropionate - Cbronchi_fluticasonepropionate / kp_bronchi_fluticasonepropionate)
    d/dt(alveolar_fluticasonepropionate) <- q_alveolar * fu_fluticasonepropionate *
      (Cc_fluticasonepropionate - Calveolar_fluticasonepropionate / kp_alveolar_fluticasonepropionate)

    # ===== Linezolid =====
    cl_linezolid <- exp(lcl_linezolid)
    vc_linezolid <- exp(lvc_linezolid)
    q_linezolid <- exp(lq_linezolid)
    vp_linezolid <- exp(lvp_linezolid)
    kp_trachea_linezolid <- exp(lkp_trachea_linezolid)
    kp_bronchi_linezolid <- exp(lkp_bronchi_linezolid)
    kp_alveolar_linezolid <- exp(lkp_alveolar_linezolid)

    Cc_linezolid <- central_linezolid / vc_linezolid
    Cp_linezolid <- peripheral1_linezolid / vp_linezolid
    Ctrachea_linezolid <- trachea_linezolid / v_trachea
    Cbronchi_linezolid <- bronchi_linezolid / v_bronchi
    Calveolar_linezolid <- alveolar_linezolid / v_alveolar

    d/dt(central_linezolid) <- -cl_linezolid * Cc_linezolid -
      q_linezolid * (Cc_linezolid - Cp_linezolid)
    d/dt(peripheral1_linezolid) <- q_linezolid * (Cc_linezolid - Cp_linezolid)
    d/dt(trachea_linezolid) <- q_trachea * fu_linezolid *
      (Cc_linezolid - Ctrachea_linezolid / kp_trachea_linezolid)
    d/dt(bronchi_linezolid) <- q_bronchi * fu_linezolid *
      (Cc_linezolid - Cbronchi_linezolid / kp_bronchi_linezolid)
    d/dt(alveolar_linezolid) <- q_alveolar * fu_linezolid *
      (Cc_linezolid - Calveolar_linezolid / kp_alveolar_linezolid)

    # ===== Indomethacin (one-compartment systemic model) =====
    cl_indomethacin <- exp(lcl_indomethacin)
    vc_indomethacin <- exp(lvc_indomethacin)
    kp_trachea_indomethacin <- exp(lkp_trachea_indomethacin)
    kp_bronchi_indomethacin <- exp(lkp_bronchi_indomethacin)
    kp_alveolar_indomethacin <- exp(lkp_alveolar_indomethacin)

    Cc_indomethacin <- central_indomethacin / vc_indomethacin
    Ctrachea_indomethacin <- trachea_indomethacin / v_trachea
    Cbronchi_indomethacin <- bronchi_indomethacin / v_bronchi
    Calveolar_indomethacin <- alveolar_indomethacin / v_alveolar

    d/dt(central_indomethacin) <- -cl_indomethacin * Cc_indomethacin
    d/dt(trachea_indomethacin) <- q_trachea * fu_indomethacin *
      (Cc_indomethacin - Ctrachea_indomethacin / kp_trachea_indomethacin)
    d/dt(bronchi_indomethacin) <- q_bronchi * fu_indomethacin *
      (Cc_indomethacin - Cbronchi_indomethacin / kp_bronchi_indomethacin)
    d/dt(alveolar_indomethacin) <- q_alveolar * fu_indomethacin *
      (Cc_indomethacin - Calveolar_indomethacin / kp_alveolar_indomethacin)

    # ===== Observations =====
    Cc_salmeterol ~ prop(propSd_salmeterol)
    Ctrachea_salmeterol ~ prop(propSd_Ctrachea_salmeterol)
    Cbronchi_salmeterol ~ prop(propSd_Cbronchi_salmeterol)
    Calveolar_salmeterol ~ prop(propSd_Calveolar_salmeterol)
    Cc_fluticasonepropionate ~ prop(propSd_fluticasonepropionate)
    Ctrachea_fluticasonepropionate ~ prop(propSd_Ctrachea_fluticasonepropionate)
    Cbronchi_fluticasonepropionate ~ prop(propSd_Cbronchi_fluticasonepropionate)
    Calveolar_fluticasonepropionate ~ prop(propSd_Calveolar_fluticasonepropionate)
    Cc_linezolid ~ prop(propSd_linezolid)
    Ctrachea_linezolid ~ prop(propSd_Ctrachea_linezolid)
    Cbronchi_linezolid ~ prop(propSd_Cbronchi_linezolid)
    Calveolar_linezolid ~ prop(propSd_Calveolar_linezolid)
    Cc_indomethacin ~ prop(propSd_indomethacin)
    Ctrachea_indomethacin ~ prop(propSd_Ctrachea_indomethacin)
    Cbronchi_indomethacin ~ prop(propSd_Cbronchi_indomethacin)
    Calveolar_indomethacin ~ prop(propSd_Calveolar_indomethacin)
  })
}
