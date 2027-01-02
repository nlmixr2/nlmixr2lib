Kolli_2022_hydroxychloroquine_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, perfusion-limited with Trapp lysosomal ion trapping",
    "and 4-region respiratory tract, mrgsolve). Human hydroxychloroquine (HCQ)",
    "disposition after oral, IV, or inhaled aerosol administration for a",
    "reference 70 kg adult (46 ODE states: oral depot, arterial and venous",
    "blood, 10 systemic organs each with a nested buffered lysosomal pool,",
    "and 4 airway regions UA/CA/TA/PA each with mucus, periciliary layer",
    "[except PA], cytosol, lysosome, interstitial, and vascular compartments,",
    "mucociliary clearance to gut, and apical P-gp efflux). Primary output",
    "Cc is venous whole-blood concentration (ng/mL), matching the Tett",
    "1988/1989 qualification fits and Table SIII; plasma (C_plasma), heart,",
    "liver, kidney, and unbound lung concentrations are also derived. Unit",
    "conversions from the source SI tables (Trapp permeability m/s to cm/min",
    "by x6000, mucus diffusivity cm^2/s to cm^2/min by x60, lysosome diameter",
    "m to cm by x100, and buffering capacity mM to ng/mL) are applied",
    "explicitly, and general-tissue cytosol/lysosome pH (undeposited in the",
    "zero-initialized Supplement 1 $PARAM block) are set to 7.2/5.0 from",
    "Table II and Trapp et al. [5]. Deterministic typical-value model: no IIV",
    "or residual error reported. Companion models:",
    "Kolli_2022_chloroquine_pbpk, Kolli_2022_hydroxychloroquine_invitro,",
    "Kolli_2022_chloroquine_mouse_ipml.",
    sep = " "
  )
  reference <- paste(
    "Kolli AR, Zivkovic Semren T, Bovard D, Majeed S, van der Toorn M,",
    "Scheuner S, Guy P, Kuczaj A, Mazurov A, Frentzel S, Calvino-Martin F,",
    "Ivanov N, O'Mullane J, Peitsch MC, Hoeng J. Pulmonary Delivery of",
    "Aerosolized Chloroquine and Hydroxychloroquine to Treat COVID-19: In",
    "Vitro Experimentation to Human Dosing Predictions. AAPS J.",
    "2022;24(1):33. doi:10.1208/s12248-021-00666-x. PMID 35132508.",
    "PMCID PMC8821864. Whole-body PBPK equations are Eqs. 1-11 and 24-72",
    "plus Supplement 1 mrgsolve code (pp. 18-40); parameters are Tables I,",
    "III, IV, and V; validation targets are Figures 8e-f, 10, S4, S6, and",
    "Table SIII.",
    sep = " "
  )
  vignette <- "Kolli_2022_chloroquine_hydroxychloroquine"
  paper_specific_parameters <- c(
    "logkow",
    "offset_logkow_diffusion",
    "dc_mucus",
    "d_lys",
    "w_cell",
    "l_cell",
    "ion_str",
    "cov_cyt",
    "cov_lys",
    "buffer_capacity_lysosome",
    "ph_cyt_tissue",
    "ph_mucus_lung",
    "ph_cyt_lung",
    "ph_inter_lung",
    "ktpu_slow",
    "t_ua_muc",
    "t_ca_muc",
    "t_ta_muc",
    "t_pa_muc",
    "t_ua_pcl",
    "t_ca_pcl",
    "t_ta_pcl",
    "t_ua_tiss",
    "t_ca_tiss",
    "t_ta_tiss",
    "t_pa_tiss",
    "sa_ua",
    "sa_ca",
    "sa_ta",
    "sa_pa",
    "k_ua_mcc",
    "k_ca_mcc",
    "k_ta_mcc"
  )

  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")

  dosing <- c("depot", "venous", "ua_mucus", "ca_mucus", "ta_mucus", "pa_mucus")

  paper_specific_compartments <- c(
    "slow",
    "brain_lys",
    "heart_lys",
    "kidney_lys",
    "liver_lys",
    "gut_lys",
    "spleen_lys",
    "muscle_lys",
    "skin_lys",
    "slow_lys",
    "other_lys",
    "ua_mucus",
    "ua_pcl",
    "ua_tissue",
    "ua_inter",
    "ua_lys",
    "ua_vas",
    "ca_mucus",
    "ca_pcl",
    "ca_tissue",
    "ca_inter",
    "ca_lys",
    "ca_vas",
    "ta_mucus",
    "ta_pcl",
    "ta_tissue",
    "ta_inter",
    "ta_lys",
    "ta_vas",
    "pa_mucus",
    "pa_tissue",
    "pa_inter",
    "pa_lys",
    "pa_vas"
  )

  compartmentData <- list(
    depot = list(analyte = "hydroxychloroquine", units = "mg", specimen = "administration site", verified = TRUE),
    arterial = list(analyte = "hydroxychloroquine", units = "mg", specimen = "whole blood", verified = TRUE),
    venous = list(analyte = "hydroxychloroquine", units = "mg", specimen = "whole blood", verified = TRUE),
    brain = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    brain_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    heart = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    heart_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    kidney = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    kidney_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    liver = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    liver_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    gut = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    gut_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    spleen = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    spleen_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    muscle = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    muscle_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    skin = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    skin_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    slow = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    slow_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    other = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    other_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    ua_mucus = list(
      analyte = "hydroxychloroquine",
      units = "mg",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    ua_pcl = list(analyte = "hydroxychloroquine", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    ua_tissue = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    ua_inter = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    ua_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    ua_vas = list(analyte = "hydroxychloroquine", units = "mg", specimen = "whole blood", verified = TRUE),
    ca_mucus = list(
      analyte = "hydroxychloroquine",
      units = "mg",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    ca_pcl = list(analyte = "hydroxychloroquine", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    ca_tissue = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    ca_inter = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    ca_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    ca_vas = list(analyte = "hydroxychloroquine", units = "mg", specimen = "whole blood", verified = TRUE),
    ta_mucus = list(
      analyte = "hydroxychloroquine",
      units = "mg",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    ta_pcl = list(analyte = "hydroxychloroquine", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    ta_tissue = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    ta_inter = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    ta_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    ta_vas = list(analyte = "hydroxychloroquine", units = "mg", specimen = "whole blood", verified = TRUE),
    pa_mucus = list(
      analyte = "hydroxychloroquine",
      units = "mg",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    pa_tissue = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    pa_inter = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    pa_lys = list(analyte = "hydroxychloroquine", units = "mg", specimen = "endosome", verified = TRUE),
    pa_vas = list(analyte = "hydroxychloroquine", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 2L,
    weight_median = "70 kg",
    disease_state = "Healthy adult reference physiology (70 kg; fitted to Tett 1988 and Tett 1989 clinical HCQ PK studies; simulated for COVID-19 oral and inhaled dosing)",
    dose_range = "IV 155 mg; oral 155 mg single dose or 400 mg BID day 1 then 200 mg BID days 2-5 (HCQ sulfate); inhaled emitted dose 0.33-33 mg TID (28.9% MPPD deposited fraction: UA 1.17%, CA 3.05%, TA 5.08%, PA 19.6%)",
    notes = "Physiological organ volumes and blood flows from Brown et al. [31] (Table III); respiratory tract anatomy from Sarangapani et al. [29] (Table IV); cardiac output 5200 mL/min."
  )

  ini({
    # Physicochemical properties of HCQ (Table I)
    bpr <- fixed(7.2); label("Blood-to-plasma concentration ratio BP (unitless)") # Table I row 'HCQ' [7]
    fu <- fixed(0.45); label("Unbound fraction in plasma fu (fraction)") # Table I row 'HCQ' [7]
    mw_hcq <- fixed(335.87); label("Molecular weight of hydroxychloroquine free base (g/mol)") # Standard MW matching Fig. 10 uM-to-ng/mL conversion (242 ng/mL = 0.72 uM)
    logkow <- fixed(3.84); label("Log octanol-water partition coefficient logKow (unitless)") # Table I row 'HCQ' [7]
    pka1 <- fixed(9.67); label("First basic dissociation constant pKa1 (unitless)") # Table I row 'HCQ' [7]
    pka2 <- fixed(8.27); label("Second basic dissociation constant pKa2 (unitless)") # Table I row 'HCQ' [7]
    offset_logkow_diffusion <- fixed(6.8); label("Relative diffusivity factor delta_s (unitless)") # Table I row 'HCQ', optimized to MacIntyre et al. [79]
    dc_mucus <- fixed(6.42e-11); label("Mucus diffusion coefficient DC (cm^2/s)") # Table I row 'HCQ', calculated via Eq. 17

    # Ion-trapping cell and lysosome properties (Table I)
    d_lys <- fixed(0.5e-6); label("Lysosome diameter (m)") # Table I row 'Lysosome' [79]
    w_cell <- fixed(0.95); label("Cell and lysosome water fraction W (g/g)") # Table I rows 'Cell' and 'Lysosome' [5]
    l_cell <- fixed(0.05); label("Cell and lysosome lipid fraction L (g/g)") # Table I rows 'Cell' and 'Lysosome' [5]
    ion_str <- fixed(0.3); label("Cytosolic and lysosomal ionic strength Io (mol/L)") # Table I rows 'Cell' and 'Lysosome' [5]
    cov_cyt <- fixed(-70); label("Cell membrane potential E_cyt (mV)") # Table I row 'Cell' [5]
    cov_lys <- fixed(100); label("Lysosomal membrane potential E_lys (mV)") # Table I row 'Lysosome' [5]
    buffer_capacity_lysosome <- fixed(46); label("Lysosomal buffering capacity beta (mM)") # Table I row 'Lysosome' [25]

    # Absorption, metabolism, clearance, and P-gp (Table V, Human HCQ column)
    lka <- log(4.8e-3); label("Oral absorption rate constant K_oral (1/min)") # Table V row 'K_oral', Human HCQ = 4.8E-3 (4.3% CV), optimized
    lfdepot <- fixed(log(0.75)); label("Oral fraction absorbed F_oral (fraction)") # Table V row 'F_oral', Human HCQ = 0.75 [7]
    lcl_liver <- log(12.5); label("Hepatic unbound clearance CL_Liv (mL/min)") # Table V row 'CL_Liv', Human HCQ = 12.5 (48.6% CV), optimized
    gfr <- fixed(90); label("Glomerular filtration rate GFR (mL/min)") # Table V row 'GFR', Human HCQ = 90
    vmax_kid <- fixed(541); label("Renal active secretion Vmax_kid (ng/mL/min)") # Table V row 'Vmax_kid', Human HCQ = 541 [7]
    km_kid <- fixed(3.36e5); label("Renal active secretion Km_kid (ng/mL)") # Table V row 'Km_kid', Human HCQ = 3.36E5 [7]
    vmax_pgp <- fixed(4.2e6); label("Human airway P-gp efflux Vmax_pgp1 (ng/cm^2/min)") # Table V row 'Vmax_pgp1', Human HCQ = 4.2E6 (from in vitro and ex vivo modeling)
    km_pgp <- fixed(3.86e3); label("Human airway P-gp efflux Km_pgp1 (ng/mL)") # Table V row 'Km_pgp1', Human HCQ = 3.86E3 (from in vitro and ex vivo modeling)

    # Reference human physiology (Methods p. 8, Table III, Results p. 12)
    bw_ref <- fixed(70); label("Reference adult body weight BW (kg)") # Table III header 'Human (70 kg)'
    q_total <- fixed(5200); label("Total cardiac output Q_Total (mL/min)") # Methods 'PBPK Model Development': human Q_Total = 5.2E3 mL/min [29]
    ph_cyt_tissue <- fixed(7.2); label("General tissue cytosol pH; assumed from Table II HBEC (unitless)") # Not tabulated in PBPK tables; taken from Table II HBEC pH_Tiss = 7.2
    ph_lys_tissue0 <- fixed(5.0); label("General tissue initial lysosomal pH; assumed from Table II IPML and Trapp (unitless)") # Not tabulated in PBPK tables; taken from Table II IPML pH_lys = 5.0 [5]
    ph_mucus_lung <- fixed(6.6); label("Human airway mucus and PCL pH (unitless)") # Results 'PBPK Model Qualification' and Fig. 6B [43, 44]
    ph_cyt_lung <- fixed(6.8); label("Human airway cellular cytosol pH (unitless)") # Results 'PBPK Model Qualification' and Fig. 6B [43, 44]
    ph_inter_lung <- fixed(7.34); label("Human airway interstitial fluid pH (unitless)") # Results 'PBPK Model Qualification' [43, 44]
    ph_lys_lung0 <- fixed(4.5); label("Human airway initial lysosomal pH (unitless)") # Results 'PBPK Model Qualification' and Fig. 6B [48]

    # Percent cardiac output (%Q, Table III & Table IV, Human)
    q_brain_pct <- fixed(11.4); label("Brain blood flow as percentage of cardiac output (%)") # Table III row 'Brain' [31]
    q_heart_pct <- fixed(4.0); label("Heart blood flow as percentage of cardiac output (%)") # Table III row 'Heart' [31]
    q_kidney_pct <- fixed(17.5); label("Kidney blood flow as percentage of cardiac output (%)") # Table III row 'Kidney' [31]
    q_skin_pct <- fixed(5.8); label("Skin blood flow as percentage of cardiac output (%)") # Table III row 'Skin' [31]
    q_gi_pct <- fixed(17.6); label("GI blood flow as percentage of cardiac output (%)") # Table III row 'GI' [31]
    q_spleen_pct <- fixed(0.5); label("Spleen blood flow as percentage of cardiac output (%)") # Table III row 'Spleen' [31]
    q_liver_pct <- fixed(4.6); label("Hepatic artery blood flow as percentage of cardiac output (%)") # Table III row 'Liver' footnote a [31]
    q_muscle_pct <- fixed(19.1); label("Muscle blood flow as percentage of cardiac output (%)") # Table III row 'Muscle' [31]
    q_slow_pct <- fixed(9.4); label("Slow (bone and fat) blood flow as percentage of cardiac output (%)") # Table III row 'Slow' [31]
    q_ua_pct <- fixed(0.25); label("Upper airway blood flow Q_UA as percentage of cardiac output (%)") # Table IV row 'Q_UA' [29]
    q_ca_pct <- fixed(0.75); label("Conducting airway blood flow Q_CA as percentage of cardiac output (%)") # Table IV row 'Q_CA' [29]
    q_ta_pct <- fixed(0.67); label("Transitional airway blood flow Q_TA as percentage of cardiac output (%)") # Table IV row 'Q_TA' [29]

    # Percent tissue volumes (%V, Table III, Human)
    v_brain_pct <- fixed(2.0); label("Brain tissue volume as percentage of body weight (%)") # Table III row 'Brain' [31]
    v_heart_pct <- fixed(0.5); label("Heart tissue volume as percentage of body weight (%)") # Table III row 'Heart' [31]
    v_kidney_pct <- fixed(0.4); label("Kidney tissue volume as percentage of body weight (%)") # Table III row 'Kidney' [31]
    v_skin_pct <- fixed(3.7); label("Skin tissue volume as percentage of body weight (%)") # Table III row 'Skin' [31]
    v_gi_pct <- fixed(1.7); label("GI tissue volume as percentage of body weight (%)") # Table III row 'GI' [31]
    v_spleen_pct <- fixed(0.21); label("Spleen tissue volume as percentage of body weight (%)") # Table III row 'Spleen' [31]
    v_liver_pct <- fixed(2.6); label("Liver tissue volume as percentage of body weight (%)") # Table III row 'Liver' [31]
    v_muscle_pct <- fixed(40.0); label("Muscle tissue volume as percentage of body weight (%)") # Table III row 'Muscle' [31]
    v_slow_pct <- fixed(35.7); label("Slow (bone and fat) tissue volume as percentage of body weight (%)") # Table III row 'Slow' [31]
    v_arterial_pct <- fixed(3.4); label("Arterial blood volume as percentage of body weight (%)") # Table III row 'Arterial' [31]
    v_venous_pct <- fixed(4.0); label("Venous blood volume as percentage of body weight (%)") # Table III row 'Venous' [31]

    # Lysosomal volumes (%V_lys, Table III & Table IV)
    v_brainlys_pct <- fixed(0.05); label("Brain lysosomal volume fraction (%)") # Table III row 'Brain' [7]
    v_heartlys_pct <- fixed(0.1); label("Heart lysosomal volume fraction (%)") # Table III row 'Heart' [7]
    v_kidlys_pct <- fixed(0.05); label("Kidney lysosomal volume fraction (%)") # Table III row 'Kidney' [7]
    v_skinlys_pct <- fixed(0.1); label("Skin lysosomal volume fraction (%)") # Table III row 'Skin' [7]
    v_gilys_pct <- fixed(0.1); label("GI lysosomal volume fraction (%)") # Table III row 'GI' [7]
    v_spleenlys_pct <- fixed(0.1); label("Spleen lysosomal volume fraction (%)") # Table III row 'Spleen' [7]
    v_liverlys_pct <- fixed(0.2); label("Liver lysosomal volume fraction (%)") # Table III row 'Liver' [7]
    v_musclelys_pct <- fixed(0.1); label("Muscle lysosomal volume fraction (%)") # Table III row 'Muscle' [7]
    v_slowlys_pct <- fixed(0.1); label("Slow tissue lysosomal volume fraction (%)") # Table III row 'Slow' [7]
    v_otherlys_pct <- fixed(0.1); label("Remaining tissue lysosomal volume fraction (%)") # Table III row 'Remaining' [7]
    v_airwaylys_pct <- fixed(8.0); label("UA, CA, and TA lysosomal volume fraction (%)") # Table IV rows 'V_UAlys'-'V_TAlys'
    v_palys_pct <- fixed(0.1); label("Pulmonary alveolar lysosomal volume fraction (%)") # Table IV row 'V_PAlys'

    # Tissue-to-plasma unbound partition coefficients KTpu (Table III, Human HCQ)
    lkp_brain <- fixed(log(26)); label("Brain tissue-plasma unbound partition coefficient KTpu (unitless)") # Table III row 'Brain', Human HCQ [32]
    lkp_heart <- fixed(log(102)); label("Heart tissue-plasma unbound partition coefficient KTpu (unitless)") # Table III row 'Heart', Human HCQ [32]
    lkp_kidney <- fixed(log(312)); label("Kidney tissue-plasma unbound partition coefficient KTpu (unitless)") # Table III row 'Kidney', Human HCQ [32]
    lkp_skin <- fixed(log(83)); label("Skin tissue-plasma unbound partition coefficient KTpu (unitless)") # Table III row 'Skin', Human HCQ [32]
    lkp_gut <- fixed(log(151)); label("GI tissue-plasma unbound partition coefficient KTpu (unitless)") # Table III row 'GI', Human HCQ [32]
    lkp_spleen <- fixed(log(198)); label("Spleen tissue-plasma unbound partition coefficient KTpu (unitless)") # Table III row 'Spleen', Human HCQ [32]
    lkp_liver <- fixed(log(284)); label("Liver tissue-plasma unbound partition coefficient KTpu (unitless)") # Table III row 'Liver', Human HCQ [32]
    lkp_muscle <- fixed(log(96)); label("Muscle tissue-plasma unbound partition coefficient KTpu (unitless)") # Table III row 'Muscle', Human HCQ [32]
    ktpu_slow <- fixed(26); label("Slow tissue-plasma unbound partition coefficient KTpu (unitless)") # Table III row 'Slow', Human HCQ [32]
    lkp_other <- fixed(log(10)); label("Remaining tissue-plasma unbound partition coefficient KTpu (unitless)") # Table III row 'Remaining', Human HCQ

    # Respiratory tract geometry and mucociliary clearance (Table IV, Human)
    t_ua_muc <- fixed(8e-4); label("Upper airway mucus thickness T_UAmuc (cm)") # Table IV [29]
    t_ca_muc <- fixed(4e-4); label("Conducting airway mucus thickness T_CAmuc (cm)") # Table IV [29]
    t_ta_muc <- fixed(2e-4); label("Transitional airway mucus thickness T_TAmuc (cm)") # Table IV [29]
    t_pa_muc <- fixed(1e-5); label("Pulmonary alveolar surfactant thickness T_PAmuc (cm)") # Table IV
    t_ua_pcl <- fixed(7e-4); label("Upper airway periciliary layer thickness T_UApcl (cm)") # Table IV [84]
    t_ca_pcl <- fixed(7e-4); label("Conducting airway periciliary layer thickness T_CApcl (cm)") # Table IV [84]
    t_ta_pcl <- fixed(7e-4); label("Transitional airway periciliary layer thickness T_TApcl (cm)") # Table IV [84]
    t_ua_tiss <- fixed(1.5e-2); label("Upper airway tissue thickness T_UAtiss (cm)") # Table IV [29]
    t_ca_tiss <- fixed(7.5e-3); label("Conducting airway tissue thickness T_CAtiss (cm)") # Table IV [29]
    t_ta_tiss <- fixed(3e-3); label("Transitional airway tissue thickness T_TAtiss (cm)") # Table IV [29]
    t_pa_tiss <- fixed(5e-4); label("Pulmonary alveolar tissue thickness T_PAtiss (cm)") # Table IV [29]
    sa_ua <- fixed(138); label("Upper airway surface area SA_UA (cm^2)") # Table IV [29]
    sa_ca <- fixed(2e3); label("Conducting airway surface area SA_CA (cm^2)") # Table IV [29]
    sa_ta <- fixed(6.22e3); label("Transitional airway surface area SA_TA (cm^2)") # Table IV [29]
    sa_pa <- fixed(5.4e5); label("Pulmonary alveolar surface area SA_PA (cm^2)") # Table IV [29]
    k_ua_mcc <- fixed(0.08); label("Upper airway mucociliary clearance K_UAmcc (1/min)") # Table IV
    k_ca_mcc <- fixed(3.21e-2); label("Conducting airway mucociliary clearance K_CAmcc (1/min)") # Table IV [30]
    k_ta_mcc <- fixed(4.86e-3); label("Transitional airway mucociliary clearance K_TAmcc (1/min)") # Table IV [30]
    v_inter_pct <- fixed(33.6); label("Airway interstitial volume fraction V_inter (%)") # Table IV [81]
    v_vas_pct <- fixed(18.5); label("Airway vascular volume fraction V_vas (%)") # Table IV [82]
  })

  model({
    # Physical constants (SI) and unit conversions
    faraday <- 96485.33212
    rgas <- 8.314462618
    temp_k <- 310.15
    p_scale <- 6000
    dc_min <- dc_mucus * 60
    d_lys_cm <- d_lys * 100
    sa_per_vol <- 6 / d_lys_cm
    beta_ngml <- buffer_capacity_lysosome * mw_hcq * 1000

    # Estimated and transformed PK parameters
    ka <- exp(lka)
    cl_liv <- exp(lcl_liver)
    bp_fu <- bpr / fu

    kp_brain <- exp(lkp_brain)
    kp_heart <- exp(lkp_heart)
    kp_kidney <- exp(lkp_kidney)
    kp_skin <- exp(lkp_skin)
    kp_gut <- exp(lkp_gut)
    kp_spleen <- exp(lkp_spleen)
    kp_liver <- exp(lkp_liver)
    kp_muscle <- exp(lkp_muscle)
    kp_slow <- ktpu_slow
    kp_other <- exp(lkp_other)

    # Respiratory tract compartment volumes (mL = cm^3)
    v_ua_muc <- t_ua_muc * sa_ua
    v_ca_muc <- t_ca_muc * sa_ca
    v_ta_muc <- t_ta_muc * sa_ta
    v_pa_muc <- t_pa_muc * sa_pa

    v_ua_pcl <- t_ua_pcl * sa_ua
    v_ca_pcl <- t_ca_pcl * sa_ca
    v_ta_pcl <- t_ta_pcl * sa_ta

    v_ua_tiss <- t_ua_tiss * sa_ua
    v_ca_tiss <- t_ca_tiss * sa_ca
    v_ta_tiss <- t_ta_tiss * sa_ta
    v_pa_tiss <- t_pa_tiss * sa_pa

    v_lung_total <- v_ua_muc + v_ca_muc + v_ta_muc + v_pa_muc +
      v_ua_pcl + v_ca_pcl + v_ta_pcl +
      v_ua_tiss + v_ca_tiss + v_ta_tiss + v_pa_tiss

    v_ua_vas <- v_ua_tiss * (v_vas_pct / 100)
    v_ca_vas <- v_ca_tiss * (v_vas_pct / 100)
    v_ta_vas <- v_ta_tiss * (v_vas_pct / 100)
    v_pa_vas <- v_pa_tiss * (v_vas_pct / 100)

    v_ua_inter <- v_ua_tiss * (v_inter_pct / 100)
    v_ca_inter <- v_ca_tiss * (v_inter_pct / 100)
    v_ta_inter <- v_ta_tiss * (v_inter_pct / 100)
    v_pa_inter <- v_pa_tiss * (v_inter_pct / 100)

    v_ua_cell <- v_ua_tiss - v_ua_inter - v_ua_vas
    v_ca_cell <- v_ca_tiss - v_ca_inter - v_ca_vas
    v_ta_cell <- v_ta_tiss - v_ta_inter - v_ta_vas
    v_pa_cell <- v_pa_tiss - v_pa_inter - v_pa_vas

    v_ua_lys <- v_ua_tiss * (v_airwaylys_pct / 100)
    v_ca_lys <- v_ca_tiss * (v_airwaylys_pct / 100)
    v_ta_lys <- v_ta_tiss * (v_airwaylys_pct / 100)
    v_pa_lys <- v_pa_tiss * (v_palys_pct / 100)

    v_ua_cyt <- v_ua_cell - v_ua_lys
    v_ca_cyt <- v_ca_cell - v_ca_lys
    v_ta_cyt <- v_ta_cell - v_ta_lys
    v_pa_cyt <- v_pa_cell - v_pa_lys

    # Systemic organ blood flows (mL/min)
    q_ua <- q_ua_pct * q_total / 100
    q_ca <- q_ca_pct * q_total / 100
    q_ta <- q_ta_pct * q_total / 100
    q_brain <- q_brain_pct * q_total / 100
    q_heart <- q_heart_pct * q_total / 100
    q_kid <- q_kidney_pct * q_total / 100
    q_gi <- q_gi_pct * q_total / 100
    q_spleen <- q_spleen_pct * q_total / 100
    q_liver <- q_liver_pct * q_total / 100
    q_muscle <- q_muscle_pct * q_total / 100
    q_skin <- q_skin_pct * q_total / 100
    q_slow <- q_slow_pct * q_total / 100
    q_other <- (100 - (q_ua_pct + q_ca_pct + q_ta_pct + q_brain_pct +
      q_heart_pct + q_kidney_pct + q_skin_pct + q_gi_pct + q_spleen_pct +
      q_liver_pct + q_muscle_pct + q_slow_pct)) * q_total / 100

    # Systemic organ volumes (mL; assuming tissue density 1 g/mL so 70 kg = 70000 mL)
    bw_ml <- bw_ref * 1000
    v_brain <- v_brain_pct * bw_ml / 100
    v_heart <- v_heart_pct * bw_ml / 100
    v_kid <- v_kidney_pct * bw_ml / 100
    v_gi <- v_gi_pct * bw_ml / 100
    v_spleen <- v_spleen_pct * bw_ml / 100
    v_liver <- v_liver_pct * bw_ml / 100
    v_muscle <- v_muscle_pct * bw_ml / 100
    v_skin <- v_skin_pct * bw_ml / 100
    v_slow <- v_slow_pct * bw_ml / 100
    v_arterial <- v_arterial_pct * bw_ml / 100
    v_venous <- v_venous_pct * bw_ml / 100
    v_other <- -v_lung_total + (100 - (v_brain_pct + v_heart_pct + v_kidney_pct +
      v_gi_pct + v_spleen_pct + v_liver_pct + v_muscle_pct + v_skin_pct +
      v_slow_pct + v_arterial_pct + v_venous_pct)) * bw_ml / 100

    # Organ lysosomal and non-lysosomal volumes (mL) and lysosomal surface areas (cm^2)
    v_brain_lys <- v_brain * v_brainlys_pct / 100
    v_heart_lys <- v_heart * v_heartlys_pct / 100
    v_kid_lys <- v_kid * v_kidlys_pct / 100
    v_gi_lys <- v_gi * v_gilys_pct / 100
    v_spleen_lys <- v_spleen * v_spleenlys_pct / 100
    v_liver_lys <- v_liver * v_liverlys_pct / 100
    v_muscle_lys <- v_muscle * v_musclelys_pct / 100
    v_skin_lys <- v_skin * v_skinlys_pct / 100
    v_slow_lys <- v_slow * v_slowlys_pct / 100
    v_other_lys <- v_other * v_otherlys_pct / 100

    v_brain_cyt <- v_brain - v_brain_lys
    v_heart_cyt <- v_heart - v_heart_lys
    v_kid_cyt <- v_kid - v_kid_lys
    v_gi_cyt <- v_gi - v_gi_lys
    v_spleen_cyt <- v_spleen - v_spleen_lys
    v_liver_cyt <- v_liver - v_liver_lys
    v_muscle_cyt <- v_muscle - v_muscle_lys
    v_skin_cyt <- v_skin - v_skin_lys
    v_slow_cyt <- v_slow - v_slow_lys
    v_other_cyt <- v_other - v_other_lys

    sa_brain_lys <- v_brain_lys * sa_per_vol
    sa_heart_lys <- v_heart_lys * sa_per_vol
    sa_kid_lys <- v_kid_lys * sa_per_vol
    sa_gi_lys <- v_gi_lys * sa_per_vol
    sa_spleen_lys <- v_spleen_lys * sa_per_vol
    sa_liver_lys <- v_liver_lys * sa_per_vol
    sa_muscle_lys <- v_muscle_lys * sa_per_vol
    sa_skin_lys <- v_skin_lys * sa_per_vol
    sa_slow_lys <- v_slow_lys * sa_per_vol
    sa_other_lys <- v_other_lys * sa_per_vol
    sa_ua_lys <- v_ua_lys * sa_per_vol
    sa_ca_lys <- v_ca_lys * sa_per_vol
    sa_ta_lys <- v_ta_lys * sa_per_vol
    sa_pa_lys <- v_pa_lys * sa_per_vol

    # Trapp diprotic ion-trapping constants (Eqs. 1-10)
    kow <- 10^logkow
    kow_d1 <- 10^(logkow - 6.5)
    kow_d2 <- 10^(logkow - 13.0)

    pn <- 10^(logkow - offset_logkow_diffusion) * p_scale
    pd1 <- 10^(logkow - 6.5 - offset_logkow_diffusion) * p_scale
    pd2 <- 10^(logkow - 13.0 - offset_logkow_diffusion) * p_scale

    gamma_n <- 10^(0.3 * ion_str)
    gamma_d1 <- 10^(-0.5 * 1 * (sqrt(ion_str) / (1 + sqrt(ion_str)) - 0.3 * ion_str))
    gamma_d2 <- 10^(-0.5 * 4 * (sqrt(ion_str) / (1 + sqrt(ion_str)) - 0.3 * ion_str))

    kn <- 1.22 * l_cell * kow
    kd1 <- 1.22 * l_cell * kow_d1
    kd2 <- 1.22 * l_cell * kow_d2

    nd1_c <- 1 * (cov_cyt / 1000) * faraday / (rgas * temp_k)
    nd2_c <- 2 * (cov_cyt / 1000) * faraday / (rgas * temp_k)
    n_in_c1 <- nd1_c / (exp(nd1_c) - 1)
    n_in_c2 <- nd2_c / (exp(nd2_c) - 1)
    n_out_c1 <- exp(nd1_c) * n_in_c1
    n_out_c2 <- exp(nd2_c) * n_in_c2

    nd1_l <- 1 * (cov_lys / 1000) * faraday / (rgas * temp_k)
    nd2_l <- 2 * (cov_lys / 1000) * faraday / (rgas * temp_k)
    n_in_l1 <- nd1_l / (exp(nd1_l) - 1)
    n_in_l2 <- nd2_l / (exp(nd2_l) - 1)
    n_out_l1 <- exp(nd1_l) * n_in_l1
    n_out_l2 <- exp(nd2_l) * n_in_l2

    # Airway outside fractions (interstitial and mucus/PCL)
    d1_inter <- 10^(pka1 - ph_inter_lung)
    d2_inter <- 10^((pka1 - ph_inter_lung) + (pka2 - ph_inter_lung))
    fn_inter <- 1 / (1 + d1_inter + d2_inter)
    fd1_inter <- fn_inter * d1_inter
    fd2_inter <- fn_inter * d2_inter

    d1_muc <- 10^(pka1 - ph_mucus_lung)
    d2_muc <- 10^((pka1 - ph_mucus_lung) + (pka2 - ph_mucus_lung))
    fn_muc <- 1 / (1 + d1_muc + d2_muc)
    fd1_muc <- fn_muc * d1_muc
    fd2_muc <- fn_muc * d2_muc

    # General tissue cytosol fractions and cytosol->lysosome transfer rate
    d1_cyt <- 10^(pka1 - ph_cyt_tissue)
    d2_cyt <- 10^((pka1 - ph_cyt_tissue) + (pka2 - ph_cyt_tissue))
    fn_cyt <- 1 / (w_cell / gamma_n + kn / gamma_n +
      d1_cyt * (w_cell + kd1) / gamma_d1 +
      d2_cyt * (w_cell + kd2) / gamma_d2)
    j_cyt_lys_gen <- fn_cyt * pn + fn_cyt * d1_cyt * pd1 * n_in_l1 + fn_cyt * d2_cyt * pd2 * n_in_l2

    # Airway cytosol fractions and transfer rates
    d1_cyt_l <- 10^(pka1 - ph_cyt_lung)
    d2_cyt_l <- 10^((pka1 - ph_cyt_lung) + (pka2 - ph_cyt_lung))
    fn_cyt_l <- 1 / (w_cell / gamma_n + kn / gamma_n +
      d1_cyt_l * (w_cell + kd1) / gamma_d1 +
      d2_cyt_l * (w_cell + kd2) / gamma_d2)
    j_out_cyt_l <- fn_inter * pn + fd1_inter * pd1 * n_in_c1 + fd2_inter * pd2 * n_in_c2
    j_cyt_out_l <- fn_cyt_l * pn + fn_cyt_l * d1_cyt_l * pd1 * n_out_c1 + fn_cyt_l * d2_cyt_l * pd2 * n_out_c2
    j_muc_cyt_l <- fn_muc * pn + fd1_muc * pd1 * n_in_c1 + fd2_muc * pd2 * n_in_c2
    j_cyt_muc_l <- j_cyt_out_l
    j_cyt_lys_l <- fn_cyt_l * pn + fn_cyt_l * d1_cyt_l * pd1 * n_in_l1 + fn_cyt_l * d2_cyt_l * pd2 * n_in_l2

    # State amounts (mg) -> concentrations (ng/mL; 1 mg/mL = 1e6 ng/mL)
    c_art <- arterial * 1e6 / v_arterial
    c_ven <- venous * 1e6 / v_venous
    c_brain <- brain * 1e6 / v_brain_cyt
    c_brain_lys <- brain_lys * 1e6 / v_brain_lys
    c_heart <- heart * 1e6 / v_heart_cyt
    c_heart_lys <- heart_lys * 1e6 / v_heart_lys
    c_kid <- kidney * 1e6 / v_kid_cyt
    c_kid_lys <- kidney_lys * 1e6 / v_kid_lys
    c_liver <- liver * 1e6 / v_liver_cyt
    c_liver_lys <- liver_lys * 1e6 / v_liver_lys
    c_gi <- gut * 1e6 / v_gi_cyt
    c_gi_lys <- gut_lys * 1e6 / v_gi_lys
    c_spleen <- spleen * 1e6 / v_spleen_cyt
    c_spleen_lys <- spleen_lys * 1e6 / v_spleen_lys
    c_muscle <- muscle * 1e6 / v_muscle_cyt
    c_muscle_lys <- muscle_lys * 1e6 / v_muscle_lys
    c_skin <- skin * 1e6 / v_skin_cyt
    c_skin_lys <- skin_lys * 1e6 / v_skin_lys
    c_slow <- slow * 1e6 / v_slow_cyt
    c_slow_lys <- slow_lys * 1e6 / v_slow_lys
    c_other <- other * 1e6 / v_other_cyt
    c_other_lys <- other_lys * 1e6 / v_other_lys

    c_ua_muc <- ua_mucus * 1e6 / v_ua_muc
    c_ua_pcl <- ua_pcl * 1e6 / v_ua_pcl
    c_ua_tiss <- ua_tissue * 1e6 / v_ua_cyt
    c_ua_inter <- ua_inter * 1e6 / v_ua_inter
    c_ua_lys <- ua_lys * 1e6 / v_ua_lys
    c_ua_vas <- ua_vas * 1e6 / v_ua_vas

    c_ca_muc <- ca_mucus * 1e6 / v_ca_muc
    c_ca_pcl <- ca_pcl * 1e6 / v_ca_pcl
    c_ca_tiss <- ca_tissue * 1e6 / v_ca_cyt
    c_ca_inter <- ca_inter * 1e6 / v_ca_inter
    c_ca_lys <- ca_lys * 1e6 / v_ca_lys
    c_ca_vas <- ca_vas * 1e6 / v_ca_vas

    c_ta_muc <- ta_mucus * 1e6 / v_ta_muc
    c_ta_pcl <- ta_pcl * 1e6 / v_ta_pcl
    c_ta_tiss <- ta_tissue * 1e6 / v_ta_cyt
    c_ta_inter <- ta_inter * 1e6 / v_ta_inter
    c_ta_lys <- ta_lys * 1e6 / v_ta_lys
    c_ta_vas <- ta_vas * 1e6 / v_ta_vas

    c_pa_muc <- pa_mucus * 1e6 / v_pa_muc
    c_pa_tiss <- pa_tissue * 1e6 / v_pa_cyt
    c_pa_inter <- pa_inter * 1e6 / v_pa_inter
    c_pa_lys <- pa_lys * 1e6 / v_pa_lys
    c_pa_vas <- pa_vas * 1e6 / v_pa_vas

    # Dynamic lysosomal pH and lysosome->cytosol transfer rates (Eq. 11 with '+' sign)
    ph_brain_lys <- ph_lys_tissue0 + c_brain_lys / beta_ngml
    d1_bl <- 10^(pka1 - ph_brain_lys)
    d2_bl <- 10^((pka1 - ph_brain_lys) + (pka2 - ph_brain_lys))
    fn_bl <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_bl * (w_cell + kd1) / gamma_d1 + d2_bl * (w_cell + kd2) / gamma_d2)
    j_lys_brain <- fn_bl * pn + fn_bl * d1_bl * pd1 * n_out_l1 + fn_bl * d2_bl * pd2 * n_out_l2

    ph_heart_lys <- ph_lys_tissue0 + c_heart_lys / beta_ngml
    d1_hl <- 10^(pka1 - ph_heart_lys)
    d2_hl <- 10^((pka1 - ph_heart_lys) + (pka2 - ph_heart_lys))
    fn_hl <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_hl * (w_cell + kd1) / gamma_d1 + d2_hl * (w_cell + kd2) / gamma_d2)
    j_lys_heart <- fn_hl * pn + fn_hl * d1_hl * pd1 * n_out_l1 + fn_hl * d2_hl * pd2 * n_out_l2

    ph_kid_lys <- ph_lys_tissue0 + c_kid_lys / beta_ngml
    d1_kl <- 10^(pka1 - ph_kid_lys)
    d2_kl <- 10^((pka1 - ph_kid_lys) + (pka2 - ph_kid_lys))
    fn_kl <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_kl * (w_cell + kd1) / gamma_d1 + d2_kl * (w_cell + kd2) / gamma_d2)
    j_lys_kid <- fn_kl * pn + fn_kl * d1_kl * pd1 * n_out_l1 + fn_kl * d2_kl * pd2 * n_out_l2

    ph_liver_lys <- ph_lys_tissue0 + c_liver_lys / beta_ngml
    d1_ll <- 10^(pka1 - ph_liver_lys)
    d2_ll <- 10^((pka1 - ph_liver_lys) + (pka2 - ph_liver_lys))
    fn_ll <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_ll * (w_cell + kd1) / gamma_d1 + d2_ll * (w_cell + kd2) / gamma_d2)
    j_lys_liver <- fn_ll * pn + fn_ll * d1_ll * pd1 * n_out_l1 + fn_ll * d2_ll * pd2 * n_out_l2

    ph_gi_lys <- ph_lys_tissue0 + c_gi_lys / beta_ngml
    d1_gl <- 10^(pka1 - ph_gi_lys)
    d2_gl <- 10^((pka1 - ph_gi_lys) + (pka2 - ph_gi_lys))
    fn_gl <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_gl * (w_cell + kd1) / gamma_d1 + d2_gl * (w_cell + kd2) / gamma_d2)
    j_lys_gi <- fn_gl * pn + fn_gl * d1_gl * pd1 * n_out_l1 + fn_gl * d2_gl * pd2 * n_out_l2

    ph_spleen_lys <- ph_lys_tissue0 + c_spleen_lys / beta_ngml
    d1_spl <- 10^(pka1 - ph_spleen_lys)
    d2_spl <- 10^((pka1 - ph_spleen_lys) + (pka2 - ph_spleen_lys))
    fn_spl <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_spl * (w_cell + kd1) / gamma_d1 + d2_spl * (w_cell + kd2) / gamma_d2)
    j_lys_spleen <- fn_spl * pn + fn_spl * d1_spl * pd1 * n_out_l1 + fn_spl * d2_spl * pd2 * n_out_l2

    ph_muscle_lys <- ph_lys_tissue0 + c_muscle_lys / beta_ngml
    d1_ml <- 10^(pka1 - ph_muscle_lys)
    d2_ml <- 10^((pka1 - ph_muscle_lys) + (pka2 - ph_muscle_lys))
    fn_ml <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_ml * (w_cell + kd1) / gamma_d1 + d2_ml * (w_cell + kd2) / gamma_d2)
    j_lys_muscle <- fn_ml * pn + fn_ml * d1_ml * pd1 * n_out_l1 + fn_ml * d2_ml * pd2 * n_out_l2

    ph_skin_lys <- ph_lys_tissue0 + c_skin_lys / beta_ngml
    d1_skl <- 10^(pka1 - ph_skin_lys)
    d2_skl <- 10^((pka1 - ph_skin_lys) + (pka2 - ph_skin_lys))
    fn_skl <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_skl * (w_cell + kd1) / gamma_d1 + d2_skl * (w_cell + kd2) / gamma_d2)
    j_lys_skin <- fn_skl * pn + fn_skl * d1_skl * pd1 * n_out_l1 + fn_skl * d2_skl * pd2 * n_out_l2

    ph_slow_lys <- ph_lys_tissue0 + c_slow_lys / beta_ngml
    d1_sll <- 10^(pka1 - ph_slow_lys)
    d2_sll <- 10^((pka1 - ph_slow_lys) + (pka2 - ph_slow_lys))
    fn_sll <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_sll * (w_cell + kd1) / gamma_d1 + d2_sll * (w_cell + kd2) / gamma_d2)
    j_lys_slow <- fn_sll * pn + fn_sll * d1_sll * pd1 * n_out_l1 + fn_sll * d2_sll * pd2 * n_out_l2

    ph_other_lys <- ph_lys_tissue0 + c_other_lys / beta_ngml
    d1_ol <- 10^(pka1 - ph_other_lys)
    d2_ol <- 10^((pka1 - ph_other_lys) + (pka2 - ph_other_lys))
    fn_ol <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_ol * (w_cell + kd1) / gamma_d1 + d2_ol * (w_cell + kd2) / gamma_d2)
    j_lys_other <- fn_ol * pn + fn_ol * d1_ol * pd1 * n_out_l1 + fn_ol * d2_ol * pd2 * n_out_l2

    ph_ua_lys <- ph_lys_lung0 + c_ua_lys / beta_ngml
    d1_ual <- 10^(pka1 - ph_ua_lys)
    d2_ual <- 10^((pka1 - ph_ua_lys) + (pka2 - ph_ua_lys))
    fn_ual <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_ual * (w_cell + kd1) / gamma_d1 + d2_ual * (w_cell + kd2) / gamma_d2)
    j_lys_ua <- fn_ual * pn + fn_ual * d1_ual * pd1 * n_out_l1 + fn_ual * d2_ual * pd2 * n_out_l2

    ph_ca_lys <- ph_lys_lung0 + c_ca_lys / beta_ngml
    d1_cal <- 10^(pka1 - ph_ca_lys)
    d2_cal <- 10^((pka1 - ph_ca_lys) + (pka2 - ph_ca_lys))
    fn_cal <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_cal * (w_cell + kd1) / gamma_d1 + d2_cal * (w_cell + kd2) / gamma_d2)
    j_lys_ca <- fn_cal * pn + fn_cal * d1_cal * pd1 * n_out_l1 + fn_cal * d2_cal * pd2 * n_out_l2

    ph_ta_lys <- ph_lys_lung0 + c_ta_lys / beta_ngml
    d1_tal <- 10^(pka1 - ph_ta_lys)
    d2_tal <- 10^((pka1 - ph_ta_lys) + (pka2 - ph_ta_lys))
    fn_tal <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_tal * (w_cell + kd1) / gamma_d1 + d2_tal * (w_cell + kd2) / gamma_d2)
    j_lys_ta <- fn_tal * pn + fn_tal * d1_tal * pd1 * n_out_l1 + fn_tal * d2_tal * pd2 * n_out_l2

    ph_pa_lys <- ph_lys_lung0 + c_pa_lys / beta_ngml
    d1_pal <- 10^(pka1 - ph_pa_lys)
    d2_pal <- 10^((pka1 - ph_pa_lys) + (pka2 - ph_pa_lys))
    fn_pal <- 1 / (w_cell / gamma_n + kn / gamma_n + d1_pal * (w_cell + kd1) / gamma_d1 + d2_pal * (w_cell + kd2) / gamma_d2)
    j_lys_pa <- fn_pal * pn + fn_pal * d1_pal * pd1 * n_out_l1 + fn_pal * d2_pal * pd2 * n_out_l2

    # Airway fluxes (ng/min)
    fl_ua_diff <- (dc_min / t_ua_muc) * sa_ua * (c_ua_muc - c_ua_pcl)
    fl_ua_ap <- sa_ua * (j_cyt_muc_l * c_ua_tiss - j_muc_cyt_l * c_ua_pcl)
    fl_ua_bl <- sa_ua * (j_out_cyt_l * fu * c_ua_inter - j_cyt_out_l * c_ua_tiss)
    fl_ua_lys <- sa_ua_lys * (j_cyt_lys_l * c_ua_tiss - j_lys_ua * c_ua_lys)
    fl_ua_pgp <- sa_ua * vmax_pgp * fu * fn_cyt_l * c_ua_tiss / (km_pgp + fu * fn_cyt_l * c_ua_tiss)
    fl_ua_vi <- q_ua * (c_ua_vas / bpr - c_ua_inter)

    fl_ca_diff <- (dc_min / t_ca_muc) * sa_ca * (c_ca_muc - c_ca_pcl)
    fl_ca_ap <- sa_ca * (j_cyt_muc_l * c_ca_tiss - j_muc_cyt_l * c_ca_pcl)
    fl_ca_bl <- sa_ca * (j_out_cyt_l * fu * c_ca_inter - j_cyt_out_l * c_ca_tiss)
    fl_ca_lys <- sa_ca_lys * (j_cyt_lys_l * c_ca_tiss - j_lys_ca * c_ca_lys)
    fl_ca_pgp <- sa_ca * vmax_pgp * fu * fn_cyt_l * c_ca_tiss / (km_pgp + fu * fn_cyt_l * c_ca_tiss)
    fl_ca_vi <- q_ca * (c_ca_vas / bpr - c_ca_inter)

    fl_ta_diff <- (dc_min / t_ta_muc) * sa_ta * (c_ta_muc - c_ta_pcl)
    fl_ta_ap <- sa_ta * (j_cyt_muc_l * c_ta_tiss - j_muc_cyt_l * c_ta_pcl)
    fl_ta_bl <- sa_ta * (j_out_cyt_l * fu * c_ta_inter - j_cyt_out_l * c_ta_tiss)
    fl_ta_lys <- sa_ta_lys * (j_cyt_lys_l * c_ta_tiss - j_lys_ta * c_ta_lys)
    fl_ta_pgp <- sa_ta * vmax_pgp * fu * fn_cyt_l * c_ta_tiss / (km_pgp + fu * fn_cyt_l * c_ta_tiss)
    fl_ta_vi <- q_ta * (c_ta_vas / bpr - c_ta_inter)

    fl_pa_ap <- sa_pa * (j_cyt_muc_l * c_pa_tiss - j_muc_cyt_l * c_pa_muc)
    fl_pa_bl <- sa_pa * (j_out_cyt_l * fu * c_pa_inter - j_cyt_out_l * c_pa_tiss)
    fl_pa_lys <- sa_pa_lys * (j_cyt_lys_l * c_pa_tiss - j_lys_pa * c_pa_lys)
    fl_pa_pgp <- sa_pa * vmax_pgp * fu * fn_cyt_l * c_pa_tiss / (km_pgp + fu * fn_cyt_l * c_pa_tiss)
    fl_pa_vi <- q_total * (c_pa_vas / bpr - c_pa_inter)

    # Systemic organ lysosomal fluxes (ng/min)
    fl_brain_lys <- sa_brain_lys * (j_cyt_lys_gen * c_brain - j_lys_brain * c_brain_lys)
    fl_heart_lys <- sa_heart_lys * (j_cyt_lys_gen * c_heart - j_lys_heart * c_heart_lys)
    fl_kid_lys <- sa_kid_lys * (j_cyt_lys_gen * c_kid - j_lys_kid * c_kid_lys)
    fl_liver_lys <- sa_liver_lys * (j_cyt_lys_gen * c_liver - j_lys_liver * c_liver_lys)
    fl_gi_lys <- sa_gi_lys * (j_cyt_lys_gen * c_gi - j_lys_gi * c_gi_lys)
    fl_spleen_lys <- sa_spleen_lys * (j_cyt_lys_gen * c_spleen - j_lys_spleen * c_spleen_lys)
    fl_muscle_lys <- sa_muscle_lys * (j_cyt_lys_gen * c_muscle - j_lys_muscle * c_muscle_lys)
    fl_skin_lys <- sa_skin_lys * (j_cyt_lys_gen * c_skin - j_lys_skin * c_skin_lys)
    fl_slow_lys <- sa_slow_lys * (j_cyt_lys_gen * c_slow - j_lys_slow * c_slow_lys)
    fl_other_lys <- sa_other_lys * (j_cyt_lys_gen * c_other - j_lys_other * c_other_lys)

    # ODEs for drug amounts (mg; 1 ng/min = 1e-6 mg/min)
    # Upper airway (Eqs. 26-31)
    d/dt(ua_mucus) <- -fl_ua_diff * 1e-6 - k_ua_mcc * ua_mucus + k_ca_mcc * ca_mucus
    d/dt(ua_pcl) <- (fl_ua_diff + fl_ua_ap + fl_ua_pgp) * 1e-6 - k_ua_mcc * ua_pcl + k_ca_mcc * ca_pcl
    d/dt(ua_tissue) <- (-fl_ua_ap + fl_ua_bl - fl_ua_lys - fl_ua_pgp) * 1e-6
    d/dt(ua_inter) <- (fl_ua_vi - fl_ua_bl) * 1e-6
    d/dt(ua_lys) <- fl_ua_lys * 1e-6
    d/dt(ua_vas) <- (q_ua * (c_art - c_ua_vas) - fl_ua_vi) * 1e-6

    # Conducting airway (Eqs. 32-37)
    d/dt(ca_mucus) <- -fl_ca_diff * 1e-6 - k_ca_mcc * ca_mucus + k_ta_mcc * ta_mucus
    d/dt(ca_pcl) <- (fl_ca_diff + fl_ca_ap + fl_ca_pgp) * 1e-6 - k_ca_mcc * ca_pcl + k_ta_mcc * ta_pcl
    d/dt(ca_tissue) <- (-fl_ca_ap + fl_ca_bl - fl_ca_lys - fl_ca_pgp) * 1e-6
    d/dt(ca_inter) <- (fl_ca_vi - fl_ca_bl) * 1e-6
    d/dt(ca_lys) <- fl_ca_lys * 1e-6
    d/dt(ca_vas) <- (q_ca * (c_art - c_ca_vas) - fl_ca_vi) * 1e-6

    # Transitional airway (Eqs. 38-43)
    d/dt(ta_mucus) <- -fl_ta_diff * 1e-6 - k_ta_mcc * ta_mucus
    d/dt(ta_pcl) <- (fl_ta_diff + fl_ta_ap + fl_ta_pgp) * 1e-6 - k_ta_mcc * ta_pcl
    d/dt(ta_tissue) <- (-fl_ta_ap + fl_ta_bl - fl_ta_lys - fl_ta_pgp) * 1e-6
    d/dt(ta_inter) <- (fl_ta_vi - fl_ta_bl) * 1e-6
    d/dt(ta_lys) <- fl_ta_lys * 1e-6
    d/dt(ta_vas) <- (q_ta * (c_art - c_ta_vas) - fl_ta_vi) * 1e-6

    # Pulmonary alveolar region (Eqs. 44-48)
    d/dt(pa_mucus) <- (fl_pa_ap + fl_pa_pgp) * 1e-6
    d/dt(pa_tissue) <- (-fl_pa_ap + fl_pa_bl - fl_pa_lys - fl_pa_pgp) * 1e-6
    d/dt(pa_inter) <- (fl_pa_vi - fl_pa_bl) * 1e-6
    d/dt(pa_lys) <- fl_pa_lys * 1e-6
    d/dt(pa_vas) <- (q_total * (c_ven - c_pa_vas) - fl_pa_vi) * 1e-6

    # Arterial and venous blood (Eqs. 49-50)
    d/dt(arterial) <- (q_total * (c_pa_vas - c_art) - gfr * (fu / bpr) * c_art) * 1e-6
    d/dt(venous) <- (q_brain * bp_fu * c_brain / kp_brain +
      q_heart * bp_fu * c_heart / kp_heart +
      q_kid * bp_fu * c_kid / kp_kidney +
      q_ua * c_ua_vas + q_ca * c_ca_vas + q_ta * c_ta_vas +
      q_muscle * bp_fu * c_muscle / kp_muscle +
      q_skin * bp_fu * c_skin / kp_skin +
      q_slow * bp_fu * c_slow / kp_slow +
      q_other * bp_fu * c_other / kp_other +
      (q_liver + q_gi + q_spleen) * bp_fu * c_liver / kp_liver -
      q_total * c_ven) * 1e-6

    # Systemic tissues and nested lysosomes (Eqs. 51-72)
    d/dt(brain) <- (q_brain * (c_art - bp_fu * c_brain / kp_brain) - fl_brain_lys) * 1e-6
    d/dt(brain_lys) <- fl_brain_lys * 1e-6

    d/dt(heart) <- (q_heart * (c_art - bp_fu * c_heart / kp_heart) - fl_heart_lys) * 1e-6
    d/dt(heart_lys) <- fl_heart_lys * 1e-6

    d/dt(kidney) <- (q_kid * (c_art - bp_fu * c_kid / kp_kidney) - fl_kid_lys -
      v_kid_cyt * vmax_kid * fu * c_kid / (km_kid + fu * c_kid)) * 1e-6
    d/dt(kidney_lys) <- fl_kid_lys * 1e-6

    d/dt(liver) <- (q_liver * c_art +
      q_gi * bp_fu * c_gi / kp_gut +
      q_spleen * bp_fu * c_spleen / kp_spleen -
      (q_liver + q_gi + q_spleen) * bp_fu * c_liver / kp_liver -
      fl_liver_lys - cl_liv * fu * c_liver) * 1e-6
    d/dt(liver_lys) <- fl_liver_lys * 1e-6

    d/dt(depot) <- -ka * depot + k_ua_mcc * ua_mucus + k_ua_mcc * ua_pcl
    d/dt(gut) <- (q_gi * (c_art - bp_fu * c_gi / kp_gut) - fl_gi_lys) * 1e-6 + ka * depot
    d/dt(gut_lys) <- fl_gi_lys * 1e-6

    d/dt(spleen) <- (q_spleen * (c_art - bp_fu * c_spleen / kp_spleen) - fl_spleen_lys) * 1e-6
    d/dt(spleen_lys) <- fl_spleen_lys * 1e-6

    d/dt(muscle) <- (q_muscle * (c_art - bp_fu * c_muscle / kp_muscle) - fl_muscle_lys) * 1e-6
    d/dt(muscle_lys) <- fl_muscle_lys * 1e-6

    d/dt(skin) <- (q_skin * (c_art - bp_fu * c_skin / kp_skin) - fl_skin_lys) * 1e-6
    d/dt(skin_lys) <- fl_skin_lys * 1e-6

    d/dt(slow) <- (q_slow * (c_art - bp_fu * c_slow / kp_slow) - fl_slow_lys) * 1e-6
    d/dt(slow_lys) <- fl_slow_lys * 1e-6

    d/dt(other) <- (q_other * (c_art - bp_fu * c_other / kp_other) - fl_other_lys) * 1e-6
    d/dt(other_lys) <- fl_other_lys * 1e-6

    # Oral bioavailability on GI depot
    f(depot) <- exp(lfdepot)

    # Derived outputs (ng/mL); deterministic (no residual error)
    C_blood <- c_ven
    C_plasma <- c_ven / bpr
    C_heart <- (heart + heart_lys) * 1e6 / v_heart
    C_liver <- (liver + liver_lys) * 1e6 / v_liver
    C_kidney <- (kidney + kidney_lys) * 1e6 / v_kid
    lung_amt_total <- ua_mucus + ca_mucus + ta_mucus + pa_mucus +
      ua_pcl + ca_pcl + ta_pcl +
      ua_tissue + ca_tissue + ta_tissue + pa_tissue +
      ua_lys + ca_lys + ta_lys + pa_lys +
      ua_inter + ca_inter + ta_inter + pa_inter +
      ua_vas + ca_vas + ta_vas + pa_vas
    C_lung_unbound <- fu * lung_amt_total * 1e6 / v_lung_total
    C_lung_inter_unbound <- fu * (ua_inter + ca_inter + ta_inter + pa_inter) * 1e6 /
      (v_ua_inter + v_ca_inter + v_ta_inter + v_pa_inter)
    Cc <- C_blood
  })
}
