Aulin_2022_grepafloxacin_pbpk <- function() {
  description <- paste(
    "PBPK (minimal lung PBPK, permeability-limited, 33 ODEs). Grepafloxacin",
    "disposition in adult patients across plasma, a residual peripheral body",
    "compartment, and a six-zone lower respiratory tract (right and left",
    "upper, middle and lower zones), each resolved into pulmonary capillaries,",
    "interstitium, epithelial lining fluid (ELF), alveolar macrophage (AM)",
    "cytosol and AM lysosomes. Defaults to the best-performing drug-specific",
    "model (active_elf_on = 1, active_macrophage_on = 1) incorporating in-vitro",
    "Calu-3 alveolar epithelial and rat AM influx/efflux permeabilities; setting",
    "both switches to 0 yields the paper's general passive permeability-limited",
    "model. Systemic parameters (ka, CL, tissue-to-blood partition coefficient",
    "and proportional plasma residual error) were estimated from naively pooled",
    "serum data; no inter-individual variability was estimated.",
    sep = " "
  )
  reference <- paste(
    "Aulin LBS, Tandar ST, van Zijp T, van Ballegooie E, van der Graaf PH,",
    "Saleh MAA, Valitalo P, van Hasselt JGC. Physiologically Based Modelling",
    "Framework for Prediction of Pulmonary Pharmacokinetics of Antimicrobial",
    "Target Site Concentrations. Clin Pharmacokinet. 2022;61(12):1735-1748.",
    "doi:10.1007/s40262-022-01186-3.",
    sep = " "
  )
  vignette <- "Aulin_2022_fluoroquinolones_lung_pbpk"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "depot"

  paper_specific_compartment_pattern <- "^lung_"
  paper_specific_parameters <- c(
    "active_elf_on",
    "active_macrophage_on",
    "n_macrophage_elf",
    "ph_elf",
    "ph_interstitium",
    "ph_cytosol",
    "pore_radius_small",
    "pore_radius_large"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales blood reservoir volume (0.0771 L/kg), lower respiratory tract",
        "volume (0.0076 * 0.8333 L/kg) and residual peripheral body volume",
        "(WT - V_blood - V_LRT, assuming 1 L/kg density). Study mean for",
        "grepafloxacin (Cook et al. 1995) is 71 kg.",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "grepafloxacin", units = "mg", specimen = "administration site", verified = TRUE),
    blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    other = list(analyte = "grepafloxacin", units = "mg", specimen = "tissue", verified = TRUE),
    lung_ru_blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_ru_interstitium = list(analyte = "grepafloxacin", units = "mg", specimen = "tissue", verified = TRUE),
    lung_ru_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_ru_am_cytosol = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    lung_ru_am_lysosome = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    lung_rm_blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_rm_interstitium = list(analyte = "grepafloxacin", units = "mg", specimen = "tissue", verified = TRUE),
    lung_rm_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_rm_am_cytosol = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    lung_rm_am_lysosome = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    lung_rl_blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_rl_interstitium = list(analyte = "grepafloxacin", units = "mg", specimen = "tissue", verified = TRUE),
    lung_rl_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_rl_am_cytosol = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    lung_rl_am_lysosome = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    lung_lu_blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_lu_interstitium = list(analyte = "grepafloxacin", units = "mg", specimen = "tissue", verified = TRUE),
    lung_lu_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_lu_am_cytosol = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    lung_lu_am_lysosome = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    lung_lm_blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_lm_interstitium = list(analyte = "grepafloxacin", units = "mg", specimen = "tissue", verified = TRUE),
    lung_lm_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_lm_am_cytosol = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    lung_lm_am_lysosome = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    lung_ll_blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_ll_interstitium = list(analyte = "grepafloxacin", units = "mg", specimen = "tissue", verified = TRUE),
    lung_ll_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_ll_am_cytosol = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    lung_ll_am_lysosome = list(
      analyte = "grepafloxacin",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "mean 57 years (range 27-75)",
    weight_range = "mean 71 kg (range 45.0-107.5)",
    sex_female_pct = 45.8,
    disease_state = "Adult patients undergoing bronchoscopy",
    dose_range = "400 mg PO once daily for 5 days (last dose at 96 h)",
    notes = paste(
      "Steady-state clinical data from Cook et al. (1995), summarised in",
      "Electronic Supplementary Material 1 Table S3 (24 patients: 13 male,",
      "11 female; 5-7 subjects per bronchoalveolar lavage sampling time point).",
      "Empirical plasma PK parameters were fitted to naively pooled serum",
      "observations (Table S4; 95% CIs not obtained).",
      sep = " "
    )
  )

  ini({
    # Empirical systemic PK parameters fitted to serum observations (Table S4)
    lka <- log(0.153); label("Apparent oral first-order absorption rate constant (1/h)") # Supplement 1 Table S4: Ka = 0.153 /h (CI not obtained)
    lcl <- log(12.5); label("Apparent blood clearance (L/h)") # Supplement 1 Table S4: CL = 12.5 L/h (CI not obtained)
    lpc_other <- log(0.802); label("Peripheral tissue-to-blood partition coefficient (unitless)") # Supplement 1 Table S4: Kptissue = 0.802 (CI not obtained)

    # Drug-specific physicochemical properties (Table S3 and Supplement 2 Execution_Grepafloxacin_ON.r)
    mw <- fixed(359.3947); label("Molecular weight (g/mol)") # Supplement 2 Execution_Grepafloxacin_ON.r: MW = 359.3947 (Table S3 rounds to 359.39)
    logp <- fixed(0.724); label("Octanol-water lipophilicity index, logP (unitless)") # Supplement 2 Execution_Grepafloxacin_ON.r: LogP = 0.724 (Table S3 rounds to 0.72)
    pka1 <- fixed(5.88); label("Strongest acidic pKa (unitless)") # Supplement 1 Table S3 & Supplement 2: pkaa = 5.88
    pka2 <- fixed(8.77); label("Conjugate-acid pKa of strongest basic group (unitless)") # Supplement 1 Table S3 & Supplement 2: pkab = 8.77
    bpr <- fixed(1.332); label("Blood-to-plasma concentration ratio (unitless)") # Supplement 2 Execution_Grepafloxacin_ON.r: BP = 1.332 (Table S3 rounds to 1.33)
    fu <- fixed(0.5); label("Fraction unbound in plasma (fraction)") # Supplement 1 Table S3 & Supplement 2: fup = 0.5

    # Drug-specific active transport parameters (Table S3 and Supplement 2 Execution_Grepafloxacin_ON.r)
    active_elf_on <- fixed(1); label("Indicator for in-vitro alveolar epithelial transport, 1=on 0=off (unitless)") # Supplement 2 Execution_Grepafloxacin_ON.r: ACTIVE_F_ON = 1 (0 in OFF)
    active_macrophage_on <- fixed(1); label("Indicator for in-vitro alveolar macrophage transport, 1=on 0=off (unitless)") # Supplement 2 Execution_Grepafloxacin_ON.r: ACTIVE_AM_ON = 1 (0 in OFF)
    papp_elf_influx <- fixed(11.8e-7 * 3600); label("Calu-3 alveolar epithelial influx apparent permeability (dm/h)") # Supplement 2: 11.8e-7 * 3600 dm/h (Table S3: 11.8e-6 cm/s)
    papp_elf_efflux <- fixed(3.1e-7 * 3600); label("Calu-3 alveolar epithelial efflux apparent permeability (dm/h)") # Supplement 2: 3.1e-7 * 3600 dm/h (Table S3: 3.1e-6 cm/s)
    cl_macrophage_influx <- fixed(28.5e-6 * 60); label("Alveolar macrophage influx clearance per mg protein (L/h/mg)") # Supplement 2: 28.5e-6 * 60 L/h/mg (Table S3: 28.5e-6 L/min/mg protein)
    cl_macrophage_efflux <- fixed(0.67e-6 * 60); label("Alveolar macrophage efflux clearance per mg protein (L/h/mg)") # Supplement 2: 0.67e-6 * 60 L/h/mg (Table S3: 0.67e-6 L/min/mg protein)

    # Core physiological system parameters (Table 1 and Supplement 2 minimal_PBPK_lung_1CMT_model_fit.R)
    qc <- fixed(389.988); label("Cardiac output (L/h)") # Supplement 2: 108.33 * 60^2 / 1000 = 389.988 L/h (Table 1 rounds to 390 L/h)
    fvol_blood <- fixed(0.0771); label("Blood reservoir volume per kg body weight (L/kg)") # Table 1 & Supplement 2: Dbl = 0.0514 + 0.0257 = 0.0771 L/kg
    fvol_lung <- fixed(0.0076); label("Lung volume per kg body weight (L/kg)") # Table 1 & Supplement 2: Dlung = 0.0076 L/kg
    v_elf_total <- fixed(0.025); label("Total lung epithelial lining fluid volume before LRT scaling (L)") # Table 1 & Supplement 2: V_ELF_tot = 25 mL = 0.025 L
    n_macrophage_elf <- fixed(2e10); label("Alveolar macrophage number concentration in ELF (cells/L)") # Supplement 2: A_M_F = 2 * 10^6 * 10^4 = 2e10 cells/L (Table 1 misprints 1.99e13)
    ph_blood <- fixed(7.4); label("Pulmonary capillary blood pH (unitless)") # Supplement 2: pH_capillary = 7.4
    ph_interstitium <- fixed(7.4); label("Lung interstitial fluid pH (unitless)") # Table 1 & Supplement 2: pH_interstitium = 7.4
    ph_elf <- fixed(6.6); label("Epithelial lining fluid pH (unitless)") # Table 1 & Supplement 2: pH_ELF = 6.6
    ph_cytosol <- fixed(7.2); label("Alveolar macrophage cytosolic pH (unitless)") # Table 1 & Supplement 2: pH_cytosol = 7.2
    ph_lys <- fixed(4.75); label("Alveolar macrophage lysosomal pH (unitless)") # Table 1 & Supplement 2: pH_lysosome = 4.75
    pore_radius_small <- fixed(0.32); label("Small tight-junction pore radius in alveolar epithelium (nm)") # Table 1 (0.32e-8 dm) & Supplement 2 (Pr_s = 0.32 nm)
    pore_radius_large <- fixed(11.56); label("Large tight-junction pore radius in alveolar epithelium (nm)") # Table 1 (11.56e-8 dm) & Supplement 2 (Pr_l = 11.56 nm)

    # Residual error (Table S4)
    propSd <- 0.384; label("Proportional residual error on plasma concentration (fraction)") # Supplement 1 Table S4: Prop. Error = 0.384
  })

  model({
    # 1. Empirical systemic parameters
    ka <- exp(lka)
    cl <- exp(lcl)
    pc_other <- exp(lpc_other)

    # 2. Regional lung perfusion fractions (Table 1; Supplement 2)
    f_q_upper <- 0.116
    f_q_middle <- 0.297
    f_q_lower <- 0.587
    f_q_left <- 0.46
    f_q_right <- 0.54

    q_ru <- f_q_upper * f_q_right * qc
    q_lu <- f_q_upper * f_q_left * qc
    q_rm <- f_q_middle * f_q_right * qc
    q_lm <- f_q_middle * f_q_left * qc
    q_rl <- f_q_lower * f_q_right * qc
    q_ll <- f_q_lower * f_q_left * qc

    # 3. Systemic and lung volumes (Table 1; Supplement 2)
    f_lrt <- 0.8333
    v_blood <- fvol_blood * WT
    v_lrt <- fvol_lung * WT * f_lrt
    v_other <- WT - v_lrt - v_blood

    f_interstitium <- 0.2
    v_interstitium <- f_interstitium * v_lrt
    v_pbr <- 0.089 * f_lrt
    v_elf <- v_elf_total * f_lrt

    split_vol_upper <- 0.25
    split_vol_m <- 0.36
    split_vol_l <- 0.39
    split_vol_right <- 0.5341
    split_vol_left <- 0.4659

    split_vol_ur <- split_vol_upper * split_vol_right
    split_vol_ul <- split_vol_upper * split_vol_left
    split_vol_mr <- split_vol_m * split_vol_right
    split_vol_ml <- split_vol_m * split_vol_left
    split_vol_lr <- split_vol_l * split_vol_right
    split_vol_ll <- split_vol_l * split_vol_left

    # 4. Macrophage, lysosome, surface area and barrier geometry (Table 1; Supplement 2)
    v_macrophage <- 2.42e-12
    protein_macrophage <- 107e-9
    v_lysosome <- 16.6e-14 * 1e-3
    f_cytosol <- 0.87
    f_lysosome <- 0.093

    sa_alveolar <- 130e2
    sa_capillary <- sa_alveolar * 0.9
    pi_val <- 3.141592653589793
    sa_macrophage <- (v_macrophage / (4 / 3) / pi_val)^(2 / 3) * pi_val * 4
    sa_lysosome <- 14.6e-9 * 1e-2

    pa_small <- 3.03e-3
    pa_large <- 7.90e-7
    f_pores_endo <- 0.002
    th_endothelium <- 0.48e-5
    th_pneumocyte <- 0.36e-5

    # 5. Passive transmembrane and paracellular diffusion (Eqs. 3-8; Supplement 2)
    t_pd <- 0.5 * 10^(0.939 * logp - 6.210) * 3600 / 10
    t_pd_b <- t_pd * 0.998
    t_pd_f <- t_pd * (1 - pa_small + pa_large)
    t_pd_am <- t_pd * 2

    daq <- 10^(-4.113 - 0.4609 * log10(mw))
    temp_k <- 309.95
    temp_c <- temp_k - 273.15
    eta_log <- (1.1709 * (20 - temp_c) - 0.001827 * (temp_c - 20)^2) / (temp_c + 89.93)
    eta_water <- 10^(eta_log + log10(1.0020)) * 1e-2
    mol_radius_nm <- (1.38e-23 * temp_k) / (6 * pi_val * eta_water * daq) * 1e14
    pr_s_on <- ifelse(mol_radius_nm < pore_radius_small, 1, 0)
    pr_l_on <- ifelse(mol_radius_nm < pore_radius_large, 1, 0)

    f_pores <- pa_small * pr_s_on + pa_large * pr_l_on
    p_pd_endo <- daq * f_pores_endo * 3600 / 100
    p_pd <- daq * f_pores * 3600 / 100

    # Henderson-Hasselbalch neutral fractions (Eqs. 4-6; Supplement 2)
    nf_blood <- (1 / (1 + 10^(ph_blood - pka1))) * (1 / (1 + 10^(pka2 - ph_blood)))
    nf_interstitium <- (1 / (1 + 10^(ph_interstitium - pka1))) * (1 / (1 + 10^(pka2 - ph_interstitium)))
    nf_elf <- (1 / (1 + 10^(ph_elf - pka1))) * (1 / (1 + 10^(pka2 - ph_elf)))
    nf_cytosol <- (1 / (1 + 10^(ph_cytosol - pka1))) * (1 / (1 + 10^(pka2 - ph_cytosol)))
    nf_lysosome <- (1 / (1 + 10^(ph_lys - pka1))) * (1 / (1 + 10^(pka2 - ph_lys)))

    # 6. Zone-specific volumes and clearances
    # Right upper zone
    v_ru_b <- v_pbr * split_vol_ur
    v_ru_i <- v_interstitium * split_vol_ur
    v_ru_f <- v_elf * split_vol_ur
    n_ru_am <- n_macrophage_elf * v_ru_f
    v_ru_am_total <- n_ru_am * v_macrophage
    v_ru_m <- v_ru_am_total * f_cytosol
    v_ru_l <- v_ru_am_total * f_lysosome
    n_ru_lys <- v_ru_l / v_lysosome

    ru_bi_tpd <- t_pd_b * sa_capillary * split_vol_ur
    ru_bi_ppd <- p_pd_endo / th_endothelium * sa_capillary * split_vol_ur
    ru_if_tpd <- (1 - active_elf_on) * t_pd_f * sa_alveolar * split_vol_ur
    ru_if_ppd <- p_pd / th_pneumocyte * sa_alveolar * split_vol_ur
    ru_fm_tpd <- (1 - active_macrophage_on) * t_pd_am * sa_macrophage * n_ru_am
    ru_ml_tpd <- t_pd_am * sa_lysosome * n_ru_lys
    ru_f_efx <- active_elf_on * papp_elf_efflux * sa_alveolar * split_vol_ur - ru_if_ppd * active_elf_on
    ru_f_ifx <- active_elf_on * papp_elf_influx * sa_alveolar * split_vol_ur - ru_if_ppd * active_elf_on
    ru_am_efx <- active_macrophage_on * cl_macrophage_efflux * protein_macrophage * n_ru_am
    ru_am_ifx <- active_macrophage_on * cl_macrophage_influx * protein_macrophage * n_ru_am

    # Right middle zone
    v_rm_b <- v_pbr * split_vol_mr
    v_rm_i <- v_interstitium * split_vol_mr
    v_rm_f <- v_elf * split_vol_mr
    n_rm_am <- n_macrophage_elf * v_rm_f
    v_rm_am_total <- n_rm_am * v_macrophage
    v_rm_m <- v_rm_am_total * f_cytosol
    v_rm_l <- v_rm_am_total * f_lysosome
    n_rm_lys <- v_rm_l / v_lysosome

    rm_bi_tpd <- t_pd_b * sa_capillary * split_vol_mr
    rm_bi_ppd <- p_pd_endo / th_endothelium * sa_capillary * split_vol_mr
    rm_if_tpd <- (1 - active_elf_on) * t_pd_f * sa_alveolar * split_vol_mr
    rm_if_ppd <- p_pd / th_pneumocyte * sa_alveolar * split_vol_mr
    rm_fm_tpd <- (1 - active_macrophage_on) * t_pd_am * sa_macrophage * n_rm_am
    rm_ml_tpd <- t_pd_am * sa_lysosome * n_rm_lys
    rm_f_efx <- active_elf_on * papp_elf_efflux * sa_alveolar * split_vol_mr - rm_if_ppd * active_elf_on
    rm_f_ifx <- active_elf_on * papp_elf_influx * sa_alveolar * split_vol_mr - rm_if_ppd * active_elf_on
    rm_am_efx <- active_macrophage_on * cl_macrophage_efflux * protein_macrophage * n_rm_am
    rm_am_ifx <- active_macrophage_on * cl_macrophage_influx * protein_macrophage * n_rm_am

    # Right lower zone
    v_rl_b <- v_pbr * split_vol_lr
    v_rl_i <- v_interstitium * split_vol_lr
    v_rl_f <- v_elf * split_vol_lr
    n_rl_am <- n_macrophage_elf * v_rl_f
    v_rl_am_total <- n_rl_am * v_macrophage
    v_rl_m <- v_rl_am_total * f_cytosol
    v_rl_l <- v_rl_am_total * f_lysosome
    n_rl_lys <- v_rl_l / v_lysosome

    rl_bi_tpd <- t_pd_b * sa_capillary * split_vol_lr
    rl_bi_ppd <- p_pd_endo / th_endothelium * sa_capillary * split_vol_lr
    rl_if_tpd <- (1 - active_elf_on) * t_pd_f * sa_alveolar * split_vol_lr
    rl_if_ppd <- p_pd / th_pneumocyte * sa_alveolar * split_vol_lr
    rl_fm_tpd <- (1 - active_macrophage_on) * t_pd_am * sa_macrophage * n_rl_am
    rl_ml_tpd <- t_pd_am * sa_lysosome * n_rl_lys
    rl_f_efx <- active_elf_on * papp_elf_efflux * sa_alveolar * split_vol_lr - rl_if_ppd * active_elf_on
    rl_f_ifx <- active_elf_on * papp_elf_influx * sa_alveolar * split_vol_lr - rl_if_ppd * active_elf_on
    rl_am_efx <- active_macrophage_on * cl_macrophage_efflux * protein_macrophage * n_rl_am
    rl_am_ifx <- active_macrophage_on * cl_macrophage_influx * protein_macrophage * n_rl_am

    # Left upper zone (uses split_vol_ul so zone volume fractions sum to 1; see vignette Errata)
    v_lu_b <- v_pbr * split_vol_ul
    v_lu_i <- v_interstitium * split_vol_ul
    v_lu_f <- v_elf * split_vol_ul
    n_lu_am <- n_macrophage_elf * v_lu_f
    v_lu_am_total <- n_lu_am * v_macrophage
    v_lu_m <- v_lu_am_total * f_cytosol
    v_lu_l <- v_lu_am_total * f_lysosome
    n_lu_lys <- v_lu_l / v_lysosome

    lu_bi_tpd <- t_pd_b * sa_capillary * split_vol_ul
    lu_bi_ppd <- p_pd_endo / th_endothelium * sa_capillary * split_vol_ul
    lu_if_tpd <- (1 - active_elf_on) * t_pd_f * sa_alveolar * split_vol_ul
    lu_if_ppd <- p_pd / th_pneumocyte * sa_alveolar * split_vol_ul
    lu_fm_tpd <- (1 - active_macrophage_on) * t_pd_am * sa_macrophage * n_lu_am
    lu_ml_tpd <- t_pd_am * sa_lysosome * n_lu_lys
    lu_f_efx <- active_elf_on * papp_elf_efflux * sa_alveolar * split_vol_ul - lu_if_ppd * active_elf_on
    lu_f_ifx <- active_elf_on * papp_elf_influx * sa_alveolar * split_vol_ul - lu_if_ppd * active_elf_on
    lu_am_efx <- active_macrophage_on * cl_macrophage_efflux * protein_macrophage * n_lu_am
    lu_am_ifx <- active_macrophage_on * cl_macrophage_influx * protein_macrophage * n_lu_am

    # Left middle zone
    v_lm_b <- v_pbr * split_vol_ml
    v_lm_i <- v_interstitium * split_vol_ml
    v_lm_f <- v_elf * split_vol_ml
    n_lm_am <- n_macrophage_elf * v_lm_f
    v_lm_am_total <- n_lm_am * v_macrophage
    v_lm_m <- v_lm_am_total * f_cytosol
    v_lm_l <- v_lm_am_total * f_lysosome
    n_lm_lys <- v_lm_l / v_lysosome

    lm_bi_tpd <- t_pd_b * sa_capillary * split_vol_ml
    lm_bi_ppd <- p_pd_endo / th_endothelium * sa_capillary * split_vol_ml
    lm_if_tpd <- (1 - active_elf_on) * t_pd_f * sa_alveolar * split_vol_ml
    lm_if_ppd <- p_pd / th_pneumocyte * sa_alveolar * split_vol_ml
    lm_fm_tpd <- (1 - active_macrophage_on) * t_pd_am * sa_macrophage * n_lm_am
    lm_ml_tpd <- t_pd_am * sa_lysosome * n_lm_lys
    lm_f_efx <- active_elf_on * papp_elf_efflux * sa_alveolar * split_vol_ml - lm_if_ppd * active_elf_on
    lm_f_ifx <- active_elf_on * papp_elf_influx * sa_alveolar * split_vol_ml - lm_if_ppd * active_elf_on
    lm_am_efx <- active_macrophage_on * cl_macrophage_efflux * protein_macrophage * n_lm_am
    lm_am_ifx <- active_macrophage_on * cl_macrophage_influx * protein_macrophage * n_lm_am

    # Left lower zone
    v_ll_b <- v_pbr * split_vol_ll
    v_ll_i <- v_interstitium * split_vol_ll
    v_ll_f <- v_elf * split_vol_ll
    n_ll_am <- n_macrophage_elf * v_ll_f
    v_ll_am_total <- n_ll_am * v_macrophage
    v_ll_m <- v_ll_am_total * f_cytosol
    v_ll_l <- v_ll_am_total * f_lysosome
    n_ll_lys <- v_ll_l / v_lysosome

    ll_bi_tpd <- t_pd_b * sa_capillary * split_vol_ll
    ll_bi_ppd <- p_pd_endo / th_endothelium * sa_capillary * split_vol_ll
    ll_if_tpd <- (1 - active_elf_on) * t_pd_f * sa_alveolar * split_vol_ll
    ll_if_ppd <- p_pd / th_pneumocyte * sa_alveolar * split_vol_ll
    ll_fm_tpd <- (1 - active_macrophage_on) * t_pd_am * sa_macrophage * n_ll_am
    ll_ml_tpd <- t_pd_am * sa_lysosome * n_ll_lys
    ll_f_efx <- active_elf_on * papp_elf_efflux * sa_alveolar * split_vol_ll - ll_if_ppd * active_elf_on
    ll_f_ifx <- active_elf_on * papp_elf_influx * sa_alveolar * split_vol_ll - ll_if_ppd * active_elf_on
    ll_am_efx <- active_macrophage_on * cl_macrophage_efflux * protein_macrophage * n_ll_am
    ll_am_ifx <- active_macrophage_on * cl_macrophage_influx * protein_macrophage * n_ll_am

    # 7. ODE system (Eqs. 1-2 and Supplement 2 minimal_PBPK_lung_1CMT_model_fit.R)
    # Note: capillary-to-interstitium driving concentration uses (C_cap * fu * bpr)
    # exactly as coded in the authors' published R/nlmixr script; see vignette Errata.
    d/dt(depot) <- -ka * depot
    d/dt(blood) <- qc * (other / (v_other * pc_other) - blood / v_blood) +
      q_ru * (lung_ru_blood / v_ru_b) +
      q_lu * (lung_lu_blood / v_lu_b) +
      q_rm * (lung_rm_blood / v_rm_b) +
      q_lm * (lung_lm_blood / v_lm_b) +
      q_rl * (lung_rl_blood / v_rl_b) +
      q_ll * (lung_ll_blood / v_ll_b) -
      qc * (blood / v_blood) -
      cl * (blood / v_blood) +
      ka * depot
    d/dt(other) <- qc * (blood / v_blood - other / (v_other * pc_other))

    # Right upper lung zone
    d/dt(lung_ru_blood) <- q_ru * (blood / v_blood - lung_ru_blood / v_ru_b) +
      nf_interstitium * ru_bi_tpd * (lung_ru_interstitium / v_ru_i) -
      nf_blood * ru_bi_tpd * (lung_ru_blood / v_ru_b * fu * bpr) +
      ru_bi_ppd * (lung_ru_interstitium / v_ru_i - lung_ru_blood / v_ru_b * fu * bpr)
    d/dt(lung_ru_interstitium) <- nf_blood * ru_bi_tpd * (lung_ru_blood / v_ru_b * fu * bpr) -
      nf_interstitium * ru_bi_tpd * (lung_ru_interstitium / v_ru_i) +
      ru_bi_ppd * (lung_ru_blood / v_ru_b * fu * bpr - lung_ru_interstitium / v_ru_i) -
      nf_interstitium * ru_if_tpd * (lung_ru_interstitium / v_ru_i) +
      nf_elf * ru_if_tpd * (lung_ru_elf / v_ru_f) +
      ru_if_ppd * (lung_ru_elf / v_ru_f - lung_ru_interstitium / v_ru_i) +
      ru_f_efx * (lung_ru_elf / v_ru_f) -
      ru_f_ifx * (lung_ru_interstitium / v_ru_i)
    d/dt(lung_ru_elf) <- nf_interstitium * ru_if_tpd * (lung_ru_interstitium / v_ru_i) -
      nf_elf * ru_if_tpd * (lung_ru_elf / v_ru_f) +
      ru_if_ppd * (lung_ru_interstitium / v_ru_i - lung_ru_elf / v_ru_f) -
      nf_elf * ru_fm_tpd * (lung_ru_elf / v_ru_f) +
      nf_cytosol * ru_fm_tpd * (lung_ru_am_cytosol / v_ru_m) -
      ru_f_efx * (lung_ru_elf / v_ru_f) +
      ru_f_ifx * (lung_ru_interstitium / v_ru_i) -
      ru_am_ifx * (lung_ru_elf / v_ru_f) +
      ru_am_efx * (lung_ru_am_cytosol / v_ru_m)
    d/dt(lung_ru_am_cytosol) <- nf_elf * ru_fm_tpd * (lung_ru_elf / v_ru_f) -
      nf_cytosol * ru_fm_tpd * (lung_ru_am_cytosol / v_ru_m) +
      ru_am_ifx * (lung_ru_elf / v_ru_f) -
      ru_am_efx * (lung_ru_am_cytosol / v_ru_m) -
      nf_cytosol * ru_ml_tpd * (lung_ru_am_cytosol / v_ru_m) +
      nf_lysosome * ru_ml_tpd * (lung_ru_am_lysosome / v_ru_l)
    d/dt(lung_ru_am_lysosome) <- nf_cytosol * ru_ml_tpd * (lung_ru_am_cytosol / v_ru_m) -
      nf_lysosome * ru_ml_tpd * (lung_ru_am_lysosome / v_ru_l)

    # Right middle lung zone
    d/dt(lung_rm_blood) <- q_rm * (blood / v_blood - lung_rm_blood / v_rm_b) +
      nf_interstitium * rm_bi_tpd * (lung_rm_interstitium / v_rm_i) -
      nf_blood * rm_bi_tpd * (lung_rm_blood / v_rm_b * fu * bpr) +
      rm_bi_ppd * (lung_rm_interstitium / v_rm_i - lung_rm_blood / v_rm_b * fu * bpr)
    d/dt(lung_rm_interstitium) <- nf_blood * rm_bi_tpd * (lung_rm_blood / v_rm_b * fu * bpr) -
      nf_interstitium * rm_bi_tpd * (lung_rm_interstitium / v_rm_i) +
      rm_bi_ppd * (lung_rm_blood / v_rm_b * fu * bpr - lung_rm_interstitium / v_rm_i) -
      nf_interstitium * rm_if_tpd * (lung_rm_interstitium / v_rm_i) +
      nf_elf * rm_if_tpd * (lung_rm_elf / v_rm_f) +
      rm_if_ppd * (lung_rm_elf / v_rm_f - lung_rm_interstitium / v_rm_i) +
      rm_f_efx * (lung_rm_elf / v_rm_f) -
      rm_f_ifx * (lung_rm_interstitium / v_rm_i)
    d/dt(lung_rm_elf) <- nf_interstitium * rm_if_tpd * (lung_rm_interstitium / v_rm_i) -
      nf_elf * rm_if_tpd * (lung_rm_elf / v_rm_f) +
      rm_if_ppd * (lung_rm_interstitium / v_rm_i - lung_rm_elf / v_rm_f) -
      nf_elf * rm_fm_tpd * (lung_rm_elf / v_rm_f) +
      nf_cytosol * rm_fm_tpd * (lung_rm_am_cytosol / v_rm_m) -
      rm_f_efx * (lung_rm_elf / v_rm_f) +
      rm_f_ifx * (lung_rm_interstitium / v_rm_i) -
      rm_am_ifx * (lung_rm_elf / v_rm_f) +
      rm_am_efx * (lung_rm_am_cytosol / v_rm_m)
    d/dt(lung_rm_am_cytosol) <- nf_elf * rm_fm_tpd * (lung_rm_elf / v_rm_f) -
      nf_cytosol * rm_fm_tpd * (lung_rm_am_cytosol / v_rm_m) +
      rm_am_ifx * (lung_rm_elf / v_rm_f) -
      rm_am_efx * (lung_rm_am_cytosol / v_rm_m) -
      nf_cytosol * rm_ml_tpd * (lung_rm_am_cytosol / v_rm_m) +
      nf_lysosome * rm_ml_tpd * (lung_rm_am_lysosome / v_rm_l)
    d/dt(lung_rm_am_lysosome) <- nf_cytosol * rm_ml_tpd * (lung_rm_am_cytosol / v_rm_m) -
      nf_lysosome * rm_ml_tpd * (lung_rm_am_lysosome / v_rm_l)

    # Right lower lung zone
    d/dt(lung_rl_blood) <- q_rl * (blood / v_blood - lung_rl_blood / v_rl_b) +
      nf_interstitium * rl_bi_tpd * (lung_rl_interstitium / v_rl_i) -
      nf_blood * rl_bi_tpd * (lung_rl_blood / v_rl_b * fu * bpr) +
      rl_bi_ppd * (lung_rl_interstitium / v_rl_i - lung_rl_blood / v_rl_b * fu * bpr)
    d/dt(lung_rl_interstitium) <- nf_blood * rl_bi_tpd * (lung_rl_blood / v_rl_b * fu * bpr) -
      nf_interstitium * rl_bi_tpd * (lung_rl_interstitium / v_rl_i) +
      rl_bi_ppd * (lung_rl_blood / v_rl_b * fu * bpr - lung_rl_interstitium / v_rl_i) -
      nf_interstitium * rl_if_tpd * (lung_rl_interstitium / v_rl_i) +
      nf_elf * rl_if_tpd * (lung_rl_elf / v_rl_f) +
      rl_if_ppd * (lung_rl_elf / v_rl_f - lung_rl_interstitium / v_rl_i) +
      rl_f_efx * (lung_rl_elf / v_rl_f) -
      rl_f_ifx * (lung_rl_interstitium / v_rl_i)
    d/dt(lung_rl_elf) <- nf_interstitium * rl_if_tpd * (lung_rl_interstitium / v_rl_i) -
      nf_elf * rl_if_tpd * (lung_rl_elf / v_rl_f) +
      rl_if_ppd * (lung_rl_interstitium / v_rl_i - lung_rl_elf / v_rl_f) -
      nf_elf * rl_fm_tpd * (lung_rl_elf / v_rl_f) +
      nf_cytosol * rl_fm_tpd * (lung_rl_am_cytosol / v_rl_m) -
      rl_f_efx * (lung_rl_elf / v_rl_f) +
      rl_f_ifx * (lung_rl_interstitium / v_rl_i) -
      rl_am_ifx * (lung_rl_elf / v_rl_f) +
      rl_am_efx * (lung_rl_am_cytosol / v_rl_m)
    d/dt(lung_rl_am_cytosol) <- nf_elf * rl_fm_tpd * (lung_rl_elf / v_rl_f) -
      nf_cytosol * rl_fm_tpd * (lung_rl_am_cytosol / v_rl_m) +
      rl_am_ifx * (lung_rl_elf / v_rl_f) -
      rl_am_efx * (lung_rl_am_cytosol / v_rl_m) -
      nf_cytosol * rl_ml_tpd * (lung_rl_am_cytosol / v_rl_m) +
      nf_lysosome * rl_ml_tpd * (lung_rl_am_lysosome / v_rl_l)
    d/dt(lung_rl_am_lysosome) <- nf_cytosol * rl_ml_tpd * (lung_rl_am_cytosol / v_rl_m) -
      nf_lysosome * rl_ml_tpd * (lung_rl_am_lysosome / v_rl_l)

    # Left upper lung zone
    d/dt(lung_lu_blood) <- q_lu * (blood / v_blood - lung_lu_blood / v_lu_b) +
      nf_interstitium * lu_bi_tpd * (lung_lu_interstitium / v_lu_i) -
      nf_blood * lu_bi_tpd * (lung_lu_blood / v_lu_b * fu * bpr) +
      lu_bi_ppd * (lung_lu_interstitium / v_lu_i - lung_lu_blood / v_lu_b * fu * bpr)
    d/dt(lung_lu_interstitium) <- nf_blood * lu_bi_tpd * (lung_lu_blood / v_lu_b * fu * bpr) -
      nf_interstitium * lu_bi_tpd * (lung_lu_interstitium / v_lu_i) +
      lu_bi_ppd * (lung_lu_blood / v_lu_b * fu * bpr - lung_lu_interstitium / v_lu_i) -
      nf_interstitium * lu_if_tpd * (lung_lu_interstitium / v_lu_i) +
      nf_elf * lu_if_tpd * (lung_lu_elf / v_lu_f) +
      lu_if_ppd * (lung_lu_elf / v_lu_f - lung_lu_interstitium / v_lu_i) +
      lu_f_efx * (lung_lu_elf / v_lu_f) -
      lu_f_ifx * (lung_lu_interstitium / v_lu_i)
    d/dt(lung_lu_elf) <- nf_interstitium * lu_if_tpd * (lung_lu_interstitium / v_lu_i) -
      nf_elf * lu_if_tpd * (lung_lu_elf / v_lu_f) +
      lu_if_ppd * (lung_lu_interstitium / v_lu_i - lung_lu_elf / v_lu_f) -
      nf_elf * lu_fm_tpd * (lung_lu_elf / v_lu_f) +
      nf_cytosol * lu_fm_tpd * (lung_lu_am_cytosol / v_lu_m) -
      lu_f_efx * (lung_lu_elf / v_lu_f) +
      lu_f_ifx * (lung_lu_interstitium / v_lu_i) -
      lu_am_ifx * (lung_lu_elf / v_lu_f) +
      lu_am_efx * (lung_lu_am_cytosol / v_lu_m)
    d/dt(lung_lu_am_cytosol) <- nf_elf * lu_fm_tpd * (lung_lu_elf / v_lu_f) -
      nf_cytosol * lu_fm_tpd * (lung_lu_am_cytosol / v_lu_m) +
      lu_am_ifx * (lung_lu_elf / v_lu_f) -
      lu_am_efx * (lung_lu_am_cytosol / v_lu_m) -
      nf_cytosol * lu_ml_tpd * (lung_lu_am_cytosol / v_lu_m) +
      nf_lysosome * lu_ml_tpd * (lung_lu_am_lysosome / v_lu_l)
    d/dt(lung_lu_am_lysosome) <- nf_cytosol * lu_ml_tpd * (lung_lu_am_cytosol / v_lu_m) -
      nf_lysosome * lu_ml_tpd * (lung_lu_am_lysosome / v_lu_l)

    # Left middle lung zone
    d/dt(lung_lm_blood) <- q_lm * (blood / v_blood - lung_lm_blood / v_lm_b) +
      nf_interstitium * lm_bi_tpd * (lung_lm_interstitium / v_lm_i) -
      nf_blood * lm_bi_tpd * (lung_lm_blood / v_lm_b * fu * bpr) +
      lm_bi_ppd * (lung_lm_interstitium / v_lm_i - lung_lm_blood / v_lm_b * fu * bpr)
    d/dt(lung_lm_interstitium) <- nf_blood * lm_bi_tpd * (lung_lm_blood / v_lm_b * fu * bpr) -
      nf_interstitium * lm_bi_tpd * (lung_lm_interstitium / v_lm_i) +
      lm_bi_ppd * (lung_lm_blood / v_lm_b * fu * bpr - lung_lm_interstitium / v_lm_i) -
      nf_interstitium * lm_if_tpd * (lung_lm_interstitium / v_lm_i) +
      nf_elf * lm_if_tpd * (lung_lm_elf / v_lm_f) +
      lm_if_ppd * (lung_lm_elf / v_lm_f - lung_lm_interstitium / v_lm_i) +
      lm_f_efx * (lung_lm_elf / v_lm_f) -
      lm_f_ifx * (lung_lm_interstitium / v_lm_i)
    d/dt(lung_lm_elf) <- nf_interstitium * lm_if_tpd * (lung_lm_interstitium / v_lm_i) -
      nf_elf * lm_if_tpd * (lung_lm_elf / v_lm_f) +
      lm_if_ppd * (lung_lm_interstitium / v_lm_i - lung_lm_elf / v_lm_f) -
      nf_elf * lm_fm_tpd * (lung_lm_elf / v_lm_f) +
      nf_cytosol * lm_fm_tpd * (lung_lm_am_cytosol / v_lm_m) -
      lm_f_efx * (lung_lm_elf / v_lm_f) +
      lm_f_ifx * (lung_lm_interstitium / v_lm_i) -
      lm_am_ifx * (lung_lm_elf / v_lm_f) +
      lm_am_efx * (lung_lm_am_cytosol / v_lm_m)
    d/dt(lung_lm_am_cytosol) <- nf_elf * lm_fm_tpd * (lung_lm_elf / v_lm_f) -
      nf_cytosol * lm_fm_tpd * (lung_lm_am_cytosol / v_lm_m) +
      lm_am_ifx * (lung_lm_elf / v_lm_f) -
      lm_am_efx * (lung_lm_am_cytosol / v_lm_m) -
      nf_cytosol * lm_ml_tpd * (lung_lm_am_cytosol / v_lm_m) +
      nf_lysosome * lm_ml_tpd * (lung_lm_am_lysosome / v_lm_l)
    d/dt(lung_lm_am_lysosome) <- nf_cytosol * lm_ml_tpd * (lung_lm_am_cytosol / v_lm_m) -
      nf_lysosome * lm_ml_tpd * (lung_lm_am_lysosome / v_lm_l)

    # Left lower lung zone
    d/dt(lung_ll_blood) <- q_ll * (blood / v_blood - lung_ll_blood / v_ll_b) +
      nf_interstitium * ll_bi_tpd * (lung_ll_interstitium / v_ll_i) -
      nf_blood * ll_bi_tpd * (lung_ll_blood / v_ll_b * fu * bpr) +
      ll_bi_ppd * (lung_ll_interstitium / v_ll_i - lung_ll_blood / v_ll_b * fu * bpr)
    d/dt(lung_ll_interstitium) <- nf_blood * ll_bi_tpd * (lung_ll_blood / v_ll_b * fu * bpr) -
      nf_interstitium * ll_bi_tpd * (lung_ll_interstitium / v_ll_i) +
      ll_bi_ppd * (lung_ll_blood / v_ll_b * fu * bpr - lung_ll_interstitium / v_ll_i) -
      nf_interstitium * ll_if_tpd * (lung_ll_interstitium / v_ll_i) +
      nf_elf * ll_if_tpd * (lung_ll_elf / v_ll_f) +
      ll_if_ppd * (lung_ll_elf / v_ll_f - lung_ll_interstitium / v_ll_i) +
      ll_f_efx * (lung_ll_elf / v_ll_f) -
      ll_f_ifx * (lung_ll_interstitium / v_ll_i)
    d/dt(lung_ll_elf) <- nf_interstitium * ll_if_tpd * (lung_ll_interstitium / v_ll_i) -
      nf_elf * ll_if_tpd * (lung_ll_elf / v_ll_f) +
      ll_if_ppd * (lung_ll_interstitium / v_ll_i - lung_ll_elf / v_ll_f) -
      nf_elf * ll_fm_tpd * (lung_ll_elf / v_ll_f) +
      nf_cytosol * ll_fm_tpd * (lung_ll_am_cytosol / v_ll_m) -
      ll_f_efx * (lung_ll_elf / v_ll_f) +
      ll_f_ifx * (lung_ll_interstitium / v_ll_i) -
      ll_am_ifx * (lung_ll_elf / v_ll_f) +
      ll_am_efx * (lung_ll_am_cytosol / v_ll_m)
    d/dt(lung_ll_am_cytosol) <- nf_elf * ll_fm_tpd * (lung_ll_elf / v_ll_f) -
      nf_cytosol * ll_fm_tpd * (lung_ll_am_cytosol / v_ll_m) +
      ll_am_ifx * (lung_ll_elf / v_ll_f) -
      ll_am_efx * (lung_ll_am_cytosol / v_ll_m) -
      nf_cytosol * ll_ml_tpd * (lung_ll_am_cytosol / v_ll_m) +
      nf_lysosome * ll_ml_tpd * (lung_ll_am_lysosome / v_ll_l)
    d/dt(lung_ll_am_lysosome) <- nf_cytosol * ll_ml_tpd * (lung_ll_am_cytosol / v_ll_m) -
      nf_lysosome * ll_ml_tpd * (lung_ll_am_lysosome / v_ll_l)

    # 8. Observations and derived pulmonary concentrations (mg/L)
    Cblood <- blood / v_blood
    Cc <- Cblood / bpr
    Celf <- (lung_ru_elf + lung_rm_elf + lung_rl_elf +
      lung_lu_elf + lung_lm_elf + lung_ll_elf) /
      (v_ru_f + v_rm_f + v_rl_f + v_lu_f + v_lm_f + v_ll_f)
    Calveolar_macrophage_cytosol <- (lung_ru_am_cytosol + lung_rm_am_cytosol + lung_rl_am_cytosol +
      lung_lu_am_cytosol + lung_lm_am_cytosol + lung_ll_am_cytosol) /
      (v_ru_m + v_rm_m + v_rl_m + v_lu_m + v_lm_m + v_ll_m)
    Calveolar_macrophage_lysosome <- (lung_ru_am_lysosome + lung_rm_am_lysosome + lung_rl_am_lysosome +
      lung_lu_am_lysosome + lung_lm_am_lysosome + lung_ll_am_lysosome) /
      (v_ru_l + v_rm_l + v_rl_l + v_lu_l + v_lm_l + v_ll_l)
    Calveolar_macrophage <- ((lung_ru_am_cytosol + lung_ru_am_lysosome) +
      (lung_rm_am_cytosol + lung_rm_am_lysosome) +
      (lung_rl_am_cytosol + lung_rl_am_lysosome) +
      (lung_lu_am_cytosol + lung_lu_am_lysosome) +
      (lung_lm_am_cytosol + lung_lm_am_lysosome) +
      (lung_ll_am_cytosol + lung_ll_am_lysosome)) /
      ((v_ru_m + v_ru_l) + (v_rm_m + v_rm_l) + (v_rl_m + v_rl_l) +
        (v_lu_m + v_lu_l) + (v_lm_m + v_lm_l) + (v_ll_m + v_ll_l))

    Cc ~ prop(propSd)
  })
}
