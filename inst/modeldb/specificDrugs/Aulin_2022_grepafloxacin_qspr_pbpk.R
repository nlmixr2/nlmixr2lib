Aulin_2022_grepafloxacin_qspr_pbpk <- function() {
  description <- paste(
    "PBPK (minimal lung PBPK, QSPR-informed perfusion-limited, 21 ODEs).",
    "Grepafloxacin disposition in adult patients across plasma, a residual",
    "peripheral body compartment, and a six-zone lower respiratory tract",
    "(right and left upper, middle and lower zones), each resolved into",
    "pulmonary capillaries, epithelial lining fluid (ELF) and alveolar",
    "macrophages (AMs). Pulmonary distribution is perfusion-limited and",
    "parameterised by elastic-net QSPR-predicted steady-state ELF-to-plasma",
    "(EPR) and AM-to-ELF (MER) concentration ratios. Systemic parameters",
    "(ka, CL, tissue-to-blood partition coefficient and proportional plasma",
    "residual error) were estimated from naively pooled serum data; no",
    "inter-individual variability was estimated.",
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
    "log_epr_qspr",
    "log_mer_qspr",
    "n_macrophage_elf"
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
    lung_ru_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_ru_am = list(analyte = "grepafloxacin", units = "mg", specimen = "bronchoalveolar lavage", verified = TRUE),
    lung_rm_blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_rm_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_rm_am = list(analyte = "grepafloxacin", units = "mg", specimen = "bronchoalveolar lavage", verified = TRUE),
    lung_rl_blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_rl_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_rl_am = list(analyte = "grepafloxacin", units = "mg", specimen = "bronchoalveolar lavage", verified = TRUE),
    lung_lu_blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_lu_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_lu_am = list(analyte = "grepafloxacin", units = "mg", specimen = "bronchoalveolar lavage", verified = TRUE),
    lung_lm_blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_lm_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_lm_am = list(analyte = "grepafloxacin", units = "mg", specimen = "bronchoalveolar lavage", verified = TRUE),
    lung_ll_blood = list(analyte = "grepafloxacin", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_ll_elf = list(analyte = "grepafloxacin", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    lung_ll_am = list(analyte = "grepafloxacin", units = "mg", specimen = "bronchoalveolar lavage", verified = TRUE)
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

    # Drug-specific blood binding and QSPR-predicted lung partition ratios
    bpr <- fixed(1.332); label("Blood-to-plasma concentration ratio (unitless)") # Supplement 2 Execution_Grepafloxacin_QSAR.r: BP = 1.332 (Table S3 rounds to 1.33)
    fu <- fixed(0.5); label("Fraction unbound in plasma (fraction)") # Supplement 1 Table S3 & Supplement 2: fup = 0.5
    log_epr_qspr <- fixed(1.69284726138377); label("QSPR-predicted log ELF-to-plasma partition ratio (unitless)") # Supplement 2 E_FitSummary_ELFP.csv (Results text rounds to 1.69)
    log_mer_qspr <- fixed(1.09315885199944); label("QSPR-predicted log alveolar-macrophage-to-ELF partition ratio (unitless)") # Supplement 2 E_FitSummary_ACELF.csv (Results text rounds to 1.09)

    # Core physiological system parameters (Table 1 and Supplement 2 minimal_PBPK_lung_1CMT_QSAR_fit.R)
    qc <- fixed(389.988); label("Cardiac output (L/h)") # Supplement 2: 108.33 * 60^2 / 1000 = 389.988 L/h (Table 1 rounds to 390 L/h)
    fvol_blood <- fixed(0.0771); label("Blood reservoir volume per kg body weight (L/kg)") # Table 1 & Supplement 2: Dbl = 0.0514 + 0.0257 = 0.0771 L/kg
    fvol_lung <- fixed(0.0076); label("Lung volume per kg body weight (L/kg)") # Table 1 & Supplement 2: Dlung = 0.0076 L/kg
    v_elf_total <- fixed(0.025); label("Total lung epithelial lining fluid volume before LRT scaling (L)") # Table 1 & Supplement 2: V_ELF_tot = 25 mL = 0.025 L
    n_macrophage_elf <- fixed(2e10); label("Alveolar macrophage number concentration in ELF (cells/L)") # Supplement 2: A_M_F = 2 * 10^6 * 10^4 = 2e10 cells/L (Table 1 misprints 1.99e13)

    # Residual error (Table S4)
    propSd <- 0.384; label("Proportional residual error on plasma concentration (fraction)") # Supplement 1 Table S4: Prop. Error = 0.384
  })

  model({
    # 1. Empirical systemic and QSPR partition parameters
    ka <- exp(lka)
    cl <- exp(lcl)
    pc_other <- exp(lpc_other)
    epr <- exp(log_epr_qspr)
    mer <- exp(log_mer_qspr)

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

    v_pbr <- 0.089 * f_lrt
    v_elf <- v_elf_total * f_lrt
    v_macrophage <- 2.42e-12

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

    v_ru_b <- v_pbr * split_vol_ur
    v_ru_f <- v_elf * split_vol_ur
    v_ru_m <- n_macrophage_elf * v_ru_f * v_macrophage

    v_rm_b <- v_pbr * split_vol_mr
    v_rm_f <- v_elf * split_vol_mr
    v_rm_m <- n_macrophage_elf * v_rm_f * v_macrophage

    v_rl_b <- v_pbr * split_vol_lr
    v_rl_f <- v_elf * split_vol_lr
    v_rl_m <- n_macrophage_elf * v_rl_f * v_macrophage

    v_lu_b <- v_pbr * split_vol_ul
    v_lu_f <- v_elf * split_vol_ul
    v_lu_m <- n_macrophage_elf * v_lu_f * v_macrophage

    v_lm_b <- v_pbr * split_vol_ml
    v_lm_f <- v_elf * split_vol_ml
    v_lm_m <- n_macrophage_elf * v_lm_f * v_macrophage

    v_ll_b <- v_pbr * split_vol_ll
    v_ll_f <- v_elf * split_vol_ll
    v_ll_m <- n_macrophage_elf * v_ll_f * v_macrophage

    # 4. ODE system (Eqs. 1-2 and Supplement 2 minimal_PBPK_lung_1CMT_QSAR_fit.R)
    # Note: capillary-to-ELF driving concentration uses (C_cap * fu * bpr)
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
      q_ru * (lung_ru_elf / (v_ru_f * epr) - lung_ru_blood * fu * bpr / v_ru_b)
    d/dt(lung_ru_elf) <- q_ru * (lung_ru_blood * fu * bpr / v_ru_b - lung_ru_elf / (v_ru_f * epr)) +
      q_ru * (lung_ru_am / (v_ru_m * mer) - lung_ru_elf / v_ru_f)
    d/dt(lung_ru_am) <- q_ru * (lung_ru_elf / v_ru_f - lung_ru_am / (v_ru_m * mer))

    # Right middle lung zone
    d/dt(lung_rm_blood) <- q_rm * (blood / v_blood - lung_rm_blood / v_rm_b) +
      q_rm * (lung_rm_elf / (v_rm_f * epr) - lung_rm_blood * fu * bpr / v_rm_b)
    d/dt(lung_rm_elf) <- q_rm * (lung_rm_blood * fu * bpr / v_rm_b - lung_rm_elf / (v_rm_f * epr)) +
      q_rm * (lung_rm_am / (v_rm_m * mer) - lung_rm_elf / v_rm_f)
    d/dt(lung_rm_am) <- q_rm * (lung_rm_elf / v_rm_f - lung_rm_am / (v_rm_m * mer))

    # Right lower lung zone
    d/dt(lung_rl_blood) <- q_rl * (blood / v_blood - lung_rl_blood / v_rl_b) +
      q_rl * (lung_rl_elf / (v_rl_f * epr) - lung_rl_blood * fu * bpr / v_rl_b)
    d/dt(lung_rl_elf) <- q_rl * (lung_rl_blood * fu * bpr / v_rl_b - lung_rl_elf / (v_rl_f * epr)) +
      q_rl * (lung_rl_am / (v_rl_m * mer) - lung_rl_elf / v_rl_f)
    d/dt(lung_rl_am) <- q_rl * (lung_rl_elf / v_rl_f - lung_rl_am / (v_rl_m * mer))

    # Left upper lung zone
    d/dt(lung_lu_blood) <- q_lu * (blood / v_blood - lung_lu_blood / v_lu_b) +
      q_lu * (lung_lu_elf / (v_lu_f * epr) - lung_lu_blood * fu * bpr / v_lu_b)
    d/dt(lung_lu_elf) <- q_lu * (lung_lu_blood * fu * bpr / v_lu_b - lung_lu_elf / (v_lu_f * epr)) +
      q_lu * (lung_lu_am / (v_lu_m * mer) - lung_lu_elf / v_lu_f)
    d/dt(lung_lu_am) <- q_lu * (lung_lu_elf / v_lu_f - lung_lu_am / (v_lu_m * mer))

    # Left middle lung zone
    d/dt(lung_lm_blood) <- q_lm * (blood / v_blood - lung_lm_blood / v_lm_b) +
      q_lm * (lung_lm_elf / (v_lm_f * epr) - lung_lm_blood * fu * bpr / v_lm_b)
    d/dt(lung_lm_elf) <- q_lm * (lung_lm_blood * fu * bpr / v_lm_b - lung_lm_elf / (v_lm_f * epr)) +
      q_lm * (lung_lm_am / (v_lm_m * mer) - lung_lm_elf / v_lm_f)
    d/dt(lung_lm_am) <- q_lm * (lung_lm_elf / v_lm_f - lung_lm_am / (v_lm_m * mer))

    # Left lower lung zone
    d/dt(lung_ll_blood) <- q_ll * (blood / v_blood - lung_ll_blood / v_ll_b) +
      q_ll * (lung_ll_elf / (v_ll_f * epr) - lung_ll_blood * fu * bpr / v_ll_b)
    d/dt(lung_ll_elf) <- q_ll * (lung_ll_blood * fu * bpr / v_ll_b - lung_ll_elf / (v_ll_f * epr)) +
      q_ll * (lung_ll_am / (v_ll_m * mer) - lung_ll_elf / v_ll_f)
    d/dt(lung_ll_am) <- q_ll * (lung_ll_elf / v_ll_f - lung_ll_am / (v_ll_m * mer))

    # 5. Observations and derived pulmonary concentrations (mg/L)
    Cblood <- blood / v_blood
    Cc <- Cblood / bpr
    Celf <- (lung_ru_elf + lung_rm_elf + lung_rl_elf +
      lung_lu_elf + lung_lm_elf + lung_ll_elf) /
      (v_ru_f + v_rm_f + v_rl_f + v_lu_f + v_lm_f + v_ll_f)
    Calveolar_macrophage <- (lung_ru_am + lung_rm_am + lung_rl_am +
      lung_lu_am + lung_lm_am + lung_ll_am) /
      (v_ru_m + v_rm_m + v_rl_m + v_lu_m + v_lm_m + v_ll_m)

    Cc ~ prop(propSd)
  })
}
