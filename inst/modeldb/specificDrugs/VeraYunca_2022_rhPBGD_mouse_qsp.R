VeraYunca_2022_rhPBGD_mouse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Mechanistic PK/PD model of liver-targeted recombinant",
    "human porphobilinogen deaminase-apolipoprotein AI fusion proteins (rhPBGD-ApoAI,",
    "rhApoAI-PBGD, and the catalytic variant rhApoAI-PBGDMS) restoring hepatic PBGD",
    "activity and attenuating phenobarbital-induced urinary heme precursors (ALA, PBG,",
    "and total porphyrins) in acute intermittent porphyria (AIP) mice (Vera-Yunca 2022).",
    "Combines a two-compartment serum PBGD enzymatic-activity model (with parallel",
    "first-order and zero-order subcutaneous absorption and an effect compartment),",
    "a one-compartment phenobarbital PK driver, and a regulated hepatic heme synthesis",
    "and urinary excretion pathway.",
    sep = " "
  )
  reference <- paste(
    "Vera-Yunca D, Cordoba KM, Parra-Guillen ZP, Jerico D, Fontanellas A,",
    "Troconiz IF. Mechanistic modelling of enzyme-restoration effects of new",
    "recombinant liver-targeted proteins in acute intermittent porphyria.",
    "Br J Pharmacol. 2022;179(14):3815-3830. doi:10.1111/bph.15821.",
    "Phenobarbital mouse disposition fixed from Iven H, Feldbusch M.",
    "Naunyn Schmiedebergs Arch Pharmacol. 1983;324(2):153-159.",
    sep = " "
  )
  vignette <- "VeraYunca_2022_rhPBGD_mouse_qsp"
  dosing <- c("depot", "central", "central_phe")
  # Time is in hours. rhPBGD doses are entered in nmol per mouse (e.g.,
  # dose_nmol_per_kg * mouse_weight_kg) into `central` (IV bolus) or split
  # across `depot` + `central` with rate = -2 (SC), so `central / vc` directly
  # reports serum PBGD enzymatic activity in pmol URO / (uL serum * h).
  # Phenobarbital challenge doses are entered in mg/kg into `central_phe`,
  # where `vCc_phe = 0.78 L/kg` directly yields plasma concentration in mg/L.
  paper_specific_parameters <- c(
    "vCc_phe",
    "pow_ala",
    "pow_pbg",
    "pow_tpor",
    "offset_por1_baseline",
    "s_serum_liver",
    "lk_urine_ala",
    "lk_urine_pbg",
    "lk_urine_tpor",
    "lk_heme_pathway_turnover"
  )

  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "pmol URO/uL/h"
  )

  paper_specific_compartments <- c(
    "central_phe",
    "h_ala",
    "h_pbg",
    "h_tpor",
    "h_heme",
    "urine_ala",
    "urine_pbg",
    "urine_tpor"
  )

  compartmentData <- list(
    depot = list(
      analyte = "rhPBGD-ApoAI fusion protein",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "rhPBGD-ApoAI fusion protein",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "rhPBGD-ApoAI fusion protein",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    effect = list(
      analyte = "rhPBGD enzymatic activity (effect compartment)",
      units = "pmol URO/uL/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_phe = list(
      analyte = "phenobarbital",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    h_ala = list(
      analyte = "hepatic 5-aminolevulinic acid (ALA)",
      units = "arbitrary units",
      specimen = "tissue",
      verified = TRUE
    ),
    h_pbg = list(
      analyte = "hepatic porphobilinogen (PBG)",
      units = "arbitrary units",
      specimen = "tissue",
      verified = TRUE
    ),
    h_tpor = list(
      analyte = "hepatic total porphyrinogens (tPOR)",
      units = "arbitrary units",
      specimen = "tissue",
      verified = TRUE
    ),
    h_heme = list(
      analyte = "hepatic heme",
      units = "arbitrary units",
      specimen = "tissue",
      verified = TRUE
    ),
    urine_ala = list(
      analyte = "urinary 5-aminolevulinic acid (ALA)",
      units = "pmol/mg creatinine",
      specimen = "urine",
      verified = TRUE
    ),
    urine_pbg = list(
      analyte = "urinary porphobilinogen (PBG)",
      units = "pmol/mg creatinine",
      specimen = "urine",
      verified = TRUE
    ),
    urine_tpor = list(
      analyte = "urinary total porphyrins (tPOR)",
      units = "pmol/mg creatinine",
      specimen = "urine",
      verified = TRUE
    )
  )

  covariateData <- list(
    FORM_RHPBGD_APOAIPBGD = list(
      description = "Indicator for N-terminal ApoAI fusion protein rhApoAI-PBGD",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (rhPBGD-ApoAI reference when both FORM_RHPBGD_* indicators are 0)",
      notes = paste(
        "Subject-level (time-fixed). Mutually exclusive with FORM_RHPBGD_APOAIPBGDMS.",
        "Reduces serum PBGD elimination rate constant Kel from 5.40e-2 to 4.54e-2 1/h",
        "(Table 1) and increases serum-to-liver activity scaling S_S->L from 1 to 2.32",
        "(Table 2).",
        sep = " "
      ),
      source_name = "rhApoAI-PBGD"
    ),
    FORM_RHPBGD_APOAIPBGDMS = list(
      description = "Indicator for catalytic-variant fusion protein rhApoAI-PBGDMS (I129M/N340S)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (rhPBGD-ApoAI reference when both FORM_RHPBGD_* indicators are 0)",
      notes = paste(
        "Subject-level (time-fixed). Mutually exclusive with FORM_RHPBGD_APOAIPBGD.",
        "Reduces serum PBGD elimination rate constant Kel from 5.40e-2 to 4.26e-2 1/h",
        "(Table 1) and shares the 2.32-fold serum-to-liver activity scaling S_S->L",
        "(Table 2) with rhApoAI-PBGD.",
        sep = " "
      ),
      source_name = "rhApoAI-PBGDMS"
    ),
    ROUTE_IV = list(
      description = "Indicator for intravenous versus subcutaneous rhPBGD administration",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (subcutaneous administration)",
      notes = paste(
        "Per-dose-record indicator (1 = IV bolus into central with f(central) = 1;",
        "0 = SC simultaneous first-order and zero-order absorption requiring two records",
        "at each SC dose time: a bolus into `depot` receiving fdepot * ffo and a",
        "rate = -2 record into `central` receiving fdepot * (1 - ffo) over modelled",
        "duration d1 = 15.0 h). For untreated control mice (no rhPBGD dose), ROUTE_IV",
        "may be set to 1.",
        sep = " "
      ),
      source_name = "route of administration (i.v. vs s.c.)"
    )
  )

  population <- list(
    species = "mouse (AIP T1/T2 C57BL/6; ~30% residual hepatic PBGD activity)",
    n_subjects = 128L,
    n_studies = 4L,
    age_range = "10-20 weeks (PK female mice); 10-16 weeks (PD male mice)",
    weight_typical = "25 g (Methods blood-volume reference; ~25-27 g adult C57BL/6)",
    sex_female_pct = 58.6,
    disease_state = paste(
      "Acute intermittent porphyria (AIP) T1/T2 C57BL/6 mouse strain with 30%",
      "residual endogenous hepatic PBGD activity; recurrent acute porphyric attacks",
      "induced by four daily intraperitoneal phenobarbital doses (75, 80, 85, 90 mg/kg,",
      "with an optional fifth 90 mg/kg dose) starting on days 1, 8, 15, and 29.",
      sep = " "
    ),
    dose_range = paste(
      "PK IV: 60 nmol/kg single dose (n = 44: 27 rhPBGD-ApoAI, 9 rhApoAI-PBGD,",
      "8 rhApoAI-PBGDMS; 434 serum samples). PK SC external validation: 15, 22.5,",
      "30, or 60 nmol/kg single dose of rhPBGD-ApoAI (n = 31; 240 samples).",
      "PD IV: control (n = 22), rhPBGD-ApoAI 300 (n = 8) or 600 (n = 7) nmol/kg,",
      "rhApoAI-PBGD 300 nmol/kg (n = 7), rhApoAI-PBGDMS 300 nmol/kg (n = 6)",
      "(775 ALA, 778 PBG, and 681 tPOR 24-h urine samples). PD SC external",
      "validation: rhApoAI-PBGDMS 300 nmol/kg x2 on days 1 and 2 (n = 3).",
      sep = " "
    ),
    regions = "Spain (Center for Applied Medical Research [CIMA], University of Navarra)",
    notes = paste(
      "Total n_subjects = 44 (PK IV) + 31 (PK SC) + 50 (PD IV/control) + 3 (PD SC)",
      "= 128 AIP mice (Methods and Supplementary Figure S1; note Figure S1 lists",
      "rhApoAI-PBGDMS IV as 600 nmol/kg whereas Methods, Figure 1b, and Figure 4d",
      "state 300 nmol/kg). Female percentage computed as (44 + 31) / 128 = 58.6%",
      "(PK studies used female mice, PD studies used male mice).",
      sep = " "
    )
  )

  ini({
    # ---- PBGD serum enzymatic activity PK (Table 1; IV disposition) ---------
    lkel <- log(5.40e-2)
    label("First-order serum elimination rate constant of rhPBGD-ApoAI (1/h)")
    # Table 1, row 'Kel_PBGD-ApoAI': 5.40e-2 h^-1 (95% CI 5.02e-2 to 5.87e-2);
    # Table 1 prints '(h)' as unit typo, Supplement Table states h^-1.

    cov_form_rhpbgd_apoaipbgd_kel <- log(4.54e-2 / 5.40e-2)
    label("Log-scale effect of rhApoAI-PBGD formulation on Kel (unitless)")
    # Table 1, row 'Kel_ApoAI-PBGD': 4.54e-2 h^-1 (95% CI 3.81e-2 to 5.44e-2) vs
    # 5.40e-2 h^-1 reference (Results reports 16.2% decrease).

    cov_form_rhpbgd_apoaipbgdms_kel <- log(4.26e-2 / 5.40e-2)
    label("Log-scale effect of rhApoAI-PBGDMS formulation on Kel (unitless)")
    # Table 1, row 'Kel_ApoAI-PBGDMS': 4.26e-2 h^-1 (95% CI 3.61e-2 to 5.04e-2) vs
    # 5.40e-2 h^-1 reference (Results reports 20.8% decrease).

    lvc <- log(2.97e-4)
    label("Apparent central volume scaling rhPBGD dose to serum activity (nmol*uL*h/pmol)")
    # Table 1, row 'V1': 2.97e-4 nmol PBGD * uL serum * h * pmol URO^-1
    # (95% CI 2.59e-4 to 3.48e-4).

    lk12 <- log(3.68e-3)
    label("Central-to-peripheral distribution rate constant (1/h)")
    # Table 1, row 'K12': 3.68e-3 h^-1 (95% CI 2.01e-3 to 1.06e-2).

    lk21 <- log(3.52e-2)
    label("Peripheral-to-central distribution rate constant (1/h)")
    # Table 1, row 'K21': 3.52e-2 h^-1 (95% CI 2.07e-2 to 6.51e-2).

    # ---- PBGD subcutaneous absorption (Table 1; external validation) --------
    lka <- log(1.66e-2)
    label("First-order subcutaneous absorption rate constant (1/h)")
    # Table 1, row 'Ka': 1.66e-2 h^-1 (95% CI 1.05e-2 to 2.35e-2).

    ld1 <- log(15.0)
    label("Duration of zero-order subcutaneous absorption input (h)")
    # Table 1, row 'D': 15.0 h (95% CI 13.6-16.3).

    lf_first_order <- log(0.33)
    label("Fraction of bioavailable subcutaneous dose absorbed first-order (fraction)")
    # Table 1, row 'F1st order': 0.33 (95% CI 0.28-0.42); Results text reports 33.4%.

    lfdepot <- log(0.94)
    label("Total subcutaneous bioavailability (fraction)")
    # Table 1, row 'Fsubc': 0.94 (95% CI 0.88-0.99); Results text reports 93.5%.

    # ---- PBGD effect compartment (Table 2; Equation 14) ---------------------
    lke0 <- log(2.78e-3)
    label("Effect-compartment equilibration rate constant for serum PBGD activity (1/h)")
    # Table 2, row 'Ke0': 2.78e-3 h^-1 (95% CI 2.25e-3 to 3.42e-3).

    # ---- Phenobarbital 1-compartment disposition (Methods; Figure S2) -------
    cl_phe <- fixed(7.4e-2)
    label("Phenobarbital total clearance from Iven and Feldbusch 1983 (L/h/kg)")
    # Methods 'Model for acute porphyric attacks': CL_Phe = 7.4e-2 L * h^-1 * kg^-1.

    vCc_phe <- fixed(0.78)
    label("Phenobarbital apparent volume of distribution from Iven and Feldbusch 1983 (L/kg)")
    # Methods 'Model for acute porphyric attacks': V_Phe = 0.78 L * kg^-1.

    # ---- Unperturbed hepatic heme pathway (Table 2; Equations 1-7) ----------
    lk_heme_pathway_turnover <- log(0.47)
    label("Hepatic heme-pathway turnover rate constant Kenz (1/h)")
    # Table 2, row 'Kenz': 0.47 h^-1 (95% CI 0.37-0.59).

    pow_feedback_heme <- 8.08e-2
    label("Exponent modulating hepatic heme negative feedback on ALA synthesis (unitless)")
    # Table 2, row 'gamma_Heme': 8.08e-2 (95% CI 2.42e-2 to 0.16).

    pow_feedback_pbgd <- 0.73
    label("Exponent modulating hepatic PBG feedback on ALA-to-PBG transit (unitless)")
    # Table 2, row 'gamma_PBGD': 0.73 (95% CI 0.64-0.85).

    lvmax <- fixed(log(1.5))
    label("Maximum rate of hepatic PBG conversion in arbitrary units per hour; local sensitivity value (1/h)")
    # Table 2, row 'Vmax': 1.5 arbitrary units * h^-1 (no CI; Results: poorly
    # identified, selected via local sensitivity analysis).

    # ---- Urinary excretion of heme precursors (Table 2; Equation 8) ---------
    lk_urine_ala <- log(12200)
    label("Urinary excretion rate constant for ALA (1/h)")
    # Table 2, row 'Ku,ALA': 12200 h^-1 (95% CI 10845-13655).

    lk_urine_pbg <- log(1190)
    label("Urinary excretion rate constant for PBG (1/h)")
    # Table 2, row 'Ku,PBG': 1190 h^-1 (95% CI 815-1554).

    lk_urine_tpor <- log(0.23)
    label("Urinary excretion rate constant for total porphyrins (1/h)")
    # Table 2, row 'Ku,tPOR': 0.23 h^-1 (95% CI 0.20-0.26).

    pow_ala <- 1.11
    label("Power exponent linking systemic ALA to urinary ALA excretion (unitless)")
    # Table 2, row 'gamma_ALA': 1.11 (95% CI 1.02-1.23).

    pow_pbg <- 2.08
    label("Power exponent linking systemic PBG to urinary PBG excretion (unitless)")
    # Table 2, row 'gamma_PBG': 2.08 (95% CI 1.91-2.30).

    pow_tpor <- 1.45
    label("Power exponent linking systemic POR1 to urinary tPOR excretion (unitless)")
    # Table 2, row 'gamma_tPOR': 1.45 (95% CI 1.25-1.70).

    # ---- Phenobarbital-induced acute attacks (Table 2; Equations 9-10) ------
    slope_phe_ala <- 2.99e-2
    label("Slope of phenobarbital stimulation of hepatic ALA synthesis (L/mg)")
    # Table 2, row 'theta_Phe,ALA': 2.99e-2 L * mg^-1 (95% CI 1.91e-2 to 4.03e-2).

    slope_phe_heme <- 7.23e-2
    label("Slope of phenobarbital stimulation of hepatic heme degradation (L/mg)")
    # Table 2, row 'theta_Phe,Heme': 7.23e-2 L * mg^-1 (95% CI 1.00e-2 to 4.19e-1).

    # ---- Exogenous PBGD effects (Table 2; Equations 11-13; Figure S2) -------
    slope_conversion_pbgd_serum <- 1.38e-4
    label("Efficiency of exogenous PBGD conversion of PBG to POR1 in serum (uL*h/pmol)")
    # Table 2, row 'theta_PBGD,S': 1.38e-4 uL serum * h * pmol URO^-1
    # (95% CI 5.70e-5 to 2.38e-4).

    slope_conversion_pbgd_liver <- 1.03e-4
    label("Efficiency of exogenous PBGD conversion of PBG to tPOR in liver (uL*h/pmol)")
    # Table 2, row 'theta_PBGD,L': 1.03e-4 uL serum * h * pmol URO^-1
    # (95% CI 4.24e-5 to 1.63e-4).

    offset_por1_baseline <- fixed(0.10)
    label("Offset yielding baseline POR1 fraction of 0.909 without exogenous PBGD (unitless)")
    # Table 2, row 'theta_POR1,0': 0.10 (no CI; Methods: parameter held constant
    # so FPOR1 = 1 / (1 + 0.10) = 0.909 at baseline).

    s_serum_liver <- 2.32
    label("Serum-to-liver PBGD activity scaling factor for rhApoAI-PBGD and rhApoAI-PBGDMS (unitless)")
    # Table 2, row 'S_S->L, ApoAI-PBGD and ApoAI-PBGDMS': 2.32 (95% CI 1.75-3.06);
    # rhPBGD-ApoAI reference scaling is 1.

    # ---- Inter-animal variability (Table 1; exponential IAV) ----------------
    # Table 1 footnote: IAV CV% = 100 * sqrt(exp(omega^2) - 1), so
    # omega^2 = log((CV/100)^2 + 1). Results 'Full heme precursors/PBGD effects
    # model' states that IAV on all PD parameters was non-significant.
    etalkel ~ 0.01014933  # Table 1, row 'Kel': IAV = 10.1% CV; omega^2 = log(0.101^2 + 1)
    etalvc ~ 0.14979871   # Table 1, row 'V1': IAV = 40.2% CV; omega^2 = log(0.402^2 + 1)
    etalk21 ~ 0.31897631  # Table 1, row 'K21': IAV = 61.3% CV; omega^2 = log(0.613^2 + 1)
    etalka ~ 0.22394538   # Table 1, row 'Ka': IAV = 50.1% CV; omega^2 = log(0.501^2 + 1)
    etalf_first_order ~ 0.31013577  # Table 1, row 'F1st order': IAV = 60.3% CV; omega^2 = log(0.603^2 + 1)

    # ---- Residual error (Tables 1-2; additive on log-transformed DV) --------
    expSd <- 0.329
    label("Log-scale residual SD for serum PBGD enzymatic activity (unitless)")
    # Table 1, row 'Error model (%)': 32.9% (95% CI 27-38%); Methods: additive
    # error on log-transformed observations.

    expSd_urine_ala <- 0.748
    label("Log-scale residual SD for 24 h urinary ALA amount (ln pmol/mg)")
    # Table 2, row 'ALA error model': 0.748 log(pmol/mg creatinine) (95% CI 0.708-0.792).

    expSd_urine_pbg <- 0.751
    label("Log-scale residual SD for 24 h urinary PBG amount (ln pmol/mg)")
    # Table 2, row 'PBG error model': 0.751 log(pmol/mg creatinine) (95% CI 0.713-0.792).

    expSd_urine_tpor <- 0.799
    label("Log-scale residual SD for 24 h urinary tPOR amount (ln pmol/mg)")
    # Table 2, row 'tPOR error model': 0.799 log(pmol/mg creatinine) (95% CI 0.751-0.854).
  })

  model({
    # ---- 1. Derived formulation terms ---------------------------------------
    form_kel_eff <- cov_form_rhpbgd_apoaipbgd_kel * FORM_RHPBGD_APOAIPBGD +
      cov_form_rhpbgd_apoaipbgdms_kel * FORM_RHPBGD_APOAIPBGDMS
    is_n_term_apoai <- FORM_RHPBGD_APOAIPBGD + FORM_RHPBGD_APOAIPBGDMS
    s_sl <- 1 + (s_serum_liver - 1) * is_n_term_apoai

    # ---- 2. Individual PK and PD parameters ---------------------------------
    kel <- exp(lkel + form_kel_eff + etalkel)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21 + etalk21)
    ka <- exp(lka + etalka)
    d1 <- exp(ld1)
    fdepot <- exp(lfdepot)
    # Clamp upper tail of exponential IAV at 1 so zero-order fraction (1 - ffo)
    # stays non-negative (~2.3% of random draws exceed 1 without clamping).
    f_first_order <- min(exp(lf_first_order + etalf_first_order), 1)
    ke0 <- exp(lke0)

    k_heme_pathway_turnover <- exp(lk_heme_pathway_turnover)
    vmax <- exp(lvmax)
    km <- vmax / k_heme_pathway_turnover
    k_urine_ala <- exp(lk_urine_ala)
    k_urine_pbg <- exp(lk_urine_pbg)
    k_urine_tpor <- exp(lk_urine_tpor)

    # ---- 3. Baseline initial conditions (Figure S2) -------------------------
    h_ala_0 <- 1
    h_pbg_0 <- (k_heme_pathway_turnover * km) / (vmax - k_heme_pathway_turnover)
    h_tpor_0 <- 1
    h_heme_0 <- 1 - 1 / (1 + offset_por1_baseline)

    h_ala(0) <- h_ala_0
    h_pbg(0) <- h_pbg_0
    h_tpor(0) <- h_tpor_0
    h_heme(0) <- h_heme_0

    # ---- 4. PBGD serum activity & effect-compartment ODEs (Figure S2) -------
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(effect) <- ke0 * (Cc - effect)

    # Dose partitioning: IV is a plain bolus into `central` with ROUTE_IV = 1
    # (f(central) = 1, dur ignored). SC uses two simultaneous records at each
    # dose time with ROUTE_IV = 0: bolus into `depot` (first-order fraction)
    # and rate = -2 into `central` (zero-order fraction over duration d1).
    f(depot) <- fdepot * f_first_order
    f(central) <- ROUTE_IV + (1 - ROUTE_IV) * fdepot * (1 - f_first_order)
    dur(central) <- d1

    # ---- 5. Phenobarbital 1-compartment PK (Figure S2) ----------------------
    Cc_phe <- central_phe / vCc_phe
    d/dt(central_phe) <- -(cl_phe / vCc_phe) * central_phe

    # ---- 6. Hepatic PBGD effects and heme precursors ODEs (Figure S2) -------
    e_pbgd_l <- 1 + slope_conversion_pbgd_liver * s_sl * (Cc + effect)
    f_por1 <- 1 / (e_pbgd_l + offset_por1_baseline)

    fdbk_heme <- (h_heme_0 / h_heme)^pow_feedback_heme
    fdbk_pbg <- (h_pbg_0 / h_pbg)^pow_feedback_pbgd
    mm_pbgd <- vmax / (km + h_pbg)

    d/dt(h_ala) <- k_heme_pathway_turnover * fdbk_heme * (1 + slope_phe_ala * Cc_phe) -
      k_heme_pathway_turnover * fdbk_pbg * h_ala
    d/dt(h_pbg) <- k_heme_pathway_turnover * fdbk_pbg * h_ala -
      mm_pbgd * e_pbgd_l * h_pbg
    d/dt(h_tpor) <- mm_pbgd * e_pbgd_l * h_pbg - k_heme_pathway_turnover * h_tpor
    d/dt(h_heme) <- k_heme_pathway_turnover * h_tpor * (1 - f_por1) -
      k_heme_pathway_turnover * (1 + slope_phe_heme * Cc_phe) * h_heme

    # ---- 7. Blood heme precursors & urinary excretion (Figure S2) -----------
    b_ala <- h_ala
    b_pbg <- h_pbg
    b_por1 <- slope_conversion_pbgd_serum * Cc * b_pbg + h_tpor * f_por1

    d/dt(urine_ala) <- k_urine_ala * (b_ala^pow_ala)
    d/dt(urine_pbg) <- k_urine_pbg * (b_pbg^pow_pbg)
    d/dt(urine_tpor) <- k_urine_tpor * (b_por1^pow_tpor)

    # ---- 8. Observations and log-normal residual error ----------------------
    Cc ~ lnorm(expSd)
    urine_ala ~ lnorm(expSd_urine_ala)
    urine_pbg ~ lnorm(expSd_urine_pbg)
    urine_tpor ~ lnorm(expSd_urine_tpor)
  })
}
