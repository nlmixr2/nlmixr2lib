Pei_2026_polymyxinB <- function() {
  description <- paste(
    "Two-compartment literature-informed PK framework for intravenous polymyxin",
    "B in critically ill adults receiving continuous renal replacement therapy",
    "(CRRT) (Pei 2026). Volumes and intercompartmental clearance are the",
    "medians of three published non-CRRT population PK models. Total",
    "clearance is an intrinsic clearance that rises linearly with",
    "Cockcroft-Gault creatinine clearance (residual renal function) plus a",
    "CRRT clearance made of a transmembrane arm (saturation coefficient x",
    "effluent flow) and, for an adsorptive AN69 membrane (OXIRIS), a constant",
    "adsorptive clearance. Not fitted to individual data; parameters and",
    "variability are fixed from the literature."
  )
  reference <- paste(
    "Pei X, et al. A literature-informed pharmacokinetic framework for",
    "polymyxin B dosing during continuous renal replacement therapy:",
    "integrating renal function and extracorporeal clearance. Front Pharmacol.",
    "2026;17:1955923. doi:10.3389/fphar.2026.1955923. Framework parameters",
    "from Table 1 and Table 3; CRRT transmembrane-clearance equations and",
    "the OXIRIS adsorptive clearance from Supplementary Material Section two",
    "and Table S3."
  )
  vignette <- "Pei_2026_polymyxinB"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  compartmentData <- list(
    central = list(analyte = "polymyxin B", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "polymyxin B", units = "mg", specimen = "plasma", verified = TRUE)
  )
  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance by Cockcroft-Gault (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the intrinsic clearance through the empirical linear relation",
        "CLintrinsic = 0.0104 x CrCL + 1.37 L/h (Equation 2, taken from Fang",
        "et al. 2024). The source computes CrCL from serum creatinine with the",
        "Cockcroft-Gault formula in mL/min, without BSA normalization, and uses",
        "it as a surrogate for residual renal function during CRRT. The dosing",
        "simulations used the 10th-90th percentiles of the observed CrCL",
        "distribution: 21.75, 28.03, 47.96, 76.09 and 114.05 mL/min."
      ),
      source_name = "CrCL"
    ),
    RRT_CRRT_ACTIVE = list(
      description = "Continuous renal replacement therapy running (time-varying gate)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CRRT not running; total clearance = intrinsic clearance)",
      notes = paste(
        "Adds the CRRT clearance arm (Equation 1, CLtot = CLintrinsic +",
        "CLCRRT) while the circuit is running. The source's dosing application",
        "takes per-session CRRT start and end times, so the gate may switch",
        "within a subject; the published dosing simulations kept CRRT running",
        "throughout."
      ),
      source_name = "CRRT start / end time"
    ),
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "Total CRRT effluent flow rate (QE = Quf + Qd)",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Post-dilution transmembrane clearance is the saturation (or sieving)",
        "coefficient times the effluent flow: CLTM = SA x QE for CVVHDF,",
        "SC x Quf for CVVH and SA x Qd for CVVHD (Supplementary Equations 4,",
        "5 and 7; Table 1). Supply the flow that the modality's equation",
        "uses (Quf for CVVH, Qd for CVVHD, Quf + Qd for CVVHDF); it is",
        "divided by 1000 inside model() to give L/h. The source prescribes",
        "CRRT intensity as 20, 25, 35 or 50 mL/kg/h, i.e. flow = intensity x",
        "body weight. Pre-dilution needs the extra factor Qp / (Qp + Qpre)",
        "(Supplementary Equations 3 and 6), which this model does not apply."
      ),
      source_name = "QE (Quf + Qd)"
    ),
    FILT_ADSORPTIVE = list(
      description = "Adsorptive hemofilter membrane in use (1 = OXIRIS, AN69ST; 0 = polysulfone, e.g. AV600S)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (polysulfone membrane, AV600S filter; no adsorption)",
      notes = paste(
        "Selects the membrane-specific CRRT parameters, subject-level in the",
        "dosing simulations. 0: polysulfone (PS) AV600S filter, saturation",
        "coefficient 0.19 and no adsorptive clearance (adsorption fraction",
        "assumed 0%). 1: OXIRIS filter (AN69ST), saturation coefficient 0.04",
        "plus a constant adsorptive clearance of 5.18 L/h (adsorption fraction",
        "assumed 100%, measured 98.6%; Table S3). The source also treats plain",
        "AN69 filters (M100, M150) as adsorptive, with study-specific",
        "adsorptive clearances (2.57 L/h for M150 in Wang 2022, 3.49 L/h in",
        "Pi 2023, saturation coefficient 0); reproduce those by setting this",
        "column to 1 and overriding cov_filt_adsorptive_cl_crrt and",
        "cov_filt_adsorptive_sc_crrt."
      ),
      source_name = "Filter type (AV600S / OXIRIS)"
    )
  )
  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 3L,
    age_range = "Prospective cohort median 46.0 years (IQR 40.25-56.50)",
    weight_range = "Prospective cohort median 60.15 kg (IQR 55.02-64.83)",
    sex_female_pct = 40,
    disease_state = paste(
      "Critically ill adults with multidrug-resistant Gram-negative bacterial",
      "infections receiving intravenous polymyxin B, with or without CRRT."
    ),
    dose_range = paste(
      "Loading dose 100-200 mg then 50-150 mg every 12 h, 1-h infusions;",
      "simulated regimens 100/50, 150/75, 200/100 and 200/150 mg."
    ),
    renal_function = "Prospective cohort CrCL median 50.84 mL/min (IQR 42.66-79.57)",
    regions = "China (Third Xiangya Hospital of Central South University) for the prospective cohort",
    crrt = paste(
      "Prospective cohort: post-dilution CVVHDF in all 10 (AV600S polysulfone",
      "filter 8, OXIRIS AN69 filter 2), blood flow 120 (120-180) mL/min,",
      "dialysate 1.0 L/h, ultrafiltration 0.96 (0.93-1.09) L/h, effluent",
      "33.03 (30.50-36.09) mL/kg/h (Table 2)."
    ),
    notes = paste(
      "Not a population fit. Structural volumes and Q are medians of three",
      "non-CRRT popPK models (Wang 2020, Wang 2021, Li 2022; Table S2); the",
      "intrinsic clearance is the Fang 2024 CrCL regression; CRRT clearance",
      "follows the transmembrane equations with membrane-specific saturation",
      "coefficients and an adsorptive clearance measured in 2 OXIRIS",
      "patients. The framework was evaluated against two published datasets",
      "(Wang 2022, n = 53; Pi 2023, n = 30) and a prospective cohort of 10",
      "patients (6 male, 4 female; 62 samples), whose demographics are",
      "summarised here."
    )
  )
  ini({
    # Intrinsic (non-CRRT) clearance, Equation 2 / Table 1 'CLintrinsic (L/h)':
    # CLintrinsic = 0.0104 x CrCL + 1.37 (Fang et al., 2024; 'Fixed; literature-derived')
    lcl <- fixed(log(1.37)); label("Intrinsic clearance at CrCL = 0 mL/min (L/h)") # Equation 2 / Table 1 intercept 1.37
    cov_crcl_cl <- fixed(0.0104); label("Additive slope of intrinsic clearance on CrCL (L/h/(mL/min))") # Equation 2 / Table 1 slope 0.0104

    # Distribution: medians of the three eligible non-CRRT popPK models (Table 1; Table S2)
    lvc <- fixed(log(6.98)); label("Central volume of distribution (L)") # Table 1 'Vc (L)' 6.98, median of 3 studies
    lvp <- fixed(log(11.80)); label("Peripheral volume of distribution (L)") # Table 1 'Vp (L)' 11.80, median of 3 studies
    lq <- fixed(log(10.28)); label("Intercompartmental clearance (L/h)") # Table 1 'Q (L/h)' 10.28, median of 3 studies

    # CRRT clearance, Equation 3: CLCRRT = CLTM + CLads
    sieving <- fixed(0.19); label("Saturation coefficient of the polysulfone (AV600S) membrane (unitless)") # Table 3 'SC/SA', scenario 3, AV600S filter 0.19 +/- 0.05
    cov_filt_adsorptive_sieving <- fixed(0.04); label("Saturation coefficient of the adsorptive AN69 (OXIRIS) membrane, replacing sc_crrt (unitless)") # Table 3 'SC/SA', scenario 3, OXIRIS filter 0.04 +/- 0.03
    cov_filt_adsorptive_cl_crrt <- fixed(5.18); label("Adsorptive clearance of the AN69 (OXIRIS) membrane, added to the CRRT clearance (L/h)") # Table 3 'CLads (L/h)' scenario 3 = 5.18; Table S3 mean 5.18 +/- 0.72

    # Between-subject variability, Table 1 'IIV for CLintrinsic' 40% and
    # 'IIV for CLCRRT' 12% ('Fixed'), as log-normal CV: omega^2 = log(CV^2 + 1)
    etalcl ~ fixed(0.148420) # Table 1 'IIV for CLintrinsic' = 40%
    etalcl_crrt ~ fixed(0.014297) # Table 1 'IIV for CLCRRT' = 12%

    # The source is a simulation framework and reports no residual error model.
    propSd <- fixed(0); label("Proportional residual SD; not reported in the source (fraction)")
  })
  model({
    # Intrinsic clearance (Equation 2) with its 40% IIV
    cl_intrinsic <- (exp(lcl) + cov_crcl_cl * CRCL) * exp(etalcl)

    # Transmembrane clearance, post-dilution: SA x QE (Supplementary Equation 7)
    effluent_lh <- RRT_CRRT_EFFLUENT_FLOW / 1000
    sc <- sieving * (1 - FILT_ADSORPTIVE) + cov_filt_adsorptive_sieving * FILT_ADSORPTIVE
    cl_tm <- sc * effluent_lh
    # Adsorptive clearance (Equation 5), AN69 membrane only
    cl_ads <- cov_filt_adsorptive_cl_crrt * FILT_ADSORPTIVE
    cl_crrt <- RRT_CRRT_ACTIVE * (cl_tm + cl_ads) * exp(etalcl_crrt)

    # Total clearance (Equation 1)
    cl <- cl_intrinsic + cl_crrt
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
