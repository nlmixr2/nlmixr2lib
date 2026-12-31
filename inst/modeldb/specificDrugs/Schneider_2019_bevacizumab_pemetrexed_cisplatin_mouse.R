Schneider_2019_bevacizumab_pemetrexed_cisplatin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, female Swiss nude bearing ectopic H460 human NSCLC",
    "xenografts). QSP (semi-mechanistic tumor growth inhibition). Joint",
    "three-drug PK-PD model of sequential bevacizumab and",
    "pemetrexed/cisplatin scheduling (Schneider 2019). Fixed literature",
    "one-compartment intraperitoneal PK models without IIV for bevacizumab,",
    "cisplatin and pemetrexed drive a Gompertz proliferating-tumor pool",
    "coupled to a three-compartment irreversible cell-death transit chain.",
    "Pemetrexed and cisplatin act through their summed plasma concentration",
    "with log-kill potency gamma; bevacizumab amplifies cytotoxic efficacy",
    "via transient vascular normalization (1 + delta * C_bev(t - tau)),",
    "implemented as an absorption lag time tau = 10 * tau_bound on the",
    "bevacizumab depot. Total fluorescent tumor volume (RFU) is observed",
    "with log-normal (exponential) residual error."
  )
  reference <- paste(
    "Schneider BK, Boyer A, Ciccolini J, Barlesi F, Wang K, Benzekry S,",
    "Mochel JP. Optimal Scheduling of Bevacizumab and Pemetrexed/Cisplatin",
    "Dosing in Non-Small Cell Lung Cancer. CPT Pharmacometrics Syst",
    "Pharmacol. 2019;8(8):577-586. doi:10.1002/psp4.12415.",
    "Structural equations and mouse PK rate constants from the deposited",
    "Monolix Mlxtran model (Supporting Information, Supplement 3:",
    "models/final_model.txt, Mlx/manuscript-12-9-18.mlxtran); final SAEM",
    "pharmacodynamic estimates from Mlx/manuscript-12-9-18/populationParameters.txt",
    "and Table 1; fixed mouse PK parameters also summarized in Table S3.",
    sep = " "
  )
  vignette <- "Schneider_2019_bevacizumab_pemetrexed_cisplatin"

  dosing <- c(
    "depot_bevacizumab",
    "depot_cisplatin",
    "depot_pemetrexed"
  )

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "RFU (the observed variable tumor_vol is total fluorescent tumor volume in relative fluorescence units; drug concentrations Cc_<drug> are in mg/mL)"
  )

  covariateData <- list()

  compartmentData <- list(
    depot_bevacizumab = list(
      analyte = "bevacizumab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_bevacizumab = list(
      analyte = "bevacizumab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    depot_cisplatin = list(
      analyte = "cisplatin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_cisplatin = list(
      analyte = "cisplatin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    depot_pemetrexed = list(
      analyte = "pemetrexed",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_pemetrexed = list(
      analyte = "pemetrexed",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    cycling_cells = list(
      analyte = "proliferating (unperturbed) tumor cells",
      units = "RFU",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "cytotoxic-damaged tumor cells (transit compartment 1)",
      units = "RFU",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "cytotoxic-damaged tumor cells (transit compartment 2)",
      units = "RFU",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "cytotoxic-damaged tumor cells (transit compartment 3)",
      units = "RFU",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female Swiss nude bearing ectopic H460 human NSCLC xenografts)",
    n_subjects = 77L,
    n_studies = 1L,
    age_range = "6 weeks at tumor inoculation",
    weight_range = "20 g (nominal mouse body weight used to convert mg/kg doses to mg in the dataset)",
    sex_female_pct = 100,
    disease_state = "ectopic subcutaneous H460 Luc+ tdTomato+ human non-small cell lung cancer xenograft (ca. 120,000 cells injected into the left flank on day 0)",
    dose_range = "bevacizumab 20 mg/kg (0.4 mg) IP, pemetrexed 100 mg/kg (2.0 mg) IP, cisplatin 3 mg/kg (0.06 mg) IP; three cycles spaced 14 days apart with 0-, 3-, or 8-day bevacizumab lead time",
    regions = "preclinical (SMARTc Unit, Aix Marseille University, Marseille, France; ethics registration 2015110616255292)",
    notes = paste(
      "Fluorescence tumor-growth dataset originally collected in Imbs et al.",
      "(2018) and modeled in Schneider et al. (2019). Methods states 90 mice",
      "were injected and Table S1 lists 76 mice across five arms (15 control,",
      "15 PEM/CIS, 16 concomitant, 15 3-day gap, 15 8-day gap); the deposited",
      "Monolix dataset (manuscript.csv) contains 77 mice (16 in the 3-day gap",
      "arm) with 929 fluorescence observations from day 13 to day 67. Mouse",
      "PK parameters were fixed to literature typical values with zero IIV",
      "(Table S3; final_model.txt)."
    )
  )

  paper_specific_parameters <- c("logitf_tlag_vascular_normalization")

  ini({
    # ---- Mouse pharmacokinetics: fixed literature 1-cmt IP models without IIV
    # Deposited code (models/final_model.txt) uses elimination(cmt, k = k_...)
    # (first-order elimination rate constants in 1/day); Table S3 prints the
    # same numeric values rounded to 2 decimals under the mislabeled row CL (ml/day).
    lka_bevacizumab <- fixed(log(2.6875))
    label("Bevacizumab IP absorption rate constant ka (1/day)") # Supplement 3 models/final_model.txt ka_b = 2.6875; Table S3 ka = 2.69 /day
    lkel_bevacizumab <- fixed(log(0.1143))
    label("Bevacizumab elimination rate constant kel (1/day)") # Supplement 3 models/final_model.txt k_b = 0.1143; Table S3 prints 0.11
    lvc_bevacizumab <- fixed(log(2.38))
    label("Bevacizumab central volume of distribution Vd (mL)") # Supplement 3 models/final_model.txt Vd_b = 2.3800; Table S3 V = 2.38 mL

    lka_cisplatin <- fixed(log(66.5421))
    label("Cisplatin IP absorption rate constant ka (1/day)") # Supplement 3 models/final_model.txt ka_cis = 66.5421; Table S3 ka = 66.54 /day
    lkel_cisplatin <- fixed(log(0.2868))
    label("Cisplatin elimination rate constant kel (1/day)") # Supplement 3 models/final_model.txt k_cis = 0.2868; Table S3 prints 0.29
    lvc_cisplatin <- fixed(log(65.1131))
    label("Cisplatin central volume of distribution Vd (mL)") # Supplement 3 models/final_model.txt Vd_cis = 65.1131; Table S3 V = 65.11 mL

    lka_pemetrexed <- fixed(log(28.6))
    label("Pemetrexed IP absorption rate constant ka (1/day)") # Supplement 3 models/final_model.txt ka_pem = 28.6; Table S3 ka = 28.60 /day
    lkel_pemetrexed <- fixed(log(2.1328))
    label("Pemetrexed elimination rate constant kel (1/day)") # Supplement 3 models/final_model.txt k_pem = 2.1328; Table S3 prints 2.13
    lvc_pemetrexed <- fixed(log(102.7673))
    label("Pemetrexed central volume of distribution Vd (mL)") # Supplement 3 models/final_model.txt Vd_pem = 102.7673; Table S3 V = 102.77 mL

    # ---- Pharmacodynamics: final SAEM estimates (Supplement 3
    # Mlx/manuscript-12-9-18/populationParameters.txt and Table 1)
    lkgrow_gompertz <- log(0.766004)
    label("Gompertz tumor proliferation rate alpha (1/day)") # populationParameters.txt alpha_pop = 0.766004 (RSE 1.06%); Table 1 rounds to 0.77 /day
    lkdecay_growth <- log(0.0431692)
    label("Gompertz tumor growth deceleration rate beta (1/day)") # populationParameters.txt beta_pop = 0.0431692 (RSE 1.16%); Table 1 rounds to 0.04 /day
    lkkill <- log(35.7382)
    label("Combined pemetrexed/cisplatin log-kill potency gamma (mL/(mg*day))") # populationParameters.txt gamma_pop = 35.7382 (RSE 17.79%); Table 1: 35.74
    lslope_vascular_normalization_bevacizumab <- log(3.72586)
    label("Bevacizumab vascular-normalization synergy coefficient delta (mL/mg)") # populationParameters.txt delta_pop = 3.72586 (RSE 24.70%); Table 1: 3.73
    logitf_tlag_vascular_normalization <- logit(0.119256)
    label("Scaled vascular-normalization delay fraction tau_bound = tau / 10 (fraction)") # populationParameters.txt tau_bound_pop = 0.119256 (RSE 1.46%); tau = 1.193 days (Table 1: 1.19 days)
    lrbase_tumor <- log(1.21186)
    label("Initial fluorescent tumor volume at day 0 V0; relative fluorescence units (unitless)") # populationParameters.txt V0_pop = 1.21186 (SE 0.273, RSE 22.55%); Table 1 prints exp(1.212) = 3.4 RFU
    ldamage_transit <- fixed(log(0.3))
    label("Damaged-cell transit rate constant k (1/day)") # Table 1 k = 0.30 /day; manuscript-12-9-18.mlxtran k1_pop = k2_pop = k3_pop = 0.3 FIXED
    vcell <- fixed(0.0005064)
    label("Fluorescence proportionality constant per single cancer cell Vc; relative fluorescence units per cell (1/cell)") # Results p. 579 and final_model.txt Vc = 0.0005064 RFU (externally estimated)

    # ---- Inter-individual variability (variance = omega^2 from Monolix SDs)
    # No random-effect correlations were retained (Figure S2).
    etalkgrow_gompertz ~ 0.0364811^2 # populationParameters.txt omega_alpha = 0.0364811 (Table 1 IIV = 0.037)
    etalkdecay_growth ~ 0.0144838^2 # populationParameters.txt omega_beta = 0.0144838 (Table 1 IIV = 0.015)
    etalkkill ~ 0.457452^2 # populationParameters.txt omega_gamma = 0.457452 (Table 1 IIV = 0.46)
    etalslope_vascular_normalization_bevacizumab ~ 0.354175^2 # populationParameters.txt omega_delta = 0.354175 (Table 1 IIV = 0.35)
    etalogitf_tlag_vascular_normalization ~ 0.0172957^2 # populationParameters.txt omega_tau_bound = 0.0172957 on logit scale (Table 1 prints 10x scaled 0.17)
    etalrbase_tumor ~ 1.73334^2 # populationParameters.txt omega_V0 = 1.73334 (Table 1 IIV = 1.73)

    # ---- Residual error: constant SD on ln(tumor_vol) scale (Eq. 1; Monolix constant(a))
    expSd_tumor_vol <- 0.427256
    label("Log-normal residual error SD on tumor volume a (unitless)") # populationParameters.txt a = 0.427256 (RSE 2.55%); Table 1: 0.43
  })

  model({
    # 1. Fixed mouse PK parameters
    ka_bevacizumab <- exp(lka_bevacizumab)
    kel_bevacizumab <- exp(lkel_bevacizumab)
    vc_bevacizumab <- exp(lvc_bevacizumab)

    ka_cisplatin <- exp(lka_cisplatin)
    kel_cisplatin <- exp(lkel_cisplatin)
    vc_cisplatin <- exp(lvc_cisplatin)

    ka_pemetrexed <- exp(lka_pemetrexed)
    kel_pemetrexed <- exp(lkel_pemetrexed)
    vc_pemetrexed <- exp(lvc_pemetrexed)

    # 2. Individual PD parameters (Eq. 4; manuscript-12-9-18.mlxtran)
    kgrow_gompertz <- exp(lkgrow_gompertz + etalkgrow_gompertz)
    kdecay_growth <- exp(lkdecay_growth + etalkdecay_growth)
    kkill <- exp(lkkill + etalkkill)
    slope_vascular_normalization_bevacizumab <- exp(lslope_vascular_normalization_bevacizumab + etalslope_vascular_normalization_bevacizumab)
    tau <- 10 * expit(logitf_tlag_vascular_normalization + etalogitf_tlag_vascular_normalization)
    rbase_tumor <- exp(lrbase_tumor + etalrbase_tumor)
    damage_transit <- exp(ldamage_transit)

    # 3. Mouse PK ODEs (1-cmt IP absorption, first-order elimination)
    d/dt(depot_bevacizumab) <- -ka_bevacizumab * depot_bevacizumab
    d/dt(central_bevacizumab) <- ka_bevacizumab * depot_bevacizumab - kel_bevacizumab * central_bevacizumab

    d/dt(depot_cisplatin) <- -ka_cisplatin * depot_cisplatin
    d/dt(central_cisplatin) <- ka_cisplatin * depot_cisplatin - kel_cisplatin * central_cisplatin

    d/dt(depot_pemetrexed) <- -ka_pemetrexed * depot_pemetrexed
    d/dt(central_pemetrexed) <- ka_pemetrexed * depot_pemetrexed - kel_pemetrexed * central_pemetrexed

    # Plasma concentrations in mg/mL (amount in mg / volume in mL)
    Cc_bevacizumab <- central_bevacizumab / vc_bevacizumab
    Cc_cisplatin <- central_cisplatin / vc_cisplatin
    Cc_pemetrexed <- central_pemetrexed / vc_pemetrexed

    # 4. Tumor growth inhibition ODEs (Eq. 3; models/final_model.txt)
    # Vascular quality Q(t) = 1 + delta * Cc_bevacizumab (already lagged by tau
    # via alag(depot_bevacizumab)); combined cytotoxic concentration C = C_cis + C_pem.
    Cc_cyto <- Cc_cisplatin + Cc_pemetrexed
    vascular_quality <- 1 + slope_vascular_normalization_bevacizumab * Cc_bevacizumab
    kill_rate <- kkill * vascular_quality * Cc_cyto

    d/dt(cycling_cells) <- (kgrow_gompertz - kdecay_growth * log(cycling_cells / vcell)) * cycling_cells - kill_rate * cycling_cells
    d/dt(damaged_cells1) <- kill_rate * cycling_cells - damage_transit * damaged_cells1
    d/dt(damaged_cells2) <- damage_transit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damage_transit * (damaged_cells2 - damaged_cells3)

    cycling_cells(0) <- rbase_tumor

    # 5. Vascular-normalization delay implemented as absorption lag on bevacizumab
    alag(depot_bevacizumab) <- tau

    # 6. Total tumor fluorescence (RFU) and log-normal residual error (Eq. 1 & 4)
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3
    tumor_vol ~ lnorm(expSd_tumor_vol)
  })
}
