Schneider_2019_bevacizumab_pemetrexed_cisplatin_human <- function() {
  description <- paste(
    "QSP (semi-mechanistic tumor growth inhibition). Human-scaled",
    "translational PK-PD model for sequential scheduling of bevacizumab,",
    "pemetrexed and cisplatin in non-small cell lung cancer (Schneider 2019,",
    "Simulation Set 4, Table 2 and Figure 5). Literature two-compartment",
    "intravenous PK models without IIV for bevacizumab (Lu 2008), cisplatin",
    "(Urien 2005) and pemetrexed (Latz 2006) drive a clinical NSCLC Gompertz",
    "proliferating-tumor pool (Bilous 2018) coupled to a three-compartment",
    "irreversible cell-death transit chain whose cytotoxic potency gamma,",
    "bevacizumab vascular-normalization synergy delta, delay tau and transit",
    "rate k are carried unchanged from the H460 xenograft mouse fit.",
    "Deterministic typical-patient simulation model with no IIV."
  )
  reference <- paste(
    "Schneider BK, Boyer A, Ciccolini J, Barlesi F, Wang K, Benzekry S,",
    "Mochel JP. Optimal Scheduling of Bevacizumab and Pemetrexed/Cisplatin",
    "Dosing in Non-Small Cell Lung Cancer. CPT Pharmacometrics Syst",
    "Pharmacol. 2019;8(8):577-586. doi:10.1002/psp4.12415.",
    "Structural equations and parameter values from Table 2 and the",
    "deposited human simulation code (Supporting Information, Supplement 3:",
    "gompertz human simulation/alt-model.txt and param.R). Human PK fixed",
    "from Lu et al. (2008, doi:10.1007/s00280-007-0664-8, bevacizumab),",
    "Latz et al. (2006, doi:10.1007/s00280-005-0036-1, pemetrexed), and",
    "Urien et al. (2005, doi:10.1007/s00280-004-0852-8, cisplatin); human",
    "NSCLC Gompertz growth rates from Bilous et al. (2018,",
    "doi:10.1101/448282); drug-effect PD carried from",
    "Schneider_2019_bevacizumab_pemetrexed_cisplatin_mouse.",
    sep = " "
  )
  vignette <- "Schneider_2019_bevacizumab_pemetrexed_cisplatin"

  dosing <- c(
    "central_bevacizumab",
    "central_cisplatin",
    "central_pemetrexed"
  )

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "cm^3 (the observed variable tumor_vol is total tumor volume in cm^3; drug concentrations Cc_<drug> are in mg/mL)"
  )

  covariateData <- list()

  compartmentData <- list(
    central_bevacizumab = list(
      analyte = "bevacizumab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_bevacizumab = list(
      analyte = "bevacizumab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_cisplatin = list(
      analyte = "cisplatin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_cisplatin = list(
      analyte = "cisplatin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_pemetrexed = list(
      analyte = "pemetrexed",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_pemetrexed = list(
      analyte = "pemetrexed",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    cycling_cells = list(
      analyte = "proliferating (unperturbed) tumor cells",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "cytotoxic-damaged tumor cells (transit compartment 1)",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "cytotoxic-damaged tumor cells (transit compartment 2)",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "cytotoxic-damaged tumor cells (transit compartment 3)",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "advanced nonsquamous non-small cell lung cancer (typical-patient translational simulation)",
    dose_range = "bevacizumab 7.5 mg/kg IV (1 h infusion), pemetrexed 500 mg/m^2 IV (10 min infusion), cisplatin 75 mg/m^2 IV (2 h infusion) on days 17, 38 and 59 (21-day cycles, adapted from AVAPERL induction phase; Table S2)",
    regions = "translational simulation based on published clinical PK and NSCLC growth literature",
    notes = paste(
      "Typical-patient human scaling model (Simulation Set 4; no human",
      "subject-level tumor data were fitted). Two-compartment human PK",
      "typical values are taken from Lu 2008 (bevacizumab, geometric mean of",
      "female and male CL and V1), Latz 2006 (pemetrexed) and Urien 2005",
      "(total platinum cisplatin). Human NSCLC Gompertz growth parameters",
      "alpha and beta come from Bilous 2018 (clinical doubling times of",
      "Friberg & Mattson 1997). Drug-effect parameters gamma, delta, tau and",
      "k are reused unchanged from the H460 xenograft mouse fit; initial",
      "tumor volume V0 is set to 3 cm^3. All random effects are zero."
    )
  )

  ini({
    # ---- Human pharmacokinetics: literature 2-cmt IV models without IIV
    # Stored in L and L/day (Table 2 scale) using the exact unrounded values
    # from Supplement 3 gompertz human simulation/param.R; volumes are
    # multiplied by 1000 in model() to produce mg/mL concentrations matching
    # the deposited Mlxtran code (alt-model.txt).
    lcl_bevacizumab <- fixed(log(0.216291))
    label("Bevacizumab clearance, geometric mean of Lu 2008 male/female values (L/day)") # param.R gm_mean(c(0.207, 0.226)) L/day; Table 2 rounds to 0.2 L/day
    lvc_bevacizumab <- fixed(log(2.80412))
    label("Bevacizumab central volume, geometric mean of Lu 2008 male/female values (L)") # param.R gm_mean(c(2.39, 3.29)) L; Table 2 rounds to 2.8 L
    lk12_bevacizumab <- fixed(log(0.223))
    label("Bevacizumab central-to-peripheral rate constant k12, from Lu 2008 (1/day)") # param.R k12_bev = 0.223 /day; Table 2 Q = 0.6 L/day (= vc * k12 = 0.625)
    lk21_bevacizumab <- fixed(log(0.215))
    label("Bevacizumab peripheral-to-central rate constant k21, from Lu 2008 (1/day)") # param.R k21_bev = 0.215 /day; Table 2 V2 = 2.9 L (= vc * k12 / k21 = 2.908)

    lcl_cisplatin <- fixed(log(6.48))
    label("Cisplatin total-platinum clearance, from Urien 2005 (L/day)") # param.R 0.27*24 = 6.48 L/day; Table 2 rounds to 6.5 L/day
    lvc_cisplatin <- fixed(log(22.3))
    label("Cisplatin central volume, from Urien 2005 (L)") # Table 2 and param.R v1_cis = 22.3 L
    lq_cisplatin <- fixed(log(456))
    label("Cisplatin intercompartmental clearance, from Urien 2005 (L/day)") # Table 2 Q = 456.0 L/day; param.R 19.0*24 = 456 L/day
    lvp_cisplatin <- fixed(log(77))
    label("Cisplatin peripheral volume, from Urien 2005 (L)") # Table 2 and param.R v2_cis = 77.0 L

    lcl_pemetrexed <- fixed(log(131.904))
    label("Pemetrexed clearance, from Latz 2006 (L/day)") # param.R 91.6*60*24/1000 = 131.904 L/day; Table 2 rounds to 131.9 L/day
    lvc_pemetrexed <- fixed(log(12.9))
    label("Pemetrexed central volume, from Latz 2006 (L)") # Table 2 and param.R v1_pem = 12.9 L
    lq_pemetrexed <- fixed(log(20.736))
    label("Pemetrexed intercompartmental clearance, from Latz 2006 (L/day)") # param.R 14.4*60*24/1000 = 20.736 L/day; Table 2 rounds to 20.7 L/day
    lvp_pemetrexed <- fixed(log(3.38))
    label("Pemetrexed peripheral volume, from Latz 2006 (L)") # Table 2 and param.R v2_pem = 3.38 L

    # ---- Human pharmacodynamics (Table 2; Supplement 3 param.R and alt-model.txt)
    lkgrow_gompertz <- fixed(log(0.0284))
    label("Human NSCLC Gompertz proliferation rate alpha, from Bilous 2018 (1/day)") # Table 2 and param.R alpha = 0.0284 /day
    lkdecay_growth <- fixed(log(1.03e-3))
    label("Human NSCLC Gompertz deceleration rate beta, from Bilous 2018 (1/day)") # Table 2 and param.R beta = 1.03e-3 /day
    lkkill <- fixed(log(35.7))
    label("Combined pemetrexed/cisplatin log-kill potency gamma, taken from mouse fit (mL/(mg*day))") # Table 2 and param.R gamma = 35.7
    lslope_vascular_normalization_bevacizumab <- fixed(log(3.73))
    label("Bevacizumab vascular-normalization synergy delta, taken from mouse fit (mL/mg)") # Table 2 and param.R delta = 3.73
    ltlag_vascular_normalization <- fixed(log(1.19))
    label("Vascular-normalization delay tau, taken from mouse fit (day)") # Table 2 tau = 1.19 days; param.R tau = 0.119 * 10
    lrbase_tumor <- fixed(log(3))
    label("Initial tumor volume at day 0 V0, assumed (cm^3)") # Table 2 and param.R V0 = 3 cm^3
    ldamage_transit <- fixed(log(0.3))
    label("Damaged-cell transit rate constant k, taken from mouse fit (1/day)") # param.R kk = 0.3 /day; Table 2 prints 0.3 with unit typo 'days'
    vcell <- fixed(0.01)
    label("Gompertz reference volume Vc as coded in alt-model.txt (cm^3)") # Supplement 3 alt-model.txt Vc = 10E-3 (= 0.01); Table 2 prints 10E-3 mm3/cell

    # ---- Residual error: deterministic typical-patient simulation (no residual error)
    expSd_tumor_vol <- fixed(0)
    label("Log-normal residual error SD on tumor volume; ZERO -- deterministic human simulation (unitless)") # Simulation Set 4 simulates noiseless population trajectories; alt-model.txt outputs N = V + Z1 + Z2 + Z3
  })

  model({
    # 1. Fixed human PK parameters (L, L/day, 1/day)
    cl_bevacizumab <- exp(lcl_bevacizumab)
    vc_bevacizumab <- exp(lvc_bevacizumab)
    k12_bevacizumab <- exp(lk12_bevacizumab)
    k21_bevacizumab <- exp(lk21_bevacizumab)

    cl_cisplatin <- exp(lcl_cisplatin)
    vc_cisplatin <- exp(lvc_cisplatin)
    q_cisplatin <- exp(lq_cisplatin)
    vp_cisplatin <- exp(lvp_cisplatin)

    cl_pemetrexed <- exp(lcl_pemetrexed)
    vc_pemetrexed <- exp(lvc_pemetrexed)
    q_pemetrexed <- exp(lq_pemetrexed)
    vp_pemetrexed <- exp(lvp_pemetrexed)

    # 2. Fixed human PD parameters
    kgrow_gompertz <- exp(lkgrow_gompertz)
    kdecay_growth <- exp(lkdecay_growth)
    kkill <- exp(lkkill)
    slope_vascular_normalization_bevacizumab <- exp(lslope_vascular_normalization_bevacizumab)
    tlag_vascular_normalization <- exp(ltlag_vascular_normalization)
    rbase_tumor <- exp(lrbase_tumor)
    damage_transit <- exp(ldamage_transit)

    # 3. Human PK ODEs (2-cmt IV; alt-model.txt)
    d/dt(central_bevacizumab) <- -(cl_bevacizumab / vc_bevacizumab + k12_bevacizumab) * central_bevacizumab +
      k21_bevacizumab * peripheral1_bevacizumab
    d/dt(peripheral1_bevacizumab) <- k12_bevacizumab * central_bevacizumab -
      k21_bevacizumab * peripheral1_bevacizumab

    d/dt(central_cisplatin) <- -(cl_cisplatin + q_cisplatin) / vc_cisplatin * central_cisplatin +
      q_cisplatin / vp_cisplatin * peripheral1_cisplatin
    d/dt(peripheral1_cisplatin) <- q_cisplatin / vc_cisplatin * central_cisplatin -
      q_cisplatin / vp_cisplatin * peripheral1_cisplatin

    d/dt(central_pemetrexed) <- -(cl_pemetrexed + q_pemetrexed) / vc_pemetrexed * central_pemetrexed +
      q_pemetrexed / vp_pemetrexed * peripheral1_pemetrexed
    d/dt(peripheral1_pemetrexed) <- q_pemetrexed / vc_pemetrexed * central_pemetrexed -
      q_pemetrexed / vp_pemetrexed * peripheral1_pemetrexed

    # Plasma concentrations in mg/mL (amount in mg / (volume in L * 1000))
    Cc_bevacizumab <- central_bevacizumab / (vc_bevacizumab * 1000)
    Cc_cisplatin <- central_cisplatin / (vc_cisplatin * 1000)
    Cc_pemetrexed <- central_pemetrexed / (vc_pemetrexed * 1000)

    # 4. Tumor growth inhibition ODEs (alt-model.txt)
    Cc_cyto <- Cc_cisplatin + Cc_pemetrexed
    vascular_quality <- 1 + slope_vascular_normalization_bevacizumab * Cc_bevacizumab
    kill_rate <- kkill * vascular_quality * Cc_cyto

    d/dt(cycling_cells) <- (kgrow_gompertz - kdecay_growth * log(cycling_cells / vcell)) * cycling_cells - kill_rate * cycling_cells
    d/dt(damaged_cells1) <- kill_rate * cycling_cells - damage_transit * damaged_cells1
    d/dt(damaged_cells2) <- damage_transit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damage_transit * (damaged_cells2 - damaged_cells3)

    cycling_cells(0) <- rbase_tumor

    # 5. Vascular-normalization delay implemented as IV lag on bevacizumab (alt-model.txt)
    alag(central_bevacizumab) <- tlag_vascular_normalization

    # 6. Total tumor volume (cm^3)
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3
    tumor_vol ~ lnorm(expSd_tumor_vol)
  })
}
