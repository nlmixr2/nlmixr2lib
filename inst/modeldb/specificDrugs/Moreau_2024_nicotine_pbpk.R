Moreau_2024_nicotine_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body inhalation, Berkeley Madonna). Nicotine disposition in",
    "an adult human after inhaled exposure to cigarette or heated-tobacco-",
    "product aerosol, used for quantitative in-vitro-to-in-vivo extrapolation",
    "(QIVIVE). A multi-compartment respiratory tract (upper respiratory tract,",
    "tracheobronchial and pulmonary regions, each split into a mucus +",
    "epithelium layer and a perfused submucosal tissue layer) feeds a lumped",
    "whole-body model of liver, rest-of-body and arterial / venous blood.",
    "Inhaled nicotine is partitioned into an aerosol-particle fraction, which",
    "deposits into the three respiratory mucus layers at MPPD-derived",
    "deposition fractions, and a vapour fraction, which is taken up directly",
    "into arterial blood through alveolar ventilation. Elimination is hepatic",
    "intrinsic clearance (on the unbound liver-outflow concentration) plus",
    "renal clearance (on the arterial concentration). Deterministic typical-",
    "value model: the source reports no between-subject variability and no",
    "residual-error model; the population distributions of Supplementary Table",
    "S1 drive a separate Monte-Carlo uncertainty analysis reproduced in the",
    "vignette. Inhalation is a time-dependent forcing function of the puffing",
    "scenario, not an amt dose event; see the vignette for the puff event",
    "table."
  )
  reference <- paste(
    "Moreau M, Kaiser G, Pinnagoda K, Nguyen TTH, Lijnse T, Gilmour N, et al.",
    "Use of quantitative in vitro to in vivo extrapolation (QIVIVE) for the",
    "assessment of non-combustible next-generation product aerosols.",
    "Front Toxicol. 2024;6:1373325. doi:10.3389/ftox.2024.1373325.",
    "PMCID PMC11043521.",
    "Model equations and all parameter values from the Berkeley Madonna model",
    "code in Supplementary Material 1 (Supplementary Data); physiological and",
    "biochemical parameters cross-checked against Table 2 and deposition",
    "fractions against Table 3.",
    sep = " "
  )
  vignette <- "Moreau_2024_nicotine_pbpk"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL",
    amount = "umol",
    weight = "kg"
  )

  # Nicotine enters the model through a time-dependent forcing function of the
  # puffing scenario (aerosol particles into the respiratory mucus layers and
  # vapour into arterial blood), not through an amt dose event. The vignette
  # adds amt = 0 records to arterial blood at each puff edge so the solver
  # restarts and does not step over the narrow puffs.
  dosing <- "a_arterial"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales the lumped tissue volumes (liver, arterial and venous blood,",
        "rest of body are fractions of body weight); the respiratory-tract",
        "volumes are built from surface areas and thicknesses and are not",
        "weight-scaled. Cardiac output and the hepatic / renal clearances are",
        "absolute values and do not scale with weight. Supplementary Material 1",
        "sets BW = 81.2 kg (ScitoVation database adult male); the Monte-Carlo",
        "analysis of Supplementary Table S1 varies it log-normally with CV 22%."
      ),
      source_name = "BW"
    ),
    DOSE_NICOTINE_MG = list(
      description = paste(
        "Total mass of nicotine inhaled across all puffing sessions, in mg.",
        "Split in the model into an aerosol-particle fraction (1 - fvapor) and",
        "a vapour fraction (fvapor); each puff delivers an equal share. The",
        "single-cigarette PK validation of Figures 8-10 uses 1 mg; the plasma-",
        "prediction scenarios of Table 5 use the per-stick and Human-Equivalent-",
        "Concentration doses (e.g. 1.85, 1.03, 0.288, 3.05 mg) and ten sessions",
        "for the steady-state column."
      ),
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Carried as a covariate because the inhaled nicotine enters through the",
        "forcing function rather than through an rxode2 amt dose record, so it",
        "cannot be recovered from the dosing history. Supplementary Material 1",
        "sets DOSEnicotine_total = 0.56 mg as the model default."
      ),
      source_name = "DOSEnicotine_total"
    )
  )

  # Every ODE state. The ten disposition states carry nicotine amounts
  # (umol); the remaining states are deposition / metabolism / inhaled-mass /
  # AUC accumulators kept for the mass-balance and exposure checks. Analyte /
  # specimen checked against the Berkeley Madonna model code (Supplementary
  # Material 1).
  paper_specific_parameters <- c(
    "rate_breathing",
    "diffusivity_nicotine_epithelium",
    "fpulm",
    "f_deposition_tracheobronchial",
    "f_upper_respiratory_tract",
    "fvapor",
    "n_session",
    "npuffpersession",
    "puff_dur",
    "puff_int",
    "puffvolume",
    "sapulm",
    "sa_tracheobronchial",
    "saurt",
    "tmucepithpulm",
    "tmucepithta",
    "tmucepithtb",
    "tmucepithurt",
    "thickness_submucosa_transitional_airway",
    "thickness_submucosa_tracheobronchial",
    "thickness_submucosa_upper_respiratory_tract",
    "sa_transitional_airway"
  )

  compartmentData <- list(
    a_liver = list(analyte = "nicotine", units = "umol", specimen = "tissue", verified = TRUE),
    a_rest = list(analyte = "nicotine", units = "umol", specimen = "tissue", verified = TRUE),
    a_arterial = list(analyte = "nicotine", units = "umol", specimen = "whole blood", verified = TRUE),
    a_venous = list(analyte = "nicotine", units = "umol", specimen = "whole blood", verified = TRUE),
    # Respiratory-tract mucus + epithelium layers (specimen 'epithelial lining
    # fluid') and their perfused submucosa (specimen 'tissue').
    a_urt_mucus = list(analyte = "nicotine", units = "umol", specimen = "epithelial lining fluid", verified = TRUE),
    a_urt = list(analyte = "nicotine", units = "umol", specimen = "tissue", verified = TRUE),
    a_tb_mucus = list(analyte = "nicotine", units = "umol", specimen = "epithelial lining fluid", verified = TRUE),
    a_tb = list(analyte = "nicotine", units = "umol", specimen = "tissue", verified = TRUE),
    a_pulm_mucus = list(analyte = "nicotine", units = "umol", specimen = "epithelial lining fluid", verified = TRUE),
    a_pulm = list(analyte = "nicotine", units = "umol", specimen = "tissue", verified = TRUE),
    # Accounting accumulators (deposited aerosol, metabolised / cleared mass,
    # inhaled vapour, venous AUC); not a sampled specimen.
    a_dep_urt = list(analyte = "nicotine", units = "umol", specimen = "not applicable", verified = TRUE),
    a_dep_tb = list(analyte = "nicotine", units = "umol", specimen = "not applicable", verified = TRUE),
    a_dep_pulm = list(analyte = "nicotine", units = "umol", specimen = "not applicable", verified = TRUE),
    a_met_liver = list(analyte = "nicotine", units = "umol", specimen = "not applicable", verified = TRUE),
    a_met_renal = list(analyte = "nicotine", units = "umol", specimen = "not applicable", verified = TRUE),
    a_inhaled = list(analyte = "nicotine", units = "umol", specimen = "not applicable", verified = TRUE),
    auc = list(analyte = "nicotine", units = "umol*h/L", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    age_range = "adult",
    weight_median = "81.2 kg reference adult male (ScitoVation database; Supplementary Material 1 BW = 81.2 kg)",
    sex_female_pct = 0,
    disease_state = "healthy adult cigarette / heated-tobacco-product users",
    dose_range = paste(
      "single inhalation session of 10 puffs delivering 1 mg nicotine for the",
      "PK validation (Figures 8-10); 0.288-3.05 mg per session and up to ten",
      "sessions for the plasma-prediction scenarios (Table 5)"
    ),
    notes = paste(
      "A PBPK model, not fitted to individual-level data. Calibrated and",
      "evaluated against the mean plasma nicotine PK of adult cigarette users",
      "from McEwan 2019 (48 subjects), Picavet 2016 (28 subjects) and Digard",
      "2013 (20 subjects), each within a factor of two (IPCS 2010 criterion).",
      "The puffing scenario for the validation is 10 puffs per cigarette, each",
      "2.3 s long at 30 s intervals (McEwan 2019, O'Connell 2019)."
    )
  )

  ini({
    # =====================================================================
    # PHYSIOLOGY -- Supplementary Material 1 (Berkeley Madonna code) and
    # Table 2. Blood flows are fractions of cardiac output; respiratory-
    # tract volumes are built from surface areas and layer thicknesses.
    # All values are fixed (deterministic PBPK, no estimation).
    # =====================================================================
    qc <- fixed(423.37); label("Cardiac output (L/h)") # Supp Mat 1 'QC = 423.37'; Table 2 QC = 423.37 (ScitoVation database)
    fq_liver <- fixed(0.235); label("Liver blood flow; fraction of cardiac output (fraction)") # Supp Mat 1 'QLc = 0.235'; Table 2 QLc = 0.235
    fq_upper_respiratory_tract <- fixed(0.00247); label("Upper respiratory tract blood flow; fraction of cardiac output (fraction)") # Supp Mat 1 'QURTc = 0.00247'; Table 2 QURTc = 0.00247 (Campbell 2015)
    fq_tracheobronchial <- fixed(0.0075); label("Tracheobronchial blood flow; fraction of cardiac output (fraction)") # Supp Mat 1 'QTBc = 0.0075'; Table 2 QTBc = 0.0075 (Campbell 2015)
    fq_alveolar <- fixed(0.0067); label("Pulmonary (alveolar) blood flow; fraction of cardiac output (fraction)") # Supp Mat 1 'QALVc = 0.0067'; Table 2 QALVc = 0.0067 (Butler 1992)

    v_tidal <- fixed(1.3); label("Tidal volume (L)") # Supp Mat 1 'TV = 1.3'; Table 2 TV = 1.3 (Brown 1997)
    v_dead_space <- fixed(0.15); label("Dead space in the lung (L)") # Supp Mat 1 'DS = 0.15'; Table 2 DS = 0.15 (Brown 1997)
    rate_breathing <- fixed(720); label("Breathing rate (1/h)") # Supp Mat 1 'BR = 720'; Table 2 BR = 720 (Brown 1997)

    saurt <- fixed(154.8); label("Upper respiratory tract surface area (cm^2)") # Supp Mat 1 'SAurt = 154.8'; Table 2 SAurt = 154.8 (MPPD)
    sa_tracheobronchial <- fixed(4440); label("Tracheobronchial surface area (cm^2)") # Supp Mat 1 'SAtb = 4440'; Table 2 SAtb = 4440 (MPPD)
    sa_transitional_airway <- fixed(6220); label("Transitional-airway surface area (cm^2)") # Supp Mat 1 'SAta = 6220'; Table 2 SAta = 6220 (Sarangapani 2002)
    sapulm <- fixed(700146.6); label("Pulmonary region surface area (cm^2)") # Supp Mat 1 'SApulm = 700146.6'; Table 2 SApulm = 700146.6 (MPPD)

    tmucepithurt <- fixed(0.006); label("Mucus + epithelium thickness, upper respiratory tract (cm)") # Supp Mat 1 'TmucepithURT = 0.006'; Table 2 = 0.006 (Sarangapani 2002)
    tmucepithtb <- fixed(0.0066); label("Mucus + epithelium thickness, tracheobronchial (cm)") # Supp Mat 1 'TmucepithTB = 0.0066'; Table 2 = 0.0066
    tmucepithta <- fixed(0.001); label("Mucus + epithelium thickness, transitional airway (cm)") # Supp Mat 1 'TmucepithTA = 0.001'; Table 2 TmucepithTA = 0.001
    tmucepithpulm <- fixed(0.0005); label("Mucus + epithelium thickness, pulmonary (cm)") # Supp Mat 1 'TmucepithPULM = 0.0005'; Table 2 = 0.0005
    thickness_submucosa_upper_respiratory_tract <- fixed(0.012); label("Submucosa thickness, upper respiratory tract (cm)") # Supp Mat 1 'TURT = 0.012'; Table 2 TURT = 0.012 (Bogdanffy, personal communication)
    thickness_submucosa_tracheobronchial <- fixed(0.0132); label("Submucosa thickness, tracheobronchial (cm)") # Supp Mat 1 'TTB = 0.0132'; Table 2 TTB = 0.0132
    thickness_submucosa_transitional_airway <- fixed(0.002); label("Submucosa thickness, transitional airway (cm)") # Supp Mat 1 'TTA = 0.002'; Table 2 TTA = 0.002

    fvol_liver <- fixed(0.0197); label("Liver volume; fraction of body weight (fraction)") # Supp Mat 1 'VLc = 0.0197'; Table 2 VLc = 0.0197 (ScitoVation database)
    fvol_arterial <- fixed(0.0142); label("Arterial blood volume; fraction of body weight (fraction)") # Supp Mat 1 'VArtc = 0.0142'; Table 2 VArtc = 0.0142
    fvol_venous <- fixed(0.0427); label("Venous blood volume; fraction of body weight (fraction)") # Supp Mat 1 'VVc = 0.0427'; Table 2 VVc = 0.0427

    # =====================================================================
    # BIOCHEMISTRY -- Supplementary Material 1 and Table 2 (fitted column
    # where a fit was performed). Partition coefficients and clearances are
    # log-transformed by convention; diffusion coefficient is linear.
    # =====================================================================
    diffusivity_nicotine_epithelium <- fixed(4.87e-9); label("Nicotine diffusion coefficient across epithelium (cm^2/s)") # Supp Mat 1 'DLc = 4.87*10^-9'; Table 2 DLc = 4.87E-9 (QSAR)
    lpc_liver <- fixed(log(7)); label("Liver:blood partition coefficient (unitless)") # Supp Mat 1 'PL = 7'; Table 2 PL fitted = 7 (Teeguarden 2013)
    lpc_upper_respiratory_tract <- fixed(log(1.23)); label("Upper respiratory tract:blood partition coefficient (unitless)") # Supp Mat 1 'PURT = 1.23'; Table 2 PURT fitted = 1.23 (Robinson 1992)
    lpc_tracheobronchial <- fixed(log(0.1)); label("Tracheobronchial:blood partition coefficient (unitless)") # Supp Mat 1 'PTB = 0.1'; Table 2 PTB fitted = 0.1 (Robinson 1992)
    lpc_alveolar <- fixed(log(0.1)); label("Alveolar:blood partition coefficient (unitless)") # Supp Mat 1 'PALV = 0.1'; Table 2 PALV fitted = 0.1 (Robinson 1992)
    lpc_rest <- fixed(log(1.48)); label("Rest-of-body:blood partition coefficient (unitless)") # Supp Mat 1 'PRB = 1.48'; Table 2 PRB fitted = 1.48 (Teeguarden 2013)
    fu <- fixed(0.95); label("Nicotine plasma unbound fraction (unitless)") # Supp Mat 1 'Fu = 0.95'; Table 2 Fu = 0.95 (Robinson 1992)
    lcl_renal <- fixed(log(4.25)); label("Renal clearance, applied to the arterial concentration (L/h)") # Supp Mat 1 'CLr = 4.25'; Table 2 CLr = 4.25 (Yamazaki 2010)
    lclint <- fixed(log(128.5)); label("Hepatic intrinsic clearance, applied to the unbound liver-outflow concentration (L/h)") # Supp Mat 1 'CLint = 128.5'; Table 2 CLint fitted = 128.5 (Robinson 1992)

    # =====================================================================
    # AEROSOL EXPOSURE -- Supplementary Material 1 and Table 3 (1R6F
    # cigarette deposition fractions used in the deposited model code).
    # =====================================================================
    f_upper_respiratory_tract <- fixed(0.0082); label("Aerosol fraction deposited in the upper respiratory tract (fraction)") # Supp Mat 1 'FURT = 0.0082'; Table 3 1R6F head = 0.0082 (MPPD)
    f_deposition_tracheobronchial <- fixed(0.0608); label("Aerosol fraction deposited in the tracheobronchial region (fraction)") # Supp Mat 1 'FTB = 0.0608'; Table 3 1R6F tracheobronchial = 0.0608
    fpulm <- fixed(0.1454); label("Aerosol fraction deposited in the pulmonary region (fraction)") # Supp Mat 1 'FPULM = 0.1454'; Table 3 1R6F pulmonary = 0.1454
    fvapor <- fixed(0.2); label("Vapour fraction of inhaled nicotine (fraction)") # Supp Mat 1 'Fvapor = 0.2'; Table 2 Fvapor fitted = 0.20 (Haghnegahdar 2018)
    puffvolume <- fixed(0.0695); label("Volume of one puff (L)") # Supp Mat 1 'PuffVolume = 0.0695' (McEwan 2019, O'Connell 2019)
    puff_dur <- fixed(2.3); label("Puff duration (s)") # Supp Mat 1 'Puff_dur = 2.3' (McEwan 2019)
    puff_int <- fixed(30); label("Puff interval (s)") # Supp Mat 1 'Puff_int = 30' (Bernstein 2004)
    npuffpersession <- fixed(10); label("Number of puffs per session (count)") # Supp Mat 1 'npuffpersession = 10'
    n_session <- fixed(1); label("Number of inhalation sessions, one per hour (count)") # Supp Mat 1 'N_session = 1'
  })

  model({
    # =====================================================================
    # 0. CONSTANTS
    # =====================================================================
    mw <- 162.23 # Supp Mat 1 'MW = 162.23' g/mol nicotine
    cm3_to_l <- 0.001 # 1 cm^3 = 1 mL = 0.001 L
    s_to_h <- 1 / 3600

    # =====================================================================
    # 1. FLOWS (L/h) -- Supplementary Material 1
    # =====================================================================
    qp <- (v_tidal - v_dead_space) * rate_breathing # alveolar ventilation (L/h)
    ql <- fq_liver * qc
    qurt <- fq_upper_respiratory_tract * qc
    qtb <- fq_tracheobronchial * qc
    qalv <- fq_alveolar * qc
    qrb <- qc - ql - qurt - qtb - qalv # rest-of-body blood flow by balance

    # =====================================================================
    # 2. VOLUMES (L) -- respiratory-tract volumes from surface area x
    #    thickness; lumped-tissue volumes as fractions of body weight.
    # =====================================================================
    vt1 <- saurt * tmucepithurt * cm3_to_l # URT mucus + epithelium
    vt2 <- sa_tracheobronchial * tmucepithtb * cm3_to_l # TB mucus + epithelium
    vt3 <- sa_transitional_airway * tmucepithta * cm3_to_l + sapulm * tmucepithpulm * cm3_to_l # pulmonary mucus + epithelium
    vurt <- saurt * thickness_submucosa_upper_respiratory_tract * cm3_to_l # URT submucosa
    vtb <- sa_tracheobronchial * thickness_submucosa_tracheobronchial * cm3_to_l # TB submucosa
    vpulm <- sa_transitional_airway * thickness_submucosa_transitional_airway * cm3_to_l # transitional-airway submucosa (no submucosa in alveoli)
    vlu <- vurt + vtb + vpulm + vt1 + vt2 + vt3
    vluc <- vlu / WT
    vl <- fvol_liver * WT
    vart <- fvol_arterial * WT
    vv <- fvol_venous * WT
    vrbc <- 0.85 - (fvol_liver + fvol_arterial + fvol_venous + vluc) # 15% of body assumed non-perfused (Clewell 2004)
    vrb <- vrbc * WT

    # =====================================================================
    # 3. TRANSFER COEFFICIENTS (cm^3/h = mL/h) -- diffusion across the
    #    mucus/epithelium-submucosa interface; back-transform clearances
    #    and partition coefficients.
    # =====================================================================
    dl <- diffusivity_nicotine_epithelium * 3600 # cm^2/h
    kturt <- (dl * saurt) / ((tmucepithurt / 2) + (thickness_submucosa_upper_respiratory_tract / 2))
    kttb <- (dl * sa_tracheobronchial) / ((tmucepithtb / 2) + (thickness_submucosa_tracheobronchial / 2))
    ktpulm <- (dl * (sa_transitional_airway + sapulm)) / ((tmucepithpulm / 2) + (thickness_submucosa_transitional_airway / 2))
    pc_liver <- exp(lpc_liver)
    pc_upper_respiratory_tract <- exp(lpc_upper_respiratory_tract)
    pc_tracheobronchial <- exp(lpc_tracheobronchial)
    pc_alveolar <- exp(lpc_alveolar)
    pc_rest <- exp(lpc_rest)
    cl_renal <- exp(lcl_renal)
    clint <- exp(lclint)

    # =====================================================================
    # 4. INHALATION FORCING FUNCTION -- Supplementary Material 1. Puffs of
    #    width puffduration recur every repeatpuff, capped at
    #    npuffpersession per hour, over the first n_session hours. tcyc is
    #    the time within the current puff cycle and thr the time within the
    #    current hour (fmod via t - p * floor(t / p)).
    # =====================================================================
    puffduration <- puff_dur * s_to_h
    repeatpuff <- puff_int * s_to_h
    npuff_total <- npuffpersession * n_session
    dose_particle <- DOSE_NICOTINE_MG - DOSE_NICOTINE_MG * fvapor # aerosol-particle mass (mg)
    apuff <- (dose_particle / npuff_total) * 1000 / mw # particle amount per puff (umol)
    rpuff <- apuff / puffduration # particle deposition rate while a puff is on (umol/h)
    cinh <- (DOSE_NICOTINE_MG / (puffvolume * npuff_total)) * 1000 * fvapor / mw # inhaled vapour concentration (umol/L)

    tcyc <- t - repeatpuff * floor(t / repeatpuff)
    thr <- t - 1.0 * floor(t / 1.0)
    is_inhtime <- (tcyc < puffduration)
    reachedmax <- (thr / repeatpuff >= npuffpersession)
    dosing_on <- is_inhtime * (1 - reachedmax) * (t < n_session)
    ci <- cinh * dosing_on # vapour concentration entering arterial blood

    # =====================================================================
    # 5. CONCENTRATIONS (umol/L). cout_* is the free concentration leaving a
    #    tissue (tissue concentration / partition coefficient).
    # =====================================================================
    c_art <- a_arterial / vart
    c_ven <- a_venous / vv
    c_liver <- a_liver / vl
    cout_liver <- c_liver / pc_liver
    c_rest <- a_rest / vrb
    cout_rest <- c_rest / pc_rest
    c_urtm <- a_urt_mucus / vt1
    c_urt <- a_urt / vurt
    cout_urt <- c_urt / pc_upper_respiratory_tract
    c_tbm <- a_tb_mucus / vt2
    c_tb <- a_tb / vtb
    cout_tb <- c_tb / pc_tracheobronchial
    c_pulmm <- a_pulm_mucus / vt3
    c_pulm <- a_pulm / vpulm
    cout_pulm <- c_pulm / pc_alveolar

    # =====================================================================
    # 6. DISPOSITION ODEs (umol/h) -- Supplementary Material 1. Hepatic
    #    clearance acts on the unbound liver-outflow concentration; renal
    #    clearance on the arterial concentration; vapour enters arterial
    #    blood through alveolar ventilation (qp * ci).
    # =====================================================================
    d/dt(a_liver) <- ql * (c_art - cout_liver) - clint * fu * cout_liver
    d/dt(a_rest) <- qrb * (c_art - cout_rest)
    d/dt(a_arterial) <- qc * (c_ven - c_art) + qp * ci - cl_renal * c_art
    d/dt(a_venous) <- ql * cout_liver + qrb * cout_rest + qurt * cout_urt +
      qtb * cout_tb + qalv * cout_pulm - qc * c_ven

    # Respiratory tract: aerosol particles deposit into each mucus layer and
    # diffuse into the perfused submucosa, which exchanges with arterial blood.
    d/dt(a_urt_mucus) <- f_upper_respiratory_tract * rpuff * dosing_on - kturt * cm3_to_l * c_urtm / pc_upper_respiratory_tract
    d/dt(a_urt) <- kturt * cm3_to_l * (c_urtm / pc_upper_respiratory_tract) + qurt * (c_art - cout_urt)
    d/dt(a_tb_mucus) <- f_deposition_tracheobronchial * rpuff * dosing_on - kttb * cm3_to_l * c_tbm / pc_tracheobronchial
    d/dt(a_tb) <- kttb * cm3_to_l * (c_tbm / pc_tracheobronchial) + qtb * (c_art - cout_tb)
    d/dt(a_pulm_mucus) <- fpulm * rpuff * dosing_on - ktpulm * cm3_to_l * c_pulmm / pc_alveolar
    d/dt(a_pulm) <- ktpulm * cm3_to_l * (c_pulmm / pc_alveolar) + qalv * (c_art - cout_pulm)

    # =====================================================================
    # 7. ACCUMULATORS for mass balance, exposure and AUC (Supplementary
    #    Material 1): deposited aerosol, metabolised and renally cleared
    #    mass, inhaled vapour mass, venous AUC.
    # =====================================================================
    d/dt(a_dep_urt) <- f_upper_respiratory_tract * rpuff * dosing_on
    d/dt(a_dep_tb) <- f_deposition_tracheobronchial * rpuff * dosing_on
    d/dt(a_dep_pulm) <- fpulm * rpuff * dosing_on
    d/dt(a_met_liver) <- clint * fu * cout_liver
    d/dt(a_met_renal) <- cl_renal * c_art
    d/dt(a_inhaled) <- qp * ci
    d/dt(auc) <- c_ven

    # =====================================================================
    # 8. OUTPUTS. Venous plasma nicotine in ng/mL: the model tracks blood
    #    and the blood:plasma ratio is 1 (Table 2 BPR = 1), so plasma equals
    #    blood. Cc = c_ven (umol/L) x mw (ug/umol) = ug/L = ng/mL. No
    #    residual-error model is reported, so none is declared.
    # =====================================================================
    Cc <- c_ven * mw
    Cart <- c_art * mw
  })
}
