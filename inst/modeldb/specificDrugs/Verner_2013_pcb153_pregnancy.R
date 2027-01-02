Verner_2013_pcb153_pregnancy <- function() {
  description <- paste(
    "Toxicokinetic (two-compartment lipid, maternal-fetal; original",
    "implementation in acslX). Lifetime bioaccumulation of a lipophilic",
    "persistent organic pollutant (PCB-153 by default) in a woman and her",
    "fetus during pregnancy (Verner et al. 2013). PCB-153 partitions almost",
    "exclusively in lipids, so the body is reduced to a single maternal lipid",
    "pool and, during pregnancy, a fetal lipid pool that exchanges with it",
    "fast enough to keep the two lipid concentrations equal (homogeneous",
    "distribution). The acslX code enforces that with a fast maternal-fetal",
    "transfer; it is encoded here in its instantaneous-equilibrium limit as a",
    "single well-mixed lipid pool (C_mother == C_fetus), which is the paper's",
    "stated homogeneous-distribution assumption and avoids the artificial",
    "stiffness of the numerical transfer device. Model time is HOURS SINCE",
    "BIRTH, so age (years) =",
    "time/8760 drives the maternal body-weight, body-fat-fraction and",
    "plasma-lipid profiles (piecewise-linear interpolation tables from the",
    "acslX code) and, after conception, the fetal-weight and fetal-lipid",
    "profiles. Exposure is a constant daily oral intake (ug/kg/day) into the",
    "maternal pool, scaled by the time-varying body weight; there are no dose",
    "records. Elimination is first-order from the maternal pool with a",
    "14.4-year half-life. Plasma concentrations are the lipid concentration",
    "times the plasma (4.4-7.9 g/L maternal, 1.83 g/L cord) or lipid content.",
    "This is the SIMPLE model the authors used in preference to the more",
    "complex whole-body PBPK model of Verner et al. 2009 (shipped separately",
    "as Verner_2009_persistentOrganicPollutants_infant). The same structure",
    "reproduces p,p'-DDE by changing the half-life (13 y) and the conception",
    "level. Deterministic typical-value model (no IIV, no residual error): the",
    "paper runs Monte Carlo over the physiologic input distributions of",
    "Table 1, not nlmixr2 random effects."
  )
  reference <- paste(
    "Verner MA, McDougall R, Glynn A, Andersen ME, Clewell HJ 3rd, Longnecker",
    "MP. (2013). Is the relationship between prenatal exposure to PCB-153 and",
    "decreased birth weight attributable to pharmacokinetics? Environ Health",
    "Perspect 121(11-12):1219-1224. doi:10.1289/ehp.1206457. PMCID PMC3801461.",
    "Model equations, interpolation tables and parameter values from the",
    "published acslX model code and script (Supplemental Material); input",
    "distributions and the plasma-lipid / cord-lipid conversions from the main",
    "text (Methods, Table 1). The structural model derives from Verner MA",
    "et al. (2013) and the whole-body PBPK model of Verner MA et al. (2009)",
    "Environ Health Perspect 117:481-487."
  )
  vignette <- "Verner_2013_pcb153_pregnancy"

  paper_specific_parameters <- c(
    "age_delivery",
    "birthweight",
    "cord_plasma_lipids",
    "dose_pcb153_daily",
    "gestational_age",

    "half_life_yr",
    "lipid_gain",
    "mult_fetal_lipids",
    "mult_maternal_lipids",

    "mult_plasma_lipids",
    "prepregnancy_bw"
  )
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/L",
    amount = "ug",
    weight = "kg"
  )

  paper_specific_compartments <- c(
    "body",
    "a_intake",
    "a_elim"
  )

  compartmentData <- list(
    body = list(analyte = "PCB-153", units = "ug", specimen = "tissue", verified = TRUE),
    a_intake = list(analyte = "PCB-153", units = "ug", specimen = "not applicable", verified = TRUE),
    a_elim = list(analyte = "PCB-153", units = "ug", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = paste(
      "Lifetime simulation to the mother's age at delivery (Table 1 delivery-age",
      "distribution 24.3 +/- 6.1 years, range 15-41)."
    ),
    weight_range = paste(
      "Driven by a 50th-percentile female growth curve adjusted to the",
      "pre-pregnancy body weight (Table 1: 59.0 +/- 11.6 kg, range 25-163)."
    ),
    sex_female_pct = 100,
    disease_state = "healthy pregnant women; lifetime environmental POP exposure, prenatal fetal exposure",
    dose_range = paste(
      "No dose records. Constant daily oral intake (ug/kg/day) into the maternal",
      "lipid pool, back-calculated per individual so the simulated maternal",
      "plasma level at a reference age matches a sampled target (Table 1",
      "conception-level distribution, lognormal 0.487 +/- 0.412 ug/L)."
    ),
    regions = paste(
      "Model framework is generic; exposure distribution adjusted to reproduce",
      "the European cord-serum levels of Govarts et al. 2012, and plasma",
      "profiles compared with 10 pregnant Swedish women (Glynn et al. 2011)."
    ),
    notes = paste(
      "NO SUBJECTS WERE FITTED. Forward toxicokinetic simulation tool used to",
      "test whether the epidemiologic PCB-153 / birth-weight association is",
      "confounded by gestational weight gain. Variability is introduced by",
      "Monte Carlo sampling of the Table 1 physiologic inputs, not by nlmixr2",
      "random effects. The same structure was also run for p,p'-DDE",
      "(half-life 13 y, conception level 2.099 +/- 1.633 ug/L)."
    )
  )

  ini({
    # =====================================================================
    # Every value here is a recoded literature constant (acslX CONSTANT block
    # and model script) or an individual physiologic input sampled in the
    # paper's Monte Carlo; nothing was estimated, so every parameter is
    # fixed(). Override through rxSolve(params=) to simulate an individual or
    # another compound. Sources: Verner et al. 2013 Supplemental Material
    # (acslX code / script) and main-text Table 1 / Methods.
    # =====================================================================

    # --- Compound-specific property (default = PCB-153) ------------------
    # p,p'-DDE: half_life_yr = 13 (Methods; Wolff et al. 2000).
    half_life_yr <- fixed(14.4) ; label("PCB-153 elimination half-life (year)") # Table 1 / acslX HALF_LIFE_PCB153 = 14.4 (Ritter et al. 2011)

    # --- Exposure ---------------------------------------------------------
    # Daily oral intake per kg body weight. The acslX script back-calculates
    # this per individual (DOSE = target_level * 0.01 / level_at_0.01) because
    # the system is linear in dose; the default is the script's starting dose.
    dose_pcb153_daily <- fixed(0.01) ; label("Daily oral intake; per kg body weight (ug/kg/day)") # acslX DOSE (back-solved per individual)

    # --- Individual maternal physiology (acslX CONSTANT block) ------------
    age_delivery <- fixed(25) ; label("Age of mother at delivery (year)")                 # acslX AGE_DELIVERY = 25.00
    prepregnancy_bw <- fixed(60) ; label("Pre-pregnancy body weight (kg)")                # acslX PREPREGNANCY_BW = 60.0
    gestational_age <- fixed(0.75) ; label("Gestational age at birth (year)")             # acslX GESTATIONAL_AGE = 0.75
    lipid_gain <- fixed(5) ; label("Maternal lipid gain during pregnancy (kg)")           # acslX LIPID_GAIN = 5.0 (= 0.675*GWG - 3.89 + residual)
    mult_maternal_lipids <- fixed(1) ; label("Multiplier for maternal body lipids (unitless)") # acslX MULTIPLIER_MATERNAL_LIPIDS = 1.0
    mult_plasma_lipids <- fixed(1) ; label("Multiplier for maternal plasma lipids (unitless)") # acslX MULTIPLIER_PLASMA_LIPIDS = 1.0

    # --- Individual fetal physiology (acslX CONSTANT block) ---------------
    sexf_infant <- fixed(1) ; label("Infant sex; 1 = female, 0 = male (unitless)")               # acslX SEX = 0 (female); encoded as SEXF (1 = female)
    birthweight <- fixed(3.4) ; label("Birth weight (kg)")                                # acslX BIRTHWEIGHT = 3.4
    mult_fetal_lipids <- fixed(1) ; label("Multiplier for fetal body lipids (unitless)")  # acslX MULTIPLIER_FETAL_LIPIDS = 1.0
    cord_plasma_lipids <- fixed(1.83) ; label("Lipid concentration in cord plasma (g/L)") # Table 1 / acslX CORD_PLASMA_LIPIDS = 1.83 (Denkins et al. 2000)

    # =====================================================================
    # No IIV and no residual error (deterministic forward-simulation tool).
    # =====================================================================
  })

  model({
    # =====================================================================
    # 1. Master clock and pregnancy switches. Age in years; conception is
    #    gestational_age before delivery. The acslX discrete events set
    #    SWITCH_CONCEPTION at conception and SWITCH_DELIVERY at delivery;
    #    preg = SWITCH_CONCEPTION - SWITCH_DELIVERY is 1 during pregnancy.
    # =====================================================================
    age <- time / 8760                              # age in years (8760 h/year)
    age_conception <- age_delivery - gestational_age
    sw_conc <- (age >= age_conception)
    sw_del <- (age >= age_delivery)
    preg <- sw_conc - sw_del                         # 1 during pregnancy, else 0
    fetal_age <- sw_conc * (age - age_conception)    # years since conception (acslX FETAL_AGE)

    # =====================================================================
    # 2. Maternal basal body weight (kg), acslX table_bw_mother, adjusted by a
    #    linear ramp (Diff_profile) so BW reaches prepregnancy_bw at conception
    #    and holds that offset afterwards. "Basal" = excludes pregnancy weight
    #    gain, which enters the lipid pool separately (step 3).
    # =====================================================================
    # table_bw_mother evaluated at the current age ...
    bw_tab <- 3.4
    bw_tab <- bw_tab + (7.2 - 3.4) * min(1, max(0, (age - 0.0) / (0.5 - 0.0)))
    bw_tab <- bw_tab + (9.5 - 7.2) * min(1, max(0, (age - 0.5) / (1.0 - 0.5)))
    bw_tab <- bw_tab + (12.1 - 9.5) * min(1, max(0, (age - 1.0) / (2.0 - 1.0)))
    bw_tab <- bw_tab + (18.0 - 12.1) * min(1, max(0, (age - 2.0) / (5.0 - 2.0)))
    bw_tab <- bw_tab + (33.0 - 18.0) * min(1, max(0, (age - 5.0) / (10.0 - 5.0)))
    bw_tab <- bw_tab + (46.0 - 33.0) * min(1, max(0, (age - 10.0) / (13.0 - 10.0)))
    bw_tab <- bw_tab + (54.0 - 46.0) * min(1, max(0, (age - 13.0) / (16.0 - 13.0)))
    bw_tab <- bw_tab + (58.0 - 54.0) * min(1, max(0, (age - 16.0) / (20.0 - 16.0)))
    # ... and at conception age, to size the Diff_profile offset.
    bw_tab_conc <- 3.4
    bw_tab_conc <- bw_tab_conc + (7.2 - 3.4) * min(1, max(0, (age_conception - 0.0) / (0.5 - 0.0)))
    bw_tab_conc <- bw_tab_conc + (9.5 - 7.2) * min(1, max(0, (age_conception - 0.5) / (1.0 - 0.5)))
    bw_tab_conc <- bw_tab_conc + (12.1 - 9.5) * min(1, max(0, (age_conception - 1.0) / (2.0 - 1.0)))
    bw_tab_conc <- bw_tab_conc + (18.0 - 12.1) * min(1, max(0, (age_conception - 2.0) / (5.0 - 2.0)))
    bw_tab_conc <- bw_tab_conc + (33.0 - 18.0) * min(1, max(0, (age_conception - 5.0) / (10.0 - 5.0)))
    bw_tab_conc <- bw_tab_conc + (46.0 - 33.0) * min(1, max(0, (age_conception - 10.0) / (13.0 - 10.0)))
    bw_tab_conc <- bw_tab_conc + (54.0 - 46.0) * min(1, max(0, (age_conception - 13.0) / (16.0 - 13.0)))
    bw_tab_conc <- bw_tab_conc + (58.0 - 54.0) * min(1, max(0, (age_conception - 16.0) / (20.0 - 16.0)))

    bw_delta <- prepregnancy_bw - bw_tab_conc
    # Before conception the offset ramps 0 -> bw_delta; after, it is held.
    bw <- bw_tab + bw_delta * min(1, max(0, age / age_conception))

    # =====================================================================
    # 3. Maternal body lipids (kg), acslX bodyfat_mother table * BW plus the
    #    linear pregnancy lipid-gain ramp (SLOPE_GAIN_PREGNANCY).
    # =====================================================================
    bodyfat <- 0.15
    bodyfat <- bodyfat + (0.16 - 0.15) * min(1, max(0, (age - 0.0) / (0.08 - 0.0)))
    bodyfat <- bodyfat + (0.21 - 0.16) * min(1, max(0, (age - 0.08) / (0.17 - 0.08)))
    bodyfat <- bodyfat + (0.24 - 0.21) * min(1, max(0, (age - 0.17) / (0.25 - 0.17)))
    bodyfat <- bodyfat + (0.25 - 0.24) * min(1, max(0, (age - 0.25) / (0.33 - 0.25)))
    bodyfat <- bodyfat + (0.26 - 0.25) * min(1, max(0, (age - 0.33) / (0.5 - 0.33)))
    bodyfat <- bodyfat + (0.24 - 0.26) * min(1, max(0, (age - 0.5) / (1.0 - 0.5)))
    bodyfat <- bodyfat + (0.20 - 0.24) * min(1, max(0, (age - 1.0) / (2.0 - 1.0)))
    bodyfat <- bodyfat + (0.17 - 0.20) * min(1, max(0, (age - 2.0) / (4.0 - 2.0)))
    bodyfat <- bodyfat + (0.16 - 0.17) * min(1, max(0, (age - 4.0) / (6.0 - 4.0)))
    bodyfat <- bodyfat + (0.17 - 0.16) * min(1, max(0, (age - 6.0) / (8.0 - 6.0)))
    bodyfat <- bodyfat + (0.19 - 0.17) * min(1, max(0, (age - 8.0) / (10.0 - 8.0)))
    bodyfat <- bodyfat + (0.23 - 0.19) * min(1, max(0, (age - 10.0) / (12.0 - 10.0)))
    bodyfat <- bodyfat + (0.26 - 0.23) * min(1, max(0, (age - 12.0) / (16.0 - 12.0)))
    bodyfat <- bodyfat + (0.29 - 0.26) * min(1, max(0, (age - 16.0) / (29.0 - 16.0)))
    bodyfat <- bodyfat + (0.31 - 0.29) * min(1, max(0, (age - 29.0) / (39.0 - 29.0)))
    bodyfat <- bodyfat + (0.41 - 0.31) * min(1, max(0, (age - 39.0) / (69.0 - 39.0)))

    slope_gain_pregnancy <- preg * (lipid_gain * (age - age_conception) / gestational_age)
    maternal_lipids <- mult_maternal_lipids * (bw * bodyfat) + slope_gain_pregnancy

    # =====================================================================
    # 4. Maternal plasma lipid concentration (g/L), acslX plasma_lipids table
    #    indexed by fetal_age: 4.4 g/L pre-conception rising to 7.9 at term.
    # =====================================================================
    maternal_plasma_lipids <- mult_plasma_lipids *
      (4.4 + (7.9 - 4.4) * min(1, max(0, fetal_age / 0.75)))

    # =====================================================================
    # 5. Fetal weight (kg) and fetal lipids (kg). acslX table_fetal_weight is a
    #    normal growth curve scaled so the fetus reaches birthweight at the
    #    gestational age of birth; fetal lipids are fetal weight * fat fraction
    #    (0.15 female, 0.14 male) with a 0.001-kg floor.
    # =====================================================================
    # table_fetal_weight at the current fetal_age ...
    fw_tab <- 0.0
    fw_tab <- fw_tab + (0.26 - 0.0) * min(1, max(0, (fetal_age - 0.217) / (0.353 - 0.217)))
    fw_tab <- fw_tab + (0.69 - 0.26) * min(1, max(0, (fetal_age - 0.353) / (0.463 - 0.353)))
    fw_tab <- fw_tab + (1.25 - 0.69) * min(1, max(0, (fetal_age - 0.463) / (0.551 - 0.463)))
    fw_tab <- fw_tab + (2.02 - 1.25) * min(1, max(0, (fetal_age - 0.551) / (0.639 - 0.551)))
    fw_tab <- fw_tab + (3.28 - 2.02) * min(1, max(0, (fetal_age - 0.639) / (0.768 - 0.639)))
    # ... and at the gestational age of birth, to scale to birthweight.
    fw_ga <- 0.0
    fw_ga <- fw_ga + (0.26 - 0.0) * min(1, max(0, (gestational_age - 0.217) / (0.353 - 0.217)))
    fw_ga <- fw_ga + (0.69 - 0.26) * min(1, max(0, (gestational_age - 0.353) / (0.463 - 0.353)))
    fw_ga <- fw_ga + (1.25 - 0.69) * min(1, max(0, (gestational_age - 0.463) / (0.551 - 0.463)))
    fw_ga <- fw_ga + (2.02 - 1.25) * min(1, max(0, (gestational_age - 0.551) / (0.639 - 0.551)))
    fw_ga <- fw_ga + (3.28 - 2.02) * min(1, max(0, (gestational_age - 0.639) / (0.768 - 0.639)))

    fetal_weight <- preg * (birthweight / (fw_ga + 1e-8)) * fw_tab
    fetal_fat_frac <- sexf_infant * 0.15 + (1 - sexf_infant) * 0.14
    fetal_lipids <- mult_fetal_lipids * (preg * fetal_weight * fetal_fat_frac + 0.001)

    # =====================================================================
    # 6. Rates (ug/h) and the single-state mass balance. The two lipid pools
    #    share one concentration c_lipid (= C_mother = C_fetus), so the state
    #    `body` is the TOTAL lipid-phase burden over the combined pool
    #    maternal_lipids + fetal_lipids. Intake scales with body weight;
    #    elimination (acslX ELIMINATION = kel * A_MOTHER) acts only on the
    #    maternal share of the burden. The maternal and fetal amounts are
    #    recovered by partitioning `body` by lipid mass.
    # =====================================================================
    kel <- log(2) / (half_life_yr * 8760)          # elimination rate (1/h)
    rao <- bw * dose_pcb153_daily / 24                            # intake rate (ug/h)

    v_total <- maternal_lipids + fetal_lipids        # combined lipid pool (kg)
    c_lipid <- body / v_total                        # common lipid concentration (ug/kg lipid)
    frac_maternal <- maternal_lipids / v_total       # maternal share of the burden

    d/dt(body) <- rao - kel * body * frac_maternal
    d/dt(a_intake) <- rao                            # cumulative intake (mass-balance check)
    d/dt(a_elim) <- kel * body * frac_maternal       # cumulative elimination (mass-balance check)

    body(0) <- 0

    mother_amt <- body * frac_maternal               # PCB-153 in maternal lipids (ug)
    fetus_amt <- body * (1 - frac_maternal)          # PCB-153 in fetal lipids (ug)

    # =====================================================================
    # 7. Outputs. Cc is maternal plasma PCB-153 (ug/L), the quantity compared
    #    with measurements (Figure 3) and used in the birth-weight regressions
    #    (Table 2). Lipid-basis concentrations are converted to plasma by
    #    plasma_lipid (g/L) / 1000 (ug/kg lipid -> ug/g lipid -> ug/L).
    # =====================================================================
    Cc <- (c_lipid / 1000) * maternal_plasma_lipids        # maternal plasma (ug/L)
    Cmaternal_plasma <- Cc                                  # alias
    Ccord_plasma <- (c_lipid / 1000) * cord_plasma_lipids  # cord plasma at delivery (ug/L)
    Cmaternal_lipid <- c_lipid                             # ug/kg lipid (Figure 2C)
    Cfetal_lipid <- c_lipid * sw_conc                      # ug/kg lipid; 0 before conception (Figure 2C)
    MaternalLipids <- maternal_lipids                      # kg (Figure 2B)
    FetalLipids <- preg * fetal_lipids                     # kg; 0 outside pregnancy (Figure 2B)
    MaternalPlasmaLipids <- maternal_plasma_lipids         # g/L (Figure 2D)
    MotherAmt <- mother_amt                                # ug
    FetusAmt <- fetus_amt                                  # ug
    BW <- bw                                                # maternal basal body weight (kg)
    AGEyr <- age                                            # age (years)
    GestWeeks <- fetal_age * 52.1775                        # gestational weeks (years -> weeks)
    # Mass balance: cumulative intake = body burden + cumulative elimination.
    MassBalance <- a_intake - (body + a_elim)
  })
}
