Verner_2013_pop_breastfeeding <- function() {
  description <- paste(
    "Toxicokinetic (two-compartment lipid, maternal-child; original",
    "implementation in acslX). Blood levels of a lipophilic persistent",
    "organic pollutant (POP) in a child from birth to 45 months of age,",
    "driven by prenatal placental transfer and postnatal breast-feeding",
    "(Verner et al. 2013). This is the SIMPLIFIED lipid-only model the",
    "authors built to replace the complex whole-body infant PBPK model of",
    "Verner et al. 2009 (shipped separately as",
    "Verner_2009_persistentOrganicPollutants_infant) for use in epidemiologic",
    "studies. POPs partition almost exclusively in lipids, so the mother and",
    "the child are each reduced to a single lipid pool. During pregnancy the",
    "two pools exchange across the placenta fast enough to keep their lipid",
    "concentrations equal (homogeneous distribution); the acslX code enforces",
    "that with a fast bidirectional transfer (MOTHER_FETUS_TRANSFER = C_mother,",
    "FETUS_MOTHER_TRANSFER = C_child, implicit rate 1). Taken literally with",
    "the 0.001-kg fetal-lipid floor that device is unsolvably stiff, so it is",
    "encoded here in its instantaneous-equilibrium limit as a fast",
    "volume-scaled exchange (time constant bounded, independent of the pool",
    "volume) that holds C_child == C_mother through gestation. After delivery",
    "the placenta closes and the two pools are coupled only by breast milk:",
    "the child ingests a body-weight- and age-dependent milk volume (Eqs 2-3)",
    "at the mother's lipid concentration times the age-dependent milk lipid",
    "content (Eq 4). Model time is HOURS SINCE THE MOTHER'S BIRTH, so age",
    "(years) = time/8760 drives the maternal and child body-weight,",
    "body-fat-fraction, fetal-weight and milk profiles (piecewise-linear",
    "interpolation tables from the acslX code). Exposure is a constant daily",
    "oral intake (ug/kg/day) into the maternal pool; elimination is",
    "first-order from each pool with a compound-specific half-life (11",
    "congeners, default PCB-153 14.4 y). Deterministic typical-value model (no",
    "IIV, no residual error): the paper runs Monte Carlo over the physiologic",
    "input distributions and validates children's simulated blood levels",
    "against two longitudinal birth cohorts (Inuit, Slovak), not nlmixr2",
    "random effects."
  )
  reference <- paste(
    "Verner MA, Sonneborn D, Lancz K, Muckle G, Ayotte P, Dewailly E, Kocan A,",
    "Palkovicova L, Trnovec T, Haddad S, Hertz-Picciotto I, Eggesbo M. (2013).",
    "Toxicokinetic modeling of persistent organic pollutant levels in blood",
    "from birth to 45 months of age in longitudinal birth cohort studies.",
    "Environ Health Perspect 121(1):131-137. doi:10.1289/ehp.1205552. PMCID",
    "PMC3553439. Model equations, interpolation tables, half-lives and",
    "parameter values transcribed from the published acslX model code (CSL",
    "and M files, Supplemental Material); milk-intake and milk-lipid",
    "regressions (Eqs 2-4), elimination half-lives and input distributions",
    "from the main-text Methods and Table 1. The maternal physiology and milk",
    "regressions derive from Verner MA et al. (2008) Environ Health Perspect",
    "116:886-892 and Verner MA et al. (2009) Environ Health Perspect",
    "117:481-487; the elimination half-lives from Ritter et al. (2011), Wolff",
    "et al. (2000), Smith (1999) and To-Figueras et al. (2000)."
  )
  vignette <- "Verner_2013_pop_breastfeeding"

  paper_specific_parameters <- c(
    "age_delivery",
    "age_child_weight_1",
    "age_child_weight_2",
    "age_child_weight_3",
    "age_postpartum_weight_1",
    "age_postpartum_weight_2",
    "birthweight",
    "child_weight_1",
    "child_weight_2",
    "child_weight_3",
    "dose_pop_daily",
    "duration_excl_breastfeeding",
    "duration_total_breastfeeding",
    "fraction_bf",
    "gestational_age",
    "half_life_yr",
    "postpartum_weight_1",
    "postpartum_weight_2",
    "prepregnancy_bw",
    "weight_gain_pregnancy"
  )

  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/kg",
    amount = "ug",
    weight = "kg"
  )

  paper_specific_compartments <- c(
    "maternal",
    "child",
    "a_intake",
    "a_elim"
  )

  compartmentData <- list(
    maternal = list(analyte = "POP", units = "ug", specimen = "tissue", verified = TRUE),
    child = list(analyte = "POP", units = "ug", specimen = "tissue", verified = TRUE),
    a_intake = list(analyte = "POP", units = "ug", specimen = "not applicable", verified = TRUE),
    a_elim = list(analyte = "POP", units = "ug", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 2L,
    age_range = paste(
      "Child birth to 45 months (validation ages 6, 16 and 45 months); mother",
      "simulated over her whole life to delivery (Table 1 delivery age: Inuit",
      "25, Slovak 26 years)."
    ),
    weight_range = paste(
      "Driven by 50th-percentile maternal and child growth curves adjusted to",
      "individual pre-pregnancy, birth and measured child weights. Table 1:",
      "pre-pregnancy 71.2 kg (Inuit) / 60.2 kg (Slovak); birth weight 3.5 /",
      "3.4 kg; child weight at 6 months 9.6 / 7.9 kg."
    ),
    sex_female_pct = 50,
    disease_state = "healthy children; lifetime maternal environmental POP exposure, prenatal and lactational child exposure",
    dose_range = paste(
      "No dose records. Constant daily maternal oral intake (ug/kg/day),",
      "back-calculated per individual so the simulated maternal lipid level at",
      "the sampling age matches the measured maternal blood, cord blood or",
      "breast-milk POP level (the system is linear in dose)."
    ),
    regions = paste(
      "Two longitudinal birth cohorts: Inuit mother-child dyads from Nunavik",
      "(Northern Quebec, Canada; Muckle et al. 2001; n = 160) and a Slovak",
      "cohort from Michalovce and Svidnik/Stropkov (Hertz-Picciotto et al.",
      "2003; n = 795)."
    ),
    notes = paste(
      "NO SUBJECTS WERE FITTED. Forward toxicokinetic simulation tool to",
      "estimate children's blood POP profiles for epidemiologic exposure",
      "windows. Variability is introduced by Monte Carlo sampling of the",
      "physiologic inputs (an eFAST global sensitivity analysis found",
      "breast-feeding duration, maternal weight gain/loss and birth weight the",
      "most influential), not by nlmixr2 random effects. Eleven congeners are",
      "selected by half-life: PCB-52, -105, -118, -138, -153 (default), -170,",
      "-180, -187, p,p'-DDE, p,p'-DDT and HCB."
    )
  )

  ini({
    # =====================================================================
    # Every value here is a recoded literature constant (acslX CONSTANT block
    # and model script) or an individual physiologic input; nothing was
    # estimated, so every parameter is fixed(). Override through
    # rxSolve(params=) to simulate another individual or compound. Sources:
    # Verner et al. 2013 Supplemental Material (acslX CSL/M files) and
    # main-text Methods / Table 1. The default individual is the acslX
    # distributed example dyad (ID 2005).
    # =====================================================================

    # --- Compound-specific elimination half-life (default = PCB-153) ------
    # acslX HALF_LIFE_* (hours) / 8760 = years. Switch compound through
    # rxSolve(params = c(half_life_yr = ...)):
    #   PCB-52    2.6  (22776 h)    PCB-170  15.5 (135780 h)
    #   PCB-105   5.2  (45552 h)    PCB-180  11.5 (100740 h)
    #   PCB-118   9.3  (81468 h)    PCB-187  10.5 (91980 h)
    #   PCB-138  10.8  (94608 h)    p,p'-DDE 13.0 (113880 h)
    #   PCB-153  14.4  (126144 h)   p,p'-DDT  5.0 (43800 h)   <- default PCB-153
    #                               HCB       6.0 (52560 h)
    half_life_yr <- fixed(14.4) ; label("Elimination half-life (year)") # acslX HALF_LIFE_PCB153 = 126144 h = 14.4 y (Ritter et al. 2011)

    # --- Exposure ---------------------------------------------------------
    # Daily maternal oral intake per kg body weight. The acslX script
    # back-calculates this per individual (DOSE = POP_LEVEL*0.01/level_at_0.01)
    # because the system is linear in dose; the default is the script's
    # starting dose.
    dose_pop_daily <- fixed(0.01) ; label("Daily maternal oral intake; per kg body weight (ug/kg/day)") # acslX DOSE (back-solved per individual)

    # --- Child sex --------------------------------------------------------
    sexf_infant <- fixed(0) ; label("Child sex; 1 = female, 0 = male (unitless)") # acslX SEX = 1 (male); encoded as SEXF (1 = female)

    # --- Individual maternal physiology (acslX CONSTANT block) ------------
    age_delivery <- fixed(25.634) ; label("Age of mother at delivery (year)")                 # acslX AGE_delivery = 25.634
    prepregnancy_bw <- fixed(61.0) ; label("Pre-pregnancy body weight (kg)")                  # acslX PREPREGNANCY_BW = 61.0
    weight_gain_pregnancy <- fixed(12.5) ; label("Weight gain at end of pregnancy (kg)")      # acslX WEIGHT_GAIN_PREGNANCY = 12.5
    postpartum_weight_1 <- fixed(63.0) ; label("Maternal weight at first postpartum weighing (kg)")  # acslX POSTPARTUM_WEIGHT_1 = 63.0
    postpartum_weight_2 <- fixed(62.0) ; label("Maternal weight at second postpartum weighing (kg)") # acslX POSTPARTUM_WEIGHT_2 = 62.0
    age_postpartum_weight_1 <- fixed(26.134) ; label("Maternal age at first postpartum weighing (year)")  # acslX AGE_POSTPARTUM_WEIGHT_1 = 26.134
    age_postpartum_weight_2 <- fixed(26.634) ; label("Maternal age at second postpartum weighing (year)") # acslX AGE_POSTPARTUM_WEIGHT_2 = 26.634

    # --- Individual child physiology (acslX CONSTANT block) ---------------
    gestational_age <- fixed(0.76) ; label("Gestational age at birth (year)")                 # acslX GESTATIONAL_AGE = 0.76
    birthweight <- fixed(3.3) ; label("Child birth weight (kg)")                              # acslX BIRTHWEIGHT = 3.3
    child_weight_1 <- fixed(7.75) ; label("Child weight at first measurement (kg)")           # acslX CHILD_WEIGHT_1 = 7.75
    child_weight_2 <- fixed(12.6) ; label("Child weight at second measurement (kg)")          # acslX CHILD_WEIGHT_2 = 12.6
    child_weight_3 <- fixed(18.2) ; label("Child weight at third measurement (kg)")           # acslX CHILD_WEIGHT_3 = 18.2
    age_child_weight_1 <- fixed(0.521) ; label("Child age at first weight measurement (year)")  # acslX AGE_CHILD_WEIGHT_1 = 0.521
    age_child_weight_2 <- fixed(1.333) ; label("Child age at second weight measurement (year)") # acslX AGE_CHILD_WEIGHT_2 = 1.333
    age_child_weight_3 <- fixed(4.246) ; label("Child age at third weight measurement (year)")  # acslX AGE_CHILD_WEIGHT_3 = 4.246

    # --- Breast-feeding (acslX CONSTANT block) ----------------------------
    duration_excl_breastfeeding <- fixed(0.5) ; label("Duration of exclusive breast-feeding (year)")  # acslX DURATION_EXCL_Breastfeeding = 0.5
    duration_total_breastfeeding <- fixed(0.5) ; label("Total duration of breast-feeding (year)")     # acslX DURATION_TOTAL_Breastfeeding = 0.5
    fraction_bf <- fixed(0.5) ; label("Fraction of food intake from breast milk during partial breast-feeding (unitless)") # acslX FRACTION_BF_*m = 0.5 (single value, Methods)

    # =====================================================================
    # No IIV and no residual error (deterministic forward-simulation tool).
    # =====================================================================
  })

  model({
    # =====================================================================
    # 1. Master clock and life-stage switches. Age (years) = time/8760;
    #    conception is gestational_age before delivery; child age is measured
    #    from delivery. The acslX discrete events set SWITCH_CONCEPTION at
    #    conception and SWITCH_DELIVERY at delivery; preg = SWITCH_CONCEPTION
    #    - SWITCH_DELIVERY is 1 during pregnancy.
    # =====================================================================
    age <- time / 8760                               # mother's age (years)
    age_conception <- age_delivery - gestational_age
    sw_conc <- (age >= age_conception)
    sw_del <- (age >= age_delivery)
    preg <- sw_conc - sw_del                          # 1 during pregnancy, else 0
    fetal_age <- sw_conc * (age - age_conception)     # years since conception
    age_child <- sw_del * (age - age_delivery)        # years since delivery (0 before)

    # Postpartum-weighing and child-weight-measurement switches.
    sw_pp1 <- (age >= age_postpartum_weight_1)
    sw_pp2 <- (age >= age_postpartum_weight_2)
    sw_w1 <- (age_child >= age_child_weight_1) * sw_del
    sw_w2 <- (age_child >= age_child_weight_2) * sw_del
    sw_w3 <- (age_child >= age_child_weight_3) * sw_del

    # =====================================================================
    # 2. Maternal basal body weight (kg), acslX table_bw_mother, with the
    #    Diff_profile offset so BW reaches prepregnancy_bw at conception and
    #    holds that offset afterwards. "Basal" excludes pregnancy weight
    #    change, which enters the lipid pool separately (step 4).
    # =====================================================================
    bw_tab <- 3.4 +
      (7.2 - 3.4) * min(1, max(0, (age - 0.0) / (0.5 - 0.0))) +
      (9.5 - 7.2) * min(1, max(0, (age - 0.5) / (1.0 - 0.5))) +
      (12.1 - 9.5) * min(1, max(0, (age - 1.0) / (2.0 - 1.0))) +
      (18.0 - 12.1) * min(1, max(0, (age - 2.0) / (5.0 - 2.0))) +
      (33.0 - 18.0) * min(1, max(0, (age - 5.0) / (10.0 - 5.0))) +
      (46.0 - 33.0) * min(1, max(0, (age - 10.0) / (13.0 - 10.0))) +
      (54.0 - 46.0) * min(1, max(0, (age - 13.0) / (16.0 - 13.0))) +
      (58.0 - 54.0) * min(1, max(0, (age - 16.0) / (20.0 - 16.0)))
    bw_tab_conc <- 3.4 +
      (7.2 - 3.4) * min(1, max(0, (age_conception - 0.0) / (0.5 - 0.0))) +
      (9.5 - 7.2) * min(1, max(0, (age_conception - 0.5) / (1.0 - 0.5))) +
      (12.1 - 9.5) * min(1, max(0, (age_conception - 1.0) / (2.0 - 1.0))) +
      (18.0 - 12.1) * min(1, max(0, (age_conception - 2.0) / (5.0 - 2.0))) +
      (33.0 - 18.0) * min(1, max(0, (age_conception - 5.0) / (10.0 - 5.0))) +
      (46.0 - 33.0) * min(1, max(0, (age_conception - 10.0) / (13.0 - 10.0))) +
      (54.0 - 46.0) * min(1, max(0, (age_conception - 13.0) / (16.0 - 13.0))) +
      (58.0 - 54.0) * min(1, max(0, (age_conception - 16.0) / (20.0 - 16.0)))
    bw_delta <- prepregnancy_bw - bw_tab_conc
    # Before conception the offset ramps 0 -> bw_delta; after, it is held.
    bw <- bw_tab + bw_delta * min(1, max(0, age / age_conception))

    # =====================================================================
    # 3. Maternal body-fat fraction (acslX bodyfat_mother table).
    # =====================================================================
    bodyfat_mom <- 0.15 +
      (0.16 - 0.15) * min(1, max(0, (age - 0.0) / (0.08 - 0.0))) +
      (0.21 - 0.16) * min(1, max(0, (age - 0.08) / (0.17 - 0.08))) +
      (0.24 - 0.21) * min(1, max(0, (age - 0.17) / (0.25 - 0.17))) +
      (0.25 - 0.24) * min(1, max(0, (age - 0.25) / (0.33 - 0.25))) +
      (0.26 - 0.25) * min(1, max(0, (age - 0.33) / (0.5 - 0.33))) +
      (0.24 - 0.26) * min(1, max(0, (age - 0.5) / (1.0 - 0.5))) +
      (0.20 - 0.24) * min(1, max(0, (age - 1.0) / (2.0 - 1.0))) +
      (0.17 - 0.20) * min(1, max(0, (age - 2.0) / (4.0 - 2.0))) +
      (0.16 - 0.17) * min(1, max(0, (age - 4.0) / (6.0 - 4.0))) +
      (0.17 - 0.16) * min(1, max(0, (age - 6.0) / (8.0 - 6.0))) +
      (0.19 - 0.17) * min(1, max(0, (age - 8.0) / (10.0 - 8.0))) +
      (0.23 - 0.19) * min(1, max(0, (age - 10.0) / (12.0 - 10.0))) +
      (0.26 - 0.23) * min(1, max(0, (age - 12.0) / (16.0 - 12.0))) +
      (0.29 - 0.26) * min(1, max(0, (age - 16.0) / (29.0 - 16.0))) +
      (0.31 - 0.29) * min(1, max(0, (age - 29.0) / (39.0 - 29.0))) +
      (0.41 - 0.31) * min(1, max(0, (age - 39.0) / (69.0 - 39.0)))

    # =====================================================================
    # 4. Maternal lipid volume (kg): basal (BW * fat fraction) plus the
    #    pregnancy lipid gain ramp (SLOPE_GAIN_PREGNANCY) and the postpartum
    #    loss ramp (SLOPE_LOSS_POSTPARTUM). The pregnancy fat gain is
    #    0.75*(weight gain - birth weight - 5.8 kg lean) (acslX).
    # =====================================================================
    fat_gain_preg <- 0.75 * (weight_gain_pregnancy - birthweight - 5.8)
    slope_gain_preg <- preg * (fat_gain_preg * (age - age_conception) / gestational_age)

    fat_pp1 <- postpartum_weight_1 - prepregnancy_bw   # fat above pre-pregnancy at weighing 1
    fat_pp2 <- postpartum_weight_2 - prepregnancy_bw   # fat above pre-pregnancy at weighing 2
    slope_loss_pp <-
      (sw_del - sw_pp1) * (fat_gain_preg - (fat_gain_preg - fat_pp1) *
        (age - age_delivery) / (age_postpartum_weight_1 - age_delivery)) +
      (sw_pp1 - sw_pp2) * (fat_pp1 - (fat_pp1 - fat_pp2) *
        (age - age_postpartum_weight_1) / (age_postpartum_weight_2 - age_postpartum_weight_1)) +
      sw_pp2 * fat_pp2

    vol_fat_mother <- bw * bodyfat_mom + slope_gain_preg + slope_loss_pp

    # =====================================================================
    # 5. Fetal weight (kg). acslX table_fetal_weight is a normal growth curve
    #    scaled so the fetus reaches birthweight at the gestational age of
    #    birth.
    # =====================================================================
    fw_tab <- 0.0 +
      (0.26 - 0.0) * min(1, max(0, (fetal_age - 0.217) / (0.353 - 0.217))) +
      (0.69 - 0.26) * min(1, max(0, (fetal_age - 0.353) / (0.463 - 0.353))) +
      (1.25 - 0.69) * min(1, max(0, (fetal_age - 0.463) / (0.551 - 0.463))) +
      (2.02 - 1.25) * min(1, max(0, (fetal_age - 0.551) / (0.639 - 0.551))) +
      (3.28 - 2.02) * min(1, max(0, (fetal_age - 0.639) / (0.768 - 0.639)))
    fw_ga <- 0.0 +
      (0.26 - 0.0) * min(1, max(0, (gestational_age - 0.217) / (0.353 - 0.217))) +
      (0.69 - 0.26) * min(1, max(0, (gestational_age - 0.353) / (0.463 - 0.353))) +
      (1.25 - 0.69) * min(1, max(0, (gestational_age - 0.463) / (0.551 - 0.463))) +
      (2.02 - 1.25) * min(1, max(0, (gestational_age - 0.551) / (0.639 - 0.551))) +
      (3.28 - 2.02) * min(1, max(0, (gestational_age - 0.639) / (0.768 - 0.639)))
    fetal_weight <- preg * (birthweight / (fw_ga + 1e-8)) * fw_tab

    # =====================================================================
    # 6. Child body weight (kg): 50th-percentile curve (sex-selected, acslX
    #    table_bw_males / table_bw_females) adjusted by Diff_profile_child so
    #    it passes through birth weight and the three measured child weights
    #    (piecewise-linear in the offset = measured - normal).
    # =====================================================================
    # Normal 50th-percentile curve at the current child age (females share the
    # maternal table; males differ).
    bwf_child <- 3.4 +
      (7.2 - 3.4) * min(1, max(0, (age_child - 0.0) / (0.5 - 0.0))) +
      (9.5 - 7.2) * min(1, max(0, (age_child - 0.5) / (1.0 - 0.5))) +
      (12.1 - 9.5) * min(1, max(0, (age_child - 1.0) / (2.0 - 1.0))) +
      (18.0 - 12.1) * min(1, max(0, (age_child - 2.0) / (5.0 - 2.0))) +
      (33.0 - 18.0) * min(1, max(0, (age_child - 5.0) / (10.0 - 5.0)))
    bwm_child <- 3.5 +
      (7.8 - 3.5) * min(1, max(0, (age_child - 0.0) / (0.5 - 0.0))) +
      (10.3 - 7.8) * min(1, max(0, (age_child - 0.5) / (1.0 - 0.5))) +
      (12.7 - 10.3) * min(1, max(0, (age_child - 1.0) / (2.0 - 1.0))) +
      (18.0 - 12.7) * min(1, max(0, (age_child - 2.0) / (5.0 - 2.0))) +
      (32.0 - 18.0) * min(1, max(0, (age_child - 5.0) / (10.0 - 5.0)))
    norm_bw_child <- sexf_infant * bwf_child + (1 - sexf_infant) * bwm_child

    # Normal curve evaluated at each weight-measurement age (for the offsets).
    bwf_w1 <- 3.4 +
      (7.2 - 3.4) * min(1, max(0, (age_child_weight_1 - 0.0) / (0.5 - 0.0))) +
      (9.5 - 7.2) * min(1, max(0, (age_child_weight_1 - 0.5) / (1.0 - 0.5))) +
      (12.1 - 9.5) * min(1, max(0, (age_child_weight_1 - 1.0) / (2.0 - 1.0))) +
      (18.0 - 12.1) * min(1, max(0, (age_child_weight_1 - 2.0) / (5.0 - 2.0))) +
      (33.0 - 18.0) * min(1, max(0, (age_child_weight_1 - 5.0) / (10.0 - 5.0)))
    bwm_w1 <- 3.5 +
      (7.8 - 3.5) * min(1, max(0, (age_child_weight_1 - 0.0) / (0.5 - 0.0))) +
      (10.3 - 7.8) * min(1, max(0, (age_child_weight_1 - 0.5) / (1.0 - 0.5))) +
      (12.7 - 10.3) * min(1, max(0, (age_child_weight_1 - 1.0) / (2.0 - 1.0))) +
      (18.0 - 12.7) * min(1, max(0, (age_child_weight_1 - 2.0) / (5.0 - 2.0))) +
      (32.0 - 18.0) * min(1, max(0, (age_child_weight_1 - 5.0) / (10.0 - 5.0)))
    bwf_w2 <- 3.4 +
      (7.2 - 3.4) * min(1, max(0, (age_child_weight_2 - 0.0) / (0.5 - 0.0))) +
      (9.5 - 7.2) * min(1, max(0, (age_child_weight_2 - 0.5) / (1.0 - 0.5))) +
      (12.1 - 9.5) * min(1, max(0, (age_child_weight_2 - 1.0) / (2.0 - 1.0))) +
      (18.0 - 12.1) * min(1, max(0, (age_child_weight_2 - 2.0) / (5.0 - 2.0))) +
      (33.0 - 18.0) * min(1, max(0, (age_child_weight_2 - 5.0) / (10.0 - 5.0)))
    bwm_w2 <- 3.5 +
      (7.8 - 3.5) * min(1, max(0, (age_child_weight_2 - 0.0) / (0.5 - 0.0))) +
      (10.3 - 7.8) * min(1, max(0, (age_child_weight_2 - 0.5) / (1.0 - 0.5))) +
      (12.7 - 10.3) * min(1, max(0, (age_child_weight_2 - 1.0) / (2.0 - 1.0))) +
      (18.0 - 12.7) * min(1, max(0, (age_child_weight_2 - 2.0) / (5.0 - 2.0))) +
      (32.0 - 18.0) * min(1, max(0, (age_child_weight_2 - 5.0) / (10.0 - 5.0)))
    bwf_w3 <- 3.4 +
      (7.2 - 3.4) * min(1, max(0, (age_child_weight_3 - 0.0) / (0.5 - 0.0))) +
      (9.5 - 7.2) * min(1, max(0, (age_child_weight_3 - 0.5) / (1.0 - 0.5))) +
      (12.1 - 9.5) * min(1, max(0, (age_child_weight_3 - 1.0) / (2.0 - 1.0))) +
      (18.0 - 12.1) * min(1, max(0, (age_child_weight_3 - 2.0) / (5.0 - 2.0))) +
      (33.0 - 18.0) * min(1, max(0, (age_child_weight_3 - 5.0) / (10.0 - 5.0)))
    bwm_w3 <- 3.5 +
      (7.8 - 3.5) * min(1, max(0, (age_child_weight_3 - 0.0) / (0.5 - 0.0))) +
      (10.3 - 7.8) * min(1, max(0, (age_child_weight_3 - 0.5) / (1.0 - 0.5))) +
      (12.7 - 10.3) * min(1, max(0, (age_child_weight_3 - 1.0) / (2.0 - 1.0))) +
      (18.0 - 12.7) * min(1, max(0, (age_child_weight_3 - 2.0) / (5.0 - 2.0))) +
      (32.0 - 18.0) * min(1, max(0, (age_child_weight_3 - 5.0) / (10.0 - 5.0)))

    diff_norm_birth <- birthweight - (sexf_infant * 3.4 + (1 - sexf_infant) * 3.5)
    diff_norm_w1 <- child_weight_1 - (sexf_infant * bwf_w1 + (1 - sexf_infant) * bwm_w1)
    diff_norm_w2 <- child_weight_2 - (sexf_infant * bwf_w2 + (1 - sexf_infant) * bwm_w2)
    diff_norm_w3 <- child_weight_3 - (sexf_infant * bwf_w3 + (1 - sexf_infant) * bwm_w3)

    diff_profile_child <-
      (sw_del - sw_w1) * (diff_norm_birth + age_child *
        (diff_norm_w1 - diff_norm_birth) / age_child_weight_1) +
      (sw_w1 - sw_w2) * (diff_norm_w1 + (age_child - age_child_weight_1) *
        (diff_norm_w2 - diff_norm_w1) / (age_child_weight_2 - age_child_weight_1)) +
      (sw_w2 - sw_w3) * (diff_norm_w2 + (age_child - age_child_weight_2) *
        (diff_norm_w3 - diff_norm_w2) / (age_child_weight_3 - age_child_weight_2)) +
      sw_w3 * diff_norm_w3
    bw_child <- diff_profile_child + norm_bw_child

    # =====================================================================
    # 7. Child body-fat fraction (acslX bodyfat_females / bodyfat_males;
    #    females share the maternal table). Only postnatal ages are reached.
    # =====================================================================
    bodyfat_f <- 0.15 +
      (0.16 - 0.15) * min(1, max(0, (age_child - 0.0) / (0.08 - 0.0))) +
      (0.21 - 0.16) * min(1, max(0, (age_child - 0.08) / (0.17 - 0.08))) +
      (0.24 - 0.21) * min(1, max(0, (age_child - 0.17) / (0.25 - 0.17))) +
      (0.25 - 0.24) * min(1, max(0, (age_child - 0.25) / (0.33 - 0.25))) +
      (0.26 - 0.25) * min(1, max(0, (age_child - 0.33) / (0.5 - 0.33))) +
      (0.24 - 0.26) * min(1, max(0, (age_child - 0.5) / (1.0 - 0.5))) +
      (0.20 - 0.24) * min(1, max(0, (age_child - 1.0) / (2.0 - 1.0))) +
      (0.17 - 0.20) * min(1, max(0, (age_child - 2.0) / (4.0 - 2.0))) +
      (0.16 - 0.17) * min(1, max(0, (age_child - 4.0) / (6.0 - 4.0)))
    bodyfat_m <- 0.14 +
      (0.15 - 0.14) * min(1, max(0, (age_child - 0.0) / (0.08 - 0.0))) +
      (0.19 - 0.15) * min(1, max(0, (age_child - 0.08) / (0.17 - 0.08))) +
      (0.23 - 0.19) * min(1, max(0, (age_child - 0.17) / (0.25 - 0.17))) +
      (0.25 - 0.23) * min(1, max(0, (age_child - 0.25) / (0.33 - 0.25))) +
      (0.25 - 0.25) * min(1, max(0, (age_child - 0.33) / (0.5 - 0.33))) +
      (0.23 - 0.25) * min(1, max(0, (age_child - 0.5) / (1.0 - 0.5))) +
      (0.20 - 0.23) * min(1, max(0, (age_child - 1.0) / (2.0 - 1.0))) +
      (0.16 - 0.20) * min(1, max(0, (age_child - 2.0) / (4.0 - 2.0))) +
      (0.14 - 0.16) * min(1, max(0, (age_child - 4.0) / (6.0 - 4.0)))
    bodyfat_child <- sexf_infant * bodyfat_f + (1 - sexf_infant) * bodyfat_m

    # =====================================================================
    # 8. Child lipid volume (kg): fetal lipids during pregnancy, child lipids
    #    after delivery, plus the 0.001-kg floor (acslX). Fetal fat fraction
    #    is 0.15 female / 0.14 male. The fetal and postnatal volumes agree at
    #    delivery, so C_child is continuous.
    # =====================================================================
    fetal_fat_frac <- sexf_infant * 0.15 + (1 - sexf_infant) * 0.14
    vol_fat_child <- preg * fetal_weight * fetal_fat_frac +
      sw_del * (bw_child * bodyfat_child) + 0.001

    # =====================================================================
    # 9. Breast milk intake. Milk volume (L/h): per-kg during exclusive
    #    0-12 months (Eq 2), absolute from the Kent 12-24 month curve (Eq 3,
    #    acslX form /24). Milk lipid fraction (kg/L): Eq 4. During partial
    #    breast-feeding (end-exclusive to end-total) the volume is scaled by
    #    fraction_bf.
    # =====================================================================
    sw_child_12m <- (age_child >= 1.0) * sw_del
    sw_child_24m <- (age_child >= 2.0) * sw_del
    sw_endexcl <- (age_child >= duration_excl_breastfeeding) * sw_del
    sw_endtotal <- (age_child >= duration_total_breastfeeding) * sw_del
    bf_on <- (duration_total_breastfeeding > 0)

    vol_milk_0_12 <- max(0, bw_child * (-0.0024 * age_child + 0.0063))  # Eq 2 (L/h, per kg)
    vol_milk_12_24 <- max(0, (-0.2049 * age_child + 0.4508) / 24)       # Eq 3 (L/h, Kent 1999)
    vol_milk_base <- (1 - sw_child_12m) * vol_milk_0_12 +
      (sw_child_12m - sw_child_24m) * vol_milk_12_24
    vol_milk <- (sw_del - sw_endexcl) * vol_milk_base +
      (sw_endexcl - sw_endtotal) * fraction_bf * vol_milk_base

    frac_lipids_milk <- (sw_del - sw_endtotal) *
      (0.0034 * log(max(0.00001, age - age_delivery)) + 0.0414)         # Eq 4 (kg lipid/L milk)
    rate_milk_lipids <- bf_on * vol_milk * frac_lipids_milk             # kg lipid/h

    # =====================================================================
    # 10. Rates (ug/h) and the two-pool mass balance. C = amount / lipid
    #     volume (ug/kg lipid). Maternal intake scales with body weight.
    #     Placental exchange (pregnancy only) is the instantaneous-equilibrium
    #     limit of the acslX fast transfer: a volume-scaled relaxation with a
    #     bounded time constant 1/rate_placenta that holds C_child == C_mother
    #     without the artificial stiffness of the literal rate-1 device.
    #     Breast milk removes POP from the mother at her lipid concentration
    #     and delivers it to the child. Child elimination acts only after
    #     delivery (the fetus does not eliminate).
    # =====================================================================
    kel <- log(2) / (half_life_yr * 8760)             # elimination rate (1/h)
    rate_placenta <- 10.0                             # placental equilibration rate (1/h); bounded-stiffness equilibrium device (C_child == C_mother to <0.2% through gestation)

    c_mother <- maternal / vol_fat_mother
    c_child <- child / vol_fat_child

    rao <- bw * dose_pop_daily / 24                              # maternal intake rate (ug/h)
    elim_mother <- kel * maternal                      # ug/h
    elim_child <- sw_del * kel * child                 # ug/h (after delivery only)
    placental_net <- preg * rate_placenta * (c_mother - c_child) * vol_fat_child # mother -> child (ug/h)
    milk_transfer <- c_mother * rate_milk_lipids        # mother -> child via milk (ug/h)

    d/dt(maternal) <- rao - elim_mother - placental_net - milk_transfer
    d/dt(child) <- placental_net + milk_transfer - elim_child
    d/dt(a_intake) <- rao                              # cumulative maternal intake (mass-balance check)
    d/dt(a_elim) <- elim_mother + elim_child           # cumulative elimination (mass-balance check)

    maternal(0) <- 0
    child(0) <- 0

    # =====================================================================
    # 11. Outputs. Cc is the child blood lipid-adjusted POP concentration
    #     (ug/kg lipid = ng/g lipid), the quantity validated against the two
    #     cohorts (Table 3, Figures 3-4). Maternal lipid concentration and
    #     amounts are provided for diagnostics and mass balance.
    # =====================================================================
    Cc <- c_child                                      # child blood POP (ug/kg lipid)
    Cchild_lipid <- c_child                            # alias (ug/kg lipid)
    Cmother_lipid <- c_mother                          # maternal lipid POP (ug/kg lipid)
    MaternalAmt <- maternal                            # ug
    ChildAmt <- child                                  # ug
    VolFatMother <- vol_fat_mother                     # kg
    VolFatChild <- vol_fat_child                       # kg
    BWmother <- bw                                     # maternal basal body weight (kg)
    BWchild <- sw_del * bw_child                       # child body weight (kg); 0 before delivery
    AGEyr <- age                                       # mother's age (years)
    AGEchild <- age_child                              # child age (years)
    MilkTransfer <- milk_transfer                      # breast-milk POP intake rate (ug/h)
    # Mass balance: cumulative intake = body burden + cumulative elimination.
    MassBalance <- a_intake - (maternal + child + a_elim)
  })
}
