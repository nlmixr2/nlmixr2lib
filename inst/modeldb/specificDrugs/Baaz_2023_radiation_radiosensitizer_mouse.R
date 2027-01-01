Baaz_2023_radiation_radiosensitizer_mouse <- function() {
  # Preclinical (mouse FaDu xenograft) long-term tumor growth and kill model for
  # fractionated ionizing radiation combined with one of three anonymized ATM
  # inhibitors (Rs1, Rs2, Rs3) acting as radiosensitizers. The structure is the
  # Cardilin 2019 long-term model (also in this library): exponential growth of
  # a proliferating pool V1 that feeds a three-stage natural-death transit chain
  # V2-V4; an instantaneous linear-quadratic (LQ) transfer of proliferating
  # cells at each fraction into a lethally irradiated pool U1 that divides once
  # more into U2 before dying; and a permanent growth inhibition by the
  # accumulated radiation dose. Baaz 2023 replaces the exponential inhibition
  # with a LINEAR one (selected by AIC), drives both radiosensitizer effects by
  # the observed mean Cmax of each treatment group instead of a PK model, and
  # adds study-specific typical values of gamma and V0 for three pooled
  # xenograft studies.
  description <- paste(
    "Preclinical (mouse, FaDu head-and-neck xenograft).",
    "Long-term tumor growth, regrowth and eradication model for fractionated",
    "radiation combined with one of three anonymized ATM-inhibitor",
    "radiosensitizers (Rs1-Rs3): exponential growth, a three-stage",
    "natural-death transit chain, linear-quadratic radiation kill into a",
    "one-more-division irradiated chain, and a linear growth inhibition by the",
    "accumulated radiation dose, both radiation effects enhanced by the",
    "radiosensitizer's observed group-mean Cmax; study-specific gamma and V0",
    "for three pooled studies."
  )
  reference <- paste(
    "Baaz M, Cardilin T, Lignet F, Zimmermann A, El Bawab S, Gabrielsson J,",
    "Jirstrand M. Model-based assessment of combination therapies - ranking",
    "of radiosensitizing agents in oncology. BMC Cancer. 2023;23(1):409.",
    "doi:10.1186/s12885-023-10899-y. PMID 37149596; PMCID PMC10164338."
  )
  vignette <- "Baaz_2023_radiation_radiosensitizer_mouse"
  dosing <- "rad_depot"
  # Tumor volume is in mm^3; radiosensitizer Cmax covariates in ug/mL; radiation
  # dose in Gy. Every dose record is a unit radiation-timing trigger (amt = 1).
  units <- list(time = "day", dosing = "radiation fraction (unit trigger)", concentration = "mm^3")

  paper_specific_parameters <- c(
    "lv0_study1",
    "lv0_study2",
    "lv0_study3"
  )

  compartmentData <- list(
    rad_depot = list(
      analyte = "radiation timing trigger",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    cycling_cells = list(analyte = "proliferating tumor cells", units = "mm^3", specimen = "tumor", verified = TRUE),
    irrad1 = list(
      analyte = "lethally irradiated cells (one division left)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    irrad2 = list(analyte = "lethally irradiated daughter cells", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells1 = list(analyte = "dying tumor cells", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells2 = list(analyte = "dying tumor cells", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells3 = list(analyte = "dying tumor cells", units = "mm^3", specimen = "tumor", verified = TRUE),
    rad_dose_cum = list(
      analyte = "accumulated effective radiation dose",
      units = "Gy",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CMAX_RS1 = list(
      description = "Observed mean maximum plasma concentration of radiosensitizer Rs1 in the animal's treatment group; 0 when Rs1 is not given",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Group-level exposure, not an individual measurement: the source",
        "averages the observed Cmax after the first dose over all animals of a",
        "dose group (Table 2) and applies it at every radiation fraction",
        "(no accumulation on repeated dosing). Table 2 values: study 1",
        "100 mg/kg -> 1; study 2 10 / 50 / 200 mg/kg -> 1 / 2 / 9; study 3",
        "25 / 50 / 100 mg/kg -> 5 / 6 / 7 ug/mL."
      ),
      source_name = "C (Rs1)"
    ),
    CMAX_RS2 = list(
      description = "Observed mean maximum plasma concentration of radiosensitizer Rs2 in the animal's treatment group; 0 when Rs2 is not given",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Group-level exposure (Table 2): study 1 25 / 100 mg/kg -> 2 / 5 ug/mL.",
      source_name = "C (Rs2)"
    ),
    CMAX_RS3 = list(
      description = "Observed mean maximum plasma concentration of radiosensitizer Rs3 in the animal's treatment group; 0 when Rs3 is not given",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Group-level exposure (Table 2): study 1 20 mg/kg -> 7 ug/mL.",
      source_name = "C (Rs3)"
    ),
    STUDY_BAAZ2023_2 = list(
      description = "1 = animal from xenograft study 2 of Baaz 2023 (one week of treatment); 0 = study 1 or 3",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects the study-2 typical values of gamma and V0 (Eq. 14). Study 1 is the animal with both STUDY_BAAZ2023_2 and STUDY_BAAZ2023_3 equal to 0.",
      source_name = "Study2"
    ),
    STUDY_BAAZ2023_3 = list(
      description = "1 = animal from xenograft study 3 of Baaz 2023 (six weeks of Rs1 + radiation); 0 = study 1 or 2",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects the study-3 typical values of gamma and V0 (Eq. 14). The source uses the study-3 gamma, the smallest of the three, to rank the radiosensitizers.",
      source_name = "Study3"
    )
  )

  population <- list(
    species = "mouse (female CD1 nude or NMRI nude; FaDu head-and-neck squamous-cell-carcinoma xenograft)",
    n_subjects = 144,
    n_studies = 3,
    age_range = "7-9 weeks at purchase",
    sex_female_pct = 100,
    disease_state = "FaDu xenograft (human pharyngeal squamous cell carcinoma), about 100 mm^3 mean volume at randomization",
    dose_range = paste(
      "Radiation 2 Gy per fraction, 5 days a week for 1 week (study 2) or 6",
      "weeks (studies 1 and 3), alone or 10 min after an oral radiosensitizer:",
      "Rs1 10-200 mg/kg, Rs2 25 or 100 mg/kg, Rs3 20 mg/kg"
    ),
    regions = "Preclinical (Merck KGaA, Darmstadt, Germany)",
    notes = paste(
      "Three pooled xenograft studies (Table 1): study 1 (9 per group; vehicle,",
      "2 Gy, and 2 Gy + Rs1 100, Rs2 25 or 100, or Rs3 20 mg/kg; 6 weeks),",
      "study 2 (10 per group; vehicle, 2 Gy, and 2 Gy + Rs1 10, 50 or",
      "200 mg/kg; 1 week, followed up to 120 days) and study 3 (10 per group;",
      "2 Gy and 2 Gy + Rs1 25, 50 or 100 mg/kg; 6 weeks). n_subjects is the",
      "sum of the Table 1 group sizes (6 x 9 + 5 x 10 + 4 x 10 = 144); the",
      "paper gives no total and Table 3 notes two early dropouts. Plasma Cmax",
      "from separate PK animals (Table 2). Mixed-effects FOCE fit in the",
      "Fraunhofer-Chalmers Centre Mathematica framework."
    )
  )

  ini({
    # --- System (tumor) parameters: Table 4 ---
    lkgrow <- log(0.44); label("Tumor growth rate kg (1/day)") # Table 4: kg = 0.44 1/day (RSE 1.3%)
    lkdeath <- log(0.3); label("Natural kill (transit) rate kk (1/day)") # Table 4: kk = 0.3 1/day (RSE 1.7%)

    # Initial volume of the proliferating compartment, one typical value per
    # study (Eq. 14 pattern, Computational methods).
    lv0_study1 <- log(26); label("Initial proliferating volume V0, study 1 (mm^3)") # Table 4: V0,1 = 26 mm^3 (RSE 4.3%)
    lv0_study2 <- log(44); label("Initial proliferating volume V0, study 2 (mm^3)") # Table 4: V0,2 = 44 mm^3 (RSE 4.4%)
    lv0_study3 <- log(22); label("Initial proliferating volume V0, study 3 (mm^3)") # Table 4: V0,3 = 22 mm^3 (RSE 5%)

    # Long-term growth-inhibition coefficient gamma, one typical value per study
    # (Eq. 14). Table 4 prints 0.027 / 0.044 / 0.02 1/Gy, ten times the values
    # the paper's own results use: the Results prose gives 16% / 26% / 13%
    # growth inhibition after 60 Gy (= gamma x 60 with the linear Eq. 2, so
    # gamma = 0.0027 / 0.0043 / 0.0022), Rs1 raising the study-1 value to 20%
    # and 55% at Cmax 1 and 9 ug/mL (0.0027 x 60 x (1 + 0.26 C)), and the
    # analytical median TSE of Fig. 5a (Eq. 12 with study-3 parameters) starts
    # at about 143 Gy at C = 0, i.e. (1 - kk/kg) / gamma3 with gamma3 = 0.0022.
    # Table 4's one-significant-figure "0.02" for study 3 is read as 0.022, the
    # value the prose (13%) and Fig. 5a both give.
    lslope_inhibition_rad_study1 <- log(0.0027); label("Long-term radiation growth-inhibition coefficient gamma, study 1 (1/Gy)") # Table 4 'gamma1' = 0.027 (RSE 11%) /10; Results prose 16% at 60 Gy
    lslope_inhibition_rad_study2 <- log(0.0044); label("Long-term radiation growth-inhibition coefficient gamma, study 2 (1/Gy)") # Table 4 'gamma2' = 0.044 (RSE 20%) /10; Results prose 26% at 60 Gy
    lslope_inhibition_rad_study3 <- log(0.0022); label("Long-term radiation growth-inhibition coefficient gamma, study 3 (1/Gy)") # Table 4 'gamma3' = 0.02 (RSE 15%) /10; Results prose 13% at 60 Gy; Fig. 5a intercept 143 Gy

    # --- Linear-quadratic radiation parameters ---
    lradiosensitivity_linear <- log(0.06); label("LQ linear radiation parameter alpha (1/Gy)") # Table 4: alpha = 0.06 1/Gy (RSE 7%)
    abratio <- fixed(10); label("LQ alpha/beta ratio (Gy)") # Computational methods: alpha/beta set to 10 Gy

    # --- Radiosensitizer potency (Table 4; linear in Cmax, Eqs. 9-10) ---
    # a: enhancement of the short-term LQ kill, (1 + a C)(alpha D + beta D^2).
    # b: enhancement of the accumulated dose in the long-term inhibition,
    #    gamma D_Acc (1 + b C).
    cov_cmax_rs1_radkill <- 0.65; label("Rs1 enhancement of the LQ radiation kill, a_Rs1 (mL/ug)") # Table 4: a_Rs1 = 0.65 (RSE 13%)
    cov_cmax_rs2_radkill <- 0.2; label("Rs2 enhancement of the LQ radiation kill, a_Rs2 (mL/ug)") # Table 4: a_Rs2 = 0.2 (RSE 30%)
    cov_cmax_rs3_radkill <- 0.14; label("Rs3 enhancement of the LQ radiation kill, a_Rs3 (mL/ug)") # Table 4: a_Rs3 = 0.14 (RSE 32%)
    cov_cmax_rs1_raddose <- 0.26; label("Rs1 enhancement of the accumulated radiation dose, b_Rs1 (mL/ug)") # Table 4: b_Rs1 = 0.26 (RSE 31%)
    cov_cmax_rs2_raddose <- 0.4; label("Rs2 enhancement of the accumulated radiation dose, b_Rs2 (mL/ug)") # Table 4: b_Rs2 = 0.4 (RSE 34%)
    cov_cmax_rs3_raddose <- 0.16; label("Rs3 enhancement of the accumulated radiation dose, b_Rs3 (mL/ug)") # Table 4: b_Rs3 = 0.16 (RSE 40%)

    # Radiation dose per fraction (Gy): an experimental input, not a fitted
    # parameter. Override per scenario (e.g. for TSE-curve exploration).
    rad_dose <- fixed(2); label("Radiation dose per fraction; experimental input (Gy)") # Methods: 2 Gy per fraction

    # --- Between-subject variability (Table 4, '%' column) ---
    # Table 4 footnote: the % is the square root of the diagonal of the
    # population covariance matrix, so variance = (BSV / 100)^2. No
    # correlation (Computational methods). One eta per parameter, shared by the
    # study-specific typical values (Eq. 14).
    etalradiosensitivity_linear ~ 0.25 # Table 4: alpha BSV 50% -> 0.50^2
    etalslope_inhibition_rad ~ 0.4096 # Table 4: gamma BSV 64% -> 0.64^2
    etalv0 ~ 0.16 # Table 4: V0 BSV 40% -> 0.40^2

    # --- Residual error (Table 4) ---
    propSd <- 0.35; label("Proportional residual error on tumor volume (fraction)") # Table 4: sigma_prop = 0.35
    addSd <- 4.4; label("Additive residual error on tumor volume (mm^3)") # Table 4: sigma_add = 4.4 mm^3
  })

  model({
    # 1. Study-specific typical values (Eq. 14); study 1 has both indicators 0
    study1 <- 1 - STUDY_BAAZ2023_2 - STUDY_BAAZ2023_3
    lslope_inhibition_rad_typ <- lslope_inhibition_rad_study1 * study1 + lslope_inhibition_rad_study2 * STUDY_BAAZ2023_2 +
      lslope_inhibition_rad_study3 * STUDY_BAAZ2023_3
    lv0_typ <- lv0_study1 * study1 + lv0_study2 * STUDY_BAAZ2023_2 + lv0_study3 * STUDY_BAAZ2023_3

    # 2. Individual parameters
    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    v0 <- exp(lv0_typ + etalv0)
    slope_inhibition_rad <- exp(lslope_inhibition_rad_typ + etalslope_inhibition_rad)
    radiosensitivity_linear <- exp(lradiosensitivity_linear + etalradiosensitivity_linear)
    beta <- radiosensitivity_linear / abratio

    # 3. Radiosensitizer enhancement factors at the time of irradiation. Each
    # treatment group receives at most one radiosensitizer, so at most one Cmax
    # covariate is non-zero and the factors reduce to (1 + a C) and (1 + b C).
    killEnh <- 1 + cov_cmax_rs1_radkill * CMAX_RS1 + cov_cmax_rs2_radkill * CMAX_RS2 +
      cov_cmax_rs3_radkill * CMAX_RS3
    doseEnh <- 1 + cov_cmax_rs1_raddose * CMAX_RS1 + cov_cmax_rs2_raddose * CMAX_RS2 +
      cov_cmax_rs3_raddose * CMAX_RS3

    # 4. Instantaneous radiation effects at each fraction (Eqs. 4, 5, 9, 10).
    # Each fraction is a unit bolus (amt = 1) into rad_depot, which decays at
    # krad so that integral(krad * rad_depot dt) = 1 per fraction. The kill
    # hazard then integrates to (1 + a C)(alpha D + beta D^2), multiplying V1
    # by 1 - F(D, C) and moving F(D, C) * V1 into U1; the accumulated-dose
    # input integrates to (1 + b C) D. krad is a solver device
    # (large => near-instantaneous), not a fitted parameter.
    krad <- 5000
    lethal <- killEnh * (radiosensitivity_linear * rad_dose + beta * rad_dose * rad_dose)
    killHaz <- lethal * krad * rad_depot

    # 5. Long-term growth inhibition, linear in the accumulated effective dose
    # (Eqs. 2 and 9, linear form, selected by AIC). It is not bounded below
    # by 0: once gamma * D_Acc (1 + b C) > 1 the growth term changes sign.
    inhib <- 1 - slope_inhibition_rad * rad_dose_cum

    d/dt(rad_depot) <- -krad * rad_depot

    # Eq. 1 with Eq. 4 (V1), Eq. 5 (U1, U2), Eq. 6 (V2-V4)
    d/dt(cycling_cells) <- kgrow * inhib * cycling_cells - kdeath * cycling_cells - killHaz * cycling_cells
    d/dt(irrad1) <- killHaz * cycling_cells - kgrow * irrad1 - kdeath * irrad1
    d/dt(irrad2) <- 2 * kgrow * irrad1 - kdeath * irrad2
    d/dt(damaged_cells1) <- kdeath * cycling_cells + kdeath * irrad1 + kdeath * irrad2 - kdeath * damaged_cells1
    d/dt(damaged_cells2) <- kdeath * damaged_cells1 - kdeath * damaged_cells2
    d/dt(damaged_cells3) <- kdeath * damaged_cells2 - kdeath * damaged_cells3
    d/dt(rad_dose_cum) <- doseEnh * rad_dose * krad * rad_depot

    # 6. Initial conditions (Eq. 7): V_i(0) = V0 (kk/kg)^(i-1), U_j(0) = 0 --
    # the split that makes untreated growth strictly exponential at kg - kk.
    cycling_cells(0) <- v0
    damaged_cells1(0) <- v0 * (kdeath / kgrow)
    damaged_cells2(0) <- v0 * (kdeath / kgrow)^2
    damaged_cells3(0) <- v0 * (kdeath / kgrow)^3

    # Long-term net growth rate of the proliferating pool (Eq. 1); TSE (Eq. 11)
    # in its analytical form (Eq. 12) is knet = 0.
    knet <- kgrow * inhib - kdeath

    # 7. Observation: total tumor volume (Eq. 8)
    tumor_vol <- cycling_cells + irrad1 + irrad2 + damaged_cells1 + damaged_cells2 + damaged_cells3
    tumor_vol ~ add(addSd) + prop(propSd)
  })
}
attr(Baaz_2023_radiation_radiosensitizer_mouse, "message") <-
  "Radiation is given as a unit bolus (amt=1) into the rad_depot compartment at each irradiation time; the per-fraction radiation dose (Gy) is the parameter radDose (default 2). The radiosensitizer exposure is the group-mean Cmax covariate CMAX_RS1, CMAX_RS2 or CMAX_RS3 (ug/mL; 0 when not given). Study indicators STUDY_BAAZ2023_2 / STUDY_BAAZ2023_3 select the study-specific gamma and V0 (both 0 = study 1). Observation tumor_vol is total tumor volume (mm^3)."
Baaz_2023_radiation_radiosensitizer_mouse
