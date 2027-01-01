Willmann_2027_elinzanetant <- function() {
  description <- paste(
    "Phase 3 population PK model for oral elinzanetant (soft-gel capsule) and",
    "its principal metabolite M30/34 in postmenopausal women with vasomotor",
    "symptoms and female healthy volunteers (Willmann 2027). Oral doses pass",
    "from a depot through four absorption transit compartments (rate KTR) into",
    "the elinzanetant central compartment (rate KA); bioavailability is fixed",
    "to 1, so all parameters are apparent. Elinzanetant and M30/34 are",
    "two-compartment; a fixed 60% of elinzanetant clearance forms M30/34, which",
    "is eliminated by linear clearance plus a saturable Michaelis-Menten",
    "pathway. Elinzanetant clearance, M30/34 clearance and M30/34 Vmax share a",
    "24 h cosine circadian modulation (relative amplitude 0.330) anchored on",
    "the clock time of the first dose. Clearances fall with increasing BMI",
    "(both analytes) and age (M30/34); healthy volunteers have 59.6% higher",
    "elinzanetant clearance than women with vasomotor symptoms. The IIV on KTR",
    "is inflated in phase 3 subjects and the log-scale residual error is",
    "stratified by phase 1/2 vs phase 3. M27 and M18/21 concentrations are",
    "predicted from the M30/34 concentration by the paper's power-law",
    "correlation models (Data S1 Table S5), and NK-1 / NK-3 receptor",
    "occupancies by Emax relationships with the EC50 values of the published",
    "Willmann 2024 PK/PD model.",
    sep = " "
  )
  reference <- paste(
    "Willmann S, Solms A, Lloyd AL, Joseph S, Austin R, Zuurman L,",
    "Schultze-Mosgau MH, Garmann D, Block M.",
    "Population PK Model of Elinzanetant in Postmenopausal Women With",
    "Vasomotor Symptoms Based on Data From Phase 3 Studies.",
    "CPT Pharmacometrics Syst Pharmacol. 2027;16(1):e70387.",
    "doi:10.1002/psp4.70387",
    sep = " "
  )
  vignette <- "Willmann_2027_elinzanetant"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  covariateData <- list(
    BMI = list(
      description = "Body mass index at baseline",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Exponential effect on elinzanetant and M30/34 clearance centred on",
        "the population median of 27.1 kg/m^2 (Data S1 Figure S4:",
        "exp(theta_BMI * (BMI - 27.1)))."
      ),
      source_name = "BMI"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Exponential effect on M30/34 clearance only, centred on 54 years",
        "(Data S1 Figure S4: exp(theta_AGE_CL3034 * (AGE - 54)))."
      ),
      source_name = "AGE"
    ),
    DIS_HEALTHY = list(
      description = "Healthy volunteer indicator (1 = healthy volunteer, 0 = woman with vasomotor symptoms)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = woman with moderate-to-severe vasomotor symptoms (phase 2 SWITCH-1 and phase 3 OASIS-1/2/3)",
      notes = paste(
        "Willmann 2027 Data S1 Figure S4 flag HV (0 for VMS patients, 1 for",
        "healthy volunteers). Multiplies elinzanetant clearance by",
        "(1 + HV * theta_HV_CL)."
      ),
      source_name = "HV"
    ),
    STUDY_PHASE3 = list(
      description = "Phase 3 study indicator (1 = OASIS-1/2/3, 0 = phase 1 or phase 2 study)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = phase 1 and phase 2 studies",
      notes = paste(
        "Willmann 2027 Data S1 Figure S4 flag PH3. Scales the KTR random",
        "effect by theta_KTR3 (variance 1.56^2 * 0.258 = 0.628 in phase 3)",
        "and selects the phase 3 residual-error variances for elinzanetant",
        "and M30/34."
      ),
      source_name = "PH3"
    ),
    TCLOCK = list(
      description = "Wall-clock hour of day at time = 0, which is the time of the first elinzanetant dose (0-24 h)",
      units = "hour",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-subject, time-fixed. Willmann 2027 Data S1 Figure S4 calls this",
        "TFD ('clock time of the first elinzanetant dose as a decimal between",
        "0 and 24'). The model integration axis is the time since the first",
        "dose, so the wall-clock time entering the circadian cosine is",
        "time + TCLOCK (the vanRongen_2015_midazolam_circadian convention).",
        "Set to 21 for the paper's 9 p.m. dosing simulations (Figure 3, Table",
        "S4). The first dose must be placed at time = 0."
      ),
      source_name = "TFD"
    )
  )

  covariatesDataExcluded <- list(
    RACE_BLACK = list(
      description = "Black race indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Tested in the stepwise covariate search and not retained. Post hoc",
        "black vs white AUC(0-24)ss geometric mean ratio 1.067 with a CI",
        "including 1 (Willmann 2027 Results, Figure 4)."
      )
    ),
    HT = list(
      description = "Body height at baseline",
      units = "cm",
      type = "continuous",
      notes = paste(
        "Explored and not retained. Post hoc AUC(0-24)ss geometric mean ratio",
        "0.908 for height >= 164.5 vs < 164.5 cm (Willmann 2027 Figure 4)."
      )
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Explored; the body-size effect was retained through BMI instead",
        "(Willmann 2027 Methods and Results)."
      )
    ),
    CRCL = list(
      description = "Renal function (estimated glomerular filtration rate, CKD-EPI converted to mL/min)",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Mild (60-90 mL/min, n = 402) and moderate (30-60 mL/min, n = 23)",
        "renal impairment had no significant influence on elinzanetant",
        "exposure (Willmann 2027 Methods, Results, Figure S9)."
      )
    ),
    HEPATIC_NCI = list(
      description = "NCI Organ Dysfunction Working Group hepatic impairment category",
      units = "(categorical)",
      type = "categorical",
      notes = paste(
        "Mild hepatic impairment (n = 69) had no significant influence on",
        "elinzanetant exposure (Willmann 2027 Results, Figure S10)."
      )
    ),
    TBILI = list(
      description = "Total plasma bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Explored in the covariate search and not retained (Willmann 2027 Methods)."
    ),
    CONMED_CYP3A4_INHIB_WEAK = list(
      description = "Chronic co-medication with a weak CYP3A4 inhibitor",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Explored and not retained in the model. Post hoc AUC(0-24)ss",
        "geometric mean ratio 1.125, judged not clinically relevant",
        "(Willmann 2027 Results, Figure 4)."
      )
    )
  )

  # M27 and M18/21 scale and exponent of the Data S1 Table S5 power-law
  # correlation models, and the phase 3 multiplier of the KTR random effect.
  paper_specific_parameters <- c(
    "lscale_m27",
    "scale_m27",
    "pow_m27",
    "lscale_m1821",
    "scale_m1821",
    "pow_m1821",
    "etalscale_m27",
    "etalscale_m1821",
    "shift_diurnal",
    "sd_ratio_ktr_phase3"
  )

  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "elinzanetant", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "elinzanetant", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "elinzanetant", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "elinzanetant", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "elinzanetant", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "elinzanetant", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "elinzanetant", units = "mg", specimen = "plasma", verified = TRUE),
    central_m3034 = list(
      analyte = "elinzanetant metabolite M30/34",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_m3034 = list(
      analyte = "elinzanetant metabolite M30/34",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1318,
    n_studies = 15,
    age_median = "54.4 years",
    age_range = "about 20-76 years, mostly 40-67 (read from the Data S1 Figure S2 histogram)",
    weight_range = "about 43-130 kg (read from the Data S1 Figure S2 histogram)",
    bmi_median = "27.1 kg/m2",
    bmi_range = "about 18-41 kg/m2 (read from the Data S1 Figure S2 histogram)",
    sex_female_pct = 100,
    disease_state = paste(
      "Postmenopausal women with moderate-to-severe vasomotor symptoms",
      "(87.3% of the data; phase 2 SWITCH-1 and phase 3 OASIS-1/2/3) and",
      "female healthy volunteers (12.7%; 12 phase 1 studies)"
    ),
    dose_range = paste(
      "25-160 mg orally as the soft-gel capsule (single and once-daily",
      "dosing); 120 mg once daily in OASIS-1/2/3"
    ),
    renal_function = paste(
      "OASIS-1/2/3: 586 normal (eGFR >= 90 mL/min), 402 mild",
      "(60-90 mL/min), 23 moderate (30-60 mL/min) renal impairment"
    ),
    hepatic_function = "OASIS-1/2/3: 942 normal, 69 mild hepatic impairment (NCI-ODWG)",
    notes = paste(
      "Final analysis set: 14,635 concentrations (8703 elinzanetant and 5932",
      "M30/34) from 1318 female subjects in 15 studies (Willmann 2027 Table 1",
      "and Methods); 5873 M27 and 5800 M18/21 observations from 1079 subjects",
      "fed the metabolite correlation models. Male subjects, the hard-gel",
      "capsule, high-fat-breakfast dosing, intravenous [13C5]-elinzanetant and",
      "interacting co-medication periods were excluded. Concentrations below",
      "the LLOQ (about 5%) were excluded from estimation. NONMEM 7.4.3, FOCE.",
      "Per-subject demographic ranges are given only graphically (Data S1",
      "Figure S2)."
    )
  )

  ini({
    # ---- Elinzanetant (Willmann 2027 Table 2) ----
    lcl <- log(12.8); label("Elinzanetant apparent clearance in a typical VMS patient (BMI 27.1 kg/m2) at the circadian mid-point (L/h)") # Table 2 CLpop = 12.8 L/h (RSE 0.798%)
    lvc <- log(6.20); label("Elinzanetant apparent central volume (L)") # Table 2 VC = 6.20 L (RSE 0.745%)
    lvp <- log(449); label("Elinzanetant apparent peripheral volume (L)") # Table 2 VP = 449 L (RSE 0.402%)
    lq <- log(15.5); label("Elinzanetant apparent inter-compartmental clearance (L/h)") # Table 2 Q = 15.5 L/h (RSE 0.561%)
    lka <- log(0.569); label("Absorption rate constant from the fourth transit compartment into central (1/h)") # Table 2 KA = 0.569 1/h (RSE 0.543%)
    lktr <- log(5.71); label("Absorption transit-compartment rate constant in a typical subject (1/h)") # Table 2 KTRpop = 5.71 1/h (RSE 0.616%)

    # ---- M30/34 (Willmann 2027 Table 2) ----
    lcl_m3034 <- log(13.5); label("M30/34 apparent linear clearance in a typical VMS patient (BMI 27.1 kg/m2, age 54 y) at the circadian mid-point (L/h)") # Table 2 CL3034pop = 13.5 L/h (RSE 0.432%)
    lvc_m3034 <- log(5.38); label("M30/34 apparent central volume (L)") # Table 2 VC3034 = 5.38 L (RSE 1.72%)
    lvp_m3034 <- log(53.5); label("M30/34 apparent peripheral volume (L)") # Table 2 VP3034 = 53.5 L (RSE 1.24%)
    lq_m3034 <- log(14.6); label("M30/34 apparent inter-compartmental clearance (L/h)") # Table 2 Q3034 = 14.6 L/h (RSE 0.590%)
    lvmax_m3034 <- log(72.0); label("M30/34 Michaelis-Menten Vmax at the circadian mid-point (ug/L/h)") # Table 2 VMAX3034 = 72.0 ug/L/h (RSE 2.64%)
    lkm_m3034 <- log(18.0); label("M30/34 Michaelis-Menten constant (ug/L)") # Table 2 KM3034 = 18.0 ug/L (RSE 3.20%)
    fm_m3034 <- fixed(0.60); label("Fraction of elinzanetant clearance forming M30/34 (unitless)") # Data S1 Figure S4: FMET3034 = 0.60 (constant)

    # ---- Circadian modulation (Willmann 2027 Table 2, both FIXED) ----
    amp_diurnal <- fixed(0.330); label("Relative amplitude of the circadian cosine on elinzanetant CL, M30/34 CL and M30/34 Vmax (fraction)") # Table 2 theta_AMP = 0.330 FIXED
    shift_diurnal <- fixed(2.95); label("Phase shift positioning the circadian peaks relative to clock time (h)") # Table 2 theta_SHIFT = 2.95 h FIXED; places the clearance maximum near 21:00

    # ---- Covariate effects (Willmann 2027 Table 2; Data S1 Figure S4) ----
    cov_dis_healthy_cl <- 0.596; label("Proportional increase in elinzanetant CL in healthy volunteers (fraction)") # Table 2 theta_HV_CL = 0.596 (RSE 4.14%)
    cov_bmi_cl <- -0.0190; label("Exponential BMI effect on elinzanetant CL, centred at 27.1 kg/m^2 (m^2/kg)") # Table 2 10^2*theta_BMI_CL = -1.90 (RSE 5.81%)
    cov_bmi_cl_m3034 <- -0.0172; label("Exponential BMI effect on M30/34 CL, centred at 27.1 kg/m^2 (m^2/kg)") # Table 2 10^2*theta_BMI_CL3034 = -1.72 (RSE 7.72%)
    cov_age_cl_m3034 <- -0.00695; label("Exponential age effect on M30/34 CL, centred at 54 years (1/year)") # Table 2 10^2*theta_AGE_CL3034 = -0.695 (RSE 14.0%)
    sd_ratio_ktr_phase3 <- 1.56; label("Multiplier of the KTR random effect in phase 3 subjects (unitless)") # Table 2 theta_KTR3 = 1.56 (RSE 1.80%); phase 3 KTR variance = 1.56^2 * 0.258 = 0.628 (Table 2 footnote c)

    # ---- M27 and M18/21 correlation models (Willmann 2027 Data S1 Table S5) ----
    lscale_m27 <- log(1.05); label("Scale A linking M27 to the predicted M30/34 concentration, typical patient (ug/L)") # Table S5 AM27,pop = 1.05 (RSE 3.47%)
    pow_m27 <- 0.889; label("Exponent B linking M27 to the predicted M30/34 concentration (unitless)") # Table S5 BM27 = 0.889 (RSE 0.714%)
    lscale_m1821 <- log(0.361); label("Scale A linking M18/21 to the predicted M30/34 concentration, typical patient (ug/L)") # Table S5 AM18/21,pop = 0.361 (RSE 3.89%)
    pow_m1821 <- 1.08; label("Exponent B linking M18/21 to the predicted M30/34 concentration (unitless)") # Table S5 BM18/21 = 1.08 (RSE 0.614%)

    # ---- NK-1 / NK-3 receptor occupancy (Willmann 2027 Equation 1) ----
    # The paper reuses the receptor-occupancy model of Willmann 2024 (its
    # reference 18) without reprinting the EC50 values; they are carried from
    # Willmann_2024_elinzanetant in this package.
    lec50_nk1 <- fixed(log(0.97)); label("Elinzanetant plasma EC50 for NK-1 receptor occupancy (ug/L)") # carried from Willmann_2024_elinzanetant (Willmann 2024 PK/PD modeling section, EC50 NK-1 = 0.97 ug/L)
    lec50_nk3 <- fixed(log(9.7)); label("Elinzanetant plasma EC50 for NK-3 receptor occupancy (ug/L)") # carried from Willmann_2024_elinzanetant (EC50 NK-3 = 9.7 ug/L, 10-fold the NK-1 value)

    # ---- Inter-individual variability (Willmann 2027 Table 2, OMEGA) ----
    # Lower triangle: ETA(1,1) = 0.215 (CL, CV 49.0%), ETA(2,1) = 0.205
    # (covariance), ETA(2,2) = 0.219 (CL3034, CV 49.4%).
    etalcl + etalcl_m3034 ~ c(
      0.215,
      0.205, 0.219
    )
    etalktr ~ 0.258 # Table 2 ETA(3,3) = 0.258, KTR in phase 1/2 subjects (CV 54.3%)
    etalscale_m27 ~ 0.0590 # Table S5 ETA(1,1) = 0.0590 on AM27,pop (CV 24.7%)
    etalscale_m1821 ~ 0.127 # Table S5 ETA(2,2) = 0.127 on AM18/21,pop (CV 36.8%)

    # ---- Residual error (Willmann 2027 Table 2, SIGMA) ----
    # Additive error on log-transformed concentrations == lnorm(); each SD is
    # sqrt(sigma^2). Table 2 rows are labelled by analyte and phase.
    expSd_Cc_phase12 <- sqrt(0.287); label("Elinzanetant log-scale residual SD, phase 1/2 studies (unitless)") # Table 2 EPS(1,1) = 0.287 (CV 57.6%)
    expSd_m3034_phase12 <- sqrt(0.123); label("M30/34 log-scale residual SD, phase 1/2 studies (unitless)") # Table 2 EPS(2,2) = 0.123 (CV 36.2%)
    expSd_Cc_phase3 <- sqrt(0.474); label("Elinzanetant log-scale residual SD, phase 3 studies (unitless)") # Table 2 EPS(3,3) = 0.474 (CV 77.9%)
    expSd_m3034_phase3 <- sqrt(0.321); label("M30/34 log-scale residual SD, phase 3 studies (unitless)") # Table 2 EPS(4,4) = 0.321 (CV 61.5%)
    propSd_m27 <- sqrt(0.199); label("M27 proportional residual SD (fraction)") # Table S5 EPS(1,1) = 0.199 (CV 44.7%)
    propSd_m1821 <- sqrt(0.225); label("M18/21 proportional residual SD (fraction)") # Table S5 EPS(2,2) = 0.225 (CV 47.5%)
  })

  model({
    # Doses and amounts are in mg; concentrations, Vmax and Km in ug/L.
    ugPerMg <- 1000

    # Circadian factor (Data S1 Figure S4):
    # 1 + AMP * cos((2*pi/24) * (t + TFD + theta_SHIFT)), t = time since the
    # first dose, TFD = its clock time.
    clockTime <- time + TCLOCK
    circ <- 1 + amp_diurnal * cos(2 * 3.141592653589793 / 24 * (clockTime + shift_diurnal))

    cl <- exp(lcl + etalcl) * (1 + cov_dis_healthy_cl * DIS_HEALTHY) * circ *
      exp(cov_bmi_cl * (BMI - 27.1))
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    ka <- exp(lka)
    # KTR_i = KTRpop * exp((1 - PH3) * eta3 + PH3 * theta_KTR3 * eta3),
    # written as exp(lktr + eta3) * exp(PH3 * (theta_KTR3 - 1) * eta3) so the
    # eta stays mu-referenced; the two forms are identical.
    ktr <- exp(lktr + etalktr) *
      exp(STUDY_PHASE3 * (sd_ratio_ktr_phase3 - 1) * etalktr)

    cl_m3034 <- exp(lcl_m3034 + etalcl_m3034) * circ *
      exp(cov_age_cl_m3034 * (AGE - 54)) * exp(cov_bmi_cl_m3034 * (BMI - 27.1))
    vc_m3034 <- exp(lvc_m3034)
    vp_m3034 <- exp(lvp_m3034)
    q_m3034 <- exp(lq_m3034)
    vmax_m3034 <- exp(lvmax_m3034) * circ
    km_m3034 <- exp(lkm_m3034)

    # Micro-constants (Data S1 Figure S4 K-notation)
    kel <- cl / vc # K20 + K24
    k12 <- q / vc # K23
    k21 <- q / vp # K32
    kel_m3034 <- cl_m3034 / vc_m3034 # K40
    k12_m3034 <- q_m3034 / vc_m3034 # K45
    k21_m3034 <- q_m3034 / vp_m3034 # K54

    Cc <- ugPerMg * central / vc
    Cc_m3034 <- ugPerMg * central_m3034 / vc_m3034

    # Saturable M30/34 elimination: Vmax [ug/L/h] * VC3034 [L] * C / (Km + C)
    # gives ug/h, converted to mg/h.
    mm_m3034 <- vmax_m3034 * vc_m3034 * Cc_m3034 / (km_m3034 + Cc_m3034) / ugPerMg

    # Depot (1) -> transit 1-4 (6-9) at KTR -> central (2) at KA
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ka * transit4
    d/dt(central) <- ka * transit4 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # M30/34 central (4) <-> peripheral (5); formed by K24 = FMET3034 * CL / VC
    d/dt(central_m3034) <- fm_m3034 * kel * central - kel_m3034 * central_m3034 -
      k12_m3034 * central_m3034 + k21_m3034 * peripheral1_m3034 - mm_m3034
    d/dt(peripheral1_m3034) <- k12_m3034 * central_m3034 - k21_m3034 * peripheral1_m3034

    # M27 and M18/21 from the individual M30/34 prediction (Data S1 Table S5):
    # C_met = A * C_M30/34^B. The non-integer power is taken of the
    # non-negative part so a solver undershoot below zero cannot return NaN.
    cm3034pos <- Cc_m3034 * (Cc_m3034 > 0)
    scale_m27 <- exp(lscale_m27 + etalscale_m27)
    scale_m1821 <- exp(lscale_m1821 + etalscale_m1821)
    Cc_m27 <- scale_m27 * cm3034pos^pow_m27
    Cc_m1821 <- scale_m1821 * cm3034pos^pow_m1821

    # NK-1 / NK-3 receptor occupancy (Equation 1), fraction 0-1
    roNK1 <- Cc / (Cc + exp(lec50_nk1))
    roNK3 <- Cc / (Cc + exp(lec50_nk3))

    expSd <- expSd_Cc_phase12 * (1 - STUDY_PHASE3) + expSd_Cc_phase3 * STUDY_PHASE3
    expSd_m3034 <- expSd_m3034_phase12 * (1 - STUDY_PHASE3) + expSd_m3034_phase3 * STUDY_PHASE3

    Cc ~ lnorm(expSd)
    Cc_m3034 ~ lnorm(expSd_m3034)
    Cc_m27 ~ prop(propSd_m27)
    Cc_m1821 ~ prop(propSd_m1821)
  })
}
