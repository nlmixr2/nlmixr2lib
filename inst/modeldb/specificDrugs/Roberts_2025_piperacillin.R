Roberts_2025_piperacillin <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous piperacillin (given",
    "with tazobactam) in 106 critically ill adults with acute kidney injury",
    "receiving continuous renal replacement therapy (CVVHF, CVVHD or CVVHDF)",
    "or sustained low-efficiency dialysis (SLED) (Roberts 2025, SMARRT study).",
    "Total and unbound pre-filter plasma, total and unbound post-filter plasma",
    "and effluent concentrations were fitted jointly following the Broeker et",
    "al. framework: total clearance is a body clearance (lcl, raised by urine",
    "output >= 100 mL/24h) plus an RRT clearance (lcl_crrt) that scales as a",
    "power of RRT intensity (dialysate plus replacement fluid flow, normalised",
    "to 2.4 L/h). The RRT arm is gated by RRT_CRRT_ACTIVE so it switches off",
    "between SLED sessions. Separate constant unbound fractions pre- and",
    "post-filter (logit-transformed). Post-filter and effluent concentrations",
    "are algebraic functions of the pre-filter concentration."
  )
  reference <- paste(
    "Roberts JA, Ulldemolins M, Liu X, Baptista JP, Bilgrami I, et al.",
    "Meropenem and piperacillin/tazobactam optimised dosing",
    "regimens for critically ill patients receiving renal replacement",
    "therapy. Intensive Care Med. 2025;51(9):1628-1640.",
    "doi:10.1007/s00134-025-08067-w"
  )
  vignette <- "Roberts_2025_meropenem_piperacillin_tazobactam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "piperacillin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "piperacillin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "RRT intensity: dialysate flow plus replacement (reposition) fluid flow of the extracorporeal circuit",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Roberts 2025 'RRT intensity', defined in Table 1 footnote c and Supplement 1",
        "p. 4 as the dialysate flow rate plus the replacement fluid flow rate, i.e.",
        "WITHOUT net ultrafiltration; for SLED it is the dialysate flow alone. Power",
        "covariate on the RRT clearance, (intensity / 2.4 L/h)^0.56 (Supplement 1 p. 8;",
        "2.4 L/h is the cohort median), and denominator of the effluent observation",
        "equation (Supplement 1 Eq. 2). Stored in mL/h and divided by 1000 inside",
        "model(). Development-cohort medians: 2300 (IQR 2000-3000) mL/h for CRRT and",
        "12,000 (12,000-12,000) mL/h dialysate flow for SLED (Table 1). Meaningful only",
        "while RRT_CRRT_ACTIVE = 1."
      ),
      source_name = "RRT intensity"
    ),
    RRT_CRRT_ACTIVE = list(
      description = "RRT-active indicator (1 while the CRRT or SLED circuit is running, 0 otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (circuit not running)",
      notes = paste(
        "Gates the RRT clearance arm and the post-filter / effluent observables. 1",
        "throughout for continuous RRT; for SLED, 1 during the daily session and 0",
        "between sessions, as required by the paper's SLED simulations stratified by",
        "session length (Supplement 1 Tables L-N). Median SLED session 360 (IQR",
        "360-390) min (Table 1)."
      ),
      source_name = "(RRT running; implied by SLED session duration)"
    ),
    URINE_VOL_24H = list(
      description = "24-hour urine output",
      units = "mL/24h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as the binary threshold (URINE_VOL_24H >= 100) on the body clearance",
        "(Supplement 1 p. 8: 'urine_output is a categorical variable that equals 0 when",
        "urine output is < 100 mL/24 and 1 when >= 100mL/24h'). Median 68 (IQR 14-204)",
        "mL/24h (Table 1)."
      ),
      source_name = "urine_output"
    ),
    BFR = list(
      description = "Blood flow rate through the extracorporeal circuit",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only the post-filter observation equations (Supplement 1 Eq. 1), as",
        "the plasma flow BFR * 0.06 * (1 - HCT/100) in L/h. Median 180 (IQR 150-200)",
        "mL/min for CRRT and 200 (200-200) mL/min for SLED (Table 1)."
      ),
      source_name = "Blood flow"
    ),
    HCT = list(
      description = "Haematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Converts blood flow to plasma flow in the post-filter equations, using the",
        "cited Broeker 2020 form blood flow * (1 - haematocrit) rather than the",
        "Supplement 1 p. 4 printed 'Blood flow / Haematocrit' (see the vignette",
        "Errata). Mean 27.7 (SD 5.1) % (Table 1)."
      ),
      source_name = "Haematocrit"
    ),
    OCC = list(
      description = "Pharmacokinetic sampling occasion (1 = days 1-2, 2 = days 3-6 of therapy)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_<par> ~ ... | OCC'. Sampling was",
        "done on one or two occasions per patient (Supplement 1, Sampling). rxode2",
        "draws an occasion effect per subject and occasion only when at least one",
        "subject has two or more OCC levels."
      ),
      source_name = "occasion"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested (Supplement 1, covariates tested) and not retained. Mean 83.2 (SD 26.9) kg (Table 1)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Tested and not retained; protein binding was described by constant unbound fractions. Median 25 (IQR 20-29) g/L (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 106L,
    n_observations = "1266 total pre-filter (101 unbound), 884 total post-filter (100 unbound) and 371 effluent piperacillin concentrations",
    age_range = "adults; mean 62.3 (SD 15.3) years",
    weight_range = "mean 83.2 (SD 26.9) kg",
    sex_female_pct = 34.9,
    disease_state = paste(
      "Critically ill adults with severe acute kidney injury receiving piperacillin/",
      "tazobactam and renal replacement therapy in 22 ICUs; mean APACHE II 25.3, 75.5% on",
      "vasopressors, 83.0% mechanically ventilated; mainly respiratory and intra-abdominal",
      "infections."
    ),
    dose_range = "Clinician-chosen; median 12 (IQR 12-16) g/day piperacillin with 1.5 g/day tazobactam (8:1), short, extended or continuous infusions",
    regions = "12 countries (SMARRT study, ACTRN12613000241730, plus contemporary PK studies)",
    renal_function = paste(
      "RRT modality CVVHF 21.7%, CVVHD 15.1%, CVVHDF 54.7%, SLED 8.5%; CRRT intensity",
      "2300 (2000-3000) mL/h; SLED dialysate flow 12,000 mL/h; urine output 68 (14-204)",
      "mL/24h."
    ),
    notes = paste(
      "Model-development cohort of Roberts 2025 Table 1 (n = 106). External validation in",
      "30 further patients gave MPE -16.9% and MAPE 29.1%. Monolix 2024R1 (SAEM)."
    )
  )

  ini({
    # Structural parameters -- Supplement 1 Table E (final model).
    lcl <- log(0.98); label("Body (non-RRT) clearance CLbody, urine output < 100 mL/24h (L/h)") # Table E: CLbody 0.98 (RSE 12.3%)
    lcl_crrt <- log(1.8); label("RRT clearance CLRRT at an intensity of 2.4 L/h (L/h)") # Table E: CLRRT 1.8 (RSE 1.7%)
    lvc <- log(14.1); label("Central volume of distribution Vc (L)") # Table E: Vc 14.1 L (RSE 6.0%)
    lvp <- log(12.4); label("Peripheral volume of distribution Vp (L)") # Table E: Vp 12.4 L (RSE 8.1%)
    lq <- log(14.9); label("Intercompartmental clearance Q (L/h)") # Table E: Q 14.9 L/h (RSE 13.3%)

    # Unbound fractions, logit-normal in Monolix (Supplement 1 p. 4); typical
    # values 0.95 pre- and post-filter, no random effects. Supplement 1 p. 8:
    # unbound C = total C * fu,pre (pre-filter) or * fu,post (post-filter).
    logitfu_prefilter <- log(0.95 / (1 - 0.95)); label("Logit of the pre-filter plasma unbound fraction (unitless)") # Table E: fu,pre 0.95 (RSE 1.1%)
    logitfu_postfilter <- log(0.95 / (1 - 0.95)); label("Logit of the post-filter plasma unbound fraction (unitless)") # Table E: fu,post 0.95 (RSE 1.9%)

    # Covariate effects -- Supplement 1 p. 8:
    #   CLRRT = 1.8 * (intensity/2.4)^0.56;  CLbody = 0.98 * exp(0.80 * urine_output)
    cov_rrt_crrt_effluent_flow_cl_crrt <- 0.56; label("Power exponent of RRT intensity/2.4 L/h on CLRRT (unitless)") # Table E: theta_INTENSITY 0.56 (RSE 4.5%)
    cov_urine_vol_24h_cl <- 0.80; label("Exponential effect of urine output >= 100 mL/24h on CLbody (unitless)") # Table E: theta_URINE_OUTPUT 0.80 (RSE 22.7%)

    # Inter-individual variability -- Table E, SD (Monolix omega); variance =
    # SD^2. Table E reports a single 'IIV + IOV' term of SD 0.15 for CLRRT; it
    # is encoded as a subject-level eta (vignette Errata).
    etalcl ~ 0.3136 # Table E: IIV_CLbody SD 0.56 -> 0.56^2
    etalcl_crrt ~ 0.0225 # Table E: IIV + IOV_CLRRT SD 0.15 -> 0.15^2
    etalvc ~ 0.1296 # Table E: IIV_Vc SD 0.36 -> 0.36^2
    etalvp ~ 0.4624 # Table E: IIV_Vp SD 0.68 -> 0.68^2
    etalq ~ 1 # Table E: IIV_Q SD 1.0 -> 1.0^2

    # Inter-occasion variability -- Table E, SD (Monolix gamma).
    etaiov_lcl ~ 0.5476 | OCC # Table E: IOV_CLbody SD 0.74 -> 0.74^2
    etaiov_lvc ~ 0.1764 | OCC # Table E: IOV_Vc SD 0.42 -> 0.42^2

    # Residual error -- Table E.
    addSd <- 4.1; label("Additive residual error, pre-filter total concentration (mg/L)") # Table E: additive error Cp(pre) 4.1
    propSd <- 0.10; label("Proportional residual error, pre-filter total concentration (fraction)") # Table E: proportional error Cp(pre) 0.10
    propSd_Cpostfilter <- 0.14; label("Proportional residual error, post-filter total concentration (fraction)") # Table E: proportional error Cp(post) 0.14
    addSd_Cc_unbound <- 7.3; label("Additive residual error, pre-filter unbound concentration (mg/L)") # Table E: additive error Cp(pre) unbound 7.3
    propSd_Cc_unbound <- 0.07; label("Proportional residual error, pre-filter unbound concentration (fraction)") # Table E: proportional error Cp(pre) unbound 0.07
    propSd_Cpostfilter_unbound <- 0.17; label("Proportional residual error, post-filter unbound concentration (fraction)") # Table E: proportional error Cp(post) unbound 0.17
    propSd_Ceffluent <- 0.21; label("Proportional residual error, effluent concentration (fraction)") # Table E: proportional error Ceffl 0.21
  })

  model({
    # Urine-output category (Supplement 1 p. 8): 1 when >= 100 mL/24h.
    urine_ge100 <- (URINE_VOL_24H >= 100)

    # RRT clearance, gated off between SLED sessions. Intensity in L/h.
    intensity <- RRT_CRRT_EFFLUENT_FLOW / 1000
    cl_crrt <- RRT_CRRT_ACTIVE * exp(lcl_crrt + etalcl_crrt) *
      (intensity / 2.4)^cov_rrt_crrt_effluent_flow_cl_crrt

    cl <- exp(lcl + etalcl + etaiov_lcl + cov_urine_vol_24h_cl * urine_ge100) + cl_crrt
    vc <- exp(lvc + etalvc + etaiov_lvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)

    fu_prefilter <- expit(logitfu_prefilter)
    fu_postfilter <- expit(logitfu_postfilter)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Pre-filter total plasma concentration.
    Cc <- central / vc

    # Supplement 1 Eq. 1 and 2 (Broeker framework), on total concentrations:
    #   Cp(post) = Cp(pre) * (1 - CLRRT / Qplasma)
    #   Ceffl    = Cp(pre) * CLRRT / RRT intensity
    # Qplasma = BFR (mL/min) * 0.06 * (1 - HCT/100) in L/h. The floors keep the
    # observables finite when the circuit is off and do not bind at the flows
    # the paper reports.
    plasma_flow_filter <- max(BFR * 0.06 * (1 - HCT / 100), 0.001)
    Cpostfilter <- Cc * max(1 - cl_crrt / plasma_flow_filter, 0.001)
    Ceffluent <- Cc * cl_crrt / max(intensity, 0.001)

    # Unbound concentrations (Supplement 1 p. 8).
    Cc_unbound <- Cc * fu_prefilter
    Cpostfilter_unbound <- Cpostfilter * fu_postfilter

    Cc ~ add(addSd) + prop(propSd) + combined1()
    Cpostfilter ~ prop(propSd_Cpostfilter)
    Cc_unbound ~ add(addSd_Cc_unbound) + prop(propSd_Cc_unbound) + combined1()
    Cpostfilter_unbound ~ prop(propSd_Cpostfilter_unbound)
    Ceffluent ~ prop(propSd_Ceffluent)
  })
}
