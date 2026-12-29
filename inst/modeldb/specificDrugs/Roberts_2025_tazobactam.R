Roberts_2025_tazobactam <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous tazobactam (given",
    "with piperacillin) in 106 critically ill adults with acute kidney injury",
    "receiving continuous renal replacement therapy (CVVHF, CVVHD or CVVHDF)",
    "or sustained low-efficiency dialysis (SLED) (Roberts 2025, SMARRT study).",
    "Total and unbound pre-filter plasma, total and unbound post-filter plasma",
    "and effluent concentrations were fitted jointly following the Broeker et",
    "al. framework: total clearance is a body clearance (lcl, raised by urine",
    "output >= 100 mL/24h) plus an RRT clearance (lcl_crrt) that scales as a",
    "power of RRT intensity (dialysate plus replacement fluid flow, normalised",
    "to 2.2 L/h). The RRT arm is gated by RRT_CRRT_ACTIVE so it switches off",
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
    central = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE)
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
        "covariate on the RRT clearance, (intensity / 2.2 L/h)^0.55 (Supplement 1 p. 8;",
        "2.2 L/h is the cohort median), and denominator of the effluent observation",
        "equation (Supplement 1 Eq. 2). Stored in mL/h and divided by 1000 inside",
        "model(). Development-cohort medians: 2300 (IQR 2000-3000) mL/h for CRRT and",
        "12,000 mL/h dialysate flow for SLED (Table 1, piperacillin/tazobactam column).",
        "Meaningful only while RRT_CRRT_ACTIVE = 1."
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
        "session length (Supplement 1 Tables P-Q)."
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
        "(Supplement 1 p. 8; the printed '< 100' sign is missing from the tazobactam",
        "sentence, but the Table F footnote reads 'urine output >= 100mL/24h'). Median",
        "68 (IQR 14-204) mL/24h (Table 1)."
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
        "mL/min for CRRT (Table 1)."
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
    n_observations = "883 total pre-filter (88 unbound), 836 total post-filter (85 unbound) and 369 effluent tazobactam concentrations",
    age_range = "adults; mean 62.3 (SD 15.3) years",
    weight_range = "mean 83.2 (SD 26.9) kg",
    sex_female_pct = 34.9,
    disease_state = paste(
      "Critically ill adults with severe acute kidney injury receiving piperacillin/",
      "tazobactam and renal replacement therapy in 22 ICUs; mean APACHE II 25.3, 75.5% on",
      "vasopressors, 83.0% mechanically ventilated."
    ),
    dose_range = "Clinician-chosen; median 1.5 (IQR 1.5-2) g/day tazobactam with 12 g/day piperacillin (8:1), short, extended or continuous infusions",
    regions = "12 countries (SMARRT study, ACTRN12613000241730, plus contemporary PK studies)",
    renal_function = paste(
      "RRT modality CVVHF 21.7%, CVVHD 15.1%, CVVHDF 54.7%, SLED 8.5%; CRRT intensity",
      "2300 (2000-3000) mL/h; urine output 68 (14-204) mL/24h."
    ),
    notes = paste(
      "Model-development cohort of Roberts 2025 Table 1 (n = 106, shared with the",
      "piperacillin model). Not externally validated (no external tazobactam data).",
      "Monolix 2024R1 (SAEM)."
    )
  )

  ini({
    # Structural parameters -- Supplement 1 Table F (final model).
    lcl <- log(0.51); label("Body (non-RRT) clearance CLbody, urine output < 100 mL/24h (L/h)") # Table F: CLbody 0.51 (RSE 22.1%)
    lcl_crrt <- log(1.9); label("RRT clearance CLRRT at an intensity of 2.2 L/h (L/h)") # Table F: CLRRT 1.9 (RSE 2.2%)
    lvc <- log(15.6); label("Central volume of distribution Vc (L)") # Table F: Vc 15.6 L (RSE 8.1%)
    lvp <- log(11.8); label("Peripheral volume of distribution Vp (L)") # Table F: Vp 11.8 L (RSE 7.8%)
    lq <- log(13.2); label("Intercompartmental clearance Q (L/h)") # Table F: Q 13.2 L/h (RSE 25.9%)

    # Unbound fractions, logit-normal in Monolix (Supplement 1 p. 4); no
    # random effects.
    logitfu_prefilter <- log(0.96 / (1 - 0.96)); label("Logit of the pre-filter plasma unbound fraction (unitless)") # Table F: fu,pre 0.96 (RSE 2.3%)
    logitfu_postfilter <- log(0.95 / (1 - 0.95)); label("Logit of the post-filter plasma unbound fraction (unitless)") # Table F: fu,post 0.95 (RSE 3.1%)

    # Covariate effects -- Supplement 1 p. 8:
    #   CLRRT = 1.9 * (intensity/2.2)^0.55;  CLbody = 0.51 * exp(1.1 * urine_output)
    cov_rrt_crrt_effluent_flow_cl_crrt <- 0.55; label("Power exponent of RRT intensity/2.2 L/h on CLRRT (unitless)") # Table F: theta_INTENSITY 0.55 (RSE 8.3%)
    cov_urine_vol_24h_cl <- 1.1; label("Exponential effect of urine output >= 100 mL/24h on CLbody (unitless)") # Table F: theta_URINE_OUTPUT 1.1 (RSE 30.6%)

    # Inter-individual variability -- Table F, SD (Monolix omega).
    etalcl ~ 0.5776 # Table F: IIV_CLbody SD 0.76 -> 0.76^2
    etalcl_crrt ~ 0.0225 # Table F: IIV_CLRRT SD 0.15 -> 0.15^2
    etalvc ~ 0.25 # Table F: IIV_Vc SD 0.50 -> 0.50^2
    etalvp ~ 0.2304 # Table F: IIV_Vp SD 0.48 -> 0.48^2
    etalq ~ 3.24 # Table F: IIV_Q SD 1.8 -> 1.8^2

    # Inter-occasion variability -- Table F, SD (Monolix gamma).
    etaiov_lcl ~ 1.21 | OCC # Table F: IOV_CLbody SD 1.1 -> 1.1^2
    etaiov_lcl_crrt ~ 0.0064 | OCC # Table F: IOV_CLRRT SD 0.08 -> 0.08^2
    etaiov_lvc ~ 0.1225 | OCC # Table F: IOV_Vc SD 0.35 -> 0.35^2

    # Residual error -- Table F.
    addSd <- 0.75; label("Additive residual error, pre-filter total concentration (mg/L)") # Table F: additive error Cp(pre) 0.75
    propSd <- 0.10; label("Proportional residual error, pre-filter total concentration (fraction)") # Table F: proportional error Cp(pre) 0.10
    propSd_Cpostfilter <- 0.18; label("Proportional residual error, post-filter total concentration (fraction)") # Table F: proportional error Cp(post) 0.18
    propSd_Cc_unbound <- 0.17; label("Proportional residual error, pre-filter unbound concentration (fraction)") # Table F: proportional error Cp(pre) unbound 0.17
    propSd_Cpostfilter_unbound <- 0.22; label("Proportional residual error, post-filter unbound concentration (fraction)") # Table F: proportional error Cp(post) unbound 0.22
    propSd_Ceffluent <- 0.18; label("Proportional residual error, effluent concentration (fraction)") # Table F: proportional error Ceffl 0.18
  })

  model({
    # Urine-output category (Supplement 1 p. 8 / Table F footnote): 1 when
    # >= 100 mL/24h.
    urine_ge100 <- (URINE_VOL_24H >= 100)

    # RRT clearance, gated off between SLED sessions. Intensity in L/h.
    intensity <- RRT_CRRT_EFFLUENT_FLOW / 1000
    cl_crrt <- RRT_CRRT_ACTIVE * exp(lcl_crrt + etalcl_crrt + etaiov_lcl_crrt) *
      (intensity / 2.2)^cov_rrt_crrt_effluent_flow_cl_crrt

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

    # Supplement 1 Eq. 1 and 2 (Broeker framework), on total concentrations.
    # Qplasma = BFR (mL/min) * 0.06 * (1 - HCT/100) in L/h; floors keep the
    # observables finite when the circuit is off.
    plasma_flow_filter <- max(BFR * 0.06 * (1 - HCT / 100), 0.001)
    Cpostfilter <- Cc * max(1 - cl_crrt / plasma_flow_filter, 0.001)
    Ceffluent <- Cc * cl_crrt / max(intensity, 0.001)

    # Unbound concentrations (Supplement 1 p. 8).
    Cc_unbound <- Cc * fu_prefilter
    Cpostfilter_unbound <- Cpostfilter * fu_postfilter

    Cc ~ add(addSd) + prop(propSd) + combined1()
    Cpostfilter ~ prop(propSd_Cpostfilter)
    Cc_unbound ~ prop(propSd_Cc_unbound)
    Cpostfilter_unbound ~ prop(propSd_Cpostfilter_unbound)
    Ceffluent ~ prop(propSd_Ceffluent)
  })
}
