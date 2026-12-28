Roberts_2025_meropenem <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous meropenem in 128",
    "critically ill adults with acute kidney injury receiving continuous",
    "renal replacement therapy (CVVHF, CVVHD or CVVHDF) or sustained",
    "low-efficiency dialysis (SLED) (Roberts 2025, SMARRT study). Pre-filter",
    "plasma, post-filter plasma and effluent concentrations (all unbound) were",
    "fitted jointly following the Broeker et al. framework: total clearance is",
    "a body clearance (lcl, raised by urine output >= 500 mL/24h) plus an RRT",
    "clearance (lcl_crrt) that scales as a power of RRT intensity (dialysate",
    "plus replacement fluid flow, normalised to 4 L/h) and is higher under",
    "SLED. The RRT arm is gated by RRT_CRRT_ACTIVE so it switches off between",
    "SLED sessions. Post-filter and effluent concentrations are algebraic",
    "functions of the pre-filter concentration. Inter-individual and",
    "inter-occasion variability on all five structural parameters."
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
    central = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "RRT intensity: dialysate flow plus replacement (reposition) fluid flow of the extracorporeal circuit",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Roberts 2025 'RRT intensity', defined in Table 1 footnote c and Supplement 1",
        "p. 4 as the dialysate flow rate plus the replacement fluid flow rate (pre- and/or",
        "post-filter), i.e. WITHOUT net ultrafiltration; for SLED it is the dialysate",
        "flow alone. Supply that sum, not the total effluent flow, when it is known: the",
        "two differ by the net ultrafiltration rate. Power covariate on the RRT",
        "clearance, (intensity / 4 L/h)^0.39 (Supplement 1 p. 8; 4 L/h is the cohort",
        "median), and denominator of the effluent observation equation (Supplement 1",
        "Eq. 2). Stored in mL/h and divided by 1000 inside model(). Development-cohort",
        "medians: 3500 (IQR 3000-4000) mL/h for CRRT and 14,600 (12,000-16,200) mL/h",
        "dialysate flow for SLED (Table 1). Meaningful only while RRT_CRRT_ACTIVE = 1."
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
        "between sessions. The paper's equations do not print the gate, but its SLED",
        "dosing simulations are stratified by daily session length (6, 8 and 12 h;",
        "Supplement 1 Tables H-J and N-Q), which requires the RRT clearance to act only",
        "during the session. Median SLED session 314 (IQR 301-369) min (Table 1)."
      ),
      source_name = "(RRT running; implied by SLED session duration)"
    ),
    RRT_SLED_STATUS = list(
      description = "SLED modality indicator (1 = sustained low-efficiency dialysis, 0 = continuous RRT)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (continuous RRT: CVVHF, CVVHD or CVVHDF)",
      notes = paste(
        "Supplement 1 p. 8: 'SLED is a categorical variable that equals 0 when CRRT is",
        "used and 1 when SLED is used'; multiplies the meropenem RRT clearance by",
        "exp(0.48) = 1.62. 25/128 development patients (19.5%) received SLED (Table 1)."
      ),
      source_name = "SLED"
    ),
    URINE_VOL_24H = list(
      description = "24-hour urine output",
      units = "mL/24h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as the binary threshold (URINE_VOL_24H >= 500) on the body clearance",
        "(Supplement 1 p. 8: 'urine_output is a categorical variable that equals 0 when",
        "urine output is < 500 mL/24 and 1 when >= 500 mL/24h'). Median 50 (IQR 5-500)",
        "mL/24h; 39/128 (30.5%) >= 500 mL/24h (Table 1). Table 1 footnote b: where no",
        "measured value was available the category was taken from the SOFA urine",
        "sub-score."
      ),
      source_name = "urine_output"
    ),
    BFR = list(
      description = "Blood flow rate through the extracorporeal circuit",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only the post-filter observation equation (Supplement 1 Eq. 1), as the",
        "plasma flow BFR * 0.06 * (1 - HCT/100) in L/h. Median 180 (IQR 145-200) mL/min",
        "for CRRT and 228 (182-263) mL/min for SLED (Table 1)."
      ),
      source_name = "Blood flow"
    ),
    HCT = list(
      description = "Haematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Converts blood flow to plasma flow in the post-filter equation. Supplement 1",
        "p. 4 prints the adjusted flow as 'Blood flow (L/h) / Haematocrit', which gives a",
        "plasma flow four times the blood flow it is drawn from; the cited Broeker 2020",
        "framework uses blood flow * (1 - haematocrit), which is used here (see the",
        "vignette Errata). Mean 26.1 (SD 3.0) % (Table 1)."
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
      notes = "Tested (Supplement 1, covariates tested) and not retained. Mean 85.0 (SD 25.3) kg (Table 1)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Tested and not retained. Median 24 (IQR 21-28) g/L (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 128L,
    n_observations = 3339L,
    age_range = "adults; mean 60.1 (SD 14.4) years",
    weight_range = "mean 85.0 (SD 25.3) kg",
    sex_female_pct = 29.9,
    disease_state = paste(
      "Critically ill adults with severe acute kidney injury receiving meropenem and",
      "renal replacement therapy in 22 ICUs; mean APACHE II 25.1, 79.7% on vasopressors,",
      "75.6% mechanically ventilated; mainly respiratory and intra-abdominal infections."
    ),
    dose_range = "Clinician-chosen; median 3 (IQR 3-3) g/day, 67% short (< 1 h) and 33% extended/continuous infusions",
    regions = "12 countries (SMARRT study, ACTRN12613000241730, plus 8 contemporary PK studies)",
    renal_function = paste(
      "RRT modality CVVHF 21.1%, CVVHD 17.2%, CVVHDF 42.2%, SLED 19.5%; CRRT intensity",
      "3500 (3000-4000) mL/h; SLED dialysate flow 14,600 (12,000-16,200) mL/h; urine",
      "output 50 (5-500) mL/24h."
    ),
    notes = paste(
      "Model-development cohort of Roberts 2025 Table 1 (n = 128). 1551 pre-filter, 1231",
      "post-filter and 557 effluent unbound meropenem concentrations. External validation",
      "in 36 further patients gave MPE -5.2% and MAPE 25.8%. Monolix 2024R1 (SAEM)."
    )
  )

  ini({
    # Structural parameters -- Supplement 1 Table D (final model). Clearance
    # is the sum of body clearance (CLbody) and RRT clearance (CLRRT).
    lcl <- log(2.1); label("Body (non-RRT) clearance CLbody, urine output < 500 mL/24h (L/h)") # Table D: CLbody 2.1 (RSE 7.8%)
    lcl_crrt <- log(2.2); label("RRT clearance CLRRT at an intensity of 4 L/h under CRRT (L/h)") # Table D: CLRRT 2.2 (RSE 3.3%)
    lvc <- log(18.8); label("Central volume of distribution Vc (L)") # Table D: Vc 18.8 L (RSE 5.4%)
    lvp <- log(15.3); label("Peripheral volume of distribution Vp (L)") # Table D: Vp 15.3 L (RSE 5.9%)
    lq <- log(11.1); label("Intercompartmental clearance Q (L/h)") # Table D: Q 11.1 L/h (RSE 9.7%)

    # Covariate effects -- Supplement 1 p. 8 equations:
    #   CLRRT = 2.2 * (intensity/4)^0.39 * exp(0.48 * SLED)
    #   CLbody = 2.1 * exp(0.61 * urine_output)
    # Table D prints theta_INTENSITY = 0.48 (RSE 15.1%) and theta_SLED = 0.39
    # (RSE 31.8%), the reverse of the equation. Table D's own bootstrap column
    # resolves it: 0.39 with RSE 31.8% has Wald CI 0.15-0.63, matching the
    # theta_INTENSITY bootstrap 0.43 (0.13-0.74); 0.48 with RSE 15.1% has Wald
    # CI 0.34-0.62, matching the theta_SLED bootstrap 0.46 (0.31-0.66). The
    # equation pairing is used (vignette Errata).
    cov_rrt_crrt_effluent_flow_cl_crrt <- 0.39; label("Power exponent of RRT intensity/4 L/h on CLRRT (unitless)") # Supplement 1 p. 8 equation exponent 0.39 (Table D row theta_SLED, transposed)
    cov_rrt_sled_status_cl_crrt <- 0.48; label("Exponential effect of SLED (vs CRRT) on CLRRT (unitless)") # Supplement 1 p. 8 equation exp(0.48*SLED) (Table D row theta_INTENSITY, transposed)
    cov_urine_vol_24h_cl <- 0.61; label("Exponential effect of urine output >= 500 mL/24h on CLbody (unitless)") # Table D: theta_URINE_OUTPUT 0.61 (RSE 20.0%)

    # Inter-individual variability -- Table D, reported as SD (Monolix omega);
    # variance = SD^2.
    etalcl ~ 0.25 # Table D: IIV_CLbody SD 0.5 -> 0.5^2
    etalcl_crrt ~ 0.0729 # Table D: IIV_CLRRT SD 0.27 -> 0.27^2
    etalvc ~ 0.2601 # Table D: IIV_Vc SD 0.51 -> 0.51^2
    etalvp ~ 0.2601 # Table D: IIV_Vp SD 0.51 -> 0.51^2
    etalq ~ 0.5625 # Table D: IIV_Q SD 0.75 -> 0.75^2

    # Inter-occasion variability -- Table D, SD (Monolix gamma); variance = SD^2.
    etaiov_lcl ~ 0.25 | OCC # Table D: IOV_CLbody SD 0.50 -> 0.50^2
    etaiov_lcl_crrt ~ 0.0256 | OCC # Table D: IOV_CLRRT SD 0.16 -> 0.16^2
    etaiov_lvc ~ 0.0625 | OCC # Table D: IOV_Vc SD 0.25 -> 0.25^2
    etaiov_lvp ~ 0.0676 | OCC # Table D: IOV_Vp SD 0.26 -> 0.26^2
    etaiov_lq ~ 0.2704 | OCC # Table D: IOV_Q SD 0.52 -> 0.52^2

    # Residual error -- Table D.
    propSd <- 0.10; label("Proportional residual error, pre-filter unbound concentration (fraction)") # Table D: proportional error Cp(pre) 0.10
    propSd_Cpostfilter <- 0.12; label("Proportional residual error, post-filter unbound concentration (fraction)") # Table D: proportional error Cp(post) 0.12
    addSd_Ceffluent <- 4.7; label("Additive residual error, effluent concentration (mg/L)") # Table D: additive error Ceffl 4.7
    propSd_Ceffluent <- 0.16; label("Proportional residual error, effluent concentration (fraction)") # Table D: proportional error Ceffl 0.16
  })

  model({
    # Urine-output category (Supplement 1 p. 8): 1 when >= 500 mL/24h.
    urine_ge500 <- (URINE_VOL_24H >= 500)

    # RRT clearance, gated off between SLED sessions. Intensity in L/h.
    intensity <- RRT_CRRT_EFFLUENT_FLOW / 1000
    cl_crrt <- RRT_CRRT_ACTIVE * exp(lcl_crrt + etalcl_crrt + etaiov_lcl_crrt) *
      (intensity / 4)^cov_rrt_crrt_effluent_flow_cl_crrt *
      exp(cov_rrt_sled_status_cl_crrt * RRT_SLED_STATUS)

    cl <- exp(lcl + etalcl + etaiov_lcl + cov_urine_vol_24h_cl * urine_ge500) + cl_crrt
    vc <- exp(lvc + etalvc + etaiov_lvc)
    vp <- exp(lvp + etalvp + etaiov_lvp)
    q <- exp(lq + etalq + etaiov_lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Pre-filter unbound plasma concentration (meropenem was assayed unbound
    # only, so the central concentration is the unbound concentration).
    Cc <- central / vc

    # Supplement 1 Eq. 1 and 2 (Broeker framework):
    #   Cp(post) = Cp(pre) * (1 - CLRRT / Qplasma)
    #   Ceffl    = Cp(pre) * CLRRT / RRT intensity
    # Qplasma = BFR (mL/min) * 0.06 * (1 - HCT/100) in L/h. The floors keep the
    # observables finite when the circuit is off (BFR or intensity 0) and do
    # not bind at the flows the paper reports.
    plasma_flow_filter <- max(BFR * 0.06 * (1 - HCT / 100), 0.001)
    Cpostfilter <- Cc * max(1 - cl_crrt / plasma_flow_filter, 0.001)
    Ceffluent <- Cc * cl_crrt / max(intensity, 0.001)

    Cc ~ prop(propSd)
    Cpostfilter ~ prop(propSd_Cpostfilter)
    Ceffluent ~ add(addSd_Ceffluent) + prop(propSd_Ceffluent) + combined1()
  })
}
