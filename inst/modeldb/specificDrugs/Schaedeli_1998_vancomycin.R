Schaedeli_1998_vancomycin <- function() {
  description <- "Two-compartment population PK model for intravenous vancomycin in adults on long-term high-flux intermittent hemodialysis (Schaedeli 1998; 26 patients, 19 in the model-building fit). Central volume is proportional to post-dialysis body weight. A residual (interdialytic) total body clearance acts throughout: a basic endogenous clearance, plus a linear residual-renal term in residual creatinine clearance for patients with CLCR >= 2 mL/min. While a dialysis session runs (RRT_HEMODIAL_ACTIVE = 1) a vancomycin dialyser clearance is added from the central compartment, proportional to the in vivo urea dialyser clearance estimated from single-pool Kt/V. The post-dialysis rebound is carried by redistribution from the peripheral compartment. Event tables should carry a zero-amount dose record at the start and end of every dialysis session (or be solved with hmax of about 1 h): after a long dose-free interval the default LSODA solver can step across a session without switching the dialysis clearance on."
  reference <- "Schaedeli F, Uehlinger DE. Urea kinetics and dialysis treatment time predict vancomycin elimination during high-flux hemodialysis. Clin Pharmacol Ther. 1998;63(1):26-38. doi:10.1016/S0009-9236(98)90118-7"
  vignette <- "Schaedeli_1998_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  # The residual-clearance IIV is reported separately for the two CLCR strata
  # (Table III: 90% CV below 2 mL/min, 32% CV at or above), so the upper
  # stratum carries its own eta. Its typical value is the composite
  # b + c * CLCR, which is not a single ini() parameter.
  paper_specific_etas <- c("etalcl_rrf")

  covariateData <- list(
    WT = list(
      description = "Body weight after dialysis (dry body weight)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Schaedeli 1998 Appendix I: 'WT is body weight after dialysis'; Vc = a * WT with a = 0.164 L/kg (Table III, expanded model). Table II dry body weight 64.7 +/- 13.6 kg (median 63.6, range 42.2-101.3).",
      source_name = "WT"
    ),
    CRCL = list(
      description = "Residual creatinine clearance measured by 24-h urine collection (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Schaedeli 1998 Methods (Study population): residual CLCR measured within 3 months by 24-h urine collection; Table II (12 patients with residual renal function): 4.5 +/- 4.3 mL/min, median 3.0, range <1 to 13. Anuric patients enter as 0. Appendix II: CL_R = b + c * CLCR with c = 0 when CLCR < 2 mL/min, so values below 2 mL/min contribute nothing and also select the 90% CV residual-clearance IIV stratum.",
      source_name = "CLCR"
    ),
    RRT_HEMODIAL_ACTIVE = list(
      description = "Hemodialysis-active indicator (1 during a dialysis session, 0 otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (interdialytic interval)",
      notes = "Schaedeli 1998 Methods (Pharmacokinetic and data analysis) and Appendix I: the dialysis clearance was 'turned on (at the beginning of dialysis session) and off (at the end of dialysis session) by an indicator variable' I. Session length 3.6 +/- 0.3 h (range 2.8-4.2, Table II).",
      source_name = "I"
    ),
    RRT_HEMODIAL_UREA_CL = list(
      description = "In vivo urea dialyser clearance of the current hemodialysis session, estimated from single-pool Kt/V as spKt/V * V / t",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Schaedeli 1998 CLD_BUN. Methods: 'In vivo urea dialysis clearance values were calculated from the single-pool ... estimation of Kt/V, in which V = total body water and t is the dialysis treatment time'. spKt/V = -ln(R - 0.03) + (4 - 3.5 * R) * UF / WT (Appendix III; R = post/pre-dialysis BUN ratio, UF = ultrafiltrate in L, WT = post-dialysis weight); V from the Hume-Weyers total-body-water equations (Appendix IV): male 0.195 * H + 0.297 * WT - 14.01, female 0.345 * H + 0.184 * WT - 35.27 (H in cm, WT in kg). For the Figure 3B nomogram the authors take V = 0.58 * WT. Table II session spKt/V 1.24 +/- 0.276 (0.52-1.92). Constant within a session; only read while RRT_HEMODIAL_ACTIVE = 1.",
      source_name = "CLD_BUN"
    )
  )

  covariatesDataExcluded <- list(
    UF = list(
      description = "Ultrafiltration volume / flow rate during dialysis",
      units = "L",
      type = "continuous",
      notes = "Schaedeli 1998 Results: ultrafiltration flow rate as an additional contribution to dialysis clearance 'did not result in a better fit'; not retained. Enters only the spKt/V calculation used to derive RRT_HEMODIAL_UREA_CL."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 26L,
    n_studies = 1L,
    age_range = "26-86 years (mean 62 +/- 15.2, median 65; Table II)",
    weight_range = "42.2-101.3 kg dry body weight (mean 64.7 +/- 13.6, median 63.6; Table II)",
    sex_female_pct = 38.5,
    race_ethnicity = "Not reported (single centre, Bern, Switzerland)",
    disease_state = "End-stage renal disease on long-term high-flux intermittent hemodialysis (two sessions per week n = 7, three per week n = 19), receiving vancomycin for infection therapy or prophylaxis. 14 patients anuric; 12 with residual creatinine clearance <1 to 13 mL/min.",
    dose_range = "Vancomycin 1000 mg or 500 mg as an IV infusion over approximately 20 min after a hemodialysis session; 14.6 +/- 4.2 mg/kg (range 6.4-22.6). 31 infusions and 32 dialysis sessions over 30 observation periods of 5-9 days.",
    regions = "Switzerland",
    renal_function = "Residual CLCR (24-h urine) 4.5 +/- 4.3 mL/min, median 3.0, range <1-13 in the 12 patients with residual function; the other 14 anuric.",
    dialysis = "High-flux dialysers CT 110, CT 190 (cellulose triacetate), F 60, F 80, F8 (polysulfone), B2 1.2 H (PMMA) (Table I). Session 3.6 +/- 0.3 h, blood flow 293 +/- 63 mL/min, dialysate flow 500 mL/min, ultrafiltration 1.2 +/- 0.9 L, spKt/V 1.24 +/- 0.276 (Table II).",
    notes = "Model built on group I (20 patients, of whom 19 with 152 HPLC serum concentrations entered the fit after one exclusion); group II (6 patients, 33 concentrations) was held out for prospective evaluation. NONMEM, ADVAN3, first-order estimation; proportional IIV and residual error."
  )

  ini({
    # Table III, 'Expanded model' column (final model, Appendix II).
    lvc <- log(0.164); label("Central volume of distribution per kg post-dialysis body weight (L/kg)") # Table III Vc = 0.164 L/kg (22% CV)
    lk12 <- log(0.872); label("Central-to-peripheral rate constant k12 (1/h)") # Table III k12 = 0.872 1/h
    lk21 <- log(0.162); label("Peripheral-to-central rate constant k21 (1/h)") # Table III k21 = 0.162 1/h
    # CL_R = b + c * CLCR (Appendix II); b = 2.25 mL/min = 2.25 * 60 / 1000 L/h
    lcl <- log(0.135); label("Basic endogenous (residual total body) clearance b (L/h)") # Table III CL_R = 2.25 mL/min (both CLCR strata)
    cov_crcl_cl <- 0.585; label("Residual-renal slope c of CL_R on CLCR, applied for CLCR >= 2 mL/min (unitless)") # Table III CL_R = 2.25 + 0.585 * CLCR if CLCR >= 2
    # CLD_V = d * CLD_BUN (Appendix II), written as a clearance at a urea
    # dialyser clearance of 1 mL/min: 0.336 mL/min = 0.336 * 60 / 1000 L/h
    lcl_hemodialysis <- log(0.02016); label("Vancomycin dialyser clearance per 1 mL/min of urea dialyser clearance, d (L/h)") # Table III CLD_V = 0.336 * CLD_BUN (13% CV)

    # IIV: NONMEM proportional model (Methods), CV = sqrt(omega^2); carried
    # as exponential etas with omega^2 = log(1 + CV^2), which keeps the
    # reported CV and keeps clearances positive at 90% CV.
    etalvc ~ 0.04727 # Table III Vc 22% CV: log(1 + 0.22^2)
    etalcl ~ 0.59333 # Table III CL_R if CLCR < 2, 90% CV: log(1 + 0.90^2)
    etalcl_rrf ~ 0.09752 # Table III CL_R if CLCR >= 2, 32% CV: log(1 + 0.32^2)
    etalcl_hemodialysis ~ 0.01676 # Table III CLD_V 13% CV: log(1 + 0.13^2)

    propSd <- 0.13; label("Proportional residual error (fraction)") # Table III residual error 13% CV
  })

  model({
    vc <- exp(lvc + etalvc) * WT
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # Residual (interdialytic) clearance, Appendix II: CL_R = b + c * CLCR
    # with c = 0 below 2 mL/min; the two strata carry separate IIV.
    rrf <- 0
    if (CRCL >= 2) {
      rrf <- 1
    }
    cl_low <- exp(lcl + etalcl)
    cl_high <- (exp(lcl) + cov_crcl_cl * CRCL * 60 / 1000) * exp(etalcl_rrf)

    # Dialyser clearance, Appendix II: CLD_V = d * CLD_BUN (CLD_BUN in mL/min)
    cl_hemodialysis <- exp(lcl_hemodialysis + etalcl_hemodialysis) * RRT_HEMODIAL_UREA_CL

    # Appendix I: dA1/dt = k21*A2 - k12*A1 - kr*A1 - I*kd*A1 with kr = CL_R/Vc
    # and kd = CLD_V/Vc. The gated sum is assigned to cl itself.
    cl <- (1 - rrf) * cl_low + rrf * cl_high + RRT_HEMODIAL_ACTIVE * cl_hemodialysis
    kel <- cl / vc

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
