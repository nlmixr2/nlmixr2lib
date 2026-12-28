Bukkems_2026_lorlatinib <- function() {
  description <- paste(
    "Two-compartment population PK model for oral lorlatinib in adult",
    "real-world patients with ALK-positive non-small cell lung cancer",
    "at steady state (Bukkems 2026; N = 150, France and the Netherlands).",
    "Refit of the Chen 2021 license-holder model to routine TDM data:",
    "sequential zero-order (D1 = 1.148 h) then first-order (ka = 3.113",
    "1/h) absorption with F = 0.759 and IIV on ka all fixed to Chen 2021;",
    "CL, Vc, Q and Vp re-estimated with estimated body-weight exponents",
    "(reference 75 kg) shared by CL/Q and by Vc/Vp; IIV on CL only;",
    "proportional residual error. No auto-induction or dose effect on CL",
    "(the steady-state maximal clearance is used throughout)."
  )
  reference <- paste(
    "Bukkems LH, Blanchet B, Arrondeau J, Wislez M, Wang Y, Guchelaar HJ,",
    "Smit E, Moes DJAR, Puszkiel A. (2026). From Clinical Trials to",
    "Real-World Patients: Population Pharmacokinetics and Precision Dosing",
    "Simulations of Lorlatinib. Clin Pharmacokinet.",
    "doi:10.1007/s40262-026-01697-3"
  )
  vignette <- "Bukkems_2026_lorlatinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL and Q (shared estimated exponent",
        "cov_wt_cl_q = 0.511) and on Vc and Vp (shared estimated exponent",
        "cov_wt_vc_vp = 1.16), reference 75 kg (Supplemental Material 3",
        "$PK: (BWT/75)**THETA(10) and (BWT/75)**THETA(11)). Missing body",
        "weight (11 patients, 7%) was imputed as 70 kg in the analysis",
        "(Table 1 footnote a)."
      ),
      source_name = "BWT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested as a covariate on the model parameters (Methods",
        "'Development of a Refined Population PK Model') but not",
        "retained in the final model."
      ),
      source_name = "age"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "lorlatinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lorlatinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lorlatinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 150L,
    n_studies = 1L,
    n_observations = 252L,
    age_range = "adults (> 18 years); IQR 49-72 years",
    age_median = "63 years",
    weight_range = "45-121 kg (observed range quoted in the missing-weight sensitivity analysis); IQR 63-90 kg",
    weight_median = "71 kg",
    sex_female_pct = 57,
    disease_state = "ALK-positive non-small cell lung cancer treated with lorlatinib in routine clinical care",
    dose_range = "25 mg every 2 days to 200 mg once daily orally (61% of samples at 100 mg QD)",
    regions = "France (Paris Public Hospitals, n = 144) and the Netherlands (Leiden University Medical Centre, n = 6)",
    notes = paste(
      "Bukkems 2026 Table 1 (baseline characteristics) and Results",
      "'Patients and Data'. Retrospective routine-TDM data, 1 (range",
      "1-7) observations per patient; 104 of 252 samples were taken",
      "20-28 h post-dose. Only 2 samples were drawn within 7.25 days of",
      "treatment start, so the model describes steady state (maximal,",
      "auto-induced clearance) and should only be used in that setting",
      "(Discussion)."
    )
  )

  ini({
    # Structural PK -- Supplemental Material 3 final NONMEM $THETA
    # (rounded in Table 2). Typical values at the 75 kg reference weight.
    lcl <- log(13.6866); label("Clearance CL at 75 kg (L/h)") # Suppl. Material 3 THETA(1) 13.6866; Table 2 'Clearance (L/h)' 13.7
    lvc <- log(171.233); label("Central volume Vc at 75 kg (L)") # Suppl. Material 3 THETA(2) 171.233; Table 2 'Central volume of distribution (L)' 171
    lq <- log(29.5404); label("Intercompartmental clearance Q at 75 kg (L/h)") # Suppl. Material 3 THETA(4) 29.5404; Table 2 'Intercompartment clearance (L/h)' 29.5
    lvp <- log(138.249); label("Peripheral volume Vp at 75 kg (L)") # Suppl. Material 3 THETA(5) 138.249; Table 2 'Peripheral volume of distribution (L)' 138

    # Absorption -- fixed to Chen 2021 (doi:10.1002/psp4.12585) because
    # absorption-phase sampling was sparse (Results 'Refined Population PK
    # Model with Real-World Data').
    lka <- fixed(log(3.113)); label("First-order absorption rate constant ka (1/h)") # Suppl. Material 3 THETA(3) '3.113 FIX'; Table 2 'Ka (h-1, fixed)' 3.11
    lfdepot <- fixed(log(0.759)); label("Oral bioavailability F (fraction)") # Suppl. Material 3 THETA(6) '0.759 FIX'; Table 2 'Bioavailability (fixed)' 0.76
    ld1 <- fixed(log(1.148)); label("Zero-order input duration into the depot D1 (h)") # Suppl. Material 3 THETA(7) '1.148 FIX'; Table 2 'Duration of absorption (h, fixed)' 1.15

    # Estimated body-weight power exponents, reference 75 kg
    cov_wt_cl_q <- 0.510816; label("Body-weight exponent on CL and Q (unitless)") # Suppl. Material 3 THETA(10) 0.510816; Table 2 'Bodyweight on CL/Q' 0.51
    cov_wt_vc_vp <- 1.16048; label("Body-weight exponent on Vc and Vp (unitless)") # Suppl. Material 3 THETA(11) 1.16048; Table 2 'Bodyweight on Vc/Vp' 1.16

    # IIV (NONMEM $OMEGA, log-scale variances). The $OMEGA on V2 is
    # '0 FIX' and is omitted.
    etalcl ~ 0.0579272 # Suppl. Material 3 $OMEGA(1,1) 0.0579272; Table 2 'IIV on clearance (CV%)' 24.4 = sqrt(exp(0.0579)-1)
    etalka ~ fixed(2.329) # Suppl. Material 3 $OMEGA(3,3) 2.329 taken from Chen 2021; Table 2 'IIV on Ka (CV%)' 305

    # Residual error: W = SQRT(THETA(8)**2*IPRED**2 + THETA(9)**2) with
    # THETA(9) additive '0 FIX' and $SIGMA 1 FIX -> proportional only.
    propSd <- 0.243581; label("Proportional residual error (fraction)") # Suppl. Material 3 THETA(8) 0.243581; Table 2 'Proportional error (%)' 24.4
  })

  model({
    # Individual PK parameters (Suppl. Material 3 $PK)
    cl <- exp(lcl + etalcl) * (WT / 75)^cov_wt_cl_q
    vc <- exp(lvc) * (WT / 75)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 75)^cov_wt_cl_q
    vp <- exp(lvp) * (WT / 75)^cov_wt_vc_vp
    ka <- exp(lka + etalka)
    d1 <- exp(ld1)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ADVAN4 TRANS4: sequential zero-order (D1, RATE = -2 on the depot
    # dose) then first-order absorption into a two-compartment system
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)
    dur(depot) <- d1

    # Dose in mg, volumes in L: S2 = V2/1000 gives ng/mL
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
