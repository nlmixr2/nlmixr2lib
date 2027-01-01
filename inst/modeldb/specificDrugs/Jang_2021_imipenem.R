Jang_2021_imipenem <- function() {
  description <- paste(
    "One-compartment intravenous Monte Carlo simulation PK model for imipenem",
    "(given as imipenem/cilastatin/relebactam) in critically ill anuric adults",
    "receiving continuous renal replacement therapy (CRRT) (Jang 2021). Total",
    "clearance is the sum of non-renal clearance and CRRT transmembrane",
    "clearance (sieving coefficient x effluent flow rate, gated on",
    "RRT_CRRT_ACTIVE), with weight-normalized central volume of distribution",
    "and log-normal inter-individual variability on volume, non-renal",
    "clearance, sieving coefficient, and plasma unbound fraction (clamped to",
    "<= 1 per Table 2)."
  )
  reference <- paste(
    "Jang SM, Yessayan L, Dean M, Costello G, Katwaru R, Mueller BA.",
    "Imipenem/Relebactam Ex Vivo Clearance during Continuous Renal",
    "Replacement Therapy. Antibiotics (Basel). 2021;10(10):1184.",
    "doi:10.3390/antibiotics10101184.",
    "Ex vivo sieving/saturation coefficients in Table 1; Monte Carlo",
    "simulation inputs in Table 2 (imipenem clinical PK from Lewis et al.",
    "2016, weight from VA/NIH ATN trial Palevsky et al. 2008).",
    sep = " "
  )
  vignette <- "Jang_2021_imipenem_relebactam_crrt"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "imipenem",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Multiplies the weight-normalized central volume (L/kg) directly:",
        "vc = Vd_kg * WT. Table 2 simulates adult weight as a log-Gaussian",
        "distribution with arithmetic mean 86.6 +/- 29.2 kg truncated at",
        ">= 40 kg (from the ATN trial, Palevsky et al. 2008). Table 2 also",
        "reports weight correlations r^2 = 0.17 with Vd and r^2 = 0.013 with",
        "non-renal clearance for the Crystal Ball virtual-cohort generator."
      ),
      source_name = "Weight"
    ),
    RRT_CRRT_ACTIVE = list(
      description = "Continuous renal replacement therapy active indicator (1 = CRRT running, 0 = off CRRT)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CRRT not running; anuric non-renal clearance only)",
      notes = paste(
        "Time-varying gate multiplying the transmembrane clearance arm",
        "cl_crrt = sc_crrt * (RRT_CRRT_EFFLUENT_FLOW / 1000) * RRT_CRRT_ACTIVE.",
        "Jang 2021 simulated continuous uninterrupted CVVH (set to 1 throughout",
        "the 48-h simulation; Discussion notes uninterrupted CRRT as an",
        "assumption)."
      ),
      source_name = "CVVH active"
    ),
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "Total CRRT effluent flow rate (ultrafiltrate and/or dialysate flow rate)",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Divided by 1000 inside model() to obtain L/h. Section 4.6 models the",
        "KDIGO-recommended CVVH effluent rate of 25 mL/kg/h, so for a subject",
        "of body weight WT (kg), set RRT_CRRT_EFFLUENT_FLOW = 25 * WT (e.g.,",
        "2165 mL/h at 86.6 kg). Ex vivo continuous hemofiltration (Section 4.3)",
        "used post-filter replacement at 16.7, 33.3 and 50 mL/min (1000-3000",
        "mL/h), where CLTM = SC * Quf, and continuous hemodialysis (Section 4.4)",
        "used dialysate flows of 16.7-100 mL/min (1000-6000 mL/h), where",
        "CLTM = SA * Qd with SA ~= SC ~= 1."
      ),
      source_name = "Qeff"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 5000L,
    n_studies = 1L,
    weight_range = "mean 86.6 +/- 29.2 kg, lower limit 40 kg (no upper limit; Table 2, from ATN trial)",
    disease_state = "Simulated critically ill anuric adults with acute kidney injury receiving continuous venovenous hemofiltration (CVVH)",
    renal_function = "Anuric (residual renal clearance = 0); CVVH effluent rate 25 mL/kg/h (KDIGO guideline)",
    dose_range = "Imipenem 200, 300, 400, 500, or 600 mg IV every 6 h for 48 h (administered as 0.5-1.5 g imipenem/cilastatin/relebactam)",
    notes = paste(
      "No human subjects were enrolled in this study. The authors measured",
      "ex vivo degradation, adsorption, sieving coefficients (SC, post-filter",
      "CH, n = 6 per filter), and saturation coefficients (SA, CHD, n = 6 per",
      "filter) in pH-regulated citrate-anticoagulated bovine blood at 37 C",
      "using HF1400 (polyarylethersulfone) and M150 (AN69) hemodiafilters on a",
      "Braun-Diapact CRRT circuit (Sections 4.1-4.4, Table 1), then combined",
      "the ex vivo SC with clinical imipenem PK parameters (Lewis et al. 2016)",
      "and ATN trial weights (Palevsky et al. 2008) in Oracle Crystal Ball",
      "Monte Carlo simulations of 5,000 virtual subjects per regimen (Section",
      "4.6, Table 2). Cilastatin was not assessed or simulated."
    )
  )

  ini({
    # Table 2 reports arithmetic mean +/- SD for log-Gaussian (Oracle Crystal
    # Ball) distributions with preset truncation limits. In Crystal Ball's
    # mean/SD log-normal parameterisation, omega^2 = log(1 + (SD/mean)^2) and
    # geometric median = mean / sqrt(1 + (SD/mean)^2).
    lvc <- log(0.326184)
    label("Weight-normalized central volume of distribution (L/kg)") # Table 2, Imipenem 'Vd (L/kg)' = 0.34 +/- 0.1 (limits 0.21-0.63); median = 0.34 / sqrt(1 + (0.1/0.34)^2)
    lcl_nonrenal <- log(5.808769)
    label("Non-renal clearance (L/h)") # Table 2, Imipenem 'NR CL (mL/min)' = 100.5 +/- 28 (limits 53-160), converted to 6.03 +/- 1.68 L/h (* 60/1000); median = 6.03 / sqrt(1 + (28/100.5)^2)
    lsieving_crrt <- log(0.980581)
    label("CRRT hemodiafilter sieving coefficient (unitless)") # Table 2, Imipenem 'Sieving coefficient' = 1 +/- 0.2 (limits 0-1); median = 1 / sqrt(1 + (0.2/1)^2)
    lfu <- log(0.784465)
    label("Fraction of imipenem unbound in plasma (unitless)") # Table 2, Imipenem 'Free Fraction' = 0.8 +/- 0.16 (limits 0-1); median = 0.8 / sqrt(1 + (0.16/0.8)^2)

    # Inter-individual variability: log-normal variances omega^2 = log(1 + CV^2)
    # from Table 2 mean +/- SD. Note: Crystal Ball also applied preset min-max
    # truncation limits and weight correlations (r^2 = 0.17 with Vd, r^2 = 0.013
    # with NR CL), which are applied at cohort generation in the vignette.
    etalvc ~ 0.082966 # Table 2, Imipenem 'Vd (L/kg)' 0.34 +/- 0.1 (CV 29.41%) -> log(1 + (0.1/0.34)^2)
    etalcl_nonrenal ~ 0.074757 # Table 2, Imipenem 'NR CL (mL/min)' 100.5 +/- 28 (CV 27.86%) -> log(1 + (28/100.5)^2)
    etalsieving_crrt ~ 0.039221 # Table 2, Imipenem 'Sieving coefficient' 1 +/- 0.2 (CV 20.00%) -> log(1 + (0.2/1)^2)
    etalfu ~ 0.039221 # Table 2, Imipenem 'Free Fraction' 0.8 +/- 0.16 (CV 20.00%) -> log(1 + (0.16/0.8)^2)

    # Residual error: Monte Carlo simulation study; no assay error reported.
    propSd <- fixed(0)
    label("Proportional residual SD; not reported in the source (fraction)")
  })

  model({
    # 1. Individual PK parameters
    vc <- exp(lvc + etalvc) * WT
    cl_nonren <- exp(lcl_nonrenal + etalcl_nonrenal)
    sieving_crrt <- min(exp(lsieving_crrt + etalsieving_crrt), 1)
    fu <- min(exp(lfu + etalfu), 1)

    # CRRT transmembrane clearance (L/h): post-filter CVVH CLTM = SC * Qeff
    # (Section 4.3, Table 2), gated on RRT_CRRT_ACTIVE.
    cl_crrt <- sieving_crrt * (RRT_CRRT_EFFLUENT_FLOW / 1000) * RRT_CRRT_ACTIVE
    cl <- cl_nonren + cl_crrt

    # 2. Micro-constant and ODE system (one-compartment linear IV PK)
    kel <- cl / vc
    d/dt(central) <- -kel * central

    # 3. Total (Cc) and unbound (Cu) plasma concentrations (mg/L)
    Cc <- central / vc
    Cc_unbound <- fu * Cc
    Cc ~ prop(propSd)
  })
}
