Petermann_2026_rifampicin <- function() {
  description <- paste(
    "One-compartment population PK model for oral standard- and high-dose",
    "rifampicin (10-50 mg/kg once daily) in Tanzanian (KIDH) and South African",
    "(HIGHRIF1) adults with pulmonary tuberculosis over the first two weeks of",
    "treatment (the 'TuberXpert' model; Petermann 2026). Absorption is a lag",
    "time followed by two sequential first-order steps sharing one rate",
    "constant ka, as in the authors' published Monolix code. Elimination is",
    "Michaelis-Menten (Vmax, Km) multiplied by a time-dependent Emax",
    "autoinduction factor 1 + Emax * t / (t50 + t), where t is the time since",
    "the first rifampicin dose. Vmax is higher in the Tanzanian cohort",
    "(exp(0.65) = 1.92-fold). Log-normal IIV on Tlag, ka, V, Vmax, Km, Emax and",
    "t50 with a Vmax-Km correlation, two-occasion IOV on Tlag, and a",
    "proportional residual error estimated separately per study."
  )
  reference <- paste(
    "Petermann YJ, Said B, Sariko ML, Thoma Y, Mpagama SG, Csajka C, Guidi M.",
    "Towards Model-Informed Precision Dosing of High-Dose Rifampicin: A",
    "Parsimonious Population Pharmacokinetic Model Capturing Saturation and",
    "Autoinduction in Tanzanian and South African Patients with Tuberculosis.",
    "Clin Pharmacokinet. 2026. doi:10.1007/s40262-026-01674-w.",
    "Final estimates from Table 2; model structure from Supplementary",
    "Material 3 (Monolix code of the final model)."
  )
  vignette <- "Petermann_2026_rifampicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    STUDY_KIDH = list(
      description = "1 = patient from the Tanzanian Kibong'oto Infectious Diseases Hospital (KIDH / TuberXpert) cohort; 0 = patient from the South African HIGHRIF1 (HR1) study (reference).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIGHRIF1 study, Cape Town, South Africa)",
      notes = paste(
        "Subject-level, time-fixed. Multiplies Vmax by exp(cov_kidh_vmax)",
        "(Table 2 footnote: Vm-KIDH = Vm-HR1 * exp(beta Vm-KIDH) = 381 mg/h) and",
        "selects the per-study proportional residual error (Results, Population",
        "Pharmacokinetic Model: 'Distinct proportional residual error models",
        "per study were retained'). The only covariate in the model; no",
        "patient characteristic was tested (Methods, Base Model)."
      ),
      source_name = "study (KIDH vs HR1)"
    ),
    OCC = list(
      description = "Integer occasion indicator for the inter-occasion variability on the absorption lag time. Two occasions in the source analysis.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "KIDH patients were sampled on days 1-3 (occasion 1) and days 12-16",
        "(occasion 2); HR1 patients on day 7 (occasion 1) and day 14",
        "(occasion 2) (Methods, Studied Population; Figure S1 / S2 captions).",
        "Decomposed into oc1 = (OCC == 1) and oc2 = (OCC == 2), which multiplex",
        "the two Tlag IOV etas. Monolix estimates one IOV variance shared by",
        "both occasions. A record with any other OCC value carries no IOV."
      ),
      source_name = "OCC (Monolix occasion)"
    )
  )

  covariatesDataExcluded <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      notes = "Reported in Table 1 (KIDH median 43 kg; HR1 median 44 kg) but no patient characteristic was evaluated as a covariate (Methods, Base Model: 'covariate analysis was beyond the primary scope of this model')."
    ),
    HIV = list(
      description = "HIV co-infection",
      units = "(binary)",
      type = "binary",
      notes = "20 of 42 KIDH patients (48%) and 3 HR1 patients were HIV-positive (Table 1); not tested as a covariate. The Discussion attributes part of the study effect on Vmax to comorbidity burden, HIV included."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 134,
    n_studies = 2,
    n_observations = 2223,
    age_range = "KIDH 25-65 years (median 44); HR1 18-59 years (median 31)",
    weight_range = "KIDH 31-65 kg (median 49); HR1 40.2-84.2 kg (median 53.9)",
    ffm_range = "KIDH 20-50 kg (median 43); HR1 28.5-57.9 kg (median 44 to 44.6)",
    sex_female_pct = 28,
    race_ethnicity = "KIDH: Tanzanian; HR1: South African, 45.8% Black and 54.2% coloured (Table S1)",
    disease_state = paste(
      "Pulmonary tuberculosis. KIDH patients were mostly complicated cases:",
      "48% HIV-positive, 14% diabetes mellitus, 61% underweight. HR1 excluded",
      "diabetes mellitus and had 3 HIV-positive patients."
    ),
    dose_range = paste(
      "Rifampicin once daily orally. KIDH: 10 mg/kg (38 patients), 25 mg/kg (1)",
      "or 30 mg/kg (3) with standard isoniazid, pyrazinamide and ethambutol.",
      "HR1: 10, 20, 25, 30, 35, 40 or 50 mg/kg as monotherapy for 7 days, then",
      "7 days with isoniazid, pyrazinamide and ethambutol."
    ),
    regions = "Tanzania (Kibong'oto Infectious Diseases Hospital, 42 patients) and South Africa (Cape Town, HIGHRIF1, 92 patients)",
    notes = paste(
      "278 KIDH samples (34% below the 1 mg/L LOQ) and 1945 HR1 samples (13%",
      "below the 0.13 mg/L LOQ), handled with the M3 method. KIDH sampled on",
      "days 1-3 and 12-16; HR1 on days 7 and 14. Individual HR1 demographics",
      "other than fat-free mass were not available. Table 1 and",
      "Supplementary Table S1."
    )
  )

  ini({
    ltlag <- log(0.36); label("Absorption lag time Tlag (h)") # Table 2 'Tlag [h]' = 0.36 (RSE 7%)
    lka <- log(2.7); label("First-order absorption rate constant ka, shared by both absorption steps (1/h)") # Table 2 'ka [h-1]' = 2.7 (RSE 4%)
    lvc <- log(41); label("Apparent volume of distribution V/F (L)") # Table 2 'V [L]' = 41 (RSE 2%)
    lvmax <- log(199); label("Maximal elimination rate Vmax/F in the HR1 study (mg/h)") # Table 2 'Vm-HR1 [mg/h]' = 199 (RSE 4%)
    lkm <- log(29.0); label("Concentration at half-maximal elimination rate Km (mg/L)") # Table 2 'Km [mg/L]' = 29.0 (RSE 4%)
    cl_time_max <- 1.3; label("Maximal fractional increase in elimination from autoinduction Emax (unitless)") # Table 2 'Emax' = 1.3 (RSE 6%)
    lcl_t50 <- log(165); label("Time since first dose at half-maximal autoinduction t50 (h)") # Table 2 't50 [h]' = 165 (RSE 21%)
    cov_kidh_vmax <- 0.65; label("Effect of the KIDH study on log Vmax (unitless)") # Table 2 'beta Vm-KIDH' = 0.65 (RSE 8%); Vm-KIDH = 199 * exp(0.65) = 381 mg/h per the table footnote

    # IIV: Monolix log-normal; Table 2 reports CV% = sqrt(exp(omega^2) - 1),
    # so omega^2 = log(CV^2 + 1).
    etaltlag ~ 0.19959 # Table 2 'omega Tlag' 47 CV%: log(0.47^2 + 1)
    etalka ~ 0.13488 # Table 2 'omega ka' 38 CV%: log(0.38^2 + 1)
    etalvc ~ 0.035465 # Table 2 'omega Vc' 19 CV%: log(0.19^2 + 1)
    etalvmax + etalkm ~ c(0.097490, 0.086748, 0.10939) # Table 2 'omega Vm' 32 CV% -> 0.097490, 'omega Km' 34 CV% -> 0.10939, 'Correlation Vm-Km' 84%: 0.84 * sqrt(0.097490 * 0.10939) = 0.086748
    etacl_time_max ~ 0.097490 # Table 2 'omega Emax' 32 CV%: log(0.32^2 + 1)
    etalcl_t50 ~ 0.66315 # Table 2 'omega t50' 97 CV%: log(0.97^2 + 1)

    # IOV on Tlag, one variance shared by the two occasions.
    etaiov_tlag_1 ~ 0.40820 # Table 2 'gamma Tlag' 71 CV%: log(0.71^2 + 1)
    etaiov_tlag_2 ~ fixed(0.40820) # same variance as occasion 1

    # Per-study proportional residual error. Table 2 footnote applies
    # CV = sqrt(exp(sigma^2) - 1) to sigma prop as well, so sigma = sqrt(log(0.25^2 + 1)).
    propSd_Cc_kidh <- 0.24622; label("Proportional residual error, KIDH study (fraction)") # Table 2 'sigma prop-KIDH [%]' = 25 (RSE 8%): sqrt(log(0.25^2 + 1))
    propSd_Cc_hr1 <- 0.24622; label("Proportional residual error, HR1 study (fraction)") # Table 2 'sigma prop-HR1 [%]' = 25 (RSE 2%): sqrt(log(0.25^2 + 1))
  })
  model({
    # Occasion indicators for the Tlag IOV.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_tlag <- oc1 * etaiov_tlag_1 + oc2 * etaiov_tlag_2

    tlag <- exp(ltlag + etaltlag + iov_tlag)
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    vmax <- exp(lvmax + cov_kidh_vmax * STUDY_KIDH + etalvmax)
    km <- exp(lkm + etalkm)
    cl_time_max_i <- cl_time_max * exp(etacl_time_max)
    cl_t50 <- exp(lcl_t50 + etalcl_t50)

    # Autoinduction (Supplementary Material 3 'AI'); t is the time since the
    # first rifampicin dose, so simulations must start at treatment initiation.
    td_cl <- 1 + cl_time_max_i * t / (cl_t50 + t)

    Cc <- central / vc

    # Supplementary Material 3: depot(target = A1, ka, Tlag) absorbs the dose
    # from Monolix's implicit depot into A1 at rate ka, and ddt_A1 = -ka*A1
    # passes it on to A2 at the same ka. depot here is the implicit depot,
    # transit1 is A1 and central is A2.
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1
    d/dt(central) <- ka * transit1 - vmax * Cc / (km + Cc) * td_cl
    alag(depot) <- tlag

    propSd <- propSd_Cc_kidh * STUDY_KIDH + propSd_Cc_hr1 * (1 - STUDY_KIDH)
    Cc ~ prop(propSd)
  })
}
