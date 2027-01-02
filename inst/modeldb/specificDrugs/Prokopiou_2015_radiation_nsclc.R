Prokopiou_2015_radiation_nsclc <- function() {
  description <- paste(
    "Logistic tumour-growth and radiotherapy-response model built on the",
    "proliferation saturation index (PSI = tumour volume / carrying capacity)",
    "for non-small cell lung cancer. Between fractions the tumour grows",
    "logistically; each radiation fraction removes a linear-quadratic fraction",
    "of the proliferating volume, V * (1 - V / K), instantaneously. Shared",
    "growth rate and 2-Gy kill fraction; the patient-specific pretreatment PSI",
    "and tumour volume set the carrying capacity. Deterministic."
  )
  reference <- paste(
    "Prokopiou S, Moros EG, Poleszczuk J, Caudell J, Torres-Roca JF, Latifi K,",
    "Lee JK, Myerson R, Harrison LB, Enderling H. A proliferation saturation",
    "index to predict radiation response and personalize radiotherapy",
    "fractionation. Radiat Oncol. 2015;10:159. doi:10.1186/s13014-015-0465-x.",
    "PMID 26227259; PMCID PMC4521490."
  )
  vignette <- "Prokopiou_2015_radiation_nsclc"
  # Tumour volume is in cm^3 (as reported); each radiation fraction is a unit
  # trigger (amt = 1) whose size in Gy is the parameter rad_dose.
  units <- list(time = "day", dosing = "radiation fraction (unit trigger)", concentration = "cm^3")
  dosing <- "tumor_vol"

  covariateData <- list(
    TUM_VOL = list(
      description = "Tumour volume at the start of radiotherapy (treatment-planning CT)",
      units = "mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets the initial condition tumor_vol(0) = TUM_VOL / 1000 (the model works",
        "in cm^3, the canonical column is mm^3). Table 1 V(0) = 7.6, 27.4, 97.7 and",
        "189.3 cm^3 for patients 1-4 (7600, 27400, 97700, 189300 mm^3). Together",
        "with the pretreatment PSI it fixes the carrying capacity",
        "K = V(0) / PSI. default_value is the median of the four starting volumes",
        "(62.55 cm^3)."
      ),
      default_value = 62550,
      source_name = "V(0), V_simulation"
    ),
    TUM_PROLIFERATION_SATURATION_INDEX_BL = list(
      description = "Pretreatment proliferation saturation index: tumour volume / carrying capacity at the start of radiotherapy",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Patient-specific input. The paper estimated it for each patient while",
        "fitting (Table 1: 0.11, 0.031, 0.75, 0.14 for patients 1-4) and proposes",
        "computing it prospectively from two pre-treatment CT volumes via Eq. 2,",
        "PSI = (V_dx * exp(lambda * dt) - V_sim) / (V_dx * (exp(lambda * dt) - 1)).",
        "Must lie in (0, 1). default_value is the reported cohort average",
        "(0.26 +/- 0.33, Results)."
      ),
      default_value = 0.26,
      source_name = "PSI"
    )
  )

  compartmentData <- list(
    tumor_vol = list(analyte = "tumour", units = "cm^3", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 4,
    n_studies = 1,
    disease_state = "Non-small cell lung cancer treated with definitive fractionated radiotherapy alone",
    dose_range = "2 Gy x 30 fractions, once daily at 9 am, no treatment at weekends",
    regions = "Not stated (patients taken from the literature)",
    notes = paste(
      "Thirteen longitudinal tumour-volume measurements from four NSCLC patients",
      "were taken from Wang and Feng 2013 (Sci World J, doi:10.1155/2013/181070;",
      "Prokopiou 2015 reference 27). Tumour volume at the start of treatment",
      "7.6-189.3 cm^3. Growth rate and radiosensitivity were held common to all",
      "patients and the pretreatment PSI estimated per patient (genetic",
      "algorithm refined by MATLAB lsqnonlin), with no random-effects or",
      "residual-error model."
    )
  )

  paper_specific_parameters <- c("f_kill_2gy")

  ini({
    lkgrow <- log(0.045); label("Intrinsic tumour growth rate lambda (1/day)") # Results; Table 1: lambda = 0.045 day^-1
    f_kill_2gy <- 0.084; label("Fraction of the proliferating volume killed by one 2-Gy fraction gamma_2Gy (fraction)") # Results; Table 1: gamma_2Gy = 0.084
    abratio <- fixed(20); label("Linear-quadratic alpha/beta ratio (Gy)") # Results: alpha/beta = 20 taken from the literature (refs 30-33)
    rad_dose <- fixed(2); label("Radiation dose per fraction; treatment input (Gy)") # Methods / Table 1: 2 Gy x 30
  })

  model({
    kgrow <- exp(lkgrow)

    # Linear-quadratic kill fraction for a fraction of rad_dose Gy,
    # gamma_d = 1 - exp(-(alpha * d + beta * d^2)) with beta = alpha / abratio
    # (Methods, 'Alternative radiotherapy protocols'). alpha is fixed by the
    # estimated gamma_2gy at the 2-Gy reference fraction, so gamma_d equals
    # gamma_2gy when rad_dose = 2.
    alpha_lq <- -log(1 - f_kill_2gy) / (2 + 2 * 2 / abratio)
    beta_lq <- alpha_lq / abratio
    gamma_d <- 1 - exp(-(alpha_lq * rad_dose + beta_lq * rad_dose * rad_dose))

    # Patient-specific carrying capacity from the pretreatment PSI = V(0) / K.
    v0 <- TUM_VOL / 1000
    capacity <- v0 / TUM_PROLIFERATION_SATURATION_INDEX_BL

    # Eq. 1: logistic growth, written as lambda * V * (1 - PSI).
    psi <- tumor_vol / capacity
    d/dt(tumor_vol) <- kgrow * tumor_vol * (1 - tumor_vol / capacity)
    tumor_vol(0) <- v0

    # Instantaneous response to each fraction, V_postIR = V - gamma_d * V * (1 - V / K)
    # (Methods): each fraction is a unit bolus (amt = 1) into tumor_vol whose
    # bioavailability is the state-dependent volume change, so the jump is exact.
    f(tumor_vol) <- -gamma_d * tumor_vol * (1 - tumor_vol / capacity)
  })
}
attr(Prokopiou_2015_radiation_nsclc, "message") <-
  "Give each radiation fraction as a unit bolus (amt = 1) into tumor_vol; the fraction size in Gy is the parameter rad_dose (default 2). Supply TUM_VOL (mm^3) and TUM_PROLIFERATION_SATURATION_INDEX_BL per subject. tumor_vol is the tumour volume in cm^3 and psi the current proliferation saturation index."
Prokopiou_2015_radiation_nsclc
