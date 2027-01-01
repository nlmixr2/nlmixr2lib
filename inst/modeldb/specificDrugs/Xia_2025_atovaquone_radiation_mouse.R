Xia_2025_atovaquone_radiation_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, subcutaneous A-204 human malignant rhabdoid tumour",
    "xenograft). Tumour growth, radiotherapy and hypoxia-alleviation model for",
    "atovaquone as a radiosensitizer. Tumour volume grows exponentially and is",
    "killed by a saturable (Michaelis-Menten) function of the radiation dose",
    "currently acting on the tumour, which is dosed in Gy at each fraction and",
    "decays first-order as radiation-induced DNA damage is repaired. Atovaquone",
    "follows a one-compartment model with instantaneous oral absorption; its",
    "exposure raises tumour oxygen saturation along a logistic curve from the",
    "hypoxic baseline towards 100%, and the oxygen saturation divides the",
    "radiation dose giving half-maximal kill by (SpO2 / 100)^beta, so better",
    "oxygenated tumours need less radiation for the same effect."
  )
  reference <- paste(
    "Xia W, Need E, Schiavone C, Singh N, Huang J, Goff M, Cave J,",
    "Gillespie DL, Jensen RL, Pagel MD, Dogra P, Shi S, Goel S.",
    "Image-guided targeting of mitochondrial metabolism sensitizes pediatric",
    "malignant rhabdoid tumors to low-dose radiotherapy.",
    "Sci Adv. 2025;11(21):eadv2930. doi:10.1126/sciadv.adv2930.",
    "PMID 40408469; PMCID PMC12101499."
  )
  vignette <- "Xia_2025_atovaquone_radiation_rhabdoid"
  dosing <- c("central", "rad_depot")
  # Atovaquone is dosed in mg/kg into `central`; each radiation fraction is
  # dosed in Gy into `rad_depot`. Tumour volume is in mm^3.
  units <- list(time = "day", dosing = "mg/kg", concentration = "mg/L")

  paper_specific_parameters <- c("lpow_spo2")

  compartmentData <- list(
    central = list(
      analyte = "atovaquone",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    rad_depot = list(
      analyte = "external-beam radiation dose currently acting on the tumour",
      units = "Gy",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_vol = list(
      analyte = "A-204 malignant rhabdoid tumour volume",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female athymic nude Crl:NU(NCr)-Foxn1nu, subcutaneous A-204 human malignant rhabdoid tumour xenograft)",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "26 to 44 days old at tumour inoculation (purchased at 6 to 8 weeks)",
    sex_female_pct = 100,
    disease_state = "Subcutaneous A-204 human malignant rhabdoid tumour xenograft; randomised to treatment when the tumour reached about 50 mm^3; euthanasia at 1000 mm^3",
    dose_range = "Atovaquone 50 mg/kg per day by oral gavage on days 1 to 7; single 10 Gy focused x-ray fraction on day 8",
    regions = "University of Utah, Salt Lake City UT (USA)",
    notes = paste(
      "Xia 2025 Methods 'Animal models and treatments': four groups of n = 5",
      "(saline control, atovaquone, 10 Gy, atovaquone + 10 Gy). Tumour volume",
      "from calipers as (W^2 x L) / 2. Individual tumour growth curves were",
      "fitted per mouse by non-linear least squares (MATLAB lsqcurvefit,",
      "ode15s); Table S1 reports the mean and SD of the per-mouse estimates.",
      "A separate cohort received 30 Gy in five 6 Gy fractions with or without",
      "atovaquone (fig. S10) and was not used for the parameter table.",
      "Time to 1000 mm^3 was 29 days (saline), 30 days (atovaquone) and",
      "42 days (10 Gy); every atovaquone + 10 Gy tumour was abolished within",
      "10 days after treatment and did not recur."
    )
  )

  ini({
    # --- Tumour growth and radiation kill (Table S1, 'AVO + Rad' column) ---
    lkgrow <- log(0.137)
    label("Tumour growth rate gamma (1/day)") # Table S1 row 'gamma', AVO + Rad column: 0.137 +/- 0.009 (fitted)
    lkkill <- log(0.518)
    label("Maximum radiation-induced tumour cell death rate delta_max (1/day)") # Table S1 row 'delta_max', AVO + Rad column: 0.518 +/- 0.04 (fitted)
    led50 <- fixed(log(1))
    label("Theoretical radiation dose for half-maximal cell death under normoxia D50 (Gy)") # Table S1 row 'D50 theoretical': 1 Gy, from reference 63
    lkdecay <- fixed(log(0.1))
    label("Biological decay rate of radiation efficacy k (1/day)") # Table S1 row 'k': 0.1 per day, from reference 63

    # --- Oxygen modulation of radiosensitivity (Eqs. S3 and S5) ---
    lslope <- log(0.0025)
    label("Steepness alpha of the logistic rise of tumour oxygen saturation with atovaquone exposure (L/mg)") # Table S1 row 'alpha', AVO + Rad column: 0.0025 +/- 0.003 (fitted)
    lpow_spo2 <- log(1.56)
    label("Exponent beta of the oxygen-saturation ratio on the half-maximal radiation dose (unitless)") # Table S1 row 'beta', AVO + Rad column: 1.56 +/- 0.33 (fitted)
    bl_spo2 <- fixed(30)
    label("Steady-state oxygen saturation of the untreated hypoxic tumour SpO2basal (%)") # Table S1 row 'SpO2basal': 30% assumed for mice (Supplementary 'Parameter Calibration')

    # --- Atovaquone one-compartment PK with instantaneous absorption (Eq. S4) ---
    # The units below are Table S1's, and the two are mutually inconsistent:
    # cl / vc has to be a rate. Eq. S4 divides the administered dose by Vd and
    # the paper administers mg/kg, so this model does the same and `Cc` is a
    # dose-normalised exposure index on the scale alpha was fitted against
    # rather than a measured plasma concentration. cl / vc is used as
    # 2.06 per day (half-life 8.1 h).
    lcl <- fixed(log(0.0033))
    label("Atovaquone clearance Cl (L/day)") # Table S1 row 'Cl': 0.0026 to 0.004 L/day in mice (midpoint), scaled from the human value of reference 60
    lvc <- fixed(log(0.0016))
    label("Atovaquone volume of distribution Vd (L/kg)") # Table S1 row 'Vd': 0.0016 in mice, scaled from the human 5.8 of reference 60
    lfcentral <- fixed(log(0.21))
    label("Oral bioavailability of atovaquone F (fraction)") # Table S1 row 'F': 0.21, from references 60 and 74

    # --- Tumour volume at the start of treatment ---
    lrbase_tumor_volume <- fixed(log(50))
    label("Tumour volume at the start of treatment V0 (mm^3)") # Methods, 'Animal models and treatments': mice were randomised when tumours reached around 50 mm^3; V0 was the mouse-specific initial condition of each fit

    # --- Between-animal variability ---
    # Table S1 reports the mean and SD of the per-mouse least-squares estimates
    # (Supplementary 'Parameter Calibration'), and the virtual animal cohort of
    # fig. S15 samples these distributions. Encoded as log-normal variances,
    # variance = log(1 + (SD / mean)^2).
    etalkgrow ~ 0.00430634 # Table S1 'gamma' AVO + Rad: 0.137 +/- 0.009 -> log(1 + (0.009 / 0.137)^2)
    etalkkill ~ 0.00594522 # Table S1 'delta_max' AVO + Rad: 0.518 +/- 0.04 -> log(1 + (0.04 / 0.518)^2)
    etalslope ~ 0.891998 # Table S1 'alpha' AVO + Rad: 0.0025 +/- 0.003 -> log(1 + (0.003 / 0.0025)^2); the SD exceeds the mean
    etalpow_spo2 ~ 0.0437759 # Table S1 'beta' AVO + Rad: 1.56 +/- 0.33 -> log(1 + (0.33 / 1.56)^2)

    # --- Residual error ---
    propSd <- fixed(0)
    label("Proportional residual error on tumour volume; ZERO - not reported in source (fraction)") # not reported: the model was fitted by non-linear least squares and no residual-error model is given
  })

  model({
    # 1. Individual parameters
    kgrow <- exp(lkgrow + etalkgrow)
    kkill <- exp(lkkill + etalkkill)
    slope <- exp(lslope + etalslope)
    pow_spo2 <- exp(lpow_spo2 + etalpow_spo2)
    ed50 <- exp(led50)
    kdecay <- exp(lkdecay)
    cl <- exp(lcl)
    vc <- exp(lvc)
    rbase_tumor_volume <- exp(lrbase_tumor_volume)

    # 2. Atovaquone exposure (Eq. S4): a one-compartment model with
    # instantaneous absorption, so each oral dose appears at once in `central`
    # scaled by the bioavailable fraction.
    d/dt(central) <- -(cl / vc) * central
    f(central) <- exp(lfcentral)
    Cc <- central / vc

    # 3. Radiation dose acting on the tumour (Eq. S2): each fraction is a bolus
    # of its dose in Gy, decaying first-order as the damage is repaired.
    d/dt(rad_depot) <- -kdecay * rad_depot

    # 4. Tumour oxygen saturation (Eq. S3), a logistic function of atovaquone
    # exposure running from bl_spo2 at zero exposure to 100% at saturation,
    # and the oxygen-modulated half-maximal radiation dose (Eq. S5).
    spo2 <- 100 * bl_spo2 / (bl_spo2 + (100 - bl_spo2) * exp(-slope * Cc))
    d50eff <- ed50 / (spo2 / 100)^pow_spo2

    # 5. Tumour volume (Eq. S1)
    tumor_vol(0) <- rbase_tumor_volume
    d/dt(tumor_vol) <- kgrow * tumor_vol -
      kkill * (rad_depot / (d50eff + rad_depot)) * tumor_vol

    tumor_vol ~ prop(propSd)
  })
}
attr(Xia_2025_atovaquone_radiation_mouse, "message") <-
  paste(
    "Atovaquone is dosed in mg/kg into `central`; each radiation fraction is",
    "dosed in Gy into `rad_depot`. The observation `tumor_vol` is tumour volume",
    "(mm^3) and `spo2` is the modelled tumour oxygen saturation (%).",
    "Table S1 gives separate fits per treatment arm; this file carries the",
    "atovaquone + radiation column. Override `lkgrow` for the control",
    "(log(0.123)), atovaquone-only (log(0.112)) or radiation-only",
    "(log(0.145)) arms, and `lpow_spo2` with log(0.88) for radiation only."
  )
Xia_2025_atovaquone_radiation_mouse
