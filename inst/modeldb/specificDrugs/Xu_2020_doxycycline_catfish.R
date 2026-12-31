Xu_2020_doxycycline_catfish <- function() {
  description <- paste(
    "Veterinary (channel catfish, Ictalurus punctatus).",
    "Two-compartment PK model with first-order elimination from the central",
    "compartment for doxycycline after a single 5 mg/kg intravenous (caudal",
    "vein) bolus in channel catfish held at 24 degC (Xu 2020). The fit is a",
    "naive-pooled 3P97 regression of the mean plasma profile (six fish",
    "sampled destructively per time point), so the model carries typical",
    "values only: no between-fish variability was estimable and no residual",
    "error was reported. Doses, clearances and volumes are body-weight",
    "normalised (mg/kg, L/h/kg, L/kg), so central/vc is ug/mL. The 50 mg/kg",
    "oral arm of the same study was analysed by NCA only (multiple peaks",
    "attributed to enterohepatic recycling) and has no compartmental model.",
    sep = " "
  )
  reference <- paste(
    "Xu N, Fu Y, Cheng B, Liu Y, Yang Q, Dong J, Yang Y, Zhou S, Song Y,",
    "Ai X. (2020). The Pharmacokinetics of Doxycycline in",
    "Channel Catfish (Ictalurus punctatus) Following Intravenous and Oral",
    "Administrations. Frontiers in Veterinary Science 7:577234.",
    "doi:10.3389/fvets.2020.577234.",
    sep = " "
  )
  vignette <- "Xu_2020_doxycycline_catfish"
  # Every structural parameter is body-weight normalised as in the source:
  # the dose is given in mg/kg, compartment amounts are carried in mg/kg,
  # volumes in L/kg and clearances in L/h/kg, so central/vc is mg/L = ug/mL.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "doxycycline", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "doxycycline", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "channel catfish (Ictalurus punctatus)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "150.3 +/- 10.2 g (mean +/- SD of the 200-fish stock)",
    sex_female_pct = NA_real_,
    disease_state = "healthy",
    dose_range = "single 5 mg/kg intravenous bolus into the caudal vein (5 mg/L doxycycline in 0.9% saline, acidified with HCl); a separate 50 mg/kg oral gavage arm was analysed by NCA only",
    regions = "China (Yangtze River Fisheries Research Institute, Wuhan)",
    water_temperature = "24.0 +/- 0.3 degC",
    sampling = "Destructive: six fish per nominal time at 0.083, 0.17, 0.5, 1, 2, 4, 6, 8, 16, 24, 48, 96 and 144 h; about 2 mL blood from the caudal vessels. Plasma doxycycline by UPLC-UV at 350 nm, LOQ 50 ug/L.",
    notes = "Table 2 reports n = 6, the number of fish per sampling time; each time point used different fish, so the mean profile was fitted by a two-compartment model in 3P97 (Pharmacokinetic Analysis section). Sex was not reported ('both sexes')."
  )

  ini({
    # The structural values below are derived from the fitted bi-exponential
    # coefficients of Table 2 (A = 81.28 ug/mL, B = 14.1 ug/mL,
    # alpha = 2.79 1/h, beta = 0.042 1/h) and the 5 mg/kg dose by the standard
    # identities
    #   Vc  = Dose / (A + B)
    #   k21 = (A * beta + B * alpha) / (A + B)
    #   k10 = alpha * beta / k21
    #   k12 = alpha + beta - k21 - k10
    #   CL = k10 * Vc, Q = k12 * Vc, Vp = Vc * k12 / k21.
    # They reproduce every Table 2 secondary value: K10 0.261 (0.26),
    # K12 2.12 (2.12), K21 0.448 (0.45), Vss 0.3006 L/kg (300.00 mL/kg),
    # AUC0-inf 364.85 ug*h/mL (364.99), t1/2beta 16.50 h (16.51). The one
    # exception is the printed Cl = 14.00 mL/h/kg: the paper's own
    # AUC0-inf gives Dose/AUC = 5000 / 364.99 = 13.70 mL/h/kg, and 14.00
    # would imply AUC0-inf = 357 ug*h/mL. The AUC-consistent value is used.
    lcl <- log(0.013704)
    label("Clearance CL per kg body weight (L/h/kg)") # Derived from Table 2 A, B, alpha, beta (k10 * Vc); Table 2 'Cl' prints 14.00 mL/h/kg, see comment above
    lvc <- log(0.052422)
    label("Central volume of distribution Vc per kg body weight (L/kg)") # Derived: Dose / (A + B) = 5 / (81.28 + 14.1); Table 2 'Cmax' 95.37 ug/mL is A + B
    lq <- log(0.11126)
    label("Intercompartmental clearance Q per kg body weight (L/h/kg)") # Derived: k12 * Vc with Table 2 'K12' = 2.12 1/h
    lvp <- log(0.24821)
    label("Peripheral volume of distribution Vp per kg body weight (L/kg)") # Derived: Vc * k12 / k21 with Table 2 'K12' = 2.12, 'K21' = 0.45 1/h; Vc + Vp = 0.3006 L/kg vs Table 2 'Vss' = 300.00 mL/kg

    # Residual error: not reported. The fit was a naive-pooled regression of
    # mean concentrations in 3P97 and the paper prints no error model or
    # weighting scheme, so the magnitude is encoded as zero rather than
    # invented.
    propSd <- fixed(0)
    label("Proportional residual error; ZERO - magnitude not reported in source (fraction)")
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Pharmacokinetic Analysis section and Table 2: two-compartment open
    # model, IV bolus into the central compartment, elimination from the
    # central compartment only (K10).
    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg/kg and vc in L/kg: central/vc is mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
