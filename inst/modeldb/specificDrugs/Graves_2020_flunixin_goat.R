Graves_2020_flunixin_goat <- function() {
  description <- paste(
    "Preclinical (goat, intact male mixed-breed bucklings). Two-compartment",
    "intravenous-bolus pharmacokinetic model for flunixin (given as flunixin",
    "meglumine) in 6-month-old goats after a single 2.2 mg/kg IV dose (Graves",
    "2020). Each goat's plasma profile was fitted individually in Phoenix 7.0",
    "with the biexponential C = A exp(-alpha t) + B exp(-beta t) and 1/Yhat^2",
    "weighting; the packaged parameters are the clearance, central and",
    "peripheral volumes and intercompartmental clearance implied by the Table 1",
    "group means of A, B, alpha and beta (34.66 ug/mL, 2.00 ug/mL, 2.54 1/h,",
    "0.20 1/h), so the closed-form solution of this model is exactly that mean",
    "biexponential. Parameters are per kg body weight. No between-subject",
    "variability or residual-error magnitude was reported (two-stage individual",
    "fits), so there are no etas and the residual SD is fixed at zero. The",
    "paper's transdermal arm (3.3 mg/kg pour-on) was analysed",
    "non-compartmentally only and is not part of this model."
  )
  reference <- paste(
    "Graves MT, Schneider L, Cox S, Caldwell M, Krawczel P, Lee A, Lear A",
    "(2020). Evaluation of the pharmacokinetics and efficacy of transdermal",
    "flunixin for pain mitigation following castration in goats. Transl Anim",
    "Sci 4(4):txaa198. doi:10.1093/tas/txaa198"
  )
  vignette <- "Graves_2020_flunixin_goat"

  # Volumes are L/kg and the dose is mg/kg, so central/vc is mg/L = ug/mL, the
  # unit of the HPLC assay, Table 1 and Figure 2.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "flunixin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "flunixin", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "goat (intact male mixed-breed bucklings)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "about 6 months (mean)",
    weight_range = "26.4 +/- 1.6 kg (mean +/- SD of the 18 goats purchased for the study)",
    sex_female_pct = 0,
    disease_state = "Healthy; clinically examined at purchase, afebrile, given metaphylactic tulathromycin and dewormed, then two weeks on pasture before the study",
    dose_range = "Single 2.2 mg/kg flunixin meglumine IV bolus into the left jugular vein (the transdermal group of the same experiment received 3.3 mg/kg Banamine Transdermal along the dorsal midline)",
    regions = "USA (University of Tennessee, Knoxville, TN; May-June 2019)",
    notes = paste(
      "Experiment 1 of Graves 2020: 12 goats randomised to IV (n = 6, goats 61,",
      "63, 66, 67, 68, 70) or transdermal (n = 6) flunixin. Blood from a right",
      "jugular catheter at 0, 3, 5, 10, 15 and 30 min and 1, 2, 4, 8, 12, 24, 36,",
      "48, 60, 72, 84 and 96 h; plasma flunixin by reversed-phase HPLC-UV (280 nm,",
      "meloxicam internal standard, linear 5-50,000 ng/mL, LLOQ 5 ng/mL,",
      "recovery 93%). The IV profiles were quantifiable to 36 h (Figure 2A).",
      "Table 1 NCA means +/- SD (IV): t1/2 3.79 +/- 1.02 h, Cl 88.16 +/- 31.20",
      "mL/h/kg, Vdss 203 +/- 40 mL/kg, Vd(area) 448 +/- 85 mL/kg, AUC0-inf",
      "27.07 +/- 7.45 h*ug/mL, MRT 2.58 +/- 0.95 h. Table 2 NCA means +/- SD",
      "(transdermal): Cmax 1.09 +/- 0.65 ug/mL, Tmax 5.5 +/- 2.9 h, t1/2 7.65 +/-",
      "2.14 h, AUC0-inf 14.36 +/- 7.72 h*ug/mL, MRT 11.84 +/- 3.53 h."
    )
  )

  ini({
    # Table 1 of Graves 2020 prints, per goat and as the mean of the six IV
    # goats, the biexponential coefficients of C = A exp(-alpha t) +
    # B exp(-beta t): A = 34.66, B = 2.00 ug/mL, alpha = 2.54, beta = 0.20 1/h
    # (Mean column). The paper prints no compartmental volumes or clearances;
    # the values below are the standard IV-bolus macro-to-micro identities
    # applied to those four means with Dose = 2.2 mg/kg:
    #   V1  = Dose / (A + B)                      = 0.0600109 L/kg
    #   k21 = (A beta + B alpha) / (A + B)        = 0.327660 1/h
    #   kel = alpha beta / k21                    = 1.55039 1/h
    #   k12 = alpha + beta - k21 - kel            = 0.861951 1/h
    #   CL = kel V1, Q = k12 V1, V2 = V1 k12 / k21
    # They are not fixed() because A, B, alpha and beta were estimated.
    lcl <- log(0.0930403); label("Clearance (L/h/kg)") # Derived from Table 1 Mean A, B, alpha, beta: CL = Dose * alpha * beta / (A * beta + B * alpha) = 2.2 * 2.54 * 0.20 / (34.66 * 0.20 + 2.00 * 2.54)
    lvc <- log(0.0600109); label("Central volume of distribution (L/kg)") # Derived from Table 1 Mean A, B: V1 = Dose / (A + B) = 2.2 / (34.66 + 2.00)
    lq <- log(0.0517265); label("Intercompartmental clearance (L/h/kg)") # Derived from Table 1 Mean A, B, alpha, beta: Q = k12 * V1 with k12 = alpha + beta - k21 - kel
    lvp <- log(0.157866); label("Peripheral volume of distribution (L/kg)") # Derived from Table 1 Mean A, B, alpha, beta: V2 = V1 * k12 / k21

    propSd <- fixed(0); label("Proportional residual SD; not reported (fraction)") # Graves 2020 fitted each goat separately with 1/Yhat^2 weighting and reports no residual-error magnitude
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
