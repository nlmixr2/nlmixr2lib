Muehler_2020_vidofludimus <- function() {
  description <- "Two-compartment population PK model for vidofludimus (administered orally as vidofludimus calcium, IMU-838) in healthy male subjects"
  reference <- "Muehler A, Kohlhof H, Groeppel M, Vitt D (2020) Eur J Drug Metab Pharmacokinet 45(5):557-573. doi:10.1007/s13318-020-00623-7"
  vignette <- "Muehler_2020_vidofludimus"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "vidofludimus",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "vidofludimus",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "vidofludimus",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 2L,
    age_range = "19-55 years",
    weight_range = "61.0-115.3 kg",
    bmi_range = "18.6-29.8 kg/m2",
    height_range = "163-204 cm",
    sex_female_pct = 0,
    race_ethnicity = c(White = 100),
    disease_state = "healthy volunteers",
    dose_range = "10-40 mg single oral dose (SAD, fasted); 30-50 mg QD oral for 14 days (MAD, fasted)",
    notes = paste(
      "Two phase 1 studies in 64 healthy Caucasian male subjects (12 SAD, 52 MAD including",
      "12 placebo and 8 half-dose pre-dosed 50 mg subjects; Table 1). The preliminary structural",
      "popPK model was fitted to fasted, non-pre-dosed active-drug concentrations (44 subjects:",
      "12 SAD [10-40 mg; 1 withdrew after Period 1] and 32 MAD [12 at 30 mg, 12 at 40 mg,",
      "8 at 50 mg without pre-dosing]); fed 10 mg SAD data and pre-dosed MAD data were excluded",
      "while MAD outliers were retained."
    )
  )

  ini({
    # Structural PK parameters (Table 7, base model, SAS PROC NLMIXED)
    # CL/F and Q/F are reported in mL/min and converted to L/h (* 60 / 1000) to match
    # volumes in L, ka in 1/h, and observation times in h.
    lcl <- log(4.47 * 60 / 1000)
    label("Apparent total clearance, CL/F (L/h)") # Table 7: CL/F = 4.47 mL/min (RSE 3.01%), 0.2682 L/h
    lq <- log(6.15 * 60 / 1000)
    label("Apparent intercompartmental clearance, Q/F (L/h)") # Table 7: Q/F = 6.15 mL/min (RSE 8.42%), 0.369 L/h
    lvc <- log(2.98)
    label("Apparent central volume of distribution, V1/F (L)") # Table 7: V1/F = 2.98 L (RSE 17.3%)
    lvp <- log(6.31)
    label("Apparent peripheral volume of distribution, V2/F (L)") # Table 7: V2/F = 6.31 L (RSE 4.90%)
    lka <- log(0.15)
    label("First-order absorption rate constant, ka (1/h)") # Table 7: ka = 0.15 h^-1 (RSE 15.6%)

    # Inter-individual variability (Table 7 & Eq. 4: P_i = TVP * exp(eta_i); omega^2 = log(CV^2 + 1))
    # IIV CL/F = 20.8% CV (RSE 11.0%), IIV V1/F = 49.4% CV (RSE 13.3%), corr = 0.387 (RSE 36.6%)
    etalcl + etalvc ~ c(
      log(0.208^2 + 1),
      0.387 * sqrt(log(0.208^2 + 1) * log(0.494^2 + 1)),
      log(0.494^2 + 1)
    ) # Table 7: IIV on CL/F 20.8% CV, IIV on V1/F 49.4% CV, correlation 0.387

    # Residual error (Table 7 & Eq. 5: Y_ij = IPRED_ij * exp(eps_ij), sigma = sqrt(log(CV^2 + 1)))
    expSd <- sqrt(log(0.416^2 + 1))
    label("Exponential (log-scale) residual error SD (unitless)") # Table 7: Exponential residual error = 41.6% CV (RSE 2.04%)
  })

  model({
    # Individual PK parameters (Eq. 4)
    cl <- exp(lcl + etalcl)
    q <- exp(lq)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    ka <- exp(lka)

    # Micro-constants (Eqs. 1-3)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODE system with first-order oral absorption (Fig. 1)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Observation and exponential residual error (Eq. 5)
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
