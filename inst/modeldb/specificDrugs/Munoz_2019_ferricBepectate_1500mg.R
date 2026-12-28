Munoz_2019_ferricBepectate_1500mg <- function() {
  description <- paste(
    "Two-compartment PK model with Michaelis-Menten elimination from the",
    "central (plasma) compartment for plasma iron after a 15-minute IV",
    "infusion of ferric bepectate (polyglucoferron) 1500 mg in",
    "iron-deficient anaemic men after cardiac surgery (Munoz 2019). Naive",
    "pooled fit of the 1500 mg cohort (ADAPT 5), estimated separately from",
    "the 200-500 mg fit (Munoz_2019_ferricBepectate_200to500mg) because the",
    "peripheral volume was larger at the high dose. Typical-value model: a",
    "naive pooled analysis has no between-subject variability and the",
    "residual-error model is not reported, so there are no etas and propSd",
    "is zero.",
    sep = " "
  )
  reference <- paste(
    "Munoz M, Olsen PS, Petersen TS, Manhart S, Waldorff S.",
    "Pharmacokinetics of ferric bepectate - a new intravenous iron drug for",
    "treating iron deficiency. Basic Clin Pharmacol Toxicol.",
    "2019;125(2):133-141. doi:10.1111/bcpt.13219.",
    sep = " "
  )
  vignette <- "Munoz_2019_ferricBepectate"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "iron (ferric bepectate complex)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "iron (ferric bepectate complex)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 6,
    n_studies = 1,
    age_range = "mean (SD) 61 (12) years",
    weight_range = "mean (SD) 96 (12) kg",
    sex_female_pct = 0,
    race_ethnicity = c(White = 5, Asian = 1),
    disease_state = paste(
      "Iron-deficiency anaemia in the early post-operative phase after",
      "cardiac surgery (baseline haemoglobin 9.18 g/dL, TSAT 7.0%)."
    ),
    dose_range = "1500 mg ferric bepectate single dose, IV infusion over 15 minutes",
    regions = "Denmark (Copenhagen University Hospital, Rigshospitalet; single centre)",
    notes = paste(
      "Single-centre, open-label, single-dose escalation study (EudraCT",
      "2015-003069-28). Men only. Table 1 analysis set: 6 patients. Two",
      "patients of the 1500 mg cohort whose 15-minute plasma iron implied",
      "a non-physiological plasma volume were excluded from the",
      "compartmental fit. Plasma iron at 0.25-8 h after the start of the",
      "infusion entered the fit."
    )
  )

  ini({
    # Munoz 2019 Table 3, 'Ferric bepectate 1500 mg' column
    # (ADAPT 5, naive pooled data, two-compartment model).
    lvmax <- log(231)
    label("Maximum elimination rate Vmax (mg/h)") # Table 3 'V max, mg/rh' = 231 (%CV 0.32)
    lkm <- log(39.5)
    label("Michaelis-Menten constant Km (ug/mL)") # Table 3 'K m, mg/L' = 39.5 (%CV 1.31)
    lvc <- log(3.41)
    label("Central (plasma) volume Vc (L)") # Table 3 'V c, L' = 3.41 (%CV 0.61)
    lk12 <- log(1.27)
    label("Central-to-peripheral rate constant kcp (1/h)") # Table 3 'k cp, /h' = 1.27 (%CV 5.82)
    lk21 <- log(4.52)
    label("Peripheral-to-central rate constant kpc (1/h)") # Table 3 'k pc, /h' = 4.52 (%CV 3.53)

    # Naive pooled analysis; the residual-error model is not reported.
    propSd <- fixed(0)
    label("Proportional residual error (fraction)")
  })

  model({
    vmax <- exp(lvmax)
    km <- exp(lkm)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # Derived quantities Table 3 also prints: Cld = k12 * Vc (4.34 L/h) and
    # Vp = Cld / k21 (0.96 L).
    q <- k12 * vc
    vp <- q / k21

    # Plasma iron above baseline: doses in mg and volumes in L give mg/L,
    # which equals ug/mL.
    Cc <- central / vc

    # Munoz 2019 Kinetic analysis: elimination from Vc at the rate
    # Vmax * C / (Km + C) (mg/h); the printed 'dC/dt' is this amount rate.
    d/dt(central) <- -vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc ~ prop(propSd)
  })
}
