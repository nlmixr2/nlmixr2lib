Munoz_2019_ferricCarboxymaltose <- function() {
  description <- paste(
    "Two-compartment PK model with Michaelis-Menten elimination from the",
    "central (plasma) compartment for plasma iron after a 15-minute IV",
    "infusion of ferric carboxymaltose 500 mg in iron-deficient anaemic",
    "men after cardiac surgery (Munoz 2019, comparator arm of the ferric",
    "bepectate study). Naive pooled fit (ADAPT 5); sibling fits are",
    "Munoz_2019_ferricBepectate_200to500mg and",
    "Munoz_2019_ferricBepectate_1500mg. Typical-value model: a naive",
    "pooled analysis has no between-subject variability and the",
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
      analyte = "iron (ferric carboxymaltose complex)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "iron (ferric carboxymaltose complex)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 8,
    n_studies = 1,
    age_range = "mean (SD) 67 (7) years",
    weight_range = "mean (SD) 91 (20) kg",
    sex_female_pct = 0,
    race_ethnicity = c(White = 100),
    disease_state = paste(
      "Iron-deficiency anaemia in the early post-operative phase after",
      "cardiac surgery (baseline haemoglobin 11.41 g/dL, TSAT 9.9%)."
    ),
    dose_range = "500 mg ferric carboxymaltose single dose, IV infusion over 15 minutes",
    regions = "Denmark (Copenhagen University Hospital, Rigshospitalet; single centre)",
    notes = paste(
      "Single-centre, open-label, single-dose escalation study (EudraCT",
      "2015-003069-28); the 500 mg cohort was randomized to ferric",
      "bepectate or ferric carboxymaltose. Men only. Table 1 analysis set:",
      "8 patients. Plasma iron at 0.25-24 h after the start of the",
      "infusion entered the compartmental fit."
    )
  )

  ini({
    # Munoz 2019 Table 3, 'Ferric carboxymaltose' column
    # (ADAPT 5, naive pooled data, two-compartment model).
    lvmax <- log(80.8)
    label("Maximum elimination rate Vmax (mg/h)") # Table 3 'V max, mg/rh' = 80.8 (%CV 2.61)
    lkm <- log(212)
    label("Michaelis-Menten constant Km (ug/mL)") # Table 3 'K m, mg/L' = 212 (%CV 3.45)
    lvc <- log(3.1)
    label("Central (plasma) volume Vc (L)") # Table 3 'V c, L' = 3.1 (%CV 2.47)
    lk12 <- log(2.00)
    label("Central-to-peripheral rate constant kcp (1/h)") # Table 3 'k cp, /h' = 2.00 (%CV 27.9)
    lk21 <- log(9.21)
    label("Peripheral-to-central rate constant kpc (1/h)") # Table 3 'k pc, /h' = 9.21 (%CV 14.7)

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

    # Derived quantities Table 3 also prints: Cld = k12 * Vc (6.18 L/h) and
    # Vp = Cld / k21 (0.67 L).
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
