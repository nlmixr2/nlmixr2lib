Munoz_2019_ferricBepectate_200to500mg <- function() {
  description <- paste(
    "Two-compartment PK model with Michaelis-Menten elimination from the",
    "central (plasma) compartment for plasma iron after a 15-minute IV",
    "infusion of ferric bepectate (polyglucoferron) 200 or 500 mg in",
    "iron-deficient anaemic men after cardiac surgery (Munoz 2019). Naive",
    "pooled fit of the 200 and 500 mg cohorts together (ADAPT 5); sibling",
    "fits are Munoz_2019_ferricBepectate_1500mg and",
    "Munoz_2019_ferricCarboxymaltose. Typical-value model: a naive pooled",
    "analysis has no between-subject variability and the residual-error",
    "model is not reported, so there are no etas and propSd is zero.",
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
    n_subjects = 17,
    n_studies = 1,
    age_range = "mean (SD) 70 (9) years at 200 mg and 67 (10) years at 500 mg",
    weight_range = "mean (SD) 85 (14) kg at 200 mg and 85 (12) kg at 500 mg",
    sex_female_pct = 0,
    race_ethnicity = c(White = 100),
    disease_state = paste(
      "Iron-deficiency anaemia in the early post-operative phase after",
      "cardiac surgery (baseline haemoglobin 9.98-11.04 g/dL, TSAT 8-9%)."
    ),
    dose_range = "200 or 500 mg ferric bepectate single dose, IV infusion over 15 minutes",
    regions = "Denmark (Copenhagen University Hospital, Rigshospitalet; single centre)",
    notes = paste(
      "Single-centre, open-label, single-dose escalation study (EudraCT",
      "2015-003069-28). Men only, so that urine could be collected without",
      "a bladder catheter. Table 1 analysis sets: 8 patients at 200 mg and",
      "9 at 500 mg. Plasma iron (inductively coupled plasma atomic",
      "emission, LLQ 0.5 ug/mL) at 0.25-8 h after the start of the",
      "infusion entered the compartmental fit."
    )
  )

  ini({
    # Munoz 2019 Table 3, 'Ferric bepectate 200 mg and 500 mg' column
    # (ADAPT 5, naive pooled data, two-compartment model).
    lvmax <- log(224)
    label("Maximum elimination rate Vmax (mg/h)") # Table 3 'V max, mg/rh' = 224 (%CV 0.48)
    lkm <- log(99.2)
    label("Michaelis-Menten constant Km (ug/mL)") # Table 3 'K m, mg/L' = 99.2 (%CV 0.77)
    lvc <- log(2.91)
    label("Central (plasma) volume Vc (L)") # Table 3 'V c, L' = 2.91 (%CV 0.91)
    lk12 <- log(0.38)
    label("Central-to-peripheral rate constant kcp (1/h)") # Table 3 'k cp, /h' = 0.38 (%CV 43.5)
    lk21 <- log(7.73)
    label("Peripheral-to-central rate constant kpc (1/h)") # Table 3 'k pc, /h' = 7.73 (%CV 25.9)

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

    # Derived quantities Table 3 also prints: Cld = k12 * Vc (1.13 L/h) and
    # Vp = Cld / k21 (0.15 L).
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
