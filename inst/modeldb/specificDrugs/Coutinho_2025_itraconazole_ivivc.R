Coutinho_2025_itraconazole_ivivc <- function() {
  description <- paste(
    "Differential-equation-based level A in vitro/in vivo correlation (IVIVC)",
    "for itraconazole from three amorphous solid dispersion (spray-dried",
    "HPMCAS) 100 mg immediate-release tablets with fast, medium and slow",
    "release, plus the Sporanox oral solution, in healthy fasted adults",
    "(Coutinho 2025). The undissolved tablet (depot) dissolves into the gut",
    "lumen by a non-sink, solubility-limited dissolution equation fitted to",
    "the in vitro test and held fixed per formulation (dissolution rate",
    "coefficient kd, solubility cs, dissolution-vessel volume Vdiss, and for",
    "the fast tablet a precipitation coefficient kpp). In vivo the",
    "dissolution rate is slowed by a per-formulation time-scaling factor Sf",
    "and the tablet dose is lagged. Dissolved drug permeates first-order",
    "into a two-compartment disposition whose rate constants and volume come",
    "from the oral-solution fit. Only the oral solution's absolute",
    "bioavailability (38.1%) of each 100 mg dose is available for",
    "dissolution and absorption. The formulation is selected by the",
    "FORM_ITRACONAZOLE_MEDIUM and FORM_ITRACONAZOLE_SLOW indicators (fast",
    "is the reference); an oral-solution dose goes into gut_lumen. Fitted to",
    "mean profiles, so the model has no between-subject variability and no",
    "reported residual error. The dissolution equation uses the most recent",
    "tablet dose, so the model is exact for a single dose."
  )
  reference <- paste(
    "Coutinho AL, Adhikari A, Krug S, Kane M, Hollenbeck RG, Hoag SW, Polli JE.",
    "In Vitro-In Vivo Correlation Of Amorphous Solid Dispersion Enabled",
    "Itraconazole Tablets. Pharm Res. 2025;42(3):485-502.",
    "doi:10.1007/s11095-025-03837-z. Disposition from the 'Oral Solution",
    "Disposition Model and Parameters' section; dissolution and scaling",
    "factors from Table V; lag time from 'Addition of Lag Time and Scaling",
    "Factor to the IVIVC'."
  )
  vignette <- "Coutinho_2025_itraconazole"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Tablets are dosed into depot (undissolved drug); the oral solution is
  # dosed into gut_lumen (dissolved drug awaiting permeation).
  dosing <- c("depot", "gut_lumen")

  compartmentData <- list(
    depot = list(analyte = "itraconazole", units = "mg", specimen = "administration site", verified = TRUE),
    gut_lumen = list(analyte = "itraconazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "itraconazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "itraconazole", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    FORM_ITRACONAZOLE_MEDIUM = list(
      description = "1 = the tablet dose is the medium-release itraconazole ASD tablet (HPMCAS-M, 4% disintegrant); 0 = fast- or slow-release tablet.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the medium tablet's in vitro dissolution set and scaling",
        "factor (Table V). Fast release is the reference (both indicators",
        "0). Setting both indicators to 1 is not a valid formulation. Has no",
        "effect on an oral-solution dose into gut_lumen."
      ),
      source_name = "Medium tablet (Table II)"
    ),
    FORM_ITRACONAZOLE_SLOW = list(
      description = "1 = the tablet dose is the slow-release itraconazole ASD tablet (HPMCAS-M, 1% disintegrant); 0 = fast- or medium-release tablet.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the slow tablet's in vitro dissolution set and scaling",
        "factor (Table V). Fast release is the reference (both indicators",
        "0). Has no effect on an oral-solution dose into gut_lumen."
      ),
      source_name = "Slow tablet (Table II)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 1L,
    studies = paste(
      "NCT04035187: open-label, randomised, single-dose, fasted, four-way",
      "crossover at the University of Maryland; Fast, Medium and Slow 100 mg",
      "ASD tablets and Sporanox 100 mg oral solution."
    ),
    age_range = "8 of 12 completers under 30 years, 4 over 30 (Table S3)",
    sex_female_pct = 58,
    race_ethnicity = c(White = 58, Black = 25, Asian = 17),
    disease_state = "Healthy volunteers",
    dose_range = "100 mg single oral dose of each product",
    regions = "United States",
    notes = paste(
      "Twelve subjects completed all four periods; Subject-002 was excluded",
      "from the PK analysis (supplement), so the model was fitted to the",
      "mean (average) profiles of 11 subjects. Weight and exact ages are not",
      "reported. Demographics in Table S3 are of the 12 completers."
    )
  )

  paper_specific_parameters <- c("lkdiss_nonsink_fast", "lkdiss_nonsink_medium", "lkdiss_nonsink_slow", "lvdiss")

  ini({
    # Disposition, fitted to the oral-solution mean profile in Phoenix NLME
    # (MLE object), 'Oral Solution Disposition Model and Parameters'.
    lka <- log(19.4); label("Permeation rate constant of dissolved drug kp (1/h)") # 'permeation rate constant (kp) of 19.4/h'
    lk12 <- log(0.221); label("Central to peripheral rate constant k12 (1/h)") # 'k12 ... of 0.221/h'
    lk21 <- log(0.0807); label("Peripheral to central rate constant k21 (1/h)") # 'k21 ... of 0.0807/h'
    lkel <- log(0.201); label("Elimination rate constant kel (1/h)") # 'elimination rate constant (kel) of 0.201/h'
    lvc <- log(102); label("Central volume of distribution V (L)") # 'volume of distribution (V) in the central compartment of 102 L'

    # Absolute bioavailability of the oral solution: AUC0-inf here (1751.4
    # ng*h/mL) over the IV AUC0-inf of Heykants 1989 (4600 ng*h/mL). Every
    # dose makes only this fraction available ('Dose ... 38.1 mg').
    lfdepot <- fixed(log(0.381)); label("Fraction of each dose available for dissolution and absorption (fraction)") # Table IV: oral solution absolute bioavailability 38.1%

    ltlag <- log(0.676); label("Tablet lag time before dissolution starts (h)") # 'The average Tlag of 0.676 h was subsequently used for the final IVIVC'

    # In vitro dissolution, Eqs. 2-4, fitted to Fig. 4B (mg dissolved, crushed
    # tablets, USP II 50 rpm, pH 6.4, 900 mL) and held fixed in the IVIVC.
    lkdiss_nonsink_fast <- fixed(log(1807)); label("Fast tablet: non-sink dissolution rate coefficient kd (mL/mg/h)") # Table V Fast: kd = 1807 (SE 143)
    lkdiss_nonsink_medium <- fixed(log(103.6)); label("Medium tablet: non-sink dissolution rate coefficient kd (mL/mg/h)") # Table V Medium: kd = 103.6 (SE 12.5)
    lkdiss_nonsink_slow <- fixed(log(68.67)); label("Slow tablet: non-sink dissolution rate coefficient kd (mL/mg/h)") # Table V Slow: kd = 68.67 (SE 10.65)
    lcsol_fast <- fixed(log(0.0358)); label("Fast tablet: drug solubility cs in the dissolution medium (mg/mL)") # Table V Fast: cs = 0.0358 (84.7% dissolved)
    lcsol_medium <- fixed(log(0.0253)); label("Medium tablet: drug solubility cs in the dissolution medium (mg/mL)") # Table V Medium: cs = 0.0253 (59.7% dissolved)
    lcsol_slow <- fixed(log(0.0211)); label("Slow tablet: drug solubility cs in the dissolution medium (mg/mL)") # Table V Slow: cs = 0.0211 (49.8% dissolved)
    # Table V prints kpp in 'mL/mg per h', but Eq. 3 applies it as
    # kpp * Md / Vdiss to give mg/h, which needs mL/h.
    lkprec_fast <- fixed(log(45.49)); label("Fast tablet: precipitation coefficient kpp (mL/h)") # Table V Fast: kpp = 45.49 (SE 3.63); NA for Medium and Slow
    lvdiss <- fixed(log(900)); label("Dissolution-vessel volume Vdiss (mL)") # Methods 'In Vitro Dissolution': 900 mL media

    # Dissolution time-scaling factor Sf, Eqs. 8-10. The final IVIVC uses the
    # Table V 'Regression Sf' values. Eq. 11 as printed
    # (Sf = -0.000121 * kd + 0.2251) does not reproduce them for the fast
    # tablet (0.0065 vs 0.0178); see the vignette.
    livivc_tscale_fast <- log(0.0178); label("Fast tablet: in vivo dissolution time-scaling factor Sf (unitless)") # Table V Fast: Regression Sf = 0.0178 (Fitted Sf 0.0191)
    livivc_tscale_medium <- log(0.213); label("Medium tablet: in vivo dissolution time-scaling factor Sf (unitless)") # Table V Medium: Regression Sf = 0.213 (Fitted Sf 0.151)
    livivc_tscale_slow <- log(0.217); label("Slow tablet: in vivo dissolution time-scaling factor Sf (unitless)") # Table V Slow: Regression Sf = 0.217 (Fitted Sf 0.277)

    # The IVIVC was built on mean profiles; no residual error is reported.
    propSd <- fixed(0); label("Proportional residual error; zero, not reported in the source (fraction)") # not reported: fitted to mean profiles
  })

  model({
    ka <- exp(lka)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- exp(lkel)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot)
    tlag <- exp(ltlag)
    vdiss <- exp(lvdiss)

    # Formulation selection: fast is the reference.
    form_fast <- 1 - FORM_ITRACONAZOLE_MEDIUM - FORM_ITRACONAZOLE_SLOW
    kdiss_nonsink <- exp(lkdiss_nonsink_fast) * form_fast + exp(lkdiss_nonsink_medium) * FORM_ITRACONAZOLE_MEDIUM + exp(lkdiss_nonsink_slow) * FORM_ITRACONAZOLE_SLOW
    csol <- exp(lcsol_fast) * form_fast + exp(lcsol_medium) * FORM_ITRACONAZOLE_MEDIUM + exp(lcsol_slow) * FORM_ITRACONAZOLE_SLOW
    # Eq. 9 (fast, with precipitation) vs Eq. 10 (medium and slow, without).
    kprec <- exp(lkprec_fast) * form_fast
    ivivc_tscale <- exp(livivc_tscale_fast) * form_fast + exp(livivc_tscale_medium) * FORM_ITRACONAZOLE_MEDIUM + exp(livivc_tscale_slow) * FORM_ITRACONAZOLE_SLOW

    # 'Dose' in Eqs. 8-10 is the available amount at t = 0 (38.1 mg of a
    # 100 mg tablet). podo() returns the recorded amount before f(), and is
    # NA until the lagged dose arrives.
    dose_avail <- 0
    if (!is.na(podo(depot))) {
      dose_avail <- fdepot * podo(depot)
    }

    # Eq. 8: dM/dt = -Sf * kd * M * (cs - (Dose - M) / Vdiss). Dose - M is
    # the cumulative amount dissolved, so precipitated drug still counts
    # towards the back-concentration, as printed.
    diss <- ivivc_tscale * kdiss_nonsink * depot * (csol - (dose_avail - depot) / vdiss)

    d/dt(depot) <- -diss
    # Eqs. 9-10 plus the permeation loss kp * Md that feeds Eq. 5.
    d/dt(gut_lumen) <- diss - kprec * gut_lumen / vdiss - ka * gut_lumen
    d/dt(central) <- ka * gut_lumen + k21 * peripheral1 - (k12 + kel) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    f(gut_lumen) <- fdepot
    # 'All kinetic processes ... are delayed until Tlag passes' for tablets;
    # the oral solution has no lag.
    alag(depot) <- tlag

    # Eq. 7: C = A1 / V. Dose in mg and V in L give mg/L; x 1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
