ODwyer_1993_etanidazole <- function() {
  description <- paste(
    "Two-compartment population pharmacokinetic model of the 2-nitroimidazole",
    "hypoxic-cell sensitiser etanidazole (SR2508, NSC 301467) after a 30- or",
    "60-min intravenous infusion in adults with advanced solid tumours",
    "(O'Dwyer 1993). Clearance is split into parallel renal and non-renal",
    "arms (renal clearance is about 79 percent of total body clearance) and a",
    "urine compartment accumulates the amount excreted unchanged. Disposition",
    "parameters are the means of the individual two-compartment fits of the",
    "six patients at the 5.5 g/m^2 dose level (the set the authors used for",
    "the paper's Figure 4 simulation); clearances and volumes are expressed",
    "per square metre of body surface area and scale linearly with BSA, so",
    "the model is driven with doses in mg and a per-subject BSA. The kinetics",
    "were dose-independent over 2.5-15 g/m^2 and were unchanged by",
    "co-administered cyclophosphamide, so a single typical-value set applies",
    "across dose levels; it carries no between-subject variability because",
    "each patient was fitted individually."
  )
  reference <- paste(
    "O'Dwyer PJ, LaCreta FP, Walczak J, Cox T, Litwin S, Hoffman JP, Zimny M,",
    "Comis RL (1993). Phase I/pharmacokinetic/biochemical study of the",
    "nitroimidazole hypoxic cell sensitiser SR2508 (etanidazole) in",
    "combination with cyclophosphamide. Br J Cancer 68(4):756-766.",
    "doi:10.1038/bjc.1993.424"
  )
  vignette <- "ODwyer_1993_etanidazole"
  dosing <- c("central")
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    BSA = list(
      description = paste(
        "Body surface area. Every clearance and volume is reported per square",
        "metre and enters the model as a linear (exponent 1, uncentred)",
        "multiplier BSA, because the individual fits were parameterised per",
        "m^2 of BSA and doses were given per m^2 (g/m^2)."
      ),
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "No reference/centring value: the per-m^2 parameters are multiplied",
        "directly by BSA. The BSA formula is not stated in the paper. Drug",
        "amount is carried by the event table in mg (a 5.5 g/m^2 dose is",
        "5500 * BSA mg)."
      ),
      source_name = "body surface area (doses and parameters per m^2)"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Creatinine clearance (derived from a nomogram)",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Total body clearance of etanidazole was significantly correlated",
        "with creatinine clearance (Figure 5, r = 0.626, P = 0.0001), but the",
        "paper reports only the scatter plot and correlation coefficient, with",
        "no slope/intercept, so the relationship cannot be encoded as a",
        "covariate effect."
      ),
      source_name = "creatinine clearance"
    )
  )

  compartmentData <- list(
    central = list(analyte = "etanidazole", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "etanidazole", units = "mg", specimen = "serum", verified = FALSE),
    urine = list(analyte = "etanidazole", units = "mg", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 47L,
    n_studies = 1L,
    age_range = "median 60 (range 35-76) years",
    sex_female_pct = 40,
    disease_state = paste(
      "adults with advanced solid tumours (colon 24, lung 8, ovarian 2,",
      "other 13) refractory to standard therapy; ECOG performance status 0-2"
    ),
    dose_range = paste(
      "Etanidazole 2.5-15 g/m^2 as a 30- or 60-min IV infusion (eight dose",
      "levels), given alone and 4 h after cyclophosphamide 750-1000 mg/m^2;",
      "a 1 g/m^2 single dose preceded the combination in the early cohorts."
    ),
    regions = "USA (Fox Chase Cancer Center, Philadelphia)",
    notes = paste(
      "47 patients entered, 46 evaluable; plasma and urine etanidazole by",
      "HPLC in 45. Blood at 0, 0.25, 0.5, 1, 1.5, 2, 4, 8, 12, 24, 36, 48 and",
      "72 h; urine over 48 h. Each patient's plasma fitted individually to a",
      "two-compartment open model in NONLIN84 with 1/y^2 weighting (Data",
      "analysis); the model parameters are the dose-level means of those",
      "individual fits."
    )
  )

  ini({
    # Typical values are the means of the individual two-compartment fits of
    # the six patients at the 5.5 g/m^2 dose level (Table VI, 'Level IV
    # 5.5 g m-2' column; the set used for the paper's Figure 4 simulation).
    # The kinetics were dose-independent (abstract; AUC linear in dose,
    # Figure 3) and unaffected by cyclophosphamide (Table VII), so one set
    # applies across dose levels. All clearances and volumes are per m^2 BSA.

    # Total body clearance CL = 46.6 mL/min/m^2 = 2.796 L/h/m^2 (Table VI),
    # split into renal (79.2% = 36.9 mL/min/m^2 = 2.214 L/h/m^2) and
    # non-renal (the 20.8% balance = 9.7 mL/min/m^2 = 0.582 L/h/m^2).
    lcl_renal <- log(2.214)
    label("Renal clearance per m^2 BSA (L/h/m^2)") # Table VI Level IV: Cl_renal 36.9 mL/min/m^2 (79.2% of Cl_tot)
    lcl_nonrenal <- log(0.582)
    label("Non-renal clearance per m^2 BSA (L/h/m^2)") # Table VI Level IV: Cl_tot 46.6 - Cl_renal 36.9 = 9.7 mL/min/m^2

    lvc <- log(7.15)
    label("Central volume per m^2 BSA (L/m^2)") # Table VI Level IV: Vc 7.15 L/m^2

    # Peripheral volume = Vss - Vc = 20.0 - 7.15 = 12.85 L/m^2.
    lvp <- log(12.85)
    label("Peripheral volume per m^2 BSA (L/m^2)") # Table VI Level IV: Vss 20.0 - Vc 7.15 L/m^2

    # Intercompartmental clearance is not tabulated; derived as the value that
    # reproduces the reported terminal half-life t1/2beta = 5.63 h together
    # with CL, Vc and Vp (gives Q = 9.08 L/h/m^2, t1/2alpha = 18.5 min vs the
    # reported harmonic-mean 17.6 min). See vignette source trace.
    lq <- log(9.083)
    label("Intercompartmental clearance per m^2 BSA (L/h/m^2)") # derived from t1/2beta = 5.63 h (Table VI Level IV)

    # Individual two-compartment fits only; no population IIV or residual-error
    # model was reported (NONLIN84, 1/y^2 weighting). Per-dose-group SEMs are
    # tabulated but were not combined into a population variance.
    propSd <- fixed(0)
    label("Proportional residual error; not reported (fraction)") # individual fits; residual-error model not reported
  })

  model({
    cl_renal <- exp(lcl_renal) * BSA
    cl_nonrenal <- exp(lcl_nonrenal) * BSA
    vc <- exp(lvc) * BSA
    vp <- exp(lvp) * BSA
    q <- exp(lq) * BSA

    kel_renal <- cl_renal / vc
    kel_nonren <- cl_nonrenal / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel_renal + kel_nonren + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Amount excreted unchanged in urine (renal clearance arm)
    d/dt(urine) <- kel_renal * central

    # ug/mL (= mg/L); etanidazole MW 214.18, so 2 mM = 428 ug/mL (Discussion)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
