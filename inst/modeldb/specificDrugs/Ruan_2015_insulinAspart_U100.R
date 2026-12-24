Ruan_2015_insulinAspart_U100 <- function() {
  description <- paste(
    "Two-compartment subcutaneous absorption model (Hovorka group form) for",
    "standard-strength (U100, 100 U/mL) insulin aspart given by insulin pump",
    "(prandial boluses and closed-loop basal infusion) to children aged 3-6",
    "years with type 1 diabetes (Ruan 2015). Insulin passes through two",
    "subcutaneous depots in series, each at the fractional rate 1/tmax, so the",
    "plasma insulin peak after a bolus falls at tmax; plasma insulin is the",
    "appearance rate over the weight-normalised metabolic clearance rate",
    "(instantaneous plasma equilibration, no plasma volume) plus a constant",
    "background insulin concentration. Each child was fitted separately",
    "(WinBUGS, vague priors); the typical values are the Table 1 cohort",
    "summaries of the individual posterior medians for the U100 visit, so no",
    "between-subject variability is carried. The diluted (U20) visit is the",
    "sibling model Ruan_2015_insulinAspart_U20.",
    sep = " "
  )
  reference <- paste(
    "Ruan Y, Elleri D, Allen JM, Tauschmann M, Wilinska ME, Dunger DB,",
    "Hovorka R. Pharmacokinetics of diluted (U20) insulin aspart compared",
    "with standard (U100) in children aged 3-6 years with type 1 diabetes",
    "during closed-loop insulin delivery: a randomised clinical trial.",
    "Diabetologia. 2015;58(4):687-690. doi:10.1007/s00125-014-3483-6.",
    "Model equations from ESM Methods (Eqs. 1-3).",
    sep = " "
  )
  vignette <- "Ruan_2015_insulinAspart"
  # ESM Methods: tmax in min, MCRI in L/kg/min, insulin amounts in U.
  # Plasma insulin is reported in pmol/L (Table 1, Fig. 1).
  units <- list(time = "min", dosing = "U", concentration = "pmol/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters linearly: the metabolic clearance rate is per kg (ESM Methods",
        "Eq. 3, MCRI x W). Not tabulated by the paper; the cohort's median",
        "total daily dose of 12.9 U/day at 0.65 U/kg/day implies about 20 kg.",
        sep = " "
      ),
      source_name = "W"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "insulin aspart",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "insulin aspart",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 1L,
    age_range = "3.75-6.96 years",
    age_mean = "5.07 years (SD 1.12)",
    weight_range = "not reported (about 20 kg implied by 12.9 U/day at 0.65 U/kg/day)",
    sex_female_pct = 45.5,
    disease_state = paste(
      "Type 1 diabetes on insulin pump therapy (duration 2.2 +/- 1.0 years;",
      "HbA1c 7.6% +/- 1.3%; BMI SDS 1.0 +/- 0.8; fasting C-peptide median",
      "5 pmol/L, below the 5 pmol/L detection limit in more than half)",
      sep = " "
    ),
    dose_range = paste(
      "Insulin aspart 100 U/mL by Animas 2020 pump: standard bolus-calculator",
      "prandial boluses with the 17:00 evening meal (44 +/- 12 g",
      "carbohydrate), then basal delivery adjusted every 15 min by a model",
      "predictive control algorithm until 08:00 (closed loop). Total daily",
      "dose 12.9 (10.6-16.5) U/day, 0.65 (0.59-0.69) U/kg/day",
      sep = " "
    ),
    regions = "United Kingdom (Cambridge)",
    notes = paste(
      "Open-label randomised two-period crossover (NCT01557634), visits 2-6",
      "weeks apart: standard (U100) at one visit, 1:5 saline-diluted (U20) at",
      "the other. Venous plasma insulin at -30, 0, 30, 60, 90, 120 min and",
      "hourly to 900 min relative to 17:00 (immunochemiluminometric assay,",
      "100% cross-reactivity with aspart). This file is the U100 visit.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 1, column 'Standard strength insulin 100 U/ml (N = 11)'. Each
    # value summarises eleven individual Bayesian fits (posterior medians,
    # ESM Methods), not a population estimate: tmax and MCRI are the cohort
    # means, insc is the cohort median (its distribution is skewed).
    # ------------------------------------------------------------------------
    lka <- log(1 / 59.2)
    label("Fractional transfer rate 1/tmax between and out of the subcutaneous depots (1/min)")
    # Table 1, row 'tmax (min)' = 59.2 +/- 14.4; ka = 1/tmax (ESM Methods Eqs. 1-2)

    lcl <- log(1.98e-2)
    label("Metabolic clearance rate of insulin MCRI per kg body weight (L/kg/min)")
    # Table 1, row 'MCRI (10^-2 x 1/kg/min)' = 1.98 +/- 0.99, i.e. 1.98e-2 L/kg/min

    lrbase <- log(34)
    label("Background plasma insulin concentration insc (pmol/L)")
    # Table 1, row 'insc (pmol/l)' = 34 (IQR 1-72), median

    # ESM Methods / Methods 'Pharmacokinetics': 'The insulin measurement error
    # was assumed to be uncorrelated and normally distributed, with a CV of
    # 6%' -- assumed, not estimated.
    propSd <- fixed(0.06)
    label("Proportional residual error (fraction)")
  })

  model({
    ka <- exp(lka)
    # Insulin metabolic clearance in L/min (MCRI x W, ESM Methods Eq. 3).
    cl <- exp(lcl) * WT
    rbase <- exp(lrbase)

    # ESM Methods Eqs. 1-2: prandial boluses and basal infusion enter the
    # first subcutaneous depot i1 and move to the second depot i2 at 1/tmax.
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1

    # ESM Methods Eq. 3: Iplasma (mU/L) = 1000 / (tmax MCRI W) i2 + insc.
    # 1000 converts U to mU; 6 converts mU/L to pmol/L (1 U insulin aspart =
    # 6 nmol). The factor is the paper's own: ESM Table D1 lists insc
    # 5.6 (0.2, 12.0) mU/L for the same U100 estimates that Table 1 gives as
    # 34 (1-72) pmol/L.
    Cc <- 6 * 1000 * ka * transit1 / cl + rbase
    Cc ~ prop(propSd)
  })
}
