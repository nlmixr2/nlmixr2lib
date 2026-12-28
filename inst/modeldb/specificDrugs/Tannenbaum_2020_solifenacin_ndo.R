Tannenbaum_2020_solifenacin_ndo <- function() {
  description <- paste(
    "One-compartment population pharmacokinetic model with first-order",
    "absorption and an absorption lag time for oral solifenacin succinate",
    "suspension in children and adolescents (5 to <18 years) with neurogenic",
    "detrusor overactivity (Tannenbaum 2020, MONKEY phase III trial). Fat-free",
    "mass and serum alpha-1-acid glycoprotein scale CL/F and V/F as power",
    "functions with estimated exponents; combined proportional and additive",
    "residual error."
  )
  reference <- paste(
    "Tannenbaum S, den Adel M, Krauwinkel W, Meijer J, Hollestein-Havelaar A,",
    "Verheggen F, Newgreen D. Pharmacokinetics of solifenacin in pediatric",
    "populations with overactive bladder or neurogenic detrusor overactivity.",
    "Pharmacol Res Perspect. 2020;8(6):e00684. doi:10.1002/prp2.684.",
    "Parameter estimates are from Table 3B and its footnotes."
  )
  vignette <- "Tannenbaum_2020_solifenacin"
  # Doses are mg of solifenacin free base: every row of Table 4 satisfies
  # (AUC/D) x (CL/F) = 754 = 1000 x 362.5/480.6, the free-base/succinate
  # molecular-weight ratio, so CL/F refers to the free-base dose while AUC/D
  # is per mg of solifenacin succinate. Convert a succinate dose with x 0.7543.
  units <- list(time = "h", dosing = "mg (solifenacin free base)", concentration = "ng/mL")

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F and V/F normalised to 30 kg (Table 3B footnote",
        "e). Tannenbaum 2020 cites Janmahasatian 2005 for fat-free mass but",
        "does not print the formula. Baseline value."
      ),
      source_name = "FFM"
    ),
    AAG = list(
      description = "Serum alpha-1-acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F and V/F normalised to 0.72 g/L. Table 3B",
        "footnote e prints the reference as 'AGP = 72 ng/mL'; the Methods",
        "state the AGP assay range as 20-600 mg/dL, so the reference is",
        "72 mg/dL = 0.72 g/L. Measured once, at the week-12, -24 or -36 visit."
      ),
      source_name = "AGP"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "solifenacin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "solifenacin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 76L,
    n_studies = 1L,
    age_range = "5 to <18 years",
    age_mean = "8.3 years (children, n = 42); 13.9 years (adolescents, n = 34)",
    weight_mean = "28.13 kg (children); 50.35 kg (adolescents)",
    sex_female_pct = 51.3,
    race_ethnicity = c(White = 59.2, Black = 2.6, Asian = 30.3, `American Indian or Alaska Native` = 1.3, Other = 6.6),
    disease_state = "Neurogenic detrusor overactivity (NDO)",
    dose_range = paste(
      "Once-daily oral solifenacin succinate suspension starting at PED5 and",
      "titrated every 3 weeks up to week 12 between weight-adjusted",
      "pediatric equivalent doses PED2.5, PED5, PED7.5 and PED10 (equivalent",
      "to 2.5-10 mg in adults), then fixed to week 52."
    ),
    regions = "Multinational",
    notes = paste(
      "Demographics are for the 76 MONKEY patients who received solifenacin",
      "(Table 1B); 59 contributed PK (Table 4B). PK samples: pre-dose and",
      "1-3, 4-6 and 7-10 h post-dose at one or two of the week-12, -24 and",
      "-36 visits."
    )
  )

  ini({
    # Structural parameters (Table 3B); typical values for FFM = 30 kg and
    # AGP = 0.72 g/L (footnote e).
    lcl <- log(6.22); label("Apparent clearance CL/F (L/h)") # Table 3B 'CL/F (L h-1)' = 6.22
    lvc <- log(283); label("Apparent volume of distribution V/F (L)") # Table 3B 'V/F (L)' = 283
    lka <- log(1.38); label("First-order absorption rate constant ka (1/h)") # Table 3B 'ka (h-1)' = 1.38
    ltlag <- log(0.934); label("Absorption lag time ALAG (h)") # Table 3B 'ALAG (h)' = 0.934

    # Covariate effects (power-model exponents, Table 3B footnote b)
    cov_aag_cl <- -1.18; label("Power exponent of AGP on CL/F (unitless)") # Table 3B 'AGP on CL/F' = -1.18
    cov_ffm_cl <- 0.431; label("Power exponent of FFM on CL/F (unitless)") # Table 3B 'FFM on CL/F' = 0.431
    cov_aag_vc <- -0.184; label("Power exponent of AGP on V/F (unitless)") # Table 3B 'AGP on V/F' = -0.184
    cov_ffm_vc <- 1.14; label("Power exponent of FFM on V/F (unitless)") # Table 3B 'FFM on V/F' = 1.14

    # IIV: Table 3B prints NONMEM OMEGA variances.
    etalcl ~ 0.128 # Table 3B IIV 'CL/F' = 0.128
    etalvc ~ 0.308 # Table 3B IIV 'V/F' = 0.308
    etalka ~ 0.961 # Table 3B IIV 'ka' = 0.961

    # Residual error: Table 3B prints NONMEM SIGMA variances; nlmixr2 takes
    # SDs, so each is square-rooted.
    propSd <- sqrt(0.0237); label("Proportional residual SD (fraction)") # Table 3B 'Proportional' = 0.0237 (variance)
    addSd <- sqrt(0.0674); label("Additive residual SD (ng/mL)") # Table 3B 'Additive' = 0.0674 (variance)
  })

  model({
    # Individual parameters (Table 3B; power covariate models, footnote b)
    cl <- exp(lcl + etalcl) * (FFM / 30)^cov_ffm_cl * (AAG / 0.72)^cov_aag_cl
    vc <- exp(lvc + etalvc) * (FFM / 30)^cov_ffm_vc * (AAG / 0.72)^cov_aag_vc
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- tlag

    # Dose in mg solifenacin free base, volume in L -> mg/L; x1000 gives ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
