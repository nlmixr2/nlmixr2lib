Tannenbaum_2020_solifenacin_ndo_under5 <- function() {
  description <- paste(
    "One-compartment population pharmacokinetic model with first-order",
    "absorption and an absorption lag time for oral solifenacin succinate",
    "suspension in children aged 6 months to <5 years with neurogenic detrusor",
    "overactivity (Tannenbaum 2020, MARMOSET phase III trial). Fat-free mass",
    "and serum alpha-1-acid glycoprotein scale CL/F and V/F as power",
    "functions with estimated exponents; proportional residual error. The",
    "paper's CYP3A4 ontogeny function on the CYP3A4-mediated part of CL/F is",
    "not published, so CL/F is the printed value at complete CYP3A4",
    "maturation."
  )
  reference <- paste(
    "Tannenbaum S, den Adel M, Krauwinkel W, Meijer J, Hollestein-Havelaar A,",
    "Verheggen F, Newgreen D. Pharmacokinetics of solifenacin in pediatric",
    "populations with overactive bladder or neurogenic detrusor overactivity.",
    "Pharmacol Res Perspect. 2020;8(6):e00684. doi:10.1002/prp2.684.",
    "Parameter estimates are from Table 3C and its footnotes."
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
        "Power effect on CL/F and V/F normalised to 11.8 kg (Table 3C",
        "footnote f). Tannenbaum 2020 cites Janmahasatian 2005 for fat-free",
        "mass but does not print the formula. Baseline value."
      ),
      source_name = "FFM"
    ),
    AAG = list(
      description = "Serum alpha-1-acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F and V/F normalised to 0.70 g/L. Table 3C",
        "footnote f prints the reference as 'AGP = 70 ng/mL'; the Methods",
        "state the AGP assay range as 20-600 mg/dL, so the reference is",
        "70 mg/dL = 0.70 g/L. Measured once, at the week-24 visit."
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
    n_subjects = 23L,
    n_studies = 1L,
    age_range = "6 months to <5 years",
    age_mean = "15.88 months (6 months to <2 years, n = 4); 39.39 months (2 to <5 years, n = 19)",
    weight_mean = "10.10 kg (6 months to <2 years); 13.84 kg (2 to <5 years)",
    sex_female_pct = 60.9,
    race_ethnicity = c(White = 52.2, Asian = 47.8),
    disease_state = "Neurogenic detrusor overactivity (NDO)",
    dose_range = paste(
      "Once-daily oral solifenacin succinate suspension starting at PED2.5",
      "(<2 years) or PED5 (>2 years) and titrated every 3 weeks up to week",
      "12 between weight-adjusted pediatric equivalent doses PED2.5, PED5,",
      "PED7.5 and PED10 (equivalent to 2.5-10 mg in adults), then fixed to",
      "week 52."
    ),
    regions = "Multinational",
    notes = paste(
      "Demographics are for the 23 MARMOSET patients who received",
      "solifenacin (Table 1C); 21 contributed PK (Table 4C). PK samples:",
      "pre-dose and 1-3, 4-5 and 7-10 h post-dose at up to three of the",
      "week-12, -24 and -36 visits. The published model also applied a",
      "CYP3A4 ontogeny function (cited to Lin 2016) to the CYP3A4-mediated",
      "portion of CL/F; neither the function nor that portion is printed,",
      "and it is omitted here, so this model represents complete CYP3A4",
      "maturation (Table 3C footnote f)."
    )
  )

  ini({
    # Structural parameters (Table 3C); typical values for FFM = 11.8 kg,
    # AGP = 0.70 g/L and complete maturation of CYP3A4 (footnote f).
    lcl <- log(4.03); label("Apparent clearance CL/F at complete CYP3A4 maturation (L/h)") # Table 3C 'CL/F (L h-1)' = 4.03
    lvc <- log(106); label("Apparent volume of distribution V/F (L)") # Table 3C 'V/F (L)' = 106
    lka <- log(1.22); label("First-order absorption rate constant ka (1/h)") # Table 3C 'ka (h-1)' = 1.22
    ltlag <- log(0.688); label("Absorption lag time ALAG (h)") # Table 3C 'ALAG (h)' = 0.688

    # Covariate effects (power-model exponents, Table 3C footnote b)
    cov_aag_cl <- -0.382; label("Power exponent of AGP on CL/F (unitless)") # Table 3C 'AGP on CL/F' = -0.382
    cov_ffm_cl <- 0.933; label("Power exponent of FFM on CL/F (unitless)") # Table 3C 'FFM on CL/F' = 0.933
    cov_aag_vc <- -0.337; label("Power exponent of AGP on V/F (unitless)") # Table 3C 'AGP on V/F' = -0.337
    cov_ffm_vc <- 0.957; label("Power exponent of FFM on V/F (unitless)") # Table 3C 'FFM on V/F' = 0.957

    # IIV: Table 3C prints NONMEM OMEGA variances.
    etalcl ~ 0.118 # Table 3C IIV 'CL/F' = 0.118
    etalvc ~ 0.122 # Table 3C IIV 'V/F' = 0.122
    etalka ~ 0.878 # Table 3C IIV 'ka' = 0.878

    # Residual error: Table 3C prints the NONMEM SIGMA variance; nlmixr2 takes
    # the SD.
    propSd <- sqrt(0.0122); label("Proportional residual SD (fraction)") # Table 3C 'Proportional' = 0.0122 (variance)
  })

  model({
    # Individual parameters (Table 3C; power covariate models, footnote b).
    # No CYP3A4 ontogeny factor: its form is not published (see population).
    cl <- exp(lcl + etalcl) * (FFM / 11.8)^cov_ffm_cl * (AAG / 0.70)^cov_aag_cl
    vc <- exp(lvc + etalvc) * (FFM / 11.8)^cov_ffm_vc * (AAG / 0.70)^cov_aag_vc
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- tlag

    # Dose in mg solifenacin free base, volume in L -> mg/L; x1000 gives ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
