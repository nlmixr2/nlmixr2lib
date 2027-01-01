Obura_2026_praziquantel <- function() {
  description <- paste(
    "Two-compartment oral population PK model with a first-order absorption compartment and an",
    "absorption lag for TOTAL praziquantel (R-PZQ plus S-PZQ) in 250 Ugandan children aged 1-8",
    "years with intestinal Schistosoma mansoni schistosomiasis: 190 children aged 1-4 years from",
    "the Praziquantel in Preschoolers (PIP) trial, given 40 mg/kg once or 80 mg/kg as two 40 mg/kg",
    "doses 3 h apart, pooled with 60 children aged 3-8 years from the SIMI study given 40 or",
    "60 mg/kg once. Fitted non-parametrically with the NPAG algorithm in Pmetrics 2.1.1.",
    "Clearance and central volume are scaled allometrically to a 14 kg child (fixed exponents 0.75",
    "and 1); the intercompartmental rate constants Kcp (k12) and Kpc (k21), the absorption rate and",
    "the lag are primary parameters, each with its own inter-individual variability. Oral",
    "bioavailability was not estimated, so clearance and volume are apparent and lfdepot is a fixed",
    "unit anchor. Age, sex and dose regimen were screened and not retained. Residual unexplained",
    "variability is carried as fixed(0) because the proportional error term and the Pmetrics",
    "assay-error polynomial were not published. The companion logistic exposure-response models of",
    "parasitological and antigenic cure are NOT encoded because their intercepts are unreported;",
    "see the vignette.",
    sep = " "
  )
  reference <- paste(
    "Obura B, Edielu A, Unsworth J, Jimenez-Valverde A, Ayebazibwe GK, Webb EL, Mawa PA,",
    "Hoekstra PT, van Dam GJ, Waitt C, Friedman J, Bustinduy AL, Das S, Hope W.",
    "Optimal regimens of praziquantel for schistosomiasis in young children.",
    "mBio. 2026;17(12):e02512-26. doi:10.1128/mbio.02512-26. PMCID: PMC13850076. PMID: 42986110.",
    sep = " "
  )
  vignette <- "Obura_2026_praziquantel"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "praziquantel", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "praziquantel", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "praziquantel", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling implemented a priori with exponents fixed at 0.75 on clearance and 1 on",
        "central volume, normalised to the 14 kg median weight of the pooled population (Methods,",
        "Structural model development, Eq. 2; Table 2 footnote). Table 1 weight ranges: PIP",
        "8.7-21.5 kg, SIMI 15-34 kg.",
        sep = " "
      ),
      source_name = "wt"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Tested by stepwise forward inclusion (P < 0.05) and backward elimination (P < 0.01) and",
        "not retained: 'None of the other covariates were significantly related to the Bayesian",
        "posterior PK parameters' (Results, Population PK modeling). Cohort range 1-8 years.",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "categorical",
      notes = paste(
        "Tested as 'sex' in the stepwise covariate search and not retained (Methods; Results).",
        "125 of 250 children were female (Table 1).",
        sep = " "
      )
    ),
    DOSE_HIGH = list(
      description = "High-dose regimen indicator (80 mg/kg split dose vs 40 mg/kg)",
      units = "(binary)",
      type = "categorical",
      notes = paste(
        "'treatment regimen (80 mg/kg vs 40 mg/kg)' was tested in the stepwise covariate search and",
        "not retained (Methods, Structural model development).",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 250L,
    n_studies = 2L,
    age_range = "1-8 years (PIP 1-4.2 years; SIMI 3-8 years)",
    age_median = "Means by arm: PIP 2.8 (40 mg/kg) and 2.7 years (80 mg/kg); SIMI 6.4 (40 mg/kg) and 6.3 years (60 mg/kg)",
    weight_range = "8.7-34 kg (PIP 8.7-21.5 kg; SIMI 15-34 kg)",
    weight_median = "14 kg pooled median (the allometric reference); arm means PIP 13.6 and 13.4 kg, SIMI 21.8 and 23.0 kg",
    sex_female_pct = 50.0,
    race_ethnicity = "Not reported (Ugandan children from villages on the shore of Lake Albert)",
    disease_state = paste(
      "Active intestinal Schistosoma mansoni infection confirmed by Kato-Katz. PIP: light infection",
      "(1-99 epg) in 127 of 190, moderate in 33, heavy (>=400 epg) in 30; mean egg count 280 and",
      "226 epg in the 40 and 80 mg/kg arms. SIMI: heavy in 23 of 60, moderate in 17, light in 19.",
      sep = " "
    ),
    dose_range = paste(
      "Oral praziquantel after a meal of local foods. PIP: 40 mg/kg once (n = 93) or 80 mg/kg given",
      "as two 40 mg/kg doses 3 h apart (n = 97), by weight-band fixed doses. SIMI: 40 mg/kg",
      "(n = 30) or 60 mg/kg (n = 30) once.",
      sep = " "
    ),
    regions = "Uganda (Buliisa district, Lake Albert)",
    notes = paste(
      "Baseline demographics from Table 1. 1,007 plasma samples, 69 (6.8%) below the 0.01 mg/L",
      "LLOQ. PIP samples at 0, 1.5, 3, 4 and 6 h after the first dose; SIMI samples at 0, 1, 2, 4,",
      "6, 12 and 24 h. R- and S-PZQ were quantified separately by LC-MS/MS (linear 0.01-10 mg/L)",
      "and the model was fitted to their sum. The SIMI data are those of Bustinduy 2016",
      "(Bustinduy_2016_praziquantel).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # All structural values are the MEAN of the NPAG non-parametric parameter
    # distribution reported in Table 2 (250 children, both studies pooled);
    # the Table 2 median is recorded in each trailing comment. The mean is used
    # for consistency with the sibling Pmetrics/NPAG extractions
    # Bustinduy_2016_praziquantel and Bustinduy_2020_praziquantel, and because
    # the mean vector reproduces the paper's reported AUC0-24 medians and IQRs
    # (see the vignette).
    #
    # Oral bioavailability was not estimated, so CL and V are apparent and every
    # value below is conditional on F = 1.
    # ------------------------------------------------------------------------
    lka <- log(2.14); label("Absorption rate constant from the gut to the central compartment (1/h)")
    # Table 2, 'ka (h-1)' mean = 2.14 (median 1.19, SD 1.90, CV 88.70%)
    lcl <- log(307.97); label("Apparent clearance for a 14 kg child, Clpop (L/h)")
    # Table 2, 'Clpop (L/h/14 kg)' mean = 307.97 (median 223.02, SD 242.17, CV 78.63%)
    lvc <- log(223.57); label("Apparent central volume for a 14 kg child, Vpop (L)")
    # Table 2, 'Vpop (L/14 kg)' mean = 223.57 (median 142.68, SD 195.69, CV 87.53%)

    lk12 <- log(10.84); label("Transfer rate constant central -> peripheral1, Kcp (1/h)")
    # Table 2, 'kcp (h-1)' mean = 10.84 (median 12.41, SD 5.62, CV 51.81%)
    lk21 <- log(9.18); label("Transfer rate constant peripheral1 -> central, Kpc (1/h)")
    # Table 2, 'kpc (h-1)' mean = 9.18 (median 8.60, SD 6.63, CV 72.23%)

    ltlag <- log(1.19); label("Absorption lag time (h)")
    # Table 2, 'Tlag (h)' mean = 1.19 (median 0.73, SD 1.01, CV 84.99%)

    lfdepot <- fixed(log(1)); label("Oral bioavailability of the depot (unitless)")
    # Not estimated: Eqs. 1-4 contain no F and Table 2 reports only apparent CL and V.

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on clearance (unitless)")
    # Methods (Structural model development): 'Allometric exponents were fixed to 0.75 and 1 for clearance and volume'
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on central volume (unitless)")
    # Methods (Structural model development): exponent on volume fixed to 1; Eq. 2 '(wt/14)'

    # ------------------------------------------------------------------------
    # Inter-individual variability. NPAG estimates a discrete non-parametric
    # distribution, not a parametric omega. Table 2 CV% equals SD / mean on the
    # linear scale (e.g. 242.17 / 307.97 = 78.63%), so each CV% is carried as a
    # LOG-NORMAL approximation, omega^2 = log(CV^2 + 1). Covariances are not
    # reported and are therefore absent.
    # ------------------------------------------------------------------------
    etalka ~ 0.580409 # Table 2 ka CV 88.70% -> log(0.8870^2 + 1)
    etalcl ~ 0.481356 # Table 2 Clpop CV 78.63% -> log(0.7863^2 + 1)
    etalvc ~ 0.568802 # Table 2 Vpop CV 87.53% -> log(0.8753^2 + 1)
    etalk12 ~ 0.237778 # Table 2 kcp CV 51.81% -> log(0.5181^2 + 1)
    etalk21 ~ 0.419839 # Table 2 kpc CV 72.23% -> log(0.7223^2 + 1)
    etaltlag ~ 0.543678 # Table 2 Tlag CV 84.99% -> log(0.8499^2 + 1)

    # ------------------------------------------------------------------------
    # Residual unexplained variability. Results: 'A proportional error model
    # described the residual unexplained variability in the data', with the
    # data weighted by the reciprocal of the assay variance (Methods). Neither
    # the proportional term nor the assay-error polynomial is printed in the
    # paper or Table S1, so it is carried as fixed(0) rather than invented.
    # ------------------------------------------------------------------------
    propSd <- fixed(0); label("Proportional residual SD; 0 -- not reported in the source (fraction)")
  })

  model({
    # 1. Individual parameters; CL and V scaled to a 14 kg child (Eq. 2).
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 14)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 14)^cov_wt_vc
    tlag <- exp(ltlag + etaltlag)

    kcp <- exp(lk12 + etalk12)
    kpc <- exp(lk21 + etalk21)

    # 2. Intercompartmental clearance and peripheral volume derived from the
    #    primary rate constants, so the ODEs are driven by q / vp (the same
    #    routing as Bustinduy_2016_praziquantel, which keeps the closed-form and
    #    ODE solvers in agreement).
    q <- kcp * vc
    vp <- q / kpc

    # 3. Micro-constants.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Eqs. 1-3: gut (A1), central (A2) and peripheral (A3) amounts in mg.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Absorption lag and the unit bioavailability anchor.
    alag(depot) <- tlag
    f(depot) <- exp(lfdepot)

    # 6. Eq. 4: total plasma PZQ (R + S), mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
