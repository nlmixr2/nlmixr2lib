Stott_2024_amphotericinB_deoxycholate <- function() {
  description <- paste(
    "Two-compartment IV-infusion population PK model for amphotericin B",
    "deoxycholate in adults with HIV-associated cryptococcal meningitis",
    "(Stott 2024, AMBITION-cm Malawi sub-study), with body weight entering the",
    "central volume as an additive linear intercept-plus-slope term and a",
    "weight-independent clearance; disposition is written with explicit",
    "k12 / k21 micro-constants and no q / vp pair, so solve it with",
    "rxSolve(useLinCmt = FALSE) or the peripheral compartment is silently",
    "discarded. New fit to the Malawi cohort, same structure as the earlier",
    "Vietnam/Uganda model (Stott 2018).",
    sep = " "
  )
  reference <- paste(
    "Stott KE, Mohabir JT, Bowers K, Tenor JL, Toffaletti DL, Unsworth J,",
    "Jimenez-Valverde A, Ahmadu A, Moyo M, Gondwe E, Chimang'anga W,",
    "Chasweka M, Lawrence DS, Jarvis JN, Harrison T, Hope W, Lalloo DG,",
    "Mwandumba HC, Perfect JR, Cuomo CA. Integration of genomic and",
    "pharmacokinetic data to predict clinical outcomes in HIV-associated",
    "cryptococcal meningitis. mBio. 2024;15(10):e01592-24.",
    "doi:10.1128/mbio.01592-24.",
    sep = " "
  )
  vignette <- "Stott_2024_cryptococcal_meningitis"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "amphotericin B", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amphotericin B", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight at enrollment",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Stott 2024 Table 1 footnote: 'volume was estimated as intercept +",
        "slope x patient weight, as previously described (27)'. The weight",
        "effect is an ADDITIVE LINEAR term on the natural scale with a",
        "separately parameterised intercept and slope, NOT an allometric power",
        "term and NOT centred on a reference weight; the intercept is therefore",
        "the central volume extrapolated to zero body weight and is not a",
        "typical-patient value. Clearance in this fit carries no weight term.",
        "Time-fixed at the subject level. Cohort median 50 kg (IQR 47-56 kg).",
        sep = " "
      ),
      source_name = "weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 31L,
    n_studies = 1L,
    age_median = "36 years (IQR 33-41 years)",
    weight_median = "50 kg (IQR 47-56 kg)",
    sex_female_pct = 37,
    disease_state = "HIV-associated cryptococcal meningitis with advanced immunosuppression (median CD4 39 cells/mm^3, IQR 21-83, n = 57)",
    dose_range = paste(
      "Amphotericin B deoxycholate 1 mg/kg once daily by intravenous infusion",
      "for 7 days (AMBITION-cm control arm), together with flucytosine 100",
      "mg/kg/day and, from day 8, fluconazole 1,200 mg/day.",
      sep = " "
    ),
    renal_function = "Cockcroft-Gault CrCl at enrolment median 105.15 mL/min (IQR 80.63-123.05 mL/min)",
    regions = "Malawi (Queen Elizabeth Central Hospital, Blantyre)",
    notes = paste(
      "PK sub-study of the Phase III AMBIsome Therapy Induction OptimisatioN",
      "(AMBITION-cm) trial (ISRCTN72509687); 64 patients were recruited",
      "November 2018 to October 2019, of whom the 31 in the control arm",
      "received amphotericin B deoxycholate. Blood for PK was drawn on days 1",
      "and 7 at 0, 2, 4, 7, 12 and 23 h after drug administration; the whole-",
      "drug data set comprised 577 plasma and 207 CSF samples. For amphotericin",
      "B deoxycholate a new population PK model was fit to this Malawi data set",
      "using the same two-compartment structure as the earlier Vietnam/Uganda",
      "model (Stott 2018), with the non-parametric adaptive grid algorithm of",
      "Pmetrics 2.0.2 under R 4.2.0. The amphotericin B infusion duration is",
      "not stated in this paper; the earlier companion study (Stott 2018)",
      "infused amphotericin B deoxycholate over 5 to 6 h.",
      "",
      "Companion models from the same AMBITION-cm sub-study and cohort:",
      "modellib('Stott_2024_fluconazole'),",
      "modellib('Stott_2023_flucytosine') (flucytosine, reused here) and",
      "modellib('Stott_2022_amphotericinB_liposomal') (liposomal amphotericin",
      "B, reused here). Earlier Vietnam/Uganda amphotericin B deoxycholate",
      "model with the same structure:",
      "modellib('Stott_2018_amphotericinB_deoxycholate').",
      sep = " "
    )
  )

  ini({
    # Structural parameters: Stott 2024 Table 1, amphotericin B deoxycholate
    # "Mean" column. Pmetrics NPAG reports the Mean and SD of each parameter's
    # nonparametric marginal; the means are used as the typical values, as in
    # this group's earlier fits. Clearance and the central volume are REAL (not
    # apparent) because the drug is given intravenously. Table 1 reports a
    # single clearance for amphotericin B deoxycholate (no weight term), while
    # the central volume is the intercept-plus-slope function of weight flagged
    # by the table footnote. The peripheral exchange is reported as K24/K42
    # (the central <-> peripheral pair in the paper's shared 1 = gut,
    # 2 = central, 3 = CSF, 4 = peripheral numbering); amphotericin B has no
    # CSF compartment so K23/K32 and Ka are not estimated for this drug.
    lcl <- log(3.25)
    label("Clearance from central (L/h)") # Stott 2024 Table 1: CL mean 3.25 L/h (SD 1.77, median 2.48)
    lvc <- log(3.14)
    label("Central volume intercept of the linear V-versus-weight relation (L)") # Stott 2024 Table 1: Intercept mean 3.14 L (SD 3.93, median 1.01)
    cov_wt_vc <- 0.53
    label("Body-weight slope of the linear V-versus-weight relation (L/kg)") # Stott 2024 Table 1: Slope mean 0.53 L/kg (SD 0.40, median 0.59)
    lk12 <- log(12.50)
    label("Central-to-peripheral first-order rate constant, paper's K24 (1/h)") # Stott 2024 Table 1: K24 mean 12.50 /h (SD 5.89, median 11.76)
    lk21 <- log(8.65)
    label("Peripheral-to-central first-order rate constant, paper's K42 (1/h)") # Stott 2024 Table 1: K42 mean 8.65 /h (SD 7.92, median 9.75)

    # Inter-individual variability. Pmetrics NPAG estimates a discrete,
    # non-Gaussian joint distribution over the support points and reports only
    # its marginal mean and SD, so the nonparametric shape cannot be
    # reproduced here. Each marginal is approximated by a log-normal with the
    # same coefficient of variation: omega^2 = log(1 + (SD / mean)^2), with the
    # reported mean carried as the median of the log-normal. The weight slope
    # and the volume intercept are each subject-level parameters in a
    # nonparametric fit, so each carries its own eta. The matrix is diagonal
    # because off-diagonal covariances are not reported. See the vignette
    # 'Assumptions and deviations' section.
    etalcl ~ 0.259750 # Table 1: CL        SD 1.77 / mean 3.25 -> log(1 + (1.77/3.25)^2)
    etalvc ~ 0.942537 # Table 1: Intercept SD 3.93 / mean 3.14 -> log(1 + (3.93/3.14)^2)
    etacov_wt_vc ~ 0.450819 # Table 1: Slope SD 0.40 / mean 0.53 -> log(1 + (0.40/0.53)^2)
    etalk12 ~ 0.200513 # Table 1: K24       SD 5.89 / mean 12.50 -> log(1 + (5.89/12.50)^2)
    etalk21 ~ 0.608861 # Table 1: K42       SD 7.92 / mean 8.65 -> log(1 + (7.92/8.65)^2)

    # Residual error. Pmetrics weighted each observation by the inverse of the
    # estimated assay variance and Stott 2024 does not publish the resulting
    # error polynomial, so no fitted residual magnitude exists to transcribe.
    # Both an additive and a proportional term are carried and fixed to zero
    # rather than invented. The supplement reports the LC-MS-MS amphotericin B
    # assay calibration range (0.025-10 mg/L) but no precision CV.
    propSd <- fixed(0)
    label("Proportional residual SD on plasma Cc; 0 -- not reported in the source (fraction)") # Stott 2024: Pmetrics NPAG, residual-error coefficient not published
    addSd <- fixed(0)
    label("Additive residual SD on plasma Cc; 0 -- not reported in the source (mg/L)") # Stott 2024: Pmetrics NPAG, residual-error coefficient not published
  })
  model({
    # Individual parameters. Clearance carries no covariate; the central volume
    # is the additive linear function of weight (intercept + slope x WT). In a
    # nonparametric fit the intercept and the slope are each subject-level
    # parameters, so each carries its own log-normal eta.
    wt_vc <- cov_wt_vc * exp(etacov_wt_vc)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) + wt_vc * WT
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel <- cl / vc

    # Dose enters central as a zero-order intravenous infusion, encoded on the
    # event rows. Explicit micro-constant disposition (no q / vp pair).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
