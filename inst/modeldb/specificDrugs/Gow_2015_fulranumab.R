Gow_2015_fulranumab <- function() {
  description <- "Two-compartment population PK model for fulranumab (AMG 403), a fully human anti-nerve growth factor IgG2 monoclonal antibody, after intravenous and subcutaneous dosing in healthy volunteers and adults with knee osteoarthritis (Gow 2015), with first-order SC absorption, SC bioavailability and linear elimination. No covariates retained; residual error not reported."
  reference <- "Gow JM, Tsuji WH, Williams GJ, Mytych D, Sciberras D, Searle SL, Mant T, Gibbs JP. Safety, tolerability, pharmacokinetics, and efficacy of AMG 403, a human anti-nerve growth factor monoclonal antibody, in two phase I studies with healthy volunteers and knee osteoarthritis subjects. Arthritis Res Ther. 2015;17:282. doi:10.1186/s13075-015-0797-9"
  vignette <- "Gow_2015_fulranumab"
  dosing <- c("depot", "central")
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "fulranumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fulranumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "fulranumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested as a continuous covariate on CL and Vc; did not significantly improve the fit and was not retained (Methods 'Population PK modeling with covariate analysis'; Results; Fig. 3a-b). Range in the analysis 57.0-124.5 kg."
    ),
    DIS_OA = list(
      description = "Knee osteoarthritis patient indicator (1 = knee OA patient, 0 = healthy volunteer)",
      units = "(binary)",
      type = "binary",
      notes = "Knee OA diagnosis tested as a dichotomous covariate on CL; did not affect CL or improve the fit and was not retained (Results; Fig. 3c: HV n = 30, knee OA n = 18)."
    ),
    ADA_POS = list(
      description = "Binding anti-drug antibody positive at any post-dose time point (1 = positive)",
      units = "(binary)",
      type = "binary",
      notes = "Tested as a dichotomous covariate on CL; did not significantly alter CL and was not retained (Results; Fig. 3c: ADA-negative n = 34, ADA-positive n = 14). Median CL in ADA-positive subjects was 12% higher. No neutralizing antibodies were detected."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 2L,
    age_range = "18-55 years (healthy volunteers) and 18-65 years (knee OA) by inclusion criteria",
    age_mean = "22.8-46.7 years by single-dose arm; 48.7-53.0 years by multiple-dose arm (Table 1)",
    weight_range = "57.0-124.5 kg (Results, covariate analysis)",
    weight_mean = "71.2-82.8 kg by single-dose arm; 93.4-112 kg by multiple-dose arm (Table 1)",
    sex_female_pct = 23,
    race_ethnicity = c(White = 96, Black = 4),
    disease_state = "Healthy volunteers (single-dose study) and adults with knee osteoarthritis with VAS pain >= 30 mm in the index knee (multiple-dose study).",
    dose_range = "Single 1, 3, 10 or 30 mg IV (1-hour infusion) or 10 or 30 mg SC in healthy volunteers; 3, 10 or 20 mg SC once every 4 weeks for 4 doses in knee OA patients.",
    regions = "Not stated; single-dose study at one site, multiple-dose study at three sites (ClinicalTrials.gov NCT02348879, NCT02318407).",
    notes = paste(
      "Pooled individual PK data from a single-ascending-dose study in healthy volunteers and a multiple-ascending-dose study in knee OA patients (Methods).",
      "48 AMG 403-treated subjects contributed to the population PK analysis (Fig. 3c: 30 healthy volunteers + 18 knee OA; 34 ADA-negative + 14 ADA-positive); four of six 1-mg IV subjects had concentrations near or below the LLOQ and were dropped from the NCA.",
      "Both studies combined (placebo included): 77% male; all Caucasian except three African-American subjects in the multiple-dose study, one of whom received placebo (Results, Study subject characteristics).",
      "Demographics by arm are in Table 1."
    )
  )

  ini({
    # Structural parameters - Results, 'Population pharmacokinetic modeling with
    # exploratory covariate analysis' (the paper prints no parameter table).
    # Standard errors were all <= 17%. CL refers to the IV-referenced clearance;
    # F applies to the SC dose only.
    lka <- log(0.175); label("First-order SC absorption rate ka (1/day)") # Results 'ka = 0.175 day-1'
    lcl <- log(0.254); label("Clearance CL (L/day)") # Results 'CL = 0.254 L/day'
    lvc <- log(3.89); label("Central volume of distribution Vc (L)") # Results 'Vc = 3.89 L'
    lvp <- log(2.92); label("Peripheral volume of distribution Vp (L)") # Results 'Vp = 2.92 L'
    lq <- log(0.784); label("Inter-compartmental clearance Q (L/day)") # Results 'Q = 0.784 L/day'
    lfdepot <- log(0.736); label("SC bioavailability F (fraction)") # Results 'F = 73.6 %'

    # IIV - Results: 'The between-subject variability (BSV) for each parameter
    # was 31 % to 34 %, except for ka (82 %).' Per-parameter values for CL, Vc,
    # Vp and Q are not printed; each is set to the 32.5% midpoint of the printed
    # range. BSV is read as a log-normal CV, omega^2 = log(1 + CV^2). No
    # covariances are reported, so the OMEGA matrix is diagonal. The BSV on F is
    # not encoded: its transformation (log or logit) is not stated.
    etalka ~ 0.5143 # Results 'BSV ... except for ka (82 %)': log(1 + 0.82^2)
    etalcl ~ 0.1004 # Results 'BSV ... 31 % to 34 %': midpoint 32.5%, log(1 + 0.325^2)
    etalvc ~ 0.1004 # Results 'BSV ... 31 % to 34 %': midpoint 32.5%, log(1 + 0.325^2)
    etalvp ~ 0.1004 # Results 'BSV ... 31 % to 34 %': midpoint 32.5%, log(1 + 0.325^2)
    etalq ~ 0.1004 # Results 'BSV ... 31 % to 34 %': midpoint 32.5%, log(1 + 0.325^2)

    # Residual error: not reported in the article or its supplement. Fixed to
    # 0 so simulations return noise-free individual predictions.
    propSd <- fixed(0); label("Proportional residual error; 0 - not reported by the source (fraction)") # not reported
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
