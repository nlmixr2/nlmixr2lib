Salehifar_2017_propranolol <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption and",
    "first-order elimination for a single 40 mg oral dose of immediate-release",
    "propranolol in healthy Iranian adults (Salehifar 2017, P-Pharm 1.5).",
    "All parameters are apparent (divided by the unknown oral bioavailability",
    "F). The paper does not print its population parameter table: typical",
    "CL/F, Vc/F and ka are lognormal medians moment-matched from the Table 2",
    "mean +/- SD of the individual Bayesian estimates, and Q/F and Vp/F are",
    "back-solved from the printed alpha and beta half-lives with the exact",
    "two-compartment identities. IIV on CL/F, Vc/F and ka is the spread of",
    "the individual estimates, not an estimated omega; residual error is not",
    "reported and is fixed to zero."
  )
  reference <- paste(
    "Salehifar E, Ebrahim S, Shiran MR, Faramarzi F, Askari Rad H, Avan R,",
    "Mohseni Kiasari A, Ebrahimi P. Pharmacokinetic Parameters and",
    "Over-Responsiveness of Iranian Population to Propranolol.",
    "Adv Pharm Bull. 2017;7(2):195-202. doi:10.15171/apb.2017.024."
  )
  vignette <- "Salehifar_2017_propranolol"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "propranolol", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "propranolol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "propranolol", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Not a model covariate. Salehifar 2017 compared the individual",
        "post-hoc estimates between 10 men and 10 women with an independent",
        "samples t-test (Table 2): only ka differed (0.50 +/- 0.03 vs",
        "0.56 +/- 0.06 1/h, p = 0.009). No sex effect was built into the",
        "P-Pharm population model, so ka is pooled here."
      ),
      source_name = "sex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "male 27.3 +/- 5.8 years; female 27.5 +/- 7.2 years (mean +/- SD)",
    weight_range = "male 73.4 +/- 5 kg; female 59.9 +/- 7.6 kg (mean +/- SD)",
    sex_female_pct = 50,
    race_ethnicity = c(Iranian = 100),
    disease_state = paste(
      "Healthy non-smoking adult volunteers with no enzyme inhibitors or",
      "inducers in the previous two weeks; heart rate >= 55 beats/min,",
      "systolic BP >= 110 mmHg."
    ),
    dose_range = paste(
      "Single 40 mg oral propranolol tablet (Tolid Daroo) with 250 mL water",
      "after an overnight fast; fasted to 2 h post-dose. Dose 0.55 +/- 0.04",
      "mg/kg (men) and 0.68 +/- 0.09 mg/kg (women)."
    ),
    regions = "Iran (Fatemeh Zahra hospital, Mazandaran University of Medical Sciences)",
    notes = paste(
      "Salehifar 2017 Table 1 (demographics) and Methods. Plasma sampled at",
      "0, 0.5, 1, 2, 3, 6, 8 and 9 h post-dose; total propranolol by HPLC-UV",
      "(233 nm). Population PK in P-Pharm 1.5 with a heteroscedastic (1/y^2)",
      "error model and lognormal inter-subject variability on all parameters."
    )
  )

  ini({
    # Salehifar 2017 prints no population parameter table. Table 2 gives the
    # sex-stratified mean +/- SD of the 20 individual (post-hoc) P-Pharm
    # estimates. Each typical value below is the lognormal median implied by
    # the pooled N = 20 arithmetic mean m and SD s: m / sqrt(1 + (s/m)^2).
    # The pooled SD combines the two sex groups (within- plus between-group
    # sum of squares, n = 10 each).
    lcl <- log(118.2); label("Apparent clearance CL/F (L/h)") # Abstract pooled mean CL 126.59 (printed 'ml/hr', Table 2 unit 'Lit/hr'); pooled SD 48.40 from Table 2 (M 128.4 +/- 51.6, F 124.7 +/- 47.7); median 126.59/sqrt(1 + 0.3823^2) = 118.2
    lvc <- log(311.3); label("Apparent central volume Vc/F (L)") # Abstract pooled mean Vd 334.12 L; pooled SD 130.16 from Table 2 (M 360.9 +/- 114.8, F 307.4 +/- 144.9); median 334.12/sqrt(1 + 0.3896^2) = 311.3
    lka <- log(0.5271); label("First-order absorption rate constant ka (1/h)") # Table 2 Ka M 0.5 +/- 0.03, F 0.56 +/- 0.06; pooled mean 0.53, SD 0.0555; median 0.53/sqrt(1 + 0.1047^2) = 0.5271

    # Q/F and Vp/F are not printed. They are back-solved from the lognormal
    # medians of the printed half-lives (Table 2 T1/2 alpha M 0.77 +/- 0.13,
    # F 0.70 +/- 0.14 -> median 0.7227 h; T1/2 beta M 19.7 +/- 5.7, F 17.4 +/-
    # 6.4 -> median 17.645 h) with the two-compartment identities
    # alpha * beta = k10 * k21 and alpha + beta = k10 + k12 + k21, where
    # k10 = CL/Vc (Vd is the volume paired with CL: Table 2 'T1/2' =
    # 0.693 * Vd / Cl). This gives k10 = 0.3798, k12 = 0.5194, k21 = 0.0992 1/h.
    lq <- log(161.7); label("Apparent intercompartmental clearance Q/F (L/h)") # back-solved: k12 * Vc = 0.5194 * 311.3 = 161.7 (Table 2 T1/2 alpha and T1/2 beta; reproduces Figure 2 population curve)
    lvp <- log(1630); label("Apparent peripheral volume Vp/F (L)") # back-solved: k12 * Vc / k21 = 161.7 / 0.0992 = 1630 (Table 2 T1/2 alpha and T1/2 beta)

    # IIV: log(1 + CV^2) of the spread of the individual post-hoc estimates
    # in Table 2, NOT P-Pharm's estimated omega^2 (not printed). Post-hoc
    # estimates shrink toward the mean, so these may understate the true
    # variance. No IIV on Q/F or Vp/F: the half-life SDs cannot be mapped
    # onto k12/k21 without their covariance with CL and Vc.
    etalcl ~ 0.1364 # Table 2 Cl pooled CV 0.3823 -> log(1 + 0.3823^2) = 0.1364 (spread of post-hoc estimates)
    etalvc ~ 0.1413 # Table 2 Vd pooled CV 0.3896 -> log(1 + 0.3896^2) = 0.1413 (spread of post-hoc estimates)
    etalka ~ 0.01090 # Table 2 Ka pooled CV 0.1047 -> log(1 + 0.1047^2) = 0.01090 (spread of post-hoc estimates)

    # The paper names a heteroscedastic 1/y^2 (proportional) error model but
    # does not report its magnitude.
    propSd <- fixed(0); label("Proportional residual SD; not reported in the source (fraction)") # Results: 'heteroscedastic error model (1/y^2)'; magnitude not reported
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L; x 1000 for ng/mL.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
