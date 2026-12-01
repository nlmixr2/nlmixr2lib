JimenezToro_2020_ampicillin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic Udea:ICR(CD-2), infected thigh model).",
    "Two-compartment pharmacokinetic model of ampicillin after subcutaneous",
    "injection, with first-order absorption from a subcutaneous depot,",
    "parameterised in the micro-constants Kel, Kcp and Kpc and an absolute",
    "central volume. Jimenez-Toro 2020 used this model, estimated with",
    "nonparametric methods (Pmetrics) in an earlier study of the same group",
    "(Rodriguez 2015), to compute the free time above the MIC (fT>MIC) of each",
    "ampicillin regimen in its neutropenic-mouse thigh infection experiments",
    "against enterococci; the paper prints only the median parameter values",
    "(Kel 20.4 1/h, Vc 0.007 L, Kcp 78.2 1/h, Kpc 15.0 1/h, Ka 6.45 1/h).",
    "Between-subject variability was used in the paper's Monte Carlo",
    "simulation but its magnitude is not printed, so this file carries the",
    "typical (median) subject only and has no eta parameters. Ampicillin",
    "protein binding in mice is about 3% and was ignored by the authors, so Cc",
    "is used as the free concentration. Doses are absolute amounts (mg); the",
    "volume is not weight-normalised, and the experimental mice weighed 23 to",
    "27 g. The companion dose-response models",
    "JimenezToro_2020_ampicillin_ceftriaxone_efaecalis29212,",
    "JimenezToro_2020_ampicillin_ceftriaxone_efaecalis51299 and",
    "JimenezToro_2020_ampicillin_ceftriaxone_efaecium19434 describe the",
    "antibacterial effect as a function of the daily ampicillin dose."
  )
  reference <- paste(
    "Jimenez-Toro I, Rodriguez CA, Zuluaga AF, Otalvaro JD, Vesga O. (2020).",
    "A new pharmacodynamic approach to study antibiotic combinations against",
    "enterococci in vivo: Application to ampicillin plus ceftriaxone.",
    "PLoS One 15(12):e0243365. doi:10.1371/journal.pone.0243365.",
    "PK model originally from Rodriguez CA, Agudelo M, Gonzalez JM, Vesga O,",
    "Zuluaga AF. (2015). An optimized mouse thigh infection model for",
    "enterococci and its impact on antimicrobial pharmacodynamics.",
    "Antimicrob Agents Chemother 59(1):233-238. doi:10.1128/AAC.02352-13."
  )
  vignette <- "JimenezToro_2020_ampicillin_ceftriaxone"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "ampicillin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ampicillin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ampicillin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (Udea:ICR(CD-2), neutropenic, thigh-infected)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "23-27 g",
    sex_female_pct = 100,
    disease_state = "Neutropenic (cyclophosphamide 150 mg/kg day -4 and 100 mg/kg day -1) mice with enterococcal thigh infection",
    dose_range = "Ampicillin 9.4-2400 mg/kg/day, given subcutaneously every 3 h (8 injections of 200 uL over 24 h)",
    regions = "Colombia (University of Antioquia)",
    notes = paste(
      "The PK model was estimated in infected ICR mice in an earlier study of",
      "the same group (Rodriguez 2015, reference 19 of Jimenez-Toro 2020); the",
      "number of mice in that PK study is not given in Jimenez-Toro 2020.",
      "Jimenez-Toro 2020 Methods 'PK/PD analysis' prints the median parameter",
      "values used here and S1 Table gives the resulting fT>MIC for each dose",
      "and strain MIC."
    )
  )

  ini({
    # Jimenez-Toro 2020 Methods, 'PK/PD analysis': 'The median of the
    # parameters were: Kel ... 20.4 h-1, Vc ... 0.007 L, Kcp ... 78.2 h-1,
    # and Kpc ... 15.0 h-1, and Ka ... 6.45 h-1'. Nonparametric (Pmetrics)
    # medians, not population means.
    lka <- log(6.45)
    label("Subcutaneous absorption rate constant Ka (1/h)") # Methods 'PK/PD analysis': Ka = 6.45 h-1
    lkel <- log(20.4)
    label("Elimination rate constant from the central compartment Kel (1/h)") # Methods 'PK/PD analysis': Kel = 20.4 h-1
    lvc <- log(0.007)
    label("Central volume of distribution Vc (L, absolute, not per kg)") # Methods 'PK/PD analysis': Vc = 0.007 L
    lk12 <- log(78.2)
    label("Central-to-peripheral transfer rate constant Kcp (1/h)") # Methods 'PK/PD analysis': Kcp = 78.2 h-1
    lk21 <- log(15.0)
    label("Peripheral-to-central transfer rate constant Kpc (1/h)") # Methods 'PK/PD analysis': Kpc = 15.0 h-1

    # Residual error is not reported in Jimenez-Toro 2020.
    propSd <- fixed(0)
    label("Proportional residual SD (fraction); not reported") # not reported in the source
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
