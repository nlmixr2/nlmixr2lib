VanDenBerg_2025_rifampicin_mouse <- function() {
  description <- "Preclinical (mouse). One-compartment oral population PK of unbound (free) rifampicin in neutropenic CD-1 mice; first-order absorption and elimination, between-subject variability on central volume."
  reference <- paste(
    "Van Den Berg S, et al. (2025) J Antimicrob Chemother 80(5):1259-1267.",
    "doi:10.1093/jac/dkaf056."
  )
  vignette <- "VanDenBerg_2025_rifampicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD-1, female, neutropenic)",
    n_subjects = 219,
    n_studies = 1,
    age_range = "7-8 weeks",
    weight_median = "23.6 g",
    weight_range = "23.6 +/- 1.6 g (mean +/- SD)",
    sex_female_pct = 100,
    disease_state = "neutropenic (cyclophosphamide) thigh or lung infection with E. coli or K. pneumoniae",
    dose_range = "0.5-64 mg/kg single oral dose",
    notes = paste(
      "Outbred female CD-1 mice (Methods, 'In vivo thigh and lung infection models').",
      "A total of 219 plasma samples (one sample per mouse; 3 excluded as <LOQ) over",
      "doses 0.5-64 mg/kg were fitted simultaneously (Results, 'PK of rifampicin').",
      "Doses in mg/kg and mice were scaled to a virtual 1 kg mouse, so parameters are",
      "per-kg and dosing is in mg for a 1 kg mouse (Methods, 'Pharmacokinetic modelling').",
      "The model was fitted to UNBOUND (free) concentrations after converting total",
      "concentrations with the power protein-binding model free = 0.0166 * total^0.8162",
      "(Results, 'Plasma protein binding'); murine binding was >99%, so the apparent",
      "volume and clearance are large relative to total-concentration parameterizations."
    )
  )

  ini({
    lka <- log(1.11)
    label("Absorption rate constant (1/h)") # Table 2: ka = 1.11 /h (RSE 42.3%)
    lcl <- log(7.4)
    label("Apparent clearance of unbound rifampicin, per kg (L/kg/h)") # Table 2: CL/F = 7.4 L/kg/h (RSE 36.8%)
    lvc <- log(169)
    label("Apparent central volume of unbound rifampicin, per kg (L/kg)") # Table 2: Vc/F = 169 L/kg (RSE 21.8%)

    # BSV on central volume only; exponential (log-normal) model.
    # omega^2 = log(1 + CV^2) with CV = 89.4%.
    etalvc ~ log(1 + 0.894^2) # Table 2: 'BSV V (%)' = 89.4 (RSE 11.9%, shrinkage 14%)

    # Constant residual error on natural-log-transformed data (Methods,
    # 'Pharmacokinetic modelling'): log(Cobs) = log(Cc) + eps, eps ~ N(0, sigma^2),
    # i.e. Cc ~ lnorm(SD). The reported 0.33 is the variance on the log scale;
    # SD = sqrt(0.33). The wide, asymmetric bootstrap CI (0.02-0.82) is consistent
    # with a variance near a boundary rather than an SD.
    expSd <- sqrt(0.33)
    label("Log-scale (exponential) residual SD for unbound rifampicin (unitless)") # Table 2: residual error variance 0.33 (RSE 24%, shrinkage 49%)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
