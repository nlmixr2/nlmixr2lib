Inauen_2025_vonBertalanffyGrowth_dairyCattle <- function() {
  description <- paste(
    "Veterinary (dairy cattle). Body-weight growth curve for use as the",
    "growth layer of a physiologically-based toxicokinetic (PBTK) model:",
    "the three-parameter Von Bertalanffy (Richards with d = 2/3) growth curve fitted to",
    "pooled breed-mean body weights of dairy cattle (Inauen 2025, Bertpool",
    "fit), describing a general breed-agnostic individual of the species.",
    "Closed form W(t) = A * (1 + ((W0/A)^(1/3) - 1) * exp(-9/4 * kU * t))^3, where the inflection point is fixed at 29.6% of A.",
    "rxode2 time is age in DAYS since birth or hatch; the output bw is body",
    "weight in kg. No drug, no dosing, no ODE and no between-animal",
    "variability (the fit used breed means). Residual error is the",
    "power-of-the-prediction variance function of the gnls fit (varPower);",
    "the within-breed continuous AR(1) residual correlation is not encoded."
  )
  reference <- paste(
    "Inauen D, Lautz LS, Hendriks AJ, Gehring R. A general Richards family",
    "growth curve fit in European livestock for use in physiologically-based",
    "toxicokinetic modelling. BMC Vet Res. 2026;22:16 (published online 2025-12-04).",
    "doi:10.1186/s12917-025-04982-8."
  )
  vignette <- "Inauen_2025_livestock_growth"
  units <- list(
    time = "day (age since birth or hatch)",
    dosing = "n/a (no exogenous dosing; PBTK system-physiology growth model)",
    concentration = "n/a (no drug concentration). The output bw is body weight in kg."
  )

  covariateData <- list()

  population <- list(
    species = "dairy cattle (Bos taurus; 6 breeds pooled, females)",
    n_subjects = NA_integer_,
    n_studies = 4L,
    n_breeds = 6L,
    n_observations = 133L,
    age_range = "0 to 790 days (data truncated at 800 days)",
    weight_range = "43.0 to 545.8 kg (breed-mean body weights)",
    sex_female_pct = 100,
    disease_state = "healthy livestock (heifers)",
    regions = "Ayrshire, Brown Swiss, Guernsey, Holstein, Holstein Friesian, Milking Shorthorn",
    notes = "Breed-mean body weights from 4 publications (Table 1, refs 20, 32-34), deposited in Additional file 2. Jersey was fitted separately and is excluded from the pooled fit. Data were truncated at 800 days so that the single breed followed to maturity (Holstein Friesian) does not dominate late times."
  )

  ini({
    # Table 3 reports the pooled-fit point estimates with their standard errors.
    lbwmax <- log(665.0)
    label("Mature (asymptotic adult) body weight A (kg)") # Table 3, row 'Dairy cattle / Bertpool': A (kg) = 665.0 +/- 31.3
    bw0 <- 42.7
    label("Body weight at age 0 (birth or hatch weight) W0 (kg)") # Table 3, row 'Dairy cattle / Bertpool': W0 (kg) = 42.7 +/- 2.6
    lkgrow_max_relative <- log(0.0012)
    label("Maximal growth rate relative to A, kU (1/day)") # Table 3, row 'Dairy cattle / Bertpool': kU (10^-3 day^-1) = 1.2 +/- 0.1

    # gnls varPower(): residual SD = sigma * |W(t)|^theta (Methods, Fitting; Additional file 1, Pooled model)
    propSd <- 0.5
    label("Residual standard error sigma of the power variance function SD = sigma * bw^theta; kg^(1 - theta) (not stated)") # Table 3, row 'Dairy cattle / Bertpool': sigma = 0.5
    powExp <- 0.63
    label("Exponent theta of the power variance function (unitless)") # Table 3, row 'Dairy cattle / Bertpool': theta = 0.63
  })
  model({
    # rxode2 time is age in days since birth or hatch
    age <- time

    bwmax <- exp(lbwmax)
    kgrow_max_relative <- exp(lkgrow_max_relative)

    # Table 2, VonBertalanffy curve, weight W(t)
    bw <- bwmax * (1 + ((bw0 / bwmax)^(1 / 3) - 1) * exp(-9 / 4 * kgrow_max_relative * age))^3

    bw ~ pow(propSd, powExp)
  })
}
