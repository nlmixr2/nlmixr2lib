Inauen_2025_westGrowth_broilerMale <- function() {
  description <- paste(
    "Veterinary (male broiler chicken). Body-weight growth curve for use as the",
    "growth layer of a physiologically-based toxicokinetic (PBTK) model:",
    "the three-parameter West (Richards with d = 3/4) growth curve fitted to",
    "pooled breed-mean body weights of male broiler chicken (Inauen 2025, Westpool",
    "fit), describing a general breed-agnostic individual of the species.",
    "Closed form W(t) = A * (1 + ((W0/A)^(1/4) - 1) * exp(-64/27 * kU * t))^4, where the inflection point is fixed at 31.6% of A.",
    "rxode2 time is age in DAYS since birth or hatch; the output bw is body",
    "weight in kg. No drug, no dosing, no ODE and no between-animal",
    "variability (the fit used breed means). Residual error is the",
    "power-of-the-prediction variance function of the gnls fit (varPower);",
    "the within-breed continuous AR(1) residual correlation is not encoded. Table 3 marks this fit as significantly different from the Richards fit (likelihood-ratio test, alpha = 0.05)."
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
    species = "broiler chicken, male (Gallus gallus domesticus; 6 commercial broiler lines pooled)",
    n_subjects = NA_integer_,
    n_studies = 6L,
    n_breeds = 6L,
    n_observations = 398L,
    age_range = "0 to 70 days",
    weight_range = "0.04 to 5.79 kg (both sexes, breed-mean body weights)",
    sex_female_pct = 0,
    disease_state = "healthy livestock under optimal commercial rearing",
    regions = "commercial broiler lines Arbor Acres Plus, Cobb 500, Ranger Premium, Ross 308, Ross 708, Rowan 708",
    notes = "Breed-mean body weights of males from the producers' optimal performance data (Table 1, refs 55-60), deposited in Additional file 2 (Table 1 reports 796 observations for both sexes together). Broilers are not followed to maturity, so the adult weight A is an extrapolation."
  )

  ini({
    # Table 3 reports the pooled-fit point estimates with their standard errors.
    lbwmax <- log(8.28)
    label("Mature (asymptotic adult) body weight A (kg)") # Table 3, row 'Broiler M / Westpool': A (kg) = 8.28 +/- 0.31
    bw0 <- 0.03
    label("Body weight at age 0 (birth or hatch weight) W0 (kg)") # Table 3, row 'Broiler M / Westpool': W0 (kg) = 0.03 +/- 0.1
    lkgrow_max_relative <- log(0.0118)
    label("Maximal growth rate relative to A, kU (1/day)") # Table 3, row 'Broiler M / Westpool': kU (10^-3 day^-1) = 11.8 +/- 0.2

    # gnls varPower(): residual SD = sigma * |W(t)|^theta (Methods, Fitting; Additional file 1, Pooled model)
    propSd <- 0.2
    label("Residual standard error sigma of the power variance function SD = sigma * bw^theta; kg^(1 - theta) (not stated)") # Table 3, row 'Broiler M / Westpool': sigma = 0.2
    powExp <- 0.59
    label("Exponent theta of the power variance function (unitless)") # Table 3, row 'Broiler M / Westpool': theta = 0.59
  })
  model({
    # rxode2 time is age in days since birth or hatch
    age <- time

    bwmax <- exp(lbwmax)
    kgrow_max_relative <- exp(lkgrow_max_relative)

    # Table 2, West curve, weight W(t)
    bw <- bwmax * (1 + ((bw0 / bwmax)^(1 / 4) - 1) * exp(-64 / 27 * kgrow_max_relative * age))^4

    bw ~ pow(propSd, powExp)
  })
}
