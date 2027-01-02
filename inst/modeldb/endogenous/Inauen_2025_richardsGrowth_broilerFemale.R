Inauen_2025_richardsGrowth_broilerFemale <- function() {
  description <- paste(
    "Veterinary (female broiler chicken). Body-weight growth curve for use as the",
    "growth layer of a physiologically-based toxicokinetic (PBTK) model:",
    "the four-parameter unified Richards growth curve fitted to",
    "pooled breed-mean body weights of female broiler chicken (Inauen 2025, Richpool",
    "fit), describing a general breed-agnostic individual of the species.",
    "Closed form W(t) = A * (1 + ((W0/A)^(1 - d) - 1) * exp(-kU * t / d^(d/(1 - d))))^(1/(1 - d)), where the inflection point is estimated through the shape parameter d.",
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
    species = "broiler chicken, female (Gallus gallus domesticus; 6 commercial broiler lines pooled)",
    n_subjects = NA_integer_,
    n_studies = 6L,
    n_breeds = 6L,
    n_observations = 398L,
    age_range = "0 to 70 days",
    weight_range = "0.04 to 5.79 kg (both sexes, breed-mean body weights)",
    sex_female_pct = 100,
    disease_state = "healthy livestock under optimal commercial rearing",
    regions = "commercial broiler lines Arbor Acres Plus, Cobb 500, Ranger Premium, Ross 308, Ross 708, Rowan 708",
    notes = "Breed-mean body weights of females from the producers' optimal performance data (Table 1, refs 55-60), deposited in Additional file 2 (Table 1 reports 796 observations for both sexes together). Broilers are not followed to maturity, so the adult weight A is an extrapolation."
  )

  paper_specific_parameters <- c("dshape")

  ini({
    # Table 3 reports the pooled-fit point estimates with their standard errors.
    lbwmax <- log(6.76)
    label("Mature (asymptotic adult) body weight A (kg)") # Table 3, row 'Broiler F / Richpool': A (kg) = 6.76 +/- 0.33
    bw0 <- 0.06
    label("Body weight at age 0 (birth or hatch weight) W0 (kg)") # Table 3, row 'Broiler F / Richpool': W0 (kg) = 0.06 +/- 0.1
    lkgrow_max_relative <- log(0.0122)
    label("Maximal growth rate relative to A, kU (1/day)") # Table 3, row 'Broiler F / Richpool': kU (10^-3 day^-1) = 12.2 +/- 0.3
    dshape <- 0.77
    label("Richards shape parameter d (unitless)") # Table 3, row 'Broiler F / Richpool': d = 0.77 +/- 0.01

    # gnls varPower(): residual SD = sigma * |W(t)|^theta (Methods, Fitting; Additional file 1, Pooled model)
    propSd <- 0.2
    label("Residual standard error sigma of the power variance function SD = sigma * bw^theta; kg^(1 - theta) (not stated)") # Table 3, row 'Broiler F / Richpool': sigma = 0.2
    powExp <- 0.66
    label("Exponent theta of the power variance function (unitless)") # Table 3, row 'Broiler F / Richpool': theta = 0.66
  })
  model({
    # rxode2 time is age in days since birth or hatch
    age <- time

    bwmax <- exp(lbwmax)
    kgrow_max_relative <- exp(lkgrow_max_relative)

    # Table 2, Richards curve, weight W(t)
    bw <- bwmax * (1 + ((bw0 / bwmax)^(1 - dshape) - 1) *
      exp(-kgrow_max_relative * age / dshape^(dshape / (1 - dshape))))^(1 / (1 - dshape))

    bw ~ pow(propSd, powExp)
  })
}
