Inauen_2025_westGrowth_beefCattle <- function() {
  description <- paste(
    "Veterinary (beef cattle). Body-weight growth curve for use as the",
    "growth layer of a physiologically-based toxicokinetic (PBTK) model:",
    "the three-parameter West (Richards with d = 3/4) growth curve fitted to",
    "pooled breed-mean body weights of beef cattle (Inauen 2025, Westpool",
    "fit), describing a general breed-agnostic individual of the species.",
    "Closed form W(t) = A * (1 + ((W0/A)^(1/4) - 1) * exp(-64/27 * kU * t))^4, where the inflection point is fixed at 31.6% of A.",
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
    species = "beef cattle (Bos taurus; 10 breeds pooled, male, female and mixed-sex groups)",
    n_subjects = NA_integer_,
    n_studies = 6L,
    n_breeds = 10L,
    n_observations = 231L,
    age_range = "0 to 912 days",
    weight_range = "33.1 to 727.12 kg (breed-mean body weights)",
    sex_female_pct = NA_real_,
    disease_state = "healthy livestock",
    regions = "breeds from Europe, the Americas, Australia and Japan (Aberdeen Angus, Australian Angus, Friesian, Hereford, Holstein Friesian, Japanese Black, Limousin Friesian, Piemont Friesian, Simbrasil, Simmental)",
    notes = "Breed-mean body weights from 6 publications (Table 1, refs 26-31), digitised or tabulated by the authors and deposited in Additional file 2. Groups were male, female or mixed sex; the pooled fit ignores sex. Only the Simmental data start late (100 days). No beef breed was followed to maturity, so the adult weight A is an extrapolation."
  )

  ini({
    # Table 3 reports the pooled-fit point estimates with their standard errors.
    lbwmax <- log(695.4)
    label("Mature (asymptotic adult) body weight A (kg)") # Table 3, row 'Beef cattle / Westpool': A (kg) = 695.4 +/- 33.9
    bw0 <- 40.2
    label("Body weight at age 0 (birth or hatch weight) W0 (kg)") # Table 3, row 'Beef cattle / Westpool': W0 (kg) = 40.2 +/- 8.2
    lkgrow_max_relative <- log(0.0014)
    label("Maximal growth rate relative to A, kU (1/day)") # Table 3, row 'Beef cattle / Westpool': kU (10^-3 day^-1) = 1.4 +/- 0.1

    # gnls varPower(): residual SD = sigma * |W(t)|^theta (Methods, Fitting; Additional file 1, Pooled model)
    propSd <- 12.3
    label("Residual standard error sigma of the power variance function SD = sigma * bw^theta; kg^(1 - theta) (not stated)") # Table 3, row 'Beef cattle / Westpool': sigma = 12.3
    powExp <- 0.23
    label("Exponent theta of the power variance function (unitless)") # Table 3, row 'Beef cattle / Westpool': theta = 0.23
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
