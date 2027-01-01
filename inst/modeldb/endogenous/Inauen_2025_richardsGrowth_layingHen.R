Inauen_2025_richardsGrowth_layingHen <- function() {
  description <- paste(
    "Veterinary (laying hen). Body-weight growth curve for use as the",
    "growth layer of a physiologically-based toxicokinetic (PBTK) model:",
    "the four-parameter unified Richards growth curve fitted to",
    "pooled breed-mean body weights of laying hen (Inauen 2025, Richpool",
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
    species = "laying hen (Gallus gallus domesticus; 20 commercial layer breeds pooled)",
    n_subjects = NA_integer_,
    n_studies = 20L,
    n_breeds = 20L,
    n_observations = 1978L,
    age_range = "1 to 700 days",
    weight_range = "0.03 to 2.22 kg (breed-mean body weights)",
    sex_female_pct = 100,
    disease_state = "healthy livestock under optimal commercial rearing",
    regions = "commercial layer lines (Azur, Babcock, Bovans, Dekalb, Hisex, Hy-line, ISA, Lohmann, Noirans, Shaver, Warren)",
    notes = "Breed-mean body weights from the producers' optimal rearing performance sheets (Table 1, refs 35-54), deposited in Additional file 2, followed to maturity. White Leghorn (a composite of several publications) was fitted separately and is excluded from the pooled fit."
  )

  paper_specific_parameters <- c("dshape")

  ini({
    # Table 3 reports the pooled-fit point estimates with their standard errors.
    lbwmax <- log(1.99)
    label("Mature (asymptotic adult) body weight A (kg)") # Table 3, row 'Laying hen / Richpool': A (kg) = 1.99 +/- 0.01
    bw0 <- 0.39
    label("Body weight at age 0 (birth or hatch weight) W0 (kg)") # Table 3, row 'Laying hen / Richpool': W0 (kg) = 0.39 +/- 0.02
    lkgrow_max_relative <- log(0.0057)
    label("Maximal growth rate relative to A, kU (1/day)") # Table 3, row 'Laying hen / Richpool': kU (10^-3 day^-1) = 5.7 +/- 0.1
    dshape <- 2.69
    label("Richards shape parameter d (unitless)") # Table 3, row 'Laying hen / Richpool': d = 2.69 +/- 0.14

    # gnls varPower(): residual SD = sigma * |W(t)|^theta (Methods, Fitting; Additional file 1, Pooled model)
    propSd <- 0.27
    label("Residual standard error sigma of the power variance function SD = sigma * bw^theta; kg^(1 - theta) (not stated)") # Table 3, row 'Laying hen / Richpool': sigma = 0.27
    powExp <- -0.63
    label("Exponent theta of the power variance function (unitless)") # Table 3, row 'Laying hen / Richpool': theta = -0.63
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
