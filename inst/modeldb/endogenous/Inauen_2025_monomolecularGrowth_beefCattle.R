Inauen_2025_monomolecularGrowth_beefCattle <- function() {
  description <- paste(
    "Veterinary (beef cattle). Body-weight growth curve for use as the",
    "growth layer of a physiologically-based toxicokinetic (PBTK) model:",
    "the three-parameter Monomolecular (Richards with d = 0) growth curve fitted to",
    "pooled breed-mean body weights of beef cattle (Inauen 2025, Monopool",
    "fit), describing a general breed-agnostic individual of the species.",
    "Closed form W(t) = A + (W0 - A) * exp(-kU * t), where the curve has no inflection point and its largest growth rate is at t = 0.",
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
    lbwmax <- log(1472.7)
    label("Mature (asymptotic adult) body weight A (kg)") # Table 3, row 'Beef cattle / Monopool': A (kg) = 1472.7 +/- 341.0
    bw0 <- 46.6
    label("Body weight at age 0 (birth or hatch weight) W0 (kg)") # Table 3, row 'Beef cattle / Monopool': W0 (kg) = 46.6 +/- 10.2
    lkgrow_max_relative <- log(0.0007)
    label("Maximal growth rate relative to A, kU (1/day)") # Table 3, row 'Beef cattle / Monopool': kU (10^-3 day^-1) = 0.7 +/- 0.2

    # gnls varPower(): residual SD = sigma * |W(t)|^theta (Methods, Fitting; Additional file 1, Pooled model)
    propSd <- 11.8
    label("Residual standard error sigma of the power variance function SD = sigma * bw^theta; kg^(1 - theta) (not stated)") # Table 3, row 'Beef cattle / Monopool': sigma = 11.8
    powExp <- 0.26
    label("Exponent theta of the power variance function (unitless)") # Table 3, row 'Beef cattle / Monopool': theta = 0.26
  })
  model({
    # rxode2 time is age in days since birth or hatch
    age <- time

    bwmax <- exp(lbwmax)
    kgrow_max_relative <- exp(lkgrow_max_relative)

    # Table 2, Monomolecular curve, weight W(t)
    bw <- bwmax + (bw0 - bwmax) * exp(-kgrow_max_relative * age)

    bw ~ pow(propSd, powExp)
  })
}
