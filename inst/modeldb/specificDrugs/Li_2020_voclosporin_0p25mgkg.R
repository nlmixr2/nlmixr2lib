Li_2020_voclosporin_0p25mgkg <- function() {
  description <- paste(
    "Two-compartment oral pharmacokinetic model for voclosporin after a single",
    "0.25 mg/kg oral dose (17.5 mg in a 70 kg reference subject) in healthy",
    "adults (Li 2020, Table 2). Fitted in NONMEM 7.2 (ADVAN4 TRANS4) to a",
    "digitized mean plasma concentration-time profile from Mayo et al. (2013);",
    "one of 12 independent dose- and day-specific fits comparing voclosporin",
    "and cyclosporine disposition. Deterministic typical-value model: no",
    "between-subject variability was estimated and residual error magnitude",
    "was not reported (expSd set to 0)."
  )
  reference <- paste(
    "Li Y, Palmisano M, Sun D, Zhou S. Pharmacokinetic Disposition Difference",
    "Between Cyclosporine and Voclosporin Drives Their Distinct Efficacy and",
    "Safety Profiles in Clinical Studies. Clin Pharmacol. 2020;12:83-96.",
    "doi:10.2147/CPAA.S255789"
  )
  vignette <- "Li_2020_cyclosporine_voclosporin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Li 2020 Table 2 evaluates the per-kg voclosporin compartmental",
        "parameters at a nominal 70 kg reference adult weight (footnote a:",
        "in a 70-kg subject). Body weight was not estimated as a covariate."
      )
    )
  )

  compartmentData <- list(
    depot = list(analyte = "voclosporin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "voclosporin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "voclosporin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_reference = "70 kg (Table 2 footnote a)",
    disease_state = "Healthy adults",
    dose_range = "0.25 mg/kg single oral dose (17.5 mg in a 70 kg subject)",
    notes = paste(
      "Digitized mean plasma concentration-time profile from the healthy-subject",
      "single ascending dose study of Mayo et al. (2013; Li 2020 reference 10).",
      "Individual subject counts and demographics were not tabulated in Li 2020."
    )
  )

  ini({
    # Compartmental estimates from Li 2020 Table 2, Voclosporin 0.25 mg/kg column (70 kg reference).
    lka <- log(0.91); label("First-order absorption rate constant (1/h)")                     # Table 2, Voclosporin 0.25 mg/kg: KA = 0.91 1/h
    lcl <- log(118.3); label("Apparent oral clearance (L/h)")                                 # Table 2, Voclosporin 0.25 mg/kg: CL/F = 118.3 L/h
    lvc <- log(256); label("Apparent central volume of distribution (L)")                     # Table 2, Voclosporin 0.25 mg/kg: V2/F = 256 L
    lvp <- log(390); label("Apparent peripheral volume of distribution (L)")                  # Table 2, Voclosporin 0.25 mg/kg: V3/F = 390 L
    lq <- log(74.2); label("Apparent inter-compartmental clearance (L/h)")                    # Table 2, Voclosporin 0.25 mg/kg: Q/F = 74.2 L/h

    # Residual error: Methods reports ln-transformed concentration data; magnitude not reported.
    expSd <- fixed(0); label("Residual SD on the log scale; not published (unitless)")        # Methods: concentrations ln-transformed before modeling; magnitude not reported in Li 2020 (mean-profile fit)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L = ug/mL; x1000 yields ng/mL.
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
