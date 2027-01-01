Li_2020_voclosporin_4p5mgkg <- function() {
  description <- paste(
    "Two-compartment oral pharmacokinetic model for voclosporin after a single",
    "4.5 mg/kg oral dose (315 mg in a 70 kg reference subject) in healthy",
    "adults (Li 2020, Table 2; same fit evaluated at 75 kg in Table 1). Fitted",
    "in NONMEM 7.2 (ADVAN4 TRANS4) to a digitized mean plasma",
    "concentration-time profile from Mayo et al. (2013); one of 12 independent",
    "dose- and day-specific fits comparing voclosporin and cyclosporine",
    "disposition. Deterministic typical-value model: no between-subject",
    "variability was estimated and residual error magnitude was not reported",
    "(expSd set to 0)."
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
        "in a 70-kg subject); Table 1 reports the identical fit scaled by",
        "75/70 to a 75 kg subject (V2/F 241.5 L, V3/F 271.5 L, Q/F 15.6 L/h,",
        "CL/F 43.05 L/h). Body weight was not estimated as a covariate."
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
    weight_reference = "70 kg (Table 2 footnote a; Table 1 also reports 75 kg scaling)",
    disease_state = "Healthy adults",
    dose_range = "4.5 mg/kg single oral dose (315 mg in a 70 kg subject; 337.5 mg in a 75 kg subject)",
    notes = paste(
      "Digitized mean plasma concentration-time profile from the healthy-subject",
      "single ascending dose study of Mayo et al. (2013; Li 2020 reference 10).",
      "Individual subject counts and demographics were not tabulated in Li 2020."
    )
  )

  ini({
    # Compartmental estimates from Li 2020 Table 2, Voclosporin 4.5 mg/kg column (70 kg reference).
    # Table 1 reports the identical fit scaled to 75 kg (V2/F = 241.5 L, V3/F = 271.5 L, Q/F = 15.6 L/h, CL/F = 43.05 L/h).
    lka <- log(1.09); label("First-order absorption rate constant (1/h)")                     # Table 2, Voclosporin 4.5 mg/kg: KA = 1.09 1/h
    lcl <- log(40.2); label("Apparent oral clearance (L/h)")                                  # Table 2, Voclosporin 4.5 mg/kg: CL/F = 40.2 L/h
    lvc <- log(225); label("Apparent central volume of distribution (L)")                     # Table 2, Voclosporin 4.5 mg/kg: V2/F = 225 L
    lvp <- log(253); label("Apparent peripheral volume of distribution (L)")                  # Table 2, Voclosporin 4.5 mg/kg: V3/F = 253 L
    lq <- log(14.6); label("Apparent inter-compartmental clearance (L/h)")                    # Table 2, Voclosporin 4.5 mg/kg: Q/F = 14.6 L/h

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
