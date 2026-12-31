Li_2020_voclosporin_0p4mgkg_day10 <- function() {
  description <- paste(
    "Two-compartment oral pharmacokinetic model with absorption lag time for",
    "voclosporin on Day 10 of repeated 0.4 mg/kg twice-daily dosing (30 mg",
    "every 12 h in a 75 kg reference subject) in healthy adults (Li 2020,",
    "Table 3). Fitted in NONMEM 7.2 (ADVAN4 TRANS4) to a digitized mean",
    "plasma concentration-time profile; shows a 3-fold larger apparent",
    "peripheral volume (502.5 vs 167.3 L) relative to Day 1",
    "(Li_2020_voclosporin_0p4mgkg_day1). One of 12 independent dose- and",
    "day-specific fits comparing voclosporin and cyclosporine disposition.",
    "Deterministic typical-value model: no between-subject variability was",
    "estimated and residual error magnitude was not reported (expSd set to 0)."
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
        "Li 2020 Table 3 evaluates the per-kg voclosporin compartmental",
        "parameters at a nominal 75 kg reference adult weight (table header:",
        "75-kg Subject). Body weight was not estimated as a covariate."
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
    weight_reference = "75 kg (Table 3 header)",
    disease_state = "Healthy adults",
    dose_range = "0.4 mg/kg oral twice daily for 10 days (30 mg every 12 h in a 75 kg subject)",
    notes = paste(
      "Digitized mean plasma concentration-time profile on Day 10 of 0.4 mg/kg",
      "multiple dosing in healthy subjects (Methods cites Ling et al. 2013,",
      "reference 11, and Groll et al. 2017, reference 12; Table 3 footnote a",
      "prints reference 12, which is a cyclosporine study, so the voclosporin",
      "0.4 mg/kg data originate from reference 11). Individual subject counts",
      "and demographics were not tabulated in Li 2020."
    )
  )

  ini({
    # Compartmental estimates from Li 2020 Table 3, PK from Day 10 column (75 kg reference).
    lka <- log(1.07); label("First-order absorption rate constant (1/h)")                     # Table 3, PK from Day 10: KA = 1.07 1/h
    lcl <- log(65.6); label("Apparent oral clearance (L/h)")                                  # Table 3, PK from Day 10: CL/F = 65.6 L/h
    lvc <- log(124.5); label("Apparent central volume of distribution (L)")                   # Table 3, PK from Day 10: V2/F = 124.5 L
    lvp <- log(502.5); label("Apparent peripheral volume of distribution (L)")                # Table 3, PK from Day 10: V3/F = 502.5 L
    lq <- log(46.6); label("Apparent inter-compartmental clearance (L/h)")                    # Table 3, PK from Day 10: Q/F = 46.6 L/h
    ltlag <- log(0.458); label("Absorption lag time (h)")                                     # Table 3, PK from Day 10: Tlag = 0.458 h

    # Residual error: Methods reports ln-transformed concentration data; magnitude not reported.
    expSd <- fixed(0); label("Residual SD on the log scale; not published (unitless)")        # Methods: concentrations ln-transformed before modeling; magnitude not reported in Li 2020 (mean-profile fit)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    tlag <- exp(ltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L = ug/mL; x1000 yields ng/mL.
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
