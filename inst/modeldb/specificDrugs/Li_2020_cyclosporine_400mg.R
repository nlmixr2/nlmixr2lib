Li_2020_cyclosporine_400mg <- function() {
  description <- paste(
    "Two-compartment oral pharmacokinetic model with absorption lag time for",
    "cyclosporine after a single 400 mg oral dose in healthy adults (Li 2020,",
    "Tables 1 and 2). Fitted in NONMEM 7.2 (ADVAN4 TRANS4) to a digitized",
    "mean plasma concentration-time profile from Bifano et al. (2015); one of",
    "12 independent dose- and day-specific fits comparing voclosporin and",
    "cyclosporine disposition. Deterministic typical-value model: no",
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

  compartmentData <- list(
    depot = list(analyte = "cyclosporine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cyclosporine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cyclosporine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Healthy adults",
    dose_range = "400 mg single oral dose (microemulsion / newer formulation control arm)",
    notes = paste(
      "Digitized mean plasma concentration-time profile from the control arm",
      "of the healthy-adult drug-drug interaction study by Bifano et al. (2015;",
      "Li 2020 reference 13). Individual subject counts and demographics were",
      "not tabulated in Li 2020."
    )
  )

  ini({
    # Compartmental estimates from Li 2020 Table 1 and Table 2, Cyclosporine 400 mg column.
    lka <- log(1.53); label("First-order absorption rate constant (1/h)")                     # Tables 1 and 2, Cyclosporine 400 mg: KA = 1.53 1/h
    lcl <- log(48.5); label("Apparent oral clearance (L/h)")                                  # Tables 1 and 2, Cyclosporine 400 mg: CL/F = 48.5 L/h
    lvc <- log(236); label("Apparent central volume of distribution (L)")                     # Tables 1 and 2, Cyclosporine 400 mg: V2/F = 236 L
    lvp <- log(397); label("Apparent peripheral volume of distribution (L)")                  # Tables 1 and 2, Cyclosporine 400 mg: V3/F = 397 L
    lq <- log(20.7); label("Apparent inter-compartmental clearance (L/h)")                    # Tables 1 and 2, Cyclosporine 400 mg: Q/F = 20.7 L/h
    ltlag <- log(0.40); label("Absorption lag time (h)")                                      # Table 1, Cyclosporine 400 mg: Tlag = 0.40 h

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
