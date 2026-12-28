Li_2020_cyclosporine_700mg <- function() {
  description <- paste(
    "Two-compartment oral pharmacokinetic model for cyclosporine after a",
    "single 700 mg oral drinking-solution dose in healthy Caucasian adults",
    "(Li 2020, Table 2). Fitted in NONMEM 7.2 (ADVAN4 TRANS4) to a digitized",
    "mean plasma concentration-time profile from Reymond et al. (1988; older",
    "oral drinking-solution formulation); one of 12 independent dose- and",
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

  compartmentData <- list(
    depot = list(analyte = "cyclosporine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cyclosporine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cyclosporine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    race_ethnicity = c(White = 100),
    disease_state = "Healthy Caucasian adults",
    dose_range = "700 mg single oral dose as drinking solution (older formulation)",
    notes = paste(
      "Digitized mean plasma concentration-time profile from the single-dose",
      "healthy-Caucasian study of Reymond et al. (1988; Li 2020 reference 9,",
      "older drinking-solution formulation with lower oral bioavailability than",
      "later microemulsion formulations). Individual subject counts and",
      "demographics were not tabulated in Li 2020."
    )
  )

  ini({
    # Compartmental estimates from Li 2020 Table 2, Cyclosporine 700 mg column.
    lka <- log(0.58); label("First-order absorption rate constant (1/h)")                     # Table 2, Cyclosporine 700 mg: KA = 0.58 1/h
    lcl <- log(82); label("Apparent oral clearance (L/h)")                                    # Table 2, Cyclosporine 700 mg: CL/F = 82 L/h
    lvc <- log(221); label("Apparent central volume of distribution (L)")                     # Table 2, Cyclosporine 700 mg: V2/F = 221 L
    lvp <- log(428); label("Apparent peripheral volume of distribution (L)")                  # Table 2, Cyclosporine 700 mg: V3/F = 428 L
    lq <- log(38.6); label("Apparent inter-compartmental clearance (L/h)")                    # Table 2, Cyclosporine 700 mg: Q/F = 38.6 L/h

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
