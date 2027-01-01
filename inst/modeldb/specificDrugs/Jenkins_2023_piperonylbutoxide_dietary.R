Jenkins_2023_piperonylbutoxide_dietary <- function() {
  description <- paste(
    "Preclinical (mouse). One-compartment population PK model for piperonyl",
    "butoxide (PBO) delivered by diet (0.09% PBO chow) to non-pregnant female",
    "C57BL/6J mice (Jenkins 2023; combined chow-and-gavage fit, dietary",
    "arm). Clearance and central volume are fixed at the gavage-fit estimates",
    "(CL/F 83.3 mL/h, V/F 791 mL); the relative bioavailability of PBO in",
    "chow, 0.409 of the olive-oil gavage dose, is estimated and carries all",
    "the inter-individual variability. Dietary PBO is modelled as a",
    "continuous zero-order input (the daily ingested amount spread over 24 h,",
    "the dosing assumption the authors selected). The dose enters the central",
    "(serum) compartment directly, so CL and V are apparent values.",
    sep = " "
  )
  reference <- paste(
    "Jenkins AE, Scarlett CO, Beames TG, Rivera-Gonzalez KS, Sun MR,",
    "Martin AA, Hutson PR, Lipinski RJ.",
    "Pharmacokinetic analysis of acute and dietary exposure to piperonyl",
    "butoxide in the mouse.",
    "Toxicol Rep. 2023;11:263-270.",
    "doi:10.1016/j.toxrep.2023.09.017",
    sep = " "
  )
  vignette <- "Jenkins_2023_piperonylbutoxide"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Jenkins 2023 Sample processing: PBO assayed in serum by HPLC-MS/MS
  # (calibrators 0.3-1000 ng/mL).
  compartmentData <- list(
    central = list(analyte = "piperonyl butoxide", units = "mg", specimen = "serum", verified = TRUE)
  )

  # No covariate was retained; dietary dose is derived from measured chow
  # consumption outside the model.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "g",
      type = "continuous",
      notes = paste(
        "Screened but not retained in the PK model (Jenkins 2023",
        "Pharmacokinetic model section). Chow consumption (measured by",
        "weighing pellets) rather than body weight sets the delivered PBO",
        "amount in the dietary arm."
      )
    )
  )

  population <- list(
    species = "mouse (C57BL/6J, female, non-pregnant)",
    n_subjects = 48L,
    n_studies = 1L,
    age_range = "8-14 weeks",
    disease_state = "healthy non-pregnant female mice",
    dose_range = "0.09% PBO chow fed ad libitum for 8 days, then control diet",
    regions = "United States (University of Wisconsin-Madison)",
    notes = paste(
      "Jenkins 2023 Table 2 (Chow and Gavage Doses column). The combined fit",
      "added the 48 dietary-exposure mice to the gavage animals and fixed CL",
      "and V at the gavage estimates while estimating the chow bioavailability",
      "Fchow. Daily PBO intake was computed from measured chow consumption and",
      "modelled as consumed continuously over 24 h (the authors' dosing",
      "assumption #1, which gave the best convergence). Fit in NONMEM 7.5",
      "(FOCE with interaction)."
    )
  )

  ini({
    # CL and V fixed at the gavage-fit estimates (Table 2: 'CL 83.3 FIXED',
    # 'V 791 FIXED' in the Chow and Gavage Doses column). Apparent values
    # (CL/F, V/F); dose enters central directly.
    lcl <- fixed(log(83.3))
    label("Apparent oral clearance CL/F; from the gavage fit (mL/h)") # Table 2 'CL 83.3 FIXED'
    lvc <- fixed(log(791))
    label("Apparent central volume V/F; from the gavage fit (mL)") # Table 2 'V 791 FIXED'

    lfcentral <- log(0.409)
    label("Bioavailability of dietary (chow) PBO relative to the gavage dose (fraction)") # Table 2 'Fchow 0.409'

    # All IIV sits on bioavailability in the combined fit (CL and V fixed).
    # Exponential IIV; omega^2 = log(1 + CV^2).
    etalfcentral ~ 0.72314 # Table 2 'IIV Fchow' 103% CV; log(1 + 1.03^2) = 0.72314

    # Residual error was additive on the log scale (Jenkins 2023 Base model
    # development); Table 2 heads the row 'Proportional Residual Error'.
    expSd <- 0.826
    label("Residual SD on the log scale (unitless)") # Table 2 'Proportional Residual Error' 82.6% (chow and gavage)
  })
  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    fcentral <- exp(lfcentral + etalfcentral)

    kel <- cl / vc

    d/dt(central) <- -kel * central
    f(central) <- fcentral

    # Amount in mg, volume in mL -> mg/mL; x1e6 gives ng/mL (assay units).
    Cc <- 1e6 * central / vc
    Cc ~ lnorm(expSd)
  })
}
