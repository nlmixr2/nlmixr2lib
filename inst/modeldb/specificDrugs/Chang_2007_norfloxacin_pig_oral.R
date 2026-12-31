Chang_2007_norfloxacin_pig_oral <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment first-order-absorption pharmacokinetic",
    "model for norfloxacin in pigs given a single 7.2 mg/kg oral dose of",
    "norfloxacin-glycine acetate (NFLXGA) (Chang 2007). The paper fitted the",
    "oral profiles separately from the intravenous ones with",
    "C = A*exp(-alpha*t) + B*exp(-beta*t) - C*exp(-ka*t); the absorption rate",
    "constant carried here is back-calculated from the mean absorption",
    "half-life, the distribution rate constants are the mean k12 and k21 of",
    "the oral fits, the elimination rate constant follows from the mean alpha,",
    "beta and k21, and the apparent clearance from the dose and the mean oral",
    "AUC. Because only the oral route is fitted, clearances and volumes are",
    "apparent (divided by the bioavailability, mean 31.1 percent). Doses are",
    "expressed as mg of NFLXGA per kg body weight, concentrations as",
    "norfloxacin in serum (ug/mL). Chang 2007 fitted each pig individually in",
    "WinNonlin and reported only the mean and SD of the individual estimates,",
    "so no between-subject variability or residual-error model is available;",
    "every parameter is fixed and the residual SD is fixed at zero. The",
    "companion intravenous model is modellib('Chang_2007_norfloxacin_pig_iv')."
  )
  reference <- paste(
    "Chang ZQ, Oh BC, Kim JC, Jeong KS, Lee MH, Yun HI, Hwang MH, Park SC (2007).",
    "Clinical pharmacokinetics of norfloxacin-glycine acetate after",
    "intravenous and oral administration in pigs. J Vet Sci 8(4):353-356.",
    "doi:10.4142/jvs.2007.8.4.353"
  )
  vignette <- "Chang_2007_norfloxacin"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "norfloxacin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "norfloxacin", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "norfloxacin", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "pig",
    n_subjects = 6,
    n_studies = 1,
    weight_range = "60 +/- 5 kg (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = "healthy pigs",
    dose_range = "norfloxacin-glycine acetate 7.2 mg/kg as a single oral dose",
    regions = "Korea",
    notes = paste(
      "Chang 2007 Materials and Methods: six male pigs weighing 60 +/- 5 kg,",
      "housed indoors at the Chungnam National University Farm on a drug-free",
      "diet with feed and water ad libitum; breed, age and the oral vehicle",
      "are not reported. Two-period crossover with a 21-day washout, so every",
      "pig contributes both an intravenous and an oral profile; the same six",
      "pigs support the companion model Chang_2007_norfloxacin_pig_iv. Serum",
      "was sampled predose and at 0.25, 0.5, 1, 2, 4, 6, 8, 12 and 24 h and",
      "assayed by HPLC-UV (LOQ 0.05 ug/mL). The NFLXGA formulation is",
      "norfloxacin 0.75, acetic acid 0.15 and glycine 0.1 parts by mass. No",
      "race/ethnicity data apply."
    )
  )

  ini({
    # Chang 2007 Table 1, oral column, mean of the six individual fits:
    # t1/2ka = 0.78 h, alpha = 0.99 /h, beta = 0.09 /h, k12 = 0.47 /h,
    # k21 = 0.30 /h, AUC = 3.47 ug*h/mL for D = 7.2 mg/kg. The printed mean A
    # (41.2) and B (0.24) cannot be used: the absorption intercept C is not
    # reported, and with C = A + B the mean A, alpha and ka give a negative
    # concentration at the mean Tmax because the mean alpha and ka are nearly
    # equal. The rate constants are therefore taken as
    #   ka  = ln(2)/0.78              = 0.88865 /h
    #   kel = alpha*beta/k21          = 0.29700 /h
    # with CL/F = D/AUC = 2.07493 L/h/kg, V/F = (CL/F)/kel, Q/F = k12*V/F and
    # Vp/F = (Q/F)/k21. These reproduce the observations Chang 2007 tabulates
    # independently: model Cmax 0.426 ug/mL at 1.35 h against the reported
    # 0.43 +/- 0.06 ug/mL at 1.36 +/- 0.39 h, and 0.186 ug/mL at 15 min against
    # the 0.18 +/- 0.08 ug/mL of the Results text.
    lka <- fixed(log(0.88865)); label("First-order absorption rate constant (1/h)")  # ln(2)/0.78 h; Table 1 oral t1/2ka
    lcl <- fixed(log(2.07493)); label("Apparent clearance CL/F (L/h/kg)")  # 7.2 mg/kg / 3.47 ug*h/mL; Table 1 oral AUC
    lvc <- fixed(log(6.98629)); label("Apparent central volume of distribution V/F (L/kg)")  # (CL/F)/kel, kel = 0.99*0.09/0.30; Table 1 oral alpha, beta, k21
    lq <- fixed(log(3.28356)); label("Apparent intercompartmental clearance Q/F (L/h/kg)")  # k12*V/F; Table 1 oral k12 = 0.47
    lvp <- fixed(log(10.94519)); label("Apparent peripheral volume of distribution Vp/F (L/kg)")  # (Q/F)/k21; Table 1 oral k21 = 0.30

    addSd <- fixed(0); label("Additive residual SD on norfloxacin serum concentration; not reported (ug/mL)")  # Chang 2007 reports no residual-error model
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    Cc ~ add(addSd)
  })
}
