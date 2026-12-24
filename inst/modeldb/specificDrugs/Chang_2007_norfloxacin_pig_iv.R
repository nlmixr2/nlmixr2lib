Chang_2007_norfloxacin_pig_iv <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment intravenous pharmacokinetic model for",
    "norfloxacin in pigs given a single 7.2 mg/kg intravenous dose of",
    "norfloxacin-glycine acetate (NFLXGA) (Chang 2007). The paper reports the",
    "intravenous disposition as the biexponential C = A*exp(-alpha*t) +",
    "B*exp(-beta*t); the central volume, clearance, intercompartmental",
    "clearance and peripheral volume carried here are derived from the mean A,",
    "B, alpha and beta of Table 1 and reproduce that equation. Doses are",
    "expressed as mg of NFLXGA per kg body weight (the formulation is 75",
    "percent norfloxacin by mass, and the paper's clearance and dosage",
    "calculations use the NFLXGA dose), concentrations as norfloxacin in serum",
    "(ug/mL), and volumes and clearances per kg body weight. Chang 2007 fitted",
    "each pig individually in WinNonlin and reported only the mean and SD of",
    "the individual estimates, so no between-subject variability or",
    "residual-error model is available; every parameter is fixed and the",
    "residual SD is fixed at zero. The companion oral model is",
    "modellib('Chang_2007_norfloxacin_pig_oral')."
  )
  reference <- paste(
    "Chang ZQ, Oh BC, Kim JC, Jeong KS, Lee MH, Yun HI, Hwang MH, Park SC (2007).",
    "Clinical pharmacokinetics of norfloxacin-glycine acetate after",
    "intravenous and oral administration in pigs. J Vet Sci 8(4):353-356.",
    "doi:10.4142/jvs.2007.8.4.353"
  )
  vignette <- "Chang_2007_norfloxacin"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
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
    dose_range = "norfloxacin-glycine acetate 7.2 mg/kg as a single intravenous injection over 40 s",
    regions = "Korea",
    notes = paste(
      "Chang 2007 Materials and Methods: six male pigs weighing 60 +/- 5 kg,",
      "housed indoors at the Chungnam National University Farm on a drug-free",
      "diet; breed and age not reported. Two-period crossover with a 21-day",
      "washout, so every pig contributes both an intravenous and an oral",
      "profile; the same six pigs support the companion model",
      "Chang_2007_norfloxacin_pig_oral. Serum was sampled predose and at 0.25,",
      "0.5, 1, 2, 4, 6, 8, 12 and 24 h and assayed by HPLC-UV (LOQ 0.05 ug/mL).",
      "The NFLXGA formulation is norfloxacin 0.75, acetic acid 0.15 and glycine",
      "0.1 parts by mass. No race/ethnicity data apply."
    )
  )

  ini({
    # Chang 2007 Table 1, intravenous column, gives the mean of the six
    # individual biexponential fits C = A*exp(-alpha*t) + B*exp(-beta*t):
    # A = 7.85 ug/mL, B = 0.58 ug/mL, alpha = 1.96 /h, beta = 0.12 /h, for a
    # dose D = 7.2 mg/kg. The standard bolus identities give
    #   vc  = D/(A + B)                       = 0.85409 L/kg
    #   k21 = (A*beta + B*alpha)/(A + B)      = 0.24660 /h
    #   kel = alpha*beta/k21                  = 0.95379 /h
    #   k12 = alpha + beta - k21 - kel        = 0.87962 /h
    # so cl = kel*vc, q = k12*vc and vp = q/k21. Table 1 also prints the means
    # of the individual secondary parameters (k12 0.93, k21 0.26 /h, CLB 0.8
    # L/kg/h, VdSS 4.66 L/kg); the mean of a ratio is not the ratio of the
    # means, so those agree only approximately (cl 0.815 vs 0.8, k12 0.880 vs
    # 0.93, k21 0.247 vs 0.26, Vss 3.90 vs 4.66) and are compared in the
    # vignette.
    lvc <- fixed(log(0.85409)); label("Central volume of distribution (L/kg)")  # D/(A+B); Table 1 IV A = 7.85, B = 0.58 ug/mL
    lcl <- fixed(log(0.81462)); label("Clearance (L/h/kg)")  # kel*vc from Table 1 IV A, B, alpha = 1.96, beta = 0.12; cf. CLB 0.8
    lq <- fixed(log(0.75127)); label("Intercompartmental clearance (L/h/kg)")  # k12*vc from Table 1 IV A, B, alpha, beta
    lvp <- fixed(log(3.04658)); label("Peripheral volume of distribution (L/kg)")  # q/k21 from Table 1 IV A, B, alpha, beta

    addSd <- fixed(0); label("Additive residual SD on norfloxacin serum concentration; not reported (ug/mL)")  # Chang 2007 reports no residual-error model
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    Cc ~ add(addSd)
  })
}
