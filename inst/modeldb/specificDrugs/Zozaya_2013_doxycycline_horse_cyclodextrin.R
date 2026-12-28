Zozaya_2013_doxycycline_horse_cyclodextrin <- function() {
  description <- paste(
    "Preclinical (horse). One-compartment PK model with first-order absorption",
    "and first-order elimination for doxycycline hyclate given as a single",
    "10 mg/kg peroral dose of a 20% doxycycline-beta-cyclodextrin complex in a",
    "poloxamer 407 paste (Dox-beta, formulated as long-acting) to non-fasted",
    "adult Quarter Horses. Parameterised per kg body weight as",
    "apparent clearance CL/F and apparent volume V/F (bioavailability was not",
    "determined because no intravenous arm was run). Typical values are the",
    "means of individual curve-stripping fits (two-stage), so the model carries",
    "no between-subject variability and no estimated residual error",
    "(Zozaya 2013)",
    sep = " "
  )
  reference <- paste(
    "Zozaya H, Gutierrez L, Bernad MJ, Sumano H.",
    "Pharmacokinetics of a peroral single dose of two long-acting formulations",
    "and an aqueous formulation of doxycycline hyclate in horses.",
    "Acta Vet Scand. 2013;55(1):21. doi:10.1186/1751-0147-55-21.",
    sep = " "
  )
  vignette <- "Zozaya_2013_doxycycline_horse"

  # The paper reports AUC in ug*h/mL after a 10 mg/kg dose, so CL/F = Dose/AUC
  # comes out in L/kg/h and V/F in L/kg. Doses are given in mg/kg and the
  # compartment amounts are carried in mg/kg; depot/vc is then mg/L, which is
  # numerically the ug/mL of the serum assay.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "doxycycline",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "doxycycline",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "horse (Quarter Horse)",
    n_subjects = 10L,
    n_studies = 1L,
    weight_mean = "450 +/- 22.4 kg",
    sex_female_pct = 30,
    disease_state = "Healthy adult horses (physical examination, haematology and serum biochemistry)",
    dose_range = paste(
      "10 mg/kg doxycycline hyclate as a single peroral dose of the 20%",
      "doxycycline-beta-cyclodextrin poloxamer paste (about 30 mL), placed in the",
      "interdental space with a long-tipped syringe",
      sep = " "
    ),
    regions = "Mexico (School of Veterinary Medicine, UNAM, Mexico City)",
    feeding = "Non-fasted; oat hay and feed concentrate, water ad libitum",
    notes = paste(
      "Ten horses (three mares and seven geldings) in a 3-period crossover with",
      "21-day washouts; each received the aqueous solution, the poloxamer paste",
      "and this beta-cyclodextrin paste once. Serum sampled at 0, 0.25, 0.5, 1, 2,",
      "4, 6, 8, 10, 12, 24 and 48 h; doxycycline measured by HPLC-UV (LOQ",
      "0.1 ug/mL) and by Bacillus cereus agar diffusion. Plasma protein binding",
      "80.3 +/- 1.5% in vitro. No horse was medicated with an antimicrobial in the",
      "preceding 30 days. The sibling poloxamer formulation is",
      "Zozaya_2013_doxycycline_horse_poloxamer.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition and absorption. Table 1, column 'Dox-beta'. Each row is the
    # mean of ten individual PK Analyst (MicroMath) one-compartment fits with
    # first-order input and output (Methods: "The best fit for Dox-pol and
    # Dox-beta was obtained by using a one-compartment model with first-order
    # input and first order output"). No volume is printed, so V/F is derived.
    #
    # Rate constants are taken from the half-life rows, which carry two
    # significant figures, rather than from the Kel and Kab rows, which are
    # printed to one decimal place (0.2 and 0.5 1/h). Both agree within that
    # rounding: ln(2)/4.2 = 0.165 -> '0.2', ln(2)/1.4 = 0.495 -> '0.5'.
    # The three derived values together reproduce the other Table 1 rows that
    # a one-compartment oral model determines: Tmax = ln(ka/kel)/(ka - kel) =
    # 3.33 h (Table 1: 3.4 h) and MRT = 1/ka + 1/kel = 8.08 h (Table 1: 8.1 h,
    # and AUMC/AUC = 12.3/1.5 = 8.2 h).
    # ------------------------------------------------------------------------
    lka <- fixed(log(log(2) / 1.4))
    label("Absorption rate constant ka (1/h)")
    # Table 1, row 'T1/2ab (h)', Dox-beta = 1.4 +/- 0.1 h; ka = ln(2)/1.4 = 0.495 1/h
    # (row 'Kab (1/h)' = 0.5 +/- 0.3)

    lcl <- fixed(log(10 / 1.5))
    label("Apparent clearance CL/F (L/kg/h)")
    # Dose / AUC: Methods dose 10 mg/kg; Table 1, row 'AUC (ug*h/mL)', Dox-beta =
    # 1.5 +/- 0.1. CL/F = 10/1.5 = 6.67 L/kg/h. The same AUC gives the printed
    # relative bioavailability 1.5/3.1 = 48%.

    lvc <- fixed(log((10 / 1.5) / (log(2) / 4.2)))
    label("Apparent volume of distribution V/F (L/kg)")
    # CL/F / kel with kel = ln(2)/4.2 = 0.165 1/h from Table 1, row 'T1/2beta (h)',
    # Dox-beta = 4.2 +/- 0.9 h (row 'Kel (1/h)' = 0.2 +/- 0.1). V/F = 40.4 L/kg.

    # ------------------------------------------------------------------------
    # Residual error. The individual curve-stripping fits report no residual
    # variance or weighting scheme, so the proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    # Methods: C(t) = Dose*KAB/(Volume*(KAB - Kel)) * (exp(-Kel*t) - exp(-KAB*t)),
    # the closed form of this first-order input, first-order output system.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/kg over L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
