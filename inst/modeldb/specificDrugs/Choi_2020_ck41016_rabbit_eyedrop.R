Choi_2020_ck41016_rabbit_eyedrop <- function() {
  description <- paste(
    "Preclinical (rabbit, New Zealand White).",
    "Two-compartment first-order-absorption pharmacokinetic model for the",
    "ocular eye-drop route of CK41016, a novel candidate for dry age-related",
    "macular degeneration, after a single 20.98 ug/kg topical eye-drop dose",
    "in male New Zealand White rabbits (Choi 2020). The authors fitted the",
    "group in WinNonlin (two-compartment model without lag time) and",
    "published only the group mean and SE of the estimates (Table 3). The",
    "tabulated clearances and volumes for the eye-drop group are apparent",
    "values (CL/F, CLD/F, V/F, V2/F); the absolute bioavailability F was",
    "58.72%. The dose is given into the depot with bioavailability 1 so that",
    "the apparent parameters reproduce the observed plasma exposure. The",
    "absorption rate was not tabulated and is back-solved by the maintainers",
    "from the reported Tmax. The eye-drop disposition estimates are poorly",
    "identified (large SE) and the apparent V2/F implies a slower terminal",
    "phase than the separately-tabulated mean t1/2; see the vignette. No",
    "between-animal variability or residual-error magnitude was reported, so",
    "none is carried and the proportional residual SD is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Choi J, Kim H, Kim Y, Jang DJ, Maeng HJ, Lee KW, Jo W, Park JW,",
    "Kim MS, Chae Y-J, Hong J-T, Yang H-M.",
    "A Novel Eye Drop Candidate for Age-Related Macular Degeneration",
    "Treatment: Studies on its Pharmacokinetics and Distribution in Rats",
    "and Rabbits.",
    "Molecules. 2020;25(3):663.",
    "doi:10.3390/molecules25030663.",
    sep = " "
  )
  vignette <- "Choi_2020_ck41016"

  units <- list(time = "min", dosing = "ug/kg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "CK41016",
      units = "ug/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "CK41016",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "CK41016",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rabbit (New Zealand White)",
    n_subjects = 5L,
    n_studies = 1L,
    sex_female_pct = 0,
    disease_state = "Healthy normal male New Zealand White rabbits",
    dose_range = paste(
      "CK41016 one 50 uL eye drop instilled into each eye, equivalent to",
      "20.98 ug/kg",
      sep = " "
    ),
    regions = "South Korea",
    notes = paste(
      "Plasma sampled at 5, 10, 20, 30, 45, 60, 120 and 240 min after the",
      "eye drop (Table 6). CK41016 was assayed by UPLC-MS/MS (LLOQ",
      "0.1 ng/mL). PK fitted by compartmental analysis in WinNonlin 8.1.",
      "Absolute eye-drop bioavailability was 58.72%; Tmax was 15.39 min.",
      "The apparent CLD/F (182.78) and V2/F (18.27, SE 9.90) are poorly",
      "identified over the 240-min sampling window.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Apparent disposition. Table 3, eye-drop 20.98 ug/kg column (group mean
    # of individual WinNonlin two-compartment fits). Footnote b: the eye-drop
    # clearances and volumes are apparent (CL/F, CLD/F, V/F, V2/F). The dose
    # is given into the depot with bioavailability 1, so these apparent
    # parameters reproduce the observed plasma concentrations directly. The
    # apparent V2/F (18.27, SE 9.90) implies a terminal half-life (~281 min)
    # longer than the separately-tabulated mean t1/2 (88.45 min, SE 32.13);
    # both are means of individual nonlinear transforms over a 240-min window,
    # and the four disposition means are taken as the primary set. Volumes in
    # L/kg, clearances in mL/min/kg (converted in model()).
    # ------------------------------------------------------------------------
    lcl <- fixed(log(77.26))
    label("Apparent clearance CL/F (mL/min/kg)")
    # Table 3, row 'CL (mL/min/kg)', eye-drop 20.98 ug/kg = 77.26 (SE 13.18)

    lvc <- fixed(log(7.03))
    label("Apparent central volume V/F (L/kg)")
    # Table 3, row 'V (L/kg)', eye-drop 20.98 ug/kg = 7.03 (SE 2.87)

    lq <- fixed(log(182.78))
    label("Apparent intercompartmental clearance CLD/F (mL/min/kg)")
    # Table 3, row 'CLD (mL/min/kg)', eye-drop 20.98 ug/kg = 182.78 (SE 31.18)

    lvp <- fixed(log(18.27))
    label("Apparent peripheral volume V2/F (L/kg)")
    # Table 3, row 'V2 (L/kg)', eye-drop 20.98 ug/kg = 18.27 (SE 9.90)

    # Absorption rate not tabulated; back-solved by the maintainers so that
    # the two-compartment first-order-absorption model reproduces the Table 3
    # Tmax of 15.39 min given the apparent disposition above (ka = 0.11132/min,
    # absorption half-life 6.23 min; ka >> alpha, so no flip-flop ambiguity).
    lka <- fixed(log(0.11132))
    label("Absorption rate ka, back-solved from Tmax (1/min)")

    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    cl <- exp(lcl) / 1000 # mL/min/kg -> L/min/kg
    vc <- exp(lvc) # L/kg
    q <- exp(lq) / 1000 # mL/min/kg -> L/min/kg
    vp <- exp(lvp) # L/kg
    ka <- exp(lka)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
