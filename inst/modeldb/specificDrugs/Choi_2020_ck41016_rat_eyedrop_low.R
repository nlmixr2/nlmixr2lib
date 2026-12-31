Choi_2020_ck41016_rat_eyedrop_low <- function() {
  description <- paste(
    "Preclinical (rat, Sprague-Dawley).",
    "Two-compartment first-order-absorption pharmacokinetic model for the",
    "ocular eye-drop route of CK41016, a novel candidate for dry age-related",
    "macular degeneration, after a single 37.14 ug/kg topical eye-drop dose",
    "in male Sprague-Dawley rats (Choi 2020). The authors fitted each group",
    "separately in WinNonlin (two-compartment model without lag time) and",
    "published only the group mean and SE of the estimates (Table 2). The",
    "tabulated clearances and volumes for the eye-drop groups are apparent",
    "values (CL/F, CLD/F, V/F, V2/F); the absolute bioavailability F was",
    "31.53%. The dose is given into the depot with bioavailability 1 so that",
    "the apparent parameters reproduce the observed plasma exposure. The",
    "absorption rate was not tabulated and is back-solved by the maintainers",
    "from the reported Tmax. No between-animal variability or residual-error",
    "magnitude was reported, so none is carried and the proportional residual",
    "SD is fixed at zero.",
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
    species = "rat (Sprague-Dawley)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "8-12 weeks",
    weight_range = "250-270 g",
    sex_female_pct = 0,
    disease_state = "Healthy normal male Sprague-Dawley rats",
    dose_range = paste(
      "CK41016 one 15 uL eye drop instilled into both eyes, equivalent to",
      "37.14 ug/kg",
      sep = " "
    ),
    regions = "South Korea",
    notes = paste(
      "Plasma sampled at 2, 5, 15, 30, 60, 120, 240 and 360 min after the",
      "eye drop (Table 5). CK41016 was assayed by UPLC-MS/MS (LLOQ",
      "0.1 ng/mL). PK fitted by compartmental analysis in WinNonlin 8.1.",
      "Absolute eye-drop bioavailability was 31.53% for this group; Tmax was",
      "4.30 min, indicating rapid ocular absorption into the systemic",
      "circulation.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Apparent disposition. Table 2, eye-drop 37.14 ug/kg column (group mean
    # of individual WinNonlin two-compartment fits). Footnote a: the eye-drop
    # clearances and volumes are apparent (CL/F, CLD/F, V/F, V2/F). The dose
    # is given into the depot with bioavailability 1, so these apparent
    # parameters reproduce the observed plasma concentrations directly.
    # Volumes in L/kg, clearances in mL/min/kg (converted in model()).
    # ------------------------------------------------------------------------
    lcl <- fixed(log(88.69))
    label("Apparent clearance CL/F (mL/min/kg)")
    # Table 2, row 'CL (mL/min/kg)', eye-drop 37.14 ug/kg = 88.69 (SE 3.36)

    lvc <- fixed(log(1.92))
    label("Apparent central volume V/F (L/kg)")
    # Table 2, row 'V (L/kg)', eye-drop 37.14 ug/kg = 1.92 (SE 0.22)

    lq <- fixed(log(57.60))
    label("Apparent intercompartmental clearance CLD/F (mL/min/kg)")
    # Table 2, row 'CLD (mL/min/kg)', eye-drop 37.14 ug/kg = 57.60 (SE 6.56)

    lvp <- fixed(log(7.20))
    label("Apparent peripheral volume V2/F (L/kg)")
    # Table 2, row 'V2 (L/kg)', eye-drop 37.14 ug/kg = 7.20 (SE 1.28)

    # Absorption rate not tabulated; back-solved by the maintainers so that
    # the two-compartment first-order-absorption model reproduces the Table 2
    # Tmax of 4.30 min given the apparent disposition above (ka = 0.52823/min,
    # absorption half-life 1.31 min; ka >> alpha, so no flip-flop ambiguity).
    lka <- fixed(log(0.52823))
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

    # Two-compartment model with first-order absorption from the ocular depot,
    # no lag time (Results 2.3; WinNonlin two-compartment fit). Bioavailability
    # is folded into the apparent CL/F, V/F, so the full dose enters the depot.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ug/kg over L/kg gives ug/L = ng/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
