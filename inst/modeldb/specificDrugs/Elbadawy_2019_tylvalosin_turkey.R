Elbadawy_2019_tylvalosin_turkey <- function() {
  description <- paste(
    "Preclinical (broiler turkey).",
    "Two-compartment pharmacokinetic model with first-order oral absorption",
    "for tylvalosin in healthy broiler turkeys (Meleagris gallopavo) given a",
    "single 25 mg/kg dose intravenously and by crop gavage in a crossover",
    "(Elbadawy 2019). The authors fitted the intravenous and oral profiles of",
    "each of the eight turkeys simultaneously in MULTI (Equations 2 and 3,",
    "parameterised in V, k21, alpha, beta, ka and F) and published only the",
    "means of the individual estimates (Table 1). The packaged typical values",
    "are the central volume V = dose / CP0, the Table 1 total clearance,",
    "alpha and beta, from which k21, Q and the peripheral volume follow in",
    "closed form, plus the Table 1 ka and F. Volumes and clearances are per",
    "kg body weight, so the dose is given in mg/kg and central/vc is ug/mL.",
    "No between-animal variability or residual-error magnitude was",
    "estimated by the two-stage analysis, so none is carried and the",
    "proportional residual SD is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Elbadawy M, Aboubakr M, Abugomaa A.",
    "Pharmacokinetics of Tylvalosin in Broiler Turkeys (Meleagris",
    "Gallopavo) After Single Intravenous and Oral Administration.",
    "Front Vet Sci. 2019;6:355.",
    "doi:10.3389/fvets.2019.00355.",
    sep = " "
  )
  vignette <- "Elbadawy_2019_tylvalosin_turkey"

  # Table 1 gives volumes in L/kg and clearance in L/h/kg, so the dose is
  # carried per kg (25 mg/kg). mg/kg over L/kg is mg/L = ug/mL, the unit of
  # the HPLC assay and of Figure 1.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "tylvalosin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    central = list(
      analyte = "tylvalosin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "tylvalosin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "broiler turkey (Meleagris gallopavo), black breed",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "11 weeks",
    weight_range = "5.2-6.5 kg",
    sex_female_pct = 50,
    disease_state = "Clinically healthy broiler turkeys",
    dose_range = paste(
      "Tylvalosin (as tartrate, Aivlosin 62.5% water-soluble granules)",
      "25 mg/kg single dose intravenously into the right brachial vein and",
      "orally by intra-crop gavage, two-period crossover with a 3-week washout",
      sep = " "
    ),
    regions = "Egypt (Benha University)",
    notes = paste(
      "Plasma was sampled before and at 0.083, 0.167, 0.25, 0.5, 1, 2, 4, 6,",
      "8, 12 and 24 h after each dose and assayed by HPLC-UV (LOQ",
      "0.1 ug/mL, LOD 0.039 ug/mL). In vitro plasma protein binding by",
      "ultrafiltration was 13% (Results).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 1, 'Mean (+/-SD, n = 8) plasma pharmacokinetic
    # variables of tylvalosin in broiler turkeys'. Each row is the arithmetic
    # mean of eight individual MULTI fits (or of individual non-compartmental
    # values), not a population estimate. MULTI fitted V, k21, alpha and beta
    # (Equations 2 and 3); Table 1 prints V only as CP0 = dose / V and does not
    # print k21. The packaged set takes V = 25 / CP0, the Table 1 clearance,
    # alpha and beta, and derives the rest from the two-compartment identities
    #   k10 = CL / V, k21 = alpha * beta / k10, k12 = alpha + beta - k10 - k21:
    #   k10 = 0.19474, k21 = 1.1715, k12 = 0.62572 1/h.
    # These reproduce the Table 1 alpha, beta, CP0 and Clt exactly, the IV AUC
    # within 3% (21.4 vs 22.1 ug*h/mL) and put Vdss 11% above the Table 1
    # 8.30 L/kg (9.22 L/kg); see the vignette for the alternative anchors.
    # ------------------------------------------------------------------------
    lvc <- fixed(log(6.0082))
    label("Central volume of distribution V (L/kg)")
    # Derived: dose 25 mg/kg / Table 1 row 'CP0 (ug/mL)' IV = 4.161 -> 6.0082 L/kg

    lcl <- fixed(log(1.17))
    label("Total body clearance Clt (L/h/kg)")
    # Table 1, row 'Clt (L/h/kg)' IV = 1.17 (SD 0.232)

    lvp <- fixed(log(3.2090))
    label("Peripheral volume of distribution (L/kg)")
    # Derived: Q / k21 = 3.7594 / 1.1715 from Table 1 'alpha' 1.87, 'beta' 0.122, 'Clt' 1.17 and V

    lq <- fixed(log(3.7594))
    label("Intercompartmental clearance (L/h/kg)")
    # Derived: k12 x V = 0.62572 x 6.0082 from Table 1 'alpha' 1.87, 'beta' 0.122, 'Clt' 1.17 and V

    # ------------------------------------------------------------------------
    # Oral absorption. Equation 3 (two-compartment disposition with first-order
    # absorption and bioavailability F) was fitted to the oral profile together
    # with Equation 2 to the intravenous profile of the same turkey.
    # ------------------------------------------------------------------------
    lka <- fixed(log(0.745))
    label("First-order absorption rate constant ka (1/h)")
    # Table 1, row 'ka (h-1)' PO = 0.745 (SD 0.146)

    lfdepot <- fixed(log(0.533))
    label("Oral bioavailability F (fraction)")
    # Table 1, row 'F (%)' PO = 53.3 (SD 10.8)

    # ------------------------------------------------------------------------
    # Residual error. The MULTI weighting scheme and residual variance are not
    # reported, so the proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    vp <- exp(lvp)
    q <- exp(lq)
    ka <- exp(lka)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Equations 2 (IV bolus into central) and 3 (first-order oral absorption)
    # of the Methods share one two-compartment disposition.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # mg/kg over L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
