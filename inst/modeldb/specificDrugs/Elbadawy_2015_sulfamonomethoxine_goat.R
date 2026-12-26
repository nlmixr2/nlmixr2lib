Elbadawy_2015_sulfamonomethoxine_goat <- function() {
  description <- paste(
    "Preclinical (goat).",
    "One-compartment pharmacokinetic model with first-order oral absorption",
    "for sulfamonomethoxine in male Shiba goats given 10 mg/kg intravenously",
    "and orally in a crossover (Elbadawy 2015). The authors fitted the",
    "intravenous and oral profiles of each of the five goats simultaneously",
    "by nonlinear least squares and published only the mean and SD of the",
    "individual estimates (Table 2). The packaged typical values are the",
    "Table 2 means of ka, kel, F and the non-compartmental clearance, with",
    "the volume taken as CL / kel. Volumes and clearances are per kg body",
    "weight, so the dose is given in mg/kg and central/vc is ug/mL.",
    "Absorption is about ten times slower than elimination (flip-flop",
    "kinetics after oral dosing). No between-animal variability or",
    "residual-error magnitude was estimated by the two-stage analysis, so",
    "none is carried and the proportional residual SD is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Elbadawy M, Sakiyama T, Abohatab R, Sasaki K, Shimoda M.",
    "Oral pharmacokinetics of the acidic drugs, diclofenac and",
    "sulfamonomethoxine in male Shiba goats.",
    "J Vet Med Sci. 2015;77(1):21-26.",
    "doi:10.1292/jvms.14-0261.",
    sep = " "
  )
  vignette <- "Elbadawy_2015_diclofenac_sulfamonomethoxine_goat"

  # Table 2 gives clearance in l/hr/kg, so the dose is carried per kg in mg/kg;
  # central/vc is then mg/L = ug/mL, the unit of the HPLC-UV assay and of
  # Figure 2.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "sulfamonomethoxine",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sulfamonomethoxine",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "goat (Shiba), male",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "2-3 years",
    weight_range = "25-43 kg",
    sex_female_pct = 0,
    disease_state = "Clinically healthy",
    dose_range = paste(
      "Sulfamonomethoxine sodium 10 mg/kg single dose, intravenously into the",
      "left jugular vein and orally (solution given with 3 hay cubes),",
      "crossover with at least a 3-week washout",
      sep = " "
    ),
    regions = "Japan (Tokyo University of Agriculture and Technology)",
    notes = paste(
      "Goats were fed hay cubes 600 g/head twice a day. Plasma was sampled",
      "before dosing and at 0.5, 1, 2, 3, 4, 6, 9, 12 and 24 h after each",
      "dose and assayed by HPLC-UV. The study started 3 weeks after the",
      "diclofenac study in the same five goats",
      "(Elbadawy_2015_diclofenac_goat).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 2, 'Pharmacokinetic parameters of SMM in male Shiba goats
    # determined after single intravenous and oral administration of 10 mg/kg
    # body weight'. Every row is the mean of five individual fits, not a
    # population estimate. The fitted model (Eqs. 3 and 4) is parameterised
    # in V, kel, ka and F; V is not printed. The volume is taken as the mean
    # clearance over the mean kel, 0.212 / 0.703 = 0.301565 l/kg, which keeps
    # both printed rate parameters; the non-compartmental Vdss (0.321 l/kg)
    # is 6% larger and is compared in the vignette.
    # ------------------------------------------------------------------------
    lka <- fixed(log(0.0737))
    label("Absorption rate constant ka (1/h)")
    # Table 2, row 'ka (hr-1)' = 0.0737 (SD 0.0296)

    lcl <- fixed(log(0.212))
    label("Total body clearance CL (L/h/kg)")
    # Table 2, row 'CL (l/hr/kg)' = 0.212 (SD 0.067)

    lvc <- fixed(log(0.301565))
    label("Volume of distribution V (L/kg)")
    # Derived: Table 2 CL 0.212 / row 'kel (hr-1)' 0.703 = 0.301565

    lfdepot <- fixed(log(0.793))
    label("Oral bioavailability F, compartmental (fraction)")
    # Table 2, row 'F (%)' = 79.3 (SD 16.5); compartmental estimate (Eq. 4)

    # ------------------------------------------------------------------------
    # Residual error. The individual least-squares fits report no weighting
    # scheme and no residual variance, so the proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot)

    kel <- cl / vc

    # Eqs. 3 and 4: one-compartment model, intravenous bolus into central and
    # first-order absorption with bioavailability F after oral dosing.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- fdepot

    # mg/kg over L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
