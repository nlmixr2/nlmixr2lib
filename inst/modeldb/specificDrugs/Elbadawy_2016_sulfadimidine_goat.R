Elbadawy_2016_sulfadimidine_goat <- function() {
  description <- paste(
    "Preclinical (Shiba goat).",
    "One-compartment pharmacokinetic model with first-order oral absorption",
    "for sulfadimidine (sulfamethazine) in male Shiba goats given 10 mg/kg",
    "intravenously and",
    "orally by nasogastric catheter in a crossover (Elbadawy 2016). The",
    "authors fitted the intravenous and oral profiles of each goat",
    "simultaneously by nonlinear least squares (MULTI) and published only",
    "the mean and SD of the five individual estimates (Table 1). The",
    "packaged typical values are the Table 1 means of ka, kel and the",
    "compartmental bioavailability F; the volume, which Table 1 does not",
    "print as a compartmental estimate, is the Table 1 Vdss (identical to V",
    "in a one-compartment model). Volume is per kg body weight, so the dose",
    "is given in mg/kg and central/vc is ug/mL. No between-animal",
    "variability or residual-error magnitude was estimated, so none is",
    "carried and the proportional residual SD is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Elbadawy M, Ishihara Y, Aboubakr M, Sasaki K, Shimoda M.",
    "Oral absorption profiles of sulfonamides in Shiba goats: a comparison",
    "among sulfadimidine, sulfadiazine and sulfanilamide.",
    "J Vet Med Sci. 2016;78(6):1025-1029.",
    "doi:10.1292/jvms.15-0601.",
    sep = " "
  )
  vignette <- "Elbadawy_2016_sulfonamides_goat"
  # Eq. 1 is an intravenous bolus into central; Eq. 2 an oral dose into depot.
  dosing <- c("depot", "central")

  # Table 1 gives Vdss in l/kg and the doses are 10 mg/kg, so the dose is
  # carried per kg in mg/kg; mg/kg over l/kg is mg/l = ug/ml, the unit of
  # Table 1 Cmax and Figure 1.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "sulfadimidine",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sulfadimidine",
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
    weight_range = "25-60 kg",
    sex_female_pct = 0,
    disease_state = "Clinically healthy",
    dose_range = paste(
      "Sulfadimidine (100 mg/ml in water with a few drops of 1 N NaOH) 10 mg/kg as a",
      "single intravenous injection into the left jugular vein and as a",
      "single oral dose by nasogastric catheter (flushed with 60 ml tap",
      "water), crossover with at least a 3-week washout",
      sep = " "
    ),
    regions = "Japan (Tokyo University of Agriculture and Technology)",
    notes = paste(
      "Goats fed hay cubes 0.8 kg/head twice daily. Plasma sampled before",
      "dosing and at 1, 2, 4, 6, 9, 12 and 24 h after the intravenous dose",
      "and at 1, 2, 4, 6, 9, 12, 24, 32 and 48 h after the oral dose; assay",
      "HPLC-UV. Rumen juice pH 6.5; sulfadimidine pKa 7.5 (90% unionized in",
      "the rumen, Table 2). The same goats received sulfadiazine and",
      "sulfanilamide (Elbadawy_2016_sulfadiazine_goat,",
      "Elbadawy_2016_sulfanilamide_goat).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 1, 'Pharmacokinetic parameters of sulfadimidine, sulfadiazine and
    # sulfanilamide in Shiba goats (n=5) after their intravenous and oral
    # administration at 10 mg/kg body weight', Sulfadimidine column. Each row
    # is the arithmetic mean of five individual fits of Eqs. 1 and 2
    # (Methods 'Pharmacokinetic analysis'), not a population estimate.
    # ------------------------------------------------------------------------
    lka <- fixed(log(0.136))
    label("Absorption rate constant ka (1/h)")
    # Table 1, row 'ka' = 0.136 1/h (SD 0.017)

    lkel <- fixed(log(0.728))
    label("Elimination rate constant kel (1/h)")
    # Table 1, row 'kel' = 0.728 1/h (SD 0.357)

    lvc <- fixed(log(0.374))
    label("Volume of distribution V (L/kg)")
    # Table 1, row 'Vdss' = 0.374 l/kg (SD 0.207). Eqs. 1 and 2 contain a
    # volume V that Table 1 does not print; in a one-compartment model V and
    # Vdss are the same quantity, so the Vdss mean is used.

    lfdepot <- fixed(log(0.416))
    label("Oral bioavailability F, compartmental (fraction)")
    # Table 1, row 'F' = 41.6% (SD 14.9), 'bioavailability calculated by a
    # compartmental analysis'. The non-compartmental F* is 44.9% (SD 16.4).

    # ------------------------------------------------------------------------
    # Residual error. Methods 'Pharmacokinetic analysis': nonlinear least
    # squares in MULTI; neither the weighting scheme nor a residual variance
    # is reported, so the proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot)

    # Eq. 1 (intravenous bolus into central) and Eq. 2 (first-order oral
    # absorption with bioavailability F), one-compartment disposition.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- fdepot

    # mg/kg over l/kg gives ug/ml.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
