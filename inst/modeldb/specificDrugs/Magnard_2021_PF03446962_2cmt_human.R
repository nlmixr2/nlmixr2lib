Magnard_2021_PF03446962_2cmt_human <- function() {
  description <- paste(
    "Predicted (first-in-human projection). Two-compartment linear population",
    "PK model for IV PF-03446962 (anti-ALK1 IgG2 monoclonal antibody)",
    "scaled allometrically from cynomolgus monkey",
    "(Magnard_2021_PF03446962_2cmt_cyno) to a 70 kg human for Simulx",
    "comparison against Phase I clinical PK data of Goff et al. 2016",
    "(Magnard 2021 PAGE 29 Abstr 9613). Central volume is set to a typical",
    "IgG value (40 mL/kg) and rate constants are scaled by (70/4)^(-0.25);",
    "all parameters are held constant (no human data were fitted). Comparator",
    "model: the poster shows this linear model fails to capture low-dose",
    "nonlinear human PK. Doses in nmol/kg, Cc in nM; residual error not",
    "reported and held at zero.",
    sep = " "
  )
  reference <- paste(
    "Magnard C, Traynard P, Twarogowska M, Ayral G.",
    "Simulation of first-in-human using an allometrically scaled population",
    "mechanistic TMDD model with preclinical monkey data, using the MonolixSuite.",
    "PAGE 29 (2021) Abstr 9613 [www.page-meeting.org/?abstract=9613].",
    sep = " "
  )
  vignette <- "Magnard_2021_PF03446962"
  units <- list(time = "day", dosing = "nmol/kg", concentration = "nM")

  compartmentData <- list(
    central = list(
      analyte = "PF-03446962",
      units = "nmol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "PF-03446962",
      units = "nmol/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human (predicted from cynomolgus monkey)",
    n_subjects = NA_integer_,
    n_studies = 0L,
    weight_median = "70 kg (nominal human body weight used for allometric scaling)",
    disease_state = "Advanced solid tumors (Phase I comparison cohort, Goff et al. 2016; no human data were fitted)",
    dose_range = "0.5, 1, 2, 3, 4.5, 6.75, 10, and 15 mg/kg IV infusion (Phase I comparison, Goff et al. 2016)",
    regions = "not applicable",
    notes = paste(
      "Allometric forward projection from cynomolgus monkey (4 kg) to human",
      "(70 kg), compared against averaged Phase I serum PK data (8 dose",
      "levels, n = 6 per group) from Goff et al. (2016) Clin Cancer Res",
      "22(9):2146-2154. Parameters from poster 'Parameter scaling' table,",
      "'2-cpt' column. Doses are encoded in nmol/kg (1 mg/kg = 6.667 nmol/kg",
      "at 150 kDa IgG2 MW) so central / (vc / 1000) yields nM directly.",
      sep = " "
    )
  )

  ini({
    # Human-scaled structural PK parameters (Poster: 'Parameter scaling' table, '2-cpt' column).
    # All values are projected / assumed rather than estimated from human data, so wrapped in fixed().
    lvc <- fixed(log(40)); label("Apparent central volume of distribution V/F; typical IgG value (mL/kg)") # Poster 'Parameter scaling' table, 2-cpt: V/F = 40 mL/kg (typical value for IgGs)
    lkel <- fixed(log(0.105)); label("First-order elimination rate constant k; allometrically scaled (1/day)") # Poster 'Parameter scaling' table, 2-cpt: k = 0.105 /day (= 0.214 * (70/4)^(-0.25))
    lk12 <- fixed(log(0.560)); label("Central-to-peripheral rate constant k12; allometrically scaled (1/day)") # Poster 'Parameter scaling' table, 2-cpt: k12 = 0.560 /day (allometric scaling from monkey)
    lk21 <- fixed(log(0.384)); label("Peripheral-to-central rate constant k21; allometrically scaled (1/day)") # Poster 'Parameter scaling' table, 2-cpt: k21 = 0.384 /day (= 0.786 * (70/4)^(-0.25))

    # Inter-individual variability carried from monkey fit into Simulx (Poster 'Parameter scaling' table, '2-cpt' CV column).
    # Note: the 2-cpt CVs in the scaling table (15.2, 27.2, 54.3, 20.0%) differ slightly from the monkey table (15.8, 27.4, 49.1, 23.0%); see vignette Errata.
    etalvc ~ fixed(log(0.152^2 + 1)) # Poster 'Parameter scaling' table, 2-cpt: 'V/F' CV = 15.2%
    etalkel ~ fixed(log(0.272^2 + 1)) # Poster 'Parameter scaling' table, 2-cpt: 'k' CV = 27.2%
    etalk12 ~ fixed(log(0.543^2 + 1)) # Poster 'Parameter scaling' table, 2-cpt: 'k12' CV = 54.3%
    etalk21 ~ fixed(log(0.200^2 + 1)) # Poster 'Parameter scaling' table, 2-cpt: 'k21' CV = 20.0%

    # Residual error: not reported in the PAGE abstract or poster.
    propSd <- fixed(0); label("Proportional residual error; not reported in source (fraction)") # Not reported in Magnard 2021 abstract or poster
  })
  model({
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # central in nmol/kg divided by vc/1000 in L/kg gives nmol/L (nM).
    Cc <- central / (vc / 1000)
    Cc ~ prop(propSd)
  })
}
