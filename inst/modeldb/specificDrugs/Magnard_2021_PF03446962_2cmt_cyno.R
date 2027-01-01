Magnard_2021_PF03446962_2cmt_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Two-compartment linear population PK",
    "model for IV PF-03446962 (fully human anti-ALK1 IgG2 monoclonal",
    "antibody) fitted in Monolix to single- and multiple-dose preclinical",
    "monkey data extracted from Luu et al. 2012 (Magnard 2021 PAGE 29",
    "Abstr 9613). Comparator linear model: the poster notes that this",
    "model does not capture the nonlinear target-mediated elimination",
    "apparent in the monkey data. Doses are in nmol/kg (1 mg/kg = 6.667",
    "nmol/kg at 150 kDa IgG2 MW), central volume is in mL/kg, and Cc is",
    "in nM. Inter-individual variability is log-normal (poster CV column);",
    "residual error was not reported and is held at zero.",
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
    species = "cynomolgus monkey",
    n_subjects = 14L,
    n_studies = 1L,
    weight_median = "4 kg (nominal monkey body weight used for allometric scaling)",
    disease_state = "healthy (preclinical)",
    dose_range = "Single IV infusion 5 mg/kg; multiple IV infusions 2, 10, and 50 mg/kg QW x 5 doses (Luu et al. 2012)",
    regions = "preclinical",
    notes = paste(
      "Dense PK profiles from 14 cynomolgus monkeys after single and multiple",
      "IV infusion doses of PF-03446962, extracted from Luu et al. (2012)",
      "J Pharmacol Exp Ther 341(3):702-708. Parameters from poster section",
      "'Modeling of the monkey data with Monolix' -> '2-compartment model'.",
      "Doses in Luu 2012 are given in mg/kg and concentrations in nM; the",
      "model accepts molar doses in nmol/kg so that central / (vc / 1000)",
      "yields nM directly (1 mg/kg = 6.667 nmol/kg at 150 kDa IgG2 MW).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (Poster: 'Modeling of the monkey data with Monolix' -> '2-compartment model')
    lvc <- log(22.0); label("Apparent central volume of distribution V/F (mL/kg)") # Poster monkey 2-cpt table: V/F = 22.0 mL/kg
    lkel <- log(0.214); label("First-order elimination rate constant k (1/day)") # Poster monkey 2-cpt table: k = 0.214 /day
    lk12 <- log(1.15); label("Central-to-peripheral distribution rate constant k12 (1/day)") # Poster monkey 2-cpt table: k12 = 1.15 /day
    lk21 <- log(0.786); label("Peripheral-to-central distribution rate constant k21 (1/day)") # Poster monkey 2-cpt table: k21 = 0.786 /day

    # Inter-individual variability: poster reports log-normal %CV; omega^2 = log(CV^2 + 1).
    etalvc ~ log(0.158^2 + 1) # Poster monkey 2-cpt table: 'V/F' CV = 15.8%
    etalkel ~ log(0.274^2 + 1) # Poster monkey 2-cpt table: 'k' CV = 27.4%
    etalk12 ~ log(0.491^2 + 1) # Poster monkey 2-cpt table: 'k12' CV = 49.1%
    etalk21 ~ log(0.230^2 + 1) # Poster monkey 2-cpt table: 'k21' CV = 23.0%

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
