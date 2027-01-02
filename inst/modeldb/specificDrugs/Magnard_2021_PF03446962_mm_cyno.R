Magnard_2021_PF03446962_mm_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Two-compartment population PK model",
    "with parallel linear and saturable Michaelis-Menten (TMDD-MM)",
    "elimination for IV PF-03446962 (anti-ALK1 IgG2 monoclonal antibody)",
    "fitted in Monolix to single- and multiple-dose monkey data extracted",
    "from Luu et al. 2012 (Magnard 2021 PAGE 29 Abstr 9613). Captures the",
    "nonlinear monkey PK profiles. Doses are in nmol/kg (1 mg/kg = 6.667",
    "nmol/kg at 150 kDa IgG2 MW), central volume is in mL/kg, Vmax is in",
    "nM/day, Km is in nM, and Cc is in nM. Inter-individual variability is",
    "log-normal (poster CV column); residual error was not reported and is",
    "held at zero.",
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
      "'Modeling of the monkey data with Monolix' -> 'TMDD Michaelis-Menten",
      "model'. Doses are encoded in nmol/kg (1 mg/kg = 6.667 nmol/kg at",
      "150 kDa IgG2 MW) so central / (vc / 1000) yields nM directly.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (Poster: 'Modeling of the monkey data with Monolix' -> 'TMDD Michaelis-Menten model')
    lvc <- log(22.1); label("Apparent central volume of distribution V/F (mL/kg)") # Poster monkey TMDD MM table: V/F = 22.1 mL/kg
    lkel <- log(0.141); label("First-order linear elimination rate constant k (1/day)") # Poster monkey TMDD MM table: k = 0.141 /day
    lk12 <- log(0.765); label("Central-to-peripheral distribution rate constant k12 (1/day)") # Poster monkey TMDD MM table: k12 = 0.765 /day
    lk21 <- log(0.393); label("Peripheral-to-central distribution rate constant k21 (1/day)") # Poster monkey TMDD MM table: k21 = 0.393 /day
    lvmax <- log(34.7); label("Maximum Michaelis-Menten elimination rate Vm (nM/day)") # Poster monkey TMDD MM table: Vm = 34.7 nM/day
    lkm <- log(12.3); label("Michaelis-Menten half-saturation concentration Km (nM)") # Poster monkey TMDD MM table: Km = 12.3 nM

    # Inter-individual variability: poster reports log-normal %CV; omega^2 = log(CV^2 + 1).
    etalvc ~ log(0.201^2 + 1) # Poster monkey TMDD MM table: 'V/F' CV = 20.1%
    etalkel ~ log(0.092^2 + 1) # Poster monkey TMDD MM table: 'k' CV = 9.2%
    etalk12 ~ log(0.108^2 + 1) # Poster monkey TMDD MM table: 'k12' CV = 10.8%
    etalk21 ~ log(0.126^2 + 1) # Poster monkey TMDD MM table: 'k21' CV = 12.6%
    etalvmax ~ log(0.319^2 + 1) # Poster monkey TMDD MM table: 'Vm' CV = 31.9%
    etalkm ~ log(0.796^2 + 1) # Poster monkey TMDD MM table: 'Km' CV = 79.6%

    # Residual error: not reported in the PAGE abstract or poster.
    propSd <- fixed(0); label("Proportional residual error; not reported in source (fraction)") # Not reported in Magnard 2021 abstract or poster
  })
  model({
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm + etalkm)

    vc_l <- vc / 1000
    Cc <- central / vc_l

    # Parallel linear and saturable Michaelis-Menten elimination (Monolix TMDD-MM library).
    # vmax * Cc / (km + Cc) is in nM/day; multiplying by vc_l (L/kg) gives nmol/kg/day.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - (vmax * Cc / (km + Cc)) * vc_l
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc ~ prop(propSd)
  })
}
