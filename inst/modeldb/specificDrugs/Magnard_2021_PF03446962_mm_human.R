Magnard_2021_PF03446962_mm_human <- function() {
  description <- paste(
    "Predicted (first-in-human projection). Two-compartment population PK",
    "model with parallel linear and Michaelis-Menten (TMDD-MM) elimination",
    "for IV PF-03446962 (anti-ALK1 IgG2 monoclonal antibody) scaled",
    "allometrically from cynomolgus monkey (Magnard_2021_PF03446962_mm_cyno)",
    "to a 70 kg human for Simulx comparison against Phase I clinical PK",
    "data of Goff et al. 2016 (Magnard 2021 PAGE 29 Abstr 9613). Central",
    "volume is set to 40 mL/kg, linear rate constants are scaled by",
    "(70/4)^(-0.25), and Vm and Km are assumed identical to monkey; all",
    "parameters are held constant (no human data were fitted). Comparator",
    "model: the poster shows this model under-predicts human PK at",
    "intermediate and low doses. Doses in nmol/kg, Cc in nM; residual error",
    "not reported and held at zero.",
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
      "'TMDD MM' column. Doses are encoded in nmol/kg (1 mg/kg = 6.667",
      "nmol/kg at 150 kDa IgG2 MW) so central / (vc / 1000) yields nM directly.",
      sep = " "
    )
  )

  ini({
    # Human-scaled structural PK parameters (Poster: 'Parameter scaling' table, 'TMDD MM' column).
    # All values are projected / assumed rather than estimated from human data, so wrapped in fixed().
    lvc <- fixed(log(40)); label("Apparent central volume of distribution V/F; typical IgG value (mL/kg)") # Poster 'Parameter scaling' table, TMDD MM: V/F = 40 mL/kg (typical value for IgGs)
    lkel <- fixed(log(0.069)); label("First-order linear elimination rate constant k; allometrically scaled (1/day)") # Poster 'Parameter scaling' table, TMDD MM: k = 0.069 /day (= 0.141 * (70/4)^(-0.25))
    lk12 <- fixed(log(0.374)); label("Central-to-peripheral rate constant k12; allometrically scaled (1/day)") # Poster 'Parameter scaling' table, TMDD MM: k12 = 0.374 /day (= 0.765 * (70/4)^(-0.25))
    lk21 <- fixed(log(0.192)); label("Peripheral-to-central rate constant k21; allometrically scaled (1/day)") # Poster 'Parameter scaling' table, TMDD MM: k21 = 0.192 /day (= 0.393 * (70/4)^(-0.25))
    lvmax <- fixed(log(34.7)); label("Maximum Michaelis-Menten elimination rate Vm; assumed identical to monkey (nM/day)") # Poster 'Parameter scaling' table, TMDD MM: Vm = 34.7 nM/day (assumed identical)
    lkm <- fixed(log(12.3)); label("Michaelis-Menten half-saturation concentration Km; assumed identical to monkey (nM)") # Poster 'Parameter scaling' table, TMDD MM: Km = 12.3 nM (assumed identical)

    # Inter-individual variability carried unchanged from monkey TMDD-MM fit (Poster 'Parameter scaling' table, 'TMDD MM' CV column).
    etalvc ~ fixed(log(0.201^2 + 1)) # Poster 'Parameter scaling' table, TMDD MM: 'V/F' CV = 20.1%
    etalkel ~ fixed(log(0.092^2 + 1)) # Poster 'Parameter scaling' table, TMDD MM: 'k' CV = 9.2%
    etalk12 ~ fixed(log(0.108^2 + 1)) # Poster 'Parameter scaling' table, TMDD MM: 'k12' CV = 10.8%
    etalk21 ~ fixed(log(0.126^2 + 1)) # Poster 'Parameter scaling' table, TMDD MM: 'k21' CV = 12.6%
    etalvmax ~ fixed(log(0.319^2 + 1)) # Poster 'Parameter scaling' table, TMDD MM: 'Vm' CV = 31.9%
    etalkm ~ fixed(log(0.796^2 + 1)) # Poster 'Parameter scaling' table, TMDD MM: 'Km' CV = 79.6%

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
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - (vmax * Cc / (km + Cc)) * vc_l
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc ~ prop(propSd)
  })
}
