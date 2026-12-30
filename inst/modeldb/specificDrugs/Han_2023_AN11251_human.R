Han_2023_AN11251_human <- function() {
  description <- paste(
    "One-compartment oral human PK model for the benzoxaborole-pleuromutilin",
    "antibacterial AN11251, projected by simple allometry from the rat",
    "intravenous and oral PK of Han 2023 and used by the authors to predict",
    "the twice-daily human dose that holds the trough concentration at the",
    "MIC (Gram-positive bacteria, Mycobacterium tuberculosis) or EC50",
    "(Wolbachia-infected cells). It is a forward projection, not a fit to",
    "human data: clearance and volume are scaled from the rat",
    "non-compartmental estimates, bioavailability is the rat value, the",
    "absorption rate constant is assumed, and no between-subject variability",
    "or residual error is reported."
  )
  reference <- paste(
    "Han MJ, Pan M, Xiao G, Yuan Y, Chen S, Zou Z.",
    "Assessing Boron-Pleuromutilin AN11251 for the",
    "Development of Antibacterial Agents. Molecules. 2023;28(12):4628.",
    "doi:10.3390/molecules28124628"
  )
  vignette <- "Han_2023_AN11251"

  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "AN11251", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "AN11251", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human (projected by allometry from rat)",
    n_subjects = 0L,
    n_studies = 0L,
    weight_range = "70 kg reference human (Section 3.10)",
    disease_state = paste(
      "not applicable -- forward projection for the treatment of Gram-positive",
      "bacterial infection, tuberculosis and Wolbachia-dependent filarial",
      "disease (onchocerciasis, lymphatic filariasis); no human subjects were",
      "studied"
    ),
    dose_range = paste(
      "Predicted (not administered): 1.7 to 2012 mg orally twice daily for",
      "four days, and 14.7 mg once daily (Section 2.5, Figure 3)"
    ),
    regions = "not applicable",
    notes = paste(
      "Source data: male Sprague-Dawley rats (n = 3 per route, 240-250 g)",
      "given 3 mg/kg IV bolus or 10 mg/kg PO in PEG 400:PG:water 55:25:20;",
      "non-compartmental analysis of the mean profile in Phoenix WinNonlin",
      "6.3 (Sections 3.6-3.7, Table 1: CL 19.8 mL/min/kg, Vdss 1.44 L/kg,",
      "F 19.2%). Human CL and Vss use the simplified fixed-exponent",
      "allometry of Sections 3.11-3.12 with a 0.25 kg rat and a 70 kg human:",
      "CL_human = 40 * CL_rat (L/h) = 40 * 0.297 = 11.9 L/h (2.833",
      "mL/min/kg); Vss_human = 200 * Vss_rat (L) = 200 * 0.36 = 72.0 L",
      "(1.029 L/kg). The 40 and 200 multipliers are the authors' rounding of",
      "(70/0.25)^0.67 = 43.6 and (70/0.25)^0.93 = 188.7. The model is",
      "evaluated at 70 kg only; the paper gives no human body-weight",
      "relationship. The rat-derived free fraction (human plasma protein",
      "binding 97.6%) is not applied: the dose predictions compare TOTAL",
      "plasma concentration with the MIC or EC50."
    )
  )

  ini({
    # Every value is fixed: none was estimated from human data. They are the
    # human PK inputs Section 2.5 lists for the one-compartment PK/PD model
    # of Section 3.13.
    lka <- fixed(log(1.5)); label("First-order absorption rate constant (1/h)") # Section 2.5: 'the absorption rate constant ka was defined as 1.5' (unit not printed; 1/h, the time unit of Section 3.13 and Figure 3)
    lcl <- fixed(log(11.9)); label("Systemic clearance for a 70 kg human (L/h)") # Section 2.5: 'The systemic clearance of humans was predicted as 2.833 mL/min/kg, 11.9 L/h for the 70 kg human body weight'
    lvc <- fixed(log(72.03)); label("Volume of distribution for a 70 kg human (L)") # Section 2.5: 'The human volume of distribution was 1.029 L/kg' x 70 kg (Section 3.10) = 72.03 L; Section 3.12: Vss_human = 200 x Vss_rat (L) = 200 x 1.44 L/kg x 0.25 kg = 72.0 L
    lfdepot <- fixed(log(0.19)); label("Oral bioavailability (fraction)") # Section 2.5: 'the bioavailability F was 0.19' (rat F = 19.2%, Table 1)

    # No between-subject variability and no residual error are reported for
    # the projection, so the residual SD is fixed at zero rather than invented.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # Han 2023 reports no residual-error model for the human projection
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    # Section 3.13: C = ka * F * X0 * (exp(-kel t) - exp(-ka t)) / (V (ka - kel)),
    # superposed over the doses -- the solution of this first-order absorption,
    # first-order elimination system.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- exp(lfdepot)

    # Doses in mg and vc in L give mg/L; the factor 1000 converts to ng/mL,
    # the unit of Figure 3.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
