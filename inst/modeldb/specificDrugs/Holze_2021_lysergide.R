Holze_2021_lysergide <- function() {
  description <- paste(
    "One-compartment pharmacokinetic model of oral lysergide (LSD,",
    "d-lysergic acid diethylamide base) microdoses of 5, 10 and 20 ug in",
    "healthy young adults (Holze 2021), with first-order absorption without",
    "lag time and first-order elimination. Clearance and volume are apparent",
    "(CL/F, Vz/F); only the oral route was studied. Holze 2021 fitted every",
    "subject and dose individually in Phoenix WinNonlin (no population model)",
    "and reported the geometric means of the individual estimates separately",
    "for each dose; DOSE_LYSERGIDE_UG selects the 5, 10 or 20 ug parameter",
    "set. The model carries no between-subject variability and the residual",
    "error, which was not reported, is fixed at zero. Doses are ug of LSD base",
    "and concentrations ng/mL. The effect-compartment sigmoid-Emax PK-PD",
    "models are Holze_2021_lysergide_anydrugeffect, _gooddrugeffect and",
    "_baddrugeffect."
  )
  reference <- paste(
    "Holze F, Liechti ME, Hutten NRPW, Mason NL, Dolder PC, Theunissen EL,",
    "Duthaler U, Feilding A, Ramaekers JG, Kuypers KPC (2021).",
    "Pharmacokinetics and Pharmacodynamics of Lysergic Acid Diethylamide",
    "Microdoses in Healthy Participants. Clin Pharmacol Ther 109(3):658-666.",
    "doi:10.1002/cpt.2057"
  )
  vignette <- "Holze_2021_lysergide"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "lysergide", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lysergide", units = "ug", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    DOSE_LYSERGIDE_UG = list(
      description = "Single oral dose of LSD base of the study session (5, 10 or 20 ug).",
      units = "ug",
      type = "continuous",
      reference_category = "5 ug (Table 1 first row); 10 and 20 ug select their own rows",
      notes = paste(
        "Time-fixed within a session. Holze 2021 fitted every subject and",
        "dose individually and summarised the estimates separately for each",
        "dose, so the covariate selects the 5, 10 or 20 ug row of Table 1",
        "(PK) and Supplementary Table S3 (PD) by exact match. Any value other",
        "than 10 or 20 takes the 5 ug row: the model does not interpolate",
        "between or extrapolate beyond the studied doses."
      ),
      source_name = "Dose (Table 1 and Table S3 row label: 5 / 10 / 20 ug)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    age_range = "19-29 years",
    age_mean = "23 +/- 3 years",
    weight_range = "55-87 kg",
    weight_mean = "70 +/- 10 kg",
    sex_female_pct = 47.8,
    disease_state = "healthy volunteers with at least one previous hallucinogen experience",
    dose_range = paste(
      "Single oral doses of 5, 10 and 20 ug LSD base (solution in 96% ethanol)",
      "and placebo in a four-period crossover; PK evaluable in 13, 18 and 15",
      "participants at 5, 10 and 20 ug."
    ),
    regions = "Netherlands (Maastricht University)",
    notes = paste(
      "Double-blind, placebo-controlled, randomised four-period crossover",
      "(washout at least 5 days; NTR7102); 12 men and 11 women completed it.",
      "Plasma sampled before and 0.5, 1, 1.5, 2, 3, 4 and 6 h after dosing",
      "(LLOQ 2.5 pg/mL). Pharmacodynamic endpoints are 0-10 visual analog",
      "scale ratings taken right after each blood sample."
    )
  )

  ini({
    # Table 1: geometric means (95% CI) of the individual one-compartment
    # Phoenix WinNonlin fits, separately for 5 ug (n = 13), 10 ug (n = 18) and
    # 20 ug (n = 15). The elimination rate constant follows as cl / vc =
    # 6.3 / 23 = 0.274, 6.5 / 25 = 0.260 and 6.9 / 29 = 0.238 1/h (Table 1
    # lambda z 0.27, 0.26 and 0.24 1/h).
    lka <- fixed(log(1.9)); label("First-order absorption rate constant k01, 5 ug (1/h)") # Table 1 5 ug: K01 = 1.9 (1.3-2.9) 1/h
    lka_dose10 <- fixed(log(2.3)); label("First-order absorption rate constant k01, 10 ug (1/h)") # Table 1 10 ug: K01 = 2.3 (1.4-4.0) 1/h
    lka_dose20 <- fixed(log(2.2)); label("First-order absorption rate constant k01, 20 ug (1/h)") # Table 1 20 ug: K01 = 2.2 (1.3-3.7) 1/h
    lcl <- fixed(log(6.3)); label("Apparent clearance CL/F, 5 ug (L/h)") # Table 1 5 ug: CL/F = 6.3 (5.2-7.6) L/h
    lcl_dose10 <- fixed(log(6.5)); label("Apparent clearance CL/F, 10 ug (L/h)") # Table 1 10 ug: CL/F = 6.5 (5.3-7.9) L/h
    lcl_dose20 <- fixed(log(6.9)); label("Apparent clearance CL/F, 20 ug (L/h)") # Table 1 20 ug: CL/F = 6.9 (5.4-8.8) L/h
    lvc <- fixed(log(23)); label("Apparent volume of distribution Vz/F, 5 ug (L)") # Table 1 5 ug: Vz/F = 23 (19-28) L
    lvc_dose10 <- fixed(log(25)); label("Apparent volume of distribution Vz/F, 10 ug (L)") # Table 1 10 ug: Vz/F = 25 (21-30) L
    lvc_dose20 <- fixed(log(29)); label("Apparent volume of distribution Vz/F, 20 ug (L)") # Table 1 20 ug: Vz/F = 29 (23-36) L

    propSd <- fixed(0); label("Proportional residual error on plasma LSD; not reported (fraction)") # Not reported; fixed to 0
  })

  model({
    # DOSE_LYSERGIDE_UG selects the 10 or 20 ug row of Table 1; any other
    # value takes the 5 ug row.
    d10 <- 0
    if (DOSE_LYSERGIDE_UG == 10) d10 <- 1
    d20 <- 0
    if (DOSE_LYSERGIDE_UG == 20) d20 <- 1
    d5 <- 1 - d10 - d20
    ka <- exp(d5 * lka + d10 * lka_dose10 + d20 * lka_dose20)
    cl <- exp(d5 * lcl + d10 * lcl_dose10 + d20 * lcl_dose20)
    vc <- exp(d5 * lvc + d10 * lvc_dose10 + d20 * lvc_dose20)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in ug and volume in L give ug/L = ng/mL (Table 1 reports pg/mL).
    Cc <- central / vc

    Cc ~ prop(propSd)
  })
}
