McManamey_2023_pimobendan_dog <- function() {
  description <- paste(
    "Veterinary (dog). One-compartment population PK model with first-order absorption",
    "for orally administered pimobendan (Vetmedin tablets) in 57 client-owned dogs with",
    "naturally occurring myxomatous mitral valve disease (ACVIM stage B2, C or D;",
    "McManamey 2023). Dogs were on a stable pimobendan regimen for at least 5 days and were",
    "sampled sparsely (three plasma samples per dog drawn from a randomised allocation of",
    "ten nominal times over 12 h after a fasted morning dose); the authors fitted the",
    "single-dose one-compartment equation in Phoenix NLME. The disposition is",
    "parameterised as fitted -- an absorption rate constant Ka, an apparent volume of",
    "distribution V/F and an elimination rate constant Ke, each with its own independent",
    "exponential inter-individual random effect -- rather than reparameterised to",
    "CL/F plus V/F, which would need a correlated eta block the authors did not fit.",
    "V/F is reported in L/kg, so it is scaled linearly by body weight; because doses are",
    "prescribed per kg that weight dependence cancels out of the predicted",
    "concentrations. No covariate (age, body weight, mg/kg dose, body condition score,",
    "ACVIM stage, serum creatinine, alkaline phosphatase, albumin, Cavalier King Charles",
    "Spaniel breed) was retained. The active metabolite O-desmethyl-pimobendan was fitted",
    "separately with the same structure (McManamey_2023_desmethylpimobendan_dog). The",
    "residual-error magnitude is not reported and is encoded as a zero placeholder."
  )
  reference <- paste(
    "McManamey AK, DeFrancesco TC, Meurs KM, Papich MG.",
    "Pharmacokinetics of pimobendan after oral administration to dogs with myxomatous",
    "mitral valve disease.",
    "Journal of Veterinary Internal Medicine. 2023;37(6):2003-2010.",
    "doi:10.1111/jvim.16891"
  )
  vignette <- "McManamey_2023_pimobendan_dog"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Subject-level, time-fixed. Structural, not a fitted covariate effect: McManamey",
        "2023 Table 2 reports V/F in L/kg, so the apparent volume is the per-kg value",
        "multiplied by body weight (linear scaling implied by the unit, no fitted",
        "exponent). Ke is a rate constant and is not weight-scaled, so CL/F = Ke * V/F",
        "inherits the same linear scaling (1.80 L/kg/h, Table 2). Body weight was ALSO",
        "screened as a covariate on Ka, Ke and V/F and was not retained (Results).",
        "Because doses are prescribed in mg/kg, WT cancels out of the predicted",
        "concentrations; it matters only when an absolute (mg) dose is simulated.",
        "Cohort median 8.5 kg (range 4.35-27.1 kg)."
      ),
      source_name = "body weight (kg)"
    )
  )

  # Covariates McManamey 2023 screened one at a time on Ka, Ke and V/F (Methods,
  # 'Drug and pharmacokinetic analysis'; Results) but did NOT retain: none reduced
  # the objective function by the 6.64 threshold. No point estimate is published
  # for any of them, so none can be encoded. WT is absent from this list because
  # it IS referenced in model(), structurally, via the L/kg unit of V/F.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened as continuous; not retained. Median 11 years (range 6-15)."
    ),
    DOSE_PIMOBENDAN_MG_KG = list(
      description = "Pimobendan dose normalised to body weight",
      units = "mg/kg",
      type = "continuous",
      notes = paste(
        "Screened as continuous; not retained. One extreme dose (Dog 54, 1.3 mg/kg) was",
        "excluded from the analysis. Median daily dose 0.59 mg/kg/day (range",
        "0.41-2.68); median single dose about 0.36 mg/kg (Table 2 caption)."
      )
    ),
    BCS = list(
      description = "Body condition score on the 9-point scale",
      units = "(score, 1-9)",
      type = "categorical",
      notes = "Screened as categorical; not retained. Median 6/9 (range 4-8)."
    ),
    ACVIM_STAGE = list(
      description = "ACVIM myxomatous mitral valve disease stage (B2, C or D)",
      units = "(category)",
      type = "categorical",
      notes = paste(
        "Screened as a three-level categorical (B2, C, D) and as B2 versus combined C+D;",
        "not retained. 35 B2, 14 C, 8 D dogs (Table 1)."
      )
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = paste(
        "Screened as continuous; not retained. Neither the unit nor the distribution is",
        "reported; mg/dL is the US veterinary convention and is documentation only."
      )
    ),
    ALP = list(
      description = "Serum alkaline phosphatase activity",
      units = "U/L",
      type = "continuous",
      notes = "Screened as continuous; not retained. Distribution not reported."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = paste(
        "Named as screened in the Discussion (protein binding about 90%); not retained.",
        "Distribution not reported."
      )
    ),
    BREED_CKCS = list(
      description = "Cavalier King Charles Spaniel breed indicator (1 = CKCS, 0 = other)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as CKCS vs all other breeds; not retained. 14 of 57 dogs were CKCS."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "pimobendan", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pimobendan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "dog (client-owned, mixed and pure breeds)",
    n_subjects = 57L,
    n_studies = 1L,
    n_observations = paste(
      "Three plasma samples per dog drawn from randomised allocations of ten nominal",
      "times (0, 0.25, 0.5, 1, 1.5, 2, 4, 6, 8, 12 h); 11 samples at time zero and a",
      "median of 16 (range 15-19) at each later time (Results)."
    ),
    age_range = "6-15 years",
    age_median = "11 years",
    weight_range = "4.35-27.1 kg",
    weight_median = "8.5 kg",
    sex_female_pct = 43.9,
    disease_state = paste(
      "Naturally occurring myxomatous mitral valve disease, ACVIM stage B2 (n = 35),",
      "C (n = 14) or D (n = 8), staged per the 2009 ACVIM consensus guidelines."
    ),
    dose_range = paste(
      "Vetmedin tablets at a stable dose for at least 5 days; median 0.59 mg/kg/day",
      "(range 0.41-2.68). Stage medians 0.55 (B2), 0.70 (C) and 1.44 (D) mg/kg/day",
      "(Table 1). Table 2 parameters are reported for a median single dose of 0.36 mg/kg."
    ),
    regions = "United States (North Carolina State University Veterinary Hospital, June 2019 to April 2021)",
    breeds = "Cavalier King Charles Spaniel (n = 14); no other breed more than 3 dogs.",
    co_medication = paste(
      "Furosemide in stage C (median 3.94 mg/kg/day) and D (6.25 mg/kg/day) dogs;",
      "ACE inhibitor in 31/35 B2, 12/14 C and 8/8 D dogs (Table 1). Antacids were an",
      "exclusion criterion."
    ),
    notes = paste(
      "Prospective observational study (IACUC protocol 19-013-O). Dogs fasted at least",
      "8 h; pimobendan was given in the early morning with other scheduled medications",
      "and food 2 h later. Plasma pimobendan assayed by HPLC with fluorescence",
      "detection, calibration 1-1000 ng/mL, LOQ 1 ng/mL."
    )
  )

  ini({
    # Structural model -- McManamey 2023 Table 2, 'Pimobendan Value' column: the
    # typical values (thetas) of the one-compartment first-order-input equation
    #   C(T) = D * K01 / (V * (K01 - K10)) * [exp(-K10*T) - exp(-K01*T)]
    # (Methods, 'Drug and pharmacokinetic analysis'). No RSE or CI is published.
    # The parameterisation is Ka / V/F / Ke as fitted: each carries an
    # independent exponential eta, so the clearance form would need a
    # correlated block the authors did not fit (`lkel` register entry, case b).
    lka <- log(0.503); label("Absorption rate constant Ka (1/h)") # McManamey 2023 Table 2: theta Ka = 0.503 1/h; Ka t1/2 1.38 h = log(2)/0.503
    lvc <- log(2.52); label("Apparent volume of distribution per body weight, V/F = exp(lvc) * WT (L/kg)") # McManamey 2023 Table 2: theta V/F = 2.52 L/kg
    lkel <- log(0.71); label("Elimination rate constant Ke (1/h)") # McManamey 2023 Table 2: theta Ke = 0.71 1/h; Ke t1/2 0.97 h and CL/F = 0.71 * 2.52 = 1.80 L/kg/h reproduce Table 2

    # Inter-individual variability -- McManamey 2023 Table 2 'CV%' column, read as
    # between-subject variability (Results: 'The coefficient of variation ... for
    # absorption rate, volume of distribution and elimination rate constant').
    # The exponential model P_i = theta_P * exp(eta_i) gives omega^2 = log(1 + CV^2).
    # The etas are independent (Methods: 'The eta values were assumed to be independent').
    etalka ~ log(1 + 1.4784^2) # McManamey 2023 Table 2: Ka CV% = 147.84 -> omega^2 = 1.1588
    etalvc ~ log(1 + 0.2620^2) # McManamey 2023 Table 2: V/F CV% = 26.20 -> omega^2 = 0.0664
    etalkel ~ log(1 + 0.6451^2) # McManamey 2023 Table 2: Ke CV% = 64.51 -> omega^2 = 0.3466

    # Residual error: the multiplicative form Cobs = Cpred * (1 + epsilon) is printed
    # in Methods, but no sigma is reported anywhere in the paper (no supplement).
    propSd <- fixed(0); label("Proportional residual SD; 0 -- magnitude not reported in the source (fraction)") # McManamey 2023 Methods: Cobs = Cpred * (1 + epsilon); no sigma value reported
  })

  model({
    ka <- exp(lka + etalka)
    # V/F is reported in L/kg (Table 2); linear weight scaling implied by the unit.
    vc <- exp(lvc + etalvc) * WT
    kel <- exp(lkel + etalkel)

    # ODE form of the paper's single-dose one-compartment first-order-input
    # equation. Oral data only, so F is absorbed into V/F (no f(depot) term).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # central in mg, vc in L: mg/L x 1000 = ng/mL (Table 2 and HPLC assay units).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
