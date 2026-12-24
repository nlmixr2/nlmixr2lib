McManamey_2023_desmethylpimobendan_dog <- function() {
  description <- paste(
    "Veterinary (dog). Apparent one-compartment model with first-order input for the",
    "active metabolite O-desmethyl-pimobendan (ODMP) after oral pimobendan (Vetmedin",
    "tablets) in 57 client-owned dogs with naturally occurring myxomatous mitral valve",
    "disease (ACVIM stage B2, C or D; McManamey 2023). The authors fitted plasma ODMP",
    "separately from the parent with the same single-dose one-compartment equation in",
    "Phoenix NLME, using the pimobendan dose as the input: Ka is therefore an apparent",
    "appearance rate constant for ODMP, and V/F an apparent volume that absorbs the",
    "fraction of the dose converted to ODMP and the parent-to-metabolite molecular-weight",
    "ratio. Each of Ka, V/F and Ke has its own independent exponential random effect.",
    "V/F is reported in L/kg and is scaled linearly by body weight, which cancels out of",
    "predicted concentrations for a per-kg dose. No covariate was retained. The parent",
    "model is McManamey_2023_pimobendan_dog. The residual-error magnitude is not reported",
    "and is encoded as a zero placeholder."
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
        "2023 Table 2 reports the ODMP V/F in L/kg, so the apparent volume is the per-kg",
        "value multiplied by body weight (no fitted exponent). CL/F = Ke * V/F = 1.68",
        "L/kg/h inherits the same scaling. Body weight was ALSO screened as a covariate",
        "and not retained. WT cancels out of predicted concentrations for a mg/kg dose.",
        "Cohort median 8.5 kg (range 4.35-27.1 kg)."
      ),
      source_name = "body weight (kg)"
    )
  )

  # Same covariate screen as the parent model (McManamey 2023 Methods and Results);
  # none retained and no point estimates published.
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
        "excluded from the analysis. Median daily dose 0.59 mg/kg/day (range 0.41-2.68)."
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
      notes = "Screened as B2/C/D and as B2 versus C+D; not retained (Table 1: 35/14/8 dogs)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened as continuous; not retained. Unit and distribution not reported."
    ),
    ALP = list(
      description = "Serum alkaline phosphatase activity",
      units = "U/L",
      type = "continuous",
      notes = paste(
        "Screened as continuous because pimobendan is converted to ODMP in the liver",
        "(Discussion); not retained."
      )
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Named as screened in the Discussion; not retained."
    ),
    BREED_CKCS = list(
      description = "Cavalier King Charles Spaniel breed indicator (1 = CKCS, 0 = other)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as CKCS vs all other breeds; not retained. 14 of 57 dogs were CKCS."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "pimobendan (oral dose)", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(
      analyte = "O-desmethyl-pimobendan (apparent, in pimobendan-dose mg)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "dog (client-owned, mixed and pure breeds)",
    n_subjects = 57L,
    n_studies = 1L,
    n_observations = paste(
      "Three plasma samples per dog drawn from randomised allocations of ten nominal",
      "times (0, 0.25, 0.5, 1, 1.5, 2, 4, 6, 8, 12 h), each assayed for pimobendan and",
      "ODMP; 11 samples at time zero and a median of 16 (range 15-19) at later times."
    ),
    age_range = "6-15 years",
    age_median = "11 years",
    weight_range = "4.35-27.1 kg",
    weight_median = "8.5 kg",
    sex_female_pct = 43.9,
    disease_state = paste(
      "Naturally occurring myxomatous mitral valve disease, ACVIM stage B2 (n = 35),",
      "C (n = 14) or D (n = 8)."
    ),
    dose_range = paste(
      "Vetmedin tablets at a stable dose for at least 5 days; median 0.59 mg/kg/day",
      "(range 0.41-2.68). Table 2 parameters are reported for a median single dose of",
      "0.36 mg/kg."
    ),
    regions = "United States (North Carolina State University Veterinary Hospital, June 2019 to April 2021)",
    notes = paste(
      "Same cohort and samples as McManamey_2023_pimobendan_dog. Plasma ODMP assayed by",
      "HPLC with fluorescence detection, calibration 1-1000 ng/mL, LOQ 1 ng/mL."
    )
  )

  ini({
    # Structural model -- McManamey 2023 Table 2, 'ODMP metabolite Value' column:
    # thetas of the same one-compartment first-order-input equation fitted to the
    # parent, with D the pimobendan dose. Ka and V/F are apparent for a metabolite.
    lka <- log(0.502); label("Apparent ODMP appearance rate constant Ka (1/h)") # McManamey 2023 Table 2: ODMP theta Ka = 0.502 1/h; Ka t1/2 1.38 h = log(2)/0.502
    lvc <- log(3.23); label("Apparent ODMP volume per body weight, V/F = exp(lvc) * WT (L/kg)") # McManamey 2023 Table 2: ODMP theta V/F = 3.23 L/kg
    lkel <- log(0.52); label("ODMP elimination rate constant Ke (1/h)") # McManamey 2023 Table 2: ODMP theta Ke = 0.52 1/h; Ke t1/2 1.33 h and CL/F = 0.52 * 3.23 = 1.68 L/kg/h reproduce Table 2

    # Inter-individual variability -- Table 2 ODMP 'CV%' column, exponential model,
    # omega^2 = log(1 + CV^2); etas independent (Methods).
    etalka ~ log(1 + 0.6449^2) # McManamey 2023 Table 2: ODMP Ka CV% = 64.49 -> omega^2 = 0.3458
    etalvc ~ log(1 + 0.1311^2) # McManamey 2023 Table 2: ODMP V/F CV% = 13.11 -> omega^2 = 0.0170
    etalkel ~ log(1 + 0.1664^2) # McManamey 2023 Table 2: ODMP Ke CV% = 16.64 -> omega^2 = 0.0273

    propSd <- fixed(0); label("Proportional residual SD; 0 -- magnitude not reported in the source (fraction)") # McManamey 2023 Methods: Cobs = Cpred * (1 + epsilon); no sigma value reported
  })

  model({
    ka <- exp(lka + etalka)
    # V/F is reported in L/kg (Table 2); linear weight scaling implied by the unit.
    vc <- exp(lvc + etalvc) * WT
    kel <- exp(lkel + etalkel)

    # The pimobendan dose enters depot; central is the apparent ODMP amount, so the
    # fraction metabolised and the molecular-weight ratio are absorbed into V/F.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/L x 1000 = ng/mL of ODMP (Table 2 and HPLC assay units).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
