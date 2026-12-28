Booka_2016_tegafur <- function() {
  description <- "One-compartment population PK model with first-order absorption for tegafur after a single oral dose of S-1 (tegafur / gimeracil / oteracil) in Japanese adults with solid tumours and creatinine clearance 15.9-108.8 mL/min (Booka 2016). No covariates: age, sex, gastrectomy, renal function and body surface area did not affect tegafur CL/F, V/F or Ka."
  reference <- paste(
    "Booka E, Imamura CK, Takeuchi H, Hamamoto Y, Gomi D, Mizukami T,",
    "Ichiyama T, Tateishi K, Takahashi T, Kawakubo H, Soejima K, Boku N,",
    "Tanigawara Y, Kitagawa Y. Development of an S-1 dosage formula based",
    "on renal function by a prospective pharmacokinetic study. Gastric",
    "Cancer. 2016;19:876-886.",
    "doi:10.1007/s10120-015-0536-6 (PMCID PMC4906077).",
    "Parameter estimates are from Table 2 and Supplementary Table S1",
    "(final estimates, original data set). Companion models from the same",
    "paper: modellib('Booka_2016_fluorouracil') and modellib('Booka_2016_gimeracil').",
    sep = " "
  )
  vignette <- "Booka_2016_S1_renal_function"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Creatinine clearance estimated by the Cockcroft-Gault equation, raw mL/min (NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested in the PPK analysis and not retained for tegafur (Results, 'PPK analysis of CDHP, 5-FU, and tegafur'); no point estimate reported.",
      source_name = "CLcr"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested in the PPK analysis and not retained for tegafur; tegafur V/F and CL/F are in L and L/h (Supplementary Table S1), not per m^2.",
      source_name = "BSA"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tegafur", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tegafur", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "45-78 years",
    age_median = "65.5 years",
    weight_range = "30.2-87.0 kg",
    weight_mean = "57.3 kg",
    bsa_range = "1.180-2.020 m^2",
    sex_female_pct = 31.25,
    race_ethnicity = c(Asian = 100),
    disease_state = "Adults with histologically confirmed solid tumours for whom S-1 was planned (11 stomach, 5 other), ECOG PS 0-2, Cockcroft-Gault creatinine clearance >= 15 mL/min; 9 of 16 had a history of gastrectomy.",
    dose_range = "Single oral dose of S-1 (orally disintegrating tablets, tegafur : gimeracil : oteracil potassium molar ratio 1 : 0.4 : 1) at about 40 mg/m^2 as tegafur, taken within 30 min after breakfast: 40 mg for BSA < 1.25 m^2, 50 mg for 1.25 <= BSA < 1.50 m^2, 60 mg for BSA >= 1.50 m^2 (actual 29.7-39.6 mg/m^2, Table 1).",
    regions = "Japan (3 institutions; UMIN000011708)",
    renal_function = "Cockcroft-Gault CLcr 15.9-108.8 mL/min (mean 63.1): 4 normal (>= 80), 5 mild (60-79), 5 moderate (30-59), 2 severe (< 30) (Table 1).",
    notes = "Plasma sampled pre-dose and 1, 2, 4, 7, 12 and 24 h after the dose; UPLC-MS/MS assay, calibration range 25-2500 ng/mL for tegafur. NONMEM 7.2; 5-FU, gimeracil (CDHP) and tegafur were each fitted with a separate one-compartment first-order-absorption model (ADVAN2 TRANS2, no lag time)."
  )

  ini({
    # Structural parameters -- Supplementary Table S1, FT rows (units L/h and
    # L). Table 2's unit headers read L/h/m^2 and L/m^2 for every compound,
    # but tegafur has no BSA term; Table S1 is used for the units.
    lka <- log(1.46); label("First-order absorption rate constant Ka (1/h)") # Table 2 / Table S1: Ka 1.46 1/h (SE 0.234)
    lcl <- log(2.89); label("Apparent clearance CL/F (L/h)") # Table S1: CL/F 2.89 L/h (SE 0.350); Table 2 2.89
    lvc <- log(44.9); label("Apparent volume of distribution V/F (L)") # Table S1: V/F 44.9 L (SE 3.01); Table 2 44.9

    # Inter-individual variability -- Supplementary Table S1 omega^2 values
    # (log-normal). Table 2 prints them as sqrt(omega^2) x 100: 121%, 23.6%, 41.8%.
    etalka ~ 1.46 # Table S1: omega^2(Ka) 1.46 (SE 0.319); Table 2 IIV 121%
    etalcl ~ 0.175 # Table S1: omega^2(CL/F) 0.175 (SE 0.0775); Table 2 IIV 41.8%
    etalvc ~ 0.0558 # Table S1: omega^2(V/F) 0.0558 (SE 0.0214); Table 2 IIV 23.6%

    # Residual error -- exponential, C = Cpred x exp(eps) (Methods, PPK analysis).
    expSd <- 0.127; label("Exponential residual error; SD on the log scale (unitless)") # Table 2: residual variability 12.7%
  })

  model({
    # 1. Individual parameters
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. ODE system
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Observation and error: mg / L x 1000 = ng/mL
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
