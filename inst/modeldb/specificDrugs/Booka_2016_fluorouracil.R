Booka_2016_fluorouracil <- function() {
  description <- "One-compartment population PK model with first-order absorption for fluorouracil (5-FU) formed from tegafur after a single oral dose of S-1 (tegafur / gimeracil / oteracil) in Japanese adults with solid tumours and creatinine clearance 15.9-108.8 mL/min (Booka 2016). The model input is the S-1 dose expressed as tegafur (mg), so CL/F and V/F are apparent values per mg of tegafur. CL/F is linear in Cockcroft-Gault creatinine clearance and proportional to body surface area; V/F is proportional to body surface area. This CL/F is the basis of the paper's renal-function S-1 dosage formula, dose = target AUC x (21.9 + 0.375 x CLcr) x BSA."
  reference <- paste(
    "Booka E, Imamura CK, Takeuchi H, Hamamoto Y, Gomi D, Mizukami T,",
    "Ichiyama T, Tateishi K, Takahashi T, Kawakubo H, Soejima K, Boku N,",
    "Tanigawara Y, Kitagawa Y. Development of an S-1 dosage formula based",
    "on renal function by a prospective pharmacokinetic study. Gastric",
    "Cancer. 2016;19:876-886.",
    "doi:10.1007/s10120-015-0536-6 (PMCID PMC4906077).",
    "Parameter estimates are from Table 2 and Supplementary Table S1",
    "(final estimates, original data set). Companion models from the same",
    "paper: modellib('Booka_2016_gimeracil') and modellib('Booka_2016_tegafur').",
    sep = " "
  )
  vignette <- "Booka_2016_S1_renal_function"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance estimated by the Cockcroft-Gault equation, raw mL/min (NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL/F linearly through the origin (no centring): CL/F = (21.9 + 0.375 x CLcr) x BSA. Observed range 15.9-108.8 mL/min (Table 1); the paper notes the formula was derived only within this range. The paper cites Cockcroft and Gault (reference 15) without stating which body weight was used inside the equation.",
      source_name = "CLcr"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Multiplies the whole CL/F expression and V/F (per-m^2 parameters x BSA). Observed range 1.180-2.020 m^2, mean 1.626 m^2 (Table 1). The BSA formula is not stated in the paper.",
      source_name = "BSA"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tegafur", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fluorouracil", units = "mg", specimen = "plasma", verified = TRUE)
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
    notes = "Plasma sampled pre-dose and 1, 2, 4, 7, 12 and 24 h after the dose; UPLC-MS/MS assay, calibration range 5-500 ng/mL for 5-FU. NONMEM 7.2; 5-FU, gimeracil (CDHP) and tegafur were each fitted with a separate one-compartment first-order-absorption model (ADVAN2 TRANS2, no lag time). Age, sex and gastrectomy were tested and not retained."
  )

  ini({
    # Structural parameters -- Table 2 and Supplementary Table S1, 5-FU rows.
    # Supplementary Table S1 gives CL/F (L/h/m^2) = THETA(1) + THETA(2) x CLcr;
    # Table 2 and Eq. 1 multiply it by BSA to give CL/F in L/h.
    lka <- log(0.551); label("First-order absorption rate constant Ka (1/h)") # Table 2 / Table S1: Ka 0.551 1/h (SE 0.0499)
    lcl_nonrenal <- log(21.9); label("CLcr-independent (intercept) arm of CL/F per m^2 BSA (L/h/m^2)") # Table S1: THETA(1) 21.9 (SE 3.28); Table 2 / Eq. 1 intercept 21.9
    cov_crcl_cl_renal <- 0.375; label("Slope of CL/F per m^2 BSA on Cockcroft-Gault CLcr (L/h/m^2/(mL/min))") # Table S1: THETA(2) 0.375 (SE 0.0775); Table 2 / Eq. 1 slope 0.375
    lvc <- log(362); label("Apparent volume of distribution V/F per m^2 BSA (L/m^2)") # Table 2 / Table S1: V/F 362 x BSA L (SE 45.5)

    # Inter-individual variability -- Supplementary Table S1 omega^2 values
    # (log-normal, theta_j = theta x exp(eta_j)). Table 2 prints them as
    # sqrt(omega^2) x 100: 202%, 87.7%, 27.5%.
    etalka ~ 4.09 # Table S1: omega^2(Ka) 4.09 (SE 1.66); Table 2 IIV 202%
    etalcl ~ 0.0759 # Table S1: omega^2(CL/F) 0.0759 (SE 0.0267); Table 2 IIV 27.5%
    etalvc ~ 0.768 # Table S1: omega^2(V/F) 0.768 (SE 0.504); Table 2 IIV 87.7%

    # Residual error -- exponential, C = Cpred x exp(eps) (Methods, PPK analysis).
    expSd <- 0.379; label("Exponential residual error; SD on the log scale (unitless)") # Table 2: residual variability 37.9%
  })

  model({
    # 1. Individual parameters (apparent, per mg of tegafur dosed)
    ka <- exp(lka + etalka)
    cl <- (exp(lcl_nonrenal) + cov_crcl_cl_renal * CRCL) * BSA * exp(etalcl)
    vc <- exp(lvc + etalvc) * BSA

    # 2. Micro-constant
    kel <- cl / vc

    # 3. ODE system: the S-1 dose (mg tegafur) enters depot; the central
    #    state is the apparent 5-FU amount in tegafur-dose units.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Observation and error: mg / L x 1000 = ng/mL
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
