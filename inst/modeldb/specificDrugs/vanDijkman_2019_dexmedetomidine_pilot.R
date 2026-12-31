vanDijkman_2019_dexmedetomidine_pilot <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous dexmedetomidine in",
    "mechanically ventilated term and near-term neonates (van Dijkman 2019,",
    "pilot cohort, n = 6, Table 3 'Population estimate'). Structure adapted",
    "from Potts 2009: allometric weight scaling standardised to 70 kg (fixed",
    "exponents 0.75 on CL and Q, 1 on V1 and V2) and a sigmoidal",
    "postmenstrual-age maturation of CL with TM50 = 36.4 weeks and Hill = 7.57",
    "re-estimated while the standardised clearance was held at the Potts 2009",
    "value of 42.1 L/h. Exponential inter-individual variability on CL, V1, Q",
    "and V2; proportional residual error. The model refitted to all 17",
    "neonates is vanDijkman_2019_dexmedetomidine."
  )
  reference <- paste(
    "van Dijkman SC, De Cock PAJG, Smets K, Decaluwe W, Smits A, Allegaert K,",
    "Vande Walle J, De Paepe P, Della Pasqua O. Dose rationale and",
    "pharmacokinetics of dexmedetomidine in mechanically ventilated",
    "new-borns: impact of design optimisation. Eur J Clin Pharmacol.",
    "2019;75(10):1393-1404. doi:10.1007/s00228-019-02708-y"
  )
  vignette <- "vanDijkman_2019_dexmedetomidine"
  # Dose in ug and time in hours, so an infusion of R ug/kg/h enters as a rate
  # of R * WT ug/h; ug / L = ug/L.
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")

  compartmentData <- list(
    central = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of all disposition parameters standardised to",
        "70 kg (Equations 1-4): exponent 0.75 on CL and Q, 1 on V1 and V2.",
        "Pilot cohort 2.25-4.1 kg (Results 'Pilot clinical trial')."
      ),
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age at birth plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the sigmoidal maturation of CL, PMA^N / (TM50^N + PMA^N)",
        "(Equation 1). Declared in weeks, as the paper states it (TM50 in",
        "weeks). Pilot cohort 34-44 weeks."
      ),
      source_name = "PMA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6,
    n_studies = 1,
    n_observations = 45,
    age_range = paste(
      "Postmenstrual age 34-44 weeks; gestational age 34-40 weeks; postnatal",
      "age 0-23 days"
    ),
    weight_range = "2.25-4.1 kg (birth weight 1.9-4.3 kg)",
    sex_female_pct = 50,
    race_ethnicity = "Caucasian (100%)",
    disease_state = paste(
      "Mechanically ventilated neonates needing analgosedation: respiratory",
      "distress syndrome (3), hernia diaphragmatica (1), oesophageal atresia",
      "repair (1), respiratory syncytial virus infection (1)"
    ),
    dose_range = paste(
      "Continuous IV infusion of 0.3 ug/kg/h for up to 24 h, no loading dose",
      "(one infusion halved at 17 h after a bradycardia episode)"
    ),
    regions = "Belgium (Ghent, Bruges, Leuven)",
    notes = paste(
      "Pilot phase of a first-in-neonate study; arterial sampling at optimised",
      "times (Table 1, 7 samples plus pre-dose per neonate up to 48 h after",
      "the start of the infusion). Fitted in NONMEM 7.3. Demographics from",
      "Results 'Pilot clinical trial'."
    )
  )

  ini({
    # Table 3 'Population estimate' column (pilot cohort, n = 6). Standardised
    # (70 kg) values; CLstd is the fully mature clearance.
    lcl <- fixed(log(42.1)); label("Mature clearance standardised to 70 kg, CLstd (L/h)") # Table 3 'CLstd (L/h)' = 42.1, footnote 1 'fixed to the published literature value'
    lvc <- log(80.4); label("Central volume standardised to 70 kg, V1std (L)") # Table 3 'V1std (L)' = 80.4 (RSE 30.3%)
    lq <- log(12.5); label("Intercompartmental clearance standardised to 70 kg, Qstd (L/h)") # Table 3 'Qstd (L/h)' = 12.5 (RSE 91.2%)
    lvp <- log(142); label("Peripheral volume standardised to 70 kg, V2std (L)") # Table 3 'V2std (L)' = 142 (RSE 33.2%)
    ltmat50 <- log(36.4); label("Postmenstrual age at 50% CL maturation, TM50 (week)") # Table 3 'TM50 (week)' = 36.4 (RSE 3.9%)
    lhill_mat <- log(7.57); label("Hill coefficient of the CL maturation function, N (unitless)") # Table 3 'N' = 7.57 (RSE 64.3%)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL and Q (unitless)") # Methods 'Initial dose selection' and Equations 1, 3: fixed exponent 0.75 on clearance parameters
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on V1 and V2 (unitless)") # Methods 'Initial dose selection' and Equations 2, 4: exponent 1 on volumes

    # Equation 5, exponential IIV; Table 3 'BSV (%)' is a CV relative to the
    # point estimate, converted with omega^2 = log(CV^2 + 1).
    etalcl ~ 0.05555 # Table 3 'BSV (%)' CLstd = 23.9 -> log(0.239^2 + 1)
    etalvc ~ 0.39221 # Table 3 'BSV (%)' V1std = 69.3 -> log(0.693^2 + 1)
    etalq ~ 0.69215 # Table 3 'BSV (%)' Qstd = 99.9 -> log(0.999^2 + 1)
    etalvp ~ 0.08453 # Table 3 'BSV (%)' V2std = 29.7 -> log(0.297^2 + 1)

    propSd <- 0.199; label("Proportional residual error (fraction)") # Table 3 footnote 'residual variability (sigma^2) was estimated at 19.9%'; Equation 6 proportional
  })
  model({
    # Equations 1-4 (Potts 2009 structure); Finf = 1 because no cardiac-surgery
    # patients were included.
    tmat50 <- exp(ltmat50)
    hill_mat <- exp(lhill_mat)
    fmat <- PAGE^hill_mat / (tmat50^hill_mat + PAGE^hill_mat)

    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * fmat
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq + etalq) * (WT / 70)^cov_wt_cl
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
