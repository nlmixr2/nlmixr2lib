vanDijkman_2019_dexmedetomidine <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous dexmedetomidine in",
    "mechanically ventilated preterm and term neonates (van Dijkman 2019,",
    "final adjusted model refitted to all 17 neonates, Table 3 'Population",
    "estimate (adjusted)' and Supplement Figure S6). Structure adapted from",
    "Potts 2009: allometric weight scaling standardised to 70 kg (fixed",
    "exponents 0.75 on CL and Q, 1 on V1 and V2) and a sigmoidal",
    "postmenstrual-age maturation of CL with TM50 = 33.7 weeks and Hill =",
    "3.08. Standardised clearance (42.1 L/h, Potts 2009) and central volume",
    "(80.4 L, pilot estimate) are fixed. The paper prints no between-subject",
    "or residual variability for this refit, so the pilot-cohort values",
    "(exponential IIV on CL, V1, Q, V2; proportional residual error) are",
    "carried over as fixed. The 6-neonate pilot fit is",
    "vanDijkman_2019_dexmedetomidine_pilot."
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
        "Pilot cohort 2.25-4.1 kg; extension cohort mean 2.8 kg (2.2-3.8)."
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
        "weeks). Pilot cohort 34-44 weeks; extension cohort mean 36.2 weeks",
        "(34-40)."
      ),
      source_name = "PMA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 17,
    n_studies = 1,
    age_range = paste(
      "Postmenstrual age 34-44 weeks (pilot 34-44, extension 34-40, mean",
      "36.2); pilot gestational age 34-40 weeks and postnatal age 0-23 days"
    ),
    weight_range = "2.2-4.1 kg (pilot 2.25-4.1 kg; extension mean 2.8 kg, 2.2-3.8)",
    race_ethnicity = "Pilot cohort Caucasian (100%); extension cohort not reported",
    disease_state = "Mechanically ventilated preterm and term neonates needing analgosedation",
    dose_range = paste(
      "Pilot (n = 6): continuous IV infusion of 0.3 ug/kg/h for up to 24 h,",
      "no loading dose. Extension (n = 11): a loading dose and a continuous",
      "infusion (raised to 0.4 ug/kg/h) titrated to clinical effect; the",
      "loading-dose amount is not printed."
    ),
    regions = "Belgium (Ghent, Bruges, Leuven)",
    notes = paste(
      "Pilot (6) plus extension (11) neonates of the same first-in-neonate",
      "study. The pilot-refined model underpredicted clearance in the",
      "extension cohort by 26.6% (Supplement Figure S5); this refit to all 17",
      "removed the bias (Supplement Section 3.3, Figure S6). Methods says 10",
      "extension neonates; Results and the Supplement say 11 (17 in total)."
    )
  )

  ini({
    # Table 3 'Population estimate (adjusted)' column (all 17 neonates).
    # Standardised (70 kg) values; CLstd is the fully mature clearance.
    lcl <- fixed(log(42.1)); label("Mature clearance standardised to 70 kg, CLstd (L/h)") # Table 3 adjusted 'CLstd (L/h)' = 42.1, footnote 1 'fixed to the published literature value'
    lvc <- fixed(log(80.4)); label("Central volume standardised to 70 kg, V1std (L)") # Table 3 adjusted 'V1std (L)' = 80.4; Supplement 3.3 'required us to fix the estimates of the central volume'
    lq <- log(64.1); label("Intercompartmental clearance standardised to 70 kg, Qstd (L/h)") # Table 3 adjusted 'Qstd (L/h)' = 64.1
    lvp <- log(150); label("Peripheral volume standardised to 70 kg, V2std (L)") # Table 3 adjusted 'V2std (L)' = 150
    ltmat50 <- log(33.7); label("Postmenstrual age at 50% CL maturation, TM50 (week)") # Table 3 adjusted 'TM50 (week)' = 33.7
    lhill_mat <- log(3.08); label("Hill coefficient of the CL maturation function, N (unitless)") # Table 3 adjusted 'N' = 3.08

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL and Q (unitless)") # Methods 'Initial dose selection' and Equations 1, 3: fixed exponent 0.75 on clearance parameters
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on V1 and V2 (unitless)") # Methods 'Initial dose selection' and Equations 2, 4: exponent 1 on volumes

    # No BSV or residual error is printed for the adjusted refit; the pilot
    # values from the same Table 3 are carried over and fixed (Equation 5,
    # omega^2 = log(CV^2 + 1)).
    etalcl ~ fixed(0.05555) # carried from pilot fit: Table 3 'BSV (%)' CLstd = 23.9 -> log(0.239^2 + 1)
    etalvc ~ fixed(0.39221) # carried from pilot fit: Table 3 'BSV (%)' V1std = 69.3 -> log(0.693^2 + 1)
    etalq ~ fixed(0.69215) # carried from pilot fit: Table 3 'BSV (%)' Qstd = 99.9 -> log(0.999^2 + 1)
    etalvp ~ fixed(0.08453) # carried from pilot fit: Table 3 'BSV (%)' V2std = 29.7 -> log(0.297^2 + 1)

    propSd <- fixed(0.199); label("Proportional residual error (fraction)") # carried from pilot fit: Table 3 footnote 'residual variability (sigma^2) was estimated at 19.9%'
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
