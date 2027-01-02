Salvaris_2022_busulfan <- function() {
  description <- "One-compartment population PK model for oral busulfan in adult allogeneic hematopoietic stem cell transplant patients receiving Bu/Cy conditioning, with first-order absorption, a priori allometric scaling of CL/F and V/F on adjusted body weight (ABW40, reference 70 kg), BSV on CL/F and ka, BOV on relative bioavailability across three sampled occasions, and additive residual error on log-transformed plasma concentrations (Salvaris 2022)."
  reference <- paste(
    "Salvaris R, Salman S, O'Halloran S, Joyce D, Mathew N, Cooney J,",
    "Wright M, Cannell P, Purtill D. Evaluating the Efficacy, Toxicity",
    "and Pharmacokinetic Profile of Oral Busulfan in Allogeneic Stem Cell",
    "Transplant Patients. Blood Cell Ther. 2022;5(2):61-68.",
    "doi:10.31547/bct-2021-019. PMID: 36710948. PMCID: PMC9870685.",
    sep = " "
  )
  vignette <- "Salvaris_2022_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    depot = list(
      analyte = "busulfan",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "busulfan",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    ABW = list(
      description = "Adjusted body weight with 40% correction factor (ABW40)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Computed as ABW40 = IBW + 0.4 * (TBW - IBW) (Methods 'Pharmacokinetic",
        "modeling' and Supplement p. 1, citing Green & Duffull 2004, ref. 13).",
        "Time-fixed. Reference weight is 70 kg (Supplement Table S2: 'liters/h",
        "per 70kg' and 'liters per 70kg'). Selected over TBW, IBW, ABW25, LBM,",
        "and NFW by largest OFV drop (-19.339) and reduction of BSV on V/F to ~0%",
        "(Supplement Table S1)."
      ),
      source_name = "ABW40"
    ),
    OCC = list(
      description = "Integer pharmacokinetic dosing/sampling occasion index (1, 2, or 3) for between-occasion variability on relative bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Three sampled occasions in the clinical PK subgroup (Supplement Table S2",
        "reports three shrinkage values for BOV in F: 1%, 14%, 46%): OCC = 1",
        "for Day 1 Dose 1 (intensive sampling 0.5-6 h), OCC = 2 for Day 3",
        "morning dose (4 h sample at 52 h), and OCC = 3 for Day 4 morning dose",
        "(4 h sample at 76 h). Single-occasion simulations use OCC = 1 throughout;",
        "multi-day Q6H courses may map Days 1-2 -> 1, Day 3 -> 2, Day 4 -> 3,",
        "or OCC = 0 to omit IOV."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight (TBW)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as an allometric size descriptor (Delta OFV = -14.642, BSV CL/F 15.7%, BSV V/F 8.1%; Supplement Table S1); not retained in the final model in favor of ABW40.",
      source_name = "TBW"
    ),
    IBW = list(
      description = "Ideal body weight (IBW)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as an allometric size descriptor (Delta OFV = -6.113, BSV CL/F 16.0%, BSV V/F 13.1%; Supplement Table S1); used upstream to derive ABW40 but not entered directly in the final model.",
      source_name = "IBW"
    ),
    LBM = list(
      description = "Lean body mass (LBM)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as an allometric size descriptor (Delta OFV = -18.588, BSV CL/F 14.8%, BSV V/F ~0%; Supplement Table S1, citing Green & Duffull 2004); not retained in the final model in favor of ABW40.",
      source_name = "LBM"
    ),
    FFM = list(
      description = "Fat-free mass (used in normal fat weight, NFW = FFM + FFAT * (TBW - FFM))",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened via normal fat weight (Delta OFV = -16.886, BSV CL/F 15.7%, BSV V/F 4.7%; Supplement p. 1 and Table S1); not retained in the final model.",
      source_name = "FFM"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "19-61 years",
    age_median = "47 years",
    sex_female_pct = 33.3,
    disease_state = "Adults undergoing myeloablative allogeneic hematopoietic stem cell transplantation with oral busulfan and IV cyclophosphamide (Bu/Cy) conditioning (9 AML [60%], 5 myelodysplasia [33%], 1 acute undifferentiated leukemia [7%]).",
    dose_range = "Oral liquid busulfan 1 mg/kg four times daily for 4 days (16 mg/kg total) with IV cyclophosphamide 120 mg/kg total; dosed by TBW in non-obese patients and adjusted to a BMI 27 kg/m^2 weight at physician discretion in obese patients (4/15 [27%] had BMI > 30 kg/m^2).",
    regions = "Australia (Royal Perth Hospital and Fiona Stanley Hospital, Western Australia)",
    trial_id = "ACTRN12616000709448",
    sampling = "Plasma busulfan by validated LC-MS/MS (linear 40-9,000 ug/L) at 0.5, 2.25, 3, 4, and 6 h after the first 6:00 am dose on Day 1, plus single samples 4 h after the 6:00 am morning dose on Days 3 and 4.",
    notes = "Baseline demographics from Salvaris 2022 Table 1 (PK subgroup n = 15, 10 male [67%] / 5 female [33%], 100% PBSC, enrolled Feb 2016-Jan 2017; overall clinical outcome cohort n = 69, median age 43 years, range 17-61, 44 male / 25 female). Body weight summary statistics were not tabulated."
  )

  ini({
    # Structural PK parameters at 70 kg ABW40 reference (Supplement Table S2)
    lka <- log(2.84)
    label("First-order absorption rate constant ka (1/h)") # Supplement Table S2 'ka (/h)' = 2.84 (bootstrap median 2.82 [1.89-4.6])
    lcl <- log(13.6)
    label("Apparent oral clearance CL/F at 70 kg ABW40 (L/h)") # Supplement Table S2 'CL/F (liters/h per 70kg)' = 13.6 (bootstrap median 13.5 [12.5-14.9])
    lvc <- log(48.3)
    label("Apparent central volume of distribution V/F at 70 kg ABW40 (L)") # Supplement Table S2 'V/F (liters per 70kg)' = 48.3 (bootstrap median 48.2 [44.6-52.2])
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability F (fraction)") # Supplement Table S2 'Bioavailability' = 1 FIXED

    # A priori allometric scaling exponents on ABW40 (Supplement p. 1).
    # Supplement p. 1 prose transposes the order ('coefficients of 1 and 3/4
    # for clearance and volume parameters, respectively'), whereas Figure 2 and
    # Supplement Table S3 confirm the canonical exponents (0.75 on CL/F, 1 on V/F):
    # under 1 mg/kg ABW40 dosing, an exponent of 1 on CL/F would cancel ABW40
    # and yield flat AUC across BMI 15-40, contradicting the monotonic rise in
    # Figure 2 and Table S3.
    cov_abw_cl <- fixed(0.75)
    label("Allometric exponent of ABW40 on CL/F (unitless)") # Supplement p. 1 a priori allometric scaling; confirmed by Figure 2 and Table S3
    cov_abw_vc <- fixed(1)
    label("Allometric exponent of ABW40 on V/F (unitless)") # Supplement p. 1 a priori allometric scaling; confirmed by Figure 2 and Table S3

    # Between-subject variability (Supplement Table S2).
    # Table S2 footnote states: 'IIV and RV are presented as 100% x sqrt(variance estimate)',
    # so omega^2 = (pct / 100)^2 directly. BSV on V/F dropped to ~0% with ABW40
    # and was omitted from the final model (Supplement p. 2).
    etalcl ~ 0.0225 # Supplement Table S2 'BSV in CL/F' = 15% (shrinkage 6%, bootstrap 14 [5-20]); 0.15^2 = 0.0225
    etalka ~ 0.5184 # Supplement Table S2 'BSV in ka' = 72% (shrinkage 13%, bootstrap 70 [43-105]); 0.72^2 = 0.5184

    # Between-occasion variability on relative bioavailability F across the
    # three sampled occasions (Day 1, Day 3, Day 4; Supplement Table S2
    # shrinkage 1%, 14%, 46%), sharing one estimated variance (NONMEM SAME).
    etaiov_fdepot_1 ~ 0.0225 # Supplement Table S2 'BOV in F' = 15% (shrinkage 1, 14, 46%, bootstrap 15 [10-20]); 0.15^2 = 0.0225
    etaiov_fdepot_2 ~ fixed(0.0225) # Supplement Table S2 'BOV in F' = 15%; shared variance across occasions
    etaiov_fdepot_3 ~ fixed(0.0225) # Supplement Table S2 'BOV in F' = 15%; shared variance across occasions

    # Residual variability: additive on log-transformed concentrations (LTBS),
    # Supplement p. 1 and Table S2 'RV (%)' = 7 (bootstrap 7 [6-9]);
    # SD = sqrt(variance estimate) = 0.07.
    expSd <- 0.07
    label("Additive residual SD on log-transformed concentration (unitless)") # Supplement Table S2 'RV (%)' = 7 (bootstrap 7 [6-9])
  })

  model({
    # 1. Derived terms: allometric scaling on ABW40 (70 kg reference) and BOV on F
    abw_ratio <- ABW / 70
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 + oc3 * etaiov_fdepot_3

    # 2. Individual PK parameters
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * abw_ratio^cov_abw_cl
    vc <- exp(lvc) * abw_ratio^cov_abw_vc
    fdepot <- exp(lfdepot + iov_fdepot)

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system (amounts in mg, time in h)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 5. Relative bioavailability applied to oral depot
    f(depot) <- fdepot

    # 6. Plasma concentration (mg/L * 1000 = ug/L) and log-additive residual error
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
