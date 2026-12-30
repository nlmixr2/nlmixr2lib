Badawi_2024_venetoclax <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption and",
    "first-order elimination for oral venetoclax given with carfilzomib and",
    "dexamethasone (VenKd) to adults with relapsed/refractory multiple",
    "myeloma (phase 2 study NCT02899052; 80 patients regardless of t(11;14)",
    "status). The legacy venetoclax population PK model (Jones 2016) supplied",
    "the structure and NONMEM priors, and every parameter was re-estimated",
    "on the study data. CL/F is lowered by moderate and strong CYP3A",
    "inhibitors, OATP1B3 inhibitors and dexamethasone coadministration and",
    "scales with body weight (power, assumed 70 kg reference); V2/F is",
    "higher in patients than in healthy volunteers and lower in women.",
    "Relative bioavailability is 1.24-fold higher for a fed dose of",
    "unrecorded meal type than for the low-fat-meal reference and follows a",
    "power function of the dose (reference 400 mg). Log-normal IIV on CL/F,",
    "V2/F and F1; combined proportional and additive residual error. Seven",
    "companion exposure-response logistic models and one Cox model in the",
    "Badawi_2024_venetoclax_* family take the steady-state nominal-dose AUC",
    "derived from this model as an input column."
  )
  reference <- paste(
    "Badawi MA, Engelhardt B, Dobkowska E, Deng R, Kaufman JL, Menon R,",
    "Salem AH. Exposure-response relationships of venetoclax in combination",
    "with carfilzomib and dexamethasone in relapsed/refractory t(11;14)",
    "multiple myeloma patients. Invest New Drugs. 2024;42(6):635-643.",
    "doi:10.1007/s10637-024-01471-x. Parameter values from Supplementary",
    "Table S1; the legacy model is Jones AK et al., AAPS J",
    "2016;18(5):1192-1202, doi:10.1208/s12248-016-9927-9.",
    sep = " "
  )
  vignette <- "Badawi_2024_venetoclax"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mg/L (= ug/mL)"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table S1 'theta CL/F,weight' = 0.214 (RSE 21.2%), a new covariate",
        "relative to the legacy model. Neither the functional form nor the",
        "reference weight is printed (the Table S1 footnotes that would",
        "define them are not reproduced in the supplement) and the paper",
        "reports no body-weight summary. Encoded as the power function",
        "(WT / 70)^0.214 with an assumed 70 kg reference. Baseline weight is",
        "assumed."
      ),
      source_name = "weight"
    ),
    DOSE = list(
      description = "Administered venetoclax dose (mg) of the current dose record.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (a) of the DOSE register entry: drives the dose",
        "nonlinearity on relative bioavailability, F1 x (DOSE / 400)^-0.192",
        "(Table S1 'Dose nonlinearity (exponential)' = -0.192; legacy",
        "model -0.180). The power form with a 400 mg reference is the form",
        "of the legacy model; the Table S1 footnote that defines it is not",
        "reproduced. Supply it on dose records and on observation records.",
        "Study doses were 400 or 800 mg once daily."
      ),
      source_name = "Dose"
    ),
    FED_LOWFAT = list(
      description = "Low-fat-meal indicator for the dose record: 1 = dosed after a low-fat meal, 0 = dosed with food of unrecorded meal type.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (low-fat meal; the bioavailability reference of the legacy model, F1 factor 1)",
      notes = paste(
        "Table S1 'theta F1,fed' = 1.24 (legacy model 1.23): F1 is 1.24-fold",
        "higher for a fed dose whose meal type was not recorded than for the",
        "low-fat-meal reference, applied as 1.24^(1 - FED_LOWFAT). Table S1",
        "prints no fasting, moderate-fat or high-fat factor, so this model",
        "covers doses taken with food only. Use FED_LOWFAT = 1 to reproduce",
        "the AUCss values the source reports for 400 mg (1.19) and 800 mg",
        "(2.00) ug*day/mL (Figures 2 and 4), which equal the typical-value",
        "AUC with F1 = 1."
      ),
      source_name = "fed"
    ),
    CONMED_CYP3A4_INH_STRONG = list(
      description = "Strong CYP3A inhibitor coadministered: 1 = yes.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no strong CYP3A inhibitor)",
      notes = "Table S1 'theta CL/F,strong CYP3A inhibitor' = 0.197 (multiplicative on CL/F). Mutually exclusive with CONMED_CYP3A4_INH_MOD.",
      source_name = "strong CYP3A inhibitor"
    ),
    CONMED_CYP3A4_INH_MOD = list(
      description = "Moderate (but no strong) CYP3A inhibitor coadministered: 1 = yes.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no moderate or strong CYP3A inhibitor)",
      notes = "Table S1 'theta CL/F,moderate CYP3A inhibitor' = 0.868 (multiplicative on CL/F).",
      source_name = "moderate CYP3A inhibitor"
    ),
    CONMED_OATP1B_INH = list(
      description = "OATP1B3 inhibitor coadministered: 1 = yes.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no OATP inhibitor)",
      notes = paste(
        "Table S1 'theta CL/F,OATP inhibitor' = 0.856 (multiplicative on",
        "CL/F). The legacy model flags OATP1B3 inhibitors; the register",
        "entry covers OATP1B1 and OATP1B3 jointly."
      ),
      source_name = "OATP inhibitor"
    ),
    CONMED_DEXAMETHASONE = list(
      description = "Dexamethasone coadministered with venetoclax: 1 = yes.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no dexamethasone, as in the legacy-model studies)",
      notes = paste(
        "Table S1 'theta CL/F,Dexamethasone' = 0.72 (RSE 6.16%), a new",
        "covariate relative to the legacy model, applied multiplicatively",
        "on CL/F. Every VenKd patient received dexamethasone as part of the",
        "anti-myeloma regimen (40 mg on days 1, 8, 15 and 22, or 20 mg on",
        "days 1, 2, 8, 9, 15, 16, 22 and 23 of 28-day cycles), so set",
        "CONMED_DEXAMETHASONE = 1 for the whole treatment period. The",
        "multiplicative form is confirmed by the source's 400 mg median",
        "AUCss: 400 / (467 x 0.72) = 1.19 ug*day/mL (Figure 2)."
      ),
      source_name = "Dexamethasone"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-volunteer indicator: 1 = healthy volunteer, 0 = patient.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (healthy volunteer is the V2/F reference of the legacy model)",
      notes = paste(
        "Table S1 'theta V2/F,patient' = 1.86 (legacy 1.71): V2/F is",
        "1.86-fold higher in patients than in healthy volunteers, applied as",
        "1.86^(1 - DIS_HEALTHY). Every patient in this study has",
        "DIS_HEALTHY = 0."
      ),
      source_name = "patient"
    ),
    SEXF = list(
      description = "Sex: 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Table S1 'theta V2/F,Sex' = 0.77 (legacy 0.680), multiplicative on V2/F for women. 29 of 80 PK patients (36%) were female (Table 1).",
      source_name = "Sex"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "venetoclax", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "venetoclax", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "venetoclax", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 80L,
    n_studies = 1L,
    age_range = "37-84 years (mean 66)",
    weight_range = "not reported",
    sex_female_pct = 36,
    race_ethnicity = c(White = 83, Black = 17),
    disease_state = paste(
      "Relapsed/refractory multiple myeloma, all patients receiving VenKd",
      "with at least one measurable venetoclax concentration, regardless of",
      "t(11;14) status. Prior therapies 1 / 2-3 / >= 4: 53 / 40 / 8%. ISS",
      "stage 1 / 2 / 3 / missing: 34 / 31 / 32 / 3%. Immunomodulatory-drug",
      "resistant 71%; proteasome-inhibitor resistant 59%."
    ),
    dose_range = paste(
      "Venetoclax 400 or 800 mg orally once daily with carfilzomib (27, 56",
      "or 70 mg/m2 IV) and dexamethasone (40 mg weekly or 20 mg twice",
      "weekly) in 28-day cycles."
    ),
    regions = "Not reported (multicentre phase 2 study NCT02899052)",
    notes = paste(
      "Demographics from Badawi 2024 Table 1 (population PK column).",
      "Intensive PK on Cycle 1 Days 1 and 15 in Part 1, then predose",
      "samples; sparse sampling in Parts 2-4. LLOQ 2.05 ng/mL; samples below",
      "the LLOQ were excluded."
    )
  )

  ini({
    # Badawi 2024 Supplementary Table S1, 'Estimate' column. Every parameter
    # was re-estimated with the legacy model (Jones 2016) as NONMEM priors.
    # Time in day, dose in mg, concentration in mg/L.
    lcl <- log(467); label("Apparent clearance CL/F (L/day)") # Table S1 'CL/F (L/day)' = 467 (RSE 3.17%)
    lvc <- log(113); label("Apparent central volume of distribution V2/F (L)") # Table S1 'V2/F (L)' = 113 (RSE 13.37%)
    lq <- log(101); label("Apparent intercompartmental clearance Q/F (L/day)") # Table S1 'Q/F (L/day)' = 101 (RSE 4.67%)
    lvp <- log(121); label("Apparent peripheral volume of distribution V3/F (L)") # Table S1 'V3/F (L)' = 121 (RSE 3.39%)
    lka <- log(3.75); label("First-order absorption rate constant ka (1/day)") # Table S1 'Ka (1/day)' = 3.75 (RSE 3.67%)
    lfdepot <- fixed(log(1)); label("Relative bioavailability F1 at the reference condition: low-fat meal, 400 mg (unitless)") # Table S1 'F1' = 1 (fixed)

    # Covariate effects on CL/F
    cov_conmed_cyp3a4_inh_mod_cl <- 0.868; label("Multiplicative factor on CL/F with a moderate CYP3A inhibitor (unitless)") # Table S1 'theta CL/F,moderate CYP3A inhibitor' = 0.868
    cov_conmed_cyp3a4_inh_strong_cl <- 0.197; label("Multiplicative factor on CL/F with a strong CYP3A inhibitor (unitless)") # Table S1 'theta CL/F,strong CYP3A inhibitor' = 0.197
    cov_conmed_oatp1b_inh_cl <- 0.856; label("Multiplicative factor on CL/F with an OATP inhibitor (unitless)") # Table S1 'theta CL/F,OATP inhibitor' = 0.856
    cov_conmed_dexamethasone_cl <- 0.72; label("Multiplicative factor on CL/F with dexamethasone coadministration (unitless)") # Table S1 'theta CL/F,Dexamethasone' = 0.72
    cov_wt_cl <- 0.214; label("Power exponent of (WT / 70 kg) on CL/F (unitless)") # Table S1 'theta CL/F,weight' = 0.214; power form and 70 kg reference assumed (not printed)

    # Covariate effects on V2/F
    cov_sexf_vc <- 0.77; label("Multiplicative factor on V2/F for women (unitless)") # Table S1 'theta V2/F,Sex' = 0.77
    cov_dis_patient_vc <- 1.86; label("Multiplicative factor on V2/F for patients vs healthy volunteers (unitless)") # Table S1 'theta V2/F,patient' = 1.86

    # Food and dose effects on F1 (reference: low-fat meal, 400 mg)
    cov_fed_fdepot <- 1.24; label("Multiplicative factor on F1 when fed with the meal type unrecorded vs a low-fat meal (unitless)") # Table S1 'theta F1,fed' = 1.24
    cov_dose_fdepot <- -0.192; label("Power exponent of (DOSE / 400 mg) on F1 (unitless)") # Table S1 'Dose nonlinearity (exponential)' = -0.192; power form of the legacy model

    # Inter-individual variances (log-normal); no covariances are reported
    etalcl ~ 0.163 # Table S1 IIV 'CL/F' = 0.163 (42%CV)
    etalvc ~ 0.266 # Table S1 IIV 'V2/F' = 0.266 (55.2%CV)
    etalfdepot ~ 0.101 # Table S1 IIV 'F1' = 0.101 (32.6%CV)

    # Residual error: Table S1 prints variances; SD = sqrt(variance)
    propSd <- sqrt(0.26); label("Proportional residual SD (fraction)") # Table S1 'sigma1^2 (Proportional)' = 0.26
    addSd <- sqrt(3.15e-7); label("Additive residual SD (mg/L)") # Table S1 'sigma2^2 (Additive)' = 3.15 x 10^-7
  })

  model({
    cl <- exp(lcl + etalcl) *
      (WT / 70)^cov_wt_cl *
      cov_conmed_cyp3a4_inh_strong_cl^CONMED_CYP3A4_INH_STRONG *
      cov_conmed_cyp3a4_inh_mod_cl^CONMED_CYP3A4_INH_MOD *
      cov_conmed_oatp1b_inh_cl^CONMED_OATP1B_INH *
      cov_conmed_dexamethasone_cl^CONMED_DEXAMETHASONE
    vc <- exp(lvc + etalvc) *
      cov_dis_patient_vc^(1 - DIS_HEALTHY) *
      cov_sexf_vc^SEXF
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka)

    # Low-fat meal is the F1 reference; a fed dose of unrecorded meal type
    # has F1 x 1.24.
    fdepot <- exp(lfdepot + etalfdepot) *
      cov_fed_fdepot^(1 - FED_LOWFAT) *
      (DOSE / 400)^cov_dose_fdepot

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
