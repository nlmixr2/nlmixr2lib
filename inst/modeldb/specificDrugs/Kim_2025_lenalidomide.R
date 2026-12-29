Kim_2025_lenalidomide <- function() {
  description <- paste(
    "Two-compartment oral population PK model with time-dependent first-order",
    "absorption (sigmoidal Emax function of time), first-order elimination,",
    "and linear plasma protein binding (Fu = 61.1%) for lenalidomide in Korean",
    "adults with multiple myeloma and chronic kidney disease (Kim 2025, PAGE 33",
    "Abstr 11504). Structural parameters are apparent unbound parameters:",
    "CL/F depends on Cockcroft-Gault CRCL (linear, centred at 37.2 mL/min) and",
    "body surface area (fixed-exponent allometry, 0.75, centred at 1.64 m^2);",
    "Vc/F depends on BSA (fixed-exponent allometry, 1.0). Total concentration",
    "is unbound concentration divided by Fu. Unreported IIV and residual-error",
    "magnitudes are encoded as fixed(0). Distinct from the later model in",
    "Kim_2026_lenalidomide (fixed Ka 1.16 1/h, CKD-EPI eGFR and BSA covariates)."
  )
  reference <- paste(
    "Kim H, Han S, Han S, Choi S, Park SS, Kim D, Kim HS, Yang S, Chung EK.",
    "Population Pharmacokinetic Modeling and Covariate Analysis of Lenalidomide",
    "in Renally Impaired Patients with Multiple Myeloma.",
    "PAGE 33 (2025) Abstr 11504 [www.page-meeting.org/?abstract=11504]."
  )
  vignette <- "Kim_2025_lenalidomide"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "lenalidomide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lenalidomide unbound", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lenalidomide unbound", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault equation (raw, not BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject (baseline). Enters apparent unbound CL/F as the",
        "linear factor (1 + cov_crcl_cl * (CRCL - 37.2)) (PAGE 33 Abstr 11504",
        "Results final equation). Cockcroft-Gault estimation is confirmed in",
        "the companion PAGE 2025 poster Methods. The linear factor remains",
        "strictly positive for all CRCL >= 0 (value 0.353 at CRCL = 0 mL/min)."
      ),
      source_name = "CRCL"
    ),
    BSA = list(
      description = "Body surface area (method unspecified in abstract; Du Bois consistent with cohort height/weight)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject (baseline). Enters apparent unbound CL/F as",
        "(BSA / 1.64)^0.75 and apparent central unbound volume Vc/F as",
        "(BSA / 1.64)^1 (PAGE 33 Abstr 11504 Results final equations).",
        "Reference 1.64 m^2 matches the cohort median in companion poster Table 1",
        "(range 1.41-2.01 m^2)."
      ),
      source_name = "BSA"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in covariate analysis (demographics); not retained. Cohort 12 of 30 (40%) male (abstract Results; poster Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened; not retained. Cohort median 67.5 years (range 47-84) (poster Table 1)."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened; BSA was used for allometric scaling instead. Cohort median 62 kg (range 46.7-86) (poster Table 1)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened; not retained directly (enters via BSA). Cohort median 161.7 cm (range 140-179) (poster Table 1)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened; not retained. Cohort median 23.15 kg/m^2 (range 18.1-32.6) (poster Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; not retained directly (enters via Cockcroft-Gault CRCL). Poster Table 1 prints SCR median 1.57 (range 0.7-5.9) with header typo g/dL."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; not retained. Cohort median 0.2 mg/dL (range 0-11.7) (poster Table 1)."
    ),
    PLT = list(
      description = "Platelet count",
      units = "10^9/L",
      type = "continuous",
      notes = "Screened (hematological parameters); not retained. Cohort median 171 (range 39-381) (poster Table 1)."
    ),
    WBC = list(
      description = "White blood cell count",
      units = "10^9/L",
      type = "continuous",
      notes = "Screened (hematological parameters); not retained. Cohort median 5.4 (range 2.8-8.4) (poster Table 1)."
    ),
    NEUT = list(
      description = "Absolute neutrophil count",
      units = "10^9/L",
      type = "continuous",
      notes = "Screened (hematological parameters); not retained. Cohort median 2.95 (range 1.4-6.1) (poster Table 1)."
    ),
    TPRO = list(
      description = "Total serum protein",
      units = "g/dL",
      type = "continuous",
      notes = "Screened; not retained. Cohort median 6.9 g/dL (range 5.3-9.3) (poster Table 1, labelled PTN)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened (liver function markers); not retained. Cohort median 24.5 U/L (range 2-65) (poster Table 1)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened (liver function markers); not retained in the abstract model (later retained in the companion poster model). Cohort median 23.5 U/L (range 5-96) (poster Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    n_observations = "360 plasma concentrations (total and unbound)",
    age_range = "47-84 years",
    age_median = "67.5 years",
    weight_range = "46.7-86 kg",
    weight_median = "62 kg",
    bsa_range = "1.41-2.01 m^2",
    bsa_median = "1.64 m^2",
    sex_female_pct = 60,
    race_ethnicity = c(Korean = 100),
    disease_state = "Multiple myeloma with chronic kidney disease treated with lenalidomide as maintenance regimen.",
    renal_function = paste(
      "Abstract Results (Cockcroft-Gault CrCL): 12 patients < 30 mL/min",
      "(1 patient undergoing dialysis), 12 patients 30-60 mL/min, and",
      "6 patients 60-90 mL/min. CRCL reference in CL/F equation: 37.2 mL/min."
    ),
    dose_range = "5, 7.5, or 10 mg orally once daily; serial sampling on day 3 at pre-dose and 2, 4, 8, 12, and 24 h post-dose.",
    regions = "Republic of Korea (prospective clinical trial at Seoul St. Mary's Hospital).",
    notes = paste(
      "Primary source: PAGE 33 (2025) Abstr 11504 (n = 30, 12 males, 360 total",
      "and unbound plasma concentrations, HPLC-MS/MS, NONMEM 7.5.1). Age, body",
      "weight, and BSA distributions are supplemented from Table 1 of the",
      "companion PAGE 2025 poster for the same 30-patient cohort; the poster",
      "presents a later model (fixed Ka 1.16 1/h, eGFR/ALT/BSA covariates),",
      "whereas this model encodes the abstract's reported model."
    )
  )

  ini({
    # Structural parameters: PAGE 33 (2025) Abstr 11504, Results final equations.
    # CL/F, Vc/F, Vp/F, and Q/F are apparent UNBOUND parameters (consistent with
    # the same cohort's later publication Kim_2026_lenalidomide and observed
    # lenalidomide total vs unbound exposures).
    lka <- log(3.21); label("Asymptotic maximum first-order absorption rate constant Ka (1/h)") # PAGE 33 (2025) Abstr 11504 Results: 'Ka (1/h) = 3.21'
    lka_t50 <- log(40.7); label("Time to 50% of maximal absorption rate constant TT50 (h)") # PAGE 33 (2025) Abstr 11504 Results: 'TT50 (h) = 40.7'
    ka_time_hill <- 7.84; label("Hill steepness exponent of sigmoidal time-dependent absorption GAM (unitless)") # PAGE 33 (2025) Abstr 11504 Results: 'GAM = 7.84'
    lcl <- log(9.15); label("Apparent unbound clearance CL/F at CRCL 37.2 mL/min and BSA 1.64 m^2 (L/h)") # PAGE 33 (2025) Abstr 11504 Results: 'CL/F (L/h) = 9.15 * ...'
    lvc <- log(65); label("Apparent central unbound volume Vc/F at BSA 1.64 m^2 (L)") # PAGE 33 (2025) Abstr 11504 Results: 'Vc/F (L) = 65 * ...'
    lvp <- log(9.66); label("Apparent peripheral unbound volume Vp/F (L)") # PAGE 33 (2025) Abstr 11504 Results: 'Vp/F (L) = 9.66 * exp(etaVp/F)'
    lq <- log(1.83); label("Apparent unbound intercompartmental clearance Q/F (L/h)") # PAGE 33 (2025) Abstr 11504 Results: 'Q/F (L/h) = 1.83 * exp(etaQ/F)'
    lfu <- log(0.611); label("Unbound fraction of lenalidomide in plasma Fu (fraction)") # PAGE 33 (2025) Abstr 11504 Results: 'Fu (%) = 61.1'

    # Covariate effects: PAGE 33 (2025) Abstr 11504, Results final equations.
    # BSA allometric exponents were held constant ('allometrically scaled using
    # a fixed exponent based on estimated body surface area (BSA)').
    cov_crcl_cl <- 0.0174; label("Linear slope of Cockcroft-Gault CRCL on CL/F (1/(mL/min))") # PAGE 33 (2025) Abstr 11504 Results: '[1+0.0174 * (CRCL-37.2)]'
    cov_bsa_cl <- fixed(0.75); label("Allometric exponent of BSA on CL/F (unitless)") # PAGE 33 (2025) Abstr 11504 Results: '(BSA/1.64)^0.75'; prose states 'fixed exponent'
    cov_bsa_vc <- fixed(1); label("Allometric exponent of BSA on Vc/F (unitless)") # PAGE 33 (2025) Abstr 11504 Results: '(BSA/1.64)^1'; prose states 'fixed exponent'

    # IIV: log-normal etas appear on CL/F, Vc/F, Vp/F, and Q/F in the abstract's
    # final equations (prose mentions IIV estimated for CL/F and Vd/F), but no
    # omega values are reported in the abstract; encoded as fixed(0) (see Errata).
    etalcl ~ fixed(0) # PAGE 33 (2025) Abstr 11504 Results: exp(etaCL/F) in CL/F equation; magnitude not reported
    etalvc ~ fixed(0) # PAGE 33 (2025) Abstr 11504 Results: exp(etaVc/F) in Vc/F equation; magnitude not reported
    etalvp ~ fixed(0) # PAGE 33 (2025) Abstr 11504 Results: exp(etaVp/F) in Vp/F equation; magnitude not reported
    etalq ~ fixed(0) # PAGE 33 (2025) Abstr 11504 Results: exp(etaQ/F) in Q/F equation; magnitude not reported

    # Residual error: proportional for total concentrations, combined additive +
    # proportional for unbound concentrations (abstract Results); magnitudes not
    # reported in the abstract; encoded as fixed(0) (see Errata).
    propSd <- fixed(0); label("Proportional residual error, total concentration; magnitude not reported (fraction)") # PAGE 33 (2025) Abstr 11504 Results: 'proportional form for total concentrations'; magnitude not reported
    propSd_Cc_unbound <- fixed(0); label("Proportional residual error, unbound concentration; magnitude not reported (fraction)") # PAGE 33 (2025) Abstr 11504 Results: 'combinational form with both proportional and additive terms for unbound concentrations'; magnitude not reported
    addSd_Cc_unbound <- fixed(0); label("Additive residual error, unbound concentration; magnitude not reported (ng/mL)") # PAGE 33 (2025) Abstr 11504 Results: 'combinational form with both proportional and additive terms for unbound concentrations'; magnitude not reported
  })

  model({
    # 1. Time-dependent first-order oral absorption rate constant adjusted by a
    # sigmoidal Emax function of elapsed time (abstract Results; explicit
    # equation not printed, see vignette Errata for elapsed time t vs tad).
    ka_max <- exp(lka)
    ka_t50 <- exp(lka_t50)
    ka <- 0
    if (t > 0) {
      ka <- ka_max * t^ka_time_hill / (ka_t50^ka_time_hill + t^ka_time_hill)
    }

    # 2. Individual structural parameters (apparent unbound PK parameters).
    cl <- exp(lcl + etalcl) * (1 + cov_crcl_cl * (CRCL - 37.2)) * (BSA / 1.64)^cov_bsa_cl
    vc <- exp(lvc + etalvc) * (BSA / 1.64)^cov_bsa_vc
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)
    fu <- exp(lfu)

    # 3. Micro-constants.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system with time-dependent first-order oral
    # absorption; central and peripheral1 hold unbound-equivalent amounts (mg).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observations and residual error (mg/L * 1000 -> ng/mL; linear protein
    # binding Cu = Fu * Cc, equivalently Cc = Cu / Fu).
    Cc_unbound <- central / vc * 1000
    Cc <- Cc_unbound / fu

    Cc ~ prop(propSd)
    Cc_unbound ~ add(addSd_Cc_unbound) + prop(propSd_Cc_unbound)
  })
}
