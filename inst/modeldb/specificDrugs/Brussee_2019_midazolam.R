Brussee_2019_midazolam <- function() {
  description <- paste(
    "Two-compartment oral population PK model for midazolam in children aged",
    "1-17 years undergoing surgery (ASA I-II; Brussee 2019). Apparent",
    "clearance, central and peripheral volumes, and intercompartmental",
    "clearance scale with body weight as power functions referenced to 30.2 kg",
    "(estimated exponents on CL/F, Vc/F, and Vp/F; exponent fixed at 0.75 on",
    "Q/F). First-order oral absorption rate constant fixed at 3.5 1/h.",
    "Log-normal IIV on CL/F and Vc/F; proportional residual error."
  )
  reference <- paste(
    "Brussee JM, Krekels EHJ, Calvier EAM, Palic S, Rostami-Hodjegan A,",
    "Danhof M, Barrett JS, de Wildt SN, Knibbe CAJ.",
    "A Pediatric Covariate Function for CYP3A-Mediated Midazolam Clearance",
    "Can Scale Clearance of Selected CYP3A Substrates in Children.",
    "AAPS J. 2019;21(5):81. doi:10.1208/s12248-019-0351-9."
  )
  vignette <- "Brussee_2019_midazolam_sildenafil"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/L"
  )

  compartmentData <- list(
    depot = list(
      analyte = "midazolam",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "midazolam",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "midazolam",
      units = "mg",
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
        "Power covariate on CL/F, Vc/F, Vp/F, and Q/F normalized to the",
        "cohort median weight of 30.2 kg (Table II; cohort range 9.5-83.2 kg).",
        "Time-fixed per subject for single-dose perioperative study."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested in systematic covariate analysis (Methods, p < 0.01 forward /",
        "p < 0.005 backward) and not retained after body weight. Cohort",
        "median 8 years (range 1-17 years; Table I)."
      )
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Tested in systematic covariate analysis (girls relative to boys;",
        "Methods) and not retained. Cohort 15 male / 16 female (48%/52%;",
        "Table I)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 31L,
    n_studies = 1L,
    age_range = "1-17 years",
    age_median = "8 years",
    weight_range = "9.5-83.2 kg",
    weight_median = "30.2 kg",
    sex_female_pct = 52,
    disease_state = "Children undergoing surgery (ASA classification I or II)",
    dose_range = "3-15 mg oral suspension single pre-operative dose (median 12.5 mg)",
    regions = "USA (Children's Hospital of Philadelphia, PA)",
    notes = paste(
      "327 plasma samples (median 10, range 8-11 samples/patient at ~0.25,",
      "0.5, 1, 1.5, 2, 3, 4, 6, 8, 10, and 22 h post-dose); baseline",
      "demographics in Table I."
    )
  )

  ini({
    # Structural PK parameters referenced to 30.2 kg (Table II; apparent oral parameters)
    lka <- fixed(log(3.5)); label("First-order oral absorption rate constant (1/h)")  # Table II: ka = 3.5 fix (h^-1), Methods ref 29
    lcl <- log(102.6); label("Apparent clearance at 30.2 kg (L/h)")                  # Table II: (CL/F)_30.2kg = 102.6 L/h (RSE 9%)
    lvc <- log(156); label("Apparent central volume of distribution at 30.2 kg (L)") # Table II: (Vc/F)_30.2kg = 156 L (RSE 25%)
    lvp <- log(255); label("Apparent peripheral volume of distribution at 30.2 kg (L)") # Table II: (Vp/F)_30.2kg = 255 L (RSE 14%)
    lq <- log(121.8); label("Apparent intercompartmental clearance at 30.2 kg (L/h)") # Table II: (Q/F)_30.2kg = 121.8 L/h (RSE 21%)

    # Body-weight power exponents (Table II)
    cov_wt_cl <- 0.874; label("Body weight power exponent on CL/F (unitless)")         # Table II: k1 = 0.874 (RSE 13%); Eq. 5 CYP3A scaling exponent
    cov_wt_vc <- 1.88; label("Body weight power exponent on Vc/F (unitless)")          # Table II: k2 = 1.88 (RSE 17%)
    cov_wt_vp <- 0.91; label("Body weight power exponent on Vp/F (unitless)")          # Table II: k3 = 0.91 (RSE 23%)
    cov_wt_q <- fixed(0.75); label("Body weight power exponent on Q/F (unitless)")     # Table II: k4 = 0.75 fix

    # Interindividual variability (Table II, reported as variance omega^2)
    etalcl ~ 0.158  # Table II: 'omega^2 CL/F' = 0.158 (RSE 41%)
    etalvc ~ 1.19   # Table II: 'omega^2 Vc/F' = 1.19 (RSE 27%)

    # Residual unexplained variability (Table II, reported as variance sigma^2; Eq. 2)
    propSd <- sqrt(0.283); label("Proportional residual error SD (fraction)")        # Table II: 'Proportional error sigma^2' = 0.283 (RSE 13%) -> SD = sqrt(0.283) = 0.532
  })

  model({
    # Reference body weight from Table II (cohort median 30.2 kg)
    wt_ref <- 30.2

    # Individual PK parameters (Eq. 1, Eq. 3, Table II)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / wt_ref)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / wt_ref)^cov_wt_vc
    vp <- exp(lvp) * (WT / wt_ref)^cov_wt_vp
    q <- exp(lq) * (WT / wt_ref)^cov_wt_q

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment oral ODE system (amounts in mg, time in h)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Concentration in ug/L (1 mg/L = 1000 ug/L; Supplement Fig. S2)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
