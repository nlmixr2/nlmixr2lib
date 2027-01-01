FDA_2022_upadacitinib <- function() {
  description <- paste0(
    "Two-compartment population PK model of oral extended-release ",
    "upadacitinib in healthy volunteers and adolescents and adults with ",
    "moderate-to-severe atopic dermatitis (sponsor model reviewed by FDA for ",
    "NDA 211675 S-004; 911 subjects, 6 studies). Combined absorption: 33.5% ",
    "of the dose enters a depot with first-order absorption and 66.5% enters ",
    "the central compartment as a zero-order input of 4.90 h, both after a ",
    "0.232 h lag. CL/F carries a power effect of creatinine clearance and ",
    "exponential effects of female sex and atopic dermatitis; exponential ",
    "IIV on CL/F, Vc/F and Ka; combined additive and proportional residual ",
    "error with a separate proportional SD for the phase 1 study."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. RINVOQ (upadacitinib) extended-release tablets, NDA 211675",
    "Supplement 4 (S-004; atopic dermatitis). NDA/BLA Multi-disciplinary",
    "Review and Evaluation, Section 18.4.1 'Population PK analysis' (Tables",
    "90-94, Figure 23; sponsor report R&D/20/0641). Review completed",
    "2022-01-13; approval 2022-01-14.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2024/211675Orig1s004.pdf",
    sep = " "
  )
  vignette <- "FDA_2022_upadacitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    CRCL = list(
      description = "Baseline creatinine clearance (Cockcroft-Gault).",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Power effect on CL/F, (CRCL / 114.77)^0.249. The review prints the ",
        "exponent (Table 91 'Creatinine Clearance on CL/F' = 0.249) but not ",
        "the equation or the reference value; the power form is the one ",
        "used by the predecessor AbbVie upadacitinib models ",
        "(Klunder_2019_upadacitinib) and the reference is the median of the ",
        "911 PK subjects (Table 90, 114.77 mL/min). Raw Cockcroft-Gault ",
        "clearance in mL/min, not normalised to body surface area."
      ),
      source_name = "CrCL"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Exponential effect on CL/F, exp(-0.181 * SEXF) (Table 91 'Sex on CL/F' = -0.181). Figure 23 names male subjects as the reference category.",
      source_name = "Sex"
    ),
    DIS_ATOPIC_DERMATITIS = list(
      description = "Atopic dermatitis patient indicator (1 = atopic dermatitis, 0 = healthy volunteer).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Exponential effect on CL/F, exp(-0.160 * DIS_ATOPIC_DERMATITIS) (Table 91 'AD on CL/F' = -0.160). The typical CL/F of 53.0 L/h is the healthy-volunteer value (Table 91 footnote *); Figure 23 names healthy subjects as the reference category.",
      source_name = "AD (indication; AD versus HV)"
    ),
    STUDY_UPA_PHASE1 = list(
      description = "Phase 1 study indicator (1 = phase 1 study M14-680, 0 = phase 2b/3 study).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects the proportional residual-error SD: 0.305 for phase 1 and 0.542 for phase 2/3 (Table 91). The only phase 1 study in this analysis is M14-680, which enrolled the 48 healthy volunteers, so in practice STUDY_UPA_PHASE1 = 1 - DIS_ATOPIC_DERMATITIS for this data set. It does not change any typical value.",
      source_name = "Phase 1 versus Phase 2/3 study"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Baseline age.",
      units = "years",
      type = "continuous",
      notes = "Tested on clearance and volume in stepwise covariate modelling; not significant. Table 90 median 32, range 12-75 years."
    ),
    WT = list(
      description = "Baseline body weight.",
      units = "kg",
      type = "continuous",
      notes = "Weight on Vc/F was carried from the previous upadacitinib model, was no longer significant and was removed; weight was also tested on clearance and not retained. Table 90 median 74.0, range 33.0-169 kg."
    ),
    ADOLESCENT = list(
      description = "Adolescent age-group indicator (1 = adolescent 12-17 years, 0 = adult).",
      units = "(binary)",
      type = "binary",
      notes = "Tested as 'age group (adult versus adolescent)'; not significant. 103 of 911 subjects (11.3%) were adolescents (Table 90)."
    ),
    REGION_JAPAN = list(
      description = "Japan region indicator (1 = Japanese, 0 = non-Japanese).",
      units = "(binary)",
      type = "binary",
      notes = "Tested as 'Japan region (Japanese versus non-Japanese)'; not significant. 53 of 911 subjects (5.8%) from Japan (Table 90)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "upadacitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "upadacitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "upadacitinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 911L,
    n_studies = 6L,
    age_range = "12-75 years (median 32; mean 35.5, SD 16.0)",
    weight_range = "33.0-169 kg (median 74.0; mean 76.1, SD 19.0)",
    sex_female_pct = 40.4,
    race_ethnicity = c(White = 72.0, Black = 10.1, Asian = 14.6, `Other/Multiple` = 3.3),
    disease_state = "48 healthy volunteers (study M14-680) and 863 adolescents and adults with moderate-to-severe atopic dermatitis (phase 2b M16-048; phase 3 M16-045, M16-047, M18-891 and the Japanese study M17-377)",
    dose_range = "Extended-release upadacitinib once daily; 15 mg and 30 mg QD in the phase 3 studies (phase 2b also 7.5 mg QD); monotherapy or with topical corticosteroids",
    regions = "USA/Puerto Rico/Canada 53.5%, Japan 5.8%, China/Hong Kong 1.0%, other 39.7%",
    renal_function = "Creatinine clearance median 114.77 mL/min (range 42.44-328.83)",
    adolescent_pct = 11.3,
    notes = "Demographics of the 911 subjects with PK sampling (review Table 90, sponsor report R&D/20/0641 Table 3)."
  )

  ini({
    lcl <- log(53.0)
    label("Apparent clearance CL/F of a healthy male at the reference CrCL (L/h)") # Table 91 'CL/F (L/h)' = 53.0 (95% CI 47.3-59.3); footnote * 'Clearance estimate for healthy subjects as a reference'
    lvc <- log(145)
    label("Apparent central volume of distribution Vc/F (L)") # Table 91 'Vc/F (L)' = 145 (95% CI 122-174)
    lq <- log(26.8)
    label("Apparent intercompartmental clearance Q/F (L/h)") # Table 91 'Q/F (L/h)' = 26.8 (95% CI 19.2-37.5)
    lvp <- log(56.3)
    label("Apparent peripheral volume of distribution Vp/F (L)") # Table 91 'Vp/F (L)' = 56.3 (95% CI 48.6-65.1)
    lka <- log(0.0545)
    label("First-order absorption rate constant of the depot arm (1/h)") # Table 91 'KA (1/h)' = 0.0545 (95% CI 0.0490-0.0606)
    ltlag <- log(0.232)
    label("Absorption lag time of both absorption arms (h)") # Table 91 'Absorption Lag time (h)' = 0.232 (95% CI 0.228-0.237)
    logitf_first_order <- log(0.335 / 0.665)
    label("Logit of the fraction of the dose taking the first-order depot route (unitless)") # Complement of Table 91 'Fraction of Dose Absorbed through Zero-Order Process (%)' = 66.5 (95% CI 64.9-68.1): first-order share 1 - 0.665 = 0.335, logit(0.335)
    ld2 <- log(4.90)
    label("Duration of the zero-order input into the central compartment (h)") # Table 91 'Zero-Order Infusion Duration (h)' = 4.90 (95% CI 4.66-5.16)

    cov_crcl_cl <- 0.249
    label("Power exponent of creatinine clearance on CL/F (unitless)") # Table 91 'Creatinine Clearance on CL/F' = 0.249 (95% CI 0.140-0.358)
    cov_sexf_cl <- -0.181
    label("Log-scale effect of female sex on CL/F (unitless)") # Table 91 'Sex on CL/F' = -0.181 (95% CI -0.252 to -0.110)
    cov_dis_atopic_dermatitis_cl <- -0.160
    label("Log-scale effect of atopic dermatitis on CL/F (unitless)") # Table 91 'AD on CL/F' = -0.160 (95% CI -0.282 to -0.0379)

    # Table 91 footnote ***: '%ISV was calculated as SQRT(omega^2) x 100', so
    # each variance is the square of the tabulated percentage / 100. The
    # review states a full variance-covariance matrix was estimated but prints
    # no covariances, so the block is carried as diagonal.
    etalcl ~ 0.128164 # Table 91 'ISV on CL/F (%)' = 35.8; 0.358^2
    etalvc ~ 1.7161 # Table 91 'ISV on Vc/F (%)' = 131; 1.31^2
    etalka ~ 0.203401 # Table 91 'ISV on KA (%)' = 45.1; 0.451^2

    propSd_Cc_phase1 <- 0.305
    label("Proportional residual error SD, phase 1 study (fraction)") # Table 91 'Proportional Error (Phase 1) SD' = 0.305 (95% CI 0.294-0.316)
    propSd_Cc_phase23 <- 0.542
    label("Proportional residual error SD, phase 2/3 studies (fraction)") # Table 91 'Proportional Error (Phase 2/3) SD' = 0.542 (95% CI 0.522-0.562)
    addSd <- 0.0366
    label("Additive residual error SD (ng/mL)") # Table 91 'Additive Error SD (ng/mL)' = 0.0366 (95% CI 0.0216-0.0470)
  })

  model({
    # Reference CrCL: median of the 911 PK subjects (review Table 90).
    ref_crcl <- 114.77

    cl <- exp(
      lcl + etalcl +
        cov_crcl_cl * log(CRCL / ref_crcl) +
        cov_sexf_cl * SEXF +
        cov_dis_atopic_dermatitis_cl * DIS_ATOPIC_DERMATITIS
    )
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    f_first_order <- expit(logitf_first_order)
    d2 <- exp(ld2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Each administration is two dose records at the same time and amount:
    # one to "depot" (first-order arm) and one to "central" with rate = -2
    # (zero-order arm of duration d2).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- f_first_order
    f(central) <- 1 - f_first_order
    dur(central) <- d2
    alag(depot) <- tlag
    alag(central) <- tlag

    propSd <- propSd_Cc_phase1 * STUDY_UPA_PHASE1 + propSd_Cc_phase23 * (1 - STUDY_UPA_PHASE1)

    # Dose in mg and volume in L give mg/L; x1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
