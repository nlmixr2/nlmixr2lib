Maarbjerg_2022_piperacillin <- function() {
  description <- paste(
    "Three-compartment IV population PK model for UNBOUND (free,",
    "ultrafiltrate) piperacillin in febrile children aged 1-17 years with",
    "cancer, fitted to pooled intermittent-administration (5-min infusions",
    "every 8 h) and continuous-infusion (100 mg/kg loading dose then 300",
    "mg/kg/day) data (Maarbjerg 2022). Body weight enters every clearance",
    "and volume through fixed-exponent allometry (0.75 on CL, Q and Q2; 1.0",
    "on Vc, Vp and Vp2) referenced to 70 kg. Unexplained variability in",
    "clearance is inter-occasion variability between febrile episodes, with",
    "a separate (larger) magnitude in the continuous-infusion cohort; the",
    "proportional residual error also has a cohort-specific magnitude and",
    "log-normal inter-individual variability."
  )
  reference <- paste(
    "Maarbjerg SF, Thorsted A, Kristoffersson A, Friberg LE, Nielsen EI,",
    "Wang M, Schroder H, Brock B. (2022).",
    "Continuous infusion of piperacillin-tazobactam significantly improves",
    "target attainment in children with cancer and fever.",
    "Cancer Rep (Hoboken) 5(10):e1585.",
    "doi:10.1002/cnr2.1585. PMID: 34796702. PMCID: PMC9575485."
  )
  vignette <- "Maarbjerg_2022_piperacillin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The CI-cohort occasion etas and the residual-error eta have no
  # typical-value parameter of their own: the former are the inter-occasion
  # variability of `lcl` in the continuous-infusion cohort, the latter scales
  # the residual SD.
  paper_specific_etas <- c(
    "etaiov_cl_continuous_1",
    "etaiov_cl_continuous_2",
    "etaiov_cl_continuous_3",
    "etaiov_cl_continuous_4",
    "etapropSd"
  )

  compartmentData <- list(
    central = list(analyte = "piperacillin (unbound)", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "piperacillin (unbound)", units = "mg", specimen = "not applicable", verified = TRUE),
    peripheral2 = list(analyte = "piperacillin (unbound)", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Registered at each febrile episode (Methods, 'Study design and",
        "patient population'). Pooled-cohort median 31.6 kg (IQR 20-51;",
        "Table 1). Enters as fixed-exponent allometry referenced to 70 kg:",
        "(WT/70)^0.75 on CL and the inter-compartmental clearances,",
        "(WT/70)^1.0 on the volumes (Table 2 footnote b)."
      ),
      source_name = "WT"
    ),
    REGIMEN_CONTINF = list(
      description = "Continuous-infusion cohort indicator (1 = continuous-infusion study, 0 = intermittent-administration study)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intermittent administration: 5-min infusions every 8 h)",
      notes = paste(
        "Selects the inter-occasion variability in CL (18.0% vs 48.1%) and",
        "the proportional residual error (27.5% vs 50.0%) of Table 2. The",
        "source assigns these by cohort, so the indicator is 1 on every",
        "record of a continuous-infusion febrile episode, including the",
        "samples drawn 2-30 min after the 100 mg/kg loading dose and before",
        "the infusion starts, and 0 on every record of an",
        "intermittent-administration episode. Time-fixed within an episode.",
        "No structural parameter depends on it."
      ),
      source_name = "CI / IA cohort"
    ),
    OCC = list(
      description = "Febrile-episode (occasion) index within a cohort, for the inter-occasion variability in clearance",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "An occasion is a febrile episode (Methods, 'Pharmacokinetic",
        "modeling': 'inter-occasion (fever episode) variability'); children",
        "contributed 1-4 episodes to the continuous-infusion cohort (Results,",
        "'Study population') and 1-4 to the intermittent-administration",
        "cohort (Thorsted 2019), so four occasion slots are encoded per",
        "cohort, numbered within the cohort. Decomposed inside model() into",
        "mutually exclusive indicators that select the per-occasion eta,",
        "occasions 2-4 fixed() to the occasion-1 variance (NONMEM SAME).",
        "Records carrying any other OCC value receive no IOV. Because the",
        "final model has no IIV on any structural parameter, simulating each",
        "episode as a separate ID with OCC = 1 is statistically equivalent",
        "for the PK (the residual-error eta is per child)."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Replacing total body weight by lean body weight improved the fit",
        "(dOFV = 20.8) but total body weight was retained because parameter",
        "and variability estimates were unchanged and paediatric dosing is",
        "by total body weight (Results, 'Pharmacokinetic modeling and",
        "covariates')."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested by stepwise covariate modelling; not retained. Pooled median 10.5 years (IQR 5-14; Table 1)."
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Kidney maturation on CL re-assessed; no significant improvement (Methods; Discussion)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Tested by stepwise covariate modelling; not retained. 29/78 (37%) female (Table 1)."
    ),
    CRCL = list(
      description = "Glomerular filtration rate estimated by the Schwartz equation",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested by stepwise covariate modelling; not retained. Pooled median 176.1 (IQR 136.6-209.9; Table 1)."
    ),
    DIS_BACTEREMIA = list(
      description = "Bacteraemia during the febrile episode",
      units = "(binary)",
      type = "binary",
      reference_category = "no bacteraemia",
      notes = "Tested by stepwise covariate modelling; not retained. Positive blood culture in 16/157 episodes (Table 1)."
    ),
    DIS_NEUTROPENIA = list(
      description = "Neutropenia (ANC < 0.5 x 10^9/L on the day of admission)",
      units = "(binary)",
      type = "binary",
      reference_category = "not neutropenic",
      notes = "Tested by stepwise covariate modelling; not retained. 126/157 episodes (Table 1)."
    ),
    BODYTEMP = list(
      description = "Peak body temperature during the febrile episode",
      units = "degrees C",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested by stepwise covariate modelling; not retained (Methods). Distribution not reported."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 78L,
    n_episodes = 157L,
    n_observations = 674L,
    n_studies = 2L,
    age_range = "1-17 years (pooled median 10.5, IQR 5-14)",
    age_median = "10.5 years",
    weight_range = "pooled median 31.6 kg (IQR 20-51); enrolment required >= 8 kg",
    weight_median = "31.6 kg",
    sex_female_pct = 37,
    race_ethnicity = "Not reported (single-centre Danish paediatric oncology department)",
    disease_state = paste(
      "Children with cancer (42% haematological malignancy, 59% solid",
      "tumour) and fever treated with empirical piperacillin-tazobactam;",
      "neutropenia in 80% of episodes, positive blood culture in 10%.",
      "Intensive-care admissions excluded."
    ),
    dose_range = paste(
      "Continuous-infusion cohort (38 children, 68 episodes): piperacillin",
      "100 mg/kg loading dose over 2-5 min then 300 mg/kg/day at a fixed",
      "rate over 24 h (maximum 16000 mg/day). Intermittent-administration",
      "cohort (43 children, 89 episodes; Thorsted 2019): 100 mg/kg as a",
      "5-min infusion every 8 h."
    ),
    renal_function = "Schwartz eGFR pooled median 176.1 mL/min/1.73 m^2 (IQR 136.6-209.9)",
    regions = "Denmark (Aarhus University Hospital)",
    notes = paste(
      "192 continuous-infusion samples (August 2018 - June 2020, EudraCT",
      "2017-004281-10) merged with 482 intermittent-administration samples",
      "(three children enrolled in both cohorts). NONMEM 7.4.4 with PsN.",
      "Concentrations are UNBOUND (UHPLC after ultrafiltration; LLOQ 0.5",
      "mg/L), so all parameters are apparent unbound-drug values."
    )
  )

  ini({
    # Structural parameters: typical values for a 70-kg patient (Table 2,
    # footnote b).
    lcl <- log(14.24); label("Clearance at 70 kg (L/h)") # Table 2 CL = 14.24 L/h (95% CI 12.98-15.27)
    lvc <- log(5.953); label("Central volume at 70 kg (L)") # Table 2 Vc = 5.953 L (95% CI 3.468-7.467)
    lq <- log(0.1943); label("Slow inter-compartmental clearance at 70 kg (L/h)") # Table 2 Q1 (slow) = 0.1943 L/h (95% CI 0.1548-0.2322)
    lvp <- log(3.537); label("Slow peripheral volume at 70 kg (L)") # Table 2 Vp1 (slow) = 3.537 L (95% CI 1.968-5.277)
    lq2 <- log(27.45); label("Rapid inter-compartmental clearance at 70 kg (L/h)") # Table 2 Q2 (rapid) = 27.45 L/h (95% CI 19.58-37.71)
    lvp2 <- log(7.329); label("Rapid peripheral volume at 70 kg (L)") # Table 2 Vp2 (rapid) = 7.329 L (95% CI 6.140-8.627)

    # Fixed allometric exponents (Methods 'allometric (fixed exponents)';
    # Table 2 footnote b).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # Table 2 footnote b, fixed 0.75
    cov_wt_q <- fixed(0.75); label("Allometric exponent of body weight on Q (unitless)") # Table 2 footnote b, clearances 0.75
    cov_wt_q2 <- fixed(0.75); label("Allometric exponent of body weight on Q2 (unitless)") # Table 2 footnote b, clearances 0.75
    cov_wt_vc <- fixed(1.0); label("Allometric exponent of body weight on Vc (unitless)") # Table 2 footnote b, fixed 1.0
    cov_wt_vp <- fixed(1.0); label("Allometric exponent of body weight on Vp (unitless)") # Table 2 footnote b, volumes 1.0
    cov_wt_vp2 <- fixed(1.0); label("Allometric exponent of body weight on Vp2 (unitless)") # Table 2 footnote b, volumes 1.0

    # Inter-fever-episode (occasion) variability in CL, one magnitude per
    # cohort; no IIV on any structural parameter. The printed CV% is taken as
    # sqrt(omega^2): the Figure S2 95th-percentile doses (1018 / 796 / 705
    # mg/kg/day at 15 / 40 / 65 kg) are reproduced to within 0.5% with
    # SD = 0.481 and are 4-5% low with SD = sqrt(log(1 + 0.481^2)).
    etaiov_cl_1 ~ 0.0324 # Table 2 'CL IOV IA' 18.0% -> omega^2 = 0.180^2
    etaiov_cl_2 ~ fixed(0.0324) # same magnitude as occasion 1 (IA cohort)
    etaiov_cl_3 ~ fixed(0.0324) # same magnitude as occasion 1 (IA cohort)
    etaiov_cl_4 ~ fixed(0.0324) # same magnitude as occasion 1 (IA cohort)
    etaiov_cl_continuous_1 ~ 0.231361 # Table 2 'CL IOV CI' 48.1% -> omega^2 = 0.481^2
    etaiov_cl_continuous_2 ~ fixed(0.231361) # same magnitude as occasion 1 (CI cohort)
    etaiov_cl_continuous_3 ~ fixed(0.231361) # same magnitude as occasion 1 (CI cohort)
    etaiov_cl_continuous_4 ~ fixed(0.231361) # same magnitude as occasion 1 (CI cohort)

    # Inter-individual variability in the residual-error magnitude
    etapropSd ~ 0.094249 # Table 2 'ERR IIV' 30.7% -> omega^2 = 0.307^2

    # Proportional residual error, one magnitude per cohort (Table 2)
    propSd_intermittent <- 0.275; label("Proportional residual error, intermittent-administration cohort (fraction)") # Table 2 'ERR IA' = 27.5% (95% CI 23.9-30.8)
    propSd_continuous <- 0.500; label("Proportional residual error, continuous-infusion cohort (fraction)") # Table 2 'ERR CI' = 50.0% (95% CI 38.4-61.1)
  })

  model({
    # Occasion (febrile-episode) indicators; any OCC outside 1-4 gets no IOV.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_cl_intermittent <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 + oc4 * etaiov_cl_4
    iov_cl_continuous <- oc1 * etaiov_cl_continuous_1 + oc2 * etaiov_cl_continuous_2 +
      oc3 * etaiov_cl_continuous_3 + oc4 * etaiov_cl_continuous_4
    iov_cl <- iov_cl_intermittent * (1 - REGIMEN_CONTINF) + iov_cl_continuous * REGIMEN_CONTINF

    # Individual parameters with fixed-exponent allometry referenced to 70 kg
    cl <- exp(lcl + iov_cl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp
    q2 <- exp(lq2) * (WT / 70)^cov_wt_q2
    vp2 <- exp(lvp2) * (WT / 70)^cov_wt_vp2

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Unbound piperacillin concentration (mg/L): dose in mg, vc in L
    Cc <- central / vc

    # Cohort-specific proportional residual error with log-normal IIV in its
    # magnitude
    propSd_cohort <- (propSd_intermittent * (1 - REGIMEN_CONTINF) + propSd_continuous * REGIMEN_CONTINF) *
      exp(etapropSd)
    Cc ~ prop(propSd_cohort)
  })
}
