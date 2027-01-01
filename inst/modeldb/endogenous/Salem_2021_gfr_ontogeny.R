Salem_2021_gfr_ontogeny <- function() {
  description <- paste(
    "Glomerular filtration rate (GFR) ontogeny model from birth to 25",
    "years built on inulin clearance (Salem 2021 J Clin Pharmacol). GFR",
    "is expressed as a fraction of the mean healthy-adult inulin",
    "clearance (114.3 mL/min) and is piecewise in postnatal age (PNA):",
    "at birth (PNA up to 1 day; Equation 8) the fraction is an",
    "exponential function of gestational age at birth (GA, above 25",
    "weeks) times a power of the body-weight ratio to a 79.42 kg adult;",
    "from 1 day to 519.857 weeks (10 years; Equation 9) it rises from",
    "that birth value toward a plateau by a Hill function of PNA in",
    "weeks, the whole multiplied by a second power of the body-weight",
    "ratio; from 10 years (Equation 10) an exponential term in PNA is",
    "added. Because the birth value depends on GA and the post-birth",
    "rise on PNA, two neonates with the same postmenstrual age but",
    "different GA have different GFR (the 'birth' effect). This is a",
    "SYSTEM layer, not a drug model: no drug, no dosing, no",
    "compartments and no ODEs. Every output is an algebraic function of",
    "the PNA, GA and WT covariates on the row, so the rxode2 time",
    "variable is not used. The paper predicts the clearance of a",
    "renally cleared drug as its adult clearance times this fraction",
    "(Equation 11). No between-subject or residual variability is",
    "encoded: the Phoenix fit reports only the standard errors of the",
    "fixed effects.",
    sep = " "
  )
  reference <- paste(
    "Salem F, Johnson TN, Hodgkinson ABJ, Ogungbenro K, Rostami-Hodjegan A.",
    "Does 'Birth' as an Event Impact Maturation Trajectory of Renal",
    "Clearance via Glomerular Filtration? Reexamining Data in Preterm",
    "and Full-Term Neonates by Avoiding the Creatinine Bias.",
    "J Clin Pharmacol. 2021;61(2):159-171.",
    "doi:10.1002/jcph.1725.",
    sep = " "
  )
  vignette <- "Salem_2021_gfr_ontogeny"
  units <- list(
    time = "n/a (outputs depend only on the PNA, GA and WT covariates)",
    dosing = "n/a (no exogenous dosing; GFR ontogeny system model)",
    concentration = paste(
      "n/a (no drug concentration). ont_gfr is a unitless fraction of",
      "the adult inulin clearance; gfr is in mL/min (absolute, not",
      "normalised for body size)."
    )
  )

  covariateData <- list(
    PNA = list(
      description = "Postnatal age (chronological age since birth)",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. The paper's PNA is in WEEKS (Table 1: P6 and P9",
        "are in weeks); model() converts the canonical months with",
        "PNA * 30.4375 / 7. Selects the piece of the model: PNA up to 1",
        "day (1/7 week) uses the birth function (Equation 8); 1 day to",
        "519.857 weeks the Hill function (Equation 9); 519.857 weeks and",
        "older the Hill-plus-exponential function (Equation 10). The",
        "fitted data span birth to 30 years (Supplementary Table S1);",
        "the paper describes the model as valid to 25 years."
      ),
      source_name = "PNA"
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed. The paper's GAB. Enters the birth fraction as",
        "exp(P2 * (GA - 25)); 25 weeks is the lowest gestational age",
        "in the data (Results). Supplementary Table S1 spans 25 to 43",
        "weeks; term subjects without a reported GA were assigned 37",
        "to 42 weeks (Methods), and older children and adults 40 weeks."
      ),
      source_name = "GAB"
    ),
    WT = list(
      description = "Current body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. Enters as RBW = WT / 79.42 kg, the ratio to the",
        "mean adult body weight (Equations 8-10 text; Methods round it",
        "to 79.4 kg), with exponent P3 = 1.434 in the birth fraction and",
        "P10 = 0.379 on the post-birth fraction. The same current RBW",
        "appears inside the birth term of Equations 9 and 10 as printed.",
        "In the fitting data set most weights were not reported and",
        "were computed from age with the paper's growth equations",
        "(Equations 4-5 for term, 6-7 for preterm subjects)."
      ),
      source_name = "BW (as RBW)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 688L,
    n_studies = 15L,
    age_range = "Birth to 25 years (Supplementary Table S1 extends to 30 years)",
    weight_range = "Not reported per subject; computed from age with the paper's growth equations (Equations 4-7)",
    ga_range = "25 to 43 weeks (Supplementary Table S1)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Preterm and full-term neonates, infants, children and young",
      "adults with intravenous inulin clearance measured at steady state",
      "during a constant infusion, pooled from 15 published studies",
      "(Supplementary Table S1). Adult reference: mean inulin clearance",
      "114.3 mL/min in 38 healthy adults aged 18-25 years (mean BW 79.4",
      "kg, BSA 1.97 m^2)."
    ),
    dose_range = "n/a (inulin infused for the GFR measurement; no drug PK modelled)",
    regions = "Not reported (pooled literature, 1947-2003)",
    n_birth_function = 147L,
    n_hill_function = 279L,
    n_hill_exponential_function = 137L,
    notes = paste(
      "Results: 15 studies, 688 subjects. 147 subjects aged up to 1 day",
      "informed Equation 8, 279 the Hill function (Equation 9) and 137",
      "the Hill-plus-exponential function (Equation 10). Where",
      "individual values were not reported, the authors bootstrapped",
      "individual ages (uniform between the reported or mean +/- 2 SD",
      "limits) and clearances (normal on the reported mean and SD), and",
      "converted mL/min/1.73 m^2 to mL/min with a BSA from growth",
      "equations (Methods). Fitted in Phoenix 7.0 by -2LL."
    )
  )

  paper_specific_parameters <- c("gfrbirth_base", "gfrmax", "gfrlate_amp", "gfrlate_rate", "pna_gfrlate")

  ini({
    # Salem 2021 Table 1 'Parameter Values for the Final GFR Model',
    # used with the Table 1 footer equations:
    #   GFRRatio1 = 0.01 + exp(P2 * (GAB - 25)) * RBW^P3
    #   GFRRatio2 = (((P4 - GFRRatio1) * PNA^P5 / (P6^P5 + PNA^P5))
    #                + GFRRatio1) * RBW^P10
    #   GFRRatio3 = GFRRatio2 + P7 * exp(P8 * (PNA - P9))
    # PNA, P6 and P9 in weeks; RBW = BW / 79.42 kg. Supplementary Table
    # S6 (final row, -2LL -1233.2) prints the same three equations.
    # Table 1 reports a standard error for P2-P10, so they are estimates.

    gfrbirth_base <- fixed(0.01)
    label("P1: GFR fraction at birth for GA at or below 25 weeks; fraction of adult (fraction)") # Methods 'Model Building' and Equations 8-10: P1 fixed at 0.01; Table 1 row P1 prints 0.009 (the mean of 16 neonates); see vignette Errata

    cov_ga_gfrbirth <- 0.039
    label("P2: exponential rate of the birth GFR fraction per week of GA above 25 weeks (1/week)") # Table 1 row P2 = 0.039 (SE 0.03, CV 84%)

    cov_wt_gfrbirth <- 1.434
    label("P3: exponent of the body-weight ratio on the birth GFR fraction (unitless)") # Table 1 row P3 = 1.434 (SE 0.20, CV 14%)

    gfrmax <- 0.546
    label("P4: maximum GFR fraction of the Hill function between birth and 10 years; fraction of adult (fraction)") # Table 1 row P4 = 0.546 (SE 0.06, CV 12%)

    lhill <- log(0.481)
    label("P5: Hill (sigmoidicity) exponent of the postnatal maturation; log scale (unitless)") # Table 1 row P5 = 0.481 (SE 0.06, CV 12%)

    lpna50 <- log(7.2)
    label("P6: postnatal age at half-maximal maturation (week)") # Table 1 row P6 (weeks) = 7.200 (SE 5.39, CV 75%)

    gfrlate_amp <- 0.051
    label("P7: amplitude of the additional exponential GFR term from 10 years; fraction of adult (fraction)") # Table 1 row P7 = 0.051 (SE 0.02, CV 44%); called the 'additional baseline' in Methods

    gfrlate_rate <- 0.003
    label("P8: exponential rate of GFR increase after 10 years (1/week)") # Table 1 row P8 = 0.003 (SE 0.0004, CV 15%)

    pna_gfrlate <- 519.857
    label("P9: postnatal age at the switch from Equation 9 to Equation 10 (week)") # Table 1 row P9 (weeks) = 519.857 (SE 0.31, CV 0.1%); footnote 'P9 is 10 years'

    cov_wt_gfr <- 0.379
    label("P10: exponent of the body-weight ratio on the post-birth GFR fraction (unitless)") # Table 1 row P10 = 0.379 (SE 0.09, CV 24%)

    gfr_adult <- fixed(114.3)
    label("Mean healthy-adult inulin clearance used to normalise the data (mL/min)") # Methods 'Literature Search' and Results: 114.3 mL/min in 38 adults aged 18-25 years
  })

  model({
    # Canonical PNA is in months; the paper's PNA, P6 and P9 are in weeks.
    pna_wk <- PNA * 30.4375 / 7

    # Ratio of current body weight to the mean adult body weight
    # (Equations 8-10 text: 79.42 kg).
    rbw <- WT / 79.42

    # Equation 8: GFR fraction at birth.
    gfrbirth_frac <- gfrbirth_base +
      exp(cov_ga_gfrbirth * (GA - 25)) * rbw^cov_wt_gfrbirth

    # Equation 9: Hill rise from the birth value toward gfrmax, times
    # the post-birth body-weight power.
    hill <- exp(lhill)
    pna50 <- exp(lpna50)
    mat_pna <- pna_wk^hill / (pna50^hill + pna_wk^hill)
    gfr_ratio2 <- (gfrbirth_frac + (gfrmax - gfrbirth_frac) * mat_pna) *
      rbw^cov_wt_gfr

    # Equation 10: Equation 9 plus the exponential term from 10 years.
    gfr_ratio3 <- gfr_ratio2 +
      gfrlate_amp * exp(gfrlate_rate * (pna_wk - pna_gfrlate))

    # Piecewise selection. Equation 8 applies to subjects up to 1 day
    # old, the group the paper treats as 'just born' and fitted it to
    # (Results, Figure 1); Equation 9 below P9 and Equation 10 from P9.
    is_birth <- pna_wk <= 1 / 7
    is_late <- pna_wk >= pna_gfrlate
    ont_gfr <- is_birth * gfrbirth_frac +
      (1 - is_birth) * (1 - is_late) * gfr_ratio2 +
      is_late * gfr_ratio3

    # Absolute GFR, mL/min, not normalised for body size.
    gfr <- gfr_adult * ont_gfr
  })
}
