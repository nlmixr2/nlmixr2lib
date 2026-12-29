Owen_2010_bendamustine <- function() {
  description <- paste(
    "Three-compartment population PK model for intravenous bendamustine",
    "(parent drug) in adults with rituximab-refractory indolent B-cell",
    "non-Hodgkin's lymphoma (Owen 2010), with zero-order (60-minute",
    "infusion) input, first-order elimination, exponential IIV on CL, Vc,",
    "Vp and Vp2 and a proportional residual error. No covariate was",
    "retained. Companion models in the same paper: the separately fitted",
    "M3 (gamma-hydroxy-bendamustine) and M4 (N-desmethyl-bendamustine)",
    "metabolite models and the nausea and vomiting logistic",
    "exposure-safety models (Owen_2010_bendamustine_*)."
  )
  reference <- paste(
    "Owen JS, Melhem M, Passarell JA, D'Andrea D, Darwish M, Kahl B.",
    "Bendamustine pharmacokinetic profile and exposure-response",
    "relationships in patients with indolent non-Hodgkin's lymphoma.",
    "Cancer Chemother Pharmacol. 2010;66(6):1039-1049.",
    "doi:10.1007/s00280-010-1254-8."
  )
  vignette <- "Owen_2010_bendamustine"
  dosing <- "central"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  covariatesDataExcluded <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened in the forward-selection / backward-elimination covariate",
        "search and not retained (Owen 2010 Results: 'No covariate factors",
        "were found to significantly influence the observed variability in",
        "the PK of bendamustine'). BSA enters only through the dose: 120",
        "mg/m2 x BSA."
      ),
      source_name = "BSA"
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault with ideal body weight, per Peck)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Owen 2010 Methods and Results).",
      source_name = "CrCL"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Owen 2010 Methods and Results).",
      source_name = "weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Owen 2010 Methods and Results).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened and not retained (Owen 2010 Methods and Results).",
      source_name = "sex"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Owen 2010 Methods and Results).",
      source_name = "serum albumin"
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Owen 2010 Methods and Results).",
      source_name = "total bilirubin"
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Owen 2010 Methods and Results).",
      source_name = "alanine aminotransferase"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Owen 2010 Methods and Results).",
      source_name = "aspartate aminotransferase"
    )
  )

  compartmentData <- list(
    central = list(analyte = "bendamustine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bendamustine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "bendamustine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 78,
    n_studies = 1,
    n_observations = 347,
    age_range = "31-84 years",
    age_median = "58.5 years",
    weight_range = "44-151 kg",
    weight_median = "85.0 kg",
    bsa_range = "1.33-2.72 m^2",
    bsa_median = "2.0 m^2",
    crcl_range = "40.7-150 mL/min",
    sex_female_pct = 35.9,
    race_ethnicity = c(Caucasian = 88.5, Black = 6.4, Hispanic = 1.3, Other = 2.6),
    disease_state = "Rituximab-refractory indolent B-cell non-Hodgkin's lymphoma (66 percent follicular lymphoma)",
    dose_range = "Bendamustine HCl 120 mg/m2 as a 60-minute IV infusion on Days 1 and 2 of six 21-day cycles (dose reductions to 90 or 60 mg/m2 allowed for toxicity)",
    regions = "North America (multicentre phase 3 study)",
    notes = paste(
      "Owen 2010 Table 1 (total dataset, bendamustine column). Sparse",
      "sampling (up to 4 per patient) on Day 1 or 2 of Cycle 1 or 2 plus",
      "full profiles to 24 h in a subset of 12 patients. Twenty-two",
      "subjects were removed because their samples were assayed outside",
      "the validated stability period. No patient had moderate or severe",
      "hepatic impairment or severe renal impairment."
    )
  )

  ini({
    # Owen 2010 Table 2, 'Population Mean (%SEM) Estimates', Bendamustine
    # column. Table 2 names the peripheral volumes V2 and V3; Figure 1 pairs
    # Q1 with Vp1 (compartment 2) and Q2 with Vp2 (compartment 3), and that
    # pairing reproduces the published t1/2 alpha / beta / gamma of 0.29 /
    # 0.7 / 110 h exactly (see the vignette).
    lcl <- log(31.7); label("Clearance CL (L/h)") # Table 2: CL = 31.7 L/h (6.6 %SEM)
    lvc <- log(14.1); label("Central volume of distribution V1 (L)") # Table 2: V1 = 14.1 L (5.7 %SEM)
    lq <- log(0.989); label("Intercompartmental clearance Q1 to the first peripheral compartment (L/h)") # Table 2: Q1 = 0.989 L/h (9.2 %SEM)
    lvp <- log(0.92); label("First peripheral volume of distribution V2 (L)") # Table 2: V2 = 0.92 L (8.0 %SEM)
    lq2 <- log(0.159); label("Intercompartmental clearance Q2 to the second peripheral compartment (L/h)") # Table 2: Q2 = 0.159 L/h (24.5 %SEM)
    lvp2 <- log(25.2); label("Second peripheral volume of distribution V3 (L)") # Table 2: V3 = 25.2 L (33.6 %SEM)

    # IIV reported as %CV; converted as omega^2 = (CV/100)^2, the NONMEM
    # first-order approximation the authors used (the M4 column's
    # covariance 0.527 is only a valid correlation under this convention;
    # see the vignette Assumptions and deviations).
    etalcl ~ 0.111022 # Table 2: IIV on CL 33.32 %CV -> 0.3332^2
    etalvc ~ 0.024211 # Table 2: IIV on V1 15.56 %CV -> 0.1556^2
    etalvp ~ 0.049684 # Table 2: IIV on V2 22.29 %CV -> 0.2229^2
    etalvp2 ~ 0.445957 # Table 2: IIV on V3 66.78 %CV -> 0.6678^2

    propSd <- 0.3564; label("Proportional residual error (fraction)") # Table 2: RV = 35.64 %CV (18.2 %SEM)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2 + etalvp2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Dose in mg, volume in L -> mg/L = ug/mL; x1000 for ng/mL.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
