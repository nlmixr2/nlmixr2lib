FDA_2012_bendamustine_m3 <- function() {
  description <- paste(
    "Two-compartment population PK model for the active bendamustine",
    "metabolite gamma-hydroxy-bendamustine (M3) in 42 pediatric patients",
    "(aged 1-19 years) with relapsed or refractory acute leukemia (ALL or AML)",
    "from Cephalon Study C18083/2046 (Population PK Report No. CP-11-002),",
    "reported in the FDA Pediatric Clinical Pharmacology Review of TREANDA",
    "(NDA 022249 SUPPL-12 / SDN252, decision date 2012-06-26, Table 2).",
    "Fitted independently of the parent model using zero-order input set to",
    "the bendamustine IV infusion rate (60 minutes, representing M3 formation)",
    "and first-order elimination. All four apparent disposition parameters",
    "(CL/F, Vc/F, Vp/F, Q/F) scale linearly with body surface area (BSA),",
    "with exponential inter-individual variability on CL/F only (26.81% CV)",
    "and log-scale residual error (SD 0.462). Doses are parent bendamustine",
    "amounts in mg; plasma M3 concentrations in ng/mL."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). Clinical Pharmacology Review (including Pharmacometrics",
    "Review): TREANDA (bendamustine hydrochloride) Injection, NDA 022249",
    "SUPPL-12 (sNDA 22-249/SDN252, Prior Approval Labeling Supplement; OCP",
    "reviewer Young Jin Moon, Ph.D.; pharmacometrics reviewer Justin Earp,",
    "Ph.D.; OCP team leader Qi Liu, Ph.D.; pharmacometrics team leader",
    "Christine Garnett, Pharm.D.; signed 2012-06-01; decision date 2012-06-26;",
    "Reference ID 3137986). Available at:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/022249Orig1s012_bendamustine%20clinpharm_bpca.pdf.",
    "Model fitted by the sponsor (Cephalon Population PK Report No. CP-11-002,",
    "Table 8; Study C18083/2046) and verified by the FDA pharmacometrics",
    "reviewer. Companion publication: Darwish M et al. (2014) Curr Med Res",
    "Opin 30(11):2383-2392, doi:10.1185/03007995.2014.941976 (all parameter",
    "values here are taken exclusively from the FDA review).",
    sep = " "
  )
  vignette <- "FDA_2012_bendamustine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # The sponsor modeled M3 independently by dosing the parent bendamustine
  # infusion amount (mg over 60 minutes) directly into `central` to represent
  # the zero-order rate of M3 formation, so CL/F, Vc/F, Vp/F, and Q/F are
  # apparent parameters scaled by the unknown fraction of bendamustine
  # converted to M3 (Pharmacometrics Review Section 3.1.1, p. 18).
  compartmentData <- list(
    central = list(analyte = "gamma-hydroxy-bendamustine (M3)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "gamma-hydroxy-bendamustine (M3)", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "All four apparent structural parameters (CL/F, Vc/F, Vp/F, Q/F) are",
        "scaled linearly by BSA (Parameter = coefficient * BSA; Pharmacometrics",
        "Review Table 2 footnote a, p. 18). Pediatric cohort BSA ranged from",
        "0.5 to 1.9 m^2 with a mean of 1.1 m^2 (Section 2.2.7, p. 5). The BSA",
        "calculation formula is not stated in the review."
      ),
      source_name = "BSA"
    )
  )

  # Covariates screened graphically and by forward selection / backward
  # elimination after BSA scaling (Pharmacometrics Review Section 4.4.1.2,
  # Figures 7 and 8, pp. 26-30) and NOT retained in the final model.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against IIV on CL/F (Figure 7, p. 28); not retained after BSA scaling. Cohort range 1-19 years, median 10 years (Section 2.2.7, p. 5).",
      source_name = "Age"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against IIV on CL/F (Figure 7, p. 28); not retained after BSA scaling.",
      source_name = "Weight"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against IIV on CL/F (Figure 7, p. 28); not retained after BSA scaling.",
      source_name = "Body Mass Index"
    ),
    CRCL = list(
      description = "Glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against IIV on CL/F (Figure 7, p. 29, labeled 'Glomular Filtration Rate'); not retained after BSA scaling.",
      source_name = "GFR"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened against IIV on CL/F (Figure 8, p. 29: 30 male, 12 female); not retained.",
      source_name = "Gender"
    ),
    RACE_WHITE = list(
      description = "White / Caucasian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-White)",
      notes = "Screened against IIV on CL/F (Figure 8, p. 29: N = 16 Caucasian of 42); not retained.",
      source_name = "Race (Caucasian)"
    ),
    RACE_BLACK = list(
      description = "Black / African American race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black)",
      notes = "Screened against IIV on CL/F (Figure 8, p. 29: N = 2 Black of 42); not retained.",
      source_name = "Race (Black)"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = "Screened against IIV on CL/F (Figure 8, p. 29: N = 11 Asian of 42); not retained.",
      source_name = "Race (Asian)"
    ),
    RACE_HISPANIC = list(
      description = "Hispanic ethnicity indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Hispanic)",
      notes = "Screened against IIV on CL/F (Figure 8, p. 29: N = 13 Hispanic of 42); not retained.",
      source_name = "Race (Hispanic)"
    ),
    CONMED_CYP3A4_INH = list(
      description = "Concomitant CYP3A4 inhibitor indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant CYP3A4 inhibitor)",
      notes = "Screened against IIV on CL/F (Figure 8, p. 30: 22 Yes, 20 No); not retained.",
      source_name = "Concomitant CYP3A4 Inhibitors (CINH)"
    ),
    CONMED_CYP3A4_IND = list(
      description = "Concomitant CYP3A4 inducer indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant CYP3A4 inducer)",
      notes = "Screened against IIV on CL/F (Figure 8, p. 30: 9 Yes, 33 No); not retained.",
      source_name = "Concomitant CYP3A4 Inducers (CIND)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 42L,
    n_studies = 1L,
    age_range = "1-19 years",
    age_median = "10 years",
    bsa_range = "0.5-1.9 m^2 (mean 1.1 m^2)",
    sex_female_pct = 28.6,
    race_ethnicity = c(White = 38.1, Black = 4.8, Asian = 26.2, Hispanic = 31.0),
    disease_state = "Relapsed or refractory pediatric acute leukemia (ALL or AML)",
    dose_range = "90 mg/m^2 (n = 5) or 120 mg/m^2 (n = 37) bendamustine IV over 60 minutes on days 1 and 2 of a 21-day cycle",
    notes = paste(
      "Study C18083/2046 (Cephalon Population PK Report No. CP-11-002; FDA",
      "Pharmacometrics Review Table 2 p. 18, Table 4 p. 21, and Figure 8",
      "pp. 29-30). 30 male and 12 female pediatric patients (1 fewer patient",
      "than the 43-patient parent bendamustine analysis set; 37 patients in",
      "the 120 mg/m^2 cohort: 13 aged 1-6 y, 11 aged 7-11 y, 13 aged 12-21 y",
      "per Figure 1 p. 15). Fitted in NONMEM VI on log-transformed plasma M3",
      "concentrations."
    )
  )

  ini({
    # Apparent structural parameters scaled linearly to BSA (Table 2, p. 18;
    # Sponsor Population PK Report No. CP-11-002, Table 8).
    # Vp/F and Q/F were highly correlated (r^2 = 0.92), and CL/F and Vc/F
    # were highly correlated (r^2 = 0.87, Table 2 footnote b).
    lcl <- log(204);  label("Apparent clearance CL/F per unit BSA (L/h/m^2)")            # Table 2 (p. 18): CL/F = 204 L/h/m^2 (%SEM 12.0%)
    lvc <- log(119);  label("Apparent central volume Vc/F per unit BSA (L/m^2)")         # Table 2 (p. 18): Vc/F = 119 L/m^2 (%SEM 14.2%)
    lvp <- log(14.8); label("Apparent peripheral volume Vp/F per unit BSA (L/m^2)")      # Table 2 (p. 18): Vp/F = 14.8 L/m^2 (%SEM 16.7%)
    lq  <- log(5.46); label("Apparent intercompartmental clearance Q/F per unit BSA (L/h/m^2)") # Table 2 (p. 18): Q/F = 5.46 L/h/m^2 (%SEM 19.0%)

    # Inter-individual variability (exponential error on CL/F only; Vc/F,
    # Vp/F, Q/F not estimated per Table 2, p. 18).
    # CV = 26.81% -> omega^2 = log(0.2681^2 + 1) = 0.069410.
    etalcl ~ 0.06941  # Table 2 (p. 18): IIV CL/F = 26.81% CV (%SEM 19.6%); omega^2 = log(0.2681^2 + 1)

    # Residual variability: log error model (additive SD on natural-log
    # concentration).
    expSd <- 0.462; label("Additive log-scale residual SD (unitless)") # Table 2 (p. 18): RV (SD) = 0.462 log concentration unit (%SEM 10.3%)
  })

  model({
    # Individual apparent parameters scaled linearly by BSA (Table 2 footnote a, p. 18).
    cl <- exp(lcl + etalcl) * BSA
    vc <- exp(lvc) * BSA
    vp <- exp(lvp) * BSA
    q  <- exp(lq) * BSA

    # Micro-constants (1/h).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODE system driven by parent bendamustine IV infusion
    # amount (mg, time in h).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                  k12 * central - k21 * peripheral1

    # Plasma M3 concentration in ng/mL (mg/L * 1000 = ng/mL).
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
