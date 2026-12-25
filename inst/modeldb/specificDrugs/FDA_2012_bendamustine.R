FDA_2012_bendamustine <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for bendamustine in 43",
    "pediatric patients (aged 1-19 years) with relapsed or refractory acute",
    "leukemia (ALL or AML) from Cephalon Study C18083/2046 (Population PK",
    "Report No. CP-11-002), reported in the FDA Pediatric Clinical Pharmacology",
    "Review of TREANDA (NDA 022249 SUPPL-12 / SDN252, decision date",
    "2012-06-26, Table 1). Zero-order IV infusion input (60 minutes) and",
    "first-order elimination; all four disposition parameters (CL, Vc, Vp, Q)",
    "scale linearly with body surface area (BSA), with exponential",
    "inter-individual variability on CL only (31.94% CV). The log-scale",
    "residual error point estimate was blank in Table 1 of the FDA review and",
    "is encoded as zero. Doses in mg; plasma concentrations in ng/mL."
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
    "Table 6; Study C18083/2046) and verified by the FDA pharmacometrics",
    "reviewer. Companion publication: Darwish M et al. (2014) Curr Med Res",
    "Opin 30(11):2383-2392, doi:10.1185/03007995.2014.941976 (all parameter",
    "values here are taken exclusively from the FDA review).",
    sep = " "
  )
  vignette <- "FDA_2012_bendamustine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Bendamustine is administered as a 60-minute intravenous infusion into
  # `central` (amt in mg). With clearances in L/h and volumes in L,
  # central / vc is mg/L (= ug/mL), multiplied by 1000 to yield ng/mL.
  compartmentData <- list(
    central = list(analyte = "bendamustine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bendamustine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "All four structural parameters (CL, Vc, Vp, Q) are scaled linearly by",
        "BSA (Parameter = coefficient * BSA; Pharmacometrics Review Table 1",
        "footnote a, p. 18). Pediatric cohort BSA ranged from 0.5 to 1.9 m^2",
        "with a mean of 1.1 m^2 (Section 2.2.7, p. 5). The BSA calculation",
        "formula is not stated in the review."
      ),
      source_name = "BSA"
    )
  )

  # Covariates screened graphically and by forward selection / backward
  # elimination after BSA scaling (Pharmacometrics Review Section 4.4.1.1,
  # Figures 4 and 5, pp. 23-26) and NOT retained in the final model.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against IIV on CL (Figure 4, p. 24); not retained after BSA scaling. Cohort range 1-19 years, median 10 years (Section 2.2.7, p. 5).",
      source_name = "Age"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against IIV on CL (Figure 4, p. 25); not retained after BSA scaling. Cohort values in Figure 4 span approximately 10-70 kg.",
      source_name = "Weight"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against IIV on CL (Figure 4, p. 24); not retained after BSA scaling.",
      source_name = "Body Mass Index"
    ),
    CRCL = list(
      description = "Glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against IIV on CL (Figure 4, p. 25, labeled 'Glomular Filtration Rate', range approximately 100-400); not retained after BSA scaling. Exact estimating equation and units not stated in the review.",
      source_name = "GFR"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened against IIV on CL (Figure 5, p. 26: 30 male, 13 female); not retained. Reviewer noted a slight numerical difference likely reflecting unestimated IIV on Vc.",
      source_name = "Gender"
    ),
    RACE_WHITE = list(
      description = "White / Caucasian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-White)",
      notes = "Screened against IIV on CL (Figure 5, p. 26: N = 16 Caucasian of 43); not retained.",
      source_name = "Race (Caucasian)"
    ),
    RACE_BLACK = list(
      description = "Black / African American race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black)",
      notes = "Screened against IIV on CL (Figure 5, p. 26: N = 2 Black of 43); not retained.",
      source_name = "Race (Black)"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = "Screened against IIV on CL (Figure 5, p. 26: N = 11 Asian of 43); not retained.",
      source_name = "Race (Asian)"
    ),
    RACE_HISPANIC = list(
      description = "Hispanic ethnicity indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Hispanic)",
      notes = "Screened against IIV on CL (Figure 5, p. 26: N = 14 Hispanic of 43); not retained.",
      source_name = "Race (Hispanic)"
    ),
    CONMED_CYP3A4_INH = list(
      description = "Concomitant CYP3A4 inhibitor indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant CYP3A4 inhibitor)",
      notes = "Screened against IIV on CL (Figure 5, p. 26: 23 Yes, 20 No); not retained.",
      source_name = "Concomitant CYP3A4 Inhibitors (CINH)"
    ),
    CONMED_CYP3A4_IND = list(
      description = "Concomitant CYP3A4 inducer indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant CYP3A4 inducer)",
      notes = "Screened against IIV on CL (Figure 5, p. 26: 9 Yes, 34 No); not retained.",
      source_name = "Concomitant CYP3A4 Inducers (CIND)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 43L,
    n_studies = 1L,
    age_range = "1-19 years",
    age_median = "10 years",
    bsa_range = "0.5-1.9 m^2 (mean 1.1 m^2)",
    sex_female_pct = 30.2,
    race_ethnicity = c(White = 37.2, Black = 4.7, Asian = 25.6, Hispanic = 32.6),
    disease_state = "Relapsed or refractory pediatric acute leukemia (ALL or AML)",
    dose_range = "90 mg/m^2 (n = 5, phase 1) or 120 mg/m^2 (n = 38: 6 phase 1 + 32 phase 2) IV over 60 minutes on days 1 and 2 of a 21-day cycle",
    notes = paste(
      "Study C18083/2046 (Cephalon Population PK Report No. CP-11-002; FDA",
      "Clinical Pharmacology Review Section 2.2.7 p. 5, Section 3.1.1 p. 17,",
      "and Figure 5 p. 26). 30 male and 13 female pediatric patients; age",
      "subgroups at 120 mg/m^2 were 1-6 y (n = 14), 7-11 y (n = 11), and",
      "12-21 y (n = 13) per Pharmacometrics Review Figure 1 (p. 15). Blood",
      "samples were collected on day 1 pre-dose, end of infusion, and 3, 6,",
      "10, and 24 h post-start of infusion; 24-hour samples were excluded",
      "from the population PK analysis because sparse sampling did not",
      "characterize the third (terminal) phase. Fitted in NONMEM VI on",
      "log-transformed plasma concentrations (MVOF = 125.800; CL eta",
      "shrinkage = 5.3%)."
    )
  )

  ini({
    # Structural parameters scaled linearly to BSA (Table 1, p. 18;
    # Sponsor Population PK Report No. CP-11-002, Table 6).
    # Vp and Q were highly correlated (r^2 = 0.90, Table 1 footnote b).
    lcl <- log(14.2);   label("Clearance per unit BSA (L/h/m^2)")                  # Table 1 (p. 18): CL = 14.2 L/h/m^2 (%SEM 10.8%)
    lvc <- log(6.34);   label("Central volume of distribution per unit BSA (L/m^2)") # Table 1 (p. 18): Vc = 6.34 L/m^2 (%SEM 11.1%)
    lvp <- log(0.132);  label("Peripheral volume of distribution per unit BSA (L/m^2)") # Table 1 (p. 18): Vp = 0.132 L/m^2 (%SEM 23.9%)
    lq  <- log(0.0626); label("Intercompartmental clearance per unit BSA (L/h/m^2)") # Table 1 (p. 18): Q = 0.0626 L/h/m^2 (%SEM 30.0%)

    # Inter-individual variability (exponential error on CL only; Vc, Vp, Q
    # not estimated per Table 1, p. 18).
    # CV = 31.94% -> omega^2 = log(0.3194^2 + 1) = 0.097145.
    etalcl ~ 0.09714  # Table 1 (p. 18): IIV CL = 31.94% CV (%SEM 27.7%, shrinkage 5.3%); omega^2 = log(0.3194^2 + 1)

    # Residual variability: log error model (additive SD on natural-log
    # concentration). The point estimate cell in Table 1 (p. 18) is blank in
    # the FDA review PDF (%SEM = 7.0% is printed) and is not stated elsewhere
    # in the review, so it is encoded as zero rather than invented.
    expSd <- fixed(0); label("Additive log-scale residual SD; not reported in the source (unitless)") # Table 1 (p. 18): RV (SD) blank in source PDF (%SEM 7.0%)
  })

  model({
    # Individual parameters scaled linearly by BSA (Table 1 footnote a, p. 18).
    cl <- exp(lcl + etalcl) * BSA
    vc <- exp(lvc) * BSA
    vp <- exp(lvp) * BSA
    q  <- exp(lq) * BSA

    # Micro-constants (1/h).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODE system (amounts in mg, time in h).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                  k12 * central - k21 * peripheral1

    # Plasma bendamustine concentration in ng/mL (mg/L * 1000 = ng/mL).
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
