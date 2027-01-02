FDA_2004_tolterodine_study018 <- function() {
  description <- "Parent-metabolite population PK model for oral tolterodine and its active 5-hydroxymethyl metabolite (DD 01, 5-HMT) in adolescents aged 11-15 years given the prolonged-release (MR) capsule once daily (Study 018, 30 patients; sponsor's base structural model for this study as summarised in the FDA Clinical Pharmacology and Biopharmaceutics Review of the Detrol / Detrol LA pediatric exclusivity submission, NDA 21-228 / 20-771). First-order absorption with a lag time into a single tolterodine compartment; tolterodine is eliminated by a non-DD 01 clearance (CL20) and by conversion to DD 01 (CL23), which is held at a fixed 2.10-fold multiple of the DD 01 elimination clearance (CL30); DD 01 has its own volume. All parameters are apparent (oral). IIV on ka, CL20, CL23, V2 and lag time; separate proportional residual errors for tolterodine and DD 01. No covariates (the covariate model was built only on the pooled data; see FDA_2004_tolterodine_pooled)."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Detrol and Detrol LA (tolterodine tartrate), NDA 21-228 / 20-771 (Pfizer),",
    "Pediatric Exclusivity Submission (submitted 2003-10-10): Clinical",
    "Pharmacology and Biopharmaceutics Review (primary reviewer S. R. Ortiz;",
    "pharmacometrics reviewer H. Sun; team leader A. Parekh), Appendix A",
    "Pharmacometrics Review, table 'Parameter Estimates and Standard Errors",
    "for the Base Structural Model - Study 018' (review p. 57) and the model",
    "structure figure (p. 56). Signed 2004-04-12. Drugs@FDA application",
    "NDA021228 ORIG-1 (decision date 2000-12-22).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/tolterodine_DetrolLA_ClinPharmRev-21228s006.pdf",
    sep = " "
  )
  vignette <- "FDA_2004_tolterodine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "tolterodine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "tolterodine",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    central_5hmt = list(
      analyte = "5-hydroxymethyl tolterodine (DD 01)",
      units = "mg tolterodine-equivalents",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Study 018 demographic table (review p. 56); covariates were evaluated only on the pooled Study 018 + 044 model (FDA_2004_tolterodine_pooled)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Study 018 demographic table (review p. 56); not part of this base structural model."
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor metabolizer (1 = PM)",
      units = "(binary)",
      type = "binary",
      notes = "2 of 30 Study 018 patients were poor metabolizers (review p. 56); the base model carries no phenotype effect, so it describes the pooled EM + PM cohort."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "10.9-14.7 years (mean 12.9)",
    weight_range = "30.4-125.3 kg (mean 62.2)",
    sex_female_pct = 60,
    race_ethnicity = "Caucasian 86.7%, Black 13.3%",
    disease_state = "Children with urinary urgency and frequency and/or urge incontinence (overactive bladder)",
    dose_range = "Tolterodine tartrate 2 or 4 mg once daily as the prolonged-release (MR) capsule for 7-10 days",
    regions = "Multicentre (not stated in the review)",
    cyp2d6_phenotype = "28 extensive, 2 poor metabolizers",
    notes = "Study 018: open, sequential dose-escalation PK study; up to 11 samples (pre-dose and 0.5-25 h post-dose) on the PK day at steady state (day 7 or 8). Mean AGP 0.86, height 158 cm, BSA 1.66 m^2, CLCR 142.8 mL/min; 4 patients on a CYP2D6 inhibitor and 2 on a CYP3A4 inhibitor (review p. 56). NONMEM; fitted by the sponsor."
  )

  paper_specific_parameters <- c("ratio_cl_met_cl_5hmt")

  ini({
    lka <- log(0.0469)
    label("Absorption rate constant ka of tolterodine from the MR capsule (1/h)") # Study 018 table (p. 57): Ka 0.0469 (%SEM 12.8); the table's unit 'L/hr' is a misprint for 1/hr
    lcl <- log(22.9)
    label("Tolterodine clearance CL20 through intact excretion and metabolic pathways other than DD 01 (L/h)") # Study 018 table (p. 57): CL20 22.9 L/hr (%SEM 15.0)
    ratio_cl_met_cl_5hmt <- fixed(2.10)
    label("Ratio CL23/CL30 of DD 01 formation clearance to DD 01 elimination clearance (unitless)") # Study 018 table (p. 57): 'Clearance ratio: CL23/CL30' 2.10 FIXED
    lcl_5hmt <- log(79.4)
    label("DD 01 elimination clearance CL30 (L/h)") # Study 018 table (p. 57): CL30 79.4 L/hr (%SEM 10.0)
    lvc <- log(127)
    label("Tolterodine volume of distribution V2 (L)") # Study 018 table (p. 57): V2 127 L (%SEM 25.7)
    lvc_5hmt <- log(59.4)
    label("DD 01 volume of distribution V3 (L)") # Study 018 table (p. 57): V3 59.4 L (%SEM 17.2)
    ltlag <- log(0.345)
    label("Absorption lag time of tolterodine (h)") # Study 018 table (p. 57): lag time 0.345 hr (%SEM 19.4)

    # IIV printed as %CV with no stated definition; converted as exact
    # log-normal CVs, omega^2 = log(1 + CV^2). CL23 carries its own eta
    # on top of 2.10 x CL30 (the table prints no typical CL23, 'NA'). V3
    # IIV '0 FIXED' and CL30 IIV 'NE' are omitted.
    etalka ~ log(1 + 0.426^2) # Study 018 table (p. 57): IIV Ka 42.6 %CV
    etalcl ~ log(1 + 1.49^2) # Study 018 table (p. 57): IIV CL20 149 %CV
    etalcl_met ~ log(1 + 0.827^2) # Study 018 table (p. 57): IIV CL23 82.7 %CV
    etalvc ~ log(1 + 1.59^2) # Study 018 table (p. 57): IIV V2 159 %CV
    etaltlag ~ log(1 + 1.28^2) # Study 018 table (p. 57): IIV lag time 128 %CV

    propSd <- 0.324
    label("Proportional residual error SD for tolterodine (fraction)") # Study 018 table (p. 57): residual variability of TTD 32.4 %CV
    propSd_5hmt <- 0.170
    label("Proportional residual error SD for DD 01 (fraction)") # Study 018 table (p. 57): residual variability of DD 01 17.0 %CV
  })
  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    cl_5hmt <- exp(lcl_5hmt)
    cl_met <- ratio_cl_met_cl_5hmt * cl_5hmt * exp(etalcl_met)
    vc <- exp(lvc + etalvc)
    vc_5hmt <- exp(lvc_5hmt)
    tlag <- exp(ltlag + etaltlag)

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - (cl + cl_met) / vc * central
    d / dt(central_5hmt) <- cl_met / vc * central - cl_5hmt / vc_5hmt * central_5hmt
    alag(depot) <- tlag

    # mg / L x 1000 = ng/mL; DD 01 in tolterodine mass equivalents
    Cc <- 1000 * central / vc
    Cc_5hmt <- 1000 * central_5hmt / vc_5hmt

    Cc ~ prop(propSd)
    Cc_5hmt ~ prop(propSd_5hmt)
  })
}
