FDA_2004_tolterodine_study044 <- function() {
  description <- "Parent-metabolite population PK model for oral tolterodine and its active 5-hydroxymethyl metabolite (DD 01, 5-HMT) in children aged 5-10 years given the immediate-release (IR) tablet twice daily (Study 044, 33 patients; sponsor's base structural model for this study as summarised in the FDA Clinical Pharmacology and Biopharmaceutics Review of the Detrol / Detrol LA pediatric exclusivity submission, NDA 21-228 / 20-771). First-order absorption without a lag time into a single tolterodine compartment; tolterodine is eliminated by a non-DD 01 clearance (CL20) and by conversion to DD 01 (CL23), which is held at a fixed 2.10-fold multiple of the DD 01 elimination clearance (CL30); DD 01 has its own volume. All parameters are apparent (oral). IIV on CL20, CL23 and V2; separate proportional residual errors for tolterodine and DD 01. No covariates (the covariate model was built only on the pooled data; see FDA_2004_tolterodine_pooled)."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Detrol and Detrol LA (tolterodine tartrate), NDA 21-228 / 20-771 (Pfizer),",
    "Pediatric Exclusivity Submission (submitted 2003-10-10): Clinical",
    "Pharmacology and Biopharmaceutics Review (primary reviewer S. R. Ortiz;",
    "pharmacometrics reviewer H. Sun; team leader A. Parekh), Appendix A",
    "Pharmacometrics Review, table 'Parameter Estimates and Standard Errors",
    "for the Base Structural Model - Study 044' (review p. 59) and the model",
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
      notes = "Study 044 demographic table (review p. 58); covariates were evaluated only on the pooled Study 018 + 044 model (FDA_2004_tolterodine_pooled)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Study 044 demographic table (review p. 58); not part of this base structural model."
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor metabolizer (1 = PM)",
      units = "(binary)",
      type = "binary",
      notes = "3 of 33 Study 044 patients were poor metabolizers (review p. 58); the base model carries no phenotype effect, so it describes the pooled EM + PM cohort."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 1L,
    age_range = "5.0-10.2 years (mean 7.38)",
    weight_range = "17-39 kg (mean 26.8)",
    sex_female_pct = 39.4,
    race_ethnicity = "Caucasian 93.9%, Black 3.0%, Other 3.0%",
    disease_state = "Children with urinary urgency and frequency and/or urge incontinence (overactive bladder)",
    dose_range = "Tolterodine tartrate 0.5, 1 or 2 mg twice daily as the immediate-release (IR) tablet for 14 days",
    regions = "Not stated in the review",
    cyp2d6_phenotype = "30 extensive, 3 poor metabolizers",
    notes = "Study 044: open, uncontrolled dose-escalation safety and PK study; samples pre-dose and 0.5-3 h after the first dose (day 1) and pre-dose and 0.5-8 h after the last dose (day 14, steady state). Mean AGP 0.84, height 125 cm, BSA 0.98 m^2, CLCR 80.2 mL/min; 1 patient on a CYP3A4 inhibitor (review p. 58). NONMEM; fitted by the sponsor."
  )

  paper_specific_parameters <- c("ratio_cl_met_cl_5hmt")

  ini({
    lka <- log(0.214)
    label("Absorption rate constant ka of tolterodine from the IR tablet (1/h)") # Study 044 table (p. 59): Ka 0.214 (%SEM 5.5); the table's unit 'L/hr' is a misprint for 1/hr
    lcl <- log(10.3)
    label("Tolterodine clearance CL20 through intact excretion and metabolic pathways other than DD 01 (L/h)") # Study 044 table (p. 59): CL20 10.3 L/hr (%SEM 15.3)
    ratio_cl_met_cl_5hmt <- fixed(2.10)
    label("Ratio CL23/CL30 of DD 01 formation clearance to DD 01 elimination clearance (unitless)") # Study 044 table (p. 59): 'Clearance ratio: CL23/CL30' 2.10 FIXED
    lcl_5hmt <- log(37.8)
    label("DD 01 elimination clearance CL30 (L/h)") # Study 044 table (p. 59): CL30 37.8 L/hr (%SEM 14.6)
    lvc <- log(18.1)
    label("Tolterodine volume of distribution V2 (L)") # Study 044 table (p. 59): V2 18.1 L (%SEM 23.3)
    lvc_5hmt <- log(3.74)
    label("DD 01 volume of distribution V3 (L)") # Study 044 table (p. 59): V3 3.74 L (%SEM 61.2)

    # IIV printed as %CV with no stated definition; converted as exact
    # log-normal CVs, omega^2 = log(1 + CV^2). CL23 carries its own eta
    # on top of 2.10 x CL30 (the table prints no typical CL23, 'NA'). Ka
    # IIV '0 FIXED' and CL30 / V3 IIV 'NE' are omitted; the lag time is
    # '0 FIXED', so the model has no lag.
    etalcl ~ log(1 + 1.44^2) # Study 044 table (p. 59): IIV CL20 144 %CV
    etalcl_met ~ log(1 + 0.574^2) # Study 044 table (p. 59): IIV CL23 57.4 %CV
    etalvc ~ log(1 + 1.24^2) # Study 044 table (p. 59): IIV V2 124 %CV

    propSd <- 0.385
    label("Proportional residual error SD for tolterodine (fraction)") # Study 044 table (p. 59): residual variability of TTD 38.5 %CV
    propSd_5hmt <- 0.373
    label("Proportional residual error SD for DD 01 (fraction)") # Study 044 table (p. 59): residual variability of DD 01 37.3 %CV
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    cl_5hmt <- exp(lcl_5hmt)
    cl_met <- ratio_cl_met_cl_5hmt * cl_5hmt * exp(etalcl_met)
    vc <- exp(lvc + etalvc)
    vc_5hmt <- exp(lvc_5hmt)

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - (cl + cl_met) / vc * central
    d / dt(central_5hmt) <- cl_met / vc * central - cl_5hmt / vc_5hmt * central_5hmt

    # mg / L x 1000 = ng/mL; DD 01 in tolterodine mass equivalents
    Cc <- 1000 * central / vc
    Cc_5hmt <- 1000 * central_5hmt / vc_5hmt

    Cc ~ prop(propSd)
    Cc_5hmt ~ prop(propSd_5hmt)
  })
}
