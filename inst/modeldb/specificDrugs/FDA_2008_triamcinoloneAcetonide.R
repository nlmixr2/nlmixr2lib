FDA_2008_triamcinoloneAcetonide <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "elimination for intranasal triamcinolone acetonide (Nasacort AQ) in",
    "adults and children 2-5 years of age with allergic rhinitis, fitted by",
    "the FDA pharmacometrics reviewer (NONMEM FOCE) to pooled data from",
    "Studies XRG5029C-1000 and XRG5029C-3502 and reported in the FDA",
    "Pediatric Clinical Pharmacology Review of NDA 20-468 S-024 (2008).",
    "Apparent clearance and apparent volume are estimated separately for",
    "adults and children (categorical population covariate). Log-normal IIV",
    "on CL/F and V/F; proportional residual error. The absorption rate",
    "constant is not printed in the review and is fixed to a value",
    "back-solved from the adult NCA Tmax.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(Pediatric Clinical Pharmacology Review, PREA) with Appendix 1",
    "Pharmacometrics Review, Nasacort AQ (triamcinolone acetonide) Nasal",
    "Spray, NDA 20-468 SE5 S-024, applicant Sanofi-Aventis, submission date",
    "November 19, 2007; reviewer and pharmacometrics reviewer Partha Roy,",
    "pharmacometrics secondary reviewer Christoffer Tornoe, acting team",
    "leader Wei Qiu; review signed August 8, 2008; Drugs@FDA action date",
    "September 19, 2008. Reviewer's analysis: Section 3.5.5.1 (p. 27) and",
    "Table 1 (p. 28).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020468s024_Triamcinolone_Clinpharm_PREA.pdf .",
    sep = " "
  )
  vignette <- "FDA_2008_triamcinoloneAcetonide"
  units <- list(time = "h", dosing = "ug", concentration = "pg/mL")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "triamcinolone acetonide",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "triamcinolone acetonide",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CHILD = list(
      description = "Child indicator (1 = pediatric patient 2-5 years of age, 0 = adult)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the pediatric or adult typical CL/F and V/F of review",
        "Table 1 (p. 28). The review modelled 'population (pediatric and",
        "adults) as a categorical covariate in the final model' (p. 27)",
        "because CL/F and V/F were constant within each group over the",
        "narrow weight ranges studied. Children were 2-5 years of age",
        "(Studies 1000 and 3502); adults were 18-50 years of age (Study",
        "1000 objectives, p. 32)."
      ),
      source_name = "Pediatrics (Table 1 rows 'Adults' / 'Pediatrics')"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Tested as a continuous covariate on CL/F and V/F (review Figure 2,",
        "p. 27) but under-predicted adult CL/F and V/F because no data lay",
        "between 30 and 50 kg; replaced by the categorical adult/pediatric",
        "covariate in the final model."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "No trend of the CL/F or V/F random effects with age after the",
        "body-size/population effect (review Figure 5, p. 30); not retained."
      )
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Not a significant covariate (review p. 27)."
    ),
    RACE = list(
      description = "Race",
      units = "(categorical)",
      type = "categorical",
      notes = "Not a significant covariate (review p. 27)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 127L,
    n_studies = 2L,
    age_range = "Children 2-5 years; adults 18-50 years",
    weight_range = "Children approximately 10-35 kg, adults approximately 50-100 kg (read from review Figures 3 and 4, pp. 28-29)",
    disease_state = "Seasonal or perennial allergic rhinitis",
    dose_range = paste(
      "Intranasal Nasacort AQ 110 ug once daily (children, Studies 1000 and",
      "3502; adults, Study 1000) or 220 ug once daily (adults, Study 1000)"
    ),
    regions = "Not stated in the review",
    notes = paste(
      "15 adults (rich sampling, Study 1000) and 112 children (sparse",
      "sampling, Studies 1000 and 3502) after the FDA reviewer's data",
      "cleaning (BLOQ samples set to missing, mis-timed pre-dose samples",
      "removed). Study 1000: 5 days of once-daily dosing; Study 3502:",
      "samples over about 20 weeks of a 6-month open-label extension."
    )
  )

  ini({
    lka <- fixed(log(4.83)); label("Absorption rate constant (1/h)") # NOT PRINTED in the review; back-solved so the adult typical tmax = ln(ka/ke)/(ka-ke) = 0.62 h, the mean of the four adult NCA Tmax means in review Table 1 (p. 7; 0.63, 0.70, 0.54, 0.61 h), with ke = 141/488 1/h from Table 1 (p. 28)
    lcl <- log(141); label("Apparent clearance CL/F, adults (L/h)") # Table 1 (p. 28), CL Adults 141 L/hr (%RSE 4.61)
    cov_child_cl <- log(69.8 / 141); label("Log-ratio of pediatric to adult CL/F (unitless)") # Table 1 (p. 28), CL Pediatrics 69.8 L/hr (%RSE 5.96); entered as log(69.8/141)
    lvc <- log(488); label("Apparent volume of distribution V/F, adults (L)") # Table 1 (p. 28), V Adults 488 L (%RSE 4.36)
    cov_child_vc <- log(275 / 488); label("Log-ratio of pediatric to adult V/F (unitless)") # Table 1 (p. 28), V Pediatrics 275 L (%RSE 9.05); entered as log(275/488)

    etalcl ~ 0.254016 # Table 1 (p. 28), IIV CL 50.4 CV% (%RSE 12.2); omega^2 = 0.504^2
    etalvc ~ 0.329476 # Table 1 (p. 28), IIV V 57.4 CV% (%RSE 12.2); omega^2 = 0.574^2

    propSd <- 0.38; label("Proportional residual error (fraction)") # Table 1 (p. 28), proportional residual error 38.0 % (%RSE 8.13)
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl + cov_child_cl * CHILD + etalcl)
    vc <- exp(lvc + cov_child_vc * CHILD + etalvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in ug and volume in L give ug/L (= ng/mL); x 1000 for pg/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
