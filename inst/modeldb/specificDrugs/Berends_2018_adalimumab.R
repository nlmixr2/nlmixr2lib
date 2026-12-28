Berends_2018_adalimumab <- function() {
  description <- paste(
    "One-compartment population PK model with first-order subcutaneous",
    "absorption and linear elimination for adalimumab in adults with Crohn's",
    "disease, developed on sparse, mostly trough therapeutic-drug-monitoring",
    "concentrations from a retrospective Dutch cohort. Apparent clearance",
    "carries proportional effects of anti-adalimumab antibodies and of weekly",
    "(versus every-other-week) dosing (Berends 2018)."
  )
  reference <- paste(
    "Berends SE, Strik AS, Van Selm JC, Lowenberg M, Ponsioen CY,",
    "D'Haens GR, Mathot RA. Explaining Interpatient Variability in",
    "Adalimumab Pharmacokinetics in Patients With Crohn's Disease.",
    "Ther Drug Monit. 2018;40(2):202-211.",
    "doi:10.1097/FTD.0000000000000494.",
    "Final-model parameter values from Table 5; clearance covariate model",
    "from the CL/F equation in Results 'Population PK Analysis'."
  )
  vignette <- "Berends_2018_adalimumab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "adalimumab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "adalimumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    ADA_POS = list(
      description = "Clinically relevant anti-adalimumab antibodies, 1 = present, 0 = absent",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (AAA absent)",
      notes = paste(
        "Proportional effect on CL/F, (1 + 3.14 * ADA_POS), i.e. a 4.14-fold",
        "higher CL/F when anti-adalimumab antibodies (AAA) are present",
        "(Results CL/F equation; Table 5 row 'AAA-CL/F' = 3.14). AAA were",
        "measured with a drug-sensitive antigen-binding test (Sanquin); a",
        "patient was classed AAA-positive when the titer exceeded 12 AU/mL on",
        "at least one occasion combined with an adalimumab concentration",
        "below 5.0 mg/L (Methods 'Sample Analysis'). 17 of 96 patients (18%)",
        "were AAA-positive (Table 2)."
      ),
      source_name = "AAA"
    ),
    REGI_QW = list(
      description = "1 = adalimumab dosed every week, 0 = every other week",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (every-other-week dosing)",
      notes = paste(
        "Proportional effect on CL/F, (1 + 0.40 * REGI_QW): CL/F is 40%",
        "higher in patients dosed every week than every other week (Results",
        "CL/F equation term 'DOSING', 'every week (1) or every other week",
        "(0)'; Table 5 row 'Dosing-CL/F' = 0.40). 25% of samples came from",
        "weekly dosing (Table 2). Dosing regimen and clinical disease",
        "activity were both significant in forward inclusion; the authors",
        "read dosing regimen as a possible surrogate for disease activity",
        "(Discussion), so it should not be used to predict the clearance",
        "change from switching an individual patient to weekly dosing."
      ),
      source_name = "DOSING"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Allometric scaling of CL/F (fixed exponent 0.75 or estimated) did not improve the OFV or goodness-of-fit and was discarded (Results 'Population PK Analysis')."
    ),
    CRP = list(
      description = "Serum C-reactive protein",
      units = "mg/L",
      type = "continuous",
      notes = "Significant on CL/F in forward inclusion (P < 0.05) but removed in backward elimination (P < 0.01) (Results 'Population PK Analysis')."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 96L,
    n_studies = 1L,
    age_range = "median 38 years (IQR 32-44)",
    weight_range = "median 65 kg (IQR 58-76)",
    sex_female_pct = 64,
    race_ethnicity = "Not reported (single-centre Dutch cohort).",
    disease_state = "Adults with Crohn's disease on adalimumab induction and maintenance treatment with at least one routine adalimumab serum concentration.",
    dose_range = paste(
      "Subcutaneous adalimumab per standard guidelines (induction then",
      "maintenance); 75% of samples on every-other-week and 25% on weekly",
      "dosing (Table 2). Individual dose amounts are not tabulated."
    ),
    regions = "Academic Medical Center, Amsterdam, the Netherlands (2006-2015).",
    albumin_median = "43 g/L (IQR 40-45)",
    crp_median = "3.4 mg/L (IQR 1.3-7.4)",
    ada_positive = "17 patients (18%)",
    prior_anti_tnf_pct = 67,
    thiopurines_pct = 22,
    methotrexate_pct = 8,
    notes = paste(
      "Retrospective chart review (Table 2): 96 patients, 178 treatment",
      "courses, 181 adalimumab serum concentrations (median 9 mg/L, IQR",
      "5-13), mostly troughs at day 7 or 14 after dose. Six samples below",
      "the LLOQ of 0.01 mg/L and one sample 50 days after dose were",
      "discarded. 9% of samples were from induction and 91% from",
      "maintenance. NONMEM 7.3, FOCE with interaction; 2000-sample",
      "bootstrap stratified on AAA status."
    )
  )

  ini({
    lka <- fixed(log(0.2)); label("First-order SC absorption rate constant ka (1/day)") # Table 5 row 'Ka (/d)' = 0.2 (fix); Discussion 'fixed to a value of 0.2/d'
    lcl <- log(0.324); label("Apparent clearance CL/F for an AAA-negative patient on every-other-week dosing (L/day)") # Results CL/F equation '0.324 * (1 + 3.14*AAA) * (1 + 0.40*DOSING)'; Table 5 row 'CL/F (L/d)' = 0.32 (8%)
    lvc <- log(4.07); label("Apparent volume of distribution V/F (L)") # Table 5 row 'V/F (L)' = 4.07 (27%)

    cov_ada_cl <- 3.14; label("Proportional AAA effect on CL/F, applied as (1 + cov_ada_cl * ADA_POS) (fraction)") # Table 5 row 'AAA-CL/F' = 3.14 (24%); Results CL/F equation
    cov_regi_qw_cl <- 0.40; label("Proportional weekly-dosing effect on CL/F, applied as (1 + cov_regi_qw_cl * REGI_QW) (fraction)") # Table 5 row 'Dosing-CL/F' = 0.40 (23%); Results CL/F equation

    # IIV on CL/F only (could not be estimated on V/F, Results). Reported as a
    # percentage without a stated definition; read as a log-normal CV.
    etalcl ~ log(1 + 0.491^2) # Table 5 row 'IIV-CL/F (%)' = 49.1% (12%)

    propSd <- 0.30; label("Proportional residual error (fraction)") # Table 5 row 'Proportional error' = 0.30 (9%)
    addSd <- 1.02; label("Additive residual error (mg/L)") # Table 5 row 'Additive error (mg/L)' = 1.02 (23%)
  })

  model({
    # Results: CL/F = 0.324 * (1 + 3.14 * AAA) * (1 + 0.40 * DOSING)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) *
      (1 + cov_ada_cl * ADA_POS) *
      (1 + cov_regi_qw_cl * REGI_QW)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and V/F in L give mg/L
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
