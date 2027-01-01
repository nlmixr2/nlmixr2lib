FDA_2019_liraglutide <- function() {
  description <- paste(
    "One-compartment population PK model with first-order subcutaneous",
    "absorption for liraglutide (VICTOZA) in pediatric (10 to <18 years) and",
    "adult subjects with type 2 diabetes mellitus, fitted by the sponsor",
    "(Novo Nordisk) to pooled data from four clinical trials (NN2211-3659,",
    "NN2211-1800, NN2211-3534, and NN2211-3673; N = 116, 1,117 samples) and",
    "reviewed in the FDA Pediatric Clinical Pharmacology Review for NDA",
    "022341 SUPPL-31 (approved 2019-06-17). Body weight, sex, and pediatric",
    "age category act on both CL/F and V/F relative to a 90 kg adult female",
    "reference subject.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Clinical Pharmacology Review (Pediatric Clinical Pharmacology",
    "Review) for Victoza (liraglutide), NDA 022341 SUPPL-31, approved June 17,",
    "2019 (signed May 30-31, 2019; Reference ID 4441266; Section 2.2.2,",
    "Table 2 p. 8, Table 3 p. 9, Table 4 p. 10, Figure 5 pp. 9-10).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/429_22341S31%20liraglutide%20clinpharm%20bpca_0.pdf",
    sep = " "
  )
  vignette <- "FDA_2019_liraglutide"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")
  # Time in hours; subcutaneous doses in nmol; plasma concentrations in nmol/L
  # (nM), matching Figure 5 (nmol/L), Table 5 (AUCss in nmol.h/L), Figure 4
  # (nM*h), and Figure 6 (nmol/L). Liraglutide MW = 3751.2 g/mol, so clinical
  # subcutaneous doses convert as 0.3 mg = 79.97 nmol, 0.6 mg = 159.95 nmol,
  # 1.2 mg = 319.90 nmol, and 1.8 mg = 479.85 nmol (same MW used by the
  # sibling CarlssonPetri_2015_liraglutide, Overgaard_2016_liraglutide, and
  # Watson_2010_liraglutide models).

  compartmentData <- list(
    depot = list(
      analyte = "liraglutide",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "liraglutide",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on both CL/F and V/F centered at the 90 kg reference",
        "subject weight stated in Section 2.2.2 and Figure 5 (pp. 8, 10;",
        "matching the sibling CarlssonPetri_2015_liraglutide model on three",
        "of the same four trials). Observed range across the four pooled",
        "trials: 41.8-214.4 kg, mean 96 kg, SD 29.3 kg (Table 3, p. 9).",
        sep = " "
      ),
      source_name = "Body weight"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the review's reference category",
      notes = paste(
        "Table 2 (p. 8) prints multiplicative sex ratios of 1.38 on CL/F and",
        "1.44 on V/F; Table 4 (p. 10) labels these 'Male effect on CL' and",
        "'Male effect on V' and Figure 5 (pp. 8, 10) identifies a female",
        "subject weighing 90 kg as the reference profile. Implemented as",
        "cov_sex_cl^(1 - SEXF) and cov_sex_vc^(1 - SEXF) so SEXF = 1 (female)",
        "evaluates to 1.00 (reference) and SEXF = 0 (male) evaluates to",
        "1.38 on CL/F and 1.44 on V/F.",
        sep = " "
      ),
      source_name = "Sex"
    ),
    CHILD = list(
      description = "Indicator for pediatric population (10 to <18 years), 0 = adult",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (adult) is the review's reference category",
      notes = paste(
        "Binary indicator distinguishing pediatric T2D subjects (10 to <18 y,",
        "Trials NN2211-3659 and NN2211-1800, N = 72) from adult T2D subjects",
        "(33-73 y, Trials NN2211-3534 and NN2211-3673, N = 44). Table 2 (p. 8)",
        "prints multiplicative ratios of 0.918 on CL/F (95% CI 0.737-1.10)",
        "and 0.649 on V/F (95% CI 0.337-0.961). Although the review notes",
        "pediatric status was not a statistically significant covariate on PK",
        "overall, both estimates are retained in the sponsor's full PK model",
        "(Table 2) and used in Figure 5, so they are encoded as published.",
        sep = " "
      ),
      source_name = "Paediatric"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 116L, # 72 pediatric (59 Trial 3659 + 13 Trial 1800) + 44 adult (12 Trial 3534 + 32 Trial 3673); Table 3, p. 9
    n_studies = 4L, # NN2211-3659, NN2211-1800, NN2211-3534, NN2211-3673; Section 2.2.2, p. 8
    age_range = "10-73 years overall, mean 29.2 (SD 20.4) years (Trial 3659: 10-16 y, mean 13.9; Trial 1800: 10-17 y, mean 14.6; Trial 3534: 54-73 y, mean 64.3; Trial 3673: 33-68 y, mean 49.9)",
    weight_range = "41.8-214.4 kg overall, mean 96 (SD 29.3) kg (Trial 3659: 41.8-201.7; Trial 1800: 57.3-214.4; Trial 3534: 71.6-104.1; Trial 3673: 57.7-140.1)",
    bmi_range = "21.2-81.2 kg/m^2 overall, mean 34.4 (SD 9.8) kg/m^2",
    sex_female_pct = 50.9, # 59/116 female: 36/59 (61%) Trial 3659, 6/12 (50%) Trial 3534, 9/32 (28.1%) Trial 3673, 8/13 (61.5%) Trial 1800; Table 3, p. 9
    race_ethnicity = c(
      White = 70.7,
      Black = 15.5,
      Asian = 9.5,
      American_Indian_or_Alaska_Native = 1.7,
      Other = 2.6,
      Hispanic_or_Latino = 26.7
    ), # Table 3, p. 9 (ethnicity reported separately: 72.4% Not Hispanic or Latino, 26.7% Hispanic or Latino, 0.9% Not known)
    disease_state = "Type 2 diabetes mellitus in pediatric (10 to <18 years) and adult subjects",
    dose_range = "0.3-1.8 mg once daily subcutaneously (Trial 1800 escalated 0.3, 0.6, 0.9, 1.2, 1.8 mg weekly; Trial 3659 FPG-guided escalation 0.6, 1.2, 1.8 mg QD; adult comparator Trials 3534 and 3673 steady-state 1.8 mg QD)",
    trials = c("NN2211-3659", "NN2211-1800", "NN2211-3534", "NN2211-3673"),
    notes = "Pooled four-trial analysis comprising 1,117 PK samples (557 in 72 pediatric patients and 560 in 44 adult patients; Section 2.2.2, p. 8). Baseline demographics tabulated in Table 3 (p. 9; source: Table 5-1 in applicant's modeling report Version 1.0, 13 November 2018). Extends CarlssonPetri_2015_liraglutide (which pooled NN2211-1800, 3534, and 3673, N = 57) by adding the Phase 3 pediatric trial NN2211-3659 (ELLIPSE, N = 59)."
  )

  ini({
    # Structural parameters (Table 2, p. 8, 'Parameter estimates for the full
    # PK model'; source: Table 2 in Appendix H of applicant's modeling report
    # Version 1.0, 13 November 2018). Units (1/h, L/h, L) confirmed in Table 4
    # (p. 10). Reference subject: adult female weighing 90 kg (Section 2.2.2
    # and Figure 5, pp. 8, 10).
    lka <- log(0.0693); label("Absorption rate constant (1/h)") # Table 2, p. 8: KA = 0.0693 (95% CI 0.0644-0.0742, RSE 3.62%)
    lcl <- log(1.14); label("Apparent clearance for reference 90 kg adult female (L/h)") # Table 2, p. 8: CL/F = 1.14 (95% CI 0.935-1.34, RSE 9.09%)
    lvc <- log(18.4); label("Apparent volume of distribution for reference 90 kg adult female (L)") # Table 2, p. 8: V/F = 18.4 (95% CI 14.1-22.8, RSE 12.1%)

    # Covariate effects on CL/F and V/F (Table 2, p. 8). Body weight acts as a
    # power function centered at 90 kg; sex and pediatric status act as
    # multiplicative ratios (confirmed by Table 4, p. 10).
    cov_wt_cl <- 0.877; label("Body weight power exponent on CL/F (unitless)") # Table 2, p. 8: CL/F - Body weight = 0.877 (95% CI 0.62-1.13, RSE 14.9%)
    cov_sex_cl <- 1.38; label("Male-to-female ratio on CL/F (unitless)") # Table 2, p. 8: CL/F - Sex = 1.38 (95% CI 1.12-1.65, RSE 9.64%)
    cov_child_cl <- 0.918; label("Pediatric-to-adult ratio on CL/F (unitless)") # Table 2, p. 8: CL/F - Paediatric = 0.918 (95% CI 0.737-1.10, RSE 10.0%)
    cov_wt_vc <- 1.11; label("Body weight power exponent on V/F (unitless)") # Table 2, p. 8: V/F - Body weight = 1.11 (95% CI 0.607-1.61, RSE 23.0%)
    cov_sex_vc <- 1.44; label("Male-to-female ratio on V/F (unitless)") # Table 2, p. 8: V/F - Sex = 1.44 (95% CI 0.907-1.98, RSE 19.0%)
    cov_child_vc <- 0.649; label("Pediatric-to-adult ratio on V/F (unitless)") # Table 2, p. 8: V/F - Paediatric = 0.649 (95% CI 0.337-0.961, RSE 24.5%)

    # Between-subject variability (Table 2, p. 8). Reported as %CV; converted
    # to log-normal variance via omega^2 = log(1 + CV^2). No IIV was estimated
    # on KA (Table 2 lists NA).
    etalcl ~ log(1 + 0.427^2) # Table 2, p. 8: CL/F IIV = 42.7 %CV (shrinkage 4.10%); omega^2 = log(1 + 0.427^2)
    etalvc ~ log(1 + 0.651^2) # Table 2, p. 8: V/F IIV = 65.1 %CV (shrinkage 44.5%); omega^2 = log(1 + 0.651^2)

    # Residual unexplained variability (Table 2, p. 8).
    propSd <- 0.314; label("Proportional residual error (fraction)") # Table 2, p. 8: Prop. Error = 31.4 % (shrinkage 5.30%)
  })

  model({
    # 1. Derived covariate terms (Section 2.2.2, Table 2 p. 8, Table 4 p. 10)
    cl_wt <- (WT / 90)^cov_wt_cl
    cl_sex <- cov_sex_cl^(1 - SEXF)
    cl_child <- cov_child_cl^CHILD

    vc_wt <- (WT / 90)^cov_wt_vc
    vc_sex <- cov_sex_vc^(1 - SEXF)
    vc_child <- cov_child_vc^CHILD

    # 2. Individual PK parameters
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * cl_wt * cl_sex * cl_child
    vc <- exp(lvc + etalvc) * vc_wt * vc_sex * vc_child

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system (one-compartment with first-order SC absorption)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 5. Observation and error (nmol / L = nmol/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
