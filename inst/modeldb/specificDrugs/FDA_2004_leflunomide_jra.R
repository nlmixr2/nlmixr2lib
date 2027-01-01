FDA_2004_leflunomide_jra <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for the",
    "active metabolite of leflunomide (M1, teriflunomide) after oral",
    "leflunomide in children and adolescents (3-17 years) with polyarticular",
    "course juvenile rheumatoid arthritis (JRA), fitted in NONMEM by the",
    "sponsor (Aventis) to the pooled data of Studies HWA486/1037 and",
    "HWA486/3503 and reported in the FDA Clinical Pharmacology and",
    "Biopharmaceutics review of NDA 20-905 Supplement 012 (Arava). Body weight",
    "is the only covariate: CL/F = 0.020 * (WT/40)^0.43 L/h and",
    "V/F = 5.8 * (WT/40)^0.769 L. Exponential IIV on CL/F, V/F and ka with a",
    "diagonal OMEGA; proportional residual error. The same model is published",
    "as Shi et al. 2005."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). NDA 20-905 Supplement 012 (Arava, leflunomide tablets;",
    "Aventis Pharmaceuticals Inc.), Approval Package, approval date",
    "2004-03-05. Office of Clinical Pharmacology and Biopharmaceutics Review",
    "(reviewer Abimbola Adebowale; pharmacometrics reviewer Jenny J. Zheng;",
    "team leader Dennis Bashaw), Appendix 6.1 Pharmacometrics Review, Table 1",
    "'The Final PPK Model and Its Parameter Estimates' (review p. 17, PDF",
    "p. 166) and Table 3 'Cross-Study Evaluation of the Final PPK Model'",
    "(review p. 20, PDF p. 169). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2004/020905_S012_ARAVA.pdf.",
    "The same review is also posted with the pediatric reviews:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/293_leflunomide_Arava-ClinPharmRev-20905s012.pdf.",
    "Same model published as: Shi J, Kovacs SJ, Wang Y, Ludden TM, Bhargava VO.",
    "Population pharmacokinetics of the active metabolite of leflunomide in",
    "pediatric subjects with polyarticular course juvenile rheumatoid",
    "arthritis. J Pharmacokinet Pharmacodyn. 2005;32(3-4):419-439.",
    "doi:10.1007/s10928-005-0049-8."
  )
  vignette <- "FDA_2004_leflunomide"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL/F and V/F, centred at 40 kg: P = theta *",
        "(WT/40)^exponent (review Table 1 and Table 3 footnote b, PDF pp. 166",
        "and 169). Actual body weight. Fitted range 13-75 kg (median 37.4 kg;",
        "review Table 2, PDF p. 166)."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened graphically (box-and-whisker plots); females had slightly",
        "lower CL/F and V/F, but sex was not retained in the final model",
        "(review p. 17, PDF p. 166). No coefficient is printed."
      )
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = paste(
        "Screened alongside WT (scatter-plot matrices showed V/F correlated",
        "with WT or BSA); WT was retained as the sole covariate (review",
        "p. 17, PDF p. 166)."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Listed among the screened demographic covariates (sex, age, body",
        "weight, BSA; review p. 15, PDF p. 164) but not retained in the final model."
      )
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "leflunomide (dosed; converted to M1, modelled as M1 input)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "M1 (teriflunomide, A77 1726), active metabolite of leflunomide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 73L,
    n_studies = 2L,
    n_observations = 674L,
    studies = paste(
      "HWA486/1037 (open-label, non-controlled Phase IB, 27 subjects aged",
      "6-17 years, BSA-based loading and maintenance doses; 493 M1",
      "concentrations) and HWA486/3503 (randomised, double-blind, 16-week",
      "comparison with methotrexate; 46 leflunomide-treated subjects with PK,",
      "weight-band dosing; 181 M1 concentrations)."
    ),
    age_range = "3.1-17.4 years",
    age_median = "12.0 years",
    weight_range = "13-75 kg",
    weight_median = "37.4 kg",
    bsa_range = "0.56-1.83 m^2",
    height_range = "88-176 cm",
    sex_female_pct = 78.1,
    disease_state = "Polyarticular course juvenile rheumatoid arthritis (JRA).",
    dose_range = paste(
      "Oral leflunomide. Study 3503: loading dose 100 mg QD for 1, 2 or 3 days",
      "(< 20, 20-40, > 40 kg) then 10 mg QOD, 10 mg QD or 20 mg QD. Study",
      "1037: 3-day BSA-scaled loading dose (adult 100 mg/day per 1.73 m^2)",
      "then BSA-scaled maintenance (adult 10 mg/day per 1.73 m^2, escalation",
      "to 20 mg/day per 1.73 m^2 allowed)."
    ),
    regions = "Not stated (multicentre studies).",
    notes = paste(
      "57 female and 16 male subjects; 10 weighed < 20 kg, 30 weighed",
      "20-40 kg and 33 weighed > 40 kg (review p. 6, PDF p. 155). M1 assayed by HPLC-UV,",
      "LOQ 0.1 ug/mL. Demographics from review Table 2 (PDF p. 166)."
    )
  )

  ini({
    # Review Table 1 (PDF p. 166): CL/F = theta1*(WT/40)^theta4, V/F = theta2*(WT/40)^theta5
    lcl <- log(0.02); label("Apparent clearance CL/F of M1 at WT = 40 kg (L/h)") # Table 1: 'theta1 = 0.02 (0.00127)'; Table 3 row '1037+3503' CL/F 0.020
    lvc <- log(5.8); label("Apparent volume V/F of M1 at WT = 40 kg (L)") # Table 1: 'theta2 = 5.8 (0.23)'; Table 3 V/F 5.80
    lka <- log(1.13); label("First-order absorption rate constant ka (1/h)") # Table 1: 'theta3 = 1.13 (0.455)'
    cov_wt_cl <- 0.43; label("Power exponent of (WT/40) on CL/F (unitless)") # Table 1: 'theta4 = 0.43 (0.192)'
    cov_wt_vc <- 0.769; label("Power exponent of (WT/40) on V/F (unitless)") # Table 1: 'theta5 = 0.769 (0.0989)'

    # IIV printed as %CV (Table 1, footnote b); variance = (CV/100)^2, the
    # sqrt(omega^2)*100 convention the same sponsor analysis uses for its
    # pooled adult-pediatric table (review PDF p. 176: omega^2 0.375 <-> 61.2%).
    etalcl ~ 0.254016 # Table 1: CL/F IIV 50.4% CV -> 0.504^2
    etalvc ~ 0.034596 # Table 1: V/F IIV 18.6% CV -> 0.186^2
    etalka ~ 2.941225 # Table 1: ka IIV 171.5% CV -> 1.715^2

    propSd <- 0.182; label("Proportional residual error (fraction)") # Table 1: 'Residual Variability (SE), %' = 18.2 (6.3), footnote c: %CV of M1 concentration
  })
  model({
    cl <- exp(lcl + etalcl) * (WT / 40)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 40)^cov_wt_vc
    ka <- exp(lka + etalka)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL; leflunomide and M1 are isomers (same molecular weight),
    # so the leflunomide dose in mg is the M1 input with no conversion.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
