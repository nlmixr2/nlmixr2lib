White_2024_levofloxacin <- function() {
  description <- paste(
    "One-compartment population PK model for oral levofloxacin in children",
    "receiving rifampicin- or multidrug-resistant tuberculosis (RR/MDR-TB)",
    "treatment or preventive therapy, developed from an individual patient",
    "data meta-analysis of 5 studies (White 2024; n = 242 children, 1475",
    "samples; median age 2.8 years, median weight 12.9 kg). First-order",
    "absorption with absorption lag time (ALAG) and linear elimination.",
    "Allometric weight scaling referenced to 13 kg (exponents fixed at 0.75",
    "for CL and 1 for V), Hill-type postmenstrual-age maturation on CL",
    "(PMA50 = 8.94 months, Hill = 3.46), and 28.7% lower relative",
    "bioavailability for 250/500 mg nondispersible adult tablets versus",
    "100 mg dispersible pediatric tablets (F fixed at 1 reference).",
    "Exponential random effects span three hierarchical levels:",
    "between-subject variability on CL, inter-occasion variability on Ka, F,",
    "and ALAG (nested by OCC), and study-level random effects on CL and F",
    "(nested by SIDN), with combined additive and proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "White YN, Solans BP, Denti P, van der Laan LE, Schaaf HS, Vonasek B,",
    "Malik AA, Draper HR, Hussain H, Hesseling AC, Garcia-Prats AJ,",
    "Savic RM (2024). Pharmacokinetics and Optimal Dosing of Levofloxacin in",
    "Children for Drug-Resistant Tuberculosis: An Individual Patient Data",
    "Meta-Analysis. Clinical Infectious Diseases 78(3):756-764.",
    "doi:10.1093/cid/ciae024.",
    sep = " "
  )
  vignette <- "White_2024_levofloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c("page50_cl")

  compartmentData <- list(
    depot = list(
      analyte = "levofloxacin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "levofloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives allometric scaling of CL (exponent 0.75) and V (exponent 1),",
        "referenced to the population median weight of 13 kg (White 2024",
        "Table 3 footnotes a-c). Observed cohort median 12.9 kg (range",
        "4.0-48.5 kg; Table 2).",
        sep = " "
      ),
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the Hill-type maturation function on CL:",
        "PMA^Hill / (TM50^Hill + PMA^Hill) with PMA50 (TM50) = 8.94 months",
        "and Hill = 3.46 (White 2024 Table 3 footnote b). For term infants",
        "and children without recorded gestational age, PAGE is postnatal age",
        "in months plus 9 months of assumed term gestation, which gives 50.6%",
        "maturation at birth (PAGE = 9 months) and 90.3% maturation at 8",
        "months postnatal age (PAGE = 17 months), matching the Abstract",
        "statement ('reaching 50% maturation at birth and 90% maturation at",
        "8 months').",
        sep = " "
      ),
      source_name = "PMA"
    ),
    FORM_LEVOFLOXACIN_NONDISPERSIBLE = list(
      description = paste(
        "Levofloxacin tablet formulation indicator: 1 = 250 mg or 500 mg",
        "nondispersible adult tablet (whole or crushed), 0 = 100 mg",
        "dispersible pediatric tablet",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (100 mg dispersible pediatric tablet; F anchored at 1)",
      notes = paste(
        "Per-dose indicator. Bioavailability is multiplied by",
        "(1 + cov_form_levofloxacin_nondispersible_fdepot *",
        "FORM_LEVOFLOXACIN_NONDISPERSIBLE) with coefficient -0.287",
        "(White 2024 Table 3 row 'Nondispersible tablet formulation on F (%)':",
        "-28.7%, RSE 12%, bootstrap 95% CI -37.8% to -21.1%).",
        sep = " "
      ),
      source_name = "formulation"
    ),
    OCC = list(
      description = "Dosing/sampling occasion index for inter-occasion variability on Ka, F, and ALAG",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_lka ~ ... | OCC',",
        "'etaiov_lfdepot ~ ... | OCC', and 'etaiov_ltlag ~ ... | OCC', not",
        "by a model() expression. Thirty-one of 242 children contributed PK",
        "samples on more than one occasion (White 2024 Results 'Patients and",
        "Sampling'). For stochastic simulation with IOV, at least one subject",
        "in the event table must carry two or more distinct OCC values so",
        "rxode2 draws independent per-(subject, occasion) etas.",
        sep = " "
      ),
      source_name = "OCC"
    ),
    SIDN = list(
      description = paste(
        "Integer study index (1 to 5) identifying which of the 5 pooled",
        "clinical studies a subject belongs to, used as the nesting level",
        "for study-level random effects on CL and F",
        sep = " "
      ),
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etalcl_study ~ ... | SIDN'",
        "and 'etalfdepot_study ~ ... | SIDN', not by a model() expression.",
        "Indexes the 5 pooled studies in White 2024 Table 1 (Malik 2019,",
        "Denti 2018, Garcia-Prats 2019, van der Laan 2023, and MDR-PK2).",
        "Every subject belongs to one study (SIDN sits above subject), so",
        "all subjects with the same SIDN share one study-level draw. An",
        "event table for stochastic simulation must include at least two",
        "distinct SIDN values and pass omega = mod$omega to rxSolve().",
        sep = " "
      ),
      source_name = "study"
    )
  )

  covariatesDataExcluded <- list(
    ROUTE_NGT = list(
      description = "Administration route indicator (nasogastric tube vs oral)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in stepwise covariate modeling (Methods 'Data Analyses');",
        "absorption was not significantly affected by nasogastric tube",
        "administration (missing for 10% of participants; Results 'Population",
        "Pharmacokinetics'). Not retained in final model.",
        sep = " "
      )
    ),
    HIV_POS = list(
      description = "HIV infection status indicator (1 = living with HIV, 0 = HIV-negative)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in stepwise covariate modeling (20/242 children, 8%,",
        "Table 2; unavailable for Malik 2019); children with HIV did not",
        "have significantly different clearance (Results 'Population",
        "Pharmacokinetics'). Not retained in final model.",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in stepwise covariate modeling (111/242 female, 46%,",
        "Table 2); not retained in final model (Methods 'Data Analyses').",
        sep = " "
      )
    ),
    WAZ = list(
      description = "WHO weight-for-age z-score",
      units = "z-score",
      type = "continuous",
      notes = paste(
        "Screened as continuous covariate and as part of binary malnutrition",
        "indicator (any z-score < -2; 68/242 children, 28%, Table 2); no",
        "significant effect on CL or F (Results 'Population",
        "Pharmacokinetics'). Not retained in final model.",
        sep = " "
      )
    ),
    HAZ = list(
      description = "WHO height-for-age z-score",
      units = "z-score",
      type = "continuous",
      notes = paste(
        "Screened as continuous covariate and as part of binary malnutrition",
        "indicator (any z-score < -2); no significant effect on CL or F",
        "(Results 'Population Pharmacokinetics'). Not retained in final model.",
        sep = " "
      )
    ),
    WHZ = list(
      description = "WHO weight-for-height z-score",
      units = "z-score",
      type = "continuous",
      notes = paste(
        "Screened as continuous covariate and as part of binary malnutrition",
        "indicator (any z-score < -2); no significant effect on CL or F",
        "(Results 'Population Pharmacokinetics'). Not retained in final model.",
        sep = " "
      )
    ),
    BMIZ = list(
      description = "WHO body mass index-for-age z-score (paper abbreviation BMZ)",
      units = "z-score",
      type = "continuous",
      notes = paste(
        "Screened as continuous covariate and as part of binary malnutrition",
        "indicator (any z-score < -2); no significant effect on CL or F",
        "(Results 'Population Pharmacokinetics'). Not retained in final model.",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 242L,
    n_studies = 5L,
    n_observations = 1475L,
    age_range = "0.2 to 16.3 years (Table 2; Abstract prints 0.2 to 16.8 years)",
    age_median = "2.8 years (Table 2)",
    weight_range = "4.0 to 48.5 kg (Table 2)",
    weight_median = "12.9 kg (Table 2; allometric reference 13 kg in Table 3)",
    sex_female_pct = 100 * (1 - 131 / 242),
    disease_state = paste(
      "Children receiving oral levofloxacin for rifampicin- or",
      "multidrug-resistant tuberculosis (RR/MDR-TB) treatment or preventive",
      "therapy (TPT) across 5 clinical studies (Malik 2019 n=24, Denti 2018",
      "n=109, Garcia-Prats 2019 n=24, van der Laan 2023 n=25, MDR-PK2",
      "n=60). 20/242 (8%) living with HIV (unavailable in Malik 2019);",
      "68/242 (28%) malnourished (WAZ, HAZ, WHZ, or BMZ < -2). Treatment",
      "indication (TB disease vs TPT) was also screened and not retained.",
      sep = " "
    ),
    dose_range = paste(
      "Once-daily oral levofloxacin: 15-20 mg/kg (Denti 2018, Garcia-Prats",
      "2019, van der Laan 2023), 15-25 mg/kg (MDR-PK2), or 15-20 mg/kg for",
      "<=5 years and 7.5-10 mg/kg for >5 years (Malik 2019), given as",
      "100 mg dispersible tablets or whole/crushed 250 mg or 500 mg",
      "nondispersible tablets (Table 1).",
      sep = " "
    ),
    sampling = paste(
      "PK sampling performed after at least 7 days of levofloxacin dosing",
      "(steady state), across 0 to 6, 8, or 10 h post-dose depending on",
      "study (Table 1). 31 children contributed PK samples on >1 occasion;",
      "7 samples excluded for profile inconsistent with dosing time; 66/1475",
      "(4.5%) samples below LLOQ (0.20 mg/L in Malik 2019; 0.0781 mg/L in",
      "South African studies), imputed at LLOQ/2 (Methods, Results).",
      sep = " "
    ),
    regions = "South Africa (4 studies, n = 218) and Pakistan (1 study, n = 24)",
    notes = paste(
      "Baseline demographics and study designs from White 2024 Tables 1",
      "and 2. Median (range) nutritional z-scores: WAZ -0.6 (-4.6 to 3.4),",
      "HAZ -1.1 (-4.7 to 2.2), WHZ 0 (-4.6 to 4.5), BMZ 0.2 (-4.7 to 4.4).",
      "Only 10 infants were aged <6 months, 1 child weighed <5 kg, and 13",
      "children weighed >30 kg (Discussion).",
      sep = " "
    )
  )

  ini({
    # Structural parameters at reference weight 13 kg, fully mature CL,
    # 100 mg dispersible tablet reference (White 2024 Table 3).
    lcl     <- log(3.16);     label("Apparent clearance CL/F at 13 kg, fully mature (L/h)")       # Table 3 'CL (L/h)' = 3.16 (RSE 4%, 95% CI 3.02-3.42)
    lvc     <- log(17.0);     label("Apparent central volume V/F at 13 kg (L)")                   # Table 3 'V (L)' = 17.0 (RSE 4%, 95% CI 15.5-18.7)
    lka     <- log(2.78);     label("First-order absorption rate constant Ka (1/h)")              # Table 3 'Ka (1/h)' = 2.78 (RSE 9%, 95% CI 2.36-3.51)
    ltlag   <- log(0.55);     label("Absorption lag time ALAG (h)")                               # Table 3 'ALAG (h)' = 0.55 (RSE 7%, 95% CI 0.44-0.60)
    lfdepot <- fixed(log(1)); label("Relative bioavailability of dispersible tablet (fraction)")  # Table 3 'F dispersible tablet' = 1.0 (fixed, reference)

    # Allometric weight scaling exponents (White 2024 Table 3 footnotes a-c).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL (unitless)")  # Table 3 footnotes a-b: exponent 0.75 on (WT / 13)
    cov_wt_vc <- fixed(1);    label("Allometric exponent on V (unitless)")   # Table 3 footnotes a, c: exponent 1 on (WT / 13)

    # Hill-type postmenstrual-age maturation parameters on CL (Table 3 footnote b).
    page50_cl <- 8.94; label("Postmenstrual age at 50% CL maturation, PMA50 (month)")  # Table 3 'Maturation function for CL--PMA50 (mo)' = 8.94 (RSE 8%, 95% CI 7.94-11.1)
    hill_cl <- 3.46; label("Hill coefficient of CL maturation function (unitless)")  # Table 3 'Maturation function for CL--Hill coefficient' = 3.46 (RSE 18%, 95% CI 2.88-5.01)

    # Formulation effect on relative bioavailability (Table 3).
    cov_form_levofloxacin_nondispersible_fdepot <- -0.287; label("Fractional change in F for nondispersible tablet (fraction)") # Table 3 'Nondispersible tablet formulation on F (%)' = -28.7 (RSE 12%, 95% CI -37.8 to -21.1)

    # Exponential random effects (Methods 'Data Analyses'). Table 3 reports %CV;
    # converted to log-scale variance via omega^2 = log(1 + CV^2).
    # Inter-individual variability (subject level).
    etalcl ~ 0.03879871  # Table 3 IIV 'CL' = 19.89% (RSE 12%, 95% CI 17.6-22.7%); log(1 + 0.1989^2)

    # Inter-occasion variability (nested below subject by OCC).
    etaiov_lka     ~ 1.278737   | OCC  # Table 3 IOV 'Ka' = 161% (RSE 13%, 95% CI 131-178%); log(1 + 1.61^2)
    etaiov_lfdepot ~ 0.1027741  | OCC  # Table 3 IOV 'F' = 32.9% (RSE 19%, 95% CI 27.1-38.6%); log(1 + 0.329^2)
    etaiov_ltlag   ~ 0.1075702  | OCC  # Table 3 IOV 'ALAG' = 33.7% (RSE 31%, 95% CI 29.7-43.3%); log(1 + 0.337^2)

    # Study-level random effects (nested above subject by SIDN).
    etalcl_study     ~ 0.01753437 | SIDN  # Table 3 study-level 'CL' = 13.3% (RSE 14%, 95% CI 10.5-15.0%); log(1 + 0.133^2)
    etalfdepot_study ~ 0.08839176 | SIDN  # Table 3 study-level 'F' = 30.4% (RSE 14%, 95% CI 22.8-33.1%); log(1 + 0.304^2)

    # Combined additive and proportional residual error (Table 3).
    addSd  <- 0.19;  label("Additive residual error SD (mg/L)")          # Table 3 'Additive error (mg/L)' = 0.19 (RSE 7%, 95% CI 0.17-0.22)
    propSd <- 0.142; label("Proportional residual error SD (fraction)")  # Table 3 'Proportional error (%)' = 14.2 (RSE 8%, 95% CI 11.4-16.3)
  })

  model({
    # 1. Postmenstrual-age maturation factor on CL (Table 3 footnote b).
    mat_cl <- PAGE^hill_cl / (page50_cl^hill_cl + PAGE^hill_cl)

    # 2. Individual PK parameters (allometric reference 13 kg; Table 3).
    cl   <- exp(lcl + etalcl + etalcl_study) * (WT / 13)^cov_wt_cl * mat_cl
    vc   <- exp(lvc) * (WT / 13)^cov_wt_vc
    ka   <- exp(lka + etaiov_lka)
    tlag <- exp(ltlag + etaiov_ltlag)
    fbio <- exp(lfdepot + etaiov_lfdepot + etalfdepot_study) *
      (1 + cov_form_levofloxacin_nondispersible_fdepot * FORM_LEVOFLOXACIN_NONDISPERSIBLE)

    # 3. Micro-constant.
    kel <- cl / vc

    # 4. One-compartment oral ODE system.
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Relative bioavailability and absorption lag time on depot.
    f(depot)    <- fbio
    alag(depot) <- tlag

    # 6. Plasma levofloxacin concentration (mg / L) and combined error.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
