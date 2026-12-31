FDA_2006_olanzapine <- function() {
  description <- "One-compartment population PK model with first-order absorption for oral olanzapine in adolescents (13 to 17 years) with schizophrenia or bipolar I disorder (FDA NDA 020592/S-035 pediatric review, 2006; sponsor Eli Lilly fit, also published as Lobo 2010). Apparent oral clearance is higher in males and rises exponentially with body weight around the 70.1 kg median; ka is fixed to the adult value. Correlated between-subject variability on CL/F and V/F and a proportional residual error."
  reference <- paste(
    "U.S. Food and Drug Administration. NDA 020592/S-035 (Zyprexa, olanzapine tablets),",
    "Office of Clinical Pharmacology and Biopharmaceutics / Pharmacometrics Review of the",
    "sponsor's population pharmacokinetic report for Study F1D-MC-HGMF (adolescents),",
    "reviewer Andre Jackson, team leader Raman Baweja, signed March 27, 2007; Drugs@FDA",
    "action-package decision date February 23, 2006 as indexed. Sponsor (Eli Lilly and Company)",
    "final model, Table HGMF.7.4 (review page 23); demographics Table HGMF.7.1 (review page 18);",
    "simulated steady-state exposures Table HGMF.7.5 (review page 26).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2006/020592Orig1s035.pdf.",
    "The same final model is published in: Lobo ED, Robertson-Plouch C, Quinlan T, Hong Q,",
    "Bergstrom RF. Oral olanzapine disposition in adolescents with schizophrenia or bipolar I",
    "disorder: a population pharmacokinetic model. Pediatr Drugs. 2010;12(3):201-211.",
    "doi:10.2165/11532580-000000000-00000.",
    sep = " "
  )
  vignette <- "FDA_2006_olanzapine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "olanzapine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "olanzapine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Exponential effect on CL/F centred on the cohort median of 70.1 kg:",
        "CL/F = CL_ref * exp(theta4 * (WT - 70.1)) (Table HGMF.7.4 footnotes c and d, review",
        "page 23; Equation 4 of the covariate-model methods). Cohort mean 72.3 kg (SD 20.3,",
        "range 41.1-147.7; n = 114 with a weight) (Table HGMF.7.1, review page 18).",
        "Treated as a baseline, time-fixed covariate."
      ),
      source_name = "body weight"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female)",
      notes = paste(
        "Female is the reference: CL_male = CL_female * (1 + theta3) = 17.5 L/h with",
        "CL_female = 13.6 L/h (Table HGMF.7.4 footnotes a and b, review page 23). The sponsor's",
        "indicator is male-oriented, so the model applies the effect as (1 - SEXF).",
        "67 males and 49 females (Table HGMF.7.1)."
      ),
      source_name = "gender"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on CL/F and V/F but not retained; with weight and age correlated, the covariate that best explained the data (weight) was kept (review pages 14 and 21). Cohort mean 16.0 years (SD 1.38, range 13.3-17.99)."
    ),
    SMOKE = list(
      description = "Current smoker indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested but not retained. Smoking status was recorded only in Study HGMF, from cotinine testing (20 smokers, 73 non-smokers)."
    ),
    RACE_BLACK = list(
      description = "Black / African American race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Ethnic origin was tested but not retained (94 Caucasian, 8 African American, 8 Hispanic; not recorded in HGCR or HGCS)."
    ),
    RACE_HISPANIC = list(
      description = "Hispanic / Latino ethnicity indicator",
      units = "(binary)",
      type = "binary",
      notes = "Ethnic origin was tested but not retained (see RACE_BLACK)."
    ),
    DOSE = list(
      description = "Administered daily dose",
      units = "mg",
      type = "continuous",
      notes = "Dose was tested as a categorical covariate and not retained; the review notes no dose effect on olanzapine kinetics in adolescents or adults (review page 22)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 116L,
    n_studies = 4L,
    n_observations = 462L,
    age_range = "13.3-17.99 years",
    age_mean = "16.0 years (SD 1.38)",
    weight_range = "41.1-147.7 kg",
    weight_mean = "72.3 kg (SD 20.3)",
    weight_median = "70.1 kg",
    sex_female_pct = 42.2,
    race_ethnicity = "94 Caucasian, 8 African American, 8 Hispanic (origin not recorded for 6 patients)",
    smoking = "20 smokers, 73 non-smokers (recorded in Study HGMF only)",
    disease_state = "Adolescents with schizophrenia or bipolar I disorder (manic or mixed episodes)",
    dose_range = "Oral olanzapine 2.5 to 20 mg once daily; Study HGMF was a 4.5-week open-label treatment period with 4 steady-state samples per patient",
    studies = "F1D-MC-HGMF (105 patients, 363 observations), F1D-MC-HGCS (5, 75), F1D-MC-HGCR (1, 9), F1D-MC-HGGC (5, 15)",
    notes = paste(
      "Population PK model fitted by the sponsor (Eli Lilly and Company) in NONMEM V with",
      "FOCE with interaction, and re-run by the FDA reviewer, who reproduced the typical",
      "values but obtained different variance estimates (review pages 32 and 38). Study F1D-SB-LOAY",
      "had no recorded dose or sample times; the sponsor ran analyses with and without it",
      "and the FDA verified only the analysis without it, which is the model packaged here",
      "(Table HGMF.7.1 and Table HGMF.7.4 both list Studies HGCS, HGCR, HGGC and HGMF)."
    )
  )

  ini({
    # Final-model estimates: Table HGMF.7.4 'Pharmacokinetic Parameters for the
    # Final Population Model', review page 23 (PDF page 495). Reference subject:
    # female, 70.1 kg.
    lka <- fixed(log(0.543))
    label("First-order absorption rate constant, from the adult model (1/h)") # Table HGMF.7.4: Ka = 0.543 hr-1 (Fixed); review p.14 text 'Ka was fixed to the adult population value'
    lcl <- log(13.6)
    label("Apparent oral clearance CL/F for a 70.1 kg female (L/h)") # Table HGMF.7.4: CL/F = 13.6 L/hr (%SEE 6.16, 95% CI 12.2-15.3); footnote a 'CL,female = 13.6 L/hr'
    lvc <- log(899)
    label("Apparent volume of distribution V/F (L)") # Table HGMF.7.4: V/F = 899 L (%SEE 16.2, 95% CI 687-1150)
    cov_male_cl <- 0.288
    label("Fractional increase in CL/F for males, applied as (1 - SEXF) (fraction)") # Table HGMF.7.4: Effect of gender on CL/F (theta3) = 0.288 (%SEE 31.1); footnote b 'CL,male = CL,female * (1 + theta3) = 17.5 L/hr'
    cov_wt_cl <- 0.00585
    label("Exponential body-weight coefficient on CL/F, centred at 70.1 kg (1/kg)") # Table HGMF.7.4: Effect of weight on CL/F (theta4) = 0.00585 1/kg (%SEE 34.4); footnotes c-d 'e[theta4 (n - 70.1)], where 70.1 is the median'

    # Between-subject variability, exponential (P = theta * exp(eta), review
    # Equation 1) with an omega block. The sponsor's '%' column is the exact
    # log-normal CV, sqrt(exp(omega^2) - 1), so omega^2 = log(1 + CV^2):
    #   CL/F 40.5% -> log(1 + 0.405^2) = 0.15189
    #   V/F  65.4% -> log(1 + 0.654^2) = 0.35608
    # The covariance 0.232 is printed on the omega scale. The same conversion
    # reproduces the FDA's base-model re-statement (sponsor 45.9% / 68.8% vs
    # FDA 43.7% / 62.2% = sqrt(omega^2)), and it reproduces the spread of the
    # sponsor's simulated tmax in Table HGMF.7.5 (see the vignette).
    etalcl + etalvc ~ c(
      0.15189,
      0.232, 0.35608
    ) # Table HGMF.7.4: IIV CL/F 40.5% (%SEE 19.7), V/F 65.4% (%SEE 47.2), covariance 0.232 (%SEE 31.8)

    # Proportional residual error, C = IPRED * (1 + ERR) (review Equation 7).
    propSd <- 0.271
    label("Proportional residual error (fraction)") # Table HGMF.7.4: Proportional residual error 27.1% (%SEE 14.2)
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (1 + cov_male_cl * (1 - SEXF)) * exp(cov_wt_cl * (WT - 70.1))
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L: mg/L x 1000 = ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
