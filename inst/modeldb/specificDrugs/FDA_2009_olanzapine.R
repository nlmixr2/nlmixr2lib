FDA_2009_olanzapine <- function() {
  description <- paste(
    "One-compartment population PK model for oral olanzapine with first-order",
    "absorption in adolescents (13-17 years) with schizophrenia or bipolar I",
    "disorder (FDA NDA 020592 review of Study F1D-MC-HGMF, posted as both",
    "S-035 and SUPPL-40; Eli Lilly sponsor final model verified by FDA, and",
    "published as Lobo et al. 2010). Apparent oral clearance",
    "scales exponentially with body weight around the 70.1 kg median and is",
    "28.8% higher in males than in females; the absorption rate constant is",
    "fixed to the prior adult population value (0.543 1/h), with correlated",
    "between-subject variability on CL/F and V/F."
  )
  # One review document, signed 2007-03-27, posted twice under Drugs@FDA: as
  # NDA 020592/S-035 and again as SUPPL-40 with the pediatric reviews. Both
  # postings are cited because each is a distinct Drugs@FDA entry point to the
  # same analysis.
  reference <- c(
    paste(
      "U.S. Food and Drug Administration, Center for Drug Evaluation and",
      "Research (CDER). Office of Clinical Pharmacology and Biopharmaceutics /",
      "Pharmacometrics Review of the sponsor's population pharmacokinetic report",
      "for Study F1D-MC-HGMF (adolescents), NDA 020592, Zyprexa (olanzapine",
      "tablets), Eli Lilly and Company; reviewer Andre Jackson, team leader",
      "Raman Baweja, signed 2007-03-27. Posted under Drugs@FDA both as",
      "NDA 020592/S-035 (action-package decision date 2006-02-23),",
      "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2006/020592Orig1s035.pdf,",
      "and as NDA 020592 SUPPL-40 (SE5/040, 041), Pediatric Clinical",
      "Pharmacology Review (approval decision date 2009-12-04),",
      "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020592s040_olanzapine_Zyprexa_ClinPharm_PREA.pdf.",
      "Final population PK model equations and parameter estimates: Equations 1,",
      "4, 6 and 7 (pp. 14-15) and Table HGMF.7.4 (p. 23); demographics",
      "Table HGMF.7.1 (p. 18); simulated steady-state exposures",
      "Table HGMF.7.5 (p. 26).",
      sep = " "
    ),
    paste(
      "Lobo ED, Robertson-Plouch C, Quinlan T, Hong Q, Bergstrom RF. Oral",
      "olanzapine disposition in adolescents with schizophrenia or bipolar I",
      "disorder: a population pharmacokinetic model. Pediatr Drugs.",
      "2010;12(3):201-211. doi:10.2165/11532580-000000000-00000.",
      sep = " "
    )
  )
  vignette <- "FDA_2009_olanzapine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "olanzapine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "olanzapine",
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
        "Exponential covariate effect on CL/F centered at the pooled adolescent",
        "median weight of 70.1 kg: exp(0.00585 * (WT - 70.1)) (Equation 4,",
        "p. 15; Table HGMF.7.4 footnotes c and d, p. 23). Pooled cohort mean",
        "72.3 kg (SD 20.3, range 41.1-147.7 kg; n = 114 with recorded weight,",
        "Table HGMF.7.1, p. 18)."
      ),
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female; Table HGMF.7.4 anchors typical CL/F at 13.6 L/h in females and applies the male fractional increase to 1 - SEXF)",
      notes = paste(
        "Source Table HGMF.7.4 (p. 23) defines female as the reference category",
        "(CL_female = 13.6 L/h, footnote a) and codes a male indicator IND =",
        "1 - SEXF with CL_male = CL_female * (1 + 0.288) = 17.5 L/h (footnote b;",
        "Equation 6, p. 15). Applying cov_sexf_cl * (1 - SEXF) preserves both the",
        "canonical SEXF orientation (1 = female, 0 = male) and the verbatim",
        "printed parameter estimates. Pooled cohort: 49 females (42.2%) and",
        "67 males (57.8%) (Table HGMF.7.1, p. 18)."
      ),
      source_name = "Gender (male indicator = 1 - SEXF)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened on CL/F and V/F (p. 14) but not retained in the final model",
        "(p. 22); correlated with body weight, which best explained the data.",
        "Pooled cohort mean 16.0 years (SD 1.38, range 13.3-17.99; Table HGMF.7.1, p. 18)."
      )
    ),
    SMOKE = list(
      description = "Current smoker indicator (1 = smoker, 0 = non-smoker)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened on CL/F and V/F (p. 14) but not retained in the final model",
        "(p. 22; review notes smoking difference in adolescents may have been",
        "confounded by body weight). Determined by cotinine test in Study HGMF:",
        "20 smokers and 73 non-smokers (n = 93 recorded; Table HGMF.7.1, p. 18)."
      )
    ),
    RACE_BLACK = list(
      description = "Black / African American race indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Ethnic origin screened on CL/F and V/F (p. 14) but not retained (p. 22).",
        "8 African American out of 110 patients with recorded origin (Table HGMF.7.1, p. 18)."
      )
    ),
    RACE_HISPANIC = list(
      description = "Hispanic / Latino ethnicity indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Ethnic origin screened on CL/F and V/F (p. 14) but not retained (p. 22).",
        "8 Hispanic out of 110 patients with recorded origin (Table HGMF.7.1, p. 18)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 116L,
    n_studies = 4L,
    age_range = "13.3-17.99 years",
    age_mean_sd = "16.0 +/- 1.38 years",
    weight_range = "41.1-147.7 kg",
    weight_mean_sd = "72.3 +/- 20.3 kg",
    weight_median = "70.1 kg",
    sex_female_pct = 42.2,
    race_ethnicity = c(Caucasian = 85.5, African_American = 7.3, Hispanic = 7.3),
    smoking_status = "20 smokers (21.5%), 73 non-smokers (78.5%) among 93 patients with cotinine-verified status in Study HGMF",
    disease_state = "adolescents with schizophrenia or bipolar I disorder",
    dose_range = "2.5-20 mg/day oral",
    notes = paste(
      "Pooled adolescent dataset from Eli Lilly Studies F1D-MC-HGCR (N = 1, n = 9),",
      "HGCS (N = 5, n = 75), HGGC (N = 5, n = 15), and HGMF (N = 105, n = 363);",
      "total N = 116 adolescents and n = 462 plasma olanzapine concentrations",
      "(Table HGMF.7.1, p. 18). Study F1D-SB-LOAY was excluded from the primary",
      "analysis verified by FDA because actual dosing and sampling times were",
      "not recorded (p. 13). Body weight was recorded for 114/116 patients and",
      "origin for 110/116 patients (94 Caucasian, 8 African American, 8 Hispanic)."
    )
  )

  ini({
    # Structural PK parameters -- Table HGMF.7.4 (p. 23)
    lka <- fixed(log(0.543)); label("First-order absorption rate constant, from prior adult model (1/h)") # Table HGMF.7.4 (p. 23): Ka = 0.543 hr^-1 (Fixed); p. 14: fixed to adult population value (Study HGAJ)
    lcl <- log(13.6);         label("Typical apparent oral clearance in a 70.1 kg female adolescent (L/h)") # Table HGMF.7.4 (p. 23): CL/F = 13.6 L/hr (%SEE 6.16, 95% CI 12.2-15.3); footnote a: CL_female = 13.6 L/hr
    lvc <- log(899);          label("Typical apparent volume of distribution (L)") # Table HGMF.7.4 (p. 23): V/F = 899 L (%SEE 16.2, 95% CI 687-1150)

    # Covariate effects on CL/F -- Table HGMF.7.4 (p. 23)
    cov_sexf_cl <- 0.288;   label("Fractional increase in CL/F for males relative to females, applied to (1 - SEXF) (unitless)") # Table HGMF.7.4 (p. 23): Effect of gender on CL/F (Theta3) = 0.288 (%SEE 31.1, 95% CI 0.127-0.477); footnote b: CL_male = CL_female * (1 + Theta3) = 17.5 L/hr
    cov_wt_cl   <- 0.00585; label("Exponential body-weight slope on CL/F centered at 70.1 kg (1/kg)") # Table HGMF.7.4 (p. 23): Effect of weight on CL/F (Theta4) = 0.00585 1/kg (%SEE 34.4, 95% CI 0.00248-0.00907); footnotes c-d: exp(Theta4 * (WT - 70.1))

    # Inter-individual variability -- Table HGMF.7.4 (p. 23), omega block on CL/F and V/F (Equation 1, p. 14)
    # CV% converted to log-normal variance via omega^2 = log(CV^2 + 1):
    #   CL/F: 40.5% CV (%SEE 19.7) -> log(0.405^2 + 1) = 0.151884
    #   V/F:  65.4% CV (%SEE 47.2) -> log(0.654^2 + 1) = 0.356076
    #   Covariance between CL/F and V/F = 0.232 (%SEE 31.8), implied r = 0.9976 (positive definite)
    etalcl + etalvc ~ c(0.151884, 0.232, 0.356076) # Table HGMF.7.4 (p. 23): 'Interpatient variability' CL/F = 40.5%, V/F = 65.4%, Covariance = 0.232

    # Residual error -- Table HGMF.7.4 (p. 23), Equation 7 (p. 15)
    propSd <- 0.271; label("Proportional residual error SD (fraction)") # Table HGMF.7.4 (p. 23): Proportional residual error = 27.1% (%SEE 14.2); Equation 7 (p. 15): Cij = IPRED * (1 + ERR)
  })

  model({
    # 1. Covariate terms -- Equation 4 (p. 15), Equation 6 (p. 15), Table HGMF.7.4 footnotes a-d (p. 23)
    #    Female (SEXF = 1) is the reference (13.6 L/h at 70.1 kg); male (SEXF = 0) multiplies CL/F by (1 + 0.288).
    sex_cl <- 1 + cov_sexf_cl * (1 - SEXF)
    wt_cl  <- exp(cov_wt_cl * (WT - 70.1))

    # 2. Individual PK parameters -- Equation 1 (p. 14)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * sex_cl * wt_cl
    vc <- exp(lvc + etalvc)

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment oral ODE system (p. 14)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Observation and residual error -- Equation 7 (p. 15)
    #    Dose is in mg and vc is in L (giving mg/L); factor 1000 converts to ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
