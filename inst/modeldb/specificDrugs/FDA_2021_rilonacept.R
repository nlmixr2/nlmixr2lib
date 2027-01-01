FDA_2021_rilonacept <- function() {
  description <- "One-compartment population PK model with first-order subcutaneous absorption for rilonacept in adults and adolescents with recurrent pericarditis (FDA sBLA 125249/S-049 Clinical Pharmacology Review)"
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology Review and Pharmacometric Review Appendix for BLA 125249 SUPPL-49",
    "(ARCALYST, rilonacept, Kiniksa Pharmaceuticals; sBLA 125249 SDN 227;",
    "Clinical Pharmacology Review signed 2021-02-22; approval decision date 2021-03-18).",
    "Applicant final population PK model (Table 1, Clinical Pharmacology Review p. 7 /",
    "Pharmacometric Review Appendix p. 3; PDF pp. 172 and 176).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2025/125249Orig1s049.pdf"
  )
  vignette <- "FDA_2021_rilonacept"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Used for allometric power scaling on CL/F and V/F centered at reference weight 80 kg (Table 1 footnotes, PDF pp. 172 and 176).",
      source_name = "Weight"
    ),
    STUDY_KPL914C001 = list(
      description = "Phase 2 open-label pilot study KPL-914-C001 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 3 RHAPSODY study KPL-914-C002)",
      notes = "1 = Phase 2 pilot study KPL-914-C001 (N = 26); 0 = Phase 3 study KPL-914-C002 (N = 86; reference relative bioavailability F = 1). Set to 0 for standard Phase 3 and labeling simulations.",
      source_name = "Study KPL-914-C001"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Evaluated in covariate modeling (range 13-78 years, median 46.5 years; Table 4, PDF p. 178) and found to have no statistically significant impact on rilonacept PK (Section 1.1, PDF pp. 172 and 176).",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Evaluated in covariate modeling (58% female, 42% male; Table 4, PDF p. 178) and found to have no statistically significant impact on rilonacept PK (Section 1.1, PDF pp. 172 and 176).",
      source_name = "Sex"
    ),
    RACE_BLACK = list(
      description = "Black race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White / non-Black)",
      notes = "Race evaluated in covariate modeling (92% White, 7.1% Black, 0.9% Other; Table 4, PDF p. 178) and found to have no statistically significant impact on rilonacept PK (Section 1.1, PDF pp. 172 and 176).",
      source_name = "Race"
    ),
    RACE_OTHER = list(
      description = "Other race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White / non-Other)",
      notes = "Race evaluated in covariate modeling (92% White, 7.1% Black, 0.9% Other; Table 4, PDF p. 178) and found to have no statistically significant impact on rilonacept PK (Section 1.1, PDF pp. 172 and 176).",
      source_name = "Race"
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Evaluated in covariate modeling and found to have no statistically significant impact on rilonacept PK (Section 1.1, PDF pp. 172 and 176).",
      source_name = "CRP"
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positive status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA negative)",
      notes = "Evaluated in covariate modeling (36.6% ADA positive, 63.4% ADA negative; Table 4, PDF p. 178) and found to have no statistically significant impact on rilonacept PK (Section 1.1, PDF pp. 172 and 176).",
      source_name = "ADAANY"
    ),
    ADA_TITER = list(
      description = "Anti-drug antibody titer carried forward",
      units = "unitless",
      type = "continuous",
      reference_category = NULL,
      notes = "Evaluated in covariate modeling (0: 92%, 50: 2.7%, 150: 4.5%, 450: 0.9%; Table 4, PDF p. 178); minor correlation observed with concentration but not statistically significant for inclusion in the final model (Section 1.1, PDF pp. 172 and 176).",
      source_name = "ADA Titer Carried Forward"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "rilonacept",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "rilonacept",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 112L,
    n_studies = 2L,
    age_range = "13-78 years",
    age_median = "46.5 years",
    age_mean_sd = "44.3 +/- 14.9 years",
    weight_range = "46.6-169 kg",
    weight_median = "80.4 kg",
    weight_mean_sd = "84.3 +/- 23.9 kg",
    sex_female_pct = 58,
    race_ethnicity = c(White = 92, Black = 7.1, Other = 0.9),
    disease_state = "recurrent pericarditis (RP)",
    dose_range = "Adults (>=18 years): 320 mg SC loading dose then 160 mg SC weekly; adolescents (12-<18 years): 4.4 mg/kg SC loading dose (max 320 mg) then 2.2 mg/kg SC weekly (max 160 mg)",
    ada_positive_pct = 36.6,
    notes = "Pooled Phase 2 KPL-914-C001 (N = 26, 256 analysis observations; one subject enrolled twice) and Phase 3 RHAPSODY KPL-914-C002 (N = 86 including 7 adolescents aged 12-17 years, 512 analysis observations); 768 total analysis observations out of 919 original observations. Demographics from Pharmacometric Review Appendix Tables 2-4 (PDF pp. 177-178)."
  )

  ini({
    # Structural PK parameters -- reference 80 kg subject in Study KPL-914-C002
    lcl     <- log(0.839); label("Apparent clearance at 80 kg reference weight (L/day)")                 # Table 1, PDF pp. 172 & 176 (CL/F = 0.839 L/day, RSE 2.8%, 95% CI 0.790-0.881)
    lvc     <- log(8.24);  label("Apparent central volume of distribution at 80 kg reference weight (L)") # Table 1, PDF pp. 172 & 176 (V/F = 8.24 L, RSE 4.2%, 95% CI 7.52-8.85)
    lka     <- log(0.478); label("First-order subcutaneous absorption rate constant (1/day)")             # Table 1, PDF pp. 172 & 176 (Ka = 0.478 /day, RSE 9.2%, 95% CI 0.399-0.570)
    lfdepot <- fixed(log(1)); label("Relative subcutaneous bioavailability for Study KPL-914-C002 (fraction)") # Table 1, PDF pp. 172 & 176 (Relative Bioavailability for Study KPL-914-C002 = 1 FIX)

    # Allometric weight scaling exponents (reference weight 80 kg)
    cov_wt_cl <- 0.883; label("Allometric power exponent of body weight on CL/F (unitless)") # Table 1 & footnote, PDF pp. 172 & 176 (CL/F = 0.839 * (WT/80)^0.883, RSE 10.0%, 95% CI 0.702-1.064)
    cov_wt_vc <- 0.837; label("Allometric power exponent of body weight on V/F (unitless)")  # Table 1 & footnote, PDF pp. 172 & 176 (V/F = 8.24 * (WT/80)^0.837, RSE 17.2%, 95% CI 0.560-1.130)

    # Study effect on relative bioavailability
    cov_study_kpl914c001_fdepot <- 0.411; label("Fractional increase in relative bioavailability for Study KPL-914-C001 (fraction)") # Table 1, PDF pp. 172 & 176 (0.411, RSE 20.3%, 95% CI 0.252-0.583)

    # Inter-individual variability (omega^2 = log(CV^2 + 1); cov = r * sqrt(var_cl * var_vc))
    etalcl + etalvc ~ c(0.062520, 0.061527, 0.130917) # Table 1, PDF pp. 172 & 176: BSV CL/F 25.4% (RSE 15.7%), BSV V/F 37.4% (RSE 22.4%), corr(CL/F, V/F) = 0.68 (RSE 20.4%)
    etalka          ~ 0.220749                        # Table 1, PDF pp. 172 & 176: BSV Ka 49.7% (RSE 31.0%)

    # Residual unexplained variability
    expSd <- 0.105518; label("Log-normal residual error SD converted from log10-scale variance (fraction)") # Table 1, PDF pp. 172 & 176: 'Residual Unexplained Variability (Log ug/mL)' = 0.0021 (RSE 6.4%, 95% CI 0.0020-0.0023), 'Additive RUV model in log scale'; read as log10 variance -> log(10)*sqrt(0.0021) = 0.105518 (10.6% CV)
  })

  model({
    # Individual PK parameters (Table 1 footnotes, PDF pp. 172 & 176)
    ka     <- exp(lka + etalka)
    cl     <- exp(lcl + etalcl) * (WT / 80)^cov_wt_cl
    vc     <- exp(lvc + etalvc) * (WT / 80)^cov_wt_vc
    fdepot <- exp(lfdepot) * (1 + cov_study_kpl914c001_fdepot * STUDY_KPL914C001)

    # Micro-constant
    kel <- cl / vc

    # One-compartment first-order subcutaneous absorption ODEs
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Relative subcutaneous bioavailability on depot
    f(depot) <- fdepot

    # Serum concentration (mg / L == ug / mL) and log-normal residual error
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
