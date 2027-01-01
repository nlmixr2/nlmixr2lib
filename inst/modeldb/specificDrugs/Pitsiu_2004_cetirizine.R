Pitsiu_2004_cetirizine <- function() {
  description <- "One-compartment population PK model with first-order absorption and first-order elimination for oral cetirizine in children aged 0.5-12 years (Pitsiu 2004). CL/F is linear in age with sex-specific intercepts (CL/F = 0.120 * AGE + 0.771 [male] or 0.592 [female] L/h), V/F is linear in age (V/F = 4.00 + 1.42 * AGE L), and ka = theta_ka + CL/V guards against flip-flop. Exponential IIV on CL/F, V/F and ka; proportional residual error."
  reference <- "Pitsiu M, Hussein Z, Majid O, Aarons L, de Longueville M, Stockis A. Retrospective population pharmacokinetic analysis of cetirizine in children aged 6 months to 12 years. Br J Clin Pharmacol. 2004;57(4):402-411. doi:10.1046/j.1365-2125.2003.02017.x"
  vignette <- "Pitsiu_2004_cetirizine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL/F and V/F as an uncentred linear term (Table 4): CL/F = 0.120 * AGE + sex intercept, V/F = 4.00 + 1.42 * AGE. Fitted on children aged 0.5-12 years (Table 1).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Selects the CL/F intercept: 0.771 L/h for males and 0.592 L/h for females (Table 4). The paper coded SEX = 1 for female and SEX = 0 for male, which is the canonical SEXF directly.",
      source_name = "SEX"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant on CL/F and V/F in the univariate analysis (Table 2) but not retained once age was in the model (Table 3, forward selection).",
      source_name = "WT"
    ),
    CRCL = list(
      description = "Creatinine clearance (Traub and Johnson paediatric formula)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Estimated with the Traub and Johnson paediatric formula, which the paper reports in mL/min. Significant on CL/F in the univariate analysis (Table 2, with a MISS indicator for the 29 children without a value) but not retained once age was in the model (Table 3).",
      source_name = "CLcr"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "cetirizine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cetirizine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 112L,
    n_studies = 6L,
    n_observations = 652L,
    age_range = "0.5-12 years (mean 7.0)",
    weight_range = "7.3-53.0 kg (mean 25.5)",
    sex_female_pct = 29.5,
    race_ethnicity = "Not reported",
    disease_state = "Children with pollen-induced or perennial allergic rhinitis, children hospitalised for a chronic respiratory infection or an allergic condition, and children undergoing a simple surgical intervention (studies A-F).",
    dose_range = "Single oral doses of 5 mg or 0.25 mg/kg (infants 0.5-2 years); multiple doses of 5 or 10 mg once daily (5 weeks) or 2.5 or 5 mg twice daily (2 weeks). Capsules, tablets, paediatric drops or oral solution.",
    regions = "Not stated; data from six UCB-funded trials (studies A-F, references 2-6 of the paper).",
    samples = "64 children with rich profiles (7-11 samples over 24-72 h; 19 of them also with sparse steady-state samples) and 48 children with one steady-state sample. Plasma cetirizine by HPLC-UV (LLOQ 20 ng/mL) or GC with nitrogen-specific detection (LLOQ 10 ng/mL).",
    estimation = "NONMEM V level 1.1, FO",
    notes = "33 female and 79 male children; mean BSA 0.92 m^2, mean CLcr 59.5 mL/min in the 83 children with a value (Table 1)."
  )

  ini({
    # Final model (Table 4):
    #   CL/F (L/h) = theta_CL,AGE * AGE + theta_CL,M * (1 - SEX) + theta_CL,F * SEX
    #   V/F  (L)   = theta_V + theta_V,AGE * AGE
    #   ka   (1/h) = theta_ka + CL/V
    lcl <- log(0.771); label("CL/F intercept at AGE = 0, males (L/h)") # Table 4 theta_CL,M 0.771 (95% CI 0.602-0.940)
    lcl_female <- log(0.592); label("CL/F intercept at AGE = 0, females (L/h)") # Table 4 theta_CL,F 0.592 (95% CI 0.353-0.831)
    cov_age_cl <- 0.120; label("Linear increase of CL/F per year of age (L/h/year)") # Table 4 theta_CL,AGE 0.120 (95% CI 0.0957-0.144)
    lvc <- log(4.00); label("V/F intercept at AGE = 0 (L)") # Table 4 theta_V 4.00 (95% CI 3.11-4.89)
    cov_age_vc <- 1.42; label("Linear increase of V/F per year of age (L/year)") # Table 4 theta_V,AGE 1.42 (95% CI 1.22-1.62)
    lka_minus_kel <- log(2.14); label("Additive term theta_ka in ka = theta_ka + CL/V (1/h)") # Table 4 theta_ka 2.14 (95% CI 1.57-2.71)

    # Table 4 reports IIV as %CV = 100 * sqrt(OMEGA variance) (footnote), so
    # each variance is (CV/100)^2.
    etalcl ~ 0.126736 # Table 4 IIV CL/F 35.6% -> 0.356^2
    etalvc ~ 0.038809 # Table 4 IIV V/F 19.7% -> 0.197^2
    etalka_minus_kel ~ 2.1025 # Table 4 IIV ka 145% -> 1.45^2

    propSd <- 0.269; label("Proportional residual error (fraction)") # Table 4 residual variability 26.9% CV (95% CI 22.5-30.7)
  })

  model({
    cl <- (cov_age_cl * AGE + exp(lcl) * (1 - SEXF) + exp(lcl_female) * SEXF) * exp(etalcl)
    vc <- (exp(lvc) + cov_age_vc * AGE) * exp(etalvc)
    kel <- cl / vc
    ka <- exp(lka_minus_kel + etalka_minus_kel) + kel

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and V/F in L give mg/L; x 1000 gives ng/mL.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
