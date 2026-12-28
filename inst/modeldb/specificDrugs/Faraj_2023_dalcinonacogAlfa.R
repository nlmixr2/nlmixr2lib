Faraj_2023_dalcinonacogAlfa <- function() {
  description <- "Two-compartment population PK model for factor IX (FIX) activity after intravenous and subcutaneous dalcinonacog alfa (a recombinant human FIX variant) in adult men with severe haemophilia B (Faraj 2023). First-order SC absorption with bioavailability, linear elimination, allometric body-weight scaling with fixed exponents (0.75 on CL and Q, 1 on Vc and Vp; 70 kg reference), and an estimated endogenous baseline FIX activity added to the drug-derived concentration."
  reference <- "Faraj A, Le Moan N, Gorina E, Blouse GE, Knudsen T, Simonsson USH. Model-Informed Support of Dose Selection for Prophylactic Treatment with Dalcinonacog Alfa in Adult and Paediatric Hemophilia B Patients. Adv Ther. 2023;40(9):3739-3750. doi:10.1007/s12325-023-02570-6"
  vignette <- "Faraj_2023_dalcinonacogAlfa"
  units <- list(time = "h", dosing = "IU", concentration = "IU/mL")
  dosing <- c("central", "depot")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling on CL and Q (exponent fixed at 0.75) and on Vc and Vp (exponent fixed at 1) with reference weight 70 kg (Faraj 2023 Methods 'Model Building'; supplement final NONMEM code: TVCL = THETA(1)*(WT/70)**0.75, TVV = THETA(2)*(WT/70)**1, TVQ = THETA(4)*(WT/70)**0.75, TVV2 = THETA(5)*(WT/70)**1).",
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    STUDY = list(
      description = "Trial (phase 1/2 ISU-301 in South Korea vs phase 2b DLZ-201 in South Africa)",
      units = NA_character_,
      type = "categorical",
      notes = "Screened by stepwise covariate modelling on CL, Vc, BASE, Q, Vp, ka and F. A trial effect on F was statistically significant (35% lower F in the phase 2b trial, dOFV = -11.5) but was not retained in the final model because of the small sample size, high uncertainty and no impact on descriptive performance (Faraj 2023 Results 'Model Development')."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened by stepwise covariate modelling on CL, Vc, BASE, Q, Vp, ka and F; not retained (Faraj 2023 Methods and Results 'Model Development')."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "dalcinonacog alfa", units = "IU", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dalcinonacog alfa", units = "IU", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dalcinonacog alfa", units = "IU", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 21L,
    n_studies = 2L,
    n_observations = 303L,
    age_range = "10th-90th percentile 26-57 years",
    age_median = "43 years",
    weight_range = "10th-90th percentile 61-81 kg",
    weight_median = "67 kg",
    sex_female_pct = 0,
    race_ethnicity = "Not reported; participants enrolled in South Korea (phase 1/2) and South Africa (phase 2b)",
    disease_state = "Previously treated adults with severe haemophilia B",
    dose_range = "IV 50-150 IU/kg single doses; SC 50-140 IU/kg as single doses or daily for 6 to 28 days",
    regions = "South Korea (ISU-301, NCT03186677) and South Africa (DLZ-201, NCT03995784)",
    notes = "Faraj 2023 Methods 'Study Design and Patients'. Phase 1/2 cohorts: 1 = 70 IU/kg IV single dose; 2-3 = 70 IU/kg IV then 70 or 140 IU/kg SC 4 days later; 4 = 140 IU/kg SC daily for 6 days; 5 = 70 IU/kg IV then 140 IU/kg SC daily for 8 days. Phase 2b (cohort 6): 50 IU/kg IV then 100 IU/kg SC daily for 28 days. 2.9% of samples were below the LOQ (0.008 IU/mL for cohort 1, 0.012 IU/mL otherwise; supplement 'Drug quantification'). FIX activity measured by one-stage clotting assay."
  )

  ini({
    # Structural parameters for a 70 kg reference subject (Faraj 2023 Table 1).
    lcl <- log(436); label("Clearance for the reference 70 kg subject (mL/h)") # Faraj 2023 Table 1: CL = 436 mL/h (RSE 17%)
    lvc <- log(7248); label("Central volume of distribution for the reference 70 kg subject (mL)") # Faraj 2023 Table 1: V = 7248 mL (RSE 13%)
    lq <- log(10930); label("Intercompartmental clearance for the reference 70 kg subject (mL/h)") # Faraj 2023 Table 1: Q = 10,930 mL/h (RSE 44%)
    lvp <- log(7632); label("Peripheral volume of distribution for the reference 70 kg subject (mL)") # Faraj 2023 Table 1: V2 = 7632 mL (RSE 13%)
    lrbase <- log(0.015); label("Endogenous baseline FIX activity (IU/mL)") # Faraj 2023 Table 1: BASE = 0.015 IU/mL (RSE 19%)
    lka <- log(0.023); label("First-order SC absorption rate constant (1/h)") # Faraj 2023 Table 1: ka = 0.023 1/h (RSE 28%)
    lfdepot <- log(0.18); label("SC bioavailability (fraction)") # Faraj 2023 Table 1: F = 18% (RSE 16%)

    # Allometric exponents fixed at 0.75 (clearances) and 1 (volumes)
    # (Faraj 2023 Methods 'Model Building'; supplement NONMEM $PK).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL and Q (unitless)") # Faraj 2023 Methods: fixed exponent 0.75 for clearance terms
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on Vc and Vp (unitless)") # Faraj 2023 Methods: fixed exponent 1 for volume terms

    # Inter-individual variability, reported as %CV (Faraj 2023 Table 1
    # footnote a) and converted to log-normal variances with
    # omega^2 = log(1 + CV^2).
    etalcl ~ 0.06540 # Faraj 2023 Table 1: IIV CL = 26% CV (RSE 31%) -> log(1 + 0.26^2)
    etalrbase ~ 0.32526 # Faraj 2023 Table 1: IIV BASE = 62% CV (RSE 40%) -> log(1 + 0.62^2)
    etalka ~ 0.16252 # Faraj 2023 Table 1: IIV ka = 42% CV (RSE 55%) -> log(1 + 0.42^2)

    # Residual error: NONMEM Y = IPRED*EXP(EPS(1)) (supplement $ERROR), a
    # log-normal residual, reported as a 26% proportional residual error.
    expSd <- 0.26; label("Residual SD on the log scale (unitless)")  # Faraj 2023 Table 1: proportional error = 26% (RSE 6.6%)
  })

  model({
    # Individual parameters (supplement NONMEM $PK). IIV on CL, BASE and ka
    # only; Vc, Q and Vp carry no random effect.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc
    ka <- exp(lka + etalka)
    rbase <- exp(lrbase + etalrbase)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # IV doses go to central; SC doses go to depot.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # FIX activity (IU/mL) = endogenous baseline + dalcinonacog alfa
    # concentration (Faraj 2023 Methods IPRED equation; supplement $ERROR
    # IPRED = BASE + A(2)/S2).
    Cc <- rbase + central / vc
    Cc ~ lnorm(expSd)
  })
}
