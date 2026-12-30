Jo_2021_ugt1a9_ontogeny <- function() {
  description <- paste(
    "PBPK system-parameter (hepatic enzyme ontogeny) model. The two UGT1A9",
    "ontogeny profiles that Jo 2021 ran inside the Simcyp v18 Sim-Pediatric",
    "population to select paediatric doses of dapagliflozin (a substrate",
    "about 80% metabolised by UGT1A9): scenario 1, the Simcyp default",
    "UGT1A9 ontogeny (sigmoidal Eq. 1 with a 15-year age cap), and",
    "scenario 2, the literature-based profile the authors built from Badee",
    "2019 and Bhatt 2019 (Eq. 1 to 1 year, then the exponential Eq. 2 to",
    "20 years).",
    "Both are emitted side by side, together with their ratio, which is",
    "what moves the scenario-2 paediatric doses above the scenario-1",
    "doses. This is a SYSTEM layer -- it has no drug, no dosing, no",
    "compartments and no ODEs. Each output is an algebraic function of the",
    "rxode2 time variable, which the model interprets as postnatal age in",
    "YEARS, and is the fraction of adult UGT1A9 activity that multiplies",
    "the UGT1A9 intrinsic clearance in the Simcyp clearance cascade. The",
    "dapagliflozin drug model itself is NOT encoded: its clearance and",
    "first-pass terms depend on Simcyp virtual-population physiology",
    "(enzyme abundances, liver weight, MPPGL, hepatic blood flow, renal",
    "UGT expression, paediatric growth) that the paper does not print.",
    "Deterministic: no variability or uncertainty is reported for any",
    "ontogeny coefficient, so every parameter is fixed.",
    sep = " "
  )
  reference <- paste(
    "Jo H, Pilla Reddy V, Parkinson J, Boulton DW, Tang W.",
    "Model-Informed Pediatric Dose Selection for Dapagliflozin by",
    "Incorporating Developmental Changes.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(2):108-118.",
    "doi:10.1002/psp4.12577.",
    "Equations 1 and 2 are printed in Methods, 'UGT1A9 ontogeny model",
    "development for prospective optimal-dose predictions in pediatric",
    "age groups'; all coefficients are from the Table 1 block 'Pediatric",
    "input parameters for UGT1A9 ontogeny model development'. Scenario 2",
    "is based on the UGT ontogeny review of Badee J, Fowler S, de Wildt",
    "SN, Collier AC, Schmidt S, Parrott N. Clin Pharmacokinet.",
    "2019;58:189-211 (reference 22 of the paper; Figure 2 cites Bhatt DK",
    "et al. Clin Pharmacol Ther. 2019;105:131-141, reference 21, for the",
    "same literature UGT1A9 curve).",
    sep = " "
  )
  vignette <- "Jo_2021_ugt1a9_ontogeny"
  units <- list(
    time = paste(
      "year (postnatal age; scenario 1 is held at its value at the 15-year",
      "age cap and scenario 2 at its value at the 20-year exponential age",
      "cap, so a solve over 0 to 20 covers both profiles in full)"
    ),
    dosing = "n/a (no exogenous dosing; hepatic enzyme ontogeny system model)",
    concentration = paste(
      "n/a (no drug concentration). Both outputs are the fraction of adult",
      "UGT1A9 activity and are unitless, as is their ratio."
    )
  )

  # No covariate columns: both profiles are functions of postnatal age
  # alone. Jo 2021 attaches no sex, weight or disease term to either.

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = paste(
      "Ontogeny functions defined from birth to 20 years (Figure 2 plots",
      "0 to 20 years). Paediatric dose predictions were made for eight age",
      "groups from 1 month to 18 years: 12-18 y, 6-12 y, 2-6 y, 1.5-2 y,",
      "1-1.5 y, 0.5-1 y, 3-6 months and 1-3 months (Methods)."
    ),
    weight_range = "Not reported (Simcyp Sim-Pediatric virtual population defaults)",
    sex_female_pct = 50,
    race_ethnicity = "Not reported (Simcyp Sim-Pediatric virtual population defaults)",
    disease_state = paste(
      "Healthy virtual paediatric subjects (Simcyp 'Sim-Pediatric'). The",
      "only paediatric clinical data, used to re-optimise the drug model",
      "before the ontogeny comparison, were single 2.5-mg and 10-mg doses",
      "in obese adolescents aged 10 to 17 years with type 2 diabetes",
      "(MB102-091, NCT01525238)."
    ),
    dose_range = "n/a (no drug in this model)",
    notes = paste(
      "The ontogeny coefficients are not fitted to a subject-level dataset",
      "in this paper. Scenario 1 restates the Simcyp default UGT1A9",
      "ontogeny (built from refs 26 and 27 of the paper, Strassburg 2002",
      "and Leakey 1987); scenario 2 was constructed by the authors from",
      "the literature of refs 21 and 22 (Bhatt 2019, Badee 2019). Neither",
      "source's donor count is restated, so n_subjects and",
      "n_studies are NA. Each paediatric dose prediction (Table 3) used",
      "100 virtual subjects per age group, 0.5 female, fasted (Methods,",
      "'Simulation settings')."
    )
  )

  paper_specific_parameters <- c(
    "ugt1a9_s1_max",
    "ugt1a9_s1_birth",
    "ugt1a9_s1_t50",
    "ugt1a9_s1_hill",
    "ugt1a9_s1_agecap",
    "ugt1a9_s2_max",
    "ugt1a9_s2_birth",
    "ugt1a9_s2_t50",
    "ugt1a9_s2_hill",
    "ugt1a9_s2_agecap",
    "ugt1a9_s2_c0",
    "ugt1a9_s2_c1",
    "ugt1a9_s2_c2",
    "ugt1a9_s2_c3",
    "ugt1a9_s2_agecap2"
  )

  ini({
    # -----------------------------------------------------------------
    # Jo 2021 Eq. 1 (sigmoidal):
    #   Fraction of UGT1A9 adult activity
    #     = FBirth + (AdultMax - FBirth) * Age^n / (Age50^n + Age^n)
    # Jo 2021 Eq. 2 (additional exponential component):
    #   Fraction of UGT1A9 adult activity = C0 + C1 * exp(C2 * (Age - C3))
    # "The additional exponential in Eq. 2 is manually activated and
    # replaces sigmoidal Eq. 1 for ages beyond the age cap defined for
    # Eq. 1 and within the age cap specified for Eq. 2" (Methods). Age is
    # in years (Figure 2 x-axis 'Age (Years)'; Age50 = 1.16 y for the
    # Simcyp default). Every coefficient is a point value from the Table 1
    # block 'Pediatric input parameters for UGT1A9 ontogeny model
    # development' with no reported uncertainty, so all are fixed().
    # -----------------------------------------------------------------

    # ---- Scenario 1: Simcyp default UGT1A9 ontogeny (Eq. 1 only) ----
    ugt1a9_s1_max <- fixed(1.041)
    label("Scenario 1: maximal fraction of adult UGT1A9 activity AdultMax (unitless)") # Table 1, AdultMax, Scenario 1 column
    ugt1a9_s1_birth <- fixed(0.086)
    label("Scenario 1: fraction of adult UGT1A9 activity at birth FBirth (unitless)") # Table 1, FBirth, Scenario 1 column
    ugt1a9_s1_t50 <- fixed(1.16)
    label("Scenario 1: postnatal age at half-maximal maturation Age50 (year)") # Table 1, Age50, Scenario 1 column
    ugt1a9_s1_hill <- fixed(1.2)
    label("Scenario 1: Hill coefficient n on postnatal age (unitless)") # Table 1, n, Scenario 1 column
    ugt1a9_s1_agecap <- fixed(15)
    label("Scenario 1: age cap of Eq. 1, above which Eq. 1 is held at its capped value (year)") # Table 1, 'Sigmoidal equation age cap', Scenario 1 column

    # ---- Scenario 2: literature-based UGT1A9 ontogeny (Eq. 1, then Eq. 2) ----
    ugt1a9_s2_max <- fixed(1.305)
    label("Scenario 2: maximal fraction of adult UGT1A9 activity AdultMax of Eq. 1 (unitless)") # Table 1, AdultMax, Scenario 2 column
    ugt1a9_s2_birth <- fixed(0)
    label("Scenario 2: fraction of adult UGT1A9 activity at birth FBirth (unitless)") # Table 1, FBirth, Scenario 2 column
    ugt1a9_s2_t50 <- fixed(0.086)
    label("Scenario 2: postnatal age at half-maximal maturation Age50 (year)") # Table 1, Age50, Scenario 2 column
    ugt1a9_s2_hill <- fixed(1.1)
    label("Scenario 2: Hill coefficient n on postnatal age (unitless)") # Table 1, n, Scenario 2 column
    ugt1a9_s2_agecap <- fixed(1)
    label("Scenario 2: age cap of Eq. 1, where Eq. 2 takes over (year)") # Table 1, 'Sigmoidal equation age cap', Scenario 2 column
    ugt1a9_s2_c0 <- fixed(1.243)
    label("Scenario 2: Eq. 2 constant C0 (unitless)") # Table 1, C0, Scenario 2 column (footnote: 'baseline at birth')
    ugt1a9_s2_c1 <- fixed(-0.833)
    label("Scenario 2: Eq. 2 coefficient C1 (unitless)") # Table 1, C1, Scenario 2 column (footnote: 'coefficient')
    ugt1a9_s2_c2 <- fixed(0.2)
    label("Scenario 2: Eq. 2 slope C2 (1/year)") # Table 1, C2, Scenario 2 column (footnote: 'Slope')
    ugt1a9_s2_c3 <- fixed(25)
    label("Scenario 2: Eq. 2 adjusting age C3 (year)") # Table 1, C3, Scenario 2 column (footnote: 'adjusting age')
    ugt1a9_s2_agecap2 <- fixed(20)
    label("Scenario 2: age cap of Eq. 2, above which Eq. 2 is held at its capped value (year)") # Table 1, 'Exponential equation age cap', Scenario 2 column
  })

  model({
    # The rxode2 time variable IS postnatal age in years. Solve over 0 to
    # 20 to trace both profiles as Figure 2 does.
    age <- time

    # ---- Scenario 1: Eq. 1 evaluated at the capped age ----
    # Above the 15-year cap the profile is held at Eq. 1(15) = 0.9985,
    # i.e. the adult value to within 0.2%.
    age_s1 <- (age < ugt1a9_s1_agecap) * age +
      (age >= ugt1a9_s1_agecap) * ugt1a9_s1_agecap
    f_ugt1a9_s1 <- ugt1a9_s1_birth +
      (ugt1a9_s1_max - ugt1a9_s1_birth) * age_s1^ugt1a9_s1_hill /
        (ugt1a9_s1_t50^ugt1a9_s1_hill + age_s1^ugt1a9_s1_hill)

    # ---- Scenario 2: Eq. 1 to 1 year, Eq. 2 from 1 to 20 years ----
    # The capped ages keep each branch finite where it is multiplied out
    # by zero. Above the 20-year exponential cap Eq. 2 is held at its
    # value at 20 years (0.937), the same capped-age reading applied to
    # Eq. 1; the paper does not use ages above 20.
    age_s2a <- (age < ugt1a9_s2_agecap) * age +
      (age >= ugt1a9_s2_agecap) * ugt1a9_s2_agecap
    f_s2_eq1 <- ugt1a9_s2_birth +
      (ugt1a9_s2_max - ugt1a9_s2_birth) * age_s2a^ugt1a9_s2_hill /
        (ugt1a9_s2_t50^ugt1a9_s2_hill + age_s2a^ugt1a9_s2_hill)
    age_s2b <- (age < ugt1a9_s2_agecap2) * age +
      (age >= ugt1a9_s2_agecap2) * ugt1a9_s2_agecap2
    f_s2_eq2 <- ugt1a9_s2_c0 +
      ugt1a9_s2_c1 * exp(ugt1a9_s2_c2 * (age_s2b - ugt1a9_s2_c3))
    f_ugt1a9_s2 <- (age <= ugt1a9_s2_agecap) * f_s2_eq1 +
      (age > ugt1a9_s2_agecap) * f_s2_eq2

    # ---- Scenario-2-to-scenario-1 ratio ----
    # Only the UGT1A9 ontogeny differed between the two paediatric
    # simulation arms (Methods), so this ratio is the whole difference in
    # UGT1A9 intrinsic clearance per subject at a given age. Because
    # UGT1A9 carries about 80% of dapagliflozin metabolism in adults
    # (fm 0.80 to 0.799, Methods and Figure 1) and the remaining routes
    # do not change between arms, it is an upper bound on the ratio of
    # the two arms' clearances.
    f_ugt1a9_ratio_s2_s1 <- f_ugt1a9_s2 / f_ugt1a9_s1
  })
}
