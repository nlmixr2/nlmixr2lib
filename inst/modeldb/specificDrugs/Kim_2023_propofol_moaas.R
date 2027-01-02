Kim_2023_propofol_moaas <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid Hill model for the cumulative probability of",
    "reaching each Modified Observer's Assessment of Alertness/Sedation",
    "(MOAA/S) level (MOAA/S <= 4, 3, 2, 1 and 0) versus propofol effect-site",
    "concentration (Ce, ug/mL) during stepwise effect-site target-controlled",
    "infusion (TCI) induction in 49 female adult patients scheduled for breast",
    "cancer surgery with (n = 24) or without (n = 25) prior neoadjuvant",
    "chemotherapy (Kim 2023). Five level-specific Ce50 parameters share a",
    "common Hill steepness coefficient gamma; no inter-individual random",
    "variability was assumed (naive pooled NONMEM 7.5 fit). Age and history",
    "of neoadjuvant chemotherapy were screened as covariates and neither was",
    "retained in the final pooled model. Propofol PK was not fit in the source",
    "paper -- effect-site Ce is supplied as the time-varying covariate CEFFECT",
    "(predicted by the Schnider 1998 TCI controller in the source study).",
    "Exact per-score probabilities follow by differencing adjacent cumulative",
    "curves and enter the six-level ordinal observation moaas. The companion",
    "Bispectral Index model is modellib('Kim_2023_propofol_bis').",
    sep = " "
  )
  reference <- paste(
    "Kim M, Lee J, Kim J, Choi B, Ki S. (2023).",
    "Effect of neoadjuvant chemotherapy on effect-site concentration of",
    "propofol for sedation in patients with breast cancer.",
    "Anesthesia and Pain Medicine 18(1):29-36.",
    "doi:10.17085/apm.22201. PMID: 36746899. PMCID: PMC9902627.",
    sep = " "
  )
  vignette <- "Kim_2023_propofol"
  units <- list(
    time = "min",
    dosing = "(not applicable; propofol effect-site concentration is supplied as the time-varying covariate CEFFECT)",
    concentration = "ug/mL (propofol effect-site concentration via CEFFECT); outputs are probabilities in 0-1 and ordinal MOAA/S score"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying propofol effect-site concentration (ug/mL) driving the sigmoid cumulative probability of each MOAA/S sedation level",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "In the source study, CEFFECT is the propofol effect-site concentration",
        "(Ce, ug/mL) predicted by the Orchestra Base Primea effect-site TCI",
        "pump (Fresenius Kabi, France) running the Schnider 1998 propofol",
        "pharmacokinetic/pharmacodynamic model (Kim 2023 Methods). Target Ce",
        "started at 1.5 ug/mL and was raised in 0.2 ug/mL steps once plasma",
        "and effect-site concentrations equilibrated (maintained for 2 min",
        "whenever MOAA/S decreased) until MOAA/S reached 0; MOAA/S was scored",
        "every 30 s. Users supply CEFFECT from a TCI simulation or from a",
        "propofol PK model coupled to an effect compartment. Set to 0 for the",
        "drug-free baseline."
      ),
      source_name = "Ce"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age at baseline.",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened in NONMEM 7.5 using a minimum objective function value",
        "reduction threshold of 3.84 (df = 1, P < 0.05) and not retained in",
        "the final model (Kim 2023 Methods and Table 3). Cohort eligibility",
        "19-75 years; Group C mean +/- SD 54.08 +/- 12.05 years, Group N",
        "54.52 +/- 9.58 years (Table 1)."
      )
    ),
    PRIOR_CHEMO = list(
      description = "History of neoadjuvant chemotherapy for breast cancer prior to surgery (1 = Group C, received neoadjuvant chemotherapy; 0 = Group N, chemotherapy-naive).",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in NONMEM 7.5 (delta MOFV >= 3.84, P < 0.05) and not a",
        "significant covariate (Kim 2023 Results: 'A history of neoadjuvant",
        "chemotherapy was not a significant covariate'). Group C (n = 24)",
        "regimens: AC (n = 9), TC (n = 7), TCHP (n = 7), ED (n = 1), last",
        "cycle 25.89 +/- 12.30 days (range 6-62 days) before surgery.",
        "Descriptive subgroup fits for Group C and Group N are reported in",
        "Kim 2023 Table 3 and reproduced in the vignette."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 49L,
    n_studies = 1L,
    age_range = "19-75 years (eligibility); Group C 54.08 +/- 12.05 years, Group N 54.52 +/- 9.58 years (mean +/- SD, Kim 2023 Table 1)",
    weight_range = "Group C 61.69 +/- 8.18 kg, Group N 59.04 +/- 6.96 kg (mean +/- SD, Kim 2023 Table 1)",
    height_range = "Group C 157.48 +/- 5.54 cm, Group N 158.76 +/- 4.94 cm (mean +/- SD, Kim 2023 Table 1)",
    bmi_range = "18-29.9 kg/m^2 (eligibility); Group C 24.83 +/- 2.90 kg/m^2, Group N 23.43 +/- 2.70 kg/m^2 (mean +/- SD, Kim 2023 Table 1)",
    sex_female_pct = 100,
    race_ethnicity = "Korean (single centre in Busan; race not tabulated)",
    disease_state = paste(
      "Female adult patients (ASA physical status I-III) scheduled for breast",
      "cancer surgery under general anesthesia. Group C (n = 24 analysed, 1",
      "dropout due to low BIS signal quality index): received neoadjuvant",
      "chemotherapy (AC n = 9, TC n = 7, TCHP n = 7, ED n = 1; mean 25.89",
      "+/- 12.30 days, range 6-62 days since last cycle). Group N (n = 25):",
      "chemotherapy-naive. Exclusions: chemotherapy for non-breast disease,",
      "chronic alcoholism, communication difficulty, anticipated airway",
      "difficulty, sedatives or neuropsychiatric medications."
    ),
    dose_range = paste(
      "Propofol (Fresofol MCT 2%, Fresenius Kabi Korea) via effect-site TCI",
      "(Orchestra Base Primea pump, Schnider 1998 model): initial target Ce",
      "1.5 ug/mL, stepped up by 0.2 ug/mL until MOAA/S = 0. Total propofol",
      "to LOC (MOAA/S <= 1): Group C 126.35 +/- 26.91 mg (2.06 +/- 0.43",
      "mg/kg) over 12.37 +/- 1.89 min; Group N 117.06 +/- 25.23 mg (1.99",
      "+/- 0.38 mg/kg) over 11.66 +/- 2.15 min (Kim 2023 Table 1). No dose",
      "is modelled here; Ce enters as CEFFECT."
    ),
    regions = "Korea (Busan Paik Hospital, Inje University College of Medicine, Busan)",
    biomarkers = paste(
      "Modified Observer's Assessment of Alertness/Sedation (MOAA/S), a",
      "six-level ordinal sedation scale scored 5 (fully alert) down to 0 (no",
      "response to painful trapezius squeeze); assessed every 30 s by a",
      "blinded investigator. LVC defined as MOAA/S 2-3; LOC defined as",
      "MOAA/S 0-1."
    ),
    notes = paste(
      "Prospective single-centre observational study (IRB BP IRB",
      "2019-01-171); 50 enrolled (25 per group), 49 analysed (1 dropout in",
      "Group C due to low BIS SQI); 17 postmenopausal in Group C and 15 in",
      "Group N (Kim 2023 Table 1). Population PD modelling in NONMEM 7.5",
      "with 1,000 nonparametric bootstrap replicates; no inter-individual",
      "random variability was assumed (Table 3 footnote). Parameter estimates",
      "are from Kim 2023 Table 3, 'All patients' column (final model)."
    )
  )

  ini({
    # Fixed-effect estimates from Kim 2023 Table 3 ('All patients' column,
    # final pooled PD model for MOAA/S; 'No interindividual random variability
    # was assumed'). Ascending sigmoid cumulative probabilities:
    #   P(MOAA/S <= n) = Ce^gamma / (Ce50(n)^gamma + Ce^gamma), n = 0..4.
    # Strictly increasing Ce50 ordering (2.29 < 2.51 < 2.69 < 2.97 < 3.54)
    # ensures monotone nested cumulative curves and non-negative exact
    # category probabilities for all Ce >= 0.
    lec50_moaas_le4 <- log(2.29)
    label("Propofol effect-site Ce at 50% probability of MOAA/S <= 4 (ug/mL)") # Table 3 All patients: Ce50 (4) = 2.29 (RSE 1.85%); bootstrap median 2.29 (2.23, 2.35)
    lec50_moaas_le3 <- log(2.51)
    label("Propofol effect-site Ce at 50% probability of MOAA/S <= 3 (ug/mL)") # Table 3 All patients: Ce50 (3) = 2.51 (RSE 1.73%); bootstrap median 2.52 (2.46, 2.57)
    lec50_moaas_le2 <- log(2.69)
    label("Propofol effect-site Ce at 50% probability of MOAA/S <= 2 (ug/mL)") # Table 3 All patients: Ce50 (2) = 2.69 (RSE 1.77%); bootstrap median 2.69 (2.62, 2.75)
    lec50_moaas_le1 <- log(2.97)
    label("Propofol effect-site Ce at 50% probability of MOAA/S <= 1, loss of consciousness (ug/mL)") # Table 3 All patients: Ce50 (1) = 2.97 (RSE 2.00%); bootstrap median 2.96 (2.89, 3.67)
    lec50_moaas_le0 <- log(3.54)
    label("Propofol effect-site Ce at 50% probability of MOAA/S <= 0 (ug/mL)") # Table 3 All patients: Ce50 (0) = 3.54 (RSE 2.30%); bootstrap median 3.54 (3.45, 3.67)
    hill <- 9.93
    label("Shared Hill steepness coefficient gamma for Ce versus MOAA/S probability (unitless)") # Table 3 All patients: gamma = 9.93 (RSE 5.95%); bootstrap median 10.00 (8.73, 10.00); bare natural-scale estimate
  })

  model({
    # 1. Effect-site propofol concentration (ug/mL) from the CEFFECT covariate.
    conc <- max(CEFFECT, 0)

    # 2. Back-transformed Ce50 parameters (ug/mL); no IIV in the source model.
    ec50_moaas_le4 <- exp(lec50_moaas_le4)
    ec50_moaas_le3 <- exp(lec50_moaas_le3)
    ec50_moaas_le2 <- exp(lec50_moaas_le2)
    ec50_moaas_le1 <- exp(lec50_moaas_le1)
    ec50_moaas_le0 <- exp(lec50_moaas_le0)

    # 3. Cumulative probabilities P(MOAA/S <= n) for n = 0..4 (Kim 2023
    #    Methods, Population PD analysis, first equation):
    #      P(MOAA/S <= n) = Ce^gamma / (Ce50(n)^gamma + Ce^gamma).
    #    P(MOAA/S <= 5) is identically 1.
    prob_moaas_le4 <- conc^hill / (ec50_moaas_le4^hill + conc^hill)
    prob_moaas_le3 <- conc^hill / (ec50_moaas_le3^hill + conc^hill)
    prob_moaas_le2 <- conc^hill / (ec50_moaas_le2^hill + conc^hill)
    prob_moaas_le1 <- conc^hill / (ec50_moaas_le1^hill + conc^hill)
    prob_moaas_le0 <- conc^hill / (ec50_moaas_le0^hill + conc^hill)

    # 4. Exact per-score probabilities by differencing adjacent cumulative
    #    curves; all six sum to 1 and are non-negative.
    prob_moaas0 <- prob_moaas_le0
    prob_moaas1 <- prob_moaas_le1 - prob_moaas_le0
    prob_moaas2 <- prob_moaas_le2 - prob_moaas_le1
    prob_moaas3 <- prob_moaas_le3 - prob_moaas_le2
    prob_moaas4 <- prob_moaas_le4 - prob_moaas_le3
    prob_moaas5 <- 1 - prob_moaas_le4

    # 5. Probability-weighted expected MOAA/S score (convenience output).
    moaas_expected <- 0 * prob_moaas0 + 1 * prob_moaas1 + 2 * prob_moaas2 +
      3 * prob_moaas3 + 4 * prob_moaas4 + 5 * prob_moaas5

    # 6. Six-level ordinal observation: simulated category k corresponds to
    #    MOAA/S score k - 1 (category 6, MOAA/S = 5, carries 1 minus the sum
    #    of the five listed probabilities).
    moaas ~ c(prob_moaas0, prob_moaas1, prob_moaas2, prob_moaas3, prob_moaas4)
  })
}
