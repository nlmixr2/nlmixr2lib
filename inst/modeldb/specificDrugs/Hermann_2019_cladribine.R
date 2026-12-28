Hermann_2019_cladribine <- function() {
  description <- paste(
    "Population pharmacodynamic (QTcF) model for oral cladribine tablets in",
    "adults with relapsing-remitting multiple sclerosis from the CLARITY",
    "Phase III ECG substudy (Hermann 2019; NONMEM VI): sex-specific",
    "pre-dose baseline QTcF (385 ms in men, 405 ms in women) with log-normal",
    "inter-individual variability (3.5% CV) and six-visit inter-occasion",
    "variability (1.7% CV), an additive +2.0 ms post-dose shift at 0.5-4 h",
    "after dosing shared across placebo and cladribine arms, an additive",
    "+4.3 ms step shift from Week 13 onward restricted to female patients in",
    "the 5.25 mg/kg cladribine arm, and additive residual error (8.7 ms).",
    "No significant relationship was retained between QTcF and cladribine",
    "plasma concentration, 2-chloroadenine (M1) concentration, or cladribine",
    "dose.",
    sep = " "
  )

  reference <- paste(
    "Hermann R, Litwin JS, Friberg LE, Dangond F, Munafo A.",
    "Effects of cladribine tablets on heart rate, atrio-ventricular conduction",
    "and cardiac repolarization in patients with relapsing multiple sclerosis.",
    "Br J Clin Pharmacol. 2019;85(7):1484-1494.",
    "doi:10.1111/bcp.13919. PMID: 30883839; PMCID: PMC6595470.",
    "Upstream cladribine PopPK used to simulate exposure in CLARITY:",
    "Savic et al. (2017) Clin Pharmacokinet 56(10):1245-1253; see",
    "modellib('Savic_2017_cladribine').",
    sep = " "
  )

  vignette <- "Hermann_2019_cladribine"

  units <- list(
    time = "h",
    dosing = "n/a (standalone population QTcF model; no drug-concentration effect retained)",
    concentration = "ms (QTcF interval)"
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Time-fixed per subject. Drives both the +20 ms baseline QTcF",
        "difference (405 ms for women vs 385 ms for men) and the female-only",
        "gate on the +4.3 ms Week 13+ shift in the 5.25 mg/kg cladribine arm",
        "(Hermann 2019 Results, Section 'Population PK/PD modelling and",
        "simulation analysis')."
      ),
      source_name = "Sex (women vs men)"
    ),
    DOSE_HIGH = list(
      description = "Highest cumulative-dose arm indicator (1 = cladribine tablets 5.25 mg/kg, 0 = placebo or cladribine tablets 3.5 mg/kg)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo or cladribine 3.5 mg/kg)",
      notes = paste(
        "Time-fixed per subject. Together with SEXF = 1 and T_FIRSTDOSE >=",
        "2016 h (Week 13 onward), switches on the +4.3 ms QTcF shift reported",
        "solely in female patients of the 5.25 mg/kg cladribine group",
        "(Hermann 2019 Results, Section 'Population PK/PD modelling and",
        "simulation analysis'). Neither cladribine 3.5 mg/kg nor males in",
        "either active arm differed from placebo."
      ),
      source_name = "5.25 mg/kg cladribine treatment group"
    ),
    T_LASTDOSE = list(
      description = "Time elapsed since the most recent dose at the current study visit",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying within each visit. Because this is a standalone PD",
        "model with no dosing records, post-dose time is supplied via",
        "T_LASTDOSE rather than rxode2's native tad(). Pre-dose triplicate",
        "ECGs (15 min apart before dosing) correspond to T_LASTDOSE <= 0;",
        "post-dose duplicate ECGs (scheduled 0.5-3 h, observed up to 4 h in",
        "Figure 1) satisfy 0.5 <= T_LASTDOSE <= 4 and receive the shared",
        "+2.0 ms post-dose shift across placebo and cladribine arms."
      ),
      source_name = "Time after treatment administration (0.5-4 h post-dose window)"
    ),
    T_FIRSTDOSE = list(
      description = "Time elapsed since the first study dose (Study Day 1 / Week 1)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying across the 52-week CLARITY ECG substudy visits:",
        "Day 1 (Week 1) = 0 h, Week 5 = 672 h (4 elapsed weeks), Week 9 =",
        "1344 h (8 elapsed weeks), Week 13 = 2016 h (12 elapsed weeks =",
        "Day 85), Week 48 = 7896 h (47 elapsed weeks), Week 52 = 8568 h",
        "(51 elapsed weeks). The step indicator (T_FIRSTDOSE >= 2016) turns",
        "on at Week 13 per Section 'Population PK/PD modelling and simulation",
        "analysis' (note that Section 'Analyses of central QTcF tendencies'",
        "refers to 'starting at Week 9' before deferring to Section 3.8)."
      ),
      source_name = "Study visit week (Day 1, Weeks 5, 9, 13, 48, 52)"
    ),
    OCC = list(
      description = "Study-visit occasion index for inter-occasion variability on baseline QTcF (1 = Day 1/Week 1, 2 = Week 5, 3 = Week 9, 4 = Week 13, 5 = Week 48, 6 = Week 52)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Time-varying across the six CLARITY ECG visits, constant within",
        "each visit. Decomposed into mutually exclusive indicators oc1-oc6",
        "multiplying six shared-variance occasion random effects",
        "(etaiov_lrbase_1..6, 1.7% CV). Setting OCC = 0 switches all",
        "inter-occasion random effects off for typical-value predictions."
      ),
      source_name = "Visit occasion (Day 1, Weeks 5, 9, 13, 48, 52)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 143L,
    n_studies = 1L,
    n_observations = 1534L,
    age_range = "mean 41.6 years (SD 11.0); range not reported",
    weight_range = "mean 72.6 kg (SD 15.5); range not reported",
    sex_female_pct = 65.7,
    race_ethnicity = c(White = 98.6, Asian = 0.7, Other = 0.7),
    disease_state = "Relapsing-remitting multiple sclerosis (RRMS); mean disease duration 10.2 years (SD 8.2)",
    dose_range = paste(
      "Placebo (n = 46), cladribine tablets 3.5 mg/kg (n = 49), or cladribine",
      "tablets 5.25 mg/kg (n = 48) cumulative oral dose over 2 years (10 mg",
      "tablets; up to 20 mg/day on Day 1 of each treatment week for patients",
      ">= 60 kg; treatment weeks 1 and 5 in Years 1 and 2, plus weeks 9 and",
      "13 in Year 1 for the 5.25 mg/kg arm)."
    ),
    regions = "Multinational (23 centres in 9 countries; CLARITY Phase III trial)",
    notes = paste(
      "Demographics from Hermann 2019 Table 1 (N = 143 overall: placebo",
      "n = 46 [50.0% female, age 39.6 +/- 11.7 y, weight 73.2 +/- 16.7 kg],",
      "cladribine 3.5 mg/kg n = 49 [71.4% female, age 41.0 +/- 10.3 y,",
      "weight 71.2 +/- 14.8 kg], cladribine 5.25 mg/kg n = 48 [75.0% female,",
      "age 44.2 +/- 9.4 y, weight 73.7 +/- 15.1 kg]). Abstract and Methods",
      "state n = 135 patients in the ECG substudy (a subset of the n = 173",
      "CLARITY PK subpopulation) providing 1,534 post-dose ECGs (1,210 with",
      "complete timing: 821 cladribine, 389 placebo), with up to 31 ECGs per",
      "patient (screening plus triplicate pre-dose and duplicate post-dose",
      "ECGs on Day 1 and Weeks 5, 9, 13, 48, and 52). Estimation was",
      "performed in NONMEM Version VI, level 2."
    )
  )

  # Implementation notes (see vignette 'Assumptions and deviations' for detail):
  # * Baseline variability form: Hermann 2019 reports IIV (3.5% CV) and IOV
  #   (1.7% CV) on baseline QTcF expressed as coefficients of variation.
  #   Encoded as log-normal random effects on the sex-specific typical baseline
  #   with omega^2 = log(CV^2 + 1), standard for NONMEM QT models.
  # * No drug-concentration slope: cladribine plasma concentration,
  #   2-chloroadenine (M1) concentration, cladribine dose, and an individual
  #   HR-correction exponent alpha (Friberg 2006) were tested and not retained.
  # * Step onset at Week 13: Section 'Population PK/PD modelling and simulation
  #   analysis' specifies the +4.3 ms female 5.25 mg/kg shift 'starting at
  #   Week 13' (T_FIRSTDOSE >= 2016 h = 12 elapsed weeks); Section 'Analyses of
  #   central QTcF tendencies' mentions 'starting at Week 9' before deferring
  #   to Section 3.8. Section 3.8 is followed here.
  ini({
    # Sex-specific pre-dose baseline QTcF (Hermann 2019, Results Section 3.8)
    lrbase <- log(385)
    label("Typical pre-dose baseline QTcF for males (ms)") # Section 3.8: '385 ms for men'
    cov_sexf_rbase <- 20
    label("Additive baseline QTcF shift for females vs males (ms)") # Section 3.8: '405 ms for women and 385 ms for men' (405 - 385 = 20 ms)

    # Shared post-dose QTcF shift (0.5-4 h after dosing, placebo and cladribine)
    cov_t_lastdose_rbase <- 2.0
    label("Additive post-dose QTcF shift at 0.5-4 h after dosing (ms)") # Section 3.8: 'mean post-dose increase of 2.0 ms in QTcF 0.5-4 hours after treatment administration'

    # Subgroup step shift from Week 13 onward (females in 5.25 mg/kg arm only)
    cov_dose_high_sexf_rbase <- 4.3
    label("Additive QTcF shift from Week 13 onward in females on 5.25 mg/kg cladribine (ms)") # Section 3.8: '4.3 ms QTcF increase ... female patients of the 5.25 mg cladribine group, starting at Week 13'

    # Inter-individual and inter-occasion variability on baseline QTcF (%CV -> log(CV^2 + 1))
    etalrbase ~ 0.00122425 # Section 3.8: IIV in baseline QTcF = 3.5% CV; log(0.035^2 + 1) = 0.00122425
    etaiov_lrbase_1 ~ 0.000288958 # Section 3.8: IOV in baseline QTcF = 1.7% CV; log(0.017^2 + 1) = 0.000288958 (Occasion 1: Day 1/Week 1)
    etaiov_lrbase_2 ~ fixed(0.000288958) # Section 3.8: shared IOV variance across visits (Occasion 2: Week 5)
    etaiov_lrbase_3 ~ fixed(0.000288958) # Section 3.8: shared IOV variance across visits (Occasion 3: Week 9)
    etaiov_lrbase_4 ~ fixed(0.000288958) # Section 3.8: shared IOV variance across visits (Occasion 4: Week 13)
    etaiov_lrbase_5 ~ fixed(0.000288958) # Section 3.8: shared IOV variance across visits (Occasion 5: Week 48)
    etaiov_lrbase_6 ~ fixed(0.000288958) # Section 3.8: shared IOV variance across visits (Occasion 6: Week 52)

    # Residual error (Hermann 2019, Results Section 3.8)
    addSd <- 8.7
    label("Additive residual error on QTcF (ms)") # Section 3.8: 'additive residual error variability was 8.7 ms'
  })

  model({
    # 1. Visit occasion indicators for IOV (6 CLARITY ECG visits)
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    iov_lrbase <- oc1 * etaiov_lrbase_1 + oc2 * etaiov_lrbase_2 +
      oc3 * etaiov_lrbase_3 + oc4 * etaiov_lrbase_4 +
      oc5 * etaiov_lrbase_5 + oc6 * etaiov_lrbase_6

    # 2. Individual visit-baseline QTcF (385 ms male, 405 ms female; IIV 3.5% CV, IOV 1.7% CV)
    rbase_typ <- exp(lrbase) + cov_sexf_rbase * SEXF
    rbase_i <- rbase_typ * exp(etalrbase + iov_lrbase)

    # 3. Post-dose window (0.5-4 h after dosing) and Week 13+ step indicator (12 elapsed weeks = 2016 h)
    is_postdose <- (T_LASTDOSE >= 0.5) * (T_LASTDOSE <= 4)
    is_wk13_plus <- (T_FIRSTDOSE >= 2016)

    # 4. Predicted QTcF and additive residual error
    QTcF <- rbase_i +
      cov_t_lastdose_rbase * is_postdose +
      cov_dose_high_sexf_rbase * SEXF * DOSE_HIGH * is_wk13_plus

    QTcF ~ add(addSd)
  })
}
