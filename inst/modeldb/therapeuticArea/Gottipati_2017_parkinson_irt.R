Gottipati_2017_parkinson_irt <- function() {
  description <- paste(
    "Longitudinal item response theory (IRT) model of the 68-item MDS-UPDRS questionnaire in de novo Parkinson's disease",
    "(Gottipati 2017, single latent variable model, simultaneous estimation; the paper's Appendix I).",
    "One latent 'disability' variable starts at an individual N(0, 1) value and rises linearly with time since the baseline visit",
    "at 0.02 units/month. Each item score is a 2PL graded-response (proportional-odds) function of disability:",
    "P(score >= k) = expit(a_j * (disability - b_jk)); 65 items are scored 0-4, item 62 (Hoehn and Yahr stage) 0-5,",
    "and items 60 and 61 (dyskinesia present / interfered with ratings) are binary.",
    "The item to which an observation row refers is the covariate ITEM_MDSUPDRS (1-68, the paper's item numbering).",
    "The paper's final three-latent-variable mixture model is not included: its published discrimination parameters",
    "are not usable and its random-effect block is unreported (see the vignette).",
    "Between-subject variability of the slope is not reported and is fixed to zero."
  )
  reference <- paste(
    "Gottipati G, Karlsson MO, Plan EL.",
    "Modeling a Composite Score in Parkinson's Disease Using Item Response Theory.",
    "The AAPS Journal 2017;19(3):837-845.",
    "doi:10.1208/s12248-017-0058-8.",
    "Item parameters from Electronic Supplementary Material Appendix I (12248_2017_58_MOESM1_ESM.pdf)."
  )
  vignette <- "Gottipati_2017_parkinson_irt"
  units <- list(
    time = "month",
    dosing = "(none; disease-progression model without drug input)",
    concentration = "(unitless; latent disability on a standard-deviation scale and ordinal MDS-UPDRS item scores)"
  )

  covariateData <- list(
    ITEM_MDSUPDRS = list(
      description = paste(
        "MDS-UPDRS item scored on the observation row, numbered 1-68 as in Gottipati 2017 Appendix I:",
        "1-13 Part I (non-motor experiences of daily living), 14-26 Part II (motor experiences of daily living),",
        "27-59 Part III motor examination items, 60 'were dyskinesias present', 61 'did these movements interfere with ratings',",
        "62 Hoehn and Yahr stage, 63-68 Part IV (motor complications)."
      ),
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Selects the item's discrimination and difficulty parameters on each observation row; it is not a reference contrast.",
        "Items 60 and 61 are binary (0/1); item 62 has six categories (0-5); every other item has five (0-4).",
        "Within Part III the sided items are numbered right-before-left (e.g. 30 rigidity right upper extremity, 31 left upper extremity);",
        "the full item list with names is in the model's ini() comments and in the vignette."
      ),
      source_name = "item j (Appendix I 'Item -j')"
    )
  )

  paper_specific_parameters <- c(
    "diffge1_updrs1",
    "diffge1_updrs10",
    "diffge1_updrs11",
    "diffge1_updrs12",
    "diffge1_updrs13",
    "diffge1_updrs14",
    "diffge1_updrs15",
    "diffge1_updrs16",
    "diffge1_updrs17",
    "diffge1_updrs18",
    "diffge1_updrs19",
    "diffge1_updrs2",
    "diffge1_updrs20",
    "diffge1_updrs21",
    "diffge1_updrs22",
    "diffge1_updrs23",
    "diffge1_updrs24",
    "diffge1_updrs25",
    "diffge1_updrs26",
    "diffge1_updrs27",
    "diffge1_updrs28",
    "diffge1_updrs29",
    "diffge1_updrs3",
    "diffge1_updrs30",
    "diffge1_updrs31",
    "diffge1_updrs32",
    "diffge1_updrs33",
    "diffge1_updrs34",
    "diffge1_updrs35",
    "diffge1_updrs36",
    "diffge1_updrs37",
    "diffge1_updrs38",
    "diffge1_updrs39",
    "diffge1_updrs4",
    "diffge1_updrs40",
    "diffge1_updrs41",
    "diffge1_updrs42",
    "diffge1_updrs43",
    "diffge1_updrs44",
    "diffge1_updrs45",
    "diffge1_updrs46",
    "diffge1_updrs47",
    "diffge1_updrs48",
    "diffge1_updrs49",
    "diffge1_updrs5",
    "diffge1_updrs50",
    "diffge1_updrs51",
    "diffge1_updrs52",
    "diffge1_updrs53",
    "diffge1_updrs54",
    "diffge1_updrs55",
    "diffge1_updrs56",
    "diffge1_updrs57",
    "diffge1_updrs58",
    "diffge1_updrs59",
    "diffge1_updrs6",
    "diffge1_updrs60",
    "diffge1_updrs61",
    "diffge1_updrs62",
    "diffge1_updrs63",
    "diffge1_updrs64",
    "diffge1_updrs65",
    "diffge1_updrs66",
    "diffge1_updrs67",
    "diffge1_updrs68",
    "diffge1_updrs7",
    "diffge1_updrs8",
    "diffge1_updrs9",
    "diffge2_updrs1",
    "diffge2_updrs10",
    "diffge2_updrs11",
    "diffge2_updrs12",
    "diffge2_updrs13",
    "diffge2_updrs14",
    "diffge2_updrs15",
    "diffge2_updrs16",
    "diffge2_updrs17",
    "diffge2_updrs18",
    "diffge2_updrs19",
    "diffge2_updrs2",
    "diffge2_updrs20",
    "diffge2_updrs21",
    "diffge2_updrs22",
    "diffge2_updrs23",
    "diffge2_updrs24",
    "diffge2_updrs25",
    "diffge2_updrs26",
    "diffge2_updrs27",
    "diffge2_updrs28",
    "diffge2_updrs29",
    "diffge2_updrs3",
    "diffge2_updrs30",
    "diffge2_updrs31",
    "diffge2_updrs32",
    "diffge2_updrs33",
    "diffge2_updrs34",
    "diffge2_updrs35",
    "diffge2_updrs36",
    "diffge2_updrs37",
    "diffge2_updrs38",
    "diffge2_updrs39",
    "diffge2_updrs4",
    "diffge2_updrs40",
    "diffge2_updrs41",
    "diffge2_updrs42",
    "diffge2_updrs43",
    "diffge2_updrs44",
    "diffge2_updrs45",
    "diffge2_updrs46",
    "diffge2_updrs47",
    "diffge2_updrs48",
    "diffge2_updrs49",
    "diffge2_updrs5",
    "diffge2_updrs50",
    "diffge2_updrs51",
    "diffge2_updrs52",
    "diffge2_updrs53",
    "diffge2_updrs54",
    "diffge2_updrs55",
    "diffge2_updrs56",
    "diffge2_updrs57",
    "diffge2_updrs58",
    "diffge2_updrs59",
    "diffge2_updrs6",
    "diffge2_updrs62",
    "diffge2_updrs63",
    "diffge2_updrs64",
    "diffge2_updrs65",
    "diffge2_updrs66",
    "diffge2_updrs67",
    "diffge2_updrs68",
    "diffge2_updrs7",
    "diffge2_updrs8",
    "diffge2_updrs9",
    "diffge3_updrs1",
    "diffge3_updrs10",
    "diffge3_updrs11",
    "diffge3_updrs12",
    "diffge3_updrs13",
    "diffge3_updrs14",
    "diffge3_updrs15",
    "diffge3_updrs16",
    "diffge3_updrs17",
    "diffge3_updrs18",
    "diffge3_updrs19",
    "diffge3_updrs2",
    "diffge3_updrs20",
    "diffge3_updrs21",
    "diffge3_updrs22",
    "diffge3_updrs23",
    "diffge3_updrs24",
    "diffge3_updrs25",
    "diffge3_updrs26",
    "diffge3_updrs27",
    "diffge3_updrs28",
    "diffge3_updrs29",
    "diffge3_updrs3",
    "diffge3_updrs30",
    "diffge3_updrs31",
    "diffge3_updrs32",
    "diffge3_updrs33",
    "diffge3_updrs34",
    "diffge3_updrs35",
    "diffge3_updrs36",
    "diffge3_updrs37",
    "diffge3_updrs38",
    "diffge3_updrs39",
    "diffge3_updrs4",
    "diffge3_updrs40",
    "diffge3_updrs41",
    "diffge3_updrs42",
    "diffge3_updrs43",
    "diffge3_updrs44",
    "diffge3_updrs45",
    "diffge3_updrs46",
    "diffge3_updrs47",
    "diffge3_updrs48",
    "diffge3_updrs49",
    "diffge3_updrs5",
    "diffge3_updrs50",
    "diffge3_updrs51",
    "diffge3_updrs52",
    "diffge3_updrs53",
    "diffge3_updrs54",
    "diffge3_updrs55",
    "diffge3_updrs56",
    "diffge3_updrs57",
    "diffge3_updrs58",
    "diffge3_updrs59",
    "diffge3_updrs6",
    "diffge3_updrs62",
    "diffge3_updrs63",
    "diffge3_updrs64",
    "diffge3_updrs65",
    "diffge3_updrs66",
    "diffge3_updrs67",
    "diffge3_updrs68",
    "diffge3_updrs7",
    "diffge3_updrs8",
    "diffge3_updrs9",
    "diffge4_updrs1",
    "diffge4_updrs10",
    "diffge4_updrs11",
    "diffge4_updrs12",
    "diffge4_updrs13",
    "diffge4_updrs14",
    "diffge4_updrs15",
    "diffge4_updrs16",
    "diffge4_updrs17",
    "diffge4_updrs18",
    "diffge4_updrs19",
    "diffge4_updrs2",
    "diffge4_updrs20",
    "diffge4_updrs21",
    "diffge4_updrs22",
    "diffge4_updrs23",
    "diffge4_updrs24",
    "diffge4_updrs25",
    "diffge4_updrs26",
    "diffge4_updrs27",
    "diffge4_updrs28",
    "diffge4_updrs29",
    "diffge4_updrs3",
    "diffge4_updrs30",
    "diffge4_updrs31",
    "diffge4_updrs32",
    "diffge4_updrs33",
    "diffge4_updrs34",
    "diffge4_updrs35",
    "diffge4_updrs36",
    "diffge4_updrs37",
    "diffge4_updrs38",
    "diffge4_updrs39",
    "diffge4_updrs4",
    "diffge4_updrs40",
    "diffge4_updrs41",
    "diffge4_updrs42",
    "diffge4_updrs43",
    "diffge4_updrs44",
    "diffge4_updrs45",
    "diffge4_updrs46",
    "diffge4_updrs47",
    "diffge4_updrs48",
    "diffge4_updrs49",
    "diffge4_updrs5",
    "diffge4_updrs50",
    "diffge4_updrs51",
    "diffge4_updrs52",
    "diffge4_updrs53",
    "diffge4_updrs54",
    "diffge4_updrs55",
    "diffge4_updrs56",
    "diffge4_updrs57",
    "diffge4_updrs58",
    "diffge4_updrs59",
    "diffge4_updrs6",
    "diffge4_updrs62",
    "diffge4_updrs63",
    "diffge4_updrs64",
    "diffge4_updrs65",
    "diffge4_updrs66",
    "diffge4_updrs67",
    "diffge4_updrs68",
    "diffge4_updrs7",
    "diffge4_updrs8",
    "diffge4_updrs9",
    "diffge5_updrs62",
    "discr_updrs1",
    "discr_updrs10",
    "discr_updrs11",
    "discr_updrs12",
    "discr_updrs13",
    "discr_updrs14",
    "discr_updrs15",
    "discr_updrs16",
    "discr_updrs17",
    "discr_updrs18",
    "discr_updrs19",
    "discr_updrs2",
    "discr_updrs20",
    "discr_updrs21",
    "discr_updrs22",
    "discr_updrs23",
    "discr_updrs24",
    "discr_updrs25",
    "discr_updrs26",
    "discr_updrs27",
    "discr_updrs28",
    "discr_updrs29",
    "discr_updrs3",
    "discr_updrs30",
    "discr_updrs31",
    "discr_updrs32",
    "discr_updrs33",
    "discr_updrs34",
    "discr_updrs35",
    "discr_updrs36",
    "discr_updrs37",
    "discr_updrs38",
    "discr_updrs39",
    "discr_updrs4",
    "discr_updrs40",
    "discr_updrs41",
    "discr_updrs42",
    "discr_updrs43",
    "discr_updrs44",
    "discr_updrs45",
    "discr_updrs46",
    "discr_updrs47",
    "discr_updrs48",
    "discr_updrs49",
    "discr_updrs5",
    "discr_updrs50",
    "discr_updrs51",
    "discr_updrs52",
    "discr_updrs53",
    "discr_updrs54",
    "discr_updrs55",
    "discr_updrs56",
    "discr_updrs57",
    "discr_updrs58",
    "discr_updrs59",
    "discr_updrs6",
    "discr_updrs60",
    "discr_updrs61",
    "discr_updrs62",
    "discr_updrs63",
    "discr_updrs64",
    "discr_updrs65",
    "discr_updrs66",
    "discr_updrs67",
    "discr_updrs68",
    "discr_updrs7",
    "discr_updrs8",
    "discr_updrs9",
    "disab0"
  )

  population <- list(
    species = "human",
    n_subjects = 430L,
    n_studies = 1L,
    age_range = "33-85 years (mean 62, SD 9.7; Table I, N = 423)",
    sex_female_pct = 35,
    race_ethnicity = c(White = 92, `Black/African American` = 1, Asian = 2, Other = 4),
    disease_state = paste(
      "De novo Parkinson's disease (Parkinson's Progression Markers Initiative De Novo PD cohort):",
      "diagnosed for 2 years or less and not on PD medication at baseline;",
      "mean disease duration since diagnosis 6.7 months (range 0.4-35.8)."
    ),
    dose_range = "No study drug; PD medications were allowed after entry and their effect is not separated from disease progression.",
    regions = "Multinational (PPMI)",
    notes = paste(
      "163,070 item-level MDS-UPDRS observations from 430 subjects up to 48 months (Results); Table I describes the 423 subjects at the baseline visit.",
      "Visits every 3 months to month 12, then every 6 months to month 48. Part III used pre-dose assessments only.",
      "Baseline MDS-UPDRS (Table I): total 32.4 (SD 13.1), Part I 5.6 (4.1), Part II 5.9 (4.2), Part III 20.9 (8.9).",
      "Handedness: right 89%, left 9%, mixed 2%."
    )
  )

  ini({
    # Latent disability: D_i(t) = (theta_baseline + eta_baseline) + (theta_slope + eta_slope) * t
    disab0 <- fixed(0); label("Typical baseline disability on the standard-deviation scale (unitless)") # Methods 'IRT Latent Variable Model': baseline centred on a typical value of 0
    slope_disab <- 0.02; label("Typical linear disease-progression rate of disability (1/month)") # Results 'Single Latent Variable Model': 0.02 units/month (50 months per SD)

    etadisab0 ~ fixed(1) # Methods: baseline disability variance set to 1, N(0, omega^2 = 1)
    etaslope_disab ~ fixed(0) # slope IIV variance not reported anywhere; held at 0, so the reported -0.25 correlation with baseline cannot be carried

    # 2PL graded-response item parameters, Appendix I (single latent variable, simultaneous approach).
    # discr_updrs<j> = a_j; diffge<k>_updrs<j> = b_jk, the disability at which P(score >= k) = 0.5.
    # Values of about 50 above the preceding threshold are the source's constraint for categories never observed.
    # Item 1 (Part I) 'Cognitive impairment'
    discr_updrs1 <- fixed(0.53); label("Item 1 discrimination a (unitless)") # Appendix I item 1 a_j = 0.53
    diffge1_updrs1 <- fixed(1.9); label("Item 1 difficulty b for P(score >= 1) (unitless)") # Appendix I item 1 b_j,k category '>1' = 1.9
    diffge2_updrs1 <- fixed(6); label("Item 1 difficulty b for P(score >= 2) (unitless)") # Appendix I item 1 b_j,k category '>2' = 6
    diffge3_updrs1 <- fixed(9.7); label("Item 1 difficulty b for P(score >= 3) (unitless)") # Appendix I item 1 b_j,k category '>3' = 9.7
    diffge4_updrs1 <- fixed(60); label("Item 1 difficulty b for P(score >= 4) (unitless)") # Appendix I item 1 b_j,k category '=4' = 60
    # Item 2 (Part I) 'Hallucinations and psychosis'
    discr_updrs2 <- fixed(0.62); label("Item 2 discrimination a (unitless)") # Appendix I item 2 a_j = 0.62
    diffge1_updrs2 <- fixed(5); label("Item 2 difficulty b for P(score >= 1) (unitless)") # Appendix I item 2 b_j,k category '>1' = 5
    diffge2_updrs2 <- fixed(9.4); label("Item 2 difficulty b for P(score >= 2) (unitless)") # Appendix I item 2 b_j,k category '>2' = 9.4
    diffge3_updrs2 <- fixed(12); label("Item 2 difficulty b for P(score >= 3) (unitless)") # Appendix I item 2 b_j,k category '>3' = 12
    diffge4_updrs2 <- fixed(62); label("Item 2 difficulty b for P(score >= 4) (unitless)") # Appendix I item 2 b_j,k category '=4' = 62
    # Item 3 (Part I) 'Depressed mood'
    discr_updrs3 <- fixed(0.52); label("Item 3 discrimination a (unitless)") # Appendix I item 3 a_j = 0.52
    diffge1_updrs3 <- fixed(2.2); label("Item 3 difficulty b for P(score >= 1) (unitless)") # Appendix I item 3 b_j,k category '>1' = 2.2
    diffge2_updrs3 <- fixed(5.6); label("Item 3 difficulty b for P(score >= 2) (unitless)") # Appendix I item 3 b_j,k category '>2' = 5.6
    diffge3_updrs3 <- fixed(8.7); label("Item 3 difficulty b for P(score >= 3) (unitless)") # Appendix I item 3 b_j,k category '>3' = 8.7
    diffge4_updrs3 <- fixed(13); label("Item 3 difficulty b for P(score >= 4) (unitless)") # Appendix I item 3 b_j,k category '=4' = 13
    # Item 4 (Part I) 'Anxious mood'
    discr_updrs4 <- fixed(0.46); label("Item 4 discrimination a (unitless)") # Appendix I item 4 a_j = 0.46
    diffge1_updrs4 <- fixed(1.7); label("Item 4 difficulty b for P(score >= 1) (unitless)") # Appendix I item 4 b_j,k category '>1' = 1.7
    diffge2_updrs4 <- fixed(5.9); label("Item 4 difficulty b for P(score >= 2) (unitless)") # Appendix I item 4 b_j,k category '>2' = 5.9
    diffge3_updrs4 <- fixed(9.6); label("Item 4 difficulty b for P(score >= 3) (unitless)") # Appendix I item 4 b_j,k category '>3' = 9.6
    diffge4_updrs4 <- fixed(14); label("Item 4 difficulty b for P(score >= 4) (unitless)") # Appendix I item 4 b_j,k category '=4' = 14
    # Item 5 (Part I) 'Apathy'
    discr_updrs5 <- fixed(0.85); label("Item 5 discrimination a (unitless)") # Appendix I item 5 a_j = 0.85
    diffge1_updrs5 <- fixed(1.9); label("Item 5 difficulty b for P(score >= 1) (unitless)") # Appendix I item 5 b_j,k category '>1' = 1.9
    diffge2_updrs5 <- fixed(3.8); label("Item 5 difficulty b for P(score >= 2) (unitless)") # Appendix I item 5 b_j,k category '>2' = 3.8
    diffge3_updrs5 <- fixed(6.5); label("Item 5 difficulty b for P(score >= 3) (unitless)") # Appendix I item 5 b_j,k category '>3' = 6.5
    diffge4_updrs5 <- fixed(9.9); label("Item 5 difficulty b for P(score >= 4) (unitless)") # Appendix I item 5 b_j,k category '=4' = 9.9
    # Item 6 (Part I) 'Features of dopamine dysregulation syndrome (DDS)'
    discr_updrs6 <- fixed(0.63); label("Item 6 discrimination a (unitless)") # Appendix I item 6 a_j = 0.63
    diffge1_updrs6 <- fixed(5.8); label("Item 6 difficulty b for P(score >= 1) (unitless)") # Appendix I item 6 b_j,k category '>1' = 5.8
    diffge2_updrs6 <- fixed(9); label("Item 6 difficulty b for P(score >= 2) (unitless)") # Appendix I item 6 b_j,k category '>2' = 9
    diffge3_updrs6 <- fixed(13); label("Item 6 difficulty b for P(score >= 3) (unitless)") # Appendix I item 6 b_j,k category '>3' = 13
    diffge4_updrs6 <- fixed(63); label("Item 6 difficulty b for P(score >= 4) (unitless)") # Appendix I item 6 b_j,k category '=4' = 63
    # Item 7 (Part I) 'Sleep problems'
    discr_updrs7 <- fixed(0.41); label("Item 7 discrimination a (unitless)") # Appendix I item 7 a_j = 0.41
    diffge1_updrs7 <- fixed(-0.39); label("Item 7 difficulty b for P(score >= 1) (unitless)") # Appendix I item 7 b_j,k category '>1' = -0.39
    diffge2_updrs7 <- fixed(2.7); label("Item 7 difficulty b for P(score >= 2) (unitless)") # Appendix I item 7 b_j,k category '>2' = 2.7
    diffge3_updrs7 <- fixed(5.8); label("Item 7 difficulty b for P(score >= 3) (unitless)") # Appendix I item 7 b_j,k category '>3' = 5.8
    diffge4_updrs7 <- fixed(10); label("Item 7 difficulty b for P(score >= 4) (unitless)") # Appendix I item 7 b_j,k category '=4' = 10
    # Item 8 (Part I) 'Daytime sleepiness'
    discr_updrs8 <- fixed(0.63); label("Item 8 discrimination a (unitless)") # Appendix I item 8 a_j = 0.63
    diffge1_updrs8 <- fixed(-0.39); label("Item 8 difficulty b for P(score >= 1) (unitless)") # Appendix I item 8 b_j,k category '>1' = -0.39
    diffge2_updrs8 <- fixed(2.1); label("Item 8 difficulty b for P(score >= 2) (unitless)") # Appendix I item 8 b_j,k category '>2' = 2.1
    diffge3_updrs8 <- fixed(7.9); label("Item 8 difficulty b for P(score >= 3) (unitless)") # Appendix I item 8 b_j,k category '>3' = 7.9
    diffge4_updrs8 <- fixed(11); label("Item 8 difficulty b for P(score >= 4) (unitless)") # Appendix I item 8 b_j,k category '=4' = 11
    # Item 9 (Part I) 'Pain and other sensations'
    discr_updrs9 <- fixed(0.63); label("Item 9 discrimination a (unitless)") # Appendix I item 9 a_j = 0.63
    diffge1_updrs9 <- fixed(-0.18); label("Item 9 difficulty b for P(score >= 1) (unitless)") # Appendix I item 9 b_j,k category '>1' = -0.18
    diffge2_updrs9 <- fixed(3.1); label("Item 9 difficulty b for P(score >= 2) (unitless)") # Appendix I item 9 b_j,k category '>2' = 3.1
    diffge3_updrs9 <- fixed(4.9); label("Item 9 difficulty b for P(score >= 3) (unitless)") # Appendix I item 9 b_j,k category '>3' = 4.9
    diffge4_updrs9 <- fixed(7.9); label("Item 9 difficulty b for P(score >= 4) (unitless)") # Appendix I item 9 b_j,k category '=4' = 7.9
    # Item 10 (Part I) 'Urinary problems'
    discr_updrs10 <- fixed(0.65); label("Item 10 discrimination a (unitless)") # Appendix I item 10 a_j = 0.65
    diffge1_updrs10 <- fixed(0.012); label("Item 10 difficulty b for P(score >= 1) (unitless)") # Appendix I item 10 b_j,k category '>1' = 0.012
    diffge2_updrs10 <- fixed(3.1); label("Item 10 difficulty b for P(score >= 2) (unitless)") # Appendix I item 10 b_j,k category '>2' = 3.1
    diffge3_updrs10 <- fixed(5.3); label("Item 10 difficulty b for P(score >= 3) (unitless)") # Appendix I item 10 b_j,k category '>3' = 5.3
    diffge4_updrs10 <- fixed(8.3); label("Item 10 difficulty b for P(score >= 4) (unitless)") # Appendix I item 10 b_j,k category '=4' = 8.3
    # Item 11 (Part I) 'Constipation problems'
    discr_updrs11 <- fixed(0.67); label("Item 11 discrimination a (unitless)") # Appendix I item 11 a_j = 0.67
    diffge1_updrs11 <- fixed(0.8); label("Item 11 difficulty b for P(score >= 1) (unitless)") # Appendix I item 11 b_j,k category '>1' = 0.8
    diffge2_updrs11 <- fixed(3.9); label("Item 11 difficulty b for P(score >= 2) (unitless)") # Appendix I item 11 b_j,k category '>2' = 3.9
    diffge3_updrs11 <- fixed(6.7); label("Item 11 difficulty b for P(score >= 3) (unitless)") # Appendix I item 11 b_j,k category '>3' = 6.7
    diffge4_updrs11 <- fixed(57); label("Item 11 difficulty b for P(score >= 4) (unitless)") # Appendix I item 11 b_j,k category '=4' = 57
    # Item 12 (Part I) 'Lightheadedness on standing'
    discr_updrs12 <- fixed(0.59); label("Item 12 discrimination a (unitless)") # Appendix I item 12 a_j = 0.59
    diffge1_updrs12 <- fixed(1.9); label("Item 12 difficulty b for P(score >= 1) (unitless)") # Appendix I item 12 b_j,k category '>1' = 1.9
    diffge2_updrs12 <- fixed(5.1); label("Item 12 difficulty b for P(score >= 2) (unitless)") # Appendix I item 12 b_j,k category '>2' = 5.1
    diffge3_updrs12 <- fixed(8); label("Item 12 difficulty b for P(score >= 3) (unitless)") # Appendix I item 12 b_j,k category '>3' = 8
    diffge4_updrs12 <- fixed(58); label("Item 12 difficulty b for P(score >= 4) (unitless)") # Appendix I item 12 b_j,k category '=4' = 58
    # Item 13 (Part I) 'Fatigue'
    discr_updrs13 <- fixed(0.71); label("Item 13 discrimination a (unitless)") # Appendix I item 13 a_j = 0.71
    diffge1_updrs13 <- fixed(-0.12); label("Item 13 difficulty b for P(score >= 1) (unitless)") # Appendix I item 13 b_j,k category '>1' = -0.12
    diffge2_updrs13 <- fixed(2.8); label("Item 13 difficulty b for P(score >= 2) (unitless)") # Appendix I item 13 b_j,k category '>2' = 2.8
    diffge3_updrs13 <- fixed(5.2); label("Item 13 difficulty b for P(score >= 3) (unitless)") # Appendix I item 13 b_j,k category '>3' = 5.2
    diffge4_updrs13 <- fixed(7.5); label("Item 13 difficulty b for P(score >= 4) (unitless)") # Appendix I item 13 b_j,k category '=4' = 7.5
    # Item 14 (Part II) 'Speech'
    discr_updrs14 <- fixed(0.9); label("Item 14 discrimination a (unitless)") # Appendix I item 14 a_j = 0.9
    diffge1_updrs14 <- fixed(0.73); label("Item 14 difficulty b for P(score >= 1) (unitless)") # Appendix I item 14 b_j,k category '>1' = 0.73
    diffge2_updrs14 <- fixed(2.3); label("Item 14 difficulty b for P(score >= 2) (unitless)") # Appendix I item 14 b_j,k category '>2' = 2.3
    diffge3_updrs14 <- fixed(4.8); label("Item 14 difficulty b for P(score >= 3) (unitless)") # Appendix I item 14 b_j,k category '>3' = 4.8
    diffge4_updrs14 <- fixed(55); label("Item 14 difficulty b for P(score >= 4) (unitless)") # Appendix I item 14 b_j,k category '=4' = 55
    # Item 15 (Part II) 'Saliva and drooling'
    discr_updrs15 <- fixed(0.92); label("Item 15 discrimination a (unitless)") # Appendix I item 15 a_j = 0.92
    diffge1_updrs15 <- fixed(0.74); label("Item 15 difficulty b for P(score >= 1) (unitless)") # Appendix I item 15 b_j,k category '>1' = 0.74
    diffge2_updrs15 <- fixed(1.8); label("Item 15 difficulty b for P(score >= 2) (unitless)") # Appendix I item 15 b_j,k category '>2' = 1.8
    diffge3_updrs15 <- fixed(3.1); label("Item 15 difficulty b for P(score >= 3) (unitless)") # Appendix I item 15 b_j,k category '>3' = 3.1
    diffge4_updrs15 <- fixed(5.5); label("Item 15 difficulty b for P(score >= 4) (unitless)") # Appendix I item 15 b_j,k category '=4' = 5.5
    # Item 16 (Part II) 'Chewing and swallowing'
    discr_updrs16 <- fixed(0.87); label("Item 16 discrimination a (unitless)") # Appendix I item 16 a_j = 0.87
    diffge1_updrs16 <- fixed(2.1); label("Item 16 difficulty b for P(score >= 1) (unitless)") # Appendix I item 16 b_j,k category '>1' = 2.1
    diffge2_updrs16 <- fixed(5.5); label("Item 16 difficulty b for P(score >= 2) (unitless)") # Appendix I item 16 b_j,k category '>2' = 5.5
    diffge3_updrs16 <- fixed(6.4); label("Item 16 difficulty b for P(score >= 3) (unitless)") # Appendix I item 16 b_j,k category '>3' = 6.4
    diffge4_updrs16 <- fixed(56); label("Item 16 difficulty b for P(score >= 4) (unitless)") # Appendix I item 16 b_j,k category '=4' = 56
    # Item 17 (Part II) 'Eating tasks'
    discr_updrs17 <- fixed(1.1); label("Item 17 discrimination a (unitless)") # Appendix I item 17 a_j = 1.1
    diffge1_updrs17 <- fixed(0.69); label("Item 17 difficulty b for P(score >= 1) (unitless)") # Appendix I item 17 b_j,k category '>1' = 0.69
    diffge2_updrs17 <- fixed(3.2); label("Item 17 difficulty b for P(score >= 2) (unitless)") # Appendix I item 17 b_j,k category '>2' = 3.2
    diffge3_updrs17 <- fixed(7.6); label("Item 17 difficulty b for P(score >= 3) (unitless)") # Appendix I item 17 b_j,k category '>3' = 7.6
    diffge4_updrs17 <- fixed(58); label("Item 17 difficulty b for P(score >= 4) (unitless)") # Appendix I item 17 b_j,k category '=4' = 58
    # Item 18 (Part II) 'Dressing'
    discr_updrs18 <- fixed(1.6); label("Item 18 discrimination a (unitless)") # Appendix I item 18 a_j = 1.6
    diffge1_updrs18 <- fixed(0.26); label("Item 18 difficulty b for P(score >= 1) (unitless)") # Appendix I item 18 b_j,k category '>1' = 0.26
    diffge2_updrs18 <- fixed(2.2); label("Item 18 difficulty b for P(score >= 2) (unitless)") # Appendix I item 18 b_j,k category '>2' = 2.2
    diffge3_updrs18 <- fixed(4.8); label("Item 18 difficulty b for P(score >= 3) (unitless)") # Appendix I item 18 b_j,k category '>3' = 4.8
    diffge4_updrs18 <- fixed(55); label("Item 18 difficulty b for P(score >= 4) (unitless)") # Appendix I item 18 b_j,k category '=4' = 55
    # Item 19 (Part II) 'Hygiene'
    discr_updrs19 <- fixed(0.99); label("Item 19 discrimination a (unitless)") # Appendix I item 19 a_j = 0.99
    diffge1_updrs19 <- fixed(1); label("Item 19 difficulty b for P(score >= 1) (unitless)") # Appendix I item 19 b_j,k category '>1' = 1
    diffge2_updrs19 <- fixed(5.5); label("Item 19 difficulty b for P(score >= 2) (unitless)") # Appendix I item 19 b_j,k category '>2' = 5.5
    diffge3_updrs19 <- fixed(55); label("Item 19 difficulty b for P(score >= 3) (unitless)") # Appendix I item 19 b_j,k category '>3' = 55
    diffge4_updrs19 <- fixed(105); label("Item 19 difficulty b for P(score >= 4) (unitless)") # Appendix I item 19 b_j,k category '=4' = 105
    # Item 20 (Part II) 'Handwriting'
    discr_updrs20 <- fixed(0.54); label("Item 20 discrimination a (unitless)") # Appendix I item 20 a_j = 0.54
    diffge1_updrs20 <- fixed(-1.1); label("Item 20 difficulty b for P(score >= 1) (unitless)") # Appendix I item 20 b_j,k category '>1' = -1.1
    diffge2_updrs20 <- fixed(2.1); label("Item 20 difficulty b for P(score >= 2) (unitless)") # Appendix I item 20 b_j,k category '>2' = 2.1
    diffge3_updrs20 <- fixed(5.1); label("Item 20 difficulty b for P(score >= 3) (unitless)") # Appendix I item 20 b_j,k category '>3' = 5.1
    diffge4_updrs20 <- fixed(8.7); label("Item 20 difficulty b for P(score >= 4) (unitless)") # Appendix I item 20 b_j,k category '=4' = 8.7
    # Item 21 (Part II) 'Doing hobbies and other activities'
    discr_updrs21 <- fixed(1.1); label("Item 21 discrimination a (unitless)") # Appendix I item 21 a_j = 1.1
    diffge1_updrs21 <- fixed(0.42); label("Item 21 difficulty b for P(score >= 1) (unitless)") # Appendix I item 21 b_j,k category '>1' = 0.42
    diffge2_updrs21 <- fixed(2.4); label("Item 21 difficulty b for P(score >= 2) (unitless)") # Appendix I item 21 b_j,k category '>2' = 2.4
    diffge3_updrs21 <- fixed(4.3); label("Item 21 difficulty b for P(score >= 3) (unitless)") # Appendix I item 21 b_j,k category '>3' = 4.3
    diffge4_updrs21 <- fixed(5.8); label("Item 21 difficulty b for P(score >= 4) (unitless)") # Appendix I item 21 b_j,k category '=4' = 5.8
    # Item 22 (Part II) 'Turning in bed'
    discr_updrs22 <- fixed(1.1); label("Item 22 discrimination a (unitless)") # Appendix I item 22 a_j = 1.1
    diffge1_updrs22 <- fixed(0.9); label("Item 22 difficulty b for P(score >= 1) (unitless)") # Appendix I item 22 b_j,k category '>1' = 0.9
    diffge2_updrs22 <- fixed(4); label("Item 22 difficulty b for P(score >= 2) (unitless)") # Appendix I item 22 b_j,k category '>2' = 4
    diffge3_updrs22 <- fixed(6.8); label("Item 22 difficulty b for P(score >= 3) (unitless)") # Appendix I item 22 b_j,k category '>3' = 6.8
    diffge4_updrs22 <- fixed(57); label("Item 22 difficulty b for P(score >= 4) (unitless)") # Appendix I item 22 b_j,k category '=4' = 57
    # Item 23 (Part II) 'Tremor impact on activities'
    discr_updrs23 <- fixed(0.14); label("Item 23 discrimination a (unitless)") # Appendix I item 23 a_j = 0.14
    diffge1_updrs23 <- fixed(-12); label("Item 23 difficulty b for P(score >= 1) (unitless)") # Appendix I item 23 b_j,k category '>1' = -12
    diffge2_updrs23 <- fixed(7.1); label("Item 23 difficulty b for P(score >= 2) (unitless)") # Appendix I item 23 b_j,k category '>2' = 7.1
    diffge3_updrs23 <- fixed(22); label("Item 23 difficulty b for P(score >= 3) (unitless)") # Appendix I item 23 b_j,k category '>3' = 22
    diffge4_updrs23 <- fixed(38); label("Item 23 difficulty b for P(score >= 4) (unitless)") # Appendix I item 23 b_j,k category '=4' = 38
    # Item 24 (Part II) 'Getting in and out of bed'
    discr_updrs24 <- fixed(1.5); label("Item 24 discrimination a (unitless)") # Appendix I item 24 a_j = 1.5
    diffge1_updrs24 <- fixed(0.29); label("Item 24 difficulty b for P(score >= 1) (unitless)") # Appendix I item 24 b_j,k category '>1' = 0.29
    diffge2_updrs24 <- fixed(2.3); label("Item 24 difficulty b for P(score >= 2) (unitless)") # Appendix I item 24 b_j,k category '>2' = 2.3
    diffge3_updrs24 <- fixed(4.1); label("Item 24 difficulty b for P(score >= 3) (unitless)") # Appendix I item 24 b_j,k category '>3' = 4.1
    diffge4_updrs24 <- fixed(54); label("Item 24 difficulty b for P(score >= 4) (unitless)") # Appendix I item 24 b_j,k category '=4' = 54
    # Item 25 (Part II) 'Walking and balance'
    discr_updrs25 <- fixed(1.2); label("Item 25 discrimination a (unitless)") # Appendix I item 25 a_j = 1.2
    diffge1_updrs25 <- fixed(0.42); label("Item 25 difficulty b for P(score >= 1) (unitless)") # Appendix I item 25 b_j,k category '>1' = 0.42
    diffge2_updrs25 <- fixed(3.36); label("Item 25 difficulty b for P(score >= 2) (unitless)") # Appendix I item 25 b_j,k category '>2' = 3.36
    diffge3_updrs25 <- fixed(4.41); label("Item 25 difficulty b for P(score >= 3) (unitless)") # Appendix I item 25 b_j,k category '>3' = 4.41
    diffge4_updrs25 <- fixed(54.41); label("Item 25 difficulty b for P(score >= 4) (unitless)") # Appendix I item 25 b_j,k category '=4' = 54.41
    # Item 26 (Part II) 'Freezing'
    discr_updrs26 <- fixed(1.5); label("Item 26 discrimination a (unitless)") # Appendix I item 26 a_j = 1.5
    diffge1_updrs26 <- fixed(2.4); label("Item 26 difficulty b for P(score >= 1) (unitless)") # Appendix I item 26 b_j,k category '>1' = 2.4
    diffge2_updrs26 <- fixed(3.8); label("Item 26 difficulty b for P(score >= 2) (unitless)") # Appendix I item 26 b_j,k category '>2' = 3.8
    diffge3_updrs26 <- fixed(5.3); label("Item 26 difficulty b for P(score >= 3) (unitless)") # Appendix I item 26 b_j,k category '>3' = 5.3
    diffge4_updrs26 <- fixed(55); label("Item 26 difficulty b for P(score >= 4) (unitless)") # Appendix I item 26 b_j,k category '=4' = 55
    # Item 27 (Part III) 'Speech'
    discr_updrs27 <- fixed(0.86); label("Item 27 discrimination a (unitless)") # Appendix I item 27 a_j = 0.86
    diffge1_updrs27 <- fixed(-0.0034); label("Item 27 difficulty b for P(score >= 1) (unitless)") # Appendix I item 27 b_j,k category '>1' = -0.0034
    diffge2_updrs27 <- fixed(3.5); label("Item 27 difficulty b for P(score >= 2) (unitless)") # Appendix I item 27 b_j,k category '>2' = 3.5
    diffge3_updrs27 <- fixed(7.4); label("Item 27 difficulty b for P(score >= 3) (unitless)") # Appendix I item 27 b_j,k category '>3' = 7.4
    diffge4_updrs27 <- fixed(57); label("Item 27 difficulty b for P(score >= 4) (unitless)") # Appendix I item 27 b_j,k category '=4' = 57
    # Item 28 (Part III) 'Facial expression'
    discr_updrs28 <- fixed(1.2); label("Item 28 discrimination a (unitless)") # Appendix I item 28 a_j = 1.2
    diffge1_updrs28 <- fixed(-1.8); label("Item 28 difficulty b for P(score >= 1) (unitless)") # Appendix I item 28 b_j,k category '>1' = -1.8
    diffge2_updrs28 <- fixed(0.91); label("Item 28 difficulty b for P(score >= 2) (unitless)") # Appendix I item 28 b_j,k category '>2' = 0.91
    diffge3_updrs28 <- fixed(3.3); label("Item 28 difficulty b for P(score >= 3) (unitless)") # Appendix I item 28 b_j,k category '>3' = 3.3
    diffge4_updrs28 <- fixed(5.6); label("Item 28 difficulty b for P(score >= 4) (unitless)") # Appendix I item 28 b_j,k category '=4' = 5.6
    # Item 29 (Part III) 'Rigidity - Neck'
    discr_updrs29 <- fixed(1.1); label("Item 29 discrimination a (unitless)") # Appendix I item 29 a_j = 1.1
    diffge1_updrs29 <- fixed(-0.031); label("Item 29 difficulty b for P(score >= 1) (unitless)") # Appendix I item 29 b_j,k category '>1' = -0.031
    diffge2_updrs29 <- fixed(1.5); label("Item 29 difficulty b for P(score >= 2) (unitless)") # Appendix I item 29 b_j,k category '>2' = 1.5
    diffge3_updrs29 <- fixed(4.3); label("Item 29 difficulty b for P(score >= 3) (unitless)") # Appendix I item 29 b_j,k category '>3' = 4.3
    diffge4_updrs29 <- fixed(7.4); label("Item 29 difficulty b for P(score >= 4) (unitless)") # Appendix I item 29 b_j,k category '=4' = 7.4
    # Item 30 (Part III) 'Rigidity - right upper extremity'
    discr_updrs30 <- fixed(0.45); label("Item 30 discrimination a (unitless)") # Appendix I item 30 a_j = 0.45
    diffge1_updrs30 <- fixed(-2.4); label("Item 30 difficulty b for P(score >= 1) (unitless)") # Appendix I item 30 b_j,k category '>1' = -2.4
    diffge2_updrs30 <- fixed(1); label("Item 30 difficulty b for P(score >= 2) (unitless)") # Appendix I item 30 b_j,k category '>2' = 1
    diffge3_updrs30 <- fixed(7.5); label("Item 30 difficulty b for P(score >= 3) (unitless)") # Appendix I item 30 b_j,k category '>3' = 7.5
    diffge4_updrs30 <- fixed(16); label("Item 30 difficulty b for P(score >= 4) (unitless)") # Appendix I item 30 b_j,k category '=4' = 16
    # Item 31 (Part III) 'Rigidity - left upper extremity'
    discr_updrs31 <- fixed(1.2); label("Item 31 discrimination a (unitless)") # Appendix I item 31 a_j = 1.2
    diffge1_updrs31 <- fixed(-0.38); label("Item 31 difficulty b for P(score >= 1) (unitless)") # Appendix I item 31 b_j,k category '>1' = -0.38
    diffge2_updrs31 <- fixed(1); label("Item 31 difficulty b for P(score >= 2) (unitless)") # Appendix I item 31 b_j,k category '>2' = 1
    diffge3_updrs31 <- fixed(3.4); label("Item 31 difficulty b for P(score >= 3) (unitless)") # Appendix I item 31 b_j,k category '>3' = 3.4
    diffge4_updrs31 <- fixed(53); label("Item 31 difficulty b for P(score >= 4) (unitless)") # Appendix I item 31 b_j,k category '=4' = 53
    # Item 32 (Part III) 'Rigidity - right lower extremity'
    discr_updrs32 <- fixed(0.67); label("Item 32 discrimination a (unitless)") # Appendix I item 32 a_j = 0.67
    diffge1_updrs32 <- fixed(0.21); label("Item 32 difficulty b for P(score >= 1) (unitless)") # Appendix I item 32 b_j,k category '>1' = 0.21
    diffge2_updrs32 <- fixed(2.3); label("Item 32 difficulty b for P(score >= 2) (unitless)") # Appendix I item 32 b_j,k category '>2' = 2.3
    diffge3_updrs32 <- fixed(6.1); label("Item 32 difficulty b for P(score >= 3) (unitless)") # Appendix I item 32 b_j,k category '>3' = 6.1
    diffge4_updrs32 <- fixed(12); label("Item 32 difficulty b for P(score >= 4) (unitless)") # Appendix I item 32 b_j,k category '=4' = 12
    # Item 33 (Part III) 'Rigidity - left lower extremity'
    discr_updrs33 <- fixed(1.2); label("Item 33 discrimination a (unitless)") # Appendix I item 33 a_j = 1.2
    diffge1_updrs33 <- fixed(0.52); label("Item 33 difficulty b for P(score >= 1) (unitless)") # Appendix I item 33 b_j,k category '>1' = 0.52
    diffge2_updrs33 <- fixed(1.7); label("Item 33 difficulty b for P(score >= 2) (unitless)") # Appendix I item 33 b_j,k category '>2' = 1.7
    diffge3_updrs33 <- fixed(3.8); label("Item 33 difficulty b for P(score >= 3) (unitless)") # Appendix I item 33 b_j,k category '>3' = 3.8
    diffge4_updrs33 <- fixed(54); label("Item 33 difficulty b for P(score >= 4) (unitless)") # Appendix I item 33 b_j,k category '=4' = 54
    # Item 34 (Part III) 'Finger tapping - right hand'
    discr_updrs34 <- fixed(0.44); label("Item 34 discrimination a (unitless)") # Appendix I item 34 a_j = 0.44
    diffge1_updrs34 <- fixed(-2.3); label("Item 34 difficulty b for P(score >= 1) (unitless)") # Appendix I item 34 b_j,k category '>1' = -2.3
    diffge2_updrs34 <- fixed(1.6); label("Item 34 difficulty b for P(score >= 2) (unitless)") # Appendix I item 34 b_j,k category '>2' = 1.6
    diffge3_updrs34 <- fixed(5.6); label("Item 34 difficulty b for P(score >= 3) (unitless)") # Appendix I item 34 b_j,k category '>3' = 5.6
    diffge4_updrs34 <- fixed(12); label("Item 34 difficulty b for P(score >= 4) (unitless)") # Appendix I item 34 b_j,k category '=4' = 12
    # Item 35 (Part III) 'Finger tapping - left hand'
    discr_updrs35 <- fixed(1.4); label("Item 35 discrimination a (unitless)") # Appendix I item 35 a_j = 1.4
    diffge1_updrs35 <- fixed(-0.57); label("Item 35 difficulty b for P(score >= 1) (unitless)") # Appendix I item 35 b_j,k category '>1' = -0.57
    diffge2_updrs35 <- fixed(0.79); label("Item 35 difficulty b for P(score >= 2) (unitless)") # Appendix I item 35 b_j,k category '>2' = 0.79
    diffge3_updrs35 <- fixed(2.3); label("Item 35 difficulty b for P(score >= 3) (unitless)") # Appendix I item 35 b_j,k category '>3' = 2.3
    diffge4_updrs35 <- fixed(4.5); label("Item 35 difficulty b for P(score >= 4) (unitless)") # Appendix I item 35 b_j,k category '=4' = 4.5
    # Item 36 (Part III) 'Hand movements - right hand'
    discr_updrs36 <- fixed(0.44); label("Item 36 discrimination a (unitless)") # Appendix I item 36 a_j = 0.44
    diffge1_updrs36 <- fixed(-1.2); label("Item 36 difficulty b for P(score >= 1) (unitless)") # Appendix I item 36 b_j,k category '>1' = -1.2
    diffge2_updrs36 <- fixed(2.8); label("Item 36 difficulty b for P(score >= 2) (unitless)") # Appendix I item 36 b_j,k category '>2' = 2.8
    diffge3_updrs36 <- fixed(6.9); label("Item 36 difficulty b for P(score >= 3) (unitless)") # Appendix I item 36 b_j,k category '>3' = 6.9
    diffge4_updrs36 <- fixed(15); label("Item 36 difficulty b for P(score >= 4) (unitless)") # Appendix I item 36 b_j,k category '=4' = 15
    # Item 37 (Part III) 'Hand movements - left hand'
    discr_updrs37 <- fixed(1.5); label("Item 37 discrimination a (unitless)") # Appendix I item 37 a_j = 1.5
    diffge1_updrs37 <- fixed(-0.27); label("Item 37 difficulty b for P(score >= 1) (unitless)") # Appendix I item 37 b_j,k category '>1' = -0.27
    diffge2_updrs37 <- fixed(1); label("Item 37 difficulty b for P(score >= 2) (unitless)") # Appendix I item 37 b_j,k category '>2' = 1
    diffge3_updrs37 <- fixed(2.6); label("Item 37 difficulty b for P(score >= 3) (unitless)") # Appendix I item 37 b_j,k category '>3' = 2.6
    diffge4_updrs37 <- fixed(5.1); label("Item 37 difficulty b for P(score >= 4) (unitless)") # Appendix I item 37 b_j,k category '=4' = 5.1
    # Item 38 (Part III) 'Pronation-supination movements - right hand'
    discr_updrs38 <- fixed(0.28); label("Item 38 discrimination a (unitless)") # Appendix I item 38 a_j = 0.28
    diffge1_updrs38 <- fixed(-1.9); label("Item 38 difficulty b for P(score >= 1) (unitless)") # Appendix I item 38 b_j,k category '>1' = -1.9
    diffge2_updrs38 <- fixed(4.3); label("Item 38 difficulty b for P(score >= 2) (unitless)") # Appendix I item 38 b_j,k category '>2' = 4.3
    diffge3_updrs38 <- fixed(12); label("Item 38 difficulty b for P(score >= 3) (unitless)") # Appendix I item 38 b_j,k category '>3' = 12
    diffge4_updrs38 <- fixed(21); label("Item 38 difficulty b for P(score >= 4) (unitless)") # Appendix I item 38 b_j,k category '=4' = 21
    # Item 39 (Part III) 'Pronation-supination movements - left hand'
    discr_updrs39 <- fixed(1.3); label("Item 39 discrimination a (unitless)") # Appendix I item 39 a_j = 1.3
    diffge1_updrs39 <- fixed(-0.15); label("Item 39 difficulty b for P(score >= 1) (unitless)") # Appendix I item 39 b_j,k category '>1' = -0.15
    diffge2_updrs39 <- fixed(1.2); label("Item 39 difficulty b for P(score >= 2) (unitless)") # Appendix I item 39 b_j,k category '>2' = 1.2
    diffge3_updrs39 <- fixed(2.7); label("Item 39 difficulty b for P(score >= 3) (unitless)") # Appendix I item 39 b_j,k category '>3' = 2.7
    diffge4_updrs39 <- fixed(5); label("Item 39 difficulty b for P(score >= 4) (unitless)") # Appendix I item 39 b_j,k category '=4' = 5
    # Item 40 (Part III) 'Toe tapping - right foot'
    discr_updrs40 <- fixed(0.46); label("Item 40 discrimination a (unitless)") # Appendix I item 40 a_j = 0.46
    diffge1_updrs40 <- fixed(-1.2); label("Item 40 difficulty b for P(score >= 1) (unitless)") # Appendix I item 40 b_j,k category '>1' = -1.2
    diffge2_updrs40 <- fixed(2.9); label("Item 40 difficulty b for P(score >= 2) (unitless)") # Appendix I item 40 b_j,k category '>2' = 2.9
    diffge3_updrs40 <- fixed(7.5); label("Item 40 difficulty b for P(score >= 3) (unitless)") # Appendix I item 40 b_j,k category '>3' = 7.5
    diffge4_updrs40 <- fixed(13); label("Item 40 difficulty b for P(score >= 4) (unitless)") # Appendix I item 40 b_j,k category '=4' = 13
    # Item 41 (Part III) 'Toe tapping - left foot'
    discr_updrs41 <- fixed(1.2); label("Item 41 discrimination a (unitless)") # Appendix I item 41 a_j = 1.2
    diffge1_updrs41 <- fixed(-0.46); label("Item 41 difficulty b for P(score >= 1) (unitless)") # Appendix I item 41 b_j,k category '>1' = -0.46
    diffge2_updrs41 <- fixed(1.1); label("Item 41 difficulty b for P(score >= 2) (unitless)") # Appendix I item 41 b_j,k category '>2' = 1.1
    diffge3_updrs41 <- fixed(2.8); label("Item 41 difficulty b for P(score >= 3) (unitless)") # Appendix I item 41 b_j,k category '>3' = 2.8
    diffge4_updrs41 <- fixed(6.2); label("Item 41 difficulty b for P(score >= 4) (unitless)") # Appendix I item 41 b_j,k category '=4' = 6.2
    # Item 42 (Part III) 'Leg agility - right leg'
    discr_updrs42 <- fixed(0.59); label("Item 42 discrimination a (unitless)") # Appendix I item 42 a_j = 0.59
    diffge1_updrs42 <- fixed(0.55); label("Item 42 difficulty b for P(score >= 1) (unitless)") # Appendix I item 42 b_j,k category '>1' = 0.55
    diffge2_updrs42 <- fixed(4.1); label("Item 42 difficulty b for P(score >= 2) (unitless)") # Appendix I item 42 b_j,k category '>2' = 4.1
    diffge3_updrs42 <- fixed(8); label("Item 42 difficulty b for P(score >= 3) (unitless)") # Appendix I item 42 b_j,k category '>3' = 8
    diffge4_updrs42 <- fixed(58); label("Item 42 difficulty b for P(score >= 4) (unitless)") # Appendix I item 42 b_j,k category '=4' = 58
    # Item 43 (Part III) 'Leg agility - left leg'
    discr_updrs43 <- fixed(1.2); label("Item 43 discrimination a (unitless)") # Appendix I item 43 a_j = 1.2
    diffge1_updrs43 <- fixed(0.34); label("Item 43 difficulty b for P(score >= 1) (unitless)") # Appendix I item 43 b_j,k category '>1' = 0.34
    diffge2_updrs43 <- fixed(1.9); label("Item 43 difficulty b for P(score >= 2) (unitless)") # Appendix I item 43 b_j,k category '>2' = 1.9
    diffge3_updrs43 <- fixed(3.8); label("Item 43 difficulty b for P(score >= 3) (unitless)") # Appendix I item 43 b_j,k category '>3' = 3.8
    diffge4_updrs43 <- fixed(7.2); label("Item 43 difficulty b for P(score >= 4) (unitless)") # Appendix I item 43 b_j,k category '=4' = 7.2
    # Item 44 (Part III) 'Arising from chair'
    discr_updrs44 <- fixed(1.2); label("Item 44 discrimination a (unitless)") # Appendix I item 44 a_j = 1.2
    diffge1_updrs44 <- fixed(1.8); label("Item 44 difficulty b for P(score >= 1) (unitless)") # Appendix I item 44 b_j,k category '>1' = 1.8
    diffge2_updrs44 <- fixed(3.7); label("Item 44 difficulty b for P(score >= 2) (unitless)") # Appendix I item 44 b_j,k category '>2' = 3.7
    diffge3_updrs44 <- fixed(5); label("Item 44 difficulty b for P(score >= 3) (unitless)") # Appendix I item 44 b_j,k category '>3' = 5
    diffge4_updrs44 <- fixed(55); label("Item 44 difficulty b for P(score >= 4) (unitless)") # Appendix I item 44 b_j,k category '=4' = 55
    # Item 45 (Part III) 'Gait'
    discr_updrs45 <- fixed(0.89); label("Item 45 discrimination a (unitless)") # Appendix I item 45 a_j = 0.89
    diffge1_updrs45 <- fixed(-0.55); label("Item 45 difficulty b for P(score >= 1) (unitless)") # Appendix I item 45 b_j,k category '>1' = -0.55
    diffge2_updrs45 <- fixed(3.5); label("Item 45 difficulty b for P(score >= 2) (unitless)") # Appendix I item 45 b_j,k category '>2' = 3.5
    diffge3_updrs45 <- fixed(6.1); label("Item 45 difficulty b for P(score >= 3) (unitless)") # Appendix I item 45 b_j,k category '>3' = 6.1
    diffge4_updrs45 <- fixed(56); label("Item 45 difficulty b for P(score >= 4) (unitless)") # Appendix I item 45 b_j,k category '=4' = 56
    # Item 46 (Part III) 'Freezing of gait'
    discr_updrs46 <- fixed(1.7); label("Item 46 discrimination a (unitless)") # Appendix I item 46 a_j = 1.7
    diffge1_updrs46 <- fixed(3.5); label("Item 46 difficulty b for P(score >= 1) (unitless)") # Appendix I item 46 b_j,k category '>1' = 3.5
    diffge2_updrs46 <- fixed(5); label("Item 46 difficulty b for P(score >= 2) (unitless)") # Appendix I item 46 b_j,k category '>2' = 5
    diffge3_updrs46 <- fixed(5.9); label("Item 46 difficulty b for P(score >= 3) (unitless)") # Appendix I item 46 b_j,k category '>3' = 5.9
    diffge4_updrs46 <- fixed(56); label("Item 46 difficulty b for P(score >= 4) (unitless)") # Appendix I item 46 b_j,k category '=4' = 56
    # Item 47 (Part III) 'Postural stability'
    discr_updrs47 <- fixed(0.86); label("Item 47 discrimination a (unitless)") # Appendix I item 47 a_j = 0.86
    diffge1_updrs47 <- fixed(3); label("Item 47 difficulty b for P(score >= 1) (unitless)") # Appendix I item 47 b_j,k category '>1' = 3
    diffge2_updrs47 <- fixed(4.5); label("Item 47 difficulty b for P(score >= 2) (unitless)") # Appendix I item 47 b_j,k category '>2' = 4.5
    diffge3_updrs47 <- fixed(5.4); label("Item 47 difficulty b for P(score >= 3) (unitless)") # Appendix I item 47 b_j,k category '>3' = 5.4
    diffge4_updrs47 <- fixed(55); label("Item 47 difficulty b for P(score >= 4) (unitless)") # Appendix I item 47 b_j,k category '=4' = 55
    # Item 48 (Part III) 'Posture'
    discr_updrs48 <- fixed(0.94); label("Item 48 discrimination a (unitless)") # Appendix I item 48 a_j = 0.94
    diffge1_updrs48 <- fixed(-0.38); label("Item 48 difficulty b for P(score >= 1) (unitless)") # Appendix I item 48 b_j,k category '>1' = -0.38
    diffge2_updrs48 <- fixed(2.4); label("Item 48 difficulty b for P(score >= 2) (unitless)") # Appendix I item 48 b_j,k category '>2' = 2.4
    diffge3_updrs48 <- fixed(5.1); label("Item 48 difficulty b for P(score >= 3) (unitless)") # Appendix I item 48 b_j,k category '>3' = 5.1
    diffge4_updrs48 <- fixed(8.3); label("Item 48 difficulty b for P(score >= 4) (unitless)") # Appendix I item 48 b_j,k category '=4' = 8.3
    # Item 49 (Part III) 'Global spontaneity of movement (body bradykinesia)'
    discr_updrs49 <- fixed(1.4); label("Item 49 discrimination a (unitless)") # Appendix I item 49 a_j = 1.4
    diffge1_updrs49 <- fixed(-1.6); label("Item 49 difficulty b for P(score >= 1) (unitless)") # Appendix I item 49 b_j,k category '>1' = -1.6
    diffge2_updrs49 <- fixed(0.41); label("Item 49 difficulty b for P(score >= 2) (unitless)") # Appendix I item 49 b_j,k category '>2' = 0.41
    diffge3_updrs49 <- fixed(2.4); label("Item 49 difficulty b for P(score >= 3) (unitless)") # Appendix I item 49 b_j,k category '>3' = 2.4
    diffge4_updrs49 <- fixed(6.4); label("Item 49 difficulty b for P(score >= 4) (unitless)") # Appendix I item 49 b_j,k category '=4' = 6.4
    # Item 50 (Part III) 'Postural tremor - right hand'
    discr_updrs50 <- fixed(0.053); label("Item 50 discrimination a (unitless)") # Appendix I item 50 a_j = 0.053
    diffge1_updrs50 <- fixed(12); label("Item 50 difficulty b for P(score >= 1) (unitless)") # Appendix I item 50 b_j,k category '>1' = 12
    diffge2_updrs50 <- fixed(49); label("Item 50 difficulty b for P(score >= 2) (unitless)") # Appendix I item 50 b_j,k category '>2' = 49
    diffge3_updrs50 <- fixed(82); label("Item 50 difficulty b for P(score >= 3) (unitless)") # Appendix I item 50 b_j,k category '>3' = 82
    diffge4_updrs50 <- fixed(132); label("Item 50 difficulty b for P(score >= 4) (unitless)") # Appendix I item 50 b_j,k category '=4' = 132
    # Item 51 (Part III) 'Postural tremor - left hand'
    discr_updrs51 <- fixed(0.42); label("Item 51 discrimination a (unitless)") # Appendix I item 51 a_j = 0.42
    diffge1_updrs51 <- fixed(2); label("Item 51 difficulty b for P(score >= 1) (unitless)") # Appendix I item 51 b_j,k category '>1' = 2
    diffge2_updrs51 <- fixed(7.1); label("Item 51 difficulty b for P(score >= 2) (unitless)") # Appendix I item 51 b_j,k category '>2' = 7.1
    diffge3_updrs51 <- fixed(12); label("Item 51 difficulty b for P(score >= 3) (unitless)") # Appendix I item 51 b_j,k category '>3' = 12
    diffge4_updrs51 <- fixed(62); label("Item 51 difficulty b for P(score >= 4) (unitless)") # Appendix I item 51 b_j,k category '=4' = 62
    # Item 52 (Part III) 'Kinetic tremor - right hand'
    discr_updrs52 <- fixed(0.21); label("Item 52 discrimination a (unitless)") # Appendix I item 52 a_j = 0.21
    diffge1_updrs52 <- fixed(3.4); label("Item 52 difficulty b for P(score >= 1) (unitless)") # Appendix I item 52 b_j,k category '>1' = 3.4
    diffge2_updrs52 <- fixed(15); label("Item 52 difficulty b for P(score >= 2) (unitless)") # Appendix I item 52 b_j,k category '>2' = 15
    diffge3_updrs52 <- fixed(29); label("Item 52 difficulty b for P(score >= 3) (unitless)") # Appendix I item 52 b_j,k category '>3' = 29
    diffge4_updrs52 <- fixed(79); label("Item 52 difficulty b for P(score >= 4) (unitless)") # Appendix I item 52 b_j,k category '=4' = 79
    # Item 53 (Part III) 'Kinetic tremor - left hand'
    discr_updrs53 <- fixed(0.62); label("Item 53 discrimination a (unitless)") # Appendix I item 53 a_j = 0.62
    diffge1_updrs53 <- fixed(1.1); label("Item 53 difficulty b for P(score >= 1) (unitless)") # Appendix I item 53 b_j,k category '>1' = 1.1
    diffge2_updrs53 <- fixed(4.7); label("Item 53 difficulty b for P(score >= 2) (unitless)") # Appendix I item 53 b_j,k category '>2' = 4.7
    diffge3_updrs53 <- fixed(10); label("Item 53 difficulty b for P(score >= 3) (unitless)") # Appendix I item 53 b_j,k category '>3' = 10
    diffge4_updrs53 <- fixed(13); label("Item 53 difficulty b for P(score >= 4) (unitless)") # Appendix I item 53 b_j,k category '=4' = 13
    # Item 54 (Part III) 'Rest tremor amplitude - right upper extremity'
    discr_updrs54 <- fixed(0.069); label("Item 54 discrimination a (unitless)") # Appendix I item 54 a_j = 0.069
    diffge1_updrs54 <- fixed(5.1); label("Item 54 difficulty b for P(score >= 1) (unitless)") # Appendix I item 54 b_j,k category '>1' = 5.1
    diffge2_updrs54 <- fixed(14); label("Item 54 difficulty b for P(score >= 2) (unitless)") # Appendix I item 54 b_j,k category '>2' = 14
    diffge3_updrs54 <- fixed(35); label("Item 54 difficulty b for P(score >= 3) (unitless)") # Appendix I item 54 b_j,k category '>3' = 35
    diffge4_updrs54 <- fixed(85); label("Item 54 difficulty b for P(score >= 4) (unitless)") # Appendix I item 54 b_j,k category '=4' = 85
    # Item 55 (Part III) 'Rest tremor amplitude - left upper extremity'
    discr_updrs55 <- fixed(0.35); label("Item 55 discrimination a (unitless)") # Appendix I item 55 a_j = 0.35
    diffge1_updrs55 <- fixed(2); label("Item 55 difficulty b for P(score >= 1) (unitless)") # Appendix I item 55 b_j,k category '>1' = 2
    diffge2_updrs55 <- fixed(4.6); label("Item 55 difficulty b for P(score >= 2) (unitless)") # Appendix I item 55 b_j,k category '>2' = 4.6
    diffge3_updrs55 <- fixed(10); label("Item 55 difficulty b for P(score >= 3) (unitless)") # Appendix I item 55 b_j,k category '>3' = 10
    diffge4_updrs55 <- fixed(60); label("Item 55 difficulty b for P(score >= 4) (unitless)") # Appendix I item 55 b_j,k category '=4' = 60
    # Item 56 (Part III) 'Rest tremor amplitude - right lower extremity'
    discr_updrs56 <- fixed(0.054); label("Item 56 discrimination a (unitless)") # Appendix I item 56 a_j = 0.054
    diffge1_updrs56 <- fixed(36); label("Item 56 difficulty b for P(score >= 1) (unitless)") # Appendix I item 56 b_j,k category '>1' = 36
    diffge2_updrs56 <- fixed(64); label("Item 56 difficulty b for P(score >= 2) (unitless)") # Appendix I item 56 b_j,k category '>2' = 64
    diffge3_updrs56 <- fixed(100); label("Item 56 difficulty b for P(score >= 3) (unitless)") # Appendix I item 56 b_j,k category '>3' = 100
    diffge4_updrs56 <- fixed(150); label("Item 56 difficulty b for P(score >= 4) (unitless)") # Appendix I item 56 b_j,k category '=4' = 150
    # Item 57 (Part III) 'Rest tremor amplitude - left lower extremity'
    discr_updrs57 <- fixed(0.15); label("Item 57 discrimination a (unitless)") # Appendix I item 57 a_j = 0.15
    diffge1_updrs57 <- fixed(14); label("Item 57 difficulty b for P(score >= 1) (unitless)") # Appendix I item 57 b_j,k category '>1' = 14
    diffge2_updrs57 <- fixed(23); label("Item 57 difficulty b for P(score >= 2) (unitless)") # Appendix I item 57 b_j,k category '>2' = 23
    diffge3_updrs57 <- fixed(42); label("Item 57 difficulty b for P(score >= 3) (unitless)") # Appendix I item 57 b_j,k category '>3' = 42
    diffge4_updrs57 <- fixed(92); label("Item 57 difficulty b for P(score >= 4) (unitless)") # Appendix I item 57 b_j,k category '=4' = 92
    # Item 58 (Part III) 'Rest tremor amplitude - lip/jaw'
    discr_updrs58 <- fixed(0.4); label("Item 58 discrimination a (unitless)") # Appendix I item 58 a_j = 0.4
    diffge1_updrs58 <- fixed(6.7); label("Item 58 difficulty b for P(score >= 1) (unitless)") # Appendix I item 58 b_j,k category '>1' = 6.7
    diffge2_updrs58 <- fixed(11); label("Item 58 difficulty b for P(score >= 2) (unitless)") # Appendix I item 58 b_j,k category '>2' = 11
    diffge3_updrs58 <- fixed(17); label("Item 58 difficulty b for P(score >= 3) (unitless)") # Appendix I item 58 b_j,k category '>3' = 17
    diffge4_updrs58 <- fixed(67); label("Item 58 difficulty b for P(score >= 4) (unitless)") # Appendix I item 58 b_j,k category '=4' = 67
    # Item 59 (Part III) 'Constancy of rest tremor'
    discr_updrs59 <- fixed(0.028); label("Item 59 discrimination a (unitless)") # Appendix I item 59 a_j = 0.028
    diffge1_updrs59 <- fixed(-30); label("Item 59 difficulty b for P(score >= 1) (unitless)") # Appendix I item 59 b_j,k category '>1' = -30
    diffge2_updrs59 <- fixed(8.1); label("Item 59 difficulty b for P(score >= 2) (unitless)") # Appendix I item 59 b_j,k category '>2' = 8.1
    diffge3_updrs59 <- fixed(37); label("Item 59 difficulty b for P(score >= 3) (unitless)") # Appendix I item 59 b_j,k category '>3' = 37
    diffge4_updrs59 <- fixed(87); label("Item 59 difficulty b for P(score >= 4) (unitless)") # Appendix I item 59 b_j,k category '=4' = 87
    # Item 60 (Part III) 'Were dyskinesias present'
    discr_updrs60 <- fixed(0.24); label("Item 60 discrimination a (unitless)") # Appendix I item 60 a_j = 0.24
    diffge1_updrs60 <- fixed(22); label("Item 60 difficulty b for P(score >= 1) (unitless)") # Appendix I item 60 b_j,k category '>1' = 22
    # Item 61 (Part III) 'Did these movements interfere with ratings'
    discr_updrs61 <- fixed(0.031); label("Item 61 discrimination a (unitless)") # Appendix I item 61 a_j = 0.031
    diffge1_updrs61 <- fixed(50); label("Item 61 difficulty b for P(score >= 1) (unitless)") # Appendix I item 61 b_j,k category '>1' = 50
    # Item 62 (Part III) 'Hoehn and Yahr stage'
    discr_updrs62 <- fixed(1.57); label("Item 62 discrimination a (unitless)") # Appendix I item 62 a_j = 1.57
    diffge1_updrs62 <- fixed(-4.2); label("Item 62 difficulty b for P(score >= 1) (unitless)") # Appendix I item 62 b_j,k category '>1' = -4.2
    diffge2_updrs62 <- fixed(-0.48); label("Item 62 difficulty b for P(score >= 2) (unitless)") # Appendix I item 62 b_j,k category '>2' = -0.48
    diffge3_updrs62 <- fixed(3.2); label("Item 62 difficulty b for P(score >= 3) (unitless)") # Appendix I item 62 b_j,k category '>3' = 3.2
    diffge4_updrs62 <- fixed(4.8); label("Item 62 difficulty b for P(score >= 4) (unitless)") # Appendix I item 62 b_j,k category '>4' = 4.8
    diffge5_updrs62 <- fixed(55); label("Item 62 difficulty b for P(score >= 5) (unitless)") # Appendix I item 62 b_j,k category '=5' = 55
    # Item 63 (Part IV) 'Dyskinesias: time spent with dyskinesias'
    discr_updrs63 <- fixed(0.64); label("Item 63 discrimination a (unitless)") # Appendix I item 63 a_j = 0.64
    diffge1_updrs63 <- fixed(6.4); label("Item 63 difficulty b for P(score >= 1) (unitless)") # Appendix I item 63 b_j,k category '>1' = 6.4
    diffge2_updrs63 <- fixed(8.8); label("Item 63 difficulty b for P(score >= 2) (unitless)") # Appendix I item 63 b_j,k category '>2' = 8.8
    diffge3_updrs63 <- fixed(10); label("Item 63 difficulty b for P(score >= 3) (unitless)") # Appendix I item 63 b_j,k category '>3' = 10
    diffge4_updrs63 <- fixed(12); label("Item 63 difficulty b for P(score >= 4) (unitless)") # Appendix I item 63 b_j,k category '=4' = 12
    # Item 64 (Part IV) 'Dyskinesias: functional impact of dyskinesias'
    discr_updrs64 <- fixed(0.67); label("Item 64 discrimination a (unitless)") # Appendix I item 64 a_j = 0.67
    diffge1_updrs64 <- fixed(8); label("Item 64 difficulty b for P(score >= 1) (unitless)") # Appendix I item 64 b_j,k category '>1' = 8
    diffge2_updrs64 <- fixed(58); label("Item 64 difficulty b for P(score >= 2) (unitless)") # Appendix I item 64 b_j,k category '>2' = 58
    diffge3_updrs64 <- fixed(108); label("Item 64 difficulty b for P(score >= 3) (unitless)") # Appendix I item 64 b_j,k category '>3' = 108
    diffge4_updrs64 <- fixed(158); label("Item 64 difficulty b for P(score >= 4) (unitless)") # Appendix I item 64 b_j,k category '=4' = 158
    # Item 65 (Part IV) 'Motor fluctuations: time spent in the off state'
    discr_updrs65 <- fixed(0.78); label("Item 65 discrimination a (unitless)") # Appendix I item 65 a_j = 0.78
    diffge1_updrs65 <- fixed(3.4); label("Item 65 difficulty b for P(score >= 1) (unitless)") # Appendix I item 65 b_j,k category '>1' = 3.4
    diffge2_updrs65 <- fixed(5.3); label("Item 65 difficulty b for P(score >= 2) (unitless)") # Appendix I item 65 b_j,k category '>2' = 5.3
    diffge3_updrs65 <- fixed(6.2); label("Item 65 difficulty b for P(score >= 3) (unitless)") # Appendix I item 65 b_j,k category '>3' = 6.2
    diffge4_updrs65 <- fixed(6.9); label("Item 65 difficulty b for P(score >= 4) (unitless)") # Appendix I item 65 b_j,k category '=4' = 6.9
    # Item 66 (Part IV) 'Motor fluctuations: functional impact of fluctuations'
    discr_updrs66 <- fixed(0.9); label("Item 66 discrimination a (unitless)") # Appendix I item 66 a_j = 0.9
    diffge1_updrs66 <- fixed(3.8); label("Item 66 difficulty b for P(score >= 1) (unitless)") # Appendix I item 66 b_j,k category '>1' = 3.8
    diffge2_updrs66 <- fixed(5.5); label("Item 66 difficulty b for P(score >= 2) (unitless)") # Appendix I item 66 b_j,k category '>2' = 5.5
    diffge3_updrs66 <- fixed(6.6); label("Item 66 difficulty b for P(score >= 3) (unitless)") # Appendix I item 66 b_j,k category '>3' = 6.6
    diffge4_updrs66 <- fixed(57); label("Item 66 difficulty b for P(score >= 4) (unitless)") # Appendix I item 66 b_j,k category '=4' = 57
    # Item 67 (Part IV) 'Motor fluctuations: complexity of motor fluctuations'
    discr_updrs67 <- fixed(0.79); label("Item 67 discrimination a (unitless)") # Appendix I item 67 a_j = 0.79
    diffge1_updrs67 <- fixed(3.8); label("Item 67 difficulty b for P(score >= 1) (unitless)") # Appendix I item 67 b_j,k category '>1' = 3.8
    diffge2_updrs67 <- fixed(6); label("Item 67 difficulty b for P(score >= 2) (unitless)") # Appendix I item 67 b_j,k category '>2' = 6
    diffge3_updrs67 <- fixed(6.6); label("Item 67 difficulty b for P(score >= 3) (unitless)") # Appendix I item 67 b_j,k category '>3' = 6.6
    diffge4_updrs67 <- fixed(8.3); label("Item 67 difficulty b for P(score >= 4) (unitless)") # Appendix I item 67 b_j,k category '=4' = 8.3
    # Item 68 (Part IV) 'Dyskinesias: painful off state dystonia'
    discr_updrs68 <- fixed(0.48); label("Item 68 discrimination a (unitless)") # Appendix I item 68 a_j = 0.48
    diffge1_updrs68 <- fixed(6.2); label("Item 68 difficulty b for P(score >= 1) (unitless)") # Appendix I item 68 b_j,k category '>1' = 6.2
    diffge2_updrs68 <- fixed(10); label("Item 68 difficulty b for P(score >= 2) (unitless)") # Appendix I item 68 b_j,k category '>2' = 10
    diffge3_updrs68 <- fixed(12); label("Item 68 difficulty b for P(score >= 3) (unitless)") # Appendix I item 68 b_j,k category '>3' = 12
    diffge4_updrs68 <- fixed(14); label("Item 68 difficulty b for P(score >= 4) (unitless)") # Appendix I item 68 b_j,k category '=4' = 14
  })
  model({
    disab_base <- disab0 + etadisab0
    slope_i <- slope_disab + etaslope_disab
    disab <- disab_base + slope_i * time

    a_item <-
      discr_updrs1 * (ITEM_MDSUPDRS == 1) +
      discr_updrs2 * (ITEM_MDSUPDRS == 2) +
      discr_updrs3 * (ITEM_MDSUPDRS == 3) +
      discr_updrs4 * (ITEM_MDSUPDRS == 4) +
      discr_updrs5 * (ITEM_MDSUPDRS == 5) +
      discr_updrs6 * (ITEM_MDSUPDRS == 6) +
      discr_updrs7 * (ITEM_MDSUPDRS == 7) +
      discr_updrs8 * (ITEM_MDSUPDRS == 8) +
      discr_updrs9 * (ITEM_MDSUPDRS == 9) +
      discr_updrs10 * (ITEM_MDSUPDRS == 10) +
      discr_updrs11 * (ITEM_MDSUPDRS == 11) +
      discr_updrs12 * (ITEM_MDSUPDRS == 12) +
      discr_updrs13 * (ITEM_MDSUPDRS == 13) +
      discr_updrs14 * (ITEM_MDSUPDRS == 14) +
      discr_updrs15 * (ITEM_MDSUPDRS == 15) +
      discr_updrs16 * (ITEM_MDSUPDRS == 16) +
      discr_updrs17 * (ITEM_MDSUPDRS == 17) +
      discr_updrs18 * (ITEM_MDSUPDRS == 18) +
      discr_updrs19 * (ITEM_MDSUPDRS == 19) +
      discr_updrs20 * (ITEM_MDSUPDRS == 20) +
      discr_updrs21 * (ITEM_MDSUPDRS == 21) +
      discr_updrs22 * (ITEM_MDSUPDRS == 22) +
      discr_updrs23 * (ITEM_MDSUPDRS == 23) +
      discr_updrs24 * (ITEM_MDSUPDRS == 24) +
      discr_updrs25 * (ITEM_MDSUPDRS == 25) +
      discr_updrs26 * (ITEM_MDSUPDRS == 26) +
      discr_updrs27 * (ITEM_MDSUPDRS == 27) +
      discr_updrs28 * (ITEM_MDSUPDRS == 28) +
      discr_updrs29 * (ITEM_MDSUPDRS == 29) +
      discr_updrs30 * (ITEM_MDSUPDRS == 30) +
      discr_updrs31 * (ITEM_MDSUPDRS == 31) +
      discr_updrs32 * (ITEM_MDSUPDRS == 32) +
      discr_updrs33 * (ITEM_MDSUPDRS == 33) +
      discr_updrs34 * (ITEM_MDSUPDRS == 34) +
      discr_updrs35 * (ITEM_MDSUPDRS == 35) +
      discr_updrs36 * (ITEM_MDSUPDRS == 36) +
      discr_updrs37 * (ITEM_MDSUPDRS == 37) +
      discr_updrs38 * (ITEM_MDSUPDRS == 38) +
      discr_updrs39 * (ITEM_MDSUPDRS == 39) +
      discr_updrs40 * (ITEM_MDSUPDRS == 40) +
      discr_updrs41 * (ITEM_MDSUPDRS == 41) +
      discr_updrs42 * (ITEM_MDSUPDRS == 42) +
      discr_updrs43 * (ITEM_MDSUPDRS == 43) +
      discr_updrs44 * (ITEM_MDSUPDRS == 44) +
      discr_updrs45 * (ITEM_MDSUPDRS == 45) +
      discr_updrs46 * (ITEM_MDSUPDRS == 46) +
      discr_updrs47 * (ITEM_MDSUPDRS == 47) +
      discr_updrs48 * (ITEM_MDSUPDRS == 48) +
      discr_updrs49 * (ITEM_MDSUPDRS == 49) +
      discr_updrs50 * (ITEM_MDSUPDRS == 50) +
      discr_updrs51 * (ITEM_MDSUPDRS == 51) +
      discr_updrs52 * (ITEM_MDSUPDRS == 52) +
      discr_updrs53 * (ITEM_MDSUPDRS == 53) +
      discr_updrs54 * (ITEM_MDSUPDRS == 54) +
      discr_updrs55 * (ITEM_MDSUPDRS == 55) +
      discr_updrs56 * (ITEM_MDSUPDRS == 56) +
      discr_updrs57 * (ITEM_MDSUPDRS == 57) +
      discr_updrs58 * (ITEM_MDSUPDRS == 58) +
      discr_updrs59 * (ITEM_MDSUPDRS == 59) +
      discr_updrs60 * (ITEM_MDSUPDRS == 60) +
      discr_updrs61 * (ITEM_MDSUPDRS == 61) +
      discr_updrs62 * (ITEM_MDSUPDRS == 62) +
      discr_updrs63 * (ITEM_MDSUPDRS == 63) +
      discr_updrs64 * (ITEM_MDSUPDRS == 64) +
      discr_updrs65 * (ITEM_MDSUPDRS == 65) +
      discr_updrs66 * (ITEM_MDSUPDRS == 66) +
      discr_updrs67 * (ITEM_MDSUPDRS == 67) +
      discr_updrs68 * (ITEM_MDSUPDRS == 68)
    b1_item <-
      diffge1_updrs1 * (ITEM_MDSUPDRS == 1) +
      diffge1_updrs2 * (ITEM_MDSUPDRS == 2) +
      diffge1_updrs3 * (ITEM_MDSUPDRS == 3) +
      diffge1_updrs4 * (ITEM_MDSUPDRS == 4) +
      diffge1_updrs5 * (ITEM_MDSUPDRS == 5) +
      diffge1_updrs6 * (ITEM_MDSUPDRS == 6) +
      diffge1_updrs7 * (ITEM_MDSUPDRS == 7) +
      diffge1_updrs8 * (ITEM_MDSUPDRS == 8) +
      diffge1_updrs9 * (ITEM_MDSUPDRS == 9) +
      diffge1_updrs10 * (ITEM_MDSUPDRS == 10) +
      diffge1_updrs11 * (ITEM_MDSUPDRS == 11) +
      diffge1_updrs12 * (ITEM_MDSUPDRS == 12) +
      diffge1_updrs13 * (ITEM_MDSUPDRS == 13) +
      diffge1_updrs14 * (ITEM_MDSUPDRS == 14) +
      diffge1_updrs15 * (ITEM_MDSUPDRS == 15) +
      diffge1_updrs16 * (ITEM_MDSUPDRS == 16) +
      diffge1_updrs17 * (ITEM_MDSUPDRS == 17) +
      diffge1_updrs18 * (ITEM_MDSUPDRS == 18) +
      diffge1_updrs19 * (ITEM_MDSUPDRS == 19) +
      diffge1_updrs20 * (ITEM_MDSUPDRS == 20) +
      diffge1_updrs21 * (ITEM_MDSUPDRS == 21) +
      diffge1_updrs22 * (ITEM_MDSUPDRS == 22) +
      diffge1_updrs23 * (ITEM_MDSUPDRS == 23) +
      diffge1_updrs24 * (ITEM_MDSUPDRS == 24) +
      diffge1_updrs25 * (ITEM_MDSUPDRS == 25) +
      diffge1_updrs26 * (ITEM_MDSUPDRS == 26) +
      diffge1_updrs27 * (ITEM_MDSUPDRS == 27) +
      diffge1_updrs28 * (ITEM_MDSUPDRS == 28) +
      diffge1_updrs29 * (ITEM_MDSUPDRS == 29) +
      diffge1_updrs30 * (ITEM_MDSUPDRS == 30) +
      diffge1_updrs31 * (ITEM_MDSUPDRS == 31) +
      diffge1_updrs32 * (ITEM_MDSUPDRS == 32) +
      diffge1_updrs33 * (ITEM_MDSUPDRS == 33) +
      diffge1_updrs34 * (ITEM_MDSUPDRS == 34) +
      diffge1_updrs35 * (ITEM_MDSUPDRS == 35) +
      diffge1_updrs36 * (ITEM_MDSUPDRS == 36) +
      diffge1_updrs37 * (ITEM_MDSUPDRS == 37) +
      diffge1_updrs38 * (ITEM_MDSUPDRS == 38) +
      diffge1_updrs39 * (ITEM_MDSUPDRS == 39) +
      diffge1_updrs40 * (ITEM_MDSUPDRS == 40) +
      diffge1_updrs41 * (ITEM_MDSUPDRS == 41) +
      diffge1_updrs42 * (ITEM_MDSUPDRS == 42) +
      diffge1_updrs43 * (ITEM_MDSUPDRS == 43) +
      diffge1_updrs44 * (ITEM_MDSUPDRS == 44) +
      diffge1_updrs45 * (ITEM_MDSUPDRS == 45) +
      diffge1_updrs46 * (ITEM_MDSUPDRS == 46) +
      diffge1_updrs47 * (ITEM_MDSUPDRS == 47) +
      diffge1_updrs48 * (ITEM_MDSUPDRS == 48) +
      diffge1_updrs49 * (ITEM_MDSUPDRS == 49) +
      diffge1_updrs50 * (ITEM_MDSUPDRS == 50) +
      diffge1_updrs51 * (ITEM_MDSUPDRS == 51) +
      diffge1_updrs52 * (ITEM_MDSUPDRS == 52) +
      diffge1_updrs53 * (ITEM_MDSUPDRS == 53) +
      diffge1_updrs54 * (ITEM_MDSUPDRS == 54) +
      diffge1_updrs55 * (ITEM_MDSUPDRS == 55) +
      diffge1_updrs56 * (ITEM_MDSUPDRS == 56) +
      diffge1_updrs57 * (ITEM_MDSUPDRS == 57) +
      diffge1_updrs58 * (ITEM_MDSUPDRS == 58) +
      diffge1_updrs59 * (ITEM_MDSUPDRS == 59) +
      diffge1_updrs60 * (ITEM_MDSUPDRS == 60) +
      diffge1_updrs61 * (ITEM_MDSUPDRS == 61) +
      diffge1_updrs62 * (ITEM_MDSUPDRS == 62) +
      diffge1_updrs63 * (ITEM_MDSUPDRS == 63) +
      diffge1_updrs64 * (ITEM_MDSUPDRS == 64) +
      diffge1_updrs65 * (ITEM_MDSUPDRS == 65) +
      diffge1_updrs66 * (ITEM_MDSUPDRS == 66) +
      diffge1_updrs67 * (ITEM_MDSUPDRS == 67) +
      diffge1_updrs68 * (ITEM_MDSUPDRS == 68)
    b2_item <-
      diffge2_updrs1 * (ITEM_MDSUPDRS == 1) +
      diffge2_updrs2 * (ITEM_MDSUPDRS == 2) +
      diffge2_updrs3 * (ITEM_MDSUPDRS == 3) +
      diffge2_updrs4 * (ITEM_MDSUPDRS == 4) +
      diffge2_updrs5 * (ITEM_MDSUPDRS == 5) +
      diffge2_updrs6 * (ITEM_MDSUPDRS == 6) +
      diffge2_updrs7 * (ITEM_MDSUPDRS == 7) +
      diffge2_updrs8 * (ITEM_MDSUPDRS == 8) +
      diffge2_updrs9 * (ITEM_MDSUPDRS == 9) +
      diffge2_updrs10 * (ITEM_MDSUPDRS == 10) +
      diffge2_updrs11 * (ITEM_MDSUPDRS == 11) +
      diffge2_updrs12 * (ITEM_MDSUPDRS == 12) +
      diffge2_updrs13 * (ITEM_MDSUPDRS == 13) +
      diffge2_updrs14 * (ITEM_MDSUPDRS == 14) +
      diffge2_updrs15 * (ITEM_MDSUPDRS == 15) +
      diffge2_updrs16 * (ITEM_MDSUPDRS == 16) +
      diffge2_updrs17 * (ITEM_MDSUPDRS == 17) +
      diffge2_updrs18 * (ITEM_MDSUPDRS == 18) +
      diffge2_updrs19 * (ITEM_MDSUPDRS == 19) +
      diffge2_updrs20 * (ITEM_MDSUPDRS == 20) +
      diffge2_updrs21 * (ITEM_MDSUPDRS == 21) +
      diffge2_updrs22 * (ITEM_MDSUPDRS == 22) +
      diffge2_updrs23 * (ITEM_MDSUPDRS == 23) +
      diffge2_updrs24 * (ITEM_MDSUPDRS == 24) +
      diffge2_updrs25 * (ITEM_MDSUPDRS == 25) +
      diffge2_updrs26 * (ITEM_MDSUPDRS == 26) +
      diffge2_updrs27 * (ITEM_MDSUPDRS == 27) +
      diffge2_updrs28 * (ITEM_MDSUPDRS == 28) +
      diffge2_updrs29 * (ITEM_MDSUPDRS == 29) +
      diffge2_updrs30 * (ITEM_MDSUPDRS == 30) +
      diffge2_updrs31 * (ITEM_MDSUPDRS == 31) +
      diffge2_updrs32 * (ITEM_MDSUPDRS == 32) +
      diffge2_updrs33 * (ITEM_MDSUPDRS == 33) +
      diffge2_updrs34 * (ITEM_MDSUPDRS == 34) +
      diffge2_updrs35 * (ITEM_MDSUPDRS == 35) +
      diffge2_updrs36 * (ITEM_MDSUPDRS == 36) +
      diffge2_updrs37 * (ITEM_MDSUPDRS == 37) +
      diffge2_updrs38 * (ITEM_MDSUPDRS == 38) +
      diffge2_updrs39 * (ITEM_MDSUPDRS == 39) +
      diffge2_updrs40 * (ITEM_MDSUPDRS == 40) +
      diffge2_updrs41 * (ITEM_MDSUPDRS == 41) +
      diffge2_updrs42 * (ITEM_MDSUPDRS == 42) +
      diffge2_updrs43 * (ITEM_MDSUPDRS == 43) +
      diffge2_updrs44 * (ITEM_MDSUPDRS == 44) +
      diffge2_updrs45 * (ITEM_MDSUPDRS == 45) +
      diffge2_updrs46 * (ITEM_MDSUPDRS == 46) +
      diffge2_updrs47 * (ITEM_MDSUPDRS == 47) +
      diffge2_updrs48 * (ITEM_MDSUPDRS == 48) +
      diffge2_updrs49 * (ITEM_MDSUPDRS == 49) +
      diffge2_updrs50 * (ITEM_MDSUPDRS == 50) +
      diffge2_updrs51 * (ITEM_MDSUPDRS == 51) +
      diffge2_updrs52 * (ITEM_MDSUPDRS == 52) +
      diffge2_updrs53 * (ITEM_MDSUPDRS == 53) +
      diffge2_updrs54 * (ITEM_MDSUPDRS == 54) +
      diffge2_updrs55 * (ITEM_MDSUPDRS == 55) +
      diffge2_updrs56 * (ITEM_MDSUPDRS == 56) +
      diffge2_updrs57 * (ITEM_MDSUPDRS == 57) +
      diffge2_updrs58 * (ITEM_MDSUPDRS == 58) +
      diffge2_updrs59 * (ITEM_MDSUPDRS == 59) +
      diffge2_updrs62 * (ITEM_MDSUPDRS == 62) +
      diffge2_updrs63 * (ITEM_MDSUPDRS == 63) +
      diffge2_updrs64 * (ITEM_MDSUPDRS == 64) +
      diffge2_updrs65 * (ITEM_MDSUPDRS == 65) +
      diffge2_updrs66 * (ITEM_MDSUPDRS == 66) +
      diffge2_updrs67 * (ITEM_MDSUPDRS == 67) +
      diffge2_updrs68 * (ITEM_MDSUPDRS == 68)
    b3_item <-
      diffge3_updrs1 * (ITEM_MDSUPDRS == 1) +
      diffge3_updrs2 * (ITEM_MDSUPDRS == 2) +
      diffge3_updrs3 * (ITEM_MDSUPDRS == 3) +
      diffge3_updrs4 * (ITEM_MDSUPDRS == 4) +
      diffge3_updrs5 * (ITEM_MDSUPDRS == 5) +
      diffge3_updrs6 * (ITEM_MDSUPDRS == 6) +
      diffge3_updrs7 * (ITEM_MDSUPDRS == 7) +
      diffge3_updrs8 * (ITEM_MDSUPDRS == 8) +
      diffge3_updrs9 * (ITEM_MDSUPDRS == 9) +
      diffge3_updrs10 * (ITEM_MDSUPDRS == 10) +
      diffge3_updrs11 * (ITEM_MDSUPDRS == 11) +
      diffge3_updrs12 * (ITEM_MDSUPDRS == 12) +
      diffge3_updrs13 * (ITEM_MDSUPDRS == 13) +
      diffge3_updrs14 * (ITEM_MDSUPDRS == 14) +
      diffge3_updrs15 * (ITEM_MDSUPDRS == 15) +
      diffge3_updrs16 * (ITEM_MDSUPDRS == 16) +
      diffge3_updrs17 * (ITEM_MDSUPDRS == 17) +
      diffge3_updrs18 * (ITEM_MDSUPDRS == 18) +
      diffge3_updrs19 * (ITEM_MDSUPDRS == 19) +
      diffge3_updrs20 * (ITEM_MDSUPDRS == 20) +
      diffge3_updrs21 * (ITEM_MDSUPDRS == 21) +
      diffge3_updrs22 * (ITEM_MDSUPDRS == 22) +
      diffge3_updrs23 * (ITEM_MDSUPDRS == 23) +
      diffge3_updrs24 * (ITEM_MDSUPDRS == 24) +
      diffge3_updrs25 * (ITEM_MDSUPDRS == 25) +
      diffge3_updrs26 * (ITEM_MDSUPDRS == 26) +
      diffge3_updrs27 * (ITEM_MDSUPDRS == 27) +
      diffge3_updrs28 * (ITEM_MDSUPDRS == 28) +
      diffge3_updrs29 * (ITEM_MDSUPDRS == 29) +
      diffge3_updrs30 * (ITEM_MDSUPDRS == 30) +
      diffge3_updrs31 * (ITEM_MDSUPDRS == 31) +
      diffge3_updrs32 * (ITEM_MDSUPDRS == 32) +
      diffge3_updrs33 * (ITEM_MDSUPDRS == 33) +
      diffge3_updrs34 * (ITEM_MDSUPDRS == 34) +
      diffge3_updrs35 * (ITEM_MDSUPDRS == 35) +
      diffge3_updrs36 * (ITEM_MDSUPDRS == 36) +
      diffge3_updrs37 * (ITEM_MDSUPDRS == 37) +
      diffge3_updrs38 * (ITEM_MDSUPDRS == 38) +
      diffge3_updrs39 * (ITEM_MDSUPDRS == 39) +
      diffge3_updrs40 * (ITEM_MDSUPDRS == 40) +
      diffge3_updrs41 * (ITEM_MDSUPDRS == 41) +
      diffge3_updrs42 * (ITEM_MDSUPDRS == 42) +
      diffge3_updrs43 * (ITEM_MDSUPDRS == 43) +
      diffge3_updrs44 * (ITEM_MDSUPDRS == 44) +
      diffge3_updrs45 * (ITEM_MDSUPDRS == 45) +
      diffge3_updrs46 * (ITEM_MDSUPDRS == 46) +
      diffge3_updrs47 * (ITEM_MDSUPDRS == 47) +
      diffge3_updrs48 * (ITEM_MDSUPDRS == 48) +
      diffge3_updrs49 * (ITEM_MDSUPDRS == 49) +
      diffge3_updrs50 * (ITEM_MDSUPDRS == 50) +
      diffge3_updrs51 * (ITEM_MDSUPDRS == 51) +
      diffge3_updrs52 * (ITEM_MDSUPDRS == 52) +
      diffge3_updrs53 * (ITEM_MDSUPDRS == 53) +
      diffge3_updrs54 * (ITEM_MDSUPDRS == 54) +
      diffge3_updrs55 * (ITEM_MDSUPDRS == 55) +
      diffge3_updrs56 * (ITEM_MDSUPDRS == 56) +
      diffge3_updrs57 * (ITEM_MDSUPDRS == 57) +
      diffge3_updrs58 * (ITEM_MDSUPDRS == 58) +
      diffge3_updrs59 * (ITEM_MDSUPDRS == 59) +
      diffge3_updrs62 * (ITEM_MDSUPDRS == 62) +
      diffge3_updrs63 * (ITEM_MDSUPDRS == 63) +
      diffge3_updrs64 * (ITEM_MDSUPDRS == 64) +
      diffge3_updrs65 * (ITEM_MDSUPDRS == 65) +
      diffge3_updrs66 * (ITEM_MDSUPDRS == 66) +
      diffge3_updrs67 * (ITEM_MDSUPDRS == 67) +
      diffge3_updrs68 * (ITEM_MDSUPDRS == 68)
    b4_item <-
      diffge4_updrs1 * (ITEM_MDSUPDRS == 1) +
      diffge4_updrs2 * (ITEM_MDSUPDRS == 2) +
      diffge4_updrs3 * (ITEM_MDSUPDRS == 3) +
      diffge4_updrs4 * (ITEM_MDSUPDRS == 4) +
      diffge4_updrs5 * (ITEM_MDSUPDRS == 5) +
      diffge4_updrs6 * (ITEM_MDSUPDRS == 6) +
      diffge4_updrs7 * (ITEM_MDSUPDRS == 7) +
      diffge4_updrs8 * (ITEM_MDSUPDRS == 8) +
      diffge4_updrs9 * (ITEM_MDSUPDRS == 9) +
      diffge4_updrs10 * (ITEM_MDSUPDRS == 10) +
      diffge4_updrs11 * (ITEM_MDSUPDRS == 11) +
      diffge4_updrs12 * (ITEM_MDSUPDRS == 12) +
      diffge4_updrs13 * (ITEM_MDSUPDRS == 13) +
      diffge4_updrs14 * (ITEM_MDSUPDRS == 14) +
      diffge4_updrs15 * (ITEM_MDSUPDRS == 15) +
      diffge4_updrs16 * (ITEM_MDSUPDRS == 16) +
      diffge4_updrs17 * (ITEM_MDSUPDRS == 17) +
      diffge4_updrs18 * (ITEM_MDSUPDRS == 18) +
      diffge4_updrs19 * (ITEM_MDSUPDRS == 19) +
      diffge4_updrs20 * (ITEM_MDSUPDRS == 20) +
      diffge4_updrs21 * (ITEM_MDSUPDRS == 21) +
      diffge4_updrs22 * (ITEM_MDSUPDRS == 22) +
      diffge4_updrs23 * (ITEM_MDSUPDRS == 23) +
      diffge4_updrs24 * (ITEM_MDSUPDRS == 24) +
      diffge4_updrs25 * (ITEM_MDSUPDRS == 25) +
      diffge4_updrs26 * (ITEM_MDSUPDRS == 26) +
      diffge4_updrs27 * (ITEM_MDSUPDRS == 27) +
      diffge4_updrs28 * (ITEM_MDSUPDRS == 28) +
      diffge4_updrs29 * (ITEM_MDSUPDRS == 29) +
      diffge4_updrs30 * (ITEM_MDSUPDRS == 30) +
      diffge4_updrs31 * (ITEM_MDSUPDRS == 31) +
      diffge4_updrs32 * (ITEM_MDSUPDRS == 32) +
      diffge4_updrs33 * (ITEM_MDSUPDRS == 33) +
      diffge4_updrs34 * (ITEM_MDSUPDRS == 34) +
      diffge4_updrs35 * (ITEM_MDSUPDRS == 35) +
      diffge4_updrs36 * (ITEM_MDSUPDRS == 36) +
      diffge4_updrs37 * (ITEM_MDSUPDRS == 37) +
      diffge4_updrs38 * (ITEM_MDSUPDRS == 38) +
      diffge4_updrs39 * (ITEM_MDSUPDRS == 39) +
      diffge4_updrs40 * (ITEM_MDSUPDRS == 40) +
      diffge4_updrs41 * (ITEM_MDSUPDRS == 41) +
      diffge4_updrs42 * (ITEM_MDSUPDRS == 42) +
      diffge4_updrs43 * (ITEM_MDSUPDRS == 43) +
      diffge4_updrs44 * (ITEM_MDSUPDRS == 44) +
      diffge4_updrs45 * (ITEM_MDSUPDRS == 45) +
      diffge4_updrs46 * (ITEM_MDSUPDRS == 46) +
      diffge4_updrs47 * (ITEM_MDSUPDRS == 47) +
      diffge4_updrs48 * (ITEM_MDSUPDRS == 48) +
      diffge4_updrs49 * (ITEM_MDSUPDRS == 49) +
      diffge4_updrs50 * (ITEM_MDSUPDRS == 50) +
      diffge4_updrs51 * (ITEM_MDSUPDRS == 51) +
      diffge4_updrs52 * (ITEM_MDSUPDRS == 52) +
      diffge4_updrs53 * (ITEM_MDSUPDRS == 53) +
      diffge4_updrs54 * (ITEM_MDSUPDRS == 54) +
      diffge4_updrs55 * (ITEM_MDSUPDRS == 55) +
      diffge4_updrs56 * (ITEM_MDSUPDRS == 56) +
      diffge4_updrs57 * (ITEM_MDSUPDRS == 57) +
      diffge4_updrs58 * (ITEM_MDSUPDRS == 58) +
      diffge4_updrs59 * (ITEM_MDSUPDRS == 59) +
      diffge4_updrs62 * (ITEM_MDSUPDRS == 62) +
      diffge4_updrs63 * (ITEM_MDSUPDRS == 63) +
      diffge4_updrs64 * (ITEM_MDSUPDRS == 64) +
      diffge4_updrs65 * (ITEM_MDSUPDRS == 65) +
      diffge4_updrs66 * (ITEM_MDSUPDRS == 66) +
      diffge4_updrs67 * (ITEM_MDSUPDRS == 67) +
      diffge4_updrs68 * (ITEM_MDSUPDRS == 68)
    b5_item <-
      diffge5_updrs62 * (ITEM_MDSUPDRS == 62)

    is_binary <- (ITEM_MDSUPDRS == 60) + (ITEM_MDSUPDRS == 61)
    is_hy <- (ITEM_MDSUPDRS == 62)

    pge1 <- expit(a_item * (disab - b1_item))
    pge2 <- (1 - is_binary) * expit(a_item * (disab - b2_item))
    pge3 <- (1 - is_binary) * expit(a_item * (disab - b3_item))
    pge4 <- (1 - is_binary) * expit(a_item * (disab - b4_item))
    pge5 <- is_hy * expit(a_item * (disab - b5_item))

    p0 <- 1 - pge1
    p1 <- pge1 - pge2
    p2 <- pge2 - pge3
    p3 <- pge3 - pge4
    p4 <- pge4 - pge5
    escore <- pge1 + pge2 + pge3 + pge4 + pge5

    updrs_item ~ c(p0, p1, p2, p3, p4)
  })
}
