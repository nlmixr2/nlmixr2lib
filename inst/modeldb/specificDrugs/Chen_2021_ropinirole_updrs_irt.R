Chen_2021_ropinirole_updrs_irt <- function() {
  description <- "Longitudinal item response theory model (IRM) of the 44 items of the original Unified Parkinson's Disease Rating Scale (UPDRS, Parts I-III, each item scored 0-4) in advanced Parkinson's disease under placebo or adjunctive ropinirole prolonged release (individually titrated, on top of levodopa) over 24 weeks. Each item score follows a graded-response model on one of four latent disease-severity variables: patient-reported items (Part I-II), clinician-assessed non-sided items, and clinician-assessed sided items evaluated on the side that was more or less disabled at baseline (a two-class mixture assigns which side is the more disabled). Each latent variable carries a baseline, a placebo shift with its own first-order onset rate (Chen 2021 Eq 4) and a common exposure-independent ropinirole shift; no disease-progression slope could be estimated over 24 weeks. The 262 item characteristic curve parameters, which include the probabilities that map the item categories of the joint UPDRS / MDS-UPDRS scale onto UPDRS scores, and the early-stage baselines are fixed from Gottipati 2019. Each observation row carries one item (ITEM_UPDRS); updrs_item is an ordinal endpoint whose category k is item score k - 1. Companion total-score model from the same paper: modellib('Chen_2021_ropinirole_updrs_total')."

  reference <- paste(
    "Chen C, Jonsson S, Yang S, Plan EL, Karlsson MO. Detecting placebo and",
    "drug effects on Parkinson's disease symptoms by longitudinal item-score",
    "models. CPT Pharmacometrics Syst Pharmacol. 2021;10(4):309-317.",
    "doi:10.1002/psp4.12601. Item characteristic curves and early-stage",
    "baselines fixed from: Gottipati G, Berges AC, Yang S, Chen C, Karlsson MO,",
    "Plan EL. Item response model adaptation for analyzing data from different",
    "versions of Parkinson's disease rating scales. Pharm Res. 2019;36:135.",
    "doi:10.1007/s11095-019-2668-6.",
    sep = " "
  )
  vignette <- "Chen_2021_ropinirole_updrs"

  paper_specific_parameters <- c(
    "discr_i1",
    "diff_i1_1",
    "diff_i1_2",
    "diff_i1_3",
    "diff_i1_4",
    "discr_i2",
    "diff_i2_1",
    "diff_i2_2",
    "diff_i2_3",
    "diff_i2_4",
    "discr_i3",
    "diff_i3_1",
    "diff_i3_2",
    "diff_i3_3",
    "diff_i3_4",
    "discr_i4",
    "diff_i4_1",
    "diff_i4_2",
    "diff_i4_3",
    "diff_i4_4",
    "discr_i5",
    "diff_i5_1",
    "diff_i5_2",
    "diff_i5_3",
    "diff_i5_4",
    "discr_i6",
    "diff_i6_1",
    "diff_i6_2",
    "diff_i6_3",
    "diff_i6_4",
    "discr_i7",
    "diff_i7_1",
    "diff_i7_2",
    "diff_i7_3",
    "diff_i7_4",
    "discr_i8",
    "diff_i8_1",
    "diff_i8_2",
    "diff_i8_3",
    "diff_i8_4",
    "discr_i9",
    "diff_i9_1",
    "diff_i9_2",
    "diff_i9_3",
    "diff_i9_4",
    "discr_i10",
    "diff_i10_1",
    "diff_i10_2",
    "diff_i10_3",
    "diff_i10_4",
    "discr_i11",
    "diff_i11_1",
    "diff_i11_2",
    "diff_i11_3",
    "diff_i11_4",
    "discr_i12",
    "diff_i12_1",
    "diff_i12_2",
    "diff_i12_3",
    "diff_i12_4",
    "discr_i13",
    "diff_i13_1",
    "diff_i13_2",
    "diff_i13_3",
    "diff_i13_4",
    "discr_i14",
    "diff_i14_1",
    "diff_i14_2",
    "diff_i14_3",
    "diff_i14_4",
    "discr_i15",
    "diff_i15_1",
    "diff_i15_2",
    "diff_i15_3",
    "diff_i15_4",
    "discr_i16",
    "diff_i16_1",
    "diff_i16_2",
    "diff_i16_3",
    "diff_i16_4",
    "discr_i17",
    "diff_i17_1",
    "diff_i17_2",
    "diff_i17_3",
    "diff_i17_4",
    "discr_i18",
    "diff_i18_1",
    "diff_i18_2",
    "diff_i18_3",
    "diff_i18_4",
    "discr_i19",
    "diff_i19_1",
    "diff_i19_2",
    "diff_i19_3",
    "diff_i19_4",
    "discr_i200",
    "diff_i200_1",
    "diff_i200_2",
    "diff_i200_3",
    "diff_i200_4",
    "discr_i201",
    "diff_i201_1",
    "diff_i201_2",
    "diff_i201_3",
    "diff_i201_4",
    "discr_i202",
    "diff_i202_1",
    "diff_i202_2",
    "diff_i202_3",
    "diff_i202_4",
    "discr_i203",
    "diff_i203_1",
    "diff_i203_2",
    "diff_i203_3",
    "diff_i203_4",
    "discr_i204",
    "diff_i204_1",
    "diff_i204_2",
    "diff_i204_3",
    "diff_i204_4",
    "discr_i205",
    "diff_i205_1",
    "diff_i205_2",
    "diff_i205_3",
    "diff_i205_4",
    "discr_i206",
    "diff_i206_1",
    "diff_i206_2",
    "diff_i206_3",
    "diff_i206_4",
    "discr_i207",
    "diff_i207_1",
    "diff_i207_2",
    "diff_i207_3",
    "diff_i207_4",
    "discr_i208",
    "diff_i208_1",
    "diff_i208_2",
    "diff_i208_3",
    "diff_i208_4",
    "discr_i209",
    "diff_i209_1",
    "diff_i209_2",
    "diff_i209_3",
    "diff_i209_4",
    "discr_i210",
    "diff_i210_1",
    "diff_i210_2",
    "diff_i210_3",
    "diff_i210_4",
    "discr_i211",
    "diff_i211_1",
    "diff_i211_2",
    "diff_i211_3",
    "diff_i211_4",
    "discr_i212",
    "diff_i212_1",
    "diff_i212_2",
    "diff_i212_3",
    "diff_i212_4",
    "discr_i213",
    "diff_i213_1",
    "diff_i213_2",
    "diff_i213_3",
    "diff_i213_4",
    "discr_i214",
    "diff_i214_1",
    "diff_i214_2",
    "diff_i214_3",
    "diff_i214_4",
    "discr_i215",
    "diff_i215_1",
    "diff_i215_2",
    "diff_i215_3",
    "diff_i215_4",
    "discr_i216",
    "diff_i216_1",
    "diff_i216_2",
    "diff_i216_3",
    "diff_i216_4",
    "discr_i217",
    "diff_i217_1",
    "diff_i217_2",
    "diff_i217_3",
    "diff_i217_4",
    "discr_i218",
    "diff_i218_1",
    "diff_i218_2",
    "diff_i218_3",
    "diff_i218_4",
    "discr_i219",
    "diff_i219_1",
    "diff_i219_2",
    "diff_i219_3",
    "diff_i219_4",
    "discr_i27",
    "diff_i27_1",
    "diff_i27_2",
    "diff_i27_3",
    "diff_i27_4",
    "discr_i28",
    "diff_i28_1",
    "diff_i28_2",
    "diff_i28_3",
    "diff_i28_4",
    "discr_i29",
    "diff_i29_1",
    "diff_i29_2",
    "diff_i29_3",
    "diff_i29_4",
    "discr_i30",
    "diff_i30_1",
    "diff_i30_2",
    "diff_i30_3",
    "diff_i30_4",
    "discr_i31",
    "diff_i31_1",
    "diff_i31_2",
    "diff_i31_3",
    "diff_i31_4",
    "ldpsi_side",
    "dpsi_prs_adv",
    "dpsi_ndrs_adv",
    "dpsi_drss_adv",
    "dpsi_drsd_adv",
    "drug_psi",
    "fdrug_ndrs",
    "fdrug_drss",
    "fdrug_drsd",
    "f_lower_score_i1_cat1",
    "f_lower_score_i1_cat4",
    "f_lower_score_i2_cat0",
    "f_lower_score_i6_cat1",
    "f_lower_score_i6_cat3",
    "f_lower_score_i7_cat1",
    "f_lower_score_i7_cat3",
    "f_lower_score_i8_cat1",
    "f_lower_score_i12_cat3",
    "f_lower_score_i12_cat4",
    "f_lower_score_i15_cat1",
    "f_lower_score_i15_cat4",
    "f_lower_score_i18_cat4",
    "f_lower_score_i207_cat2",
    "f_lower_score_i207_cat4",
    "f_lower_score_i208_cat2",
    "f_lower_score_i208_cat4",
    "f_lower_score_i209_cat2",
    "f_lower_score_i209_cat4",
    "f_lower_score_i210_cat2",
    "f_lower_score_i210_cat4",
    "f_lower_score_i211_cat2",
    "f_lower_score_i211_cat4",
    "f_lower_score_i212_cat2",
    "f_lower_score_i212_cat3",
    "f_lower_score_i213_cat2",
    "f_lower_score_i213_cat3",
    "f_lower_score_i214_cat2",
    "f_lower_score_i214_cat3",
    "f_lower_score_i215_cat2",
    "f_lower_score_i215_cat3",
    "f_lower_score_i216_cat2",
    "f_lower_score_i216_cat3",
    "f_lower_score_i217_cat2",
    "f_lower_score_i217_cat3",
    "f_lower_score_i218_cat2",
    "f_lower_score_i218_cat3",
    "f_lower_score_i219_cat2",
    "f_lower_score_i219_cat3",
    "f_lower_score_i28_cat4",
    "f_lower_score_i29_cat4",
    "f_lower_score_i30_cat4",
    "prob_right_side_worse"
  )

  units <- list(
    time = "week",
    dosing = "(none; ropinirole enters as the ON_TREATMENT arm indicator, not as dosing events)",
    concentration = "(UPDRS item score; updrs_item is ordinal, category k = score k - 1 (0-4); up0-up4 are the score probabilities and the psi_* outputs are latent severities on the logit scale of the item characteristic curves)"
  )

  covariateData <- list(
    ITEM_UPDRS = list(
      description = "UPDRS item scored on the observation row, coded as in the Chen 2021 / Gottipati 2019 NONMEM data (ITEMU): 1-19 = items 1-19; 200 = item 20 rest tremor of face, lips and chin; 201 / 202 = item 20 rest tremor of the left / right upper extremity; 203 / 204 = item 20 left / right lower extremity; 205 / 206 = item 21 action or postural tremor of the left / right hand; 207 = item 22 rigidity of the neck; 208 / 209 = item 22 left / right upper extremity; 210 / 211 = item 22 left / right lower extremity; 212 / 213 = item 23 finger taps left / right; 214 / 215 = item 24 hand movements left / right; 216 / 217 = item 25 rapid alternating movements left / right; 218 / 219 = item 26 leg agility left / right; 27-31 = items 27-31.",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Selects the item characteristic curve and the latent variable. Patient-reported items 1-17 load on psi_prs; clinician-assessed non-sided items 18, 19, 200, 207 and 27-31 on psi_ndrs; sided items 201-206 and 208-219 on psi_drss (evaluated on the baseline more-disabled side) or psi_drsd (the less-disabled side), according to the item's side and the mixture class. Any other code leaves every score probability at 0. The total UPDRS score is the sum over the 44 codes.",
      source_name = "ITEMU"
    ),
    ON_TREATMENT = list(
      description = "Randomized treatment arm: 1 = ropinirole prolonged release, 0 = placebo.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Time-fixed per subject. The NONMEM code switches the ropinirole shift on for TMT = 1 and TIME > 0; the model reproduces the TIME > 0 gate.",
      source_name = "TMT"
    ),
    STUDY_EASE_PD_MONO = list(
      description = "Early-stage Parkinson's disease study indicator: 1 = the EASE-PD Monotherapy cross-over formulation-comparison study (NONMEM STID 168; Stocchi 2008), 0 = the EASE-PD Adjunct placebo-controlled study in advanced Parkinson's disease (STID 169; Pahwa 2007).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "For STUDY_EASE_PD_MONO = 1 the latent variables are the fixed early-stage baselines with their own fixed between-subject variances and no time course (only that study's baseline data were analysed); for 0 the advanced-stage shifts, placebo and drug effects apply.",
      source_name = "STID"
    )
  )

  # Latent disease-severity variables and the item endpoint have no
  # canonical register entry yet; a second item-response model of this
  # class is the trigger to register them.
  paper_specific_compartments <- c("updrs_item", "psi_prs", "psi_ndrs", "psi_drss", "psi_drsd")

  population <- list(
    species = "human",
    n_subjects = 391L,
    n_studies = 2L,
    age_range = "advanced-PD study: mean 66 years (range 34-87)",
    weight_range = "advanced-PD study: mean 74 kg (range 42-144)",
    sex_female_pct = 37.1,
    race_ethnicity = "not reported",
    disease_state = "advanced idiopathic Parkinson's disease on levodopa (EASE-PD Adjunct); baseline-only data from early-stage Parkinson's disease without levodopa (EASE-PD Monotherapy)",
    dose_range = "ropinirole 24-hour prolonged release, individually titrated (6-24 mg/day per Chen 2021 Methods) as adjunct to levodopa, or placebo, for 24 weeks",
    regions = "multinational (not detailed in Chen 2021)",
    notes = "Item-score data (Chen 2021 Table 1): advanced-PD study 391 patients (190 placebo and 201 ropinirole at baseline, 8330 and 8765 item scores; 189 placebo and 200 ropinirole longitudinally, 22,882 and 25,186 item scores; 65,163 records per Table S2); early-PD study 161 patients, 7004 baseline item scores. 145 of the 391 advanced-PD patients were female. The item characteristic curves were estimated by Gottipati 2019 from the baseline and placebo data of the same two studies and fixed here."
  )

  ini({
    # ---- Item characteristic curves (Supplement IRM code $THETA 1-262) ----
    # All fixed to Gottipati 2019 (Table S2 caption; code comment 'THETA
    # 1-262 are the Item Characteristic Curve parameters'). Graded-response
    # model: P(score >= k) = expit(discr * (psi - sum_{j <= k} diff_j)).
    # diff increments of 50 make a category unreachable. The fr_ fractions
    # split one latent-scale category probability between two UPDRS scores
    # (the U -> M mapping of the joint UPDRS / MDS-UPDRS model).
    # UPDRS item 1 (intellectual impairment)
    discr_i1 <- fixed(0.803713); label("UPDRS item 1 (intellectual impairment): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 1 'I1DISGR4', FIX
    diff_i1_1 <- fixed(1.40615); label("UPDRS item 1 (intellectual impairment): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 2 'I1DIF1GR4', FIX
    diff_i1_2 <- fixed(2.83611); label("UPDRS item 1 (intellectual impairment): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 3 'I1DIF2GR4', FIX
    diff_i1_3 <- fixed(2.43466); label("UPDRS item 1 (intellectual impairment): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 4 'I1DIF3GR4', FIX
    diff_i1_4 <- fixed(50); label("UPDRS item 1 (intellectual impairment): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 5 'I1DIF4GR4', FIX
    f_lower_score_i1_cat1 <- fixed(0.489059); label("UPDRS item 1 (intellectual impairment): fraction of the latent-category-1 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 6 'I1 - FR1', bounds (0, 1), FIX
    f_lower_score_i1_cat4 <- fixed(1); label("UPDRS item 1 (intellectual impairment): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 7 'I1 - FR4', FIX
    # UPDRS item 2 (thought disorder)
    discr_i2 <- fixed(0.71797); label("UPDRS item 2 (thought disorder): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 8 'I2DISGR4', FIX
    diff_i2_1 <- fixed(4.44303); label("UPDRS item 2 (thought disorder): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 9 'I2DIF1GR4', FIX
    diff_i2_2 <- fixed(3.88909); label("UPDRS item 2 (thought disorder): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 10 'I2DIF2GR4', FIX
    diff_i2_3 <- fixed(50); label("UPDRS item 2 (thought disorder): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 11 'I2DIF3GR4', FIX
    diff_i2_4 <- fixed(50); label("UPDRS item 2 (thought disorder): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 12 'I2DIF4GR4', FIX
    f_lower_score_i2_cat0 <- fixed(0.839851); label("UPDRS item 2 (thought disorder): fraction of the latent-category-0 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 13 'I2 - FR0', bounds (0, 1), FIX
    # UPDRS item 3 (depression)
    discr_i3 <- fixed(0.761187); label("UPDRS item 3 (depression): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 14 'I3DISGR4', FIX
    diff_i3_1 <- fixed(1.60376); label("UPDRS item 3 (depression): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 15 'I3DIF1GR4', FIX
    diff_i3_2 <- fixed(2.44851); label("UPDRS item 3 (depression): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 16 'I3DIF2GR4', FIX
    diff_i3_3 <- fixed(2.18606); label("UPDRS item 3 (depression): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 17 'I3DIF3GR4', FIX
    diff_i3_4 <- fixed(50); label("UPDRS item 3 (depression): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 18 'I3DIF4GR4', FIX
    # UPDRS item 4 (motivation/initiative)
    discr_i4 <- fixed(1.06393); label("UPDRS item 4 (motivation/initiative): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 19 'I4DISGR4', FIX
    diff_i4_1 <- fixed(1.65482); label("UPDRS item 4 (motivation/initiative): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 20 'I4DIF1GR4', FIX
    diff_i4_2 <- fixed(1.63278); label("UPDRS item 4 (motivation/initiative): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 21 'I4DIF2GR4', FIX
    diff_i4_3 <- fixed(2.2184); label("UPDRS item 4 (motivation/initiative): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 22 'I4DIF3GR4', FIX
    diff_i4_4 <- fixed(50); label("UPDRS item 4 (motivation/initiative): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 23 'I4DIF4GR4', FIX
    # UPDRS item 5 (speech (ADL))
    discr_i5 <- fixed(1.10263); label("UPDRS item 5 (speech (ADL)): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 24 'I5DISGR4', FIX
    diff_i5_1 <- fixed(0.654278); label("UPDRS item 5 (speech (ADL)): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 25 'I5DIF1GR4', FIX
    diff_i5_2 <- fixed(1.39602); label("UPDRS item 5 (speech (ADL)): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 26 'I5DIF2GR4', FIX
    diff_i5_3 <- fixed(2.07094); label("UPDRS item 5 (speech (ADL)): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 27 'I5DIF3GR4', FIX
    diff_i5_4 <- fixed(50); label("UPDRS item 5 (speech (ADL)): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 28 'I5DIF4GR4', FIX
    # UPDRS item 6 (salivation)
    discr_i6 <- fixed(0.996294); label("UPDRS item 6 (salivation): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 29 'I6DISGR4', FIX
    diff_i6_1 <- fixed(0.704732); label("UPDRS item 6 (salivation): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 30 'I6DIF1GR4', FIX
    diff_i6_2 <- fixed(0.972972); label("UPDRS item 6 (salivation): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 31 'I6DIF2GR4', FIX
    diff_i6_3 <- fixed(1.29208); label("UPDRS item 6 (salivation): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 32 'I6DIF3GR4', FIX
    diff_i6_4 <- fixed(2.27295); label("UPDRS item 6 (salivation): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 33 'I6DIF4GR4', FIX
    f_lower_score_i6_cat1 <- fixed(1); label("UPDRS item 6 (salivation): fraction of the latent-category-1 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 34 'I6 - FR1', FIX
    f_lower_score_i6_cat3 <- fixed(0.763157); label("UPDRS item 6 (salivation): fraction of the latent-category-3 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 35 'I6 - FR3', bounds (0, 1), FIX
    # UPDRS item 7 (swallowing)
    discr_i7 <- fixed(1.03404); label("UPDRS item 7 (swallowing): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 36 'I7DISGR4', FIX
    diff_i7_1 <- fixed(1.87628); label("UPDRS item 7 (swallowing): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 37 'I7DIF1GR4', FIX
    diff_i7_2 <- fixed(2.90417); label("UPDRS item 7 (swallowing): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 38 'I7DIF2GR4', FIX
    diff_i7_3 <- fixed(0.791996); label("UPDRS item 7 (swallowing): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 39 'I7DIF3GR4', FIX
    diff_i7_4 <- fixed(50); label("UPDRS item 7 (swallowing): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 40 'I7DIF4GR4', FIX
    f_lower_score_i7_cat1 <- fixed(0.570707); label("UPDRS item 7 (swallowing): fraction of the latent-category-1 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 41 'I7 - FR1', bounds (0, 1), FIX
    f_lower_score_i7_cat3 <- fixed(0); label("UPDRS item 7 (swallowing): fraction of the latent-category-3 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 42 'I7 - FR3', FIX
    # UPDRS item 8 (handwriting)
    discr_i8 <- fixed(0.897659); label("UPDRS item 8 (handwriting): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 43 'I8DISGR4', FIX
    diff_i8_1 <- fixed(-0.653523); label("UPDRS item 8 (handwriting): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 44 'I8DIF1GR4', FIX
    diff_i8_2 <- fixed(2.11213); label("UPDRS item 8 (handwriting): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 45 'I8DIF2GR4', FIX
    diff_i8_3 <- fixed(1.93243); label("UPDRS item 8 (handwriting): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 46 'I8DIF3GR4', FIX
    diff_i8_4 <- fixed(2.26932); label("UPDRS item 8 (handwriting): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 47 'I8DIF4GR4', FIX
    f_lower_score_i8_cat1 <- fixed(0.637975); label("UPDRS item 8 (handwriting): fraction of the latent-category-1 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 48 'I8 - FR1', bounds (0, 1), FIX
    # UPDRS item 9 (cutting food and handling utensils)
    discr_i9 <- fixed(1.29642); label("UPDRS item 9 (cutting food and handling utensils): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 49 'I9DISGR4', FIX
    diff_i9_1 <- fixed(0.627478); label("UPDRS item 9 (cutting food and handling utensils): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 50 'I9DIF1GR4', FIX
    diff_i9_2 <- fixed(2.1697); label("UPDRS item 9 (cutting food and handling utensils): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 51 'I9DIF2GR4', FIX
    diff_i9_3 <- fixed(3.68103); label("UPDRS item 9 (cutting food and handling utensils): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 52 'I9DIF3GR4', FIX
    diff_i9_4 <- fixed(2.05871); label("UPDRS item 9 (cutting food and handling utensils): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 53 'I9DIF4GR4', bounds (0, 50), FIX
    # UPDRS item 10 (dressing)
    discr_i10 <- fixed(1.6966); label("UPDRS item 10 (dressing): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 54 'I10DISGR4', FIX
    diff_i10_1 <- fixed(0.248416); label("UPDRS item 10 (dressing): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 55 'I10DIF1GR4', FIX
    diff_i10_2 <- fixed(1.9276); label("UPDRS item 10 (dressing): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 56 'I10DIF2GR4', FIX
    diff_i10_3 <- fixed(2.55871); label("UPDRS item 10 (dressing): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 57 'I10DIF3GR4', FIX
    diff_i10_4 <- fixed(1.82693); label("UPDRS item 10 (dressing): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 58 'I10DIF4GR4', bounds (0, 50), FIX
    # UPDRS item 11 (hygiene)
    discr_i11 <- fixed(1.32065); label("UPDRS item 11 (hygiene): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 59 'I11DISGR4', FIX
    diff_i11_1 <- fixed(0.883551); label("UPDRS item 11 (hygiene): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 60 'I11DIF1GR4', FIX
    diff_i11_2 <- fixed(3.61457); label("UPDRS item 11 (hygiene): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 61 'I11DIF2GR4', FIX
    diff_i11_3 <- fixed(1.40174); label("UPDRS item 11 (hygiene): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 62 'I11DIF3GR4', bounds (0, 50), FIX
    diff_i11_4 <- fixed(50); label("UPDRS item 11 (hygiene): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 63 'I11DIF4GR4', FIX
    # UPDRS item 12 (turning in bed and adjusting bed clothes)
    discr_i12 <- fixed(1.49996); label("UPDRS item 12 (turning in bed and adjusting bed clothes): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 64 'I12DISGR4', FIX
    diff_i12_1 <- fixed(0.782463); label("UPDRS item 12 (turning in bed and adjusting bed clothes): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 65 'I12DIF1GR4', FIX
    diff_i12_2 <- fixed(2.5981); label("UPDRS item 12 (turning in bed and adjusting bed clothes): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 66 'I12DIF2GR4', FIX
    diff_i12_3 <- fixed(2.2005); label("UPDRS item 12 (turning in bed and adjusting bed clothes): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 67 'I12DIF3GR4', FIX
    diff_i12_4 <- fixed(1.89617); label("UPDRS item 12 (turning in bed and adjusting bed clothes): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 68 'I12DIF4GR4', bounds (0, 50), FIX
    f_lower_score_i12_cat3 <- fixed(0); label("UPDRS item 12 (turning in bed and adjusting bed clothes): fraction of the latent-category-3 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 69 'I12 - FR3', FIX
    f_lower_score_i12_cat4 <- fixed(4.32206E-05); label("UPDRS item 12 (turning in bed and adjusting bed clothes): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 70 'I12 - FR4', bounds (0, 1), FIX
    # UPDRS item 13 (falling unrelated to freezing)
    discr_i13 <- fixed(1.2563); label("UPDRS item 13 (falling unrelated to freezing): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 71 'I13DISGR4', bounds (0, None), FIX
    diff_i13_1 <- fixed(2.53524); label("UPDRS item 13 (falling unrelated to freezing): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 72 'I13DIF1GR4', FIX
    diff_i13_2 <- fixed(1.61318); label("UPDRS item 13 (falling unrelated to freezing): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 73 'I13DIF2GR4', bounds (0, 50), FIX
    diff_i13_3 <- fixed(1.72808); label("UPDRS item 13 (falling unrelated to freezing): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 74 'I13DIF3GR4', bounds (0, 50), FIX
    diff_i13_4 <- fixed(1.1838); label("UPDRS item 13 (falling unrelated to freezing): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 75 'I13DIF4GR4', bounds (0, 50), FIX
    # UPDRS item 14 (freezing when walking)
    discr_i14 <- fixed(1.53813); label("UPDRS item 14 (freezing when walking): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 76 'I14DISGR4', FIX
    diff_i14_1 <- fixed(2.39558); label("UPDRS item 14 (freezing when walking): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 77 'I14DIF1GR4', FIX
    diff_i14_2 <- fixed(1.40572); label("UPDRS item 14 (freezing when walking): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 78 'I14DIF2GR4', FIX
    diff_i14_3 <- fixed(1.52182); label("UPDRS item 14 (freezing when walking): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 79 'I14DIF3GR4', FIX
    diff_i14_4 <- fixed(1.8087); label("UPDRS item 14 (freezing when walking): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 80 'I14DIF4GR4', bounds (0, 50), FIX
    # UPDRS item 15 (walking)
    discr_i15 <- fixed(1.44877); label("UPDRS item 15 (walking): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 81 'I15DISGR4', FIX
    diff_i15_1 <- fixed(0.38194); label("UPDRS item 15 (walking): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 82 'I15DIF1GR4', FIX
    diff_i15_2 <- fixed(2.60576); label("UPDRS item 15 (walking): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 83 'I15DIF2GR4', FIX
    diff_i15_3 <- fixed(0.879622); label("UPDRS item 15 (walking): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 84 'I15DIF3GR4', FIX
    diff_i15_4 <- fixed(50); label("UPDRS item 15 (walking): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 85 'I15DIF4GR4', FIX
    f_lower_score_i15_cat1 <- fixed(0.93929); label("UPDRS item 15 (walking): fraction of the latent-category-1 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 86 'I15 - FR1', bounds (0, 1), FIX
    f_lower_score_i15_cat4 <- fixed(1); label("UPDRS item 15 (walking): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 87 'I15 - FR4', FIX
    # UPDRS item 16 (tremor (ADL))
    discr_i16 <- fixed(0.288752); label("UPDRS item 16 (tremor (ADL)): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 88 'I16DISGR4', FIX
    diff_i16_1 <- fixed(-6.21885); label("UPDRS item 16 (tremor (ADL)): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 89 'I16DIF1GR4', FIX
    diff_i16_2 <- fixed(9.909); label("UPDRS item 16 (tremor (ADL)): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 90 'I16DIF2GR4', FIX
    diff_i16_3 <- fixed(7.69428); label("UPDRS item 16 (tremor (ADL)): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 91 'I16DIF3GR4', FIX
    diff_i16_4 <- fixed(7.86785); label("UPDRS item 16 (tremor (ADL)): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 92 'I16DIF4GR4', FIX
    # UPDRS item 17 (sensory complaints)
    discr_i17 <- fixed(0.846703); label("UPDRS item 17 (sensory complaints): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 93 'I17DISGR4', FIX
    diff_i17_1 <- fixed(-0.11323); label("UPDRS item 17 (sensory complaints): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 94 'I17DIF1GR4', FIX
    diff_i17_2 <- fixed(2.55438); label("UPDRS item 17 (sensory complaints): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 95 'I17DIF2GR4', FIX
    diff_i17_3 <- fixed(1.46382); label("UPDRS item 17 (sensory complaints): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 96 'I17DIF3GR4', FIX
    diff_i17_4 <- fixed(3.73728); label("UPDRS item 17 (sensory complaints): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 97 'I17DIF4GR4', bounds (0, 50), FIX
    # UPDRS item 18 (speech (motor examination))
    discr_i18 <- fixed(1.13648); label("UPDRS item 18 (speech (motor examination)): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 98 'I18DISGR4', FIX
    diff_i18_1 <- fixed(0.0399426); label("UPDRS item 18 (speech (motor examination)): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 99 'I18DIF1GR4', FIX
    diff_i18_2 <- fixed(2.93027); label("UPDRS item 18 (speech (motor examination)): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 100 'I18DIF2GR4', FIX
    diff_i18_3 <- fixed(3.0166); label("UPDRS item 18 (speech (motor examination)): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 101 'I18DIF3GR4', FIX
    diff_i18_4 <- fixed(2.90237); label("UPDRS item 18 (speech (motor examination)): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 102 'I18DIF4GR4', bounds (0, 50), FIX
    f_lower_score_i18_cat4 <- fixed(0); label("UPDRS item 18 (speech (motor examination)): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 103 'I18 - FR4', FIX
    # UPDRS item 19 (facial expression)
    discr_i19 <- fixed(1.56729); label("UPDRS item 19 (facial expression): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 104 'I19DISGR4', FIX
    diff_i19_1 <- fixed(-1.57629); label("UPDRS item 19 (facial expression): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 105 'I19DIF1GR4', FIX
    diff_i19_2 <- fixed(2.41614); label("UPDRS item 19 (facial expression): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 106 'I19DIF2GR4', FIX
    diff_i19_3 <- fixed(2.16117); label("UPDRS item 19 (facial expression): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 107 'I19DIF3GR4', FIX
    diff_i19_4 <- fixed(1.92412); label("UPDRS item 19 (facial expression): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 108 'I19DIF4GR4', FIX
    # UPDRS item 200 (rest tremor, face, lips and chin)
    discr_i200 <- fixed(0.41994); label("UPDRS item 200 (rest tremor, face, lips and chin): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 109 'I200DISGR4', bounds (0, None), FIX
    diff_i200_1 <- fixed(5.23962); label("UPDRS item 200 (rest tremor, face, lips and chin): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 110 'I200DIF1GR4', FIX
    diff_i200_2 <- fixed(4.51487); label("UPDRS item 200 (rest tremor, face, lips and chin): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 111 'I200DIF2GR4', bounds (0, 50), FIX
    diff_i200_3 <- fixed(7.00492); label("UPDRS item 200 (rest tremor, face, lips and chin): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 112 'I200DIF3GR4', bounds (0, 50), FIX
    diff_i200_4 <- fixed(50); label("UPDRS item 200 (rest tremor, face, lips and chin): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 113 'I200DIF4GR4', FIX
    # UPDRS item 201 (rest tremor, left upper extremity)
    discr_i201 <- fixed(0.722511); label("UPDRS item 201 (rest tremor, left upper extremity): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 114 'I201DISGR4', bounds (0, None), FIX
    diff_i201_1 <- fixed(-0.615796); label("UPDRS item 201 (rest tremor, left upper extremity): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 115 'I201DIF1GR4', FIX
    diff_i201_2 <- fixed(2.08185); label("UPDRS item 201 (rest tremor, left upper extremity): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 116 'I201DIF2GR4', bounds (0, 50), FIX
    diff_i201_3 <- fixed(2.56527); label("UPDRS item 201 (rest tremor, left upper extremity): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 117 'I201DIF3GR4', bounds (0, 50), FIX
    diff_i201_4 <- fixed(5.21145); label("UPDRS item 201 (rest tremor, left upper extremity): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 118 'I201DIF4GR4', bounds (0, 50), FIX
    # UPDRS item 202 (rest tremor, right upper extremity)
    discr_i202 <- fixed(0.76232); label("UPDRS item 202 (rest tremor, right upper extremity): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 119 'I202DISGR4', bounds (0, None), FIX
    diff_i202_1 <- fixed(-0.490957); label("UPDRS item 202 (rest tremor, right upper extremity): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 120 'I202DIF1GR4', FIX
    diff_i202_2 <- fixed(1.86388); label("UPDRS item 202 (rest tremor, right upper extremity): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 121 'I202DIF2GR4', bounds (0, 50), FIX
    diff_i202_3 <- fixed(2.3566); label("UPDRS item 202 (rest tremor, right upper extremity): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 122 'I202DIF3GR4', bounds (0, 50), FIX
    diff_i202_4 <- fixed(3.81822); label("UPDRS item 202 (rest tremor, right upper extremity): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 123 'I202DIF4GR4', bounds (0, 50), FIX
    # UPDRS item 203 (rest tremor, left lower extremity)
    discr_i203 <- fixed(0.801371); label("UPDRS item 203 (rest tremor, left lower extremity): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 124 'I203DISGR4', bounds (0, None), FIX
    diff_i203_1 <- fixed(1.24697); label("UPDRS item 203 (rest tremor, left lower extremity): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 125 'I203DIF1GR4', FIX
    diff_i203_2 <- fixed(2.13524); label("UPDRS item 203 (rest tremor, left lower extremity): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 126 'I203DIF2GR4', bounds (0, 50), FIX
    diff_i203_3 <- fixed(2.80687); label("UPDRS item 203 (rest tremor, left lower extremity): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 127 'I203DIF3GR4', bounds (0, 50), FIX
    diff_i203_4 <- fixed(50); label("UPDRS item 203 (rest tremor, left lower extremity): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 128 'I203DIF4GR4', FIX
    # UPDRS item 204 (rest tremor, right lower extremity)
    discr_i204 <- fixed(0.90363); label("UPDRS item 204 (rest tremor, right lower extremity): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 129 'I204DISGR4', bounds (0, None), FIX
    diff_i204_1 <- fixed(1.14212); label("UPDRS item 204 (rest tremor, right lower extremity): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 130 'I204DIF1GR4', FIX
    diff_i204_2 <- fixed(2.00227); label("UPDRS item 204 (rest tremor, right lower extremity): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 131 'I204DIF2GR4', bounds (0, 50), FIX
    diff_i204_3 <- fixed(2.65596); label("UPDRS item 204 (rest tremor, right lower extremity): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 132 'I204DIF3GR4', bounds (0, 50), FIX
    diff_i204_4 <- fixed(50); label("UPDRS item 204 (rest tremor, right lower extremity): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 133 'I204DIF4GR4', FIX
    # UPDRS item 205 (action or postural tremor, left hand)
    discr_i205 <- fixed(0.768156); label("UPDRS item 205 (action or postural tremor, left hand): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 134 'I205DISGR4', bounds (0, None), FIX
    diff_i205_1 <- fixed(0.122414); label("UPDRS item 205 (action or postural tremor, left hand): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 135 'I205DIF1GR4', FIX
    diff_i205_2 <- fixed(2.74); label("UPDRS item 205 (action or postural tremor, left hand): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 136 'I205DIF2GR4', bounds (0, 50), FIX
    diff_i205_3 <- fixed(2.55797); label("UPDRS item 205 (action or postural tremor, left hand): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 137 'I205DIF3GR4', bounds (0, 50), FIX
    diff_i205_4 <- fixed(50); label("UPDRS item 205 (action or postural tremor, left hand): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 138 'I205DIF4GR4', FIX
    # UPDRS item 206 (action or postural tremor, right hand)
    discr_i206 <- fixed(0.838694); label("UPDRS item 206 (action or postural tremor, right hand): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 139 'I206DISGR4', bounds (0, None), FIX
    diff_i206_1 <- fixed(0.313319); label("UPDRS item 206 (action or postural tremor, right hand): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 140 'I206DIF1GR4', FIX
    diff_i206_2 <- fixed(2.50512); label("UPDRS item 206 (action or postural tremor, right hand): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 141 'I206DIF2GR4', bounds (0, 50), FIX
    diff_i206_3 <- fixed(2.07038); label("UPDRS item 206 (action or postural tremor, right hand): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 142 'I206DIF3GR4', bounds (0, 50), FIX
    diff_i206_4 <- fixed(2.62577); label("UPDRS item 206 (action or postural tremor, right hand): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 143 'I206DIF4GR4', bounds (0, 50), FIX
    # UPDRS item 207 (rigidity, neck)
    discr_i207 <- fixed(1.0188); label("UPDRS item 207 (rigidity, neck): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 144 'I207DISGR4', FIX
    diff_i207_1 <- fixed(-0.023059); label("UPDRS item 207 (rigidity, neck): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 145 'I207DIF1GR4', FIX
    diff_i207_2 <- fixed(1.6141); label("UPDRS item 207 (rigidity, neck): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 146 'I207DIF2GR4', FIX
    diff_i207_3 <- fixed(3.01527); label("UPDRS item 207 (rigidity, neck): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 147 'I207DIF3GR4', FIX
    diff_i207_4 <- fixed(3.27526); label("UPDRS item 207 (rigidity, neck): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 148 'I207DIF4GR4', FIX
    f_lower_score_i207_cat2 <- fixed(0.839793); label("UPDRS item 207 (rigidity, neck): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 149 'I207 - FR2', bounds (0, 1), FIX
    f_lower_score_i207_cat4 <- fixed(1); label("UPDRS item 207 (rigidity, neck): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 150 'I207 - FR4', FIX
    # UPDRS item 208 (rigidity, left upper extremity)
    discr_i208 <- fixed(1.22586); label("UPDRS item 208 (rigidity, left upper extremity): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 151 'I208DISGR4', FIX
    diff_i208_1 <- fixed(-1.96464); label("UPDRS item 208 (rigidity, left upper extremity): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 152 'I208DIF1GR4', FIX
    diff_i208_2 <- fixed(1.82279); label("UPDRS item 208 (rigidity, left upper extremity): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 153 'I208DIF2GR4', FIX
    diff_i208_3 <- fixed(2.74521); label("UPDRS item 208 (rigidity, left upper extremity): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 154 'I208DIF3GR4', FIX
    diff_i208_4 <- fixed(8.80468E-06); label("UPDRS item 208 (rigidity, left upper extremity): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 155 'I208DIF4GR4', bounds (0, 50), FIX
    f_lower_score_i208_cat2 <- fixed(1); label("UPDRS item 208 (rigidity, left upper extremity): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 156 'I208 - FR2', FIX
    f_lower_score_i208_cat4 <- fixed(0.953493); label("UPDRS item 208 (rigidity, left upper extremity): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 157 'I208 - FR4', bounds (0, 1), FIX
    # UPDRS item 209 (rigidity, right upper extremity)
    discr_i209 <- fixed(1.20822); label("UPDRS item 209 (rigidity, right upper extremity): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 158 'I209DISGR4', FIX
    diff_i209_1 <- fixed(-2.12428); label("UPDRS item 209 (rigidity, right upper extremity): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 159 'I209DIF1GR4', FIX
    diff_i209_2 <- fixed(1.90608); label("UPDRS item 209 (rigidity, right upper extremity): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 160 'I209DIF2GR4', FIX
    diff_i209_3 <- fixed(3.05783); label("UPDRS item 209 (rigidity, right upper extremity): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 161 'I209DIF3GR4', FIX
    diff_i209_4 <- fixed(3.23746); label("UPDRS item 209 (rigidity, right upper extremity): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 162 'I209DIF4GR4', FIX
    f_lower_score_i209_cat2 <- fixed(0.815199); label("UPDRS item 209 (rigidity, right upper extremity): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 163 'I209 - FR2', bounds (0, 1), FIX
    f_lower_score_i209_cat4 <- fixed(1); label("UPDRS item 209 (rigidity, right upper extremity): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 164 'I209 - FR4', FIX
    # UPDRS item 210 (rigidity, left lower extremity)
    discr_i210 <- fixed(0.928848); label("UPDRS item 210 (rigidity, left lower extremity): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 165 'I210DISGR4', FIX
    diff_i210_1 <- fixed(-0.728983); label("UPDRS item 210 (rigidity, left lower extremity): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 166 'I210DIF1GR4', FIX
    diff_i210_2 <- fixed(1.65765); label("UPDRS item 210 (rigidity, left lower extremity): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 167 'I210DIF2GR4', FIX
    diff_i210_3 <- fixed(2.712); label("UPDRS item 210 (rigidity, left lower extremity): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 168 'I210DIF3GR4', FIX
    diff_i210_4 <- fixed(4.51252E-07); label("UPDRS item 210 (rigidity, left lower extremity): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 169 'I210DIF4GR4', bounds (0, 50), FIX
    f_lower_score_i210_cat2 <- fixed(1); label("UPDRS item 210 (rigidity, left lower extremity): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 170 'I210 - FR2', FIX
    f_lower_score_i210_cat4 <- fixed(0.870967); label("UPDRS item 210 (rigidity, left lower extremity): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 171 'I210 - FR4', bounds (0, 1), FIX
    # UPDRS item 211 (rigidity, right lower extremity)
    discr_i211 <- fixed(0.847223); label("UPDRS item 211 (rigidity, right lower extremity): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 172 'I211DISGR4', FIX
    diff_i211_1 <- fixed(-0.700967); label("UPDRS item 211 (rigidity, right lower extremity): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 173 'I211DIF1GR4', FIX
    diff_i211_2 <- fixed(1.93385); label("UPDRS item 211 (rigidity, right lower extremity): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 174 'I211DIF2GR4', FIX
    diff_i211_3 <- fixed(3.13601); label("UPDRS item 211 (rigidity, right lower extremity): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 175 'I211DIF3GR4', FIX
    diff_i211_4 <- fixed(5.01593); label("UPDRS item 211 (rigidity, right lower extremity): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 176 'I211DIF4GR4', FIX
    f_lower_score_i211_cat2 <- fixed(0.789817); label("UPDRS item 211 (rigidity, right lower extremity): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 177 'I211 - FR2', bounds (0, 1), FIX
    f_lower_score_i211_cat4 <- fixed(1); label("UPDRS item 211 (rigidity, right lower extremity): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 178 'I211 - FR4', FIX
    # UPDRS item 212 (finger taps, left)
    discr_i212 <- fixed(1.77344); label("UPDRS item 212 (finger taps, left): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 179 'I212DISGR4', FIX
    diff_i212_1 <- fixed(-2.11306); label("UPDRS item 212 (finger taps, left): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 180 'I212DIF1GR4', FIX
    diff_i212_2 <- fixed(1.72031); label("UPDRS item 212 (finger taps, left): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 181 'I212DIF2GR4', FIX
    diff_i212_3 <- fixed(1.64843); label("UPDRS item 212 (finger taps, left): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 182 'I212DIF3GR4', FIX
    diff_i212_4 <- fixed(2.03188); label("UPDRS item 212 (finger taps, left): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 183 'I212DIF4GR4', FIX
    f_lower_score_i212_cat2 <- fixed(0.204069); label("UPDRS item 212 (finger taps, left): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 184 'I212 - FR2', bounds (0, 1), FIX
    f_lower_score_i212_cat3 <- fixed(0.45494); label("UPDRS item 212 (finger taps, left): fraction of the latent-category-3 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 185 'I212 - FR3', bounds (0, 1), FIX
    # UPDRS item 213 (finger taps, right)
    discr_i213 <- fixed(1.78511); label("UPDRS item 213 (finger taps, right): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 186 'I213DISGR4', FIX
    diff_i213_1 <- fixed(-1.82053); label("UPDRS item 213 (finger taps, right): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 187 'I213DIF1GR4', FIX
    diff_i213_2 <- fixed(1.83348); label("UPDRS item 213 (finger taps, right): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 188 'I213DIF2GR4', FIX
    diff_i213_3 <- fixed(1.55998); label("UPDRS item 213 (finger taps, right): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 189 'I213DIF3GR4', FIX
    diff_i213_4 <- fixed(2.06541); label("UPDRS item 213 (finger taps, right): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 190 'I213DIF4GR4', FIX
    f_lower_score_i213_cat2 <- fixed(0.0996191); label("UPDRS item 213 (finger taps, right): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 191 'I213 - FR2', bounds (0, 1), FIX
    f_lower_score_i213_cat3 <- fixed(0.412768); label("UPDRS item 213 (finger taps, right): fraction of the latent-category-3 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 192 'I213 - FR3', bounds (0, 1), FIX
    # UPDRS item 214 (hand movements, left)
    discr_i214 <- fixed(1.74286); label("UPDRS item 214 (hand movements, left): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 193 'I214DISGR4', FIX
    diff_i214_1 <- fixed(-1.74416); label("UPDRS item 214 (hand movements, left): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 194 'I214DIF1GR4', FIX
    diff_i214_2 <- fixed(1.71019); label("UPDRS item 214 (hand movements, left): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 195 'I214DIF2GR4', FIX
    diff_i214_3 <- fixed(1.69005); label("UPDRS item 214 (hand movements, left): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 196 'I214DIF3GR4', FIX
    diff_i214_4 <- fixed(50); label("UPDRS item 214 (hand movements, left): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 197 'I214DIF4GR4', FIX
    f_lower_score_i214_cat2 <- fixed(0.232096); label("UPDRS item 214 (hand movements, left): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 198 'I214 - FR2', bounds (0, 1), FIX
    f_lower_score_i214_cat3 <- fixed(0.523686); label("UPDRS item 214 (hand movements, left): fraction of the latent-category-3 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 199 'I214 - FR3', bounds (0, 1), FIX
    # UPDRS item 215 (hand movements, right)
    discr_i215 <- fixed(1.8687); label("UPDRS item 215 (hand movements, right): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 200 'I215DISGR4', FIX
    diff_i215_1 <- fixed(-1.27143); label("UPDRS item 215 (hand movements, right): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 201 'I215DIF1GR4', FIX
    diff_i215_2 <- fixed(1.71903); label("UPDRS item 215 (hand movements, right): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 202 'I215DIF2GR4', FIX
    diff_i215_3 <- fixed(1.50844); label("UPDRS item 215 (hand movements, right): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 203 'I215DIF3GR4', FIX
    diff_i215_4 <- fixed(50); label("UPDRS item 215 (hand movements, right): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 204 'I215DIF4GR4', FIX
    f_lower_score_i215_cat2 <- fixed(0.0660135); label("UPDRS item 215 (hand movements, right): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 205 'I215 - FR2', bounds (0, 1), FIX
    f_lower_score_i215_cat3 <- fixed(0.554531); label("UPDRS item 215 (hand movements, right): fraction of the latent-category-3 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 206 'I215 - FR3', bounds (0, 1), FIX
    # UPDRS item 216 (rapid alternating movements of hands, left)
    discr_i216 <- fixed(1.74941); label("UPDRS item 216 (rapid alternating movements of hands, left): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 207 'I216DISGR4', FIX
    diff_i216_1 <- fixed(-1.55253); label("UPDRS item 216 (rapid alternating movements of hands, left): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 208 'I216DIF1GR4', FIX
    diff_i216_2 <- fixed(1.60473); label("UPDRS item 216 (rapid alternating movements of hands, left): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 209 'I216DIF2GR4', FIX
    diff_i216_3 <- fixed(1.5204); label("UPDRS item 216 (rapid alternating movements of hands, left): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 210 'I216DIF3GR4', FIX
    diff_i216_4 <- fixed(1.94249); label("UPDRS item 216 (rapid alternating movements of hands, left): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 211 'I216DIF4GR4', FIX
    f_lower_score_i216_cat2 <- fixed(0.228738); label("UPDRS item 216 (rapid alternating movements of hands, left): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 212 'I216 - FR2', bounds (0, 1), FIX
    f_lower_score_i216_cat3 <- fixed(0.440191); label("UPDRS item 216 (rapid alternating movements of hands, left): fraction of the latent-category-3 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 213 'I216 - FR3', bounds (0, 1), FIX
    # UPDRS item 217 (rapid alternating movements of hands, right)
    discr_i217 <- fixed(1.56146); label("UPDRS item 217 (rapid alternating movements of hands, right): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 214 'I217DISGR4', FIX
    diff_i217_1 <- fixed(-1.30857); label("UPDRS item 217 (rapid alternating movements of hands, right): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 215 'I217DIF1GR4', FIX
    diff_i217_2 <- fixed(1.84053); label("UPDRS item 217 (rapid alternating movements of hands, right): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 216 'I217DIF2GR4', FIX
    diff_i217_3 <- fixed(1.83978); label("UPDRS item 217 (rapid alternating movements of hands, right): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 217 'I217DIF3GR4', FIX
    diff_i217_4 <- fixed(2.09752); label("UPDRS item 217 (rapid alternating movements of hands, right): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 218 'I217DIF4GR4', FIX
    f_lower_score_i217_cat2 <- fixed(0.085318); label("UPDRS item 217 (rapid alternating movements of hands, right): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 219 'I217 - FR2', bounds (0, 1), FIX
    f_lower_score_i217_cat3 <- fixed(0.281307); label("UPDRS item 217 (rapid alternating movements of hands, right): fraction of the latent-category-3 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 220 'I217 - FR3', bounds (0, 1), FIX
    # UPDRS item 218 (leg agility, left)
    discr_i218 <- fixed(1.2669); label("UPDRS item 218 (leg agility, left): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 221 'I218DISGR4', FIX
    diff_i218_1 <- fixed(-0.965298); label("UPDRS item 218 (leg agility, left): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 222 'I218DIF1GR4', FIX
    diff_i218_2 <- fixed(1.88115); label("UPDRS item 218 (leg agility, left): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 223 'I218DIF2GR4', FIX
    diff_i218_3 <- fixed(2.07974); label("UPDRS item 218 (leg agility, left): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 224 'I218DIF3GR4', FIX
    diff_i218_4 <- fixed(3.37931); label("UPDRS item 218 (leg agility, left): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 225 'I218DIF4GR4', FIX
    f_lower_score_i218_cat2 <- fixed(3.40241E-05); label("UPDRS item 218 (leg agility, left): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 226 'I218 - FR2', bounds (0, 1), FIX
    f_lower_score_i218_cat3 <- fixed(4.56409E-05); label("UPDRS item 218 (leg agility, left): fraction of the latent-category-3 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 227 'I218 - FR3', bounds (0, 1), FIX
    # UPDRS item 219 (leg agility, right)
    discr_i219 <- fixed(1.01247); label("UPDRS item 219 (leg agility, right): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 228 'I219DISGR4', FIX
    diff_i219_1 <- fixed(-0.432787); label("UPDRS item 219 (leg agility, right): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 229 'I219DIF1GR4', FIX
    diff_i219_2 <- fixed(2.50412); label("UPDRS item 219 (leg agility, right): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 230 'I219DIF2GR4', FIX
    diff_i219_3 <- fixed(2.41378); label("UPDRS item 219 (leg agility, right): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 231 'I219DIF3GR4', FIX
    diff_i219_4 <- fixed(2.09224); label("UPDRS item 219 (leg agility, right): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 232 'I219DIF4GR4', bounds (0, 50), FIX
    f_lower_score_i219_cat2 <- fixed(0); label("UPDRS item 219 (leg agility, right): fraction of the latent-category-2 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 233 'I219 - FR2', FIX
    f_lower_score_i219_cat3 <- fixed(0); label("UPDRS item 219 (leg agility, right): fraction of the latent-category-3 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 234 'I219 - FR3', FIX
    # UPDRS item 27 (arising from chair)
    discr_i27 <- fixed(1.12653); label("UPDRS item 27 (arising from chair): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 235 'I27DISGR4', FIX
    diff_i27_1 <- fixed(1.87872); label("UPDRS item 27 (arising from chair): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 236 'I27DIF1GR4', FIX
    diff_i27_2 <- fixed(2.01436); label("UPDRS item 27 (arising from chair): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 237 'I27DIF2GR4', FIX
    diff_i27_3 <- fixed(1.39345); label("UPDRS item 27 (arising from chair): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 238 'I27DIF3GR4', FIX
    diff_i27_4 <- fixed(1.45273); label("UPDRS item 27 (arising from chair): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 239 'I27DIF4GR4', bounds (0, 50), FIX
    # UPDRS item 28 (posture)
    discr_i28 <- fixed(1.2741); label("UPDRS item 28 (posture): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 240 'I28DISGR4', FIX
    diff_i28_1 <- fixed(-0.267655); label("UPDRS item 28 (posture): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 241 'I28DIF1GR4', FIX
    diff_i28_2 <- fixed(2.3296); label("UPDRS item 28 (posture): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 242 'I28DIF2GR4', FIX
    diff_i28_3 <- fixed(2.183); label("UPDRS item 28 (posture): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 243 'I28DIF3GR4', FIX
    diff_i28_4 <- fixed(2.38394); label("UPDRS item 28 (posture): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 244 'I28DIF4GR4', FIX
    f_lower_score_i28_cat4 <- fixed(0.916666); label("UPDRS item 28 (posture): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 245 'I28 - FR4', bounds (0, 1), FIX
    # UPDRS item 29 (gait)
    discr_i29 <- fixed(0.921066); label("UPDRS item 29 (gait): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 246 'I29DISGR4', FIX
    diff_i29_1 <- fixed(-0.530405); label("UPDRS item 29 (gait): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 247 'I29DIF1GR4', FIX
    diff_i29_2 <- fixed(3.9975); label("UPDRS item 29 (gait): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 248 'I29DIF2GR4', FIX
    diff_i29_3 <- fixed(2.53708); label("UPDRS item 29 (gait): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 249 'I29DIF3GR4', FIX
    diff_i29_4 <- fixed(2.35565); label("UPDRS item 29 (gait): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 250 'I29DIF4GR4', bounds (0, 50), FIX
    f_lower_score_i29_cat4 <- fixed(0); label("UPDRS item 29 (gait): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 251 'I29 - FR4', FIX
    # UPDRS item 30 (postural stability)
    discr_i30 <- fixed(0.796367); label("UPDRS item 30 (postural stability): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 252 'I30DISGR4', FIX
    diff_i30_1 <- fixed(3.21117); label("UPDRS item 30 (postural stability): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 253 'I30DIF1GR4', FIX
    diff_i30_2 <- fixed(1.6323); label("UPDRS item 30 (postural stability): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 254 'I30DIF2GR4', FIX
    diff_i30_3 <- fixed(1.00485); label("UPDRS item 30 (postural stability): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 255 'I30DIF3GR4', FIX
    diff_i30_4 <- fixed(3.00596); label("UPDRS item 30 (postural stability): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 256 'I30DIF4GR4', bounds (0, 50), FIX
    f_lower_score_i30_cat4 <- fixed(0.928572); label("UPDRS item 30 (postural stability): fraction of the latent-category-4 probability assigned to the lower of the two UPDRS scores it maps onto (fraction)") # Supplement IRM code $THETA 257 'I30 - FR4', bounds (0, 1), FIX
    # UPDRS item 31 (body bradykinesia and hypokinesia)
    discr_i31 <- fixed(1.81744); label("UPDRS item 31 (body bradykinesia and hypokinesia): discrimination of the graded-response item characteristic curve (unitless)") # Supplement IRM code $THETA 258 'I31DISGR4', FIX
    diff_i31_1 <- fixed(-1.47475); label("UPDRS item 31 (body bradykinesia and hypokinesia): difficulty threshold for score >= 1 on the latent scale (unitless)") # Supplement IRM code $THETA 259 'I31DIF1GR4', FIX
    diff_i31_2 <- fixed(1.88148); label("UPDRS item 31 (body bradykinesia and hypokinesia): increment from difficulty threshold 1 to 2 (unitless)") # Supplement IRM code $THETA 260 'I31DIF2GR4', FIX
    diff_i31_3 <- fixed(1.81987); label("UPDRS item 31 (body bradykinesia and hypokinesia): increment from difficulty threshold 2 to 3 (unitless)") # Supplement IRM code $THETA 261 'I31DIF3GR4', FIX
    diff_i31_4 <- fixed(3.58311); label("UPDRS item 31 (body bradykinesia and hypokinesia): increment from difficulty threshold 3 to 4 (unitless)") # Supplement IRM code $THETA 262 'I31DIF4GR4', FIX

    # ---- Early-stage (EASE-PD Monotherapy) latent baselines, fixed ----
    rbase_severity_prs <- fixed(0.535086)
    label("Latent severity baseline, patient-reported items, early-PD study (unitless)") # Supplement IRM code $THETA 263 'PRS - PSI mean for 168', FIX
    rbase_severity_ndrs <- fixed(0.219256)
    label("Latent severity baseline, clinician-assessed non-sided items, early-PD study (unitless)") # Supplement IRM code $THETA 264 'NDRS - PSI mean for 168', FIX
    rbase_severity_drs <- fixed(0.357909)
    label("Latent severity baseline, clinician-assessed sided items on the more-disabled side, early-PD study (unitless)") # Supplement IRM code $THETA 265 'DRS - PSI mean for 168', FIX
    ldpsi_side <- fixed(log(1.95523))
    label("Log decrease in sided-item latent severity on the less-disabled side (unitless)") # Supplement IRM code $THETA 266 'decrease in psi for being the unaffected side for 168' = (0, 1.95523) FIX; applied in both studies

    # ---- Estimated parameters (Supplement Table S2, final estimates) ----
    prob_right_side_worse <- 0.558
    label("Probability that the right side is the more disabled side at baseline (fraction)") # Table S2 THETA 267 = 0.558 (RSE 5.2%); $MIX P(1)
    dpsi_prs_adv <- 0.671
    label("Shift of the patient-reported latent baseline in the advanced-PD study (unitless)") # Table S2 THETA 268 = 0.671 (RSE 11%)
    dpsi_ndrs_adv <- 1.36
    label("Shift of the clinician-assessed non-sided latent baseline in the advanced-PD study (unitless)") # Table S2 THETA 269 = 1.36 (RSE 6.5%)
    dpsi_drss_adv <- 0.311
    label("Shift of the sided latent baseline on the more-disabled side in the advanced-PD study (unitless)") # Table S2 THETA 270 = 0.311 (RSE 22%)
    dpsi_drsd_adv <- 1.20
    label("Shift of the sided latent baseline on the less-disabled side in the advanced-PD study (unitless)") # Table S2 THETA 271 = 1.20 (RSE 6.3%)
    emax_placebo_prs <- -0.167
    label("Placebo shift of the patient-reported latent severity at full onset (unitless)") # Table S2 THETA 272 = -0.167 (RSE 24%)
    emax_placebo_ndrs <- -0.172
    label("Placebo shift of the clinician-assessed non-sided latent severity at full onset (unitless)") # Table S2 THETA 273 = -0.172 (RSE 25%)
    emax_placebo_drss <- -0.300
    label("Placebo shift of the sided latent severity, more-disabled side, at full onset (unitless)") # Table S2 THETA 274 = -0.300 (RSE 15%)
    emax_placebo_drsd <- -0.0591
    label("Placebo shift of the sided latent severity, less-disabled side, at full onset (unitless)") # Table S2 THETA 275 = -0.0591 (RSE 73%)
    lkplacebo_prs <- log(0.150)
    label("Log onset rate of the placebo and drug shifts, patient-reported latent severity (1/week)") # Table S2 THETA 276 = 0.150 (RSE 18%)
    lkplacebo_ndrs <- log(0.299)
    label("Log onset rate of the placebo and drug shifts, non-sided latent severity (1/week)") # Table S2 THETA 277 = 0.299 (RSE 22%)
    lkplacebo_drss <- log(0.224)
    label("Log onset rate of the placebo and drug shifts, sided latent severity on the more-disabled side (1/week)") # Table S2 THETA 278 = 0.224 (RSE 17%)
    lkplacebo_drsd <- log(0.274)
    label("Log onset rate of the placebo and drug shifts, sided latent severity on the less-disabled side (1/week)") # Table S2 THETA 279 = 0.274 (RSE 21%)
    drug_psi <- -0.539
    label("Symptomatic ropinirole shift of each latent severity at full onset (unitless)") # Table S2 THETA 280 'Symptomatic drug effect' = -0.539 (RSE 7.0%)
    fdrug_ndrs <- fixed(1)
    label("Ratio of the ropinirole shift on the non-sided latent severity to drug_psi (fraction)") # Supplement IRM code $THETA 281 'SYDE - NDRS' = 1 FIX
    fdrug_drss <- fixed(1)
    label("Ratio of the ropinirole shift on the more-disabled-side latent severity to drug_psi (fraction)") # Supplement IRM code $THETA 282 'SYDE - DRSS' = 1 FIX
    fdrug_drsd <- fixed(1)
    label("Ratio of the ropinirole shift on the less-disabled-side latent severity to drug_psi (fraction)") # Supplement IRM code $THETA 283 'SYDE - DRSD' = 1 FIX

    # ---- Between-subject variability ----
    # Early-PD study, fixed (Supplement IRM code $OMEGA FIX BLOCK(3), ETA 1-3).
    etarbase_severity_prs + etarbase_severity_ndrs + etarbase_severity_drs ~ fix(0.772954, 0.765836, 1.23394, 0.546159, 0.79182, 0.810719)
    # Advanced-PD study (ETA 4-6), Table S2: SDs 1.38 (RSE 3.9%), 1.63
    # (3.7%), 1.22 (3.8%); correlations 0.790 (PRS-NDRS), 0.639 (PRS-DRS),
    # 0.755 (NDRS-DRS). Variances 1.9044, 2.6569, 1.4884; covariances
    # 0.790 * 1.38 * 1.63 = 1.776966, 0.639 * 1.38 * 1.22 = 1.075824,
    # 0.755 * 1.63 * 1.22 = 1.501373.
    etadpsi_prs_adv + etadpsi_ndrs_adv + etadpsi_drss_adv ~ c(1.9044, 1.776966, 2.6569, 1.075824, 1.501373, 1.4884)
    # ETA 7 on THETA 266: Table S2 OMEGA(7,7) 'Coefficient of variation of
    # decrease in disease severity for being the unaffected side' = 0.323
    # (RSE 5.5%), taken as the eta SD; variance 0.323^2 = 0.104329.
    etaldpsi_side ~ 0.104329
  })

  model({
    kplacebo_prs <- exp(lkplacebo_prs)
    kplacebo_ndrs <- exp(lkplacebo_ndrs)
    kplacebo_drss <- exp(lkplacebo_drss)
    kplacebo_drsd <- exp(lkplacebo_drsd)
    dpsi_side <- exp(ldpsi_side + etaldpsi_side)

    # Code: EFFSYPRS = THETA(280) IF(TMT.EQ.1.AND.TIME.GT.0); the non-sided
    # and sided effects are EFFSYPRS * THETA(281..283).
    ondrug <- ON_TREATMENT * (t > 0)
    eff_prs <- drug_psi * ondrug
    eff_ndrs <- eff_prs * fdrug_ndrs
    eff_drss <- eff_prs * fdrug_drss
    eff_drsd <- eff_prs * fdrug_drsd

    # Latent severities (code 'Hidden variable model'). Early-PD study:
    # baseline only; advanced-PD study: baseline + shift + (placebo +
    # drug) * (1 - exp(-k * t)) (Chen 2021 Eq 4).
    # Individual baselines, written as theta + eta so the etas are
    # mu-referenced: the early-PD etas on the fixed early baselines, the
    # advanced-PD etas on the advanced-PD shifts (psi0 + shift + eta is the
    # code's THETA(263) + ETA(4) + THETA(268), and so on). The sided-item eta
    # ETA(6) is shared by both sides, so the less-disabled side reuses it.
    base_prs_early <- rbase_severity_prs + etarbase_severity_prs
    base_ndrs_early <- rbase_severity_ndrs + etarbase_severity_ndrs
    base_drs_early <- rbase_severity_drs + etarbase_severity_drs
    shift_prs <- dpsi_prs_adv + etadpsi_prs_adv
    shift_ndrs <- dpsi_ndrs_adv + etadpsi_ndrs_adv
    shift_drss <- dpsi_drss_adv + etadpsi_drss_adv
    shift_drsd <- shift_drss - dpsi_drss_adv + dpsi_drsd_adv

    early <- STUDY_EASE_PD_MONO
    psi_prs <- early * base_prs_early +
      (1 - early) * (rbase_severity_prs + shift_prs + (emax_placebo_prs + eff_prs) * (1 - exp(-kplacebo_prs * t)))
    psi_ndrs <- early * base_ndrs_early +
      (1 - early) * (rbase_severity_ndrs + shift_ndrs + (emax_placebo_ndrs + eff_ndrs) * (1 - exp(-kplacebo_ndrs * t)))
    psi_drss <- early * base_drs_early +
      (1 - early) * (rbase_severity_drs + shift_drss + (emax_placebo_drss + eff_drss) * (1 - exp(-kplacebo_drss * t)))
    psi_drsd <- early * (base_drs_early - dpsi_side) +
      (1 - early) * (rbase_severity_drs + shift_drsd - dpsi_side + (emax_placebo_drsd + eff_drsd) * (1 - exp(-kplacebo_drsd * t)))

    # Mixture ($MIX): class 1 (probability THETA(267)) has the right side
    # more disabled (LEFTBAD = 0), class 2 the left side (LEFTBAD = 1).
    leftworse <- mix(0, prob_right_side_worse, 1)

    # Item groups (code PATITEMS, NDEXITEMS, LEFTITEMS).
    grp_prs <- (ITEM_UPDRS >= 1) * (ITEM_UPDRS <= 17)
    grp_ndrs <- (ITEM_UPDRS == 18) + (ITEM_UPDRS == 19) + (ITEM_UPDRS == 200) +
      (ITEM_UPDRS == 207) + (ITEM_UPDRS >= 27) * (ITEM_UPDRS <= 31)
    left_item <- (ITEM_UPDRS == 201) + (ITEM_UPDRS == 203) + (ITEM_UPDRS == 205) +
      (ITEM_UPDRS == 208) + (ITEM_UPDRS == 210) + (ITEM_UPDRS == 212) +
      (ITEM_UPDRS == 214) + (ITEM_UPDRS == 216) + (ITEM_UPDRS == 218)
    right_item <- (ITEM_UPDRS == 202) + (ITEM_UPDRS == 204) + (ITEM_UPDRS == 206) +
      (ITEM_UPDRS == 209) + (ITEM_UPDRS == 211) + (ITEM_UPDRS == 213) +
      (ITEM_UPDRS == 215) + (ITEM_UPDRS == 217) + (ITEM_UPDRS == 219)
    same_side <- left_item * leftworse + right_item * (1 - leftworse)
    other_side <- left_item * (1 - leftworse) + right_item * leftworse
    psi <- grp_prs * psi_prs + grp_ndrs * psi_ndrs + same_side * psi_drss + other_side * psi_drsd

    # Item characteristic curve of the row's item (code item blocks).
    discr <- 0
    diffc1 <- 0
    diffc2 <- 0
    diffc3 <- 0
    diffc4 <- 0
    if (ITEM_UPDRS == 1) {
      discr <- discr_i1
      diffc1 <- diff_i1_1
      diffc2 <- diff_i1_1 + diff_i1_2
      diffc3 <- diff_i1_1 + diff_i1_2 + diff_i1_3
      diffc4 <- diff_i1_1 + diff_i1_2 + diff_i1_3 + diff_i1_4
    }
    if (ITEM_UPDRS == 2) {
      discr <- discr_i2
      diffc1 <- diff_i2_1
      diffc2 <- diff_i2_1 + diff_i2_2
      diffc3 <- diff_i2_1 + diff_i2_2 + diff_i2_3
      diffc4 <- diff_i2_1 + diff_i2_2 + diff_i2_3 + diff_i2_4
    }
    if (ITEM_UPDRS == 3) {
      discr <- discr_i3
      diffc1 <- diff_i3_1
      diffc2 <- diff_i3_1 + diff_i3_2
      diffc3 <- diff_i3_1 + diff_i3_2 + diff_i3_3
      diffc4 <- diff_i3_1 + diff_i3_2 + diff_i3_3 + diff_i3_4
    }
    if (ITEM_UPDRS == 4) {
      discr <- discr_i4
      diffc1 <- diff_i4_1
      diffc2 <- diff_i4_1 + diff_i4_2
      diffc3 <- diff_i4_1 + diff_i4_2 + diff_i4_3
      diffc4 <- diff_i4_1 + diff_i4_2 + diff_i4_3 + diff_i4_4
    }
    if (ITEM_UPDRS == 5) {
      discr <- discr_i5
      diffc1 <- diff_i5_1
      diffc2 <- diff_i5_1 + diff_i5_2
      diffc3 <- diff_i5_1 + diff_i5_2 + diff_i5_3
      diffc4 <- diff_i5_1 + diff_i5_2 + diff_i5_3 + diff_i5_4
    }
    if (ITEM_UPDRS == 6) {
      discr <- discr_i6
      diffc1 <- diff_i6_1
      diffc2 <- diff_i6_1 + diff_i6_2
      diffc3 <- diff_i6_1 + diff_i6_2 + diff_i6_3
      diffc4 <- diff_i6_1 + diff_i6_2 + diff_i6_3 + diff_i6_4
    }
    if (ITEM_UPDRS == 7) {
      discr <- discr_i7
      diffc1 <- diff_i7_1
      diffc2 <- diff_i7_1 + diff_i7_2
      diffc3 <- diff_i7_1 + diff_i7_2 + diff_i7_3
      diffc4 <- diff_i7_1 + diff_i7_2 + diff_i7_3 + diff_i7_4
    }
    if (ITEM_UPDRS == 8) {
      discr <- discr_i8
      diffc1 <- diff_i8_1
      diffc2 <- diff_i8_1 + diff_i8_2
      diffc3 <- diff_i8_1 + diff_i8_2 + diff_i8_3
      diffc4 <- diff_i8_1 + diff_i8_2 + diff_i8_3 + diff_i8_4
    }
    if (ITEM_UPDRS == 9) {
      discr <- discr_i9
      diffc1 <- diff_i9_1
      diffc2 <- diff_i9_1 + diff_i9_2
      diffc3 <- diff_i9_1 + diff_i9_2 + diff_i9_3
      diffc4 <- diff_i9_1 + diff_i9_2 + diff_i9_3 + diff_i9_4
    }
    if (ITEM_UPDRS == 10) {
      discr <- discr_i10
      diffc1 <- diff_i10_1
      diffc2 <- diff_i10_1 + diff_i10_2
      diffc3 <- diff_i10_1 + diff_i10_2 + diff_i10_3
      diffc4 <- diff_i10_1 + diff_i10_2 + diff_i10_3 + diff_i10_4
    }
    if (ITEM_UPDRS == 11) {
      discr <- discr_i11
      diffc1 <- diff_i11_1
      diffc2 <- diff_i11_1 + diff_i11_2
      diffc3 <- diff_i11_1 + diff_i11_2 + diff_i11_3
      diffc4 <- diff_i11_1 + diff_i11_2 + diff_i11_3 + diff_i11_4
    }
    if (ITEM_UPDRS == 12) {
      discr <- discr_i12
      diffc1 <- diff_i12_1
      diffc2 <- diff_i12_1 + diff_i12_2
      diffc3 <- diff_i12_1 + diff_i12_2 + diff_i12_3
      diffc4 <- diff_i12_1 + diff_i12_2 + diff_i12_3 + diff_i12_4
    }
    if (ITEM_UPDRS == 13) {
      discr <- discr_i13
      diffc1 <- diff_i13_1
      diffc2 <- diff_i13_1 + diff_i13_2
      diffc3 <- diff_i13_1 + diff_i13_2 + diff_i13_3
      diffc4 <- diff_i13_1 + diff_i13_2 + diff_i13_3 + diff_i13_4
    }
    if (ITEM_UPDRS == 14) {
      discr <- discr_i14
      diffc1 <- diff_i14_1
      diffc2 <- diff_i14_1 + diff_i14_2
      diffc3 <- diff_i14_1 + diff_i14_2 + diff_i14_3
      diffc4 <- diff_i14_1 + diff_i14_2 + diff_i14_3 + diff_i14_4
    }
    if (ITEM_UPDRS == 15) {
      discr <- discr_i15
      diffc1 <- diff_i15_1
      diffc2 <- diff_i15_1 + diff_i15_2
      diffc3 <- diff_i15_1 + diff_i15_2 + diff_i15_3
      diffc4 <- diff_i15_1 + diff_i15_2 + diff_i15_3 + diff_i15_4
    }
    if (ITEM_UPDRS == 16) {
      discr <- discr_i16
      diffc1 <- diff_i16_1
      diffc2 <- diff_i16_1 + diff_i16_2
      diffc3 <- diff_i16_1 + diff_i16_2 + diff_i16_3
      diffc4 <- diff_i16_1 + diff_i16_2 + diff_i16_3 + diff_i16_4
    }
    if (ITEM_UPDRS == 17) {
      discr <- discr_i17
      diffc1 <- diff_i17_1
      diffc2 <- diff_i17_1 + diff_i17_2
      diffc3 <- diff_i17_1 + diff_i17_2 + diff_i17_3
      diffc4 <- diff_i17_1 + diff_i17_2 + diff_i17_3 + diff_i17_4
    }
    if (ITEM_UPDRS == 18) {
      discr <- discr_i18
      diffc1 <- diff_i18_1
      diffc2 <- diff_i18_1 + diff_i18_2
      diffc3 <- diff_i18_1 + diff_i18_2 + diff_i18_3
      diffc4 <- diff_i18_1 + diff_i18_2 + diff_i18_3 + diff_i18_4
    }
    if (ITEM_UPDRS == 19) {
      discr <- discr_i19
      diffc1 <- diff_i19_1
      diffc2 <- diff_i19_1 + diff_i19_2
      diffc3 <- diff_i19_1 + diff_i19_2 + diff_i19_3
      diffc4 <- diff_i19_1 + diff_i19_2 + diff_i19_3 + diff_i19_4
    }
    if (ITEM_UPDRS == 200) {
      discr <- discr_i200
      diffc1 <- diff_i200_1
      diffc2 <- diff_i200_1 + diff_i200_2
      diffc3 <- diff_i200_1 + diff_i200_2 + diff_i200_3
      diffc4 <- diff_i200_1 + diff_i200_2 + diff_i200_3 + diff_i200_4
    }
    if (ITEM_UPDRS == 201) {
      discr <- discr_i201
      diffc1 <- diff_i201_1
      diffc2 <- diff_i201_1 + diff_i201_2
      diffc3 <- diff_i201_1 + diff_i201_2 + diff_i201_3
      diffc4 <- diff_i201_1 + diff_i201_2 + diff_i201_3 + diff_i201_4
    }
    if (ITEM_UPDRS == 202) {
      discr <- discr_i202
      diffc1 <- diff_i202_1
      diffc2 <- diff_i202_1 + diff_i202_2
      diffc3 <- diff_i202_1 + diff_i202_2 + diff_i202_3
      diffc4 <- diff_i202_1 + diff_i202_2 + diff_i202_3 + diff_i202_4
    }
    if (ITEM_UPDRS == 203) {
      discr <- discr_i203
      diffc1 <- diff_i203_1
      diffc2 <- diff_i203_1 + diff_i203_2
      diffc3 <- diff_i203_1 + diff_i203_2 + diff_i203_3
      diffc4 <- diff_i203_1 + diff_i203_2 + diff_i203_3 + diff_i203_4
    }
    if (ITEM_UPDRS == 204) {
      discr <- discr_i204
      diffc1 <- diff_i204_1
      diffc2 <- diff_i204_1 + diff_i204_2
      diffc3 <- diff_i204_1 + diff_i204_2 + diff_i204_3
      diffc4 <- diff_i204_1 + diff_i204_2 + diff_i204_3 + diff_i204_4
    }
    if (ITEM_UPDRS == 205) {
      discr <- discr_i205
      diffc1 <- diff_i205_1
      diffc2 <- diff_i205_1 + diff_i205_2
      diffc3 <- diff_i205_1 + diff_i205_2 + diff_i205_3
      diffc4 <- diff_i205_1 + diff_i205_2 + diff_i205_3 + diff_i205_4
    }
    if (ITEM_UPDRS == 206) {
      discr <- discr_i206
      diffc1 <- diff_i206_1
      diffc2 <- diff_i206_1 + diff_i206_2
      diffc3 <- diff_i206_1 + diff_i206_2 + diff_i206_3
      diffc4 <- diff_i206_1 + diff_i206_2 + diff_i206_3 + diff_i206_4
    }
    if (ITEM_UPDRS == 207) {
      discr <- discr_i207
      diffc1 <- diff_i207_1
      diffc2 <- diff_i207_1 + diff_i207_2
      diffc3 <- diff_i207_1 + diff_i207_2 + diff_i207_3
      diffc4 <- diff_i207_1 + diff_i207_2 + diff_i207_3 + diff_i207_4
    }
    if (ITEM_UPDRS == 208) {
      discr <- discr_i208
      diffc1 <- diff_i208_1
      diffc2 <- diff_i208_1 + diff_i208_2
      diffc3 <- diff_i208_1 + diff_i208_2 + diff_i208_3
      diffc4 <- diff_i208_1 + diff_i208_2 + diff_i208_3 + diff_i208_4
    }
    if (ITEM_UPDRS == 209) {
      discr <- discr_i209
      diffc1 <- diff_i209_1
      diffc2 <- diff_i209_1 + diff_i209_2
      diffc3 <- diff_i209_1 + diff_i209_2 + diff_i209_3
      diffc4 <- diff_i209_1 + diff_i209_2 + diff_i209_3 + diff_i209_4
    }
    if (ITEM_UPDRS == 210) {
      discr <- discr_i210
      diffc1 <- diff_i210_1
      diffc2 <- diff_i210_1 + diff_i210_2
      diffc3 <- diff_i210_1 + diff_i210_2 + diff_i210_3
      diffc4 <- diff_i210_1 + diff_i210_2 + diff_i210_3 + diff_i210_4
    }
    if (ITEM_UPDRS == 211) {
      discr <- discr_i211
      diffc1 <- diff_i211_1
      diffc2 <- diff_i211_1 + diff_i211_2
      diffc3 <- diff_i211_1 + diff_i211_2 + diff_i211_3
      diffc4 <- diff_i211_1 + diff_i211_2 + diff_i211_3 + diff_i211_4
    }
    if (ITEM_UPDRS == 212) {
      discr <- discr_i212
      diffc1 <- diff_i212_1
      diffc2 <- diff_i212_1 + diff_i212_2
      diffc3 <- diff_i212_1 + diff_i212_2 + diff_i212_3
      diffc4 <- diff_i212_1 + diff_i212_2 + diff_i212_3 + diff_i212_4
    }
    if (ITEM_UPDRS == 213) {
      discr <- discr_i213
      diffc1 <- diff_i213_1
      diffc2 <- diff_i213_1 + diff_i213_2
      diffc3 <- diff_i213_1 + diff_i213_2 + diff_i213_3
      diffc4 <- diff_i213_1 + diff_i213_2 + diff_i213_3 + diff_i213_4
    }
    if (ITEM_UPDRS == 214) {
      discr <- discr_i214
      diffc1 <- diff_i214_1
      diffc2 <- diff_i214_1 + diff_i214_2
      diffc3 <- diff_i214_1 + diff_i214_2 + diff_i214_3
      diffc4 <- diff_i214_1 + diff_i214_2 + diff_i214_3 + diff_i214_4
    }
    if (ITEM_UPDRS == 215) {
      discr <- discr_i215
      diffc1 <- diff_i215_1
      diffc2 <- diff_i215_1 + diff_i215_2
      diffc3 <- diff_i215_1 + diff_i215_2 + diff_i215_3
      diffc4 <- diff_i215_1 + diff_i215_2 + diff_i215_3 + diff_i215_4
    }
    if (ITEM_UPDRS == 216) {
      discr <- discr_i216
      diffc1 <- diff_i216_1
      diffc2 <- diff_i216_1 + diff_i216_2
      diffc3 <- diff_i216_1 + diff_i216_2 + diff_i216_3
      diffc4 <- diff_i216_1 + diff_i216_2 + diff_i216_3 + diff_i216_4
    }
    if (ITEM_UPDRS == 217) {
      discr <- discr_i217
      diffc1 <- diff_i217_1
      diffc2 <- diff_i217_1 + diff_i217_2
      diffc3 <- diff_i217_1 + diff_i217_2 + diff_i217_3
      diffc4 <- diff_i217_1 + diff_i217_2 + diff_i217_3 + diff_i217_4
    }
    if (ITEM_UPDRS == 218) {
      discr <- discr_i218
      diffc1 <- diff_i218_1
      diffc2 <- diff_i218_1 + diff_i218_2
      diffc3 <- diff_i218_1 + diff_i218_2 + diff_i218_3
      diffc4 <- diff_i218_1 + diff_i218_2 + diff_i218_3 + diff_i218_4
    }
    if (ITEM_UPDRS == 219) {
      discr <- discr_i219
      diffc1 <- diff_i219_1
      diffc2 <- diff_i219_1 + diff_i219_2
      diffc3 <- diff_i219_1 + diff_i219_2 + diff_i219_3
      diffc4 <- diff_i219_1 + diff_i219_2 + diff_i219_3 + diff_i219_4
    }
    if (ITEM_UPDRS == 27) {
      discr <- discr_i27
      diffc1 <- diff_i27_1
      diffc2 <- diff_i27_1 + diff_i27_2
      diffc3 <- diff_i27_1 + diff_i27_2 + diff_i27_3
      diffc4 <- diff_i27_1 + diff_i27_2 + diff_i27_3 + diff_i27_4
    }
    if (ITEM_UPDRS == 28) {
      discr <- discr_i28
      diffc1 <- diff_i28_1
      diffc2 <- diff_i28_1 + diff_i28_2
      diffc3 <- diff_i28_1 + diff_i28_2 + diff_i28_3
      diffc4 <- diff_i28_1 + diff_i28_2 + diff_i28_3 + diff_i28_4
    }
    if (ITEM_UPDRS == 29) {
      discr <- discr_i29
      diffc1 <- diff_i29_1
      diffc2 <- diff_i29_1 + diff_i29_2
      diffc3 <- diff_i29_1 + diff_i29_2 + diff_i29_3
      diffc4 <- diff_i29_1 + diff_i29_2 + diff_i29_3 + diff_i29_4
    }
    if (ITEM_UPDRS == 30) {
      discr <- discr_i30
      diffc1 <- diff_i30_1
      diffc2 <- diff_i30_1 + diff_i30_2
      diffc3 <- diff_i30_1 + diff_i30_2 + diff_i30_3
      diffc4 <- diff_i30_1 + diff_i30_2 + diff_i30_3 + diff_i30_4
    }
    if (ITEM_UPDRS == 31) {
      discr <- discr_i31
      diffc1 <- diff_i31_1
      diffc2 <- diff_i31_1 + diff_i31_2
      diffc3 <- diff_i31_1 + diff_i31_2 + diff_i31_3
      diffc4 <- diff_i31_1 + diff_i31_2 + diff_i31_3 + diff_i31_4
    }

    # Graded-response model (code 'GR 0 - 4'; item 14 uses the identical
    # 'GRM 0 - 4' form).
    pge1 <- expit(discr * (psi - diffc1))
    pge2 <- expit(discr * (psi - diffc2))
    pge3 <- expit(discr * (psi - diffc3))
    pge4 <- expit(discr * (psi - diffc4))
    p0 <- 1 - pge1
    p1 <- pge1 - pge2
    p2 <- pge2 - pge3
    p3 <- pge3 - pge4
    p4 <- pge4

    # UPDRS score probabilities (code 'Probabilities', ENDPT = 2 lines,
    # UP0-UP4 / NWP0-NWP4).
    up0 <- 0
    up1 <- 0
    up2 <- 0
    up3 <- 0
    up4 <- 0
    if (ITEM_UPDRS == 1) {
      up0 <- p0 + p1 * f_lower_score_i1_cat1
      up1 <- p2 + p1 * (1 - f_lower_score_i1_cat1)
      up2 <- p3
      up3 <- p4 * f_lower_score_i1_cat4
      up4 <- p4 * (1 - f_lower_score_i1_cat4)
    }
    if (ITEM_UPDRS == 2) {
      up0 <- p0 * f_lower_score_i2_cat0
      up1 <- p0 * (1 - f_lower_score_i2_cat0)
      up2 <- p1 + p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 3) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 4) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 5) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 6) {
      up0 <- p0 + p1 * f_lower_score_i6_cat1
      up1 <- p1 * (1 - f_lower_score_i6_cat1) + p2
      up2 <- p3 * f_lower_score_i6_cat3
      up3 <- p3 * (1 - f_lower_score_i6_cat3)
      up4 <- p4
    }
    if (ITEM_UPDRS == 7) {
      up0 <- p0 + p1 * f_lower_score_i7_cat1
      up1 <- p1 * (1 - f_lower_score_i7_cat1) + p3 * f_lower_score_i7_cat3
      up2 <- p3 * (1 - f_lower_score_i7_cat3)
      up3 <- p2
      up4 <- p4
    }
    if (ITEM_UPDRS == 8) {
      up0 <- p0
      up1 <- p1 * f_lower_score_i8_cat1
      up2 <- p1 * (1 - f_lower_score_i8_cat1)
      up3 <- p2 + p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 9) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 10) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 11) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 12) {
      up0 <- p0
      up1 <- p1
      up2 <- p2 + p3 * f_lower_score_i12_cat3
      up3 <- p3 * (1 - f_lower_score_i12_cat3) + p4 * f_lower_score_i12_cat4
      up4 <- p4 * (1 - f_lower_score_i12_cat4)
    }
    if (ITEM_UPDRS == 13) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 14) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 15) {
      up0 <- p0
      up1 <- p1 * f_lower_score_i15_cat1
      up2 <- p2 + p1 * (1 - f_lower_score_i15_cat1)
      up3 <- p3 + p4 * f_lower_score_i15_cat4
      up4 <- p4 * (1 - f_lower_score_i15_cat4)
    }
    if (ITEM_UPDRS == 16) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 17) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 18) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3 + p4 * f_lower_score_i18_cat4
      up4 <- p4 * (1 - f_lower_score_i18_cat4)
    }
    if (ITEM_UPDRS == 19) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 200) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 201) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 202) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 203) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 204) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 205) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 206) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 207) {
      up0 <- p0
      up1 <- p1
      up2 <- p2 * f_lower_score_i207_cat2
      up3 <- p2 * (1 - f_lower_score_i207_cat2) + p4 * f_lower_score_i207_cat4
      up4 <- p3 + p4 * (1 - f_lower_score_i207_cat4)
    }
    if (ITEM_UPDRS == 208) {
      up0 <- p0
      up1 <- p1
      up2 <- p2 * f_lower_score_i208_cat2
      up3 <- p2 * (1 - f_lower_score_i208_cat2) + p4 * f_lower_score_i208_cat4
      up4 <- p3 + p4 * (1 - f_lower_score_i208_cat4)
    }
    if (ITEM_UPDRS == 209) {
      up0 <- p0
      up1 <- p1
      up2 <- p2 * f_lower_score_i209_cat2
      up3 <- p2 * (1 - f_lower_score_i209_cat2) + p4 * f_lower_score_i209_cat4
      up4 <- p3 + p4 * (1 - f_lower_score_i209_cat4)
    }
    if (ITEM_UPDRS == 210) {
      up0 <- p0
      up1 <- p1
      up2 <- p2 * f_lower_score_i210_cat2
      up3 <- p2 * (1 - f_lower_score_i210_cat2) + p4 * f_lower_score_i210_cat4
      up4 <- p3 + p4 * (1 - f_lower_score_i210_cat4)
    }
    if (ITEM_UPDRS == 211) {
      up0 <- p0
      up1 <- p1
      up2 <- p2 * f_lower_score_i211_cat2
      up3 <- p2 * (1 - f_lower_score_i211_cat2) + p4 * f_lower_score_i211_cat4
      up4 <- p3 + p4 * (1 - f_lower_score_i211_cat4)
    }
    if (ITEM_UPDRS == 212) {
      up0 <- p0
      up1 <- p1 + p2 * f_lower_score_i212_cat2
      up2 <- p2 * (1 - f_lower_score_i212_cat2) + p3 * f_lower_score_i212_cat3
      up3 <- p3 * (1 - f_lower_score_i212_cat3)
      up4 <- p4
    }
    if (ITEM_UPDRS == 213) {
      up0 <- p0
      up1 <- p1 + p2 * f_lower_score_i213_cat2
      up2 <- p2 * (1 - f_lower_score_i213_cat2) + p3 * f_lower_score_i213_cat3
      up3 <- p3 * (1 - f_lower_score_i213_cat3)
      up4 <- p4
    }
    if (ITEM_UPDRS == 214) {
      up0 <- p0
      up1 <- p1 + p2 * f_lower_score_i214_cat2
      up2 <- p2 * (1 - f_lower_score_i214_cat2) + p3 * f_lower_score_i214_cat3
      up3 <- p3 * (1 - f_lower_score_i214_cat3)
      up4 <- p4
    }
    if (ITEM_UPDRS == 215) {
      up0 <- p0
      up1 <- p1 + p2 * f_lower_score_i215_cat2
      up2 <- p2 * (1 - f_lower_score_i215_cat2) + p3 * f_lower_score_i215_cat3
      up3 <- p3 * (1 - f_lower_score_i215_cat3)
      up4 <- p4
    }
    if (ITEM_UPDRS == 216) {
      up0 <- p0
      up1 <- p1 + p2 * f_lower_score_i216_cat2
      up2 <- p2 * (1 - f_lower_score_i216_cat2) + p3 * f_lower_score_i216_cat3
      up3 <- p3 * (1 - f_lower_score_i216_cat3)
      up4 <- p4
    }
    if (ITEM_UPDRS == 217) {
      up0 <- p0
      up1 <- p1 + p2 * f_lower_score_i217_cat2
      up2 <- p2 * (1 - f_lower_score_i217_cat2) + p3 * f_lower_score_i217_cat3
      up3 <- p3 * (1 - f_lower_score_i217_cat3)
      up4 <- p4
    }
    if (ITEM_UPDRS == 218) {
      up0 <- p0
      up1 <- p1 + p2 * f_lower_score_i218_cat2
      up2 <- p2 * (1 - f_lower_score_i218_cat2) + p3 * f_lower_score_i218_cat3
      up3 <- p3 * (1 - f_lower_score_i218_cat3)
      up4 <- p4
    }
    if (ITEM_UPDRS == 219) {
      up0 <- p0
      up1 <- p1 + p2 * f_lower_score_i219_cat2
      up2 <- p2 * (1 - f_lower_score_i219_cat2) + p3 * f_lower_score_i219_cat3
      up3 <- p3 * (1 - f_lower_score_i219_cat3)
      up4 <- p4
    }
    if (ITEM_UPDRS == 27) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }
    if (ITEM_UPDRS == 28) {
      up0 <- p0
      up1 <- p1
      up2 <- p2 + p3
      up3 <- p4 * f_lower_score_i28_cat4
      up4 <- p4 * (1 - f_lower_score_i28_cat4)
    }
    if (ITEM_UPDRS == 29) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3 + p4 * f_lower_score_i29_cat4
      up4 <- p4 * (1 - f_lower_score_i29_cat4)
    }
    if (ITEM_UPDRS == 30) {
      up0 <- p0
      up1 <- p1 + p2
      up2 <- p3
      up3 <- p4 * f_lower_score_i30_cat4
      up4 <- p4 * (1 - f_lower_score_i30_cat4)
    }
    if (ITEM_UPDRS == 31) {
      up0 <- p0
      up1 <- p1
      up2 <- p2
      up3 <- p3
      up4 <- p4
    }

    # Expected item score (code IPRED = UP1 + 2*UP2 + 3*UP3 + 4*UP4).
    updrs_item_expected <- up1 + 2 * up2 + 3 * up3 + 4 * up4

    # Ordinal item likelihood (code Y = -2*LOG(P)): category k = score k - 1.
    updrs_item ~ c(up0, up1, up2, up3)
  })
}
