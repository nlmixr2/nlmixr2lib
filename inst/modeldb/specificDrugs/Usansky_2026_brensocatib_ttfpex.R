Usansky_2026_brensocatib_ttfpex <- function() {
  description <- "Cox proportional-hazards exposure-efficacy model for the TIME TO FIRST PULMONARY EXACERBATION during 52 weeks of once-daily oral brensocatib (DPP1 inhibitor) or placebo in adult and adolescent patients with non-cystic fibrosis bronchiectasis in the phase III ASPEN study (Usansky 2026, final multivariable model of Table 2, n = 1189). The log relative hazard is linear in a three-level exposure group (placebo; steady-state AUC24 at or below the 1100 ng*h/mL threshold; above it), baseline inhaled corticosteroid use, American Indian or Alaska Native race and the ASPEN stratification factors (Pseudomonas aeruginosa in sputum, three or more exacerbations in the prior 12 months, region, adult vs adolescent). Outputs lhr and hr. NO BASELINE HAZARD IS ENCODED: the Cox fit leaves it nonparametric and the paper does not print it. No PK layer: AUC24 is supplied as a covariate, derived from the companion population PK model Usansky_2026_brensocatib. Sister models: Usansky_2026_brensocatib_exac_rate and Usansky_2026_brensocatib_hyperkeratosis."
  reference <- "Usansky H, Rubino CM, Li C, Au Yeung S, Hammel J, Teper A, Fernandez C, Wang L, Chalmers JD, Mange K. Exposure-Response Relationships of Brensocatib in Adults and Adolescent Patients with Non-Cystic Fibrosis Bronchiectasis. Clin Pharmacol Ther. 2026. doi:10.1002/cpt.70591. Coefficients from Table 2 (TTFPEx)."
  vignette <- "Usansky_2026_brensocatib_exposure_response"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the AUC_BRENSOCATIB_SS covariate)",
    concentration = "hr (relative hazard of a first pulmonary exacerbation, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    AUC_BRENSOCATIB_SS = list(
      description = "Individual steady-state brensocatib AUC over the 24-hour once-daily dosing interval (AUC24). Supplied as data: this model has no PK layer.",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Placebo (AUC24 = 0) is the reference group of the exposure effect. Post hoc steady-state AUC24 from the population PK model (Usansky 2026 Methods 'Brensocatib exposure measures'; modellib('Usansky_2026_brensocatib')). Supply 0 for placebo. Enters only through the exposure group: AUC24 > 0 and <= auc_cut, or > auc_cut. The same 1100 ng*h/mL threshold was most predictive for both PEx endpoints (Results).",
      source_name = "AUC24"
    ),
    TRT_ICS = list(
      description = "Inhaled corticosteroid use at baseline (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no inhaled corticosteroid at baseline)",
      notes = "Table 2 row 'Inhaled corticosteroid use at baseline'; retained by multivariable model building (Results).",
      source_name = "Inhaled corticosteroid use"
    ),
    RACE_AMIND = list(
      description = "American Indian or Alaska Native race (1 = yes, 0 = any other race)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other race)",
      notes = "Table 2 row 'Race of American Indian or Alaska Native' (TTFPEx only); 17 of 1189 E-R patients (Table 1).",
      source_name = "Race"
    ),
    DIS_PSEUDOMONAS_SPUTUM = list(
      description = "Sputum culture positive for Pseudomonas aeruginosa at baseline (1 = positive, 0 = negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (negative)",
      notes = "ASPEN stratification factor (Table 2 row 'Positive P. aeruginosa (sputum) at baseline').",
      source_name = "Baseline Pseudomonas aeruginosa in sputum"
    ),
    NEXAC12M = list(
      description = "Number of pulmonary exacerbations in the 12 months before screening",
      units = "(count)",
      type = "count",
      reference_category = NULL,
      notes = "The fit used the ASPEN stratification indicator 'PEx in previous 12 months >= 3' (Table 2), so the model computes (NEXAC12M >= 3): supply the count, or 3 for a patient known only to be in the >= 3 stratum and 2 otherwise.",
      source_name = "PEx in previous 12 months (< 3 / >= 3)"
    ),
    REGION_JAPAN = list(
      description = "Study region Japan (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; all three region indicators 0 = Europe, the reference region (Table 2 footnote b)",
      notes = "ASPEN stratification factor (Table 2 'Region: Japan').",
      source_name = "Region"
    ),
    REGION_NORTHAMERICA = list(
      description = "Study region North America (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; all three region indicators 0 = Europe, the reference region (Table 2 footnote b)",
      notes = "ASPEN stratification factor (Table 2 'Region: North America').",
      source_name = "Region"
    ),
    REGION_ROW = list(
      description = "Study region rest of world (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; all three region indicators 0 = Europe, the reference region (Table 2 footnote b)",
      notes = "ASPEN stratification factor (Table 2 'Region: Rest of world'): any site outside Europe, Japan and North America.",
      source_name = "Region"
    ),
    ADOLESCENT = list(
      description = "Adolescent patient, aged 12 to < 18 years (1 = adolescent, 0 = adult)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (adolescent) is the reference of the fit; the model applies the printed adult effect as (1 - ADOLESCENT)",
      notes = "ASPEN stratification factor 'age group' (Table 2 'Age group', footnote c: reference is adolescents).",
      source_name = "Age group (adolescent/adult)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1189L,
    n_studies = 1L,
    n_observations = "1189 right-censored times to first pulmonary exacerbation over up to 52 weeks (one per patient; Table 1)",
    age_range = "adolescents 12 to < 18 years (n = 39) and adults; mean age 58.8 to 60.0 years by arm (Table 1)",
    weight_range = "not reported; mean BMI 24.9 to 25.3 kg/m^2 by arm (Table 1)",
    sex_female_pct = 64.7,
    race_ethnicity = "White 71.7%, Asian 11.4%, American Indian or Alaska Native 1.4%, Black or African American 0.7%, Native Hawaiian or other Pacific Islander 0.2%, other/multiple/unknown 14.6% (Table 1)",
    disease_state = "Non-cystic fibrosis bronchiectasis (ASPEN, NCT04594369)",
    dose_range = "Brensocatib 10 mg or 25 mg orally once daily, or placebo, for 52 weeks",
    regions = "Europe 37.1%, Japan 6.2%, North America 15.7%, rest of world 41.0% (Table 1)",
    notes = "ASPEN E-R population: 626 brensocatib patients with evaluable PK (303 on 10 mg, 323 on 25 mg) and all 563 placebo patients (Results; Table S1). The 1100 ng*h/mL threshold was found by iterative refitting of the Cox model; bootstrap thresholds were bimodal at about 1100 and 850 ng*h/mL (Results)."
  )

  ini({
    # Usansky 2026 Table 2, 'TTFPEx', final multivariable Cox model. Log
    # hazard scale; reference = placebo, Europe, adolescent, no inhaled
    # corticosteroid, P. aeruginosa negative, fewer than 3 prior
    # exacerbations, not American Indian or Alaska Native.
    cov_auc_low_haz <- 0.200; label("Log hazard ratio for steady-state AUC24 at or below the threshold vs placebo (unitless)") # Table 2 TTFPEx 'AUC24 < 1100' 0.200 (SE 0.142), HR 1.22 (0.924-1.61), P = 0.16
    cov_auc_high_haz <- -0.211; label("Log hazard ratio for steady-state AUC24 above the threshold vs placebo (unitless)") # Table 2 TTFPEx 'AUC24 > 1100' -0.211 (SE 0.0834), HR 0.810 (0.688-0.954), P = 0.011
    auc_cut <- fixed(1100); label("Steady-state AUC24 threshold separating the exposure groups (ng*h/mL)") # Table 2; Results 'E-R relationships for annualized PEx rate and TTFPEx' (found by iterative refitting, not estimated)
    cov_ics_haz <- 0.226; label("Log hazard ratio for inhaled corticosteroid use at baseline (unitless)") # Table 2 TTFPEx 'Inhaled corticosteroid use at baseline' 0.226 (SE 0.0846), HR 1.25 (1.06-1.48)
    cov_race_amind_haz <- -1.36; label("Log hazard ratio for American Indian or Alaska Native race (unitless)") # Table 2 TTFPEx 'Race of American Indian or Alaska Native' -1.36 (SE 0.582), HR 0.257 (0.0823-0.805)
    cov_pseudomonas_haz <- 0.171; label("Log hazard ratio for P. aeruginosa-positive sputum at baseline (unitless)") # Table 2 TTFPEx 'Positive P. aeruginosa (sputum) at baseline' 0.171 (SE 0.0827), HR 1.19 (1.01-1.39)
    cov_nexac12m_ge3_haz <- 0.482; label("Log hazard ratio for three or more exacerbations in the prior 12 months (unitless)") # Table 2 TTFPEx '>= 3 prior PEx in previous 12 months' 0.482 (SE 0.0823), HR 1.62 (1.38-1.90)
    cov_japan_haz <- -0.647; label("Log hazard ratio for region Japan vs Europe (unitless)") # Table 2 TTFPEx 'Region: Japan' -0.647 (SE 0.200), HR 0.524 (0.354-0.776)
    cov_northamerica_haz <- 0.0578; label("Log hazard ratio for region North America vs Europe (unitless)") # Table 2 TTFPEx 'Region: North America' 0.0578 (SE 0.114), HR 1.06 (0.848-1.32)
    cov_row_haz <- -0.193; label("Log hazard ratio for region rest of world vs Europe (unitless)") # Table 2 TTFPEx 'Region: Rest of world' -0.193 (SE 0.0917), HR 0.825 (0.689-0.987)
    cov_adult_haz <- 0.287; label("Log hazard ratio for adults vs adolescents (unitless)") # Table 2 TTFPEx 'Age group' 0.287 (SE 0.249), HR 1.33 (0.819-2.17); footnote c reference adolescents
  })

  model({
    # Three-level exposure group; placebo (AUC24 = 0) is the reference.
    auc_low <- (AUC_BRENSOCATIB_SS > 0) * (AUC_BRENSOCATIB_SS <= auc_cut)
    auc_high <- (AUC_BRENSOCATIB_SS > auc_cut)
    nexac12m_ge3 <- (NEXAC12M >= 3)

    # Linear predictor of the Cox model. Under proportional hazards hr is
    # constant in time: h(t) = h0(t) * hr for the unreported baseline h0(t)
    # of the reference patient.
    lhr <- cov_auc_low_haz * auc_low +
      cov_auc_high_haz * auc_high +
      cov_ics_haz * TRT_ICS +
      cov_race_amind_haz * RACE_AMIND +
      cov_pseudomonas_haz * DIS_PSEUDOMONAS_SPUTUM +
      cov_nexac12m_ge3_haz * nexac12m_ge3 +
      cov_japan_haz * REGION_JAPAN +
      cov_northamerica_haz * REGION_NORTHAMERICA +
      cov_row_haz * REGION_ROW +
      cov_adult_haz * (1 - ADOLESCENT)
    hr <- exp(lhr)
  })
}
