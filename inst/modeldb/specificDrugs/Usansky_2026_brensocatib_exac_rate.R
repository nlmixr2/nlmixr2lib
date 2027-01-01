Usansky_2026_brensocatib_exac_rate <- function() {
  description <- "Exposure-efficacy count model for the annualized rate of pulmonary exacerbations during 52 weeks of once-daily oral brensocatib (DPP1 inhibitor) or placebo in adult and adolescent patients with non-cystic fibrosis bronchiectasis in the phase III ASPEN study (Usansky 2026, final multivariable negative binomial model fitted by generalized estimating equations, Table 2, n = 1189). The log annualized rate is linear in a three-level exposure group (placebo; steady-state AUC24 at or below the 1100 ng*h/mL threshold; above it), baseline inhaled corticosteroid use and the ASPEN stratification factors (Pseudomonas aeruginosa in sputum, three or more exacerbations in the prior 12 months, region, adult vs adolescent). The expected count over t years is the rate times t. The negative binomial dispersion is not printed, so the count is declared Poisson: simulated counts carry the published mean but understate between-patient variability. No PK layer: AUC24 is supplied as a covariate, derived from the companion population PK model Usansky_2026_brensocatib. Sister models: Usansky_2026_brensocatib_ttfpex and Usansky_2026_brensocatib_hyperkeratosis."
  reference <- "Usansky H, Rubino CM, Li C, Au Yeung S, Hammel J, Teper A, Fernandez C, Wang L, Chalmers JD, Mange K. Exposure-Response Relationships of Brensocatib in Adults and Adolescent Patients with Non-Cystic Fibrosis Bronchiectasis. Clin Pharmacol Ther. 2026. doi:10.1002/cpt.70591. Coefficients from Table 2 (annualized rate of PEx)."
  vignette <- "Usansky_2026_brensocatib_exposure_response"
  units <- list(
    time = "year (time on study; the observation record sits at the patient's time on study and t is the offset)",
    dosing = "n/a (no dose events; exposure enters as the AUC_BRENSOCATIB_SS covariate)",
    concentration = "n/a",
    exac_count = "count of pulmonary exacerbations from time 0 to the observation time",
    arr = "pulmonary exacerbations/year"
  )

  covariateData <- list(
    AUC_BRENSOCATIB_SS = list(
      description = "Individual steady-state brensocatib AUC over the 24-hour once-daily dosing interval (AUC24). Supplied as data: this model has no PK layer.",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Placebo (AUC24 = 0) is the reference group of the exposure effect. Post hoc steady-state AUC24 from the population PK model (Usansky 2026 Methods 'Brensocatib exposure measures'; modellib('Usansky_2026_brensocatib')). Supply 0 for placebo. Enters only through the exposure group: AUC24 > 0 and <= auc_cut, or > auc_cut. In the ASPEN E-R population 93 of 303 patients on 10 mg and none of 323 on 25 mg were at or below 1100 ng*h/mL (Results; Table S2).",
      source_name = "AUC24"
    ),
    TRT_ICS = list(
      description = "Inhaled corticosteroid use at baseline (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no inhaled corticosteroid at baseline)",
      notes = "Table 2 row 'Inhaled corticosteroid use at baseline', the one covariate retained by multivariable model building besides exposure (Results). Background therapy, not randomized; 62.5% of placebo and 56.4% of brensocatib E-R patients (Table S1).",
      source_name = "Inhaled corticosteroid use"
    ),
    DIS_PSEUDOMONAS_SPUTUM = list(
      description = "Sputum culture positive for Pseudomonas aeruginosa at baseline (1 = positive, 0 = negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (negative)",
      notes = "ASPEN stratification factor, kept in every model regardless of significance (Methods 'E-R model development'; Table 2 row 'Positive P. aeruginosa (sputum) at baseline'). About 35% positive (Table S1).",
      source_name = "Baseline Pseudomonas aeruginosa in sputum"
    ),
    NEXAC12M = list(
      description = "Number of pulmonary exacerbations in the 12 months before screening",
      units = "(count)",
      type = "count",
      reference_category = NULL,
      notes = "The fit used the ASPEN stratification indicator 'PEx in previous 12 months >= 3' (Table 2), so the model computes (NEXAC12M >= 3) and only that threshold matters: supply the count, or 3 for a patient known only to be in the >= 3 stratum and 2 otherwise. 29.7% of placebo and 31.9% of brensocatib E-R patients were in the >= 3 stratum (Table S1).",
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
      notes = "ASPEN stratification factor 'age group' (Table 2 'Age group', footnote c: reference is adolescents). 39 adolescents in the E-R population (Table 1).",
      source_name = "Age group (adolescent/adult)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1189L,
    n_studies = 1L,
    n_observations = "annualized pulmonary exacerbation counts for 1189 patients over up to 52 weeks (Table 1)",
    age_range = "adolescents 12 to < 18 years (n = 39) and adults; mean age 58.8 to 60.0 years by arm (Table 1)",
    weight_range = "not reported; mean BMI 24.9 to 25.3 kg/m^2 by arm (Table 1)",
    sex_female_pct = 64.7,
    race_ethnicity = "White 71.7%, Asian 11.4%, American Indian or Alaska Native 1.4%, Black or African American 0.7%, Native Hawaiian or other Pacific Islander 0.2%, other/multiple/unknown 14.6% (Table 1)",
    disease_state = "Non-cystic fibrosis bronchiectasis (ASPEN, NCT04594369)",
    dose_range = "Brensocatib 10 mg or 25 mg orally once daily, or placebo, for 52 weeks",
    regions = "Europe 37.1%, Japan 6.2%, North America 15.7%, rest of world 41.0% (Table 1)",
    notes = "ASPEN E-R population: 626 brensocatib patients with evaluable PK (303 on 10 mg, 323 on 25 mg) and all 563 placebo patients (Results; Table S1). Efficacy models used ASPEN only because WILLOW ran 24 rather than 52 weeks (Methods). The 1100 ng*h/mL threshold was found by iterative refitting of a standard negative binomial model; bootstrap thresholds were bimodal at about 1100 and 850 ng*h/mL (Results). Screened and not retained: BMI, Bronchiectasis Severity Index, chronic antibiotic use, eosinophil count, asthma and COPD history, chronic macrolide use, race and sex (Methods 'Other predictive factors evaluated')."
  )

  ini({
    # Usansky 2026 Table 2, 'Annualized rate of PEx', final multivariable
    # negative binomial GEE model. Log-rate scale; reference = placebo,
    # Europe, adolescent, no inhaled corticosteroid, P. aeruginosa negative,
    # fewer than 3 prior exacerbations.
    lrbase_arr <- -0.108; label("Log annualized pulmonary exacerbation rate in the reference patient (events/year)") # Table 2 'Intercept' -0.108 (SE 0.261), rate ratio 0.898 (0.538-1.50)
    cov_auc_low_arr <- 0.107; label("Log rate ratio for steady-state AUC24 at or below the threshold vs placebo (unitless)") # Table 2 'AUC24 < 1100' 0.107 (SE 0.123), rate ratio 1.11 (0.874-1.42), P = 0.384
    cov_auc_high_arr <- -0.155; label("Log rate ratio for steady-state AUC24 above the threshold vs placebo (unitless)") # Table 2 'AUC24 > 1100' -0.155 (SE 0.0790), rate ratio 0.857 (0.734-1.00), P = 0.050
    auc_cut <- fixed(1100); label("Steady-state AUC24 threshold separating the exposure groups (ng*h/mL)") # Table 2; Results 'E-R relationships for annualized PEx rate and TTFPEx' (found by iterative refitting, not estimated)
    cov_ics_arr <- 0.279; label("Log rate ratio for inhaled corticosteroid use at baseline (unitless)") # Table 2 'Inhaled corticosteroid use at baseline' 0.279 (SE 0.0811), rate ratio 1.32 (1.13-1.55)
    cov_pseudomonas_arr <- 0.103; label("Log rate ratio for P. aeruginosa-positive sputum at baseline (unitless)") # Table 2 'Positive P. aeruginosa (sputum) at baseline' 0.103 (SE 0.0759), rate ratio 1.11 (0.955-1.29)
    cov_nexac12m_ge3_arr <- 0.548; label("Log rate ratio for three or more exacerbations in the prior 12 months (unitless)") # Table 2 '>= 3 prior PEx in previous 12 months' 0.548 (SE 0.0753), rate ratio 1.73 (1.49-2.00)
    cov_japan_arr <- -0.579; label("Log rate ratio for region Japan vs Europe (unitless)") # Table 2 'Region: Japan' -0.579 (SE 0.198), rate ratio 0.560 (0.380-0.827)
    cov_northamerica_arr <- -0.0758; label("Log rate ratio for region North America vs Europe (unitless)") # Table 2 'Region: North America' -0.0758 (SE 0.108), rate ratio 0.927 (0.750-1.15)
    cov_row_arr <- -0.280; label("Log rate ratio for region rest of world vs Europe (unitless)") # Table 2 'Region: Rest of world' -0.280 (SE 0.0856), rate ratio 0.756 (0.639-0.894)
    cov_adult_arr <- 0.147; label("Log rate ratio for adults vs adolescents (unitless)") # Table 2 'Age group' 0.147 (SE 0.255), rate ratio 1.16 (0.703-1.91); footnote c reference adolescents
  })

  model({
    # Three-level exposure group; placebo (AUC24 = 0) is the reference.
    auc_low <- (AUC_BRENSOCATIB_SS > 0) * (AUC_BRENSOCATIB_SS <= auc_cut)
    auc_high <- (AUC_BRENSOCATIB_SS > auc_cut)
    nexac12m_ge3 <- (NEXAC12M >= 3)

    log_arr <- lrbase_arr +
      cov_auc_low_arr * auc_low +
      cov_auc_high_arr * auc_high +
      cov_ics_arr * TRT_ICS +
      cov_pseudomonas_arr * DIS_PSEUDOMONAS_SPUTUM +
      cov_nexac12m_ge3_arr * nexac12m_ge3 +
      cov_japan_arr * REGION_JAPAN +
      cov_northamerica_arr * REGION_NORTHAMERICA +
      cov_row_arr * REGION_ROW +
      cov_adult_arr * (1 - ADOLESCENT)
    arr <- exp(log_arr)

    # Offset log(t): expected count over t years on study.
    exac_count <- arr * t
    exac_count ~ pois(exac_count)
  })
}
