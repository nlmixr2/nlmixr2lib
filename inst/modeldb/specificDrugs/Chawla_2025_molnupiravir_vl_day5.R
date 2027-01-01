Chawla_2025_molnupiravir_vl_day5 <- function() {
  description <- paste(
    "Landmark Emax exposure-response model for the Day 5 (end of treatment)",
    "change from baseline in nasopharyngeal SARS-CoV-2 RNA viral load",
    "(log10 copies/mL) with molnupiravir in nonhospitalised adults with",
    "COVID-19 treated within 5 days of symptom onset, pooled from MOVe-OUT",
    "(phase 2 and 3) and P006 (Chawla 2025). Change = E0 + bVL * SARS_VLOAD",
    "+ bMild * DIS_COVID19_MILD + bModerate * DIS_COVID19_MOD + (Emax +",
    "bDiabetes * DIS_DIAB) * AUC / (AUC50 + AUC), with E0 = 1.943,",
    "bVL = -0.506, bMild = -0.497, bModerate = -0.324, Emax = -0.445,",
    "AUC50 = 10262.543 nM*h and an additive diabetes shift on Emax of",
    "+0.707 (Table 2). AUC is the individual steady-state plasma",
    "beta-D-N4-hydroxycytidine (NHC) AUC0-12 supplied in the AUC_NHC",
    "covariate column (post hoc from modellib('Bihorel_2023_molnupiravir')).",
    "The reference baseline-severity category, which the paper does not",
    "name, is the one with both severity indicators 0. No PK layer and no",
    "ODE; the residual SD was not reported and a placeholder is carried."
  )
  reference <- paste(
    "Chawla A, Birger R, Maas BM, Cao Y, Wan H, Strizki J, Fridman A,",
    "Paschke A, De Anda C, Gao W, Rizk ML, Painter W, Holman W, Sardella S,",
    "Kondragunta S, Painter G, Stone JA. Comparison of Molnupiravir",
    "Exposure-Response Relationships for Virology Response and Mechanism of",
    "Action Biomarkers With Clinical Outcomes in Treatment of COVID-19.",
    "Clin Transl Sci. 2025;18(4):e70184. doi:10.1111/cts.70184.",
    "Individual NHC exposures derive from the population PK model of",
    "Bihorel et al. (2023); see modellib('Bihorel_2023_molnupiravir')."
  )
  vignette <- "Chawla_2025_molnupiravir"
  units <- list(
    time = "n/a (static landmark exposure-response model for the Day 5 assessment; no time dimension)",
    dosing = "n/a (no dose events; NHC exposure enters through the AUC_NHC covariate)",
    concentration = "d_viral_load (change from baseline in nasopharyngeal SARS-CoV-2 RNA, log10 copies/mL; negative = a decline); AUC_NHC in nmol*h/L"
  )

  covariateData <- list(
    AUC_NHC = list(
      description = "Individual steady-state plasma beta-D-N4-hydroxycytidine (NHC) AUC over the 12 h dosing interval (AUC0-12)",
      units = "nmol*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Post hoc estimate from simulated Day 5 concentration profiles of",
        "the population PK model (Chawla 2025 Methods 'NHC PK Data'; Bihorel",
        "2023, modellib('Bihorel_2023_molnupiravir')). Placebo participants",
        "carry AUC_NHC = 0. AUC gave a better fit than Ctrough (Table S8",
        "runs 1a and 1b)."
      ),
      source_name = "NHC AUC"
    ),
    SARS_VLOAD = list(
      description = "Baseline SARS-CoV-2 RNA viral load in nasopharyngeal swabs",
      units = "log10 copies/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Additive linear effect on E0, uncentred (Table 2 'bVL' = -0.506). The unit is stated in Methods ('baseline viral load (log10 copies/mL)'). Retained from the placebo-only covariate model (Table S7 run 2) and re-estimated with the drug data.",
      source_name = "bVL"
    ),
    DIS_COVID19_MILD = list(
      description = "Baseline COVID-19 severity recorded as mild",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline severity not mild and not moderate)",
      notes = paste(
        "Mutually exclusive with DIS_COVID19_MOD. Table 2 estimates shifts",
        "on E0 for both bDS = 'Mild' and bDS = 'Moderate', so the reference",
        "is a third baseline-severity level the paper does not name",
        "(presumably the severe and unknown records of these outpatient",
        "trials). The printed intercept and shifts are kept as published:",
        "a participant with mild disease has DIS_COVID19_MILD = 1 and",
        "DIS_COVID19_MOD = 0. Severity grades are the trials' own outpatient",
        "grades, not the WHO ordinal scale."
      ),
      source_name = "bDS = 'Mild'"
    ),
    DIS_COVID19_MOD = list(
      description = "Baseline COVID-19 severity recorded as moderate",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline severity not mild and not moderate)",
      notes = "Mutually exclusive with DIS_COVID19_MILD; same unnamed reference level (see DIS_COVID19_MILD). In these nonhospitalised trials 'moderate' is an outpatient severity grade, not a hospitalised WHO 4-5 state.",
      source_name = "bDS = 'Moderate'"
    ),
    DIS_DIAB = list(
      description = "Diabetes mellitus risk factor at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diabetes)",
      notes = "Additive shift on Emax (Table 2 'Additive covariates on Emax: Diabetes Yes' = 0.707), entered by forward selection (Table S8 run 3, risk factor RSKFCT9). Because Emax = -0.445, the shift more than cancels the drug effect in participants with diabetes (Emax + 0.707 = +0.262); the paper reports this as diabetes being 'associated with a reduction in drug effect'.",
      source_name = "Diabetes (RSKFCT9)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Removed in the placebo backward elimination (Table S7 run 2)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Removed in the placebo backward elimination (Table S7 run 1c)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Removed in the placebo backward elimination (Table S7 run 1i)."
    ),
    SEXF = list(
      description = "Female sex",
      units = "(binary)",
      type = "binary",
      notes = "Removed in the placebo backward elimination (Table S7 run 1k)."
    ),
    DIS_CANCER = list(
      description = "Active cancer",
      units = "(binary)",
      type = "binary",
      notes = "Removed from the placebo model (Table S7 run 1g); tested on Emax and not retained (Table S8 run 4a)."
    ),
    DIS_OBESE = list(
      description = "Obesity risk factor",
      units = "(binary)",
      type = "binary",
      notes = "Removed from the placebo model (Table S7 run 1j); tested on Emax and not retained (Table S8 run 4b)."
    ),
    DIS_CKD = list(
      description = "Chronic kidney disease",
      units = "(binary)",
      type = "binary",
      notes = "Removed from the placebo model (Table S7 run 1h); tested on Emax and not retained (Table S8 run 4c)."
    ),
    DIS_COPD = list(
      description = "Chronic pulmonary disease",
      units = "(binary)",
      type = "binary",
      notes = "Removed from the placebo model (Table S7 run 1e); tested on Emax and not retained (Table S8 run 4e)."
    ),
    SARS_SEROPOS = list(
      description = "Baseline anti-SARS-CoV-2 antibody positive",
      units = "(binary)",
      type = "binary",
      notes = "Removed from the placebo model (Table S7 run 1b); tested on Emax and not retained (Table S8 run 4g)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1553L,
    n_studies = 2L,
    disease_state = "Nonhospitalised adults with laboratory-confirmed COVID-19, treatment started within 5 days of symptom onset (the phase 3 and label population)",
    dose_range = "Placebo (756) or molnupiravir 200, 400 or 800 mg orally every 12 hours for 5 days (797)",
    regions = "Multinational",
    notes = paste(
      "Virology exposure-response dataset of Table S6: MOVe-OUT phase 2/3",
      "(NCT04575597) and P006 (NCT04405570) participants with nonmissing",
      "baseline viral load, post hoc PK and at least one post-baseline",
      "viral-load record: 721 + 35 placebo, 55 on 200 mg, 59 on 400 mg and",
      "683 on 800 mg. The number with a Day 5 record is not reported. The",
      "paper reports no age, weight or sex summary for this subset."
    )
  )

  ini({
    # Chawla 2025 Table 2, 'Final model parameter estimates for the E-R
    # model of viral load change from baseline on day 5' (Table S8 run 3).
    # Supplementary Methods: y = e0 + b0 + Emax * EXP / (EC50 + EXP), with
    # the placebo-model covariate terms additive on the intercept.
    e0 <- 1.943; label("Intercept E0 of the Day 5 viral-load change at zero NHC exposure, zero log10 baseline viral load and the reference severity (log10 copies/mL)") # Chawla 2025 Table 2, E0 = 1.943 (SE 0.181)
    cov_sars_vload_e0 <- -0.506; label("Additive effect of baseline viral load on E0 per 1 log10 copies/mL of baseline viral load (unitless)") # Chawla 2025 Table 2, bVL = -0.506 (SE 0.015)
    cov_dis_covid19_mild_e0 <- -0.497; label("Additive shift on E0 for mild baseline severity (log10 copies/mL)") # Chawla 2025 Table 2, bDS = 'Mild' = -0.497 (SE 0.155)
    cov_dis_covid19_mod_e0 <- -0.324; label("Additive shift on E0 for moderate baseline severity (log10 copies/mL)") # Chawla 2025 Table 2, bDS = 'Moderate' = -0.324 (SE 0.156)
    emax <- -0.445; label("Maximal drug effect Emax on the Day 5 viral-load change, no diabetes (log10 copies/mL)") # Chawla 2025 Table 2, Emax = -0.445 (SE 0.207)
    lauc50 <- log(10262.543); label("NHC AUC0-12 giving half of Emax, AUC50 (nmol*h/L)") # Chawla 2025 Table 2, AUC50 = 10262.543 (SE 18320.328); Results quote 10,260 nM*hr
    cov_dis_diab_emax <- 0.707; label("Additive shift on Emax for diabetes (log10 copies/mL)") # Chawla 2025 Table 2, 'Additive covariates on Emax: Diabetes Yes' = 0.707 (SE 0.349)
    addSd_d_viral_load <- fixed(0.001); label("Placeholder additive residual SD on the typical-value prediction; the source residual is not reported (log10 copies/mL)") # not from source; see vignette Assumptions and deviations
  })

  model({
    auc50 <- exp(lauc50)

    e0_i <- e0 + cov_sars_vload_e0 * SARS_VLOAD +
      cov_dis_covid19_mild_e0 * DIS_COVID19_MILD + cov_dis_covid19_mod_e0 * DIS_COVID19_MOD
    emax_i <- emax + cov_dis_diab_emax * DIS_DIAB

    d_viral_load <- e0_i + emax_i * AUC_NHC / (auc50 + AUC_NHC)

    d_viral_load ~ add(addSd_d_viral_load)
  })
}
