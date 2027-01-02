Cheng_2020_antidepressants_mbma <- function() {
  description <- paste0(
    "MBMA. Longitudinal model-based meta-analysis of the time course of the ",
    "percentage change from baseline in depression rating scale scores ",
    "(HAMD-17/21/22/24/31, MADRS, or IDS-SR; negative = clinical improvement) ",
    "across 19 antidepressants and placebo in acute adult major depressive ",
    "disorder, fitted in NONMEM 7.4 (FOCE-I) to 230 placebo-controlled ",
    "randomized trials (585 arms, 64,346 patients, 1,682 time-course ",
    "observations over 4-12 weeks). The structural model is an additive sum of ",
    "placebo and pure-drug Emax-in-time functions, ",
    "depression_pctcfb = -Emax_placebo * t / (ET50_placebo + t) - ",
    "ON_TREATMENT * Emax_drug * t / (ET50_drug + t), with typical reference ",
    "values (non-inpatient, multi-center) Emax_placebo = 58.1%, ",
    "ET50_placebo = 3.83 weeks, Emax_drug = 16.4%, and ET50_drug = 5.36 weeks. ",
    "Two study-level covariates additively increase Emax_drug: inpatient-only ",
    "trials (INPATIENT, +18.4%) and single-center trials (SINGLE_CENTER, ",
    "+10.2%). No dose-response relationship was identified within approved ",
    "dose ranges, so active arms share one pooled drug-effect structure ",
    "(per-drug Table 3 values were post-hoc Stata meta-analyses of empirical ",
    "Bayes estimates and are not part of the NONMEM model). Random effects ",
    "represent BETWEEN-STUDY / BETWEEN-ARM variability (NOT between-subject) ",
    "and are additive on Emax_placebo (SD 14.2%), ET50_placebo (SD 1.68 wk), ",
    "and ET50_drug (SD 2.56 wk); between-arm variability on Emax_drug is ",
    "omitted because Table 1 does not report it (see vignette Errata). The ",
    "additive residual SD is 2.54% at N_ARM = 100 patients and scales as ",
    "2.54 / sqrt(N_ARM / 100). Simulation scope is STUDY-ARM-MEAN percentage ",
    "change from baseline trajectories, NOT individual patients."
  )

  reference <- paste(
    "Cheng Q, Huang J, Xu L, Li Y, Li H, Shen Y, Zheng Q, Li L.",
    "Analysis of Time-Course, Dose-Effect, and Influencing Factors of",
    "Antidepressants in the Treatment of Acute Adult Patients With Major",
    "Depression. Int J Neuropsychopharmacol. 2020;23(2):76-87.",
    "doi:10.1093/ijnp/pyz062. PMID 31774497; PMCID PMC7094001.",
    "Structural, random-effect, and residual models: Methods Formulas 1-3;",
    "final covariate model: Formula 10; parameter estimates: Table 1.",
    sep = " "
  )

  vignette <- "Cheng_2020_antidepressants_mbma"

  paper_specific_compartments <- c("depression_pctcfb")

  units <- list(
    time = paste0(
      "week (weeks since start of treatment; Table 1 reports ET50 in weeks, ",
      "included trials ran 4-12 weeks, and Figures 2-3 display 0-12 weeks)"
    ),
    dosing = paste0(
      "n/a (pooled 19-antidepressant vs placebo MBMA; this model consumes NO ",
      "rxode2 dose events and has no dose-response term, as Cheng 2020 found ",
      "no significant dose-effect relationship within approved dose ranges)"
    ),
    concentration = paste0(
      "%/arm (depression_pctcfb is the STUDY-ARM mean percentage change from ",
      "baseline in depression rating scale score; negative values indicate ",
      "clinical improvement; it is NOT a drug concentration)"
    )
  )

  covariateData <- list(
    ON_TREATMENT = list(
      description = "Binary study-arm treatment indicator: 1 = active antidepressant arm (any of the 19 pooled antidepressants), 0 = placebo arm.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo arm)",
      notes = paste0(
        "MBMA study-arm-level indicator. Switches on the pure-drug efficacy ",
        "term Formula (2) on top of the placebo response Formula (1). All 19 ",
        "antidepressants (355 active arms, 40,455 patients) share the pooled ",
        "Table 1 structural parameters in NONMEM; drug-specific Table 3 ",
        "values were computed post hoc by Stata meta-analysis of empirical ",
        "Bayes estimates."
      ),
      source_name = "Drug vs Placebo arm indicator (Cheng 2020 Formulas 1-3)"
    ),
    INPATIENT = list(
      description = "Arm-level binary treatment-setting indicator: 1 = inpatients only, 0 = non-inpatient (outpatients only or mixed inpatient and outpatient arm).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-inpatient: outpatients only or mixed inpatient/outpatient)",
      notes = paste0(
        "MBMA study-arm-level indicator. Distinct from the registered ",
        "subject-level dose-record indicator OUTPATIENT (1 = outpatient, ",
        "0 = hospitalized), which does not cover mixed inpatient/outpatient ",
        "trial arms and has opposite polarity. Retaining INPATIENT preserves ",
        "Cheng 2020 Formula 10 polarity (+18.4% on Emax_drug for inpatients; ",
        "21 inpatient arms vs 281 non-inpatient arms in Table 2, with missing ",
        "values median-imputed to 0 during estimation)."
      ),
      source_name = "Type (Cheng 2020 Formula 10); Status (Table 1 'theta Status on Emax'); Patient Status (Table S1)"
    ),
    SINGLE_CENTER = list(
      description = "Study-level binary trial-site indicator: 1 = single-center trial (1 study site), 0 = multi-center trial (>1 study sites).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (multi-center trial)",
      notes = paste0(
        "MBMA study-level trial-design indicator. Acts additively on ",
        "Emax_drug in Cheng 2020 Formula 10 (+10.2% for single-center ",
        "trials). Across the 355 drug arms, 289 (81.4%) were multi-center ",
        "(SINGLE_CENTER = 0), 43 were single-center (SINGLE_CENTER = 1), and ",
        "23 had missing site count (median-imputed to 0 during estimation)."
      ),
      source_name = "Center (Cheng 2020 Formula 10); Centre (Table 1 'theta Centre on Emax', Table S1)"
    ),
    N_ARM = list(
      description = "Number of patients in the study arm contributing to the arm-mean observation at that time point.",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = paste0(
        "Study-design quantity supplied per observation row; the ",
        "meta-analytic weight of the residual error. Cheng 2020 Formula 3 ",
        "weights epsilon by 1 / sqrt(N_i,j,m / 100), normalizing to a ",
        "100-patient arm (included arms ranged 7-357 patients, median 103). ",
        "Does not affect typical-value or between-study predictions."
      ),
      source_name = "N_i,j,m (Cheng 2020 Formula 3); Sample size (Table S1)"
    )
  )

  # Covariates screened in the forward-inclusion / backward-elimination search
  # (Methods 'Model Building', Results 'Model Establishment and Assessment',
  # Table 2) and not retained in the final model. Only covariates with an
  # existing canonical register entry are listed here; remaining screened
  # trial characteristics are documented in population$notes.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Study-arm mean patient age. Screened but NOT retained in the final model.",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = "Arm-mean age ranged 31.9-56 years (median 41 years; Results and Table 2). No significant effect on pharmacodynamic parameters; no coefficient reported.",
      source_name = "Age (Methods; Table S1)"
    ),
    SEXF_PCT = list(
      description = "Percentage of female participants in the study arm. Screened (as female ratio) but NOT retained in the final model.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Female percentage ranged 10-100% across included arms (median 63%; Results and Table 2). No significant effect; no coefficient reported.",
      source_name = "Female ratio / Female (%) (Methods; Table 2; Table S1)"
    ),
    YEAR_PUB = list(
      description = "Publication year of the trial. Significant univariately (before vs after 2000) but NOT retained after backward elimination.",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = "Publication year correlated with SINGLE_CENTER (R = -0.44) and study sample size (R = 0.60, Figure S2E); its effect disappeared once SINGLE_CENTER entered the model. No coefficient reported.",
      source_name = "Years of reporting / Publication year (Methods; Results; Table 2; Figure S2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 64346L,
    n_studies = 230L,
    n_arms = 585L,
    n_observations = 1682L,
    n_drugs = 19L,
    age_range = "arm-mean age 31.9-56 years (median 41 years; Results)",
    sex_female_pct = 63,
    race_ethnicity = "Not reported in the source publication or supplement.",
    disease_state = paste0(
      "Acute major depressive disorder in adults in randomized ",
      "placebo-controlled trials of 19 antidepressants. Rating scales pooled ",
      "via percentage change from baseline: HAMD (17-, 21-, 22-, 24-, and ",
      "31-item versions; 17-item default when unspecified), MADRS, and ",
      "IDS-SR. Standardized baseline score (fraction of scale maximum) ",
      "ranged 0.24-0.85 (median 0.44)."
    ),
    dose_range = paste0(
      "Approved clinical dose ranges across 19 antidepressants: agomelatine ",
      "(10 arms, n=1481), amitriptyline (26 arms, n=1582), bupropion (23, ",
      "n=2467), citalopram (17, n=2061), desvenlafaxine (13, n=2645), ",
      "duloxetine (22, n=2690), escitalopram (20, n=3032), fluoxetine (36, ",
      "n=3307), fluvoxamine (7, n=518), levomilnacipran (8, n=1603), ",
      "mirtazapine (15, n=825), nefazodone (13, n=809), paroxetine (44, ",
      "n=4782), reboxetine (11, n=1332), sertraline (21, n=1948), trazodone ",
      "(6, n=570), venlafaxine (27, n=2774), vilazodone (12, n=2264), and ",
      "vortioxetine (24, n=3765), plus 230 placebo arms (n=23,891). Fixed-dose ",
      "(51.0% of drug arms) and flexible-dose schedules pooled; no significant ",
      "dose-response relationship found within approved ranges."
    ),
    treatment_duration = "4-12 weeks across trials (median 8 weeks)",
    arm_sample_size = "7-357 participants per arm (median 103)",
    regions = paste0(
      "International. Derived from the Cipriani et al. (2018) network ",
      "meta-analysis database of placebo-controlled trials, augmented with ",
      "1,109 longitudinal time-course data points (65.9% of 1,682 total) ",
      "extracted from the original publications (Engauge Digitizer 4.1 where ",
      "graphical, <2% extraction error)."
    ),
    notes = paste0(
      "MBMA at the STUDY-ARM level (NONMEM 7.4 FOCE-I). Random effects are ",
      "BETWEEN-STUDY / BETWEEN-ARM, not between-subject. Cochrane risk of ",
      "bias: 8.3% high quality, 91.7% moderate quality (Table S2). Among the ",
      "355 active drug arms: 289 (81.4%) multi-center, 43 single-center, 23 ",
      "missing; 281 non-inpatient, 21 inpatient, 53 missing; 257 (72.4%) ",
      "industry-sponsored; 181 (51.0%) fixed-dose; 208 (58.6%) placebo ",
      "run-in. Additional covariates screened and not retained (not in ",
      "covariatesDataExcluded because no canonical register entry applies): ",
      "study sample size (significant univariately, confounded with ",
      "SINGLE_CENTER), dosing schedule (fixed vs flexible), rating scale type ",
      "(HAMD-17 vs non-HAMD-17), standardized baseline score, funding source, ",
      "placebo run-in period, and number of arms per trial. Bootstrap ",
      "success: 991/1000 runs (99.1%)."
    )
  )

  ini({
    # ========================================================================
    # Structural and covariate parameters (Cheng 2020 Formulas 1-3, 10; Table 1).
    # All four structural parameters are kept on the linear (natural) scale
    # because Formulas 1 and 2 define ADDITIVE random effects (Emax + eta,
    # ET50 + eta), and Formula 10 adds covariate shifts directly to Emax_drug.
    # Table 1 reports positive magnitudes; the leading minus sign in Formulas
    # 1 and 2 is applied in model() so negative values represent improvement.
    # ========================================================================
    emax_placebo <- 58.1
    label("Typical maximum placebo reduction in depression rating scale score from baseline (%)") # Table 1 'Emax-placebo,%' = 58.1 (95% CI 54.2~62.0; boot 57.5, 50.5~62.0)

    et50_placebo <- 3.83
    label("Typical time to achieve 50% of maximum placebo effect (week)") # Table 1 'ET50-placebo,wk' = 3.83 (95% CI 3.24~4.42; boot 3.73, 1.14~4.46)

    emax_drug <- 16.4
    label("Typical maximum pure antidepressant reduction in depression score for non-inpatient multi-center trials (%)") # Table 1 'Emax-drug,%' = 16.4 (95% CI 13.4~19.5; boot 15.8, 0.65~21.7); Formula 10 intercept

    et50_drug <- 5.36
    label("Typical time to achieve 50% of maximum pure antidepressant effect (week)") # Table 1 'ET50-drug,week' = 5.36 (95% CI 3.55~7.17; boot 5.45, 3.57~9.17)

    cov_inpatient_emax <- 18.4
    label("Additive increase in Emax_drug for inpatient-only trials vs non-inpatient trials (%)") # Table 1 'theta Status on Emax,%' = 18.4 (95% CI 7.94~28.9; boot 20.30, 7.71~45.15); Formula 10 Type * 18.4

    cov_single_center_emax <- 10.2
    label("Additive increase in Emax_drug for single-center trials vs multi-center trials (%)") # Table 1 'theta Centre on Emax,%' = 10.2 (95% CI 4.26~16.1; boot 11.40, 3.84~36.93); Formula 10 Center * 10.2

    # ========================================================================
    # BETWEEN-STUDY / BETWEEN-ARM random effects (NOT between-subject).
    #
    # Table 1 reports standard deviations (omega), verified quantitatively
    # against the Figure 2 Placebo VPC (reproduced to ~1 percentage point at
    # weeks 1, 2, 4, 6, 8, and 12) and Table 3 placebo CIs. The ',%' unit on
    # the two ET50 eta rows in Table 1 is a typesetting misprint; the actual
    # unit is weeks (additive in Formulas 1-2).
    #
    # OMISSION IN TABLE 1: eta(Emax-drug) is not printed in Table 1 or any
    # supplementary table, even though the paper's Bayesian feedback step
    # (Figure S2, Eq. 11, Table 3) required a non-zero random effect on
    # Emax_drug. Per library policy, unreported random-effect variances are
    # never fabricated and are omitted here (documented in vignette Errata
    # and logged in author_queries/Cheng_2020_antidepressants_mbma.yaml).
    # ========================================================================
    eta_study_emax_placebo ~ 201.64 # Table 1 'eta (Emax-placebo),%' = 14.2 (95% CI 11.4~17.0; boot 14.3, 11.4~17.3), additive SD in % points; variance = 14.2^2 = 201.64

    eta_study_et50_placebo ~ 2.8224 # Table 1 'eta (ET50-placebo),%' = 1.68 (95% CI 1.31~2.05; boot 1.73, 1.30~3.01), additive SD in weeks (unit '%' in Table 1 is a misprint); variance = 1.68^2 = 2.8224

    eta_study_et50_drug ~ 6.5536 # Table 1 'eta (ET50-drug),%' = 2.56 (95% CI 1.79~3.33; boot 2.45, 0.00~3.57), additive SD in weeks (unit '%' in Table 1 is a misprint); variance = 2.56^2 = 6.5536

    # ========================================================================
    # Residual error (Formula 3: eps_i,j,m / sqrt(N_i,j,m / 100); Table 1).
    # Note: Table 1 prints 95% CI 2.33~3.75 vs bootstrap 95% CI 2.34~2.76
    # (3.75 is likely a typo for 2.75).
    # ========================================================================
    addSd <- 2.54
    label("Additive residual SD of arm-mean percentage change from baseline for a 100-patient arm; per-record SD is addSd / sqrt(N_ARM / 100) (%)") # Table 1 'epsilon ,%' = 2.54 (95% CI 2.33~3.75; boot 2.53, 2.34~2.76), SD at N = 100
  })

  model({
    # Formula (1): Placebo response (% change from baseline; negative = improvement).
    emax_placebo_i <- emax_placebo + eta_study_emax_placebo
    et50_placebo_i <- et50_placebo + eta_study_et50_placebo
    eff_placebo <- -emax_placebo_i * t / (et50_placebo_i + t)

    # Formulas (2) and (10): Pure antidepressant efficacy (% change from baseline).
    # Zero on placebo arms (ON_TREATMENT = 0). Unreported eta(Emax-drug) is
    # omitted (not fabricated); see vignette Errata.
    emax_drug_i <- emax_drug +
      cov_inpatient_emax * INPATIENT +
      cov_single_center_emax * SINGLE_CENTER
    et50_drug_i <- et50_drug + eta_study_et50_drug
    eff_drug <- -ON_TREATMENT * emax_drug_i * t / (et50_drug_i + t)

    # Formula (3): Total study-arm mean % change from baseline.
    depression_pctcfb <- eff_placebo + eff_drug

    # Formula (3): Residual SD weighted by 1 / sqrt(N_ARM / 100).
    sdArm <- addSd / sqrt(N_ARM / 100)
    depression_pctcfb ~ add(sdArm)
  })
}
