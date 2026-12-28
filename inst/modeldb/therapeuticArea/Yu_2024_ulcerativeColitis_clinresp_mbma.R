Yu_2024_ulcerativeColitis_clinresp_mbma <- function() {
  description <- paste0(
    "MBMA. Longitudinal model-based meta-analysis of the proportion of ",
    "patients with a CLINICAL RESPONSE in adults with moderate-to-severe ",
    "ulcerative colitis, fitted to study-arm summary data from 34 randomised ",
    "controlled trials of 12 biologics and small targeted molecules ",
    "(infliximab, adalimumab, golimumab, vedolizumab, etrolizumab, ",
    "ustekinumab, mirikizumab, tofacitinib, filgotinib, upadacitinib, ",
    "ozanimod, etrasimod). The logit of the arm response rate is the sum of ",
    "a placebo time course and one drug term per treatment, P = expit(E0(t) ",
    "+ Edrug(t)). The source fits the placebo as a restricted cubic spline ",
    "it does not publish; here it is the published simulated placebo curve ",
    "(Figure 4B) digitised and interpolated linearly, at the paper's ",
    "simulation population (disease duration 7 years, age 40 years, 50% ",
    "prior anti-TNF, 50% on corticosteroids). Filgotinib and etrasimod have a ",
    "linear dose-response, upadacitinib 45 mg its own effect, the other ",
    "drugs one effect for every dose; the three JAK inhibitors reach their ",
    "effect with a shared first-order onset. Covariates: prior anti-TNF ",
    "percentage on the placebo term, mean age, corticosteroid percentage and ",
    "disease duration on the drug terms. Dose enters through one ",
    "CONMED_<drug>_DOSE column per drug (0 = not received); there is no PK ",
    "layer and no rxode2 dose event. Simulation scope is STUDY-ARM-MEAN ",
    "outcomes, NOT individual patients; valid over weeks 1-60. Companion ",
    "models of the same paper: Yu_2024_ulcerativeColitis_clinrem_mbma, ",
    "Yu_2024_ulcerativeColitis_endoimp_mbma."
  )
  reference <- paste0(
    "Yu B, Jin S, Han J, Xu J, Zhang S, Li Y, Ma X, Wang X, Zhao L. ",
    "Quantitative evaluation of the time-course and efficacy of targeted ",
    "agents for ulcerative colitis. Front Pharmacol. 2024;15:1399963. ",
    "doi:10.3389/fphar.2024.1399963. PMC11188356. Structural model: Methods ",
    "'Model development' Equations 1-11 and the 'R code of clinical response ",
    "model' in Supplementary Material DataSheet 1 (nlme::gnls). Parameter ",
    "estimates: Table 2 'Clinical response'. Placebo time course: digitised ",
    "from Figure 4B."
  )
  vignette <- "Yu_2024_ulcerativeColitis_mbma"

  units <- list(
    time = "week (weeks since the first dose; the onset rate constant is in 1/week)",
    dosing = "mg (graded for filgotinib and etrasimod, 45 mg versus other doses for upadacitinib; see the covariateData notes. This model consumes NO rxode2 dose events.)",
    concentration = "probability/arm (prob_clinresp is the STUDY-ARM proportion of patients with a clinical response, 0-1; it is NOT a drug concentration)"
  )

  covariateData <- list(
    T_DIAG_UC = list(
      description = "Study-arm mean duration of ulcerative colitis at study entry.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "TRIAL-ARM-LEVEL. Enters as (T_DIAG_UC / 7)^-0.829 on every drug effect. The source normalises by the unpublished dataset mean, mean(CLRES$duration); the model is re-centred on the paper's 7-year simulation population, and the factor that the unpublished means contribute there is carried by the constant 0.986 (see model()).",
      source_name = "duration (supplement model code); 'disease duration' (Table 1, Table 2)"
    ),
    AGE = list(
      description = "Study-arm mean age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "TRIAL-ARM-LEVEL. Enters additively on the logit as (AGE - mean) * -2.31e-3 inside every one of the 13 drug terms of the source code, so the net coefficient is 13 times the Table 2 value and it applies to every arm, placebo included (see model()). Re-centred on the paper's 40-year simulation population.",
      source_name = "age (supplement model code); 'COV age' (Table 2)"
    ),
    PRIOR_TNF_PCT = list(
      description = "Percentage of the study arm with prior anti-TNF exposure.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "TRIAL-ARM-LEVEL, percent 0-100. Enters additively on the placebo logit as (PRIOR_TNF_PCT - mean) * -2.90e-3 (Table 2 'COV TNF (on E0)'); a coefficient that small is only estimable on the percent scale, so the column is read as percent. Re-centred on the paper's 50% simulation population.",
      source_name = "TNF (supplement model code); 'Prior anti-TNF therapy (%)' (Table 1)"
    ),
    CONMED_STEROID_PCT = list(
      description = "Percentage of the study arm on concomitant corticosteroids at baseline.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "TRIAL-ARM-LEVEL, percent 0-100. Enters as (CONMED_STEROID_PCT / 50)^-0.759 on every drug effect, re-centred on the paper's 50% simulation population (the source normalises by the unpublished mean(CLRES$corticoid)).",
      source_name = "corticoid (supplement model code); 'Concomitant corticosteroid (%)' (Table 1)"
    ),
    N_ARM = list(
      description = "Number of patients contributing to the study-arm proportion at a given visit.",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = "Study-design quantity supplied per observation row; weights the residual by the binomial standard error sqrt(P*(1 - P)/N) (Equation 9; model code varPower(fixed = 0.5)). It does not affect the typical-value prediction.",
      source_name = "no (supplement model code); N_ij (Equations 1 and 9)"
    ),
    CONMED_INFLIXIMAB_DOSE = list(
      description = "Infliximab dose in the study arm; 0 if the arm did not receive infliximab. TNF-alpha inhibitor.",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==2)' in the model code). Trial regimens 3.5, 5 or 10 mg/kg IV at weeks 0, 2, 6 then q8w (Supplementary Table S1).",
      source_name = "dose with flag = 2 (supplement model code)"
    ),
    CONMED_ADALIMUMAB_DOSE = list(
      description = "Adalimumab dose in the study arm; 0 if the arm did not receive adalimumab. TNF-alpha inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==3)'). Trial regimens 160/80 mg or 80/40 mg induction then 40 mg every other week.",
      source_name = "dose with flag = 3 (supplement model code)"
    ),
    CONMED_GOLIMUMAB_DOSE = list(
      description = "Golimumab dose in the study arm; 0 if the arm did not receive golimumab. TNF-alpha inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==4)'). Trial regimens 100/50, 200/100 and 400/200 mg SC at weeks 0/2.",
      source_name = "dose with flag = 4 (supplement model code)"
    ),
    CONMED_VEDOLIZUMAB_DOSE = list(
      description = "Vedolizumab dose in the study arm; 0 if the arm did not receive vedolizumab. Integrin alpha4beta7 inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==5)'). Trial regimen 300 mg IV.",
      source_name = "dose with flag = 5 (supplement model code)"
    ),
    CONMED_ETROLIZUMAB_DOSE = list(
      description = "Etrolizumab dose in the study arm; 0 if the arm did not receive etrolizumab. Integrin beta7 inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==6)'). Trial regimens 100 mg q4w, 420 mg then 300 mg, or 105 mg SC q4w.",
      source_name = "dose with flag = 6 (supplement model code)"
    ),
    CONMED_USTEKINUMAB_DOSE = list(
      description = "Ustekinumab dose in the study arm; 0 if the arm did not receive ustekinumab. IL-12/23 inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==7)'). Trial regimens 130 mg or about 6 mg/kg IV (dosing normalised to 70 kg, Results 'Database overview').",
      source_name = "dose with flag = 7 (supplement model code)"
    ),
    CONMED_MIRIKIZUMAB_DOSE = list(
      description = "Mirikizumab dose in the study arm; 0 if the arm did not receive mirikizumab. IL-23 p19 inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==8)'). Trial regimens 50, 200, 300 or 600 mg IV q4w.",
      source_name = "dose with flag = 8 (supplement model code)"
    ),
    CONMED_TOFACITINIB_DOSE = list(
      description = "Tofacitinib dose in the study arm; 0 if the arm did not receive tofacitinib. JAK inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==10)'); also switches on the JAK-class onset. Trial regimens 0.5, 3, 10 or 15 mg twice daily.",
      source_name = "dose with flag = 10 (supplement model code)"
    ),
    CONMED_FILGOTINIB_DOSE = list(
      description = "Filgotinib once-daily dose in the study arm; 0 if the arm did not receive filgotinib. JAK1 inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "GRADED: linear dose-response, effect = 6.87e-3 * CONMED_FILGOTINIB_DOSE (code 'sfil*dose'); also switches on the JAK-class onset. Trial regimens 100 or 200 mg once daily.",
      source_name = "dose with flag = 11 (supplement model code)"
    ),
    CONMED_UPADACITINIB_DOSE = list(
      description = "Upadacitinib once-daily dose in the study arm; 0 if the arm did not receive upadacitinib. JAK1 inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "TWO LEVELS: exactly 45 mg reads emax_upadacitinib45, any other positive value emax_upadacitinib (code '(dose!=45)' and '(dose==45)'); also switches on the JAK-class onset. Trial regimens 7.5, 15, 30 or 45 mg once daily.",
      source_name = "dose with flag = 12 (supplement model code)"
    ),
    CONMED_OZANIMOD_DOSE = list(
      description = "Ozanimod dose in the study arm; 0 if the arm did not receive ozanimod. S1P receptor modulator.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==13)'). Trial regimens 0.5 or 1 mg once daily.",
      source_name = "dose with flag = 13 (supplement model code)"
    ),
    CONMED_ETRASIMOD_DOSE = list(
      description = "Etrasimod once-daily dose in the study arm; 0 if the arm did not receive etrasimod. S1P receptor modulator.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "GRADED: linear dose-response, effect = 0.544 * CONMED_ETRASIMOD_DOSE (code 'setra*dose'; Table 2 footnote c). Trial regimens 1 or 2 mg once daily.",
      source_name = "dose with flag = 14 (supplement model code)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Study-arm mean body weight.",
      units = "kg",
      type = "continuous",
      notes = "Screened but not retained in any of the three final models."
    ),
    SEXF_PCT = list(
      description = "Percentage of women in the study arm (the source screens the percentage of men).",
      units = "%",
      type = "continuous",
      notes = "Screened but not retained in any of the three final models."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15585L,
    n_studies = 35L,
    age_range = "adults; per-drug arm-median ages 39.8-42.6 years (Table 1; overall mean 41.2)",
    weight_range = "per-drug arm-median weights 70.0-81.8 kg (Table 1); missing arm values imputed with the mean",
    sex_female_pct = 40.7,
    race_ethnicity = "not reported",
    disease_state = "moderate-to-severe ulcerative colitis; induction and maintenance data of randomised placebo- or active-controlled phase 2b/3 trials; stable mesalamine, oral steroids and immunomodulators allowed. Table 1 overall medians: disease duration 7.1 years, prior anti-TNF 22.4%, concomitant corticosteroid 46.0%",
    dose_range = "per Supplementary Table S1; see the covariateData notes for each drug column",
    regions = "international; Medline, EMBASE, Cochrane Library and ClinicalTrials.gov to 9 April 2023 plus DDW, ACG and ECCO abstracts",
    notes = "MBMA at the STUDY-ARM level: 35 trials, 95 treatment arms and 15,585 patients in total (Results 'Database overview'), of which 34 trials report clinical response. Female percentage is 100 minus the 59.3% male of Results 'Database overview'. The final model has no between-study random effect (the published gnls() code has none); arm-level residuals carry a within-arm compound-symmetry correlation that this model does not encode."
  )

  ini({
    # ========================================================================
    # Structure (Methods Equations 1-11 and the supplement 'R code of clinical
    # response model', function cr39 fitted by nlme::gnls):
    #
    #   P(t)   = expit(pla(t) + (TNF - mTNF) * ptnf + sum_d term_d)
    #   term_d = (Edrug_d * (cort / mC)^ecor * (dur / mD)^edur * (t != 0)
    #             + (age - mAge) * eage) * emtime
    #   emtime = 1 - exp(-exp(kclass4) * t) on a JAK-inhibitor arm, else 1
    #
    # The sum runs over all 13 drug terms of the code on EVERY arm: the drug
    # indicator gates Edrug_d but not the age term, so the age term enters 13
    # times. pla(t) is a pre-computed restricted-cubic-spline column of the
    # analysis dataset and the dataset means are not published; see model().
    # ========================================================================

    # ---- Covariate effects ---------------------------------------------------
    cov_prior_tnf_pct_pbo <- -2.90e-3
    label("Additive effect of prior anti-TNF percentage on the placebo logit (1/%)")
    # Table 2 'COV TNF (on E0)', clinical response = -2.90e-3 (-4.65e-3,
    # -1.16e-3); footnote e (proportional, i.e. additive Equation 10, model).
    cov_age_emax <- -2.31e-3
    label("Additive age effect on the logit per drug term of the source code; enters 13 times (1/year)")
    # Table 2 'COV age (on E drug)', clinical response = -2.31e-3 (-5.17e-3,
    # 5.53e-4); footnote e.
    cov_conmed_steroid_pct_emax <- -0.759
    label("Power exponent on concomitant corticosteroid percentage, on every drug effect (unitless)")
    # Table 2 'COV corticosteroid (on E drug)', clinical response = -0.759
    # (-1.07, -0.444); footnote d (power model).
    cov_t_diag_uc_emax <- -0.829
    label("Power exponent on disease duration, on every drug effect (unitless)")
    # Table 2 'COV duration (on E drug)', clinical response = -0.829 (-1.26,
    # -0.395); footnote d.

    # ---- Drug effects (Table 2, 'Dose-response model') ----
    emax_infliximab <- 1.03
    label("Effect of infliximab at any dose; logit scale (unitless)")
    # Table 2 'Infliximab', clinical response = 1.03 (0.852, 1.22).
    emax_adalimumab <- 0.704
    label("Effect of adalimumab at any dose; logit scale (unitless)")
    # Table 2 'Adalimumab', clinical response = 0.704 (0.618, 0.790).
    emax_golimumab <- 0.616
    label("Effect of golimumab at any dose; logit scale (unitless)")
    # Table 2 'Golimumab', clinical response = 0.616 (0.425, 0.807).
    emax_vedolizumab <- 1.15
    label("Effect of vedolizumab at any dose; logit scale (unitless)")
    # Table 2 'Vedolizumab', clinical response = 1.15 (1.01, 1.29).
    emax_etrolizumab <- 0.661
    label("Effect of etrolizumab at any dose; logit scale (unitless)")
    # Table 2 'Etrolizumab', clinical response = 0.661 (0.477, 0.845).
    emax_ustekinumab <- 1.30
    label("Effect of ustekinumab at any dose; logit scale (unitless)")
    # Table 2 'Ustekinumab', clinical response = 1.30 (1.01, 1.59).
    emax_mirikizumab <- 1.27
    label("Effect of mirikizumab at any dose; logit scale (unitless)")
    # Table 2 'Mirikizumab', clinical response = 1.27 (1.07, 1.46).
    emax_tofacitinib <- 1.88
    label("Maximum effect of tofacitinib at any dose; logit scale (unitless)")
    # Table 2 'Tofacitinib', clinical response = 1.88 (1.28, 2.47).
    slope_filgotinib <- 6.87e-3
    label("Linear dose-response slope of filgotinib; logit scale (1/mg)")
    # Table 2 'Filgotinib', clinical response = 6.87e-3 (5.09e-3, 8.66e-3);
    # footnote b (linear dose-response).
    emax_upadacitinib <- 0.234
    label("Maximum effect of upadacitinib 7.5, 15 or 30 mg once daily; logit scale (unitless)")
    # Table 2 'Upadacitinib' (footnote c: 7.5/15/30 mg once daily), clinical
    # response = 0.234 (-0.762, 1.23).
    emax_upadacitinib45 <- 2.90
    label("Maximum effect of upadacitinib 45 mg once daily; logit scale (unitless)")
    # Table 2 'Upadacitinib 45 mg', clinical response = 2.90 (2.004, 3.79).
    emax_ozanimod <- 0.428
    label("Effect of ozanimod at any dose; logit scale (unitless)")
    # Table 2 'Ozanimod', clinical response = 0.428 (0.263, 0.594).
    slope_etrasimod <- 0.544
    label("Linear dose-response slope of etrasimod; logit scale (1/mg)")
    # Table 2 'Etrasimod', clinical response = 0.544 (0.442, 0.646); footnote
    # b and footnote c ('Emax of any dose of etrasimod = etrasimod (slope) *
    # dose').

    # ---- Onset of the JAK-inhibitor effect (Table 2 'Time-course model') ----
    lkdrug_jak <- log(0.103)
    label("Log onset rate constant shared by the JAK inhibitors; back-transform 0.103 /week (1/week)")
    # Table 2 'k JAK inhibitor', clinical response = 0.103 (6.79e-2, 0.157).
    # Code: exp(kclass4). Results: 'the ET90 of the JAK inhibitor was
    # estimated as 22.4 weeks' = log(10) / 0.103.

    # ---- Residual error ------------------------------------------------------
    addSd <- fixed(1)
    label("Multiplier on the binomial SE sqrt(P*(1-P)/N_ARM) giving the arm residual SD; NOT REPORTED in the source; 1 = binomial sampling error only (unitless)")
    # Equation 9: OBS = P + sqrt(P*(1 - P)/N) * epsilon. The gnls residual
    # standard error is not reported; 1 reproduces pure binomial sampling of
    # an arm of N_ARM patients. The within-arm compound-symmetry correlation
    # of the source is not carried.
  })

  model({
    # ---- Placebo at the paper's simulation population ------------------------
    # The source's placebo, pla(t), is a restricted cubic spline supplied to
    # gnls as a data column; its knots and coefficients are not published.
    # pbo_pct is the dashed placebo curve of Figure 4B (percent, digitised by
    # the maintainers at the knots below and interpolated linearly), i.e. the
    # whole placebo-arm prediction at disease duration 7 years, age 40 years,
    # 50% prior anti-TNF and 50% corticosteroids. It is held constant before
    # 0.5 and after 60 weeks, outside the plotted range.
    if (t < 0.5) {
      pbo_pct <- 3.52
    } else if (t < 1) {
      pbo_pct <- 3.52 + (7.18 - 3.52) * (t - 0.5) / 0.5
    } else if (t < 1.5) {
      pbo_pct <- 7.18 + (10.68 - 7.18) * (t - 1) / 0.5
    } else if (t < 2) {
      pbo_pct <- 10.68 + (14.10 - 10.68) * (t - 1.5) / 0.5
    } else if (t < 3) {
      pbo_pct <- 14.10 + (20.28 - 14.10) * (t - 2) / 1
    } else if (t < 4) {
      pbo_pct <- 20.28 + (25.66 - 20.28) * (t - 3) / 1
    } else if (t < 5) {
      pbo_pct <- 25.66 + (29.49 - 25.66) * (t - 4) / 1
    } else if (t < 6) {
      pbo_pct <- 29.49 + (31.71 - 29.49) * (t - 5) / 1
    } else if (t < 7) {
      pbo_pct <- 31.71 + (32.66 - 31.71) * (t - 6) / 1
    } else if (t < 8) {
      pbo_pct <- 32.66 + (32.88 - 32.66) * (t - 7) / 1
    } else if (t < 9) {
      pbo_pct <- 32.88 + (32.88 - 32.88) * (t - 8) / 1
    } else if (t < 10) {
      pbo_pct <- 32.88 + (32.88 - 32.88) * (t - 9) / 1
    } else if (t < 12) {
      pbo_pct <- 32.88 + (32.47 - 32.88) * (t - 10) / 2
    } else if (t < 14) {
      pbo_pct <- 32.47 + (31.91 - 32.47) * (t - 12) / 2
    } else if (t < 16) {
      pbo_pct <- 31.91 + (31.53 - 31.91) * (t - 14) / 2
    } else if (t < 20) {
      pbo_pct <- 31.53 + (30.55 - 31.53) * (t - 16) / 4
    } else if (t < 24) {
      pbo_pct <- 30.55 + (29.79 - 30.55) * (t - 20) / 4
    } else if (t < 28) {
      pbo_pct <- 29.79 + (28.92 - 29.79) * (t - 24) / 4
    } else if (t < 32) {
      pbo_pct <- 28.92 + (28.14 - 28.92) * (t - 28) / 4
    } else if (t < 36) {
      pbo_pct <- 28.14 + (27.46 - 28.14) * (t - 32) / 4
    } else if (t < 40) {
      pbo_pct <- 27.46 + (26.74 - 27.46) * (t - 36) / 4
    } else if (t < 44) {
      pbo_pct <- 26.74 + (25.99 - 26.74) * (t - 40) / 4
    } else if (t < 48) {
      pbo_pct <- 25.99 + (25.24 - 25.99) * (t - 44) / 4
    } else if (t < 52) {
      pbo_pct <- 25.24 + (24.55 - 25.24) * (t - 48) / 4
    } else if (t < 56) {
      pbo_pct <- 24.55 + (23.84 - 24.55) * (t - 52) / 4
    } else if (t < 60) {
      pbo_pct <- 23.84 + (23.16 - 23.84) * (t - 56) / 4
    } else {
      pbo_pct <- 23.16
    }
    lpbo_ref <- logit(pbo_pct / 100)

    # ---- JAK-class onset (code 'emtime') -------------------------------------
    jak <- (CONMED_TOFACITINIB_DOSE + CONMED_FILGOTINIB_DOSE +
      CONMED_UPADACITINIB_DOSE > 0)
    onJak <- 1 - exp(-exp(lkdrug_jak) * t)
    emtime <- jak * onJak + (1 - jak)

    # ---- Drug effects ----------------------------------------------------------
    edInfliximab <- emax_infliximab * (CONMED_INFLIXIMAB_DOSE > 0)
    edAdalimumab <- emax_adalimumab * (CONMED_ADALIMUMAB_DOSE > 0)
    edGolimumab <- emax_golimumab * (CONMED_GOLIMUMAB_DOSE > 0)
    edVedolizumab <- emax_vedolizumab * (CONMED_VEDOLIZUMAB_DOSE > 0)
    edEtrolizumab <- emax_etrolizumab * (CONMED_ETROLIZUMAB_DOSE > 0)
    edUstekinumab <- emax_ustekinumab * (CONMED_USTEKINUMAB_DOSE > 0)
    edMirikizumab <- emax_mirikizumab * (CONMED_MIRIKIZUMAB_DOSE > 0)
    edTofacitinib <- emax_tofacitinib * (CONMED_TOFACITINIB_DOSE > 0)
    edFilgotinib <- slope_filgotinib * CONMED_FILGOTINIB_DOSE
    edUpadacitinib <- emax_upadacitinib * (CONMED_UPADACITINIB_DOSE > 0) *
      (CONMED_UPADACITINIB_DOSE != 45) +
      emax_upadacitinib45 * (CONMED_UPADACITINIB_DOSE == 45)
    edOzanimod <- emax_ozanimod * (CONMED_OZANIMOD_DOSE > 0)
    edEtrasimod <- slope_etrasimod * CONMED_ETRASIMOD_DOSE

    # Power covariates (Equation 11), re-centred on the simulation population.
    # The source divides by the unpublished dataset means of corticoid and
    # duration; 0.986 is the value of (50 / mean)^ecor * (7 / mean)^edur that
    # the published Figure 4B implies (back-solved by the maintainers from
    # ten digitised drug curves, per-curve medians 0.96 to 1.01; see the
    # vignette).
    covDrug <- 0.986 * (CONMED_STEROID_PCT / 50)^cov_conmed_steroid_pct_emax *
      (T_DIAG_UC / 7)^cov_t_diag_uc_emax

    edrug <- (edInfliximab + edAdalimumab + edGolimumab + edVedolizumab +
      edEtrolizumab + edUstekinumab + edMirikizumab + edTofacitinib +
      edFilgotinib + edUpadacitinib + edOzanimod + edEtrasimod) *
      covDrug * emtime * (t > 0)

    # The code adds (age - mean age) * eage inside each of its 13 drug terms
    # whatever the arm, and multiplies it by emtime. Re-centred on age 40; the
    # unpublished dataset mean age is taken as the 41.2-year overall mean of
    # Results 'Database overview' (it matters only on a JAK arm, through
    # emtime).
    ageEff <- 13 * cov_age_emax * ((AGE - 41.2) * emtime - (40 - 41.2))

    # Prior anti-TNF on the placebo term, re-centred on 50%.
    tnfEff <- cov_prior_tnf_pct_pbo * (PRIOR_TNF_PCT - 50)

    lp_clinresp <- lpbo_ref + tnfEff + ageEff + edrug
    prob_clinresp <- expit(lp_clinresp)

    # Equation 9: the residual SD is addSd times the binomial standard error.
    sdArm <- addSd * sqrt(prob_clinresp * (1 - prob_clinresp) / N_ARM)
    prob_clinresp ~ add(sdArm)
  })
}
