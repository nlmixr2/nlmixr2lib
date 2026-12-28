Yu_2024_ulcerativeColitis_clinrem_mbma <- function() {
  description <- paste0(
    "MBMA. Longitudinal model-based meta-analysis of the proportion of ",
    "patients in CLINICAL REMISSION in adults with moderate-to-severe ",
    "ulcerative colitis, fitted to study-arm summary data from 30 randomised ",
    "controlled trials of 11 biologics and small targeted molecules ",
    "(infliximab, adalimumab, golimumab, vedolizumab, etrolizumab, ",
    "ustekinumab, mirikizumab, tofacitinib, filgotinib, upadacitinib, ",
    "ozanimod). The logit of the arm remission rate is the sum of an ",
    "exponential placebo time course and one drug term per treatment, P = ",
    "expit(E0(t) + Edrug(t)). Each drug carries its own dose-independent ",
    "maximum effect; adalimumab, filgotinib and ozanimod reach it with a ",
    "first-order onset, the other drugs at once. The arm-mean disease ",
    "duration (T_DIAG_UC) acts as a power covariate on both the placebo and ",
    "the drug terms. Dose enters through one CONMED_<drug>_DOSE column per ",
    "drug (0 = not received); there is no PK layer and no rxode2 dose event. ",
    "Simulation scope is STUDY-ARM-MEAN outcomes, NOT individual patients. ",
    "Companion models of the same paper: ",
    "Yu_2024_ulcerativeColitis_clinresp_mbma, ",
    "Yu_2024_ulcerativeColitis_endoimp_mbma."
  )
  reference <- paste0(
    "Yu B, Jin S, Han J, Xu J, Zhang S, Li Y, Ma X, Wang X, Zhao L. ",
    "Quantitative evaluation of the time-course and efficacy of targeted ",
    "agents for ulcerative colitis. Front Pharmacol. 2024;15:1399963. ",
    "doi:10.3389/fphar.2024.1399963. PMC11188356. Structural model: Methods ",
    "'Model development' Equations 1-11 and the 'R code of clinical remission ",
    "model' in Supplementary Material DataSheet 1 (nlme::gnls). Parameter ",
    "estimates: Table 2 'Clinical remission' and Results 'Clinical remission ",
    "model' (placebo parameters and the 7.53-year duration reference)."
  )
  vignette <- "Yu_2024_ulcerativeColitis_mbma"

  units <- list(
    time = "week (weeks since the first dose; the onset rate constants are in 1/week)",
    dosing = "mg (only CONMED_<drug>_DOSE > 0 is read in this model; see the covariateData notes. This model consumes NO rxode2 dose events.)",
    concentration = "probability/arm (prob_clinrem is the STUDY-ARM proportion of patients in clinical remission, 0-1; it is NOT a drug concentration)"
  )

  covariateData <- list(
    T_DIAG_UC = list(
      description = "Study-arm mean duration of ulcerative colitis at study entry.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "TRIAL-ARM-LEVEL. Enters as (T_DIAG_UC / 7.53)^theta on the placebo logit (theta 0.695) and on every drug effect (theta 0.589); 7.53 years is the dataset mean stated in Results 'Clinical remission model' (the code normalises by mean(CLREM$duration)). The paper simulates a 7-year population.",
      source_name = "duration (supplement model code); 'disease duration' (Table 1, Table 2)"
    ),
    N_ARM = list(
      description = "Number of patients contributing to the study-arm proportion at a given visit.",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = "Study-design quantity supplied per observation row; weights the residual by the binomial standard error sqrt(P*(1 - P)/N) (Equation 9; model code varPower(fixed = 0.5) on fitted*(1 - fitted)/no). It does not affect the typical-value prediction.",
      source_name = "no (supplement model code); N_ij (Equations 1 and 9)"
    ),
    CONMED_INFLIXIMAB_DOSE = list(
      description = "Infliximab dose in the study arm; 0 if the arm did not receive infliximab. TNF-alpha inhibitor.",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read (one effect for every regimen, '(flag==2)' in the model code). Trial regimens 3.5, 5 or 10 mg/kg IV at weeks 0, 2, 6 then q8w (Supplementary Table S1).",
      source_name = "dose with flag = 2 (supplement model code)"
    ),
    CONMED_ADALIMUMAB_DOSE = list(
      description = "Adalimumab dose in the study arm; 0 if the arm did not receive adalimumab. TNF-alpha inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==3)'). Trial regimens 160/80 mg or 80/40 mg induction then 40 mg every other week, or 160 mg weekly x4 then 40 mg (Supplementary Table S1).",
      source_name = "dose with flag = 3 (supplement model code)"
    ),
    CONMED_GOLIMUMAB_DOSE = list(
      description = "Golimumab dose in the study arm; 0 if the arm did not receive golimumab. TNF-alpha inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==4)'). Trial regimens 100/50, 200/100 and 400/200 mg SC at weeks 0/2 (PURSUIT-SC).",
      source_name = "dose with flag = 4 (supplement model code)"
    ),
    CONMED_VEDOLIZUMAB_DOSE = list(
      description = "Vedolizumab dose in the study arm; 0 if the arm did not receive vedolizumab. Integrin alpha4beta7 inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==5)'). Trial regimen 300 mg IV at weeks 0, 2 (then q8w).",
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
      notes = "STEP: only > 0 is read ('(flag==7)'). Trial regimens 130 mg or about 6 mg/kg IV induction (UNIFI); Results 'Database overview' normalises ustekinumab dosing to a 70 kg patient.",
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
      notes = "STEP: only > 0 is read ('(flag==10)'). Trial regimens 0.5, 3, 10 or 15 mg twice daily.",
      source_name = "dose with flag = 10 (supplement model code)"
    ),
    CONMED_FILGOTINIB_DOSE = list(
      description = "Filgotinib dose in the study arm; 0 if the arm did not receive filgotinib. JAK1 inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==11)'). Trial regimens 100 or 200 mg once daily.",
      source_name = "dose with flag = 11 (supplement model code)"
    ),
    CONMED_UPADACITINIB_DOSE = list(
      description = "Upadacitinib dose in the study arm; 0 if the arm did not receive upadacitinib. JAK1 inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==12)'). Trial regimens 7.5, 15, 30 or 45 mg once daily.",
      source_name = "dose with flag = 12 (supplement model code)"
    ),
    CONMED_OZANIMOD_DOSE = list(
      description = "Ozanimod dose in the study arm; 0 if the arm did not receive ozanimod. S1P receptor modulator.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "STEP: only > 0 is read ('(flag==13)'). Trial regimens 0.5 or 1 mg once daily.",
      source_name = "dose with flag = 13 (supplement model code)"
    )
  )

  # Screened (Methods 'Model development': age, weight, disease duration, site
  # of disease, percentage of males, baseline disease activity, prior and
  # concomitant medications) but not retained in this endpoint's final model.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Study-arm mean age.",
      units = "years",
      type = "continuous",
      notes = "Screened but retained only in the clinical response model (Yu_2024_ulcerativeColitis_clinresp_mbma)."
    ),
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
    ),
    PRIOR_TNF_PCT = list(
      description = "Percentage of the study arm with prior anti-TNF exposure.",
      units = "%",
      type = "continuous",
      notes = "Screened but retained only in the clinical response and endoscopic improvement models."
    ),
    CONMED_STEROID_PCT = list(
      description = "Percentage of the study arm on concomitant corticosteroids.",
      units = "%",
      type = "continuous",
      notes = "Screened but retained only in the clinical response model."
    )
  )

  paper_specific_parameters <- c(
    "a_pbo",
    "b_pbo",
    "lkdrug_filgotinib",
    "lkdrug_ozanimod"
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
    notes = "MBMA at the STUDY-ARM level: 35 trials, 95 treatment arms and 15,585 patients in total (Results 'Database overview'), of which 30 trials report clinical remission. Female percentage is 100 minus the 59.3% male of Results 'Database overview'. The final model has no between-study random effect (the published gnls() code has none); arm-level residuals carry a within-arm compound-symmetry correlation that this model does not encode."
  )

  ini({
    # ========================================================================
    # Structure (Methods Equations 1-7 and the supplement 'R code of clinical
    # remission model', function cr99 fitted by nlme::gnls):
    #
    #   P(t)  = expit(E0(t) + Edrug(t))
    #   E0(t) = (B + A * (1 - exp(-exp(kp) * t))) * (dur / 7.53)^pduration
    #   Edrug = Emax_drug * f_drug(t) * (dur / 7.53)^edur * (t != 0)
    #   f_drug(t) = 1 - exp(-exp(k_drug) * t) for adalimumab, filgotinib and
    #               ozanimod, 1 for every other drug.
    #
    # Table 2 prints the rate constants back-transformed (exp(k)); their 95%
    # CIs are symmetric on the log scale, matching the code's exp() form.
    # ========================================================================

    # ---- Placebo (Results 'Clinical remission model', Equation 4) ----------
    a_pbo <- -39.26
    label("Intercept of the placebo effect on the remission logit scale; paper: B (unitless)")
    # Results 'Clinical remission model': 'intercept estimated as -39.26
    # (95CI%: -142.73-64.22)'. Code parameter 'ba'.
    b_pbo <- 37.04
    label("Asymptote (plateau increment) of the placebo effect on the remission logit scale; paper: A (unitless)")
    # Results 'Clinical remission model': 'asymptote estimated as 37.04
    # (95CI%: -66.38-140.45)'. Code parameter 'A'.
    lkplacebo <- log(0.66)
    label("Log of the placebo onset rate constant; back-transform 0.66 /week (1/week)")
    # Results 'Clinical remission model': 'rate constant estimated as 0.66
    # (95%CI: 0.34-1.27)'. Code: exp(kp).

    # ---- Covariate effects (power form, Equation 11) -----------------------
    cov_t_diag_uc_pbo <- 0.695
    label("Power exponent on disease duration over 7.53 years, on the placebo logit (unitless)")
    # Table 2 'COV duration (on E0)', clinical remission = 0.695 (0.385, 1.01).
    cov_t_diag_uc_emax <- 0.589
    label("Power exponent on disease duration over 7.53 years, on every drug effect (unitless)")
    # Table 2 'COV duration (on E drug)', clinical remission = 0.589
    # (-4.55e-2, 1.22).

    # ---- Drug effects (Table 2, 'Dose-response model', footnote a: one Emax
    # for every dose regimen) ----
    emax_infliximab <- 1.48
    label("Effect of infliximab at any dose; logit scale (unitless)")
    # Table 2 'Infliximab', clinical remission = 1.48 (1.28, 1.67).
    emax_adalimumab <- 0.864
    label("Maximum effect of adalimumab at any dose; logit scale (unitless)")
    # Table 2 'Adalimumab', clinical remission = 0.864 (0.609, 1.12).
    emax_golimumab <- 1.35
    label("Effect of golimumab at any dose; logit scale (unitless)")
    # Table 2 'Golimumab', clinical remission = 1.35 (0.930, 1.78).
    emax_vedolizumab <- 1.24
    label("Effect of vedolizumab at any dose; logit scale (unitless)")
    # Table 2 'Vedolizumab', clinical remission = 1.24 (1.01, 1.47).
    emax_etrolizumab <- 0.859
    label("Effect of etrolizumab at any dose; logit scale (unitless)")
    # Table 2 'Etrolizumab', clinical remission = 0.859 (0.629, 1.09).
    emax_ustekinumab <- 0.864
    label("Effect of ustekinumab at any dose; logit scale (unitless)")
    # Table 2 'Ustekinumab', clinical remission = 0.864 (0.564, 1.16).
    emax_mirikizumab <- 1.06
    label("Effect of mirikizumab at any dose; logit scale (unitless)")
    # Table 2 'Mirikizumab', clinical remission = 1.06 (0.832, 1.29).
    emax_tofacitinib <- 1.15
    label("Effect of tofacitinib at any dose; logit scale (unitless)")
    # Table 2 'Tofacitinib', clinical remission = 1.15 (0.911, 1.39).
    emax_filgotinib <- 1.54
    label("Maximum effect of filgotinib at any dose; logit scale (unitless)")
    # Table 2 'Filgotinib', clinical remission = 1.54 (1.20, 1.88).
    emax_upadacitinib <- 1.35
    label("Effect of upadacitinib at any dose; logit scale (unitless)")
    # Table 2 'Upadacitinib' and 'Upadacitinib 45 mg', clinical remission =
    # 1.35 (1.10, 1.60) in both rows: one effect for every dose (code 'emupa').
    emax_ozanimod <- 0.934
    label("Maximum effect of ozanimod at any dose; logit scale (unitless)")
    # Table 2 'Ozanimod', clinical remission = 0.934 (0.153, 1.71).

    # ---- Onset of drug effect (Table 2 'Time-course model', Equation 6) ----
    lkdrug_adalimumab <- log(0.198)
    label("Log adalimumab onset rate constant; back-transform 0.198 /week (1/week)")
    # Table 2 'k adalimumab' = 0.198 (7.66e-2, 0.511). Code: exp(kada).
    lkdrug_filgotinib <- log(0.0476)
    label("Log filgotinib onset rate constant; back-transform 0.0476 /week (1/week)")
    # Table 2 'k filgotinib' = 4.76e-2 (2.42e-2, 9.36e-2). Code: exp(kfil).
    lkdrug_ozanimod <- log(0.0978)
    label("Log ozanimod onset rate constant; back-transform 0.0978 /week (1/week)")
    # Table 2 'k ozanimod' = 9.78e-2 (6.99e-3, 1.37). Code: exp(koza).

    # ---- Residual error ------------------------------------------------------
    addSd <- fixed(1)
    label("Multiplier on the binomial SE sqrt(P*(1-P)/N_ARM) giving the arm residual SD; NOT REPORTED in the source; 1 = binomial sampling error only (unitless)")
    # Equation 9: OBS = P + sqrt(P*(1 - P)/N) * epsilon. The gnls residual
    # standard error (the SD of epsilon) is not reported; 1 reproduces pure
    # binomial sampling of an arm of N_ARM patients. The source also fits a
    # within-arm compound-symmetry correlation, which a per-record rxode2
    # residual cannot carry.
  })

  model({
    # Equation 11 (power form): both terms are scaled by the arm's disease
    # duration over the 7.53-year dataset mean.
    durPbo <- (T_DIAG_UC / 7.53)^cov_t_diag_uc_pbo
    durDrug <- (T_DIAG_UC / 7.53)^cov_t_diag_uc_emax

    # Equation 4: exponential placebo time course on the logit scale.
    kpbo <- exp(lkplacebo)
    e0_clinrem <- (a_pbo + b_pbo * (1 - exp(-kpbo * t))) * durPbo

    # Equation 6 onset for the three drugs with an estimated k; the others
    # act at full effect from the first post-baseline visit.
    onAdalimumab <- 1 - exp(-exp(lkdrug_adalimumab) * t)
    onFilgotinib <- 1 - exp(-exp(lkdrug_filgotinib) * t)
    onOzanimod <- 1 - exp(-exp(lkdrug_ozanimod) * t)

    # One term per drug. An arm supplies a positive dose in exactly one
    # CONMED_<drug>_DOSE column and zero in the rest, so a placebo arm (all
    # columns zero) reduces to the placebo term alone.
    edInfliximab <- emax_infliximab * (CONMED_INFLIXIMAB_DOSE > 0)
    edAdalimumab <- emax_adalimumab * (CONMED_ADALIMUMAB_DOSE > 0) * onAdalimumab
    edGolimumab <- emax_golimumab * (CONMED_GOLIMUMAB_DOSE > 0)
    edVedolizumab <- emax_vedolizumab * (CONMED_VEDOLIZUMAB_DOSE > 0)
    edEtrolizumab <- emax_etrolizumab * (CONMED_ETROLIZUMAB_DOSE > 0)
    edUstekinumab <- emax_ustekinumab * (CONMED_USTEKINUMAB_DOSE > 0)
    edMirikizumab <- emax_mirikizumab * (CONMED_MIRIKIZUMAB_DOSE > 0)
    edTofacitinib <- emax_tofacitinib * (CONMED_TOFACITINIB_DOSE > 0)
    edFilgotinib <- emax_filgotinib * (CONMED_FILGOTINIB_DOSE > 0) * onFilgotinib
    edUpadacitinib <- emax_upadacitinib * (CONMED_UPADACITINIB_DOSE > 0)
    edOzanimod <- emax_ozanimod * (CONMED_OZANIMOD_DOSE > 0) * onOzanimod

    # The code gates every drug term with (week != 0).
    edrug <- (edInfliximab + edAdalimumab + edGolimumab + edVedolizumab +
      edEtrolizumab + edUstekinumab + edMirikizumab + edTofacitinib +
      edFilgotinib + edUpadacitinib + edOzanimod) * durDrug * (t > 0)

    # Equations 2-3: inverse logit of the summed placebo and drug terms.
    lp_clinrem <- e0_clinrem + edrug
    prob_clinrem <- expit(lp_clinrem)

    # Equation 9: the residual SD is addSd times the binomial standard error.
    sdArm <- addSd * sqrt(prob_clinrem * (1 - prob_clinrem) / N_ARM)
    prob_clinrem ~ add(sdArm)
  })
}
