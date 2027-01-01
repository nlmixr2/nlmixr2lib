Yu_2024_ulcerativeColitis_endoimp_mbma <- function() {
  description <- paste0(
    "MBMA. Longitudinal model-based meta-analysis of the proportion of ",
    "patients with ENDOSCOPIC IMPROVEMENT in adults with moderate-to-severe ",
    "ulcerative colitis, fitted to study-arm summary data from 34 randomised ",
    "controlled trials of 12 biologics and small targeted molecules ",
    "(infliximab, adalimumab, golimumab, vedolizumab, etrolizumab, ",
    "ustekinumab, mirikizumab, tofacitinib, filgotinib, upadacitinib, ",
    "ozanimod, etrasimod). The logit of the arm improvement rate is the sum ",
    "of a placebo time course and one time-constant drug term per treatment, ",
    "P = expit(E0(t) + Edrug). The source fits the placebo as a restricted ",
    "cubic spline it does not publish; here it is the published simulated ",
    "placebo curve (Figure 4C) digitised and interpolated linearly, at the ",
    "paper's simulation population (disease duration 7 years, 50% prior ",
    "anti-TNF). Upadacitinib and etrasimod have a linear dose-response, the ",
    "other drugs one effect for every dose. Covariates: disease duration as ",
    "a power on the placebo term, and prior anti-TNF exposure and disease ",
    "duration additively on the logit. Dose enters through one ",
    "CONMED_<drug>_DOSE column per drug (0 = not received); there is no PK ",
    "layer and no rxode2 dose event. Simulation scope is STUDY-ARM-MEAN ",
    "outcomes, NOT individual patients; valid over weeks 1-60. Companion ",
    "models of the same paper: Yu_2024_ulcerativeColitis_clinrem_mbma, ",
    "Yu_2024_ulcerativeColitis_clinresp_mbma."
  )
  reference <- paste0(
    "Yu B, Jin S, Han J, Xu J, Zhang S, Li Y, Ma X, Wang X, Zhao L. ",
    "Quantitative evaluation of the time-course and efficacy of targeted ",
    "agents for ulcerative colitis. Front Pharmacol. 2024;15:1399963. ",
    "doi:10.3389/fphar.2024.1399963. PMC11188356. Structural model: Methods ",
    "'Model development' Equations 1-11 and the 'R code of endoscopic ",
    "improvement model' in Supplementary Material DataSheet 1 (nlme::gnls). ",
    "Parameter estimates: Table 2 'Endoscopic improvement'. Placebo time ",
    "course: digitised from Figure 4C."
  )
  vignette <- "Yu_2024_ulcerativeColitis_mbma"

  units <- list(
    time = "week (weeks since the first dose)",
    dosing = "mg (graded for upadacitinib and etrasimod; see the covariateData notes. This model consumes NO rxode2 dose events.)",
    concentration = "probability/arm (prob_endoimp is the STUDY-ARM proportion of patients with endoscopic improvement, 0-1; it is NOT a drug concentration)"
  )

  covariateData <- list(
    T_DIAG_UC = list(
      description = "Study-arm mean duration of ulcerative colitis at study entry.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "TRIAL-ARM-LEVEL. Enters twice (supplement model code cr42): as (T_DIAG_UC / mean)^-1.24 multiplying the placebo logit, and additively as (T_DIAG_UC - mean) * -5.38e-4 inside each of the 12 drug terms of the code on every arm. Re-centred on the paper's 7-year simulation population; see model() for the unpublished dataset mean.",
      source_name = "duration (supplement model code); 'disease duration' (Table 1, Table 2)"
    ),
    PRIOR_TNF_PCT = list(
      description = "Percentage of the study arm with prior anti-TNF exposure.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "TRIAL-ARM-LEVEL, percent 0-100, divided by 100 inside model(). Enters additively as (fraction - mean) * -2.85e-2 inside each of the 12 drug terms of the code on every arm (Table 2 'COV TNF (on E drug)'); read on the fraction scale because on the percent scale the 12-fold term would move the logit by about 34 units across the 0-100% range of the trials. Re-centred on the paper's 50% simulation population.",
      source_name = "TNF (supplement model code); 'Prior anti-TNF therapy (%)' (Table 1)"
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
      notes = "STEP: only > 0 is read ('(flag==10)'). Trial regimens 10 or 15 mg twice daily (the phase 2 trial reports no endoscopic improvement).",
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
      description = "Upadacitinib once-daily dose in the study arm; 0 if the arm did not receive upadacitinib. JAK1 inhibitor.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "GRADED: linear dose-response, effect = slope_upadacitinib * CONMED_UPADACITINIB_DOSE (code 'supa*dose'). Trial regimens 7.5, 15, 30 or 45 mg once daily.",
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
      notes = "GRADED: linear dose-response, effect = 0.442 * CONMED_ETRASIMOD_DOSE (code 'setra*dose'). Trial regimens 1 or 2 mg once daily.",
      source_name = "dose with flag = 14 (supplement model code)"
    )
  )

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
    CONMED_STEROID_PCT = list(
      description = "Percentage of the study arm on concomitant corticosteroids.",
      units = "%",
      type = "continuous",
      notes = "Screened but retained only in the clinical response model."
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
    notes = "MBMA at the STUDY-ARM level: 35 trials, 95 treatment arms and 15,585 patients in total (Results 'Database overview'), of which 34 trials report endoscopic improvement. Female percentage is 100 minus the 59.3% male of Results 'Database overview'. The final model has no between-study random effect (the published gnls() code has none); arm-level residuals carry a within-arm compound-symmetry correlation that this model does not encode."
  )

  ini({
    # ========================================================================
    # Structure (Methods Equations 1-11 and the supplement 'R code of
    # endoscopic improvement model', function cr42 fitted by nlme::gnls):
    #
    #   P(t)   = expit(pla(t) * (dur / mD)^pdur + sum_d term_d)
    #   term_d = Edrug_d * (t != 0) + (TNF - mT) * etnf + (dur - mD) * edur
    #
    # The sum runs over all 12 drug terms of the code on EVERY arm: the drug
    # indicator gates Edrug_d but not the covariate part, which therefore
    # enters 12 times. Table 2 notes 'no time course of drug efficacy'. pla(t)
    # is a pre-computed restricted-cubic-spline column of the analysis dataset
    # and the dataset means are not published; see model().
    # ========================================================================

    # ---- Covariate effects ---------------------------------------------------
    cov_t_diag_uc_pbo <- -1.24
    label("Power exponent on disease duration, on the placebo logit (unitless)")
    # Table 2 'COV duration (on E0)', endoscopic improvement = -1.24 (-1.60,
    # -0.873); footnote d (power model).
    cov_t_diag_uc_emax <- -5.38e-4
    label("Additive disease-duration effect on the logit per drug term of the source code; enters 12 times (1/year)")
    # Table 2 'COV duration (on E drug)', endoscopic improvement = -5.38e-4
    # (-7.20e-4, -3.55e-4); footnote e (proportional, i.e. additive
    # Equation 10, model).
    cov_prior_tnf_pct_emax <- -2.85e-2
    label("Additive prior anti-TNF effect on the logit per drug term of the source code, per unit FRACTION; enters 12 times (unitless)")
    # Table 2 'COV TNF (on E drug)', endoscopic improvement = -2.85e-2
    # (-3.82e-2, -1.88e-2); footnote e.

    # ---- Drug effects (Table 2, 'Dose-response model') ----
    emax_infliximab <- 1.22
    label("Effect of infliximab at any dose; logit scale (unitless)")
    # Table 2 'Infliximab', endoscopic improvement = 1.22 (1.07, 1.37).
    emax_adalimumab <- 0.586
    label("Effect of adalimumab at any dose; logit scale (unitless)")
    # Table 2 'Adalimumab', endoscopic improvement = 0.586 (0.453, 0.718).
    emax_golimumab <- 1.12
    label("Effect of golimumab at any dose; logit scale (unitless)")
    # Table 2 'Golimumab', endoscopic improvement = 1.12 (0.880, 1.37).
    emax_vedolizumab <- 1.18
    label("Effect of vedolizumab at any dose; logit scale (unitless)")
    # Table 2 'Vedolizumab', endoscopic improvement = 1.18 (0.947, 1.40).
    emax_etrolizumab <- 0.715
    label("Effect of etrolizumab at any dose; logit scale (unitless)")
    # Table 2 'Etrolizumab', endoscopic improvement = 0.715 (0.529, 0.900).
    emax_ustekinumab <- 0.751
    label("Effect of ustekinumab at any dose; logit scale (unitless)")
    # Table 2 'Ustekinumab', endoscopic improvement = 0.751 (0.463, 1.04).
    emax_mirikizumab <- 0.763
    label("Effect of mirikizumab at any dose; logit scale (unitless)")
    # Table 2 'Mirikizumab', endoscopic improvement = 0.763 (0.559, 0.967).
    emax_tofacitinib <- 0.732
    label("Effect of tofacitinib at any dose; logit scale (unitless)")
    # Table 2 'Tofacitinib', endoscopic improvement = 0.732 (0.508, 0.957).
    emax_filgotinib <- 0.721
    label("Effect of filgotinib at any dose; logit scale (unitless)")
    # Table 2 'Filgotinib', endoscopic improvement = 0.721 (0.551, 0.892).
    slope_upadacitinib <- 3.13e-2
    label("Linear dose-response slope of upadacitinib; logit scale (1/mg)")
    # Table 2 'Upadacitinib' and 'Upadacitinib 45 mg', endoscopic improvement
    # print 3.18e-2 (95% CI 2.52e-2, 3.74e-2; bootstrap median 3.14e-2).
    # 3.13e-2 is used: it is the midpoint of the printed Wald interval (every
    # other Table 2 estimate sits at its interval midpoint), it reproduces
    # the Results text value for upadacitinib 45 mg at week 12 (50.8%) where
    # 3.18e-2 gives 51.3%, and it matches all four upadacitinib curves of
    # Figure 4C; see the vignette.
    emax_ozanimod <- 0.348
    label("Effect of ozanimod at any dose; logit scale (unitless)")
    # Table 2 'Ozanimod', endoscopic improvement = 0.348 (0.0946, 0.601).
    slope_etrasimod <- 0.442
    label("Linear dose-response slope of etrasimod; logit scale (1/mg)")
    # Table 2 'Etrasimod', endoscopic improvement = 0.442 (0.333, 0.552);
    # footnote b (linear dose-response).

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
    # pbo_pct is the dashed placebo curve of Figure 4C (percent, digitised by
    # the maintainers at the knots below and interpolated linearly), i.e. the
    # whole placebo-arm prediction at disease duration 7 years and 50% prior
    # anti-TNF. It is held constant before 0.5 and after 60 weeks, outside
    # the plotted range.
    if (t < 0.5) {
      pbo_pct <- 1.31
    } else if (t < 1) {
      pbo_pct <- 1.31 + (2.80 - 1.31) * (t - 0.5) / 0.5
    } else if (t < 1.5) {
      pbo_pct <- 2.80 + (4.24 - 2.80) * (t - 1) / 0.5
    } else if (t < 2) {
      pbo_pct <- 4.24 + (5.64 - 4.24) * (t - 1.5) / 0.5
    } else if (t < 3) {
      pbo_pct <- 5.64 + (8.32 - 5.64) * (t - 2) / 1
    } else if (t < 4) {
      pbo_pct <- 8.32 + (10.87 - 8.32) * (t - 3) / 1
    } else if (t < 5) {
      pbo_pct <- 10.87 + (13.28 - 10.87) * (t - 4) / 1
    } else if (t < 6) {
      pbo_pct <- 13.28 + (15.34 - 13.28) * (t - 5) / 1
    } else if (t < 7) {
      pbo_pct <- 15.34 + (17.05 - 15.34) * (t - 6) / 1
    } else if (t < 8) {
      pbo_pct <- 17.05 + (18.18 - 17.05) * (t - 7) / 1
    } else if (t < 9) {
      pbo_pct <- 18.18 + (18.94 - 18.18) * (t - 8) / 1
    } else if (t < 10) {
      pbo_pct <- 18.94 + (19.39 - 18.94) * (t - 9) / 1
    } else if (t < 12) {
      pbo_pct <- 19.39 + (20.15 - 19.39) * (t - 10) / 2
    } else if (t < 14) {
      pbo_pct <- 20.15 + (20.76 - 20.15) * (t - 12) / 2
    } else if (t < 16) {
      pbo_pct <- 20.76 + (21.19 - 20.76) * (t - 14) / 2
    } else if (t < 20) {
      pbo_pct <- 21.19 + (21.78 - 21.19) * (t - 16) / 4
    } else if (t < 24) {
      pbo_pct <- 21.78 + (21.93 - 21.78) * (t - 20) / 4
    } else if (t < 28) {
      pbo_pct <- 21.93 + (21.62 - 21.93) * (t - 24) / 4
    } else if (t < 32) {
      pbo_pct <- 21.62 + (21.03 - 21.62) * (t - 28) / 4
    } else if (t < 36) {
      pbo_pct <- 21.03 + (20.17 - 21.03) * (t - 32) / 4
    } else if (t < 40) {
      pbo_pct <- 20.17 + (19.09 - 20.17) * (t - 36) / 4
    } else if (t < 44) {
      pbo_pct <- 19.09 + (17.83 - 19.09) * (t - 40) / 4
    } else if (t < 48) {
      pbo_pct <- 17.83 + (16.47 - 17.83) * (t - 44) / 4
    } else if (t < 52) {
      pbo_pct <- 16.47 + (15.05 - 16.47) * (t - 48) / 4
    } else if (t < 56) {
      pbo_pct <- 15.05 + (13.64 - 15.05) * (t - 52) / 4
    } else if (t < 60) {
      pbo_pct <- 13.64 + (12.14 - 13.64) * (t - 56) / 4
    } else {
      pbo_pct <- 12.14
    }
    lpbo_ref <- logit(pbo_pct / 100)

    # ---- Covariates ------------------------------------------------------------
    # The code adds (TNF - mT) * etnf + (dur - mD) * edur inside each of its
    # 12 drug terms whatever the arm, and multiplies the placebo spline by
    # (dur / mD)^pdur. Re-centred on the simulation population (TNF fraction
    # 0.5, 7 years) this is exact except for kRef, the 12-fold covariate term
    # at that population, which needs the unpublished dataset means; they are
    # taken as the Table 1 'Total' medians, 22.4% prior anti-TNF and 7.1
    # years. kRef only matters when T_DIAG_UC differs from 7 years.
    tnfFrac <- PRIOR_TNF_PCT / 100
    kRef <- 12 * ((0.5 - 0.224) * cov_prior_tnf_pct_emax +
      (7 - 7.1) * cov_t_diag_uc_emax)
    pboEff <- (lpbo_ref - kRef) * (T_DIAG_UC / 7)^cov_t_diag_uc_pbo + kRef
    covEff <- 12 * ((tnfFrac - 0.5) * cov_prior_tnf_pct_emax +
      (T_DIAG_UC - 7) * cov_t_diag_uc_emax)

    # ---- Drug effects ----------------------------------------------------------
    edInfliximab <- emax_infliximab * (CONMED_INFLIXIMAB_DOSE > 0)
    edAdalimumab <- emax_adalimumab * (CONMED_ADALIMUMAB_DOSE > 0)
    edGolimumab <- emax_golimumab * (CONMED_GOLIMUMAB_DOSE > 0)
    edVedolizumab <- emax_vedolizumab * (CONMED_VEDOLIZUMAB_DOSE > 0)
    edEtrolizumab <- emax_etrolizumab * (CONMED_ETROLIZUMAB_DOSE > 0)
    edUstekinumab <- emax_ustekinumab * (CONMED_USTEKINUMAB_DOSE > 0)
    edMirikizumab <- emax_mirikizumab * (CONMED_MIRIKIZUMAB_DOSE > 0)
    edTofacitinib <- emax_tofacitinib * (CONMED_TOFACITINIB_DOSE > 0)
    edFilgotinib <- emax_filgotinib * (CONMED_FILGOTINIB_DOSE > 0)
    edUpadacitinib <- slope_upadacitinib * CONMED_UPADACITINIB_DOSE
    edOzanimod <- emax_ozanimod * (CONMED_OZANIMOD_DOSE > 0)
    edEtrasimod <- slope_etrasimod * CONMED_ETRASIMOD_DOSE

    edrug <- (edInfliximab + edAdalimumab + edGolimumab + edVedolizumab +
      edEtrolizumab + edUstekinumab + edMirikizumab + edTofacitinib +
      edFilgotinib + edUpadacitinib + edOzanimod + edEtrasimod) * (t > 0)

    lp_endoimp <- pboEff + covEff + edrug
    prob_endoimp <- expit(lp_endoimp)

    # Equation 9: the residual SD is addSd times the binomial standard error.
    sdArm <- addSd * sqrt(prob_endoimp * (1 - prob_endoimp) / N_ARM)
    prob_endoimp ~ add(sdArm)
  })
}
