Krishnan_2021_docetaxel_multistate <- function() {
  description <- paste(
    "Joint tumour-growth-inhibition and five-state multistate model of tumour response,",
    "progression, second-line treatment and overall survival in women with HER2-negative",
    "metastatic breast cancer on docetaxel 100 mg/m^2 every 3 weeks (Krishnan 2021; docetaxel",
    "arm of the phase III AVADO trial, 183 patients). Tumour size (sum of longest diameters, mm)",
    "grows exponentially and is shrunk by a K-PD docetaxel amount whose kill rate decays with a",
    "resistance rate constant (Claret-type TGI). Five ODE states carry the occupancy probability",
    "of stable disease (s_stable, the initial state), response (s_response), progression",
    "(s_progression), second-line treatment (s_second_line) and death (s_death, absorbing).",
    "Stable -> response and stable -> progression are Weibull in time since the first dose;",
    "the rest are constant. Stable -> response rises with a larger past-observed decrease in SLD",
    "from baseline (RCFB_SLD, centred at -0.142, the value the Figure 2 week-9 state split",
    "implies), response -> progression with the past-observed relative change between the two",
    "previous SLD measurements (SLD_RELATIVE_CHANGE_PREVIOUS, uncentred), and progression/second",
    "line -> death falls with a longer time to progression (T_PROGRESSION, uncentred, so the",
    "printed lambda35 is the hazard at TTP = 0). Progression -> second line is a",
    "two-subpopulation mixture (MIX_SECOND_LINE) whose membership probability falls with age.",
    "Stable/response -> death are fixed to a gamma-Gompertz-Makeham background mortality from",
    "week 9. IIV on the five TGI parameters only; log-normal residual error on tumour size."
  )
  reference <- paste(
    "Krishnan SM, Friberg LE, Bruno R, Beyer U, Jin JY, Karlsson MO.",
    "Multistate model for pharmacometric analyses of overall survival in HER2-negative breast",
    "cancer patients treated with docetaxel.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(10):1255-1266. doi:10.1002/psp4.12693.",
    "PMID: 34313026; PMCID: PMC8520749. Tumour model: Equations 1-2 and Table 2; multistate",
    "model: Equations 3-8 and Table 3; hazard forms, mixture, Gompertz-Makeham constants and the",
    "week-9 gate from the NONMEM control stream in Supplementary Material S3."
  )
  vignette <- "Krishnan_2021_docetaxel_multistate"

  # Multistate state-occupancy probabilities, same family as the states of
  # Liu_2023_bintrafuspAlfa_multistate.R and Liu_2026_sunitinib_multistate.R.
  paper_specific_compartments <- c(
    "s_stable",
    "s_response",
    "s_progression",
    "s_second_line",
    "s_death"
  )
  paper_specific_parameters <- c(
    "lk_s_progression_s_second_line_nosecondline",
    "lk_s_progression_s_second_line_secondline",
    "lk_s_progression_s_death",
    "lscale_s_stable_s_response",
    "lscale_s_stable_s_progression",
    "lshape_s_stable_s_response",
    "lshape_s_stable_s_progression",
    "lk_s_response_s_progression",
    "cov_sld_relative_change_previous_k_s_response_s_progression",
    "cov_rcfb_sld_k_s_stable_s_response",
    "prob_mix_second_line_ref"
  )

  units <- list(
    time = "week",
    dosing = "mg (docetaxel amount into the K-PD compartment depot_kpd)",
    concentration = "mm for tumor_size (sum of longest diameters); the five multistate states are occupancy probabilities"
  )
  dosing <- "depot_kpd"

  compartmentData <- list(
    s_stable = list(
      analyte = "probability of being in the stable-disease state (S1, the state at the first dose)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_response = list(
      analyte = "probability of being in the tumour-response state (S2, >= 30% decrease in SLD from baseline; not left for stable disease)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_progression = list(
      analyte = "probability of being in the progressive-disease state (S3, >= 20% increase in SLD from nadir, new lesions or non-target progression)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_second_line = list(
      analyte = "probability of having started second-line treatment after progression (S4)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_death = list(
      analyte = "probability of having died (S5)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    depot_kpd = list(
      analyte = "docetaxel (K-PD virtual amount)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_size = list(
      analyte = "tumour size (RECIST 1.1 sum of longest diameters of target lesions)",
      units = "mm",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Two roles. (1) Logit-scale effect on the probability of belonging to the second-line",
        "subpopulation, logit(p) = logit(0.445) - 0.0512 * (AGE - 54), centred on the median age 54",
        "years (Table 3 'betaAge on P_POP1'; Supplementary S3 $MIX). The model returns that",
        "probability as prob_mix_second_line; draw MIX_SECOND_LINE from it. (2) Age of the",
        "gamma-Gompertz-Makeham background hazard of stable/response -> death (Supplementary S3)."
      ),
      source_name = "AGE"
    ),
    RCFB_SLD = list(
      description = "Past-observed relative change in SLD from baseline at the most recent tumour assessment, (SLD_k - SLD_0) / SLD_0",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; set to 0 at baseline and updated to the newly observed value just after each",
        "tumour assessment (Supplementary S3 example data set, column RCHB), so the state observed",
        "at an assessment is predicted from the previous assessment's value. Enters the stable ->",
        "response hazard as exp(-6.42 * (RCFB_SLD + 0.142)): a 10% decrease from baseline raises the",
        "hazard 1.90-fold (Table 3 and footnote a). Equation 8 centres on the population median,",
        "which the paper does not print; -0.142 is back-solved from the stable-disease proportion",
        "0.731 at week 9 in Figure 2, the only quantity that depends on this constant alone (see the",
        "vignette)."
      ),
      source_name = "RCHB"
    ),
    SLD_RELATIVE_CHANGE_PREVIOUS = list(
      description = "Past-observed relative change in SLD between the two most recent tumour assessments, (SLD_k - SLD_k-1) / SLD_k-1",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; 0 at baseline, and at the first post-baseline assessment equal to RCFB_SLD;",
        "updated just after each assessment (Supplementary S3 example data set, column DSLD).",
        "Enters the response -> progression hazard uncentred, as in the Supplementary S3 control",
        "stream, as exp(1.36 * SLD_RELATIVE_CHANGE_PREVIOUS): a 10% increase raises the hazard",
        "1.14-fold (Table 3 and footnote a). A centring constant back-solved from the week-9",
        "response proportion (about +0.5) fails the later Figure 2 time points, which the uncentred",
        "form reproduces (see the vignette)."
      ),
      source_name = "DSLD"
    ),
    T_PROGRESSION = list(
      description = "Subject's time of disease progression after the first dose",
      units = "week",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the progression -> death and second line -> death hazards uncentred as",
        "exp(-0.0477 * T_PROGRESSION) (Table 3 'betaTTP on lambda35'; HR 0.95 per week). The",
        "control stream and Table 3 footnote centre it on the median TTP of 35 weeks, but with",
        "that centring the printed lambda35 = 0.050/week kills progressors about twice as fast as",
        "the Figure 2 VPC and the Figure S3D overall-survival Kaplan-Meier show; uncentred,",
        "lambda35 at TTP = 35 is 0.050 * exp(-0.0477 * 35) = 0.0094/week, which matches both",
        "figures and the control stream's MTT35 = 100 weeks (see the vignette). TTP is the",
        "assessment time at which progression is first observed; the control stream sets it to 35",
        "before that, so supply 35 until progression is observed."
      ),
      source_name = "TTP"
    ),
    MIX_SECOND_LINE = list(
      description = "Mixture-model class indicator: 1 = progressor subpopulation that goes on to second-line treatment, 0 = subpopulation that does not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no second-line treatment; progression -> second line hazard fixed to 0.001/week)",
      notes = paste(
        "Latent class of the NONMEM $MIX block (Supplementary S3): MIXNUM = 1 has progression ->",
        "second line hazard 0.171/week (Table 3, printed in the lambda45_POP1 row with transition",
        "'Progression -> Second line'), MIXNUM = 2 has 1/1000 per week fixed. Draw per subject as",
        "Bernoulli(prob_mix_second_line), which is 0.445 at age 54. rxode2 mix() cannot carry a",
        "covariate-dependent mixing probability, so the class is a data column."
      ),
      source_name = "MIXNUM (= 2 - MIX_SECOND_LINE)"
    )
  )

  covariatesDataExcluded <- list(
    ECOG = list(
      description = "ECOG performance status at enrolment (0 or 1)",
      units = "(score)",
      type = "categorical",
      notes = "Screened on the transition hazards; not retained (Methods, Multistate model; Results: baseline covariates were not predictive of any transition rate)."
    ),
    TUM_SLD = list(
      description = "Baseline sum of longest diameters",
      units = "mm",
      type = "continuous",
      notes = "Baseline tumour size, number of lesions and of metastatic sites were screened; not retained (Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 183L,
    n_studies = 1L,
    age_range = "29-83 years",
    age_median = "54 years (Table 1; 55 years in the Methods text)",
    sex_female_pct = 100,
    disease_state = "HER2-negative metastatic breast cancer, first-line docetaxel (control arm of AVADO, NCT00333775)",
    dose_range = "Docetaxel 100 mg/m^2 as a 1-h IV infusion on day 1 of each 3-week cycle",
    regions = "Multinational (AVADO phase III trial)",
    baseline_sld = "median 56 mm (range 10-221)",
    ecog = "0: 108 patients; 1: 75 patients",
    notes = paste(
      "183 of 241 docetaxel-arm patients: excluded 3 untreated, 21 who received bevacizumab",
      "before progression and 34 without a measurable target lesion. 903 SLD observations,",
      "re-derived per RECIST 1.1; assessments every 9 weeks to week 36, then every 12 weeks.",
      "Overall survival follow-up median 108 weeks (12-160); 92 deaths (51%); 121 patients (68%)",
      "with new lesions; 58 started second-line treatment (Table 1, Figure 1)."
    )
  )

  ini({
    # ---- Tumour growth inhibition model (Table 2; Equations 1-2) ----------
    lkgrow <- log(0.00576)
    label("Tumour growth rate constant kGROW (1/week)") # Table 2: kGROW = 0.00576 /week (RSE 37%)
    lkdecay_drug_effect <- log(0.0703)
    label("Rate constant of resistance appearance LAMBDA (1/week)") # Table 2: LAMBDA = 0.0703 /week (RSE 26%)
    lkkill <- log(0.000809)
    label("Docetaxel cell-kill rate constant kSHR (1/(mg*week))") # Table 2: kSHR = 0.000809 (RSE 43%); Supplementary S3: EFF = KSHR * A(6), A(6) in mg
    lrbase_tumor_size <- log(58.9)
    label("Typical baseline tumour size IBASE (mm)") # Table 2: IBASE = 58.9 mm (RSE 9%)
    lkel <- log(0.66)
    label("K-PD docetaxel elimination rate constant KPD (1/week)") # Table 2: KPD = 0.66 /week (RSE 48%)

    # Table 2 reports IIV as CV%; omega^2 = log(1 + CV^2). The tumour-model VPC
    # (Figure S1) pins this reading, see the vignette.
    etalkgrow ~ log(1 + 1.26^2) # Table 2: IIV kGROW 126 CV% (RSE 15%)
    etalkdecay_drug_effect ~ log(1 + 0.46^2) # Table 2: IIV LAMBDA 46 CV% (RSE 18%)
    etalkkill ~ log(1 + 0.48^2) # Table 2: IIV kSHR 48 CV% (RSE 16%)
    etalrbase_tumor_size ~ log(1 + 0.77^2) # Table 2: IIV IBASE 77 CV% (RSE 11%)
    etalkel ~ log(1 + 0.22^2) # Table 2: IIV KPD 22 CV% (RSE 19%)

    expSd <- 0.22
    label("Residual error SD on log tumour size (unitless)") # Table 2: RUV 22% (RSE 7%), proportional; Supplementary S3: Y = LOG(A7) + W*EPS(1), W = THETA(19)

    # ---- Multistate model (Table 3; Equations 3-8), hazards per week ------
    # Table 3 gives the Weibull 'scale' as the hazard constant 1/MTT of the
    # control stream: lambda(t) = scale * shape * (scale * t)^(shape - 1).
    lscale_s_stable_s_response <- log(0.0348)
    label("Log Weibull scale of the hazard stable -> response (1/week)") # Table 3: Scale_12 = 0.0348 (RSE 18%)
    lshape_s_stable_s_response <- log(0.316)
    label("Log Weibull shape of the hazard stable -> response (unitless)") # Table 3: Shape_12 = 0.316 (RSE 15%)
    lscale_s_stable_s_progression <- log(0.0206)
    label("Log Weibull scale of the hazard stable -> progression (1/week)") # Table 3: Scale_13 = 0.0206 (RSE 10%)
    lshape_s_stable_s_progression <- log(1.99)
    label("Log Weibull shape of the hazard stable -> progression (unitless)") # Table 3: Shape_13 = 1.99 (RSE 14%)
    lk_s_response_s_progression <- log(0.0372)
    label("Log hazard response -> progression lambda23 (1/week)") # Table 3: lambda23 = 0.0372 /week (RSE 10%)
    lk_s_progression_s_second_line_secondline <- log(0.171)
    label("Log hazard progression -> second line in the second-line subpopulation (1/week)") # Table 3: row 'lambda45_POP1', transition 'Progression -> Second line' = 0.171 /week (RSE 17%)
    lk_s_progression_s_second_line_nosecondline <- fixed(log(0.001))
    label("Log hazard progression -> second line in the no-second-line subpopulation (1/week)") # Table 3: lambda45_POP2 = 0.001, fixed parameter; Supplementary S3 THETA(6) MTT34_POP2 = 1000 FIX
    lk_s_progression_s_death <- log(0.050)
    label("Log hazard progression -> death lambda35 at T_PROGRESSION = 0, shared by second line -> death (1/week)") # Table 3: lambda35 = 0.050 /week (RSE 23%); lambda45 = lambda35 (Results); read as the hazard at TTP = 0, see the T_PROGRESSION notes
    prob_mix_second_line_ref <- 0.445
    label("Probability of the second-line subpopulation at age 54 years (fraction)") # Table 3: PPOP1 = 0.445 (RSE 11%)

    cov_rcfb_sld_k_s_stable_s_response <- -6.42
    label("Log-hazard coefficient of RCFB_SLD on stable -> response (unitless)") # Table 3: betaCHBo on lambda12 = -6.42 (RSE 16%), HR 1.90 per 10% decrease
    cov_sld_relative_change_previous_k_s_response_s_progression <- 1.36
    label("Log-hazard coefficient of SLD_RELATIVE_CHANGE_PREVIOUS on response -> progression (unitless)") # Table 3: betadSLDo on lambda23 = 1.36 (RSE 34%), HR 1.14 per 10% increase
    cov_ttp_k_s_progression_s_death <- -0.0477
    label("Log-hazard coefficient of T_PROGRESSION on progression/second line -> death (1/week)") # Table 3: betaTTP on lambda35 = -0.0477 (RSE 16%), HR 0.95 per week
    cov_age_mix_second_line <- -0.0512
    label("Logit coefficient of (AGE - 54) on the second-line subpopulation probability (1/year)") # Table 3: betaAge on P_POP1 = -0.0512 (RSE 40%)

    # Stable/response -> death fixed to the gamma-Gompertz-Makeham hazard
    # (Results; Supplementary S3 $PK constants, annual hazard at age AGE).
    gm_alpha <- fixed(1.65e-04)
    label("Gompertz-Makeham senescent-mortality level alpha at age 30 (1/year)") # Supplementary S3: ALPH = 1.65e-04
    gm_beta <- fixed(0.117)
    label("Gompertz-Makeham rate of ageing beta per year of age (1/year)") # Supplementary S3: BETA = 0.117
    haz_rate_makeham <- fixed(0.0007)
    label("Gompertz-Makeham age-independent (Makeham) hazard c (1/year)") # Supplementary S3: CVALUE = 0.0007
    gm_gamma <- fixed(0.097)
    label("Gompertz-Makeham frailty variance gamma (unitless)") # Supplementary S3: GAMA = 0.097
  })

  model({
    # ---- Tumour growth inhibition (Equations 1-2; Supplementary S3) -------
    kgrow <- exp(lkgrow + etalkgrow)
    kdecay_drug_effect <- exp(lkdecay_drug_effect + etalkdecay_drug_effect)
    kkill <- exp(lkkill + etalkkill)
    rbase <- exp(lrbase_tumor_size + etalrbase_tumor_size)
    kel <- exp(lkel + etalkel)

    # ---- Multistate hazards (Equations 3-8; Supplementary S3 $DES) --------
    # Weibull hazards in time since the first dose; 1e-16 is the control
    # stream's DEL guard (shape12 < 1 makes the hazard infinite at t = 0).
    scale_s_stable_s_response <- exp(lscale_s_stable_s_response)
    shape_s_stable_s_response <- exp(lshape_s_stable_s_response)
    scale_s_stable_s_progression <- exp(lscale_s_stable_s_progression)
    shape_s_stable_s_progression <- exp(lshape_s_stable_s_progression)
    # RCFB_SLD centred at -0.142 (back-solved from Figure 2, week 9); the
    # other two time-varying covariates enter uncentred (see covariateData).
    k_s_stable_s_response <- scale_s_stable_s_response * shape_s_stable_s_response * (scale_s_stable_s_response * (t + 1e-16))^(shape_s_stable_s_response - 1) *
      exp(cov_rcfb_sld_k_s_stable_s_response * (RCFB_SLD + 0.142))
    k_s_stable_s_progression <- scale_s_stable_s_progression * shape_s_stable_s_progression * (scale_s_stable_s_progression * (t + 1e-16))^(shape_s_stable_s_progression - 1)
    k_s_response_s_progression <- exp(lk_s_response_s_progression) * exp(cov_sld_relative_change_previous_k_s_response_s_progression * SLD_RELATIVE_CHANGE_PREVIOUS)
    k_s_progression_s_second_line <- MIX_SECOND_LINE * exp(lk_s_progression_s_second_line_secondline) +
      (1 - MIX_SECOND_LINE) * exp(lk_s_progression_s_second_line_nosecondline)
    k_s_progression_s_death <- exp(lk_s_progression_s_death) * exp(cov_ttp_k_s_progression_s_death * T_PROGRESSION)
    k_s_second_line_s_death <- k_s_progression_s_death

    # Gamma-Gompertz-Makeham background mortality. The control stream prints
    # X1 = EXP(BETA*AGE-30); read as EXP(BETA*(AGE-30)), the age-specific
    # curve the Results describe (see the vignette). 52.1429 weeks per year;
    # the hazard is switched on after week 9 (control stream IF(T.LE.9)).
    gmX <- exp(gm_beta * (AGE - 30))
    gmY <- gm_alpha * gm_gamma / gm_beta
    gmHazYear <- haz_rate_makeham + gm_alpha * gmX / (1 + gmY * (gmX - 1))
    k_s_stable_s_death <- (t > 9) * gmHazYear / 52.1429
    k_s_response_s_death <- k_s_stable_s_death

    # Probability of the second-line subpopulation (Supplementary S3 $MIX).
    lgt_mix <- log(prob_mix_second_line_ref / (1 - prob_mix_second_line_ref)) +
      cov_age_mix_second_line * (AGE - 54)
    prob_mix_second_line <- expit(lgt_mix)

    # Equations 3-7; every patient starts in stable disease.
    d/dt(s_stable) <- -s_stable * (k_s_stable_s_response + k_s_stable_s_progression + k_s_stable_s_death)
    s_stable(0) <- 1
    d/dt(s_response) <- s_stable * k_s_stable_s_response - s_response * (k_s_response_s_progression + k_s_response_s_death)
    s_response(0) <- 0
    d/dt(s_progression) <- s_stable * k_s_stable_s_progression + s_response * k_s_response_s_progression - s_progression * (k_s_progression_s_second_line + k_s_progression_s_death)
    s_progression(0) <- 0
    d/dt(s_second_line) <- s_progression * k_s_progression_s_second_line - s_second_line * k_s_second_line_s_death
    s_second_line(0) <- 0
    d/dt(s_death) <- s_stable * k_s_stable_s_death + s_response * k_s_response_s_death + s_progression * k_s_progression_s_death +
      s_second_line * k_s_second_line_s_death
    s_death(0) <- 0

    # K-PD docetaxel amount (mg) and tumour size (mm).
    d/dt(depot_kpd) <- -kel * depot_kpd
    d/dt(tumor_size) <- kgrow * tumor_size -
      kkill * depot_kpd * exp(-kdecay_drug_effect * t) * tumor_size
    tumor_size(0) <- rbase

    # State-occupancy probabilities. For fitting, the source likelihood resets
    # the states to the observed state at each assessment; supply that
    # conditioning as evid = 5 replace events.
    prob_stable_disease <- s_stable
    prob_tumor_response <- s_response
    prob_progressive_disease <- s_progression
    prob_second_line <- s_second_line
    prob_death <- s_death
    prob_state_sum <- s_stable + s_response + s_progression + s_second_line + s_death

    tumor_size ~ lnorm(expSd)
  })
}
