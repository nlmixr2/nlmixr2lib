vanDijkman_2024_asthma_reliever <- function() {
  description <- "Poisson drug-disease model of daily reliever (short-acting beta-agonist) use in adults with moderate-to-severe asthma on regular inhaled fluticasone propionate, fluticasone propionate/salmeterol or budesonide/formoterol maintenance therapy (van Dijkman 2024), with two endpoints (24-hour puffs and overnight occasions), an Emax fluticasone propionate dose-response, a time-dependent (hysteresis) increase in the corticosteroid effect, baseline ACQ-5, BMI, asthma duration and smoking status on the log rate, and a Box-Cox-transformed random effect shared by both endpoints"
  reference <- paste(
    "van Dijkman SC, Yorgancioglu A, Pavord I, Brusselle G, Pitrez PM, Oosterholt S,",
    "Fumali S, Majumdar A, Della Pasqua O.",
    "Effect of Individual Patient Characteristics and Treatment Choices on Reliever",
    "Medication Use in Moderate-Severe Asthma: A Poisson Analysis of Randomised Clinical Trials.",
    "Adv Ther. 2024;41(3):1213-1232. doi:10.1007/s12325-023-02774-w.",
    "Final estimates from Table 3; model structure from the NONMEM control stream in",
    "Appendix I of the electronic supplementary material.",
    sep = " "
  )
  vignette <- "vanDijkman_2024_asthma_reliever"
  units <- list(
    time = "day",
    dosing = "ug (fluticasone propionate per BID administration, supplied as a covariate; the model takes no dose events)",
    concentration = "count (the model outputs are daily reliever-use counts, not a drug concentration)",
    reliever_occasions_night = "occasions of reliever use per night (count)",
    reliever_puffs_24h = "reliever puffs per 24 hours (count)"
  )

  paper_specific_compartments <- c("reliever_occasions_night", "reliever_puffs_24h")

  covariateData <- list(
    ACQ5_BL = list(
      description = "Baseline 5-item Asthma Control Questionnaire score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred at 1.8: + 0.565 * (ACQ5_BL - 1.8) on the log rate of both endpoints",
        "(Table 3 theta9; Methods equation for lambda_ACQ5). Missing values were imputed to 1.8.",
        "In the two studies that recorded only the Asthma Control Test (ADA109055, ADA109057),",
        "the authors derived ACQ-5 from ACT with ACQ5 = 6 - 1.53932 * (ACT - 5)^0.45235",
        "(supplement Appendix I control stream); apply the same conversion to ACT-only data.",
        "Source column ACQ5BL."
      ),
      source_name = "ACQ5BL"
    ),
    BMI = list(
      description = "Baseline body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred at 26 kg/m^2: + 0.0252 * (BMI - 26) on the log rate (Table 3 theta10).",
        "Missing values were imputed to 26. Source column BMIBL."
      ),
      source_name = "BMIBL"
    ),
    T_DIAG_ASTHMA = list(
      description = "Time since asthma diagnosis at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred at 8.4 years: + 0.0275 * (T_DIAG_ASTHMA - 8.4) on the log rate (Table 3",
        "theta11). Missing values were imputed to 8.4 years. Source column ASTHDUR."
      ),
      source_name = "ASTHDUR"
    ),
    SMOKE_CURRENT = list(
      description = "Current smoker at baseline, 1 = current smoker, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (never smoked, paired with SMOKE_FORMER = 0)",
      notes = paste(
        "Paired with SMOKE_FORMER; never smoked is the reference (both 0).",
        "+ 0.585 on the log rate (Table 3 theta12). Source column SMOKN = 2."
      ),
      source_name = "SMOKN"
    ),
    SMOKE_FORMER = list(
      description = "Former smoker at baseline, 1 = former smoker, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (never smoked, paired with SMOKE_CURRENT = 0)",
      notes = paste(
        "Paired with SMOKE_CURRENT; never smoked is the reference (both 0).",
        "+ 0.358 on the log rate (Table 3 theta13). Source column SMOKN = 3."
      ),
      source_name = "SMOKN"
    ),
    DOSE_FLUTICASONE_UG = list(
      description = "Fluticasone propionate dose per twice-daily administration, as monotherapy or within FP/SAL; 0 on BUD/FOR",
      units = "ug",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Emax dose-response on the log rate: emax * (1 + hysteresis) * DOSE / (ED50 + DOSE),",
        "with ED50 = 54.8 ug BID (Table 3 theta3-theta4; Methods equation 2; supplement",
        "Appendix I). Per BID administration, so 250 ug BID is 250. May change within a",
        "subject (the GOAL study, SAM40027, stepped the dose up from 100 to 250 to 500 ug).",
        "Source column FP."
      ),
      source_name = "FP"
    ),
    TRT_FLUTICASONE_SALMETEROL = list(
      description = "Fluticasone propionate/salmeterol combination, 1 = on FP/SAL, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fluticasone propionate monotherapy or BUD/FOR)",
      notes = paste(
        "Switches on the salmeterol effect, - 0.48 on the log rate (Table 3 theta5); the",
        "fluticasone propionate component of FP/SAL enters through DOSE_FLUTICASONE_UG.",
        "Only one salmeterol dose (50 ug BID) was studied, so the effect is categorical and,",
        "as run, carries no hysteresis term. Source column SALM > 0."
      ),
      source_name = "SALM"
    ),
    TRT_BUDESONIDE_FORMOTEROL = list(
      description = "Budesonide/formoterol combination, 1 = on BUD/FOR, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fluticasone propionate monotherapy or FP/SAL)",
      notes = paste(
        "Switches on the BUD/FOR effect, - 1.18 * (1 + hysteresis) on the log rate (Table 3",
        "theta6; supplement Appendix I). Only one BUD/FOR regimen (160/4.5 ug, two inhalations",
        "BID) was in the model-building data, so the effect is categorical; set",
        "DOSE_FLUTICASONE_UG = 0 for these subjects. Source columns BUD + FORM > 0."
      ),
      source_name = "BUD, FORM"
    )
  )

  covariatesDataExcluded <- list(
    STUDY_SAM40027_SAM40040 = list(
      description = "Study-specific offset on the overnight-occasions baseline for SAM40027 (+) and SAM40040 (-)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "The control stream adds + theta15 to the overnight baseline in SAM40027 and - theta15",
        "in SAM40040, but the final estimate of theta15 is not printed. Table 3 footnote 3 says",
        "the base lambda for overnight occasions 'can be taken as a generic value (parameter 1)',",
        "and because the offset is symmetric theta1 is the value midway between the two studies.",
        "The generic value is used for every subject."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened; not retained ('Age and geographical ancestry were not found to significantly affect reliever use', Results)."
    ),
    RACE = list(
      description = "Geographical ancestry",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened; not retained (Results)."
    ),
    SEXF = list(
      description = "Female sex",
      units = "(binary)",
      type = "binary",
      notes = "Screened (supplement 'Poisson Model Parameterisation'); not retained in the final model."
    ),
    FEV1_PCTPRED = list(
      description = "Baseline FEV1 percent predicted",
      units = "%",
      type = "continuous",
      notes = "Screened (supplement 'Poisson Model Parameterisation'); not retained in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 5524L,
    n_studies = 4L,
    age_range = "18-91 years (pooled analysis population of 6212); median 44 (5th-95th percentile 21-68)",
    weight_range = "median 72 kg (5th-95th percentile 51-103)",
    sex_female_pct = 60.3,
    race_ethnicity = "67.6% white, 20.5% 'other' (pooled analysis population of 6212)",
    disease_state = "Moderate-to-severe asthma on regular maintenance therapy with inhaled fluticasone propionate (FP), fluticasone propionate/salmeterol (FP/SAL) or budesonide/formoterol (BUD/FOR), with as-needed albuterol/salbutamol 100 ug as reliever.",
    dose_range = "FP 100, 250 or 500 ug BID; FP/SAL 100/50, 250/50 or 500/50 ug BID; BUD/FOR 160/4.5 ug two inhalations BID.",
    regions = "Multinational (GSK-sponsored phase III trials).",
    notes = paste(
      "Model-building data set 1: studies ADA109055, ADA109057, SAM40027 (GOAL) and SAM40040",
      "(EXCEL), N = 5524 patients and about 1.55 million daily records (Methods, Fig. 1).",
      "SAM40056 (CONCEPT, N = 688) was held out for internal validation and SAS115359",
      "(AUSTRI, N = 9715) for external validation. Demographics (Table 2) are for the pooled",
      "6212 subjects of all five studies: median BMI 25.8 kg/m^2, median ACQ-5 1.8,",
      "7.1% current and 21.9% former smokers. In the control stream the 24-hour-puff endpoint",
      "comes from ADA109055/ADA109057 and the overnight-occasion endpoint from SAM40027/SAM40040;",
      "no study recorded both. Up to 52 weeks of daily diary data."
    )
  )

  ini({
    # Table 3, final estimates; all values on the log scale except ED50 and
    # ET50 (Table 3 footnote 1). Reference subject: FP dose 0, no SAL, no
    # BUD/FOR, never smoker, ACQ-5 1.8, BMI 26 kg/m^2, asthma duration 8.4 y.
    lrbase_reliever_occasions_night <- -0.55; label("Log-scale baseline rate of overnight reliever occasions, one night per day, without maintenance therapy (count/day)") # Table 3 theta1 = -0.55 (RSE 57.1%)
    lrbase_reliever_puffs_24h <- 1.28; label("Log-scale baseline rate of 24-hour reliever puffs without maintenance therapy (count/day)") # Table 3 theta2 = 1.28 (RSE 23.8%)

    emax_fluticasone <- -1.12; label("Maximum fluticasone propionate effect on the log reliever rate at treatment start (unitless)") # Table 3 theta3 'Emax FP' = -1.12
    led50_fluticasone <- log(54.8); label("Fluticasone propionate dose giving half the maximum effect, ED50, per BID administration (ug)") # Table 3 theta4 'ED50 FP (ug BID)' = 54.8
    cov_trt_fluticasone_salmeterol_lrbase <- -0.48; label("Salmeterol (FP/SAL) effect on the log reliever rate (unitless)") # Table 3 theta5 'Effect SAL' = -0.48
    cov_trt_budesonide_formoterol_lrbase <- -1.18; label("BUD/FOR effect on the log reliever rate at treatment start (unitless)") # Table 3 theta6 'Effect BUD/FOR' = -1.18

    emax_time <- 0.826; label("Maximum fractional time-dependent increase of the FP and BUD/FOR effects (unitless)") # Table 3 theta7 'EMAXT' = 0.826
    let50 <- log(0.308); label("Time from treatment start to half the maximum time-dependent increase, ET50 (year)") # Table 3 theta8 'ET50' = 0.308 (Table 4: 3.7 months)

    cov_acq5_bl_lrbase <- 0.565; label("Effect of baseline ACQ-5 on the log reliever rate, per ACQ-5 point (unitless)") # Table 3 theta9 = 0.565
    cov_bmi_lrbase <- 0.0252; label("Effect of baseline BMI on the log reliever rate (m^2/kg)") # Table 3 theta10 = 0.0252
    cov_t_diag_asthma_lrbase <- 0.0275; label("Effect of asthma duration on the log reliever rate (1/year)") # Table 3 theta11 = 0.0275
    cov_smoke_current_lrbase <- 0.585; label("Effect of current smoking on the log reliever rate vs never smoked (unitless)") # Table 3 theta12 = 0.585
    cov_smoke_former_lrbase <- 0.358; label("Effect of former smoking on the log reliever rate vs never smoked (unitless)") # Table 3 theta13 = 0.358

    boxcox_lrbase <- -0.192; label("Box-Cox shape of the random effect on the log baseline rate (unitless)") # Table 3 'Box-Cox transform' = -0.192
    sd_ratio_lrbase_reliever_puffs_24h <- 0.666; label("Scale on the shared random effect for the 24-hour-puff endpoint (unitless)") # Table 3 'Scaling factor (overnight occs to 24-h puffs)' = 0.666

    etalrbase ~ 3.71 # Table 3 'Omega base' = 3.71, NONMEM $OMEGA variance (shrinkage 4.2%)
  })
  model({
    # Supplement Appendix I ($PRED). Time is converted from days to years
    # (TIMY); time zero is the start of randomised treatment.
    timy <- t / 365

    # Box-Cox transform of the shared eta. The overnight endpoint takes the eta
    # as estimated and the 24-hour-puff endpoint takes it scaled by theta14
    # (control stream ET1 / ET2).
    eta_night <- etalrbase
    eta_puffs <- etalrbase * sd_ratio_lrbase_reliever_puffs_24h
    phi_night <- (exp(eta_night)^boxcox_lrbase - 1) / boxcox_lrbase
    phi_puffs <- (exp(eta_puffs)^boxcox_lrbase - 1) / boxcox_lrbase

    # Baseline covariates (Methods lambda_ACQ5, lambda_BMI, lambda_ASTHDUR,
    # lambda_Smoking), shared by both endpoints.
    cov_lrbase <- cov_acq5_bl_lrbase * (ACQ5_BL - 1.8) +
      cov_bmi_lrbase * (BMI - 26) +
      cov_t_diag_asthma_lrbase * (T_DIAG_ASTHMA - 8.4) +
      cov_smoke_current_lrbase * SMOKE_CURRENT +
      cov_smoke_former_lrbase * SMOKE_FORMER

    # Hysteresis (Methods equation 3; control stream EFF_T). As run, it scales
    # the FP Emax and the BUD/FOR effect by (1 + EFF_T) and leaves the
    # salmeterol effect unscaled.
    et50 <- exp(let50)
    eff_time <- emax_time * timy / (et50 + timy)

    ed50 <- exp(led50_fluticasone)
    eff_fp <- emax_fluticasone * (1 + eff_time) * DOSE_FLUTICASONE_UG /
      (ed50 + DOSE_FLUTICASONE_UG)
    eff_sal <- cov_trt_fluticasone_salmeterol_lrbase * TRT_FLUTICASONE_SALMETEROL
    eff_budfor <- cov_trt_budesonide_formoterol_lrbase * (1 + eff_time) *
      TRT_BUDESONIDE_FORMOTEROL
    eff_trt <- eff_fp + eff_sal + eff_budfor

    # Methods equation 6: Y = exp(lambda_base + covariates + E_total + eta_bc).
    lambda_night <- exp(
      lrbase_reliever_occasions_night + cov_lrbase + eff_trt + phi_night
    )
    lambda_puffs <- exp(
      lrbase_reliever_puffs_24h + cov_lrbase + eff_trt + phi_puffs
    )

    reliever_occasions_night <- lambda_night
    reliever_puffs_24h <- lambda_puffs
    reliever_occasions_night ~ pois(lambda_night)
    reliever_puffs_24h ~ pois(lambda_puffs)
  })
}
