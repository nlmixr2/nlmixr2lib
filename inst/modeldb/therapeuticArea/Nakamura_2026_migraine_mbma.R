Nakamura_2026_migraine_mbma <- function() {
  description <- paste(
    "MBMA. Longitudinal model-based meta-analysis of the change from baseline",
    "in monthly migraine days (MMD) for the four anti-calcitonin gene-related",
    "peptide (CGRP) monoclonal antibodies erenumab, fremanezumab, galcanezumab",
    "and eptinezumab, fit in NONMEM 7.4.3 (FOCE-I) to arm-level summary data",
    "from 28 randomized placebo-controlled trials (73 arms, 295 arm-timepoints,",
    "17,782 participants) over the first 6 months of treatment (Nakamura 2026).",
    "Each drug carries a time-invariant treatment effect Emax at its",
    "standard-dose regimen (-1.63, -1.97, -2.05 and -1.60 MMD), reached by the",
    "first monthly assessment and held thereafter; the high-dose regimens of",
    "erenumab (140 mg monthly) and eptinezumab (300 mg every 3 months) add a",
    "further -0.303 and -0.391 MMD, and the whole drug effect is scaled by the",
    "arm's mean baseline MMD through the power term",
    "(MIGRAINE_DAYS_BL / 9.3)^0.512. CRITICAL SCOPE LIMIT: the output",
    "migraine_dayscfb is the PLACEBO-CORRECTED change from baseline, i.e. the",
    "drug effect alone. Nakamura 2026 estimated the placebo response",
    "nonparametrically -- one free estimate per trial per assessment month,",
    "110 nuisance parameters in all -- and does not tabulate those estimates,",
    "so this model cannot produce an absolute change in MMD for an arm; to",
    "reproduce an arm's observed change the user must add the trial's own",
    "placebo response. The residual is additive and scaled per record by the",
    "arm's standard error (SE_ARM). Suitable simulation scope is the",
    "study-arm-mean placebo-corrected treatment effect, NOT individual-patient",
    "migraine days.",
    sep = " "
  )

  reference <- paste(
    "Nakamura T, Hirota T, Tajima S, Ieiri I, Uchida M.",
    "Model-Based Meta-Analysis of the Efficacy of Calcitonin Gene-Related",
    "Peptide-Targeting Monoclonal Antibodies for Migraine.",
    "CPT Pharmacometrics Syst Pharmacol. 2026;15(12):e70379.",
    "doi:10.1002/psp4.70379.",
    "Final parameter estimates are in Table 2; the drug-effect equation is",
    "Eq. 7 and the residual model Eq. 2; the NONMEM control stream is Data S1",
    "and the analysis dataset is Supplementary Dataset S1.",
    sep = " "
  )

  vignette <- "Nakamura_2026_anti_cgrp_migraine"

  # The second additive residual component of Nakamura 2026 (sigma_corr, the
  # 'time-specific residual-error components' of the Methods) is not a
  # per-output or per-stratum SD, so it has no canonical `<err>_<output>` /
  # `<err>_<output>_<level>` form.
  paper_specific_residual_sds <- c("addSd_timepoint")

  units <- list(
    time = "month (4-week assessment interval since the first dose; the drug effect is time-invariant for any time > 0)",
    dosing = "(no dose events; each arm's regimen is identified by its TRT_<INN> indicator, with the high-dose regimen selected by DOSE_HIGH)",
    concentration = "days/month (placebo-corrected change from baseline in monthly migraine days; negative values are reductions. The output is a migraine-day count difference, not a drug concentration, so the dosing-versus-concentration dimensional check is not applicable and the dosing string is parenthesised to skip it)"
  )

  covariateData <- list(
    # ------------------------------------------------------------------
    # Treatment-arm indicators. Exactly one is 1 on an active arm; all four
    # are 0 on a placebo arm, where the placebo-corrected output is zero by
    # construction (Data S1: 'IF (DRUG .EQ. 1) E_DRUG = 0').
    # ------------------------------------------------------------------
    TRT_ERENUMAB = list(
      description = "Binary study-arm treatment indicator: 1 = the arm received erenumab (70 or 140 mg subcutaneously once monthly), 0 = placebo or a different anti-CGRP antibody.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (the arm received placebo or a different active treatment).",
      notes = "MBMA study-arm-level indicator. Selects emax_erenumab = -1.63 MMD and, with DOSE_HIGH = 1 (140 mg monthly), the extra cov_dose_high_emax_erenumab = -0.303 MMD. Nakamura 2026 Table 1: 10 trials, 3030 patients, 70 mg monthly (8 arms) and 140 mg monthly (6 arms). Erenumab targets the CGRP receptor; the other three antibodies target the CGRP ligand.",
      source_name = "DRUG = 2 (Nakamura 2026 Data S1 / Dataset S1)"
    ),
    TRT_FREMANEZUMAB = list(
      description = "Binary study-arm treatment indicator: 1 = the arm received fremanezumab (225 mg subcutaneously monthly or 675 mg every 3 months), 0 = placebo or a different anti-CGRP antibody.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (the arm received placebo or a different active treatment).",
      notes = "MBMA study-arm-level indicator. Selects emax_fremanezumab = -1.97 MMD. Nakamura 2026 Table 1: 5 trials, 2328 patients, 225 mg monthly (5 arms) and 675 mg every 3 months (5 arms). The high-dose term is fixed to 0 (Data S1 THETA(117) '0 FIXED'; Table S2 Model 12, dOFV +0.081, near boundary), so DOSE_HIGH is inert on fremanezumab arms.",
      source_name = "DRUG = 3 (Nakamura 2026 Data S1 / Dataset S1)"
    ),
    TRT_GALCANEZUMAB = list(
      description = "Binary study-arm treatment indicator: 1 = the arm received galcanezumab (120 or 240 mg subcutaneously once monthly), 0 = placebo or a different anti-CGRP antibody.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (the arm received placebo or a different active treatment).",
      notes = "MBMA study-arm-level indicator. Selects emax_galcanezumab = -2.05 MMD, the largest standard-dose effect of the four. Nakamura 2026 Table 1: 7 trials, 2226 patients, 120 mg monthly (7 arms, after a 240 mg loading dose) and 240 mg monthly (4 arms; not an approved maintenance dose). The high-dose term is fixed to 0 (Data S1 THETA(118) '0 FIXED'; Table S2 Model 13, dOFV +0.080), so DOSE_HIGH is inert on galcanezumab arms.",
      source_name = "DRUG = 4 (Nakamura 2026 Data S1 / Dataset S1)"
    ),
    TRT_EPTINEZUMAB = list(
      description = "Binary study-arm treatment indicator: 1 = the arm received eptinezumab (100 or 300 mg intravenously every 3 months), 0 = placebo or a different anti-CGRP antibody.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (the arm received placebo or a different active treatment).",
      notes = "MBMA study-arm-level indicator. Selects emax_eptinezumab = -1.60 MMD and, with DOSE_HIGH = 1 (300 mg every 3 months), the extra cov_dose_high_emax_eptinezumab = -0.391 MMD. Nakamura 2026 Table 1: 6 trials, 2790 patients, 100 mg every 3 months (6 arms) and 300 mg every 3 months (4 arms). The only intravenous antibody; route was screened as a covariate and not retained (Table S2 Model 15, dOFV -0.001).",
      source_name = "DRUG = 5 (Nakamura 2026 Data S1 / Dataset S1)"
    ),
    DOSE_HIGH = list(
      description = "High-dose regimen indicator for an anti-CGRP antibody arm: 1 = the higher of the two regimens studied for that antibody, 0 = the standard (lower) regimen or a placebo arm.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (standard-dose regimen: erenumab 70 mg monthly, fremanezumab 225 mg monthly, galcanezumab 120 mg monthly, eptinezumab 100 mg every 3 months; also 0 on placebo arms).",
      notes = "Nakamura 2026 Eq. 7 D_high, 'a binary indicator taking the value of 1 for the high-dose regimen and 0 for the standard-dose regimen'; Data S1 'IF (GROUP.EQ.2) D_HIGH = 1'. High-dose regimens in the dataset: erenumab 140 mg monthly, fremanezumab 675 mg every 3 months, galcanezumab 240 mg monthly, eptinezumab 300 mg every 3 months. Only the erenumab and eptinezumab high-dose effects were retained; for fremanezumab and galcanezumab the coefficient is fixed to 0. Study-arm-level semantics as in Chan_2017_ipf_fvc_mbma.R: only two regimens exist per antibody, so the indicator names a regimen rather than binning a continuous dose.",
      source_name = "GROUP (Nakamura 2026 Dataset S1; 1 = standard, 2 = high dose)"
    ),
    MIGRAINE_DAYS_BL = list(
      description = "Arm-mean baseline number of monthly migraine days at randomization.",
      units = "days/month",
      type = "continuous",
      notes = paste(
        "MBMA study-arm-level covariate: the published arm's mean baseline, not an individual patient's. Arm values in Dataset S1 range 6.64-21.0 days/month; Table 1 medians by drug are 8.45 (erenumab), 11.4 (fremanezumab), 9.07 (galcanezumab) and 16.1 (eptinezumab), 9.45 for placebo. The scaling acts on the drug effect only (Data S1 'F=EPB+DEFF*BASED'), so a higher baseline predicts a larger reduction.",
        "Reference as the source reports it: n/a -- power form (MIGRAINE_DAYS_BL / 9.3)^cov_migraine_days_bl_emax; 9.3 is the reference value hard-coded in Data S1 ('BASED = (BASE/9.3)**THETA(5)'), so an arm at 9.3 days/month realises exactly the tabulated Emax."
      ),
      source_name = "BASE (Nakamura 2026 Dataset S1); 'baseline MMD' (Eq. 7, Table 2 row theta_base)"
    ),
    SE_ARM = list(
      description = "Standard error of the arm's mean change from baseline in monthly migraine days at the assessment, reported or derived from the trial publication.",
      units = "days/month",
      type = "continuous",
      notes = paste(
        "Nakamura 2026 Eq. 2 and Data S1 'W = SE; Y = F + W * (EPS(1)+ERRC)'. Dataset S1 SE values range 0.155-0.854 days/month. A property of the published observation, not a patient characteristic; supply it per row when simulating residual variability, or set it to 0 for a typical-value prediction.",
        "Reference as the source reports it: n/a -- continuous, strictly positive; multiplies the residual SD (Eq. 2, Y = F + SE * epsilon)."
      ),
      source_name = "SE (Nakamura 2026 Dataset S1)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Arm-mean age. Screened as a covariate on the drug effect and not retained.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Nakamura 2026 Table S2: linear dOFV +29.8; power -55.4 and exponential -84.9 both rejected as 'Biological implausibility'. Dataset S1 carries the arm-mean age (column AGE).",
      source_name = "AGE (Nakamura 2026 Dataset S1; Table S2 Models 5-7)"
    ),
    BMI = list(
      description = "Arm-mean body mass index. Screened as a covariate on the drug effect and not retained.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Nakamura 2026 Table S2: linear dOFV -0.586 (RSE > 50%); power -77.7 and exponential -83.0 rejected as 'Biological implausibility'. Missing in 8 of 28 studies and imputed with the dataset median for the screen.",
      source_name = "BMI (Nakamura 2026 Dataset S1; Table S2 Models 8-10)"
    ),
    ROUTE_IV = list(
      description = "Intravenous (eptinezumab) versus subcutaneous route of administration. Screened and not retained.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (subcutaneous).",
      notes = "Nakamura 2026 Table S2 Model 15 'IV or SC on Edrug', dOFV -0.001 (near boundary). Route is fully confounded with TRT_EPTINEZUMAB in this dataset.",
      source_name = "'route of administration (intravenous vs. subcutaneous)' (Nakamura 2026 Methods, Covariates; Table S2 Model 15)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 17782L,
    n_studies = 28L,
    n_arms = 73L,
    n_observations = 295L,
    age_range = "arm-mean age 36.8-46.8 years (Dataset S1); Table 1 medians 40.9-42.5 years by drug",
    weight_range = "not reported; arm-mean BMI 21.6-29.6 kg/m^2 where reported (Dataset S1)",
    sex_female_pct = 85.2,
    race_ethnicity = "not tabulated; trials in North America, Europe and Asia, including Japanese, Korean, Chinese and pan-Asian studies (Table S1)",
    disease_state = "adults with episodic or chronic migraine, including trials restricted to patients with 2-4 prior preventive treatment failures and trials with medication-overuse headache",
    baseline_endpoint = "arm-mean baseline monthly migraine days 6.64-21.0; Table 1 medians 9.45 (placebo), 8.45 (erenumab), 11.4 (fremanezumab), 9.07 (galcanezumab), 16.1 (eptinezumab)",
    dose_range = "erenumab 70 or 140 mg SC monthly; fremanezumab 225 mg SC monthly or 675 mg SC every 3 months; galcanezumab 120 mg SC monthly (240 mg loading) or 240 mg SC monthly; eptinezumab 100 or 300 mg IV every 3 months (Table 1, Table S1)",
    regions = "North America, Europe, Asia, the Middle East and Latin America (Table S1)",
    timepoints = "monthly (4-week) assessments to 6 months; one study assessed at months 1 and 3 only",
    notes = paste(
      "MBMA at the study-arm level: each observation is one published arm's",
      "mean change from baseline in monthly migraine days at one monthly",
      "assessment, digitised from the trial publications and weighted by its",
      "reported or derived standard error. Trials were identified by a",
      "PRISMA-guided search of PubMed, the Cochrane Library and",
      "ClinicalTrials.gov to March 2026; paediatric trials, other headache",
      "types and sub-therapeutic dose-finding arms were excluded. Placebo",
      "contributed 28 arms and 7408 participants. Sex is the Table 1 placebo",
      "median female percentage (drug arms 84.2-86.8%). The model predicts",
      "study-arm-mean PLACEBO-CORRECTED responses and is not suitable for",
      "individual-patient simulation, nor for an absolute change in MMD."
    )
  )

  paper_specific_compartments <- c("migraine_dayscfb")

  ini({
    # ================================================================
    # Drug-specific treatment effects at the standard-dose regimen
    # (Nakamura 2026 Eq. 7 E_max,j; Table 2 'E drug, <drug> (day)').
    # Linear scale: all are negative (reductions in MMD), so no log
    # transform. Data S1 THETA(1)-THETA(4), bounded (-28, ., 0).
    # ================================================================
    emax_erenumab <- -1.63
    label("Erenumab 70 mg monthly effect on placebo-corrected change from baseline in monthly migraine days at baseline 9.3 MMD (day/month)") # Table 2 'E drug, Erenumab (day)' = -1.63 (RSE 12.5%)
    emax_fremanezumab <- -1.97
    label("Fremanezumab standard-dose effect on placebo-corrected change from baseline in monthly migraine days at baseline 9.3 MMD (day/month)") # Table 2 'E drug, Fremanezumab (day)' = -1.97 (RSE 17.0%)
    emax_galcanezumab <- -2.05
    label("Galcanezumab standard-dose effect on placebo-corrected change from baseline in monthly migraine days at baseline 9.3 MMD (day/month)") # Table 2 'E drug, Galcanezumab (day)' = -2.05 (RSE 9.3%)
    emax_eptinezumab <- -1.60
    label("Eptinezumab 100 mg every-3-month effect on placebo-corrected change from baseline in monthly migraine days at baseline 9.3 MMD (day/month)") # Table 2 'E drug, Eptinezumab (day)' = -1.60 (RSE 18.1%)

    # ================================================================
    # Additive high-dose regimen effects (Eq. 7 delta_j). Retained for
    # erenumab and eptinezumab only; the fremanezumab and galcanezumab
    # terms are THETA(117) / THETA(118) '0 FIXED' in Data S1.
    # ================================================================
    cov_dose_high_emax_erenumab <- -0.303
    label("Additional effect of erenumab 140 mg monthly over 70 mg on the drug effect (day/month)") # Table 2 'delta ERE (day)' = -0.303 (RSE 45.2%)
    cov_dose_high_emax_fremanezumab <- fixed(0)
    label("Additional effect of fremanezumab 675 mg every 3 months over 225 mg monthly on the drug effect (day/month)") # Data S1 THETA(117) '0 FIXED ; HIGH_FRE'; Table S2 Model 12 not retained
    cov_dose_high_emax_galcanezumab <- fixed(0)
    label("Additional effect of galcanezumab 240 mg monthly over 120 mg monthly on the drug effect (day/month)") # Data S1 THETA(118) '0 FIXED ; HIGH_GAL'; Table S2 Model 13 not retained
    cov_dose_high_emax_eptinezumab <- -0.391
    label("Additional effect of eptinezumab 300 mg over 100 mg every 3 months on the drug effect (day/month)") # Table 2 'delta EPT (day)' = -0.391 (RSE 14.2%)

    # ================================================================
    # Baseline-MMD power exponent on the whole drug effect (Eq. 7;
    # Data S1 'BASED = (BASE/9.3)**THETA(5)').
    # ================================================================
    cov_migraine_days_bl_emax <- 0.512
    label("Power exponent on (MIGRAINE_DAYS_BL / 9.3) scaling the drug effect (unitless)") # Table 2 'theta base' = 0.512 (RSE 33.2%)

    # ================================================================
    # Residual (Eq. 2; Data S1 'Y = F + W * (EPS(1)+ERRC)', W = SE).
    # Two additive components per record, both multiplied by the
    # record's SE_ARM. Table 2 reports them as STANDARD DEVIATIONS: a
    # refit of Dataset S1 gives a weighted residual sum of squares per
    # observation of 0.958 = 0.788^2 + 0.581^2 (the variance reading
    # would need 1.369), and the NONMEM objective function at the Table 2
    # values is -351.95 on the SD reading against Table S2's full-model
    # -351.969 (-335.19 on the variance reading). See the vignette.
    # ================================================================
    addSd <- 0.788
    label("Additive residual SD at unit standard error (sigma); multiplied by SE_ARM per record (unitless)") # Table 2 'sigma' = 0.788 (RSE 16.9%); Data S1 EPS(1)
    addSd_timepoint <- 0.581
    label("Additive time-point-specific residual SD at unit standard error (sigma_corr); multiplied by SE_ARM per record (unitless)") # Table 2 'sigma corr' = 0.581 (RSE 16.9%); Data S1 EPS(2)-EPS(8) SIGMA BLOCK(1) SAME
  })

  model({
    # Study-arm covariates supplied per row:
    #   TRT_ERENUMAB, TRT_FREMANEZUMAB, TRT_GALCANEZUMAB, TRT_EPTINEZUMAB
    #                    -- treatment indicators; all 0 on a placebo arm
    #   DOSE_HIGH        -- 1 for the antibody's high-dose regimen
    #   MIGRAINE_DAYS_BL -- arm-mean baseline monthly migraine days
    #   SE_ARM           -- standard error of the arm-mean observation
    # No ODE states and no dose events: Data S1 is a $PRED model.

    # Nakamura 2026 Eq. 7: (E_max,j + delta_j * D_high) for the arm's drug.
    emax_arm <-
      (emax_erenumab + cov_dose_high_emax_erenumab * DOSE_HIGH) * TRT_ERENUMAB +
      (emax_fremanezumab + cov_dose_high_emax_fremanezumab * DOSE_HIGH) * TRT_FREMANEZUMAB +
      (emax_galcanezumab + cov_dose_high_emax_galcanezumab * DOSE_HIGH) * TRT_GALCANEZUMAB +
      (emax_eptinezumab + cov_dose_high_emax_eptinezumab * DOSE_HIGH) * TRT_EPTINEZUMAB

    # Eq. 7 baseline-MMD power term; 9.3 days/month is the Data S1 reference.
    mmdfactor <- (MIGRAINE_DAYS_BL / 9.3)^cov_migraine_days_bl_emax

    # Data S1 'IF(TIME.EQ.0) DEFF=0; IF(TIME.GT.0) DEFF=E_DRUG': the effect
    # is a step at the first dose, constant over the 6-month window.
    ontrt <- 0
    if (time > 0) ontrt <- 1

    # Data S1 'F=EPB+DEFF*BASED' without the per-trial, per-month placebo
    # nuisance term EPB, which Nakamura 2026 does not tabulate.
    migraine_dayscfb <- ontrt * emax_arm * mmdfactor

    # Eq. 2: both additive components scaled by the record's standard error.
    sdRes <- SE_ARM * sqrt(addSd^2 + addSd_timepoint^2)
    migraine_dayscfb ~ add(sdRes)
  })
}
