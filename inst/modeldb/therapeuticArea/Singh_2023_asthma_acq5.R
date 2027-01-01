Singh_2023_asthma_acq5 <- function() {
  description <- paste(
    "Longitudinal turnover (kin/kout) model of the 5-item Asthma Control",
    "Questionnaire (ACQ-5) score in adults with moderate-to-severe asthma",
    "on regular maintenance fluticasone propionate (FP), fluticasone",
    "propionate/salmeterol (FP/SAL) or budesonide/formoterol (BUD/FOR),",
    "fitted to 1825 patients of studies SAM40027 and SAM40056 (up to 52",
    "weeks). d(ACQ5)/dt = kin - kout * ACQ5 with ACQ5(0) equal to the",
    "observed baseline score, so the score relaxes from its baseline to the",
    "steady state kin/kout (0.505 for a typical patient on FP/SAL, the",
    "reference arm). kin carries fractional-change factors for age (ref 41",
    "years), BMI (ref 26.26 kg/m^2), former and current smoking and",
    "treatment (FP and BUD/FOR relative to FP/SAL); kout carries the two",
    "treatment factors. Correlated log-normal between-subject variability",
    "on kin and kout and an additive residual error. Developed in the",
    "supplementary Appendix of Singh 2023, which gives the NONMEM control",
    "stream and output; the sister time-to-first-exacerbation model is",
    "Singh_2023_asthma_exacerbation. Time in years.",
    sep = " "
  )
  reference <- paste(
    "Singh D, Oosterholt S, Pavord I, Garcia G, Abhijith PG, Della Pasqua O.",
    "Understanding the Clinical Implications of Individual Patient",
    "Characteristics and Treatment Choice on the Risk of Exacerbation in",
    "Asthma Patients with Moderate-Severe Symptoms.",
    "Adv Ther. 2023;40(10):4606-4625. doi:10.1007/s12325-023-02590-2.",
    "Model equations: Electronic Supplementary Material Table S3",
    "(Equations 1-4) and Appendix Equations 9-12; parameter values: Table",
    "S3 / Table S14 and the NONMEM output 'FINAL PARAMETER ESTIMATE'",
    "(supplement pages 47-48); covariate coding: the NONMEM control file",
    "(supplement pages 42-43).",
    sep = " "
  )
  vignette <- "Singh_2023_asthma"

  units <- list(
    time = "year",
    dosing = "(no dose events; each treatment is a regular twice-daily maintenance inhaler regimen identified by its arm indicator)",
    concentration = "(no concentration; the output is the ACQ-5 score, 0-6 points)"
  )

  compartmentData <- list(
    asthma_control_questionnaire_5 = list(
      analyte = "ACQ-5 score",
      units = "(score, 0-6)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    ACQ5_BL = list(
      description = "Observed 5-item Asthma Control Questionnaire score at the baseline visit (0-6; higher = worse control).",
      units = "(score)",
      type = "continuous",
      notes = paste(
        "Initial condition asthma_control_questionnaire_5(0) <- ACQ5_BL (Table S3 Eq. 2; control-stream column BASE inside the closed-form PRED).",
        "Reference as the source reports it: n/a -- initial condition of the ACQ-5 state."
      ),
      source_name = "BASE"
    ),
    AGE = list(
      description = "Age at baseline.",
      units = "years",
      type = "continuous",
      notes = paste(
        "kin factor (1 + 0.00759 * (AGE - 41)) (control stream KINAGEBL).",
        "Reference as the source reports it: 41 years (population median, Table S13)."
      ),
      source_name = "AGEBL"
    ),
    BMI = list(
      description = "Baseline body mass index.",
      units = "kg/m^2",
      type = "continuous",
      notes = paste(
        "kin factor (1 + 0.0121 * (BMI - 26.26)) (control stream KINBMIBL).",
        "Reference as the source reports it: 26.26 kg/m^2."
      ),
      source_name = "BMIBL"
    ),
    SMOKE_FORMER = list(
      description = "1 = former smoker at baseline, 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0; never smoked when SMOKE_CURRENT is also 0",
      notes = "kin factor (1 + 0.271 * SMOKE_FORMER). Control stream SMOKN = 3 -> 1 + THETA(6); THETA(6) = 0.271 is the Table S3 'former smoker' row.",
      source_name = "SMOKN = 3"
    ),
    SMOKE_CURRENT = list(
      description = "1 = current smoker at baseline, 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0; never smoked when SMOKE_FORMER is also 0",
      notes = "kin factor (1 + 0.791 * SMOKE_CURRENT). Control stream SMOKN = 2 -> 1 + THETA(7); THETA(7) = 0.791 is the Table S3 'current smoker' row. The register's paired reference for SMOKE_CURRENT is former smoker (with SMOKE_NEVER); here it is paired with SMOKE_FORMER and the reference is never smoked (SMOKN = 1, 'Most common').",
      source_name = "SMOKN = 2"
    ),
    TRT_FLUTICASONE = list(
      description = "1 = regular maintenance fluticasone propionate (FP) monotherapy, 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0; FP/SAL when TRT_BUDESONIDE_FORMOTEROL is also 0",
      notes = paste(
        "kin factor (1 - 0.200 * TRT_FLUTICASONE) and kout factor",
        "(1 - 0.355 * TRT_FLUTICASONE). Control stream TRTNUM = 19 -> 1 +",
        "THETA(8) on kin and 1 + THETA(10) on kout; TRTNUM = 27 (FP/SAL) is",
        "the reference ('Most common'). Table S3 / S14 label these two rows",
        "'FP/SAL effect relative to FP'; the code, Appendix Eq. 11-12 and the",
        "arm sizes show they are the FP effects relative to FP/SAL (see the",
        "vignette). May change within a subject (step-up to ICS/LABA)."
      ),
      source_name = "TRTNUM = 19"
    ),
    TRT_BUDESONIDE_FORMOTEROL = list(
      description = "1 = regular fixed maintenance budesonide/formoterol (BUD/FOR), 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0; FP/SAL when TRT_FLUTICASONE is also 0",
      notes = "kin factor (1 + 0.777 * TRT_BUDESONIDE_FORMOTEROL) and kout factor (1 + 0.433 * TRT_BUDESONIDE_FORMOTEROL). Control stream TRTNUM = 5 -> 1 + THETA(9) on kin and 1 + THETA(11) on kout, relative to FP/SAL (Table S3 labels them 'relative to FP'; see TRT_FLUTICASONE). May change within a subject.",
      source_name = "TRTNUM = 5"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1825L,
    n_studies = 2L,
    age_range = "18-82 years (mean 42.4, median 41)",
    weight_range = "37-167 kg (mean 76.2)",
    sex_female_pct = 59.8,
    disease_state = paste(
      "Moderate-to-severe asthma; baseline ACQ-5 mean 1.9 (range 0-5.4),",
      "median 1.8 (5th-95th percentile 0.6-3.6); FEV1 mean 78.7 percent",
      "predicted (Table S13)."
    ),
    dose_range = paste(
      "SAM40027: FP or FP/SAL stepped up to 100, 250 or 500 ug FP twice",
      "daily (with 50 ug salmeterol in the combination); SAM40056: FP/SAL",
      "50/250 ug twice daily or BUD/FOR 4.5/160 ug; 52 weeks."
    ),
    regions = "multinational",
    notes = paste(
      "Smoking: never 66.0 percent, former 25.7 percent, current 8.3",
      "percent; BMI mean 27.0 kg/m^2 (Table S13). The two studies were the",
      "only ones of the nine-trial pool with longitudinal ACQ-5; 70 percent",
      "of subjects were used for model building and 30 percent for internal",
      "validation, with SAM40040 and HZA106837 as external validation",
      "(Appendix Methods). NONMEM 7.3, FOCE-I, closed-form $PRED."
    )
  )

  ini({
    # Values: NONMEM output 'FINAL PARAMETER ESTIMATE' (supplement p. 47),
    # identical to Table S3 / S14. Time unit: year (Figure S15, 'Time is
    # shown in years').
    lkin <- log(6.26); label("ACQ-5 zero-order input rate for the reference patient on FP/SAL, in ACQ-5 points per year (1/year)") # Table S3: ACQ-5 kin 6.26 (RSE 5.2%); THETA(1)
    lkout <- log(12.4); label("ACQ-5 first-order removal rate for the reference patient on FP/SAL (1/year)") # Table S3: ACQ-5 kout 12.4 (RSE 3.7%); THETA(2)

    cov_age_kin <- 0.00759; label("Fractional increase in kin per year of age above 41 (1/year)") # Table S3: Age effect 0.00759 (RSE 23.0%); THETA(4)
    cov_bmi_kin <- 0.0121; label("Fractional increase in kin per kg/m^2 of BMI above 26.26 (m^2/kg)") # Table S3: BMI effect 0.0121 (RSE 59.2%); THETA(5)
    cov_smoke_former_kin <- 0.271; label("Fractional increase in kin for former relative to never smokers (unitless)") # Table S3: former smoker 0.271 (RSE 21.6%); THETA(6), SMOKN = 3
    cov_smoke_current_kin <- 0.791; label("Fractional increase in kin for current relative to never smokers (unitless)") # Table S3: current smoker 0.791 (RSE 16.3%); THETA(7), SMOKN = 2
    cov_trt_fluticasone_kin <- -0.2; label("Fractional change in kin on FP relative to FP/SAL (unitless)") # Table S3 row 1 of Treatment (labelled 'FP/SAL effect relative to FP', kin) -0.2 (RSE 29.7%); THETA(8), TRTNUM = 19
    cov_trt_budesonide_formoterol_kin <- 0.777; label("Fractional change in kin on BUD/FOR relative to FP/SAL (unitless)") # Table S3: BUD/FOR effect (kin) 0.777 (RSE 31.2%); THETA(9), TRTNUM = 5
    cov_trt_fluticasone_kout <- -0.355; label("Fractional change in kout on FP relative to FP/SAL (unitless)") # Table S3 row 3 of Treatment (labelled 'FP/SAL effect relative to FP', kout) -0.355 (RSE 13.2%); THETA(10), TRTNUM = 19
    cov_trt_budesonide_formoterol_kout <- 0.433; label("Fractional change in kout on BUD/FOR relative to FP/SAL (unitless)") # Table S3: BUD/FOR effect (kout) 0.433 (RSE 37.9%); THETA(11), TRTNUM = 5

    # $OMEGA BLOCK(2): variances 2.45 and 1.68, covariance 1.76 (NONMEM
    # output OMEGA - COV MATRIX; the CORR matrix gives 0.868). Table S3 / S14
    # label the 1.76 row 'correlation'; it is the covariance.
    etalkin + etalkout ~ c(2.45, 1.76, 1.68) # NONMEM output OMEGA - COV MATRIX (p. 47); Table S3 2.45 / 1.76 / 1.68

    # Y = IPRED + SQRT(THETA(3)**2) * EPS(1) with $SIGMA 1 FIX: additive SD.
    addSd <- 0.479; label("Additive residual error SD, in ACQ-5 points (unitless)") # Table S3: Residual error 0.479 (RSE 2.0%); THETA(3)
  })

  model({
    # Control stream KIN-RELATION / KOUT-RELATION: multiplicative
    # fractional-change factors; FP/SAL and never smoked are the references.
    kin <- exp(lkin + etalkin) *
      (1 + cov_age_kin * (AGE - 41)) *
      (1 + cov_bmi_kin * (BMI - 26.26)) *
      (1 + cov_smoke_former_kin * SMOKE_FORMER) *
      (1 + cov_smoke_current_kin * SMOKE_CURRENT) *
      (1 + cov_trt_fluticasone_kin * TRT_FLUTICASONE) *
      (1 + cov_trt_budesonide_formoterol_kin * TRT_BUDESONIDE_FORMOTEROL)
    kout <- exp(lkout + etalkout) *
      (1 + cov_trt_fluticasone_kout * TRT_FLUTICASONE) *
      (1 + cov_trt_budesonide_formoterol_kout * TRT_BUDESONIDE_FORMOTEROL)

    # Table S3 Eq. 1-2. The control stream fits the closed-form solution
    # BASE * exp(-kout * t) + kin / kout * (1 - exp(-kout * t)); the ODE is
    # the same solution and also allows a mid-course treatment switch.
    asthma_control_questionnaire_5(0) <- ACQ5_BL
    d/dt(asthma_control_questionnaire_5) <- kin - kout * asthma_control_questionnaire_5

    asthma_control_questionnaire_5 ~ add(addSd)
  })
}
