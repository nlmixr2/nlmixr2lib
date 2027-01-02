Neve_2024_ziritaxestat <- function() {
  description <- "Disease-progression model of the modified Rodnan skin score (mRSS) in adults with diffuse cutaneous systemic sclerosis receiving ziritaxestat 600 mg once daily or placebo on top of standard of care (NOVESA phase 2a, NONMEM 7.3). The absolute mRSS is the individual predicted baseline (an intercept plus a slope on the observed baseline mRSS) times a monoexponential decline in time toward a plateau: mRSS = (B0 + B1 * SCORE_MRSS) * (1 - Pmax * (1 - exp(-Kp * t)) * (1 + Dmax * TRT_ZIRITAXESTAT)). Pmax is the maximum fractional placebo (standard-of-care) decrease and Dmax the fractional enhancement of that decrease by ziritaxestat, entered as a binary symptomatic treatment effect because no exposure-response relationship could be identified; interindividual variability on Kp only and additive residual error. Time in weeks."
  reference <- "Neve M, Diderichsen PM, Helmer E, de Vries D, Taneja A. Prediction of Disease Progression and Clinical Response in Systemic Sclerosis: Experience From a Proof-of-Concept Trial. ACR Open Rheumatol. 2024;6(8):511-518. doi:10.1002/acr2.11678"
  vignette <- "Neve_2024_ziritaxestat"
  units <- list(
    time = "week",
    dosing = "none (ziritaxestat enters as the binary TRT_ZIRITAXESTAT indicator, not as dose amounts)",
    concentration = "mrss in modified Rodnan skin score points (0-51 scale); NOT a drug concentration"
  )

  covariateData <- list(
    SCORE_MRSS = list(
      description = "Observed baseline modified Rodnan skin score (mRSS) of the subject: 17 body areas each scored 0-3, total 0-51 points.",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject: supply the pre-treatment (NOVESA baseline) value on every record, NOT the time-varying score, which is the model output mrss. Enters linearly and uncentred in the predicted baseline, B0 + B1 * SCORE_MRSS (Supplementary Material 'Equations for models'). The NOVESA baseline mRSS was 27.0 (SD 8.8) in the ziritaxestat arm and 22.5 (SD 6.2) in the placebo arm (Supplementary Table S1); the paper's typical-patient predictions use the arm medians 28.9 and 23.5 (Methods).",
      source_name = "Baseline_obs"
    ),
    TRT_ZIRITAXESTAT = list(
      description = "Ziritaxestat on-treatment indicator: 1 = receiving ziritaxestat 600 mg once daily, 0 = receiving placebo.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo on top of standard of care)",
      notes = "Binary symptomatic treatment effect: multiplies the maximum placebo effect by (1 + Dmax) (Supplementary Material 'Equations for models'; Results 'Disease progression analysis using mRSS'). In the double-blind phase it is the randomised arm; in the open-label extension every subject received ziritaxestat, so a subject randomised to placebo switches to 1 at week 24. Because the effect is symptomatic and multiplies the time course, the switch takes effect immediately on the whole accumulated placebo decline. No dose or exposure enters the model: the paper found no consistent exposure-response relationship at the single 600 mg dose studied.",
      source_name = "treatment effect (ziritaxestat vs placebo)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the stepwise covariate analysis on Kp and the treatment effect and not retained (Methods; Results: 'A stepwise covariate analysis yielded no significant covariate effects')."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened and not retained (Methods; Results)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Methods; Results)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Methods; Results)."
    ),
    FVC_BL = list(
      description = "Baseline forced vital capacity (absolute volume)",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Methods; Results). Documentation only: no canonical exists for an absolute-volume FVC (FVC_PCTPRED is percent predicted), so this name is not registered."
    ),
    T_DIAG_SSC = list(
      description = "Systemic sclerosis disease duration",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Methods; Results). Documentation only, not registered."
    ),
    LPAC182_BL = list(
      description = "Baseline plasma lysophosphatidic acid C18:2",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened and not retained (Methods; Results). Registered canonical; the NOVESA assay units are not given."
    )
  )

  paper_specific_parameters <- c("edrug_ziritaxestat")

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 2L,
    n_observations = 284L,
    age_mean = "49.3 years (SD 15.1)",
    sex_female_pct = 69.7,
    bmi_mean = "25.8 kg/m^2 (SD 4.6)",
    disease_state = "adults with diffuse cutaneous systemic sclerosis on unchanged standard-of-care therapy (background immunosuppressants and/or corticosteroids)",
    disease_duration_mean = "1.9 years (SD 1.5)",
    baseline_mrss_mean = "25.3 points (SD 8.2); 27.0 ziritaxestat, 22.5 placebo",
    dose_range = "ziritaxestat 600 mg orally once daily (n = 21) or placebo (n = 12) for 24 weeks, then ziritaxestat 600 mg once daily in the open-label extension",
    regions = "Belgium, Germany, Italy, Spain, United Kingdom, United States",
    co_medication = "methotrexate and/or mycophenolate mofetil with or without prednisone in 91% of subjects; any systemic corticosteroid at baseline 45.5% (Supplementary Table S1)",
    notes = "NOVESA (NCT03798366) 24-week double-blind phase 2a, randomised 2:1, n = 33, 158 mRSS observations; open-label extension (NCT03976648) n = 31, 126 further observations to week 76 (terminated early). The final model parameters (Supplementary Table S2) were estimated from the double-blind data; the OLE data were used for external validation. Demographics in Supplementary Table S1."
  )

  ini({
    # Supplementary Table S2, column 'Base model - Time effect + treatment
    # effect' (OFV 382.1), which is the final model used for the clinical
    # trial simulations (Results 'CTS'). Values are 'estimate (RSE%)'.

    rbase <- -1.69
    label("Intercept B0 of the predicted baseline mRSS, B0 + B1 * SCORE_MRSS, in mRSS points (unitless)")
    # Table S2 row 'B0 (theta1)' = -1.69 (57.2%).

    cov_score_mrss_rbase <- 1.09
    label("Slope B1 of the predicted baseline mRSS on the observed baseline mRSS (unitless)")
    # Table S2 row 'B1 (theta2)' = 1.09 (3.4%).

    pmax_placebo <- 0.422
    label("Maximum fractional decrease of mRSS from the predicted baseline without ziritaxestat, Pmax (fraction)")
    # Table S2 row 'Pmax (theta3)' = 0.422 (12.8%).

    lkplacebo <- log(0.0334)
    label("Log rate constant of the exponential approach to the maximum effect, Kp; half-maximal effect at log(2)/Kp = 20.8 weeks (1/week)")
    # Table S2 row 'Kp (theta4)' = 0.0334 (9.1%), footnote: 'Estimated on the
    # log scale but reported on actual time scale (weeks-1)'. The printed
    # equation writes exp(Kp), confirming the log-scale estimate.

    edrug_ziritaxestat <- 0.45
    label("Fractional enhancement of the maximum placebo effect by ziritaxestat, Dmax: the plateau decrease is Pmax * (1 + Dmax) (fraction)")
    # Table S2 row 'Dmax (theta5)' = 0.45 (43.5%).

    etalkplacebo ~ log(1 + 0.857^2)
    # Table S2 row 'IIV Kp (omega3)' = 85.7% (RSE 40%, shrinkage 14.5%);
    # Results: 'IIV on Kp was assumed to be lognormally distributed'. The paper
    # does not define its CV, so the exact lognormal CV is assumed.

    addSd <- sqrt(5)
    label("Additive residual error SD, in mRSS points (unitless)")
    # Table S2 row 'Add Res Err (sigma1)' = 5 (22.9%) [shrinkage 9.88%], read
    # as the NONMEM SIGMA VARIANCE (SD = sqrt(5) = 2.24 points). The per-subject
    # SDs implied by the Table 2 clinical-trial-simulation 95% CIs (6.9 and
    # 7.5 points at week 26) are reproduced with this reading and a baseline
    # SD close to the observed 8.2; reading 5 as the SD overshoots them.
  })

  model({
    kplacebo <- exp(lkplacebo + etalkplacebo)

    # Predicted baseline informed by the observed baseline (Supplementary
    # Material 'Equations for models').
    base <- rbase + cov_score_mrss_rbase * SCORE_MRSS

    # Monoexponential decline toward the plateau; the drug effect is binary
    # and symptomatic (multiplies the placebo time course).
    feff <- pmax_placebo * (1 - exp(-kplacebo * time)) * (1 + edrug_ziritaxestat * TRT_ZIRITAXESTAT)

    mrss <- base * (1 - feff)
    mrss ~ add(addSd)
  })
}
