FDA_2009_lamotrigine_seizure <- function() {
  description <- paste(
    "Sequential exposure-response model for natural-log daily total seizure",
    "frequency (ln(seizures/day)) in patients >= 13 years with partial onset",
    "seizures receiving adjunctive lamotrigine extended-release (Lamictal XR)",
    "or placebo (GlaxoSmithKline sponsor's final pooled PKPD model from studies",
    "LAM100034 and LEP103944, N = 264; FDA Clinical Pharmacology/Biopharmaceutics",
    "Review of NDA 022115, review pp. 162-164). Log daily seizure frequency is",
    "the sum of an intercept (-1.17), a linear lamotrigine serum concentration",
    "effect (-0.0452 per ug/mL), a saturable Emax placebo/time effect (-0.833",
    "with T50 = 18.1 days), a study shift for LEP103944 (-1.43), and a linear",
    "contribution of baseline daily seizure frequency (+0.470 per seizure/day),",
    "with additive IIV on intercept and concentration slope and additive",
    "Gaussian residual error (SD = 0.660)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. Lamictal XR (lamotrigine extended-release tablets), NDA 022115",
    "ORIG-1 (GlaxoSmithKline): Clinical Pharmacology/Biopharmaceutics Review",
    "(OCP reviewer V. Tandon; pharmacometrics reviewer J. Gobburu; team",
    "leaders R. Uppoor and Y. Wang), Appendix I Supportive Population PK and",
    "PK-PD Analyses, Exposure-response relationship with seizure frequency",
    "(Table 'Population final PKPD model for Loge(total seizure frequency)",
    "complete population, N=264', review pp. 162-165 / PDF pp. 100-103).",
    "Decision date 2009-05-29.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/022115s000_Lamotrigine_Clinpharm_BPCA.pdf",
    sep = " "
  )
  vignette <- "FDA_2009_lamotrigine"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    CP_LAMOTRIGINE_MGL = list(
      description = "Individual predicted lamotrigine serum concentration on the visit day",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying individual predicted lamotrigine serum concentration on",
        "the visit day in mg/L (numerically identical to ug/mL; review pp.",
        "162-163). Set to 0 for placebo subjects or Day 0 pre-treatment",
        "records. Median maintenance concentration in LAM100034 was ~5 ug/mL",
        "(review p. 166)."
      ),
      source_name = "C"
    ),
    STUDY_LEP103944 = list(
      description = "Study LEP103944 indicator (1 = LEP103944, 0 = LAM100034)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pivotal Phase III study LAM100034)",
      notes = paste(
        "1 = open-label conversion study LEP103944 (shifts log seizure",
        "frequency intercept by -1.43 because patients had lower baseline",
        "seizure frequency), 0 = pivotal Phase III study LAM100034 (review",
        "pp. 162-163, PDF pp. 100-101)."
      ),
      source_name = "LEP103944"
    ),
    SEIZURE_FREQUENCY_BL = list(
      description = "Observed baseline daily seizure frequency",
      units = "seizures/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Untransformed individual pre-treatment daily seizure frequency in",
        "seizures/day. Typical baseline values reported for model predictions",
        "are 0.3 seizures/day in LAM100034 and 0 seizures/day in LEP103944",
        "(review pp. 162-163, PDF pp. 100-101)."
      ),
      source_name = "baseline"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on intercept, placebo/time, and lamotrigine effects; not significant (review pp. 160, 163).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on intercept, placebo/time, and lamotrigine effects; not significant (review pp. 160, 163).",
      source_name = "SEX"
    ),
    CONMED_VPA = list(
      description = "Concomitant valproate therapy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant valproate)",
      notes = "Concomitant AEDs screened on intercept, placebo/time, and lamotrigine slope; not significant (review pp. 160, 163).",
      source_name = "AED"
    ),
    CONMED_EIAED = list(
      description = "Concomitant enzyme-inducing antiepileptic drug therapy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant enzyme-inducing AED)",
      notes = "Concomitant AEDs screened on intercept, placebo/time, and lamotrigine slope; not significant (review pp. 160, 163).",
      source_name = "AED"
    ),
    FORM_LAMOTRIGINE_XR = list(
      description = "Lamotrigine extended-release vs immediate-release formulation",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Lamictal IR)",
      notes = "Formulation/dosing regimen screened on lamotrigine concentration slope; no influence (review pp. 160, 163).",
      source_name = "regimen/formulation"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 264L,
    n_studies = 2L,
    age_range = ">= 13 years (includes 16 adolescents aged 13-18 years in LAM100034: 7 lamotrigine, 9 placebo)",
    disease_state = "Partial onset seizures (epilepsy), adjunctive lamotrigine XR/IR or placebo",
    dose_range = paste(
      "LAM100034: placebo or XR QD maintenance 150-200 mg (VPA), 200-400 mg",
      "(neutral), 400-600 mg (EIAED) over 19 weeks (133 days); LEP103944:",
      "50-1200 mg/day IR BID / XR QD over 5 weeks (35 days)"
    ),
    regions = "Multicenter international (US and non-US including Russian Federation, India, Korea)",
    notes = paste(
      "Complete efficacy PKPD population (N = 264: 144 lamotrigine-treated",
      "subjects from LAM100034 and LEP103944 plus 120 placebo subjects from",
      "LAM100034; review pp. 156, 163). Typical baseline daily seizure",
      "frequency 0.3 seizures/day (LAM100034) and 0 seizures/day (LEP103944)."
    )
  )

  paper_specific_compartments <- c("log_seizure_frequency")

  ini({
    # Fixed effects (review p. 163 / PDF p. 101, Table 'Population final PKPD
    # model for Loge(total seizure frequency) complete population, N=264')
    e0 <- -1.17
    label("Population intercept of natural-log daily seizure frequency for LAM100034; log scale (unitless)") # Review p. 163 (PDF p. 101), row 'theta1 INTERCEPT' = -1.17 (SEE 0.219, 95% CI [-1.599; -0.741])
    slope_drug <- -0.0452
    label("Slope of lamotrigine serum concentration on natural-log daily seizure frequency (mL/ug)") # Review p. 163 (PDF p. 101), row 'theta2 SLOPE LAMOTRIGINE' = -0.0452 (SEE 0.0129, 95% CI [-0.0705; -0.0199])
    emax_placebo <- -0.833
    label("Maximum placebo/time effect on natural-log daily seizure frequency; log scale (unitless)") # Review p. 163 (PDF p. 101), row 'theta3 MAX DAY' = -0.833 (SEE 0.210, 95% CI [-1.245; -0.421])
    lt50max <- log(18.1)
    label("Time to half-maximum placebo/time effect (day)") # Review p. 163 (PDF p. 101), row 'theta4 DAY50' = 18.1 (SEE 8.20, 95% CI [2.028; 34.172])
    cov_study_lep103944_e0 <- -1.43
    label("Shift in natural-log daily seizure frequency intercept for study LEP103944; log scale (unitless)") # Review p. 163 (PDF p. 101), row 'theta5 STUDY ON INTERCEPT' = -1.43 (SEE 0.176, 95% CI [-1.77; -1.09])
    cov_seizure_frequency_bl_e0 <- 0.470
    label("Slope of baseline daily seizure frequency on natural-log daily seizure frequency intercept (day/seizure)") # Review p. 163 (PDF p. 101), row 'theta6 BASELINE ON INT' = 0.470 (SEE 0.114, 95% CI [0.247; 0.693])

    # Inter-individual variability (review p. 163 / PDF p. 101; Description
    # column blank in table; subscript order and p. 165 prose place omega^2_1
    # on intercept and omega^2_2 on lamotrigine slope)
    etae0 ~ 0.649 # Review p. 163 (PDF p. 101), row 'omega^2_1' = 0.649 (SEE 0.101, 95% CI [0.451; 0.847], IIV sd 0.806)
    etaslope_drug ~ 0.00528 # Review p. 163 (PDF p. 101), row 'omega^2_2' = 0.00528 (SEE 0.0032, 95% CI [-0.0010; 0.0116], IIV sd 0.0727)

    # Additive residual error on natural-log daily seizure frequency
    addSd_log_seizure_frequency <- sqrt(0.435)
    label("Additive residual SD on natural-log daily seizure frequency; log scale (unitless)") # Review p. 163 (PDF p. 101), row 'sigma^2_1' = 0.435 (SEE 0.0418, 95% CI [0.353; 0.517], SD 0.660)
  })

  model({
    e0_i <- e0 + etae0
    slope_i <- slope_drug + etaslope_drug
    t50max <- exp(lt50max)

    # Exposure-response equation (review p. 162 / PDF p. 100); t is treatment
    # days since randomisation (nday in source)
    log_seizure_frequency <- e0_i +
      slope_i * CP_LAMOTRIGINE_MGL +
      emax_placebo * t / (t50max + t) +
      cov_study_lep103944_e0 * STUDY_LEP103944 +
      cov_seizure_frequency_bl_e0 * SEIZURE_FREQUENCY_BL

    seizure_frequency <- exp(log_seizure_frequency)

    log_seizure_frequency ~ add(addSd_log_seizure_frequency)
  })
}
