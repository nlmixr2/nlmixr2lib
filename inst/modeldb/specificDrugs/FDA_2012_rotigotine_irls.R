FDA_2012_rotigotine_irls <- function() {
  description <- paste(
    "Exposure-response model for the International Restless Legs Syndrome",
    "Study Group Rating Scale (IRLS) sum score under transdermal rotigotine",
    "or placebo in adults with idiopathic restless legs syndrome (pivotal",
    "trials SP790 and SP792), fitted by the sponsor (Schwarz Biosciences /",
    "UCB; NONMEM VI, FOCEI) and summarised in the FDA Pharmacometrics Review",
    "of the Neupro RLS supplement (NDA 021829 S-001/S-002), Equation 2 and",
    "Table 8. The reduction in IRLS from baseline is the sum of an",
    "exponential placebo onset EP * (1 - exp(-TK * t)) and an Emax function",
    "of the steady-state rotigotine concentration, EV * Css / (C50 + Css).",
    "Baseline IRLS (centred at 25 points) shifts both EP and EV linearly.",
    "Additive between-subject variability on EP and EV, log-normal on TK and",
    "C50, additive residual error. Css is supplied as the CAV column,",
    "computed from the daily patch content and body weight with the",
    "typical CL/F of modellib('FDA_2012_rotigotine_pk') (review Equation 1)",
    "and 0 on placebo. The output irlscfb is the signed change from",
    "baseline (negative = improvement)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. Neupro (rotigotine transdermal system) NDA 021829,",
    "supplements S-001 and S-002 (submissions 035 and 036; restless legs",
    "syndrome), Clinical Pharmacology and Biopharmaceutics Review, Office of",
    "Clinical Pharmacology Pharmacometrics Review (review pp. 99-109),",
    "Equation 1, Equation 2 and Table 8 (sponsor's final exposure-response",
    "model); approval date 2012-04-02.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2012/021829Orig1s001s002.pdf",
    "Exposure metric derived from modellib('FDA_2012_rotigotine_pk')."
  )
  vignette <- "FDA_2012_rotigotine"
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    CAV = list(
      description = "Steady-state (average) rotigotine plasma concentration",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Review Equation 1: Css = Dose / (tau x CL/F) = Dose / (tau x TVCL x",
        "Weight / 78), with Dose the daily total patch content, tau = 24 h",
        "and TVCL = 502 L/h (the typical CL/F of",
        "modellib('FDA_2012_rotigotine_pk'), Table 5). With Dose in mg,",
        "CAV (ng/mL) = 1000 * Dose / (24 * 502 * WT / 78). It is a",
        "typical-value (weight-adjusted) concentration, not an individual",
        "empirical-Bayes prediction. Time-varying: it follows the dose of",
        "the visit, including titration. Set to 0 for placebo."
      ),
      source_name = "Css (c_ss)"
    ),
    IRLS_BL = list(
      description = "Baseline International Restless Legs Syndrome Study Group Rating Scale sum score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Range 0-40 points. Enters centred at 25 points as an additive",
        "shift on EP (0.322 per point) and on EV (theta5 = 0.603 per",
        "point) (Equation 2, Table 8)."
      ),
      source_name = "Baseline (E0)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 962L,
    n_studies = 2L,
    n_observations = 8391L,
    disease_state = "Adults with moderate to severe idiopathic (primary) restless legs syndrome",
    dose_range = paste(
      "Placebo or rotigotine transdermal patch once daily: 0.5, 1, 2 or",
      "3 mg/24 h delivered (1.125, 2.25, 4.5 or 6.75 mg/day total patch",
      "content); 0.5 mg/24 h in SP792 only. 3-week (SP790) or 4-week",
      "(SP792) titration, 6-month maintenance"
    ),
    regions = "Europe (SP790) and United States (SP792)",
    notes = paste(
      "8391 IRLS sum-score records from 962 subjects at the titration and",
      "maintenance visits, taper period excluded (Table 6). Age, sex, body",
      "weight, height, BMI, baseline IRLS and study were tested; only",
      "baseline IRLS was retained (on EP and EV). Pool RS1 arm sizes",
      "(clinical review): placebo 217, 1.125 mg/day 99, 2.25 mg/day 215,",
      "4.5 mg/day 211, 6.75 mg/day 220."
    )
  )

  paper_specific_compartments <- c("irlscfb")

  ini({
    emax <- 9.32
    label("Typical maximum rotigotine (verum) reduction in IRLS at baseline IRLS 25, theta1; IRLS points (unitless)") # Table 8 'theta1' = 9.32 (RSE 3.29%); TVEV = theta1 + theta5 x (E0 - 25)
    cov_irls_bl_emax <- 0.603
    label("Additive change in the verum maximum per point of baseline IRLS above 25, theta5 (unitless)") # Table 8 'theta5' = 0.603 (RSE 8.11%)
    lec50 <- log(0.227)
    label("Steady-state rotigotine concentration giving half the maximum verum effect, C50 (ng/mL)") # Table 8 'C50' = 0.227 (RSE 13.0%)
    pmax <- fixed(9.95)
    label("Typical maximum placebo reduction in IRLS at baseline IRLS 25, EP; IRLS points (unitless)") # Table 8 'EP' = 9.95 + 0.322 x (E0 - 25), RSE '-'
    cov_irls_bl_pmax <- fixed(0.322)
    label("Additive change in the placebo maximum per point of baseline IRLS above 25 (unitless)") # Table 8 'EP' = 9.95 + 0.322 x (E0 - 25), RSE '-'; Equation 2 prints 0.322 as a constant
    lkplacebo <- fixed(log(0.0790))
    label("First-order onset rate constant of the placebo effect, TK (1/day)") # Table 8 'TK' = 0.0790 (footnote a), RSE '-'

    etaemax ~ 1e-06 # Table 8 IIV 'EV' = 0.001 SD (RSE 64900%), additive eta1; variance = 0.001^2
    etalec50 ~ 12.1104 # Table 8 IIV 'C50' = 348% (RSE 22.0%), exponential eta2; omega^2 = 3.48^2
    etapmax ~ 20.8849 # Table 8 IIV 'EP' = 4.57 SD (RSE 12.5%), additive eta3; variance = 4.57^2
    etalkplacebo ~ 1.96 # Table 8 IIV 'TK' = 140% (RSE 9.2%), exponential eta4; omega^2 = 1.40^2

    addSd <- 4.91
    label("Additive residual error on the IRLS change from baseline; IRLS points (unitless)") # Table 8 'Residual error, Additive' = 4.91 SD (RSE 4.56%)
  })

  model({
    # Placebo: EP * (1 - exp(-TK * t)), t in days since the start of
    # treatment (Equation 2).
    pmax_i <- pmax + cov_irls_bl_pmax * (IRLS_BL - 25) + etapmax
    kplacebo <- exp(lkplacebo + etalkplacebo)
    placebo <- pmax_i * (1 - exp(-kplacebo * time))

    # Verum: Emax function of the steady-state concentration (Equation 2).
    emax_i <- emax + cov_irls_bl_emax * (IRLS_BL - 25) + etaemax
    ec50 <- exp(lec50 + etalec50)
    drug <- emax_i * CAV / (ec50 + CAV)

    # Equation 2 models the reduction E(t) = placebo + drug (positive =
    # improvement); irlscfb is the signed change from baseline.
    irlscfb <- -(placebo + drug)
    irls <- IRLS_BL + irlscfb
    irlscfb ~ add(addSd)
  })
}
