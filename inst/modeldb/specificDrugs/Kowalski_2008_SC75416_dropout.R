Kowalski_2008_SC75416_dropout <- function() {
  description <- paste(
    "Dropout (rescue medication) hazard model for adults with acute pain after",
    "oral (dental) surgery, SC-75416 capsule study with placebo and rofecoxib arms (Kowalski 2008, Model IB).",
    "The hazard of taking rescue medication depends on the patient's most",
    "recently observed 5-point pain relief (PR) score m and on time:",
    "lambda(t, m) = lambda_m * (1 + kappa * (t - 1)+), so that the probability",
    "of dropping out over an interval is 1 - exp(-integral of the hazard).",
    "The PR score is supplied as the time-varying covariate SCORE_PAIN_RELIEF.",
    "kappa converged to zero and was constrained to 0, so the hazard is",
    "constant in time for a given PR score. Used with",
    "modellib('Kowalski_2008_SC75416_painrelief') (Model IA).",
    sep = " "
  )
  reference <- paste(
    "Kowalski KG, Olson S, Remmers AE, Hutmacher MM. Modeling and simulation",
    "to support dose selection and clinical development of SC-75416, a",
    "selective COX-2 inhibitor for the treatment of acute and chronic pain.",
    "Clin Pharmacol Ther. 2008;83(6):857-866. doi:10.1038/sj.clpt.6100374.",
    sep = " "
  )
  vignette <- "Kowalski_2008_cox2_dental_pain"
  units <- list(
    time = "h",
    dosing = "not applicable (no dosing events; the driver is the observed pain relief score)",
    concentration = "not applicable (the output sur is the probability of not yet having dropped out)"
  )

  paper_specific_parameters <- c(
    "kappa_drop",
    "llambda_drop_pr0",
    "llambda_drop_pr1",
    "llambda_drop_pr2",
    "llambda_drop_pr3",
    "llambda_drop_pr4"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "dropout (rescue medication) hazard",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    SCORE_PAIN_RELIEF = list(
      description = "Most recently observed pain relief score on the 5-point Likert scale (0 = no pain relief, 4 = complete pain relief)",
      units = "(score)",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Time-varying, carried forward from each PR assessment to the next",
        "(rxode2's default last-observation-carried-forward covariate",
        "interpolation gives exactly that). Selects the baseline hazard",
        "lambda_m of Kowalski 2008 equation (6); the dropout model assumes",
        "that dropout depends only on the current observed PR score and on",
        "time (a random dropout mechanism, Methods). Must be an integer",
        "0-4."
      ),
      source_name = "PR_ij = m"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 248L,
    n_studies = 1L,
    disease_state = "Acute pain after oral (dental) surgery",
    dose_range = "Single oral dose of placebo, SC-75416 3, 10 or 60 mg (capsule), or rofecoxib 50 mg",
    regions = "Single centre (country not stated)",
    notes = paste(
      "Study SC-006 (Kowalski 2008 Table 5), about 50 patients per arm.",
      "Rescue medication was allowed from 1 h after randomisation; the time",
      "of rescue is the dropout time. Fit by NONMEM V (Laplacian)",
      "independently of the pain relief model. Demographics are not reported."
    )
  )

  ini({
    llambda_drop_pr0 <- log(0.834)
    label("Baseline dropout hazard while the last observed PR score is 0, lambda_0 (1/h)") # Table 2 Model IB: lambda_0 = 0.834 (RSE 9.1%)
    llambda_drop_pr1 <- log(0.148)
    label("Baseline dropout hazard while the last observed PR score is 1, lambda_1 (1/h)") # Table 2 Model IB: lambda_1 = 0.148 (RSE 21.6%)
    llambda_drop_pr2 <- log(0.0275)
    label("Baseline dropout hazard while the last observed PR score is 2, lambda_2 (1/h)") # Table 2 Model IB: lambda_2 = 0.0275 (RSE 40.7%)
    llambda_drop_pr3 <- log(0.00419)
    label("Baseline dropout hazard while the last observed PR score is 3, lambda_3 (1/h)") # Table 2 Model IB: lambda_3 = 0.00419 (RSE 70.6%)
    llambda_drop_pr4 <- log(0.00273)
    label("Baseline dropout hazard while the last observed PR score is 4, lambda_4 (1/h)") # Table 2 Model IB: lambda_4 = 0.00273 (RSE 100.0%)

    kappa_drop <- fixed(0)
    label("Linear change of the dropout hazard with time after 1 h, kappa (1/h)") # Table 2 Model IB: kappa = 0 (Results: estimate converged to zero, constrained to 0)

    # Placeholder residual on the survival output so that the model has an
    # endpoint; the source likelihood is a discrete-time survival model.
    addSd <- fixed(0.001)
    label("Placeholder additive residual SD on the dropout-free probability; not from the source (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Equation (6): baseline hazard for the last observed PR score m.
    lambda_drop <- exp(llambda_drop_pr0)
    if (SCORE_PAIN_RELIEF == 1) {
      lambda_drop <- exp(llambda_drop_pr1)
    }
    if (SCORE_PAIN_RELIEF == 2) {
      lambda_drop <- exp(llambda_drop_pr2)
    }
    if (SCORE_PAIN_RELIEF == 3) {
      lambda_drop <- exp(llambda_drop_pr3)
    }
    if (SCORE_PAIN_RELIEF == 4) {
      lambda_drop <- exp(llambda_drop_pr4)
    }

    # (t - 1)+: the time trend starts at 1 h, when rescue medication was
    # first allowed.
    t_after_1h <- 0
    if (t > 1) {
      t_after_1h <- t - 1
    }
    hazard <- lambda_drop * (1 + kappa_drop * t_after_1h)

    # Equation (5): P(drop out in (t_a, t_b]) = 1 - exp(-(cumhaz(t_b) - cumhaz(t_a))).
    cumhaz(0) <- 0
    d/dt(cumhaz) <- hazard
    sur <- exp(-cumhaz)

    sur ~ add(addSd)
  })
}
