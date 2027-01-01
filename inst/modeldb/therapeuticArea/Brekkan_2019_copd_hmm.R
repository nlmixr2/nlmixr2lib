Brekkan_2019_copd_hmm <- function() {
  description <- paste(
    "Methodology reference. Bivariate mixed hidden Markov model (MHMM) of a",
    "hypothetical chronic obstructive pulmonary disease (COPD) trial: two latent",
    "discrete-time Markov states, remission (state_exacerbation = 0) and",
    "exacerbation (state_exacerbation = 1), each emitting a correlated pair of",
    "FEV1 (L) and patient-reported outcome (PRO, score) observations from a",
    "bivariate normal distribution (Brekkan 2019, Table 1 reference scenario",
    "and Online Appendix 1 NONMEM code). There is no molecule and no patient",
    "data: the authors chose every value for clinical plausibility and used",
    "the model to simulate and re-estimate a 60-week placebo-controlled trial",
    "with weekly measurements. FEV1 in remission is log-normal around 2 L and",
    "falls by a log-normal decrement of 0.25 L in exacerbation; PRO in",
    "remission is 2.5 (additive IIV) with a fixed 20% placebo decline",
    "(half-life 10 weeks) and rises by 0.5 (additive IIV) in exacerbation.",
    "A subject starts in remission with probability 0.90; on each later record",
    "the chain moves remission -> exacerbation with probability 0.05 (logit",
    "IIV, lowered by a hypothetical drug effect TRT * 1 on the logit scale)",
    "and exacerbation -> remission with probability 0.15. SIMULATION-ONLY: the",
    "latent state is drawn with rxunif() and carried record to record with",
    "lag(), and the correlated FEV1/PRO residuals are drawn with rxnorm(), so",
    "the model simulates trajectories but cannot be used to re-estimate",
    "parameters (the paper's forward-algorithm likelihood marginalises the",
    "hidden state). Every record is one weekly visit: the chain advances once",
    "per record. prob_exacerbation returns the exact marginal probability of",
    "the exacerbation state for the subject's own parameters."
  )

  reference <- paste(
    "Brekkan A, Jonsson S, Karlsson MO, Plan EL. Handling underlying discrete",
    "variables with bivariate mixed hidden Markov models in NONMEM.",
    "J Pharmacokinet Pharmacodyn. 2019;46(6):591-604.",
    "doi:10.1007/s10928-019-09658-z. PMID 31654267; PMCID PMC6868114."
  )

  vignette <- "Brekkan_2019_copd_hmm"

  units <- list(
    time = "week (the chain advances once per record; each record is one weekly visit)",
    dosing = "none (the model consumes no dose events; treatment enters as the TRT indicator)",
    concentration = "FEV1 in L; PRO in score units (hypothetical questionnaire scale mimicking the Asthma Control Questionnaire); state_exacerbation is the latent state 0/1"
  )

  covariateData <- list(
    TRT = list(
      description = "Active-treatment indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo)",
      notes = paste(
        "0 = placebo, 1 = active (hypothetical) drug. Subtracted, times",
        "cov_trt_logitp_remission_exacerbation, from logit(p_remission_exacerbation)",
        "(Eq. 10; Online Appendix 1 'GAMMA(1,2) = ... -TRT*SLOPE'). Constant within",
        "a subject; the simulated trial randomised 250 subjects to each arm."
      ),
      source_name = "TRT"
    )
  )

  paper_specific_parameters <- c(
    "lfev1_remission",
    "ldfev1_exacerbation",
    "pro_remission",
    "dpro_exacerbation",
    "logitp_init_remission",
    "logitp_remission_exacerbation",
    "logitp_exacerbation_remission",
    "cov_trt_logitp_remission_exacerbation",
    "pmax_pro",
    "lthalf_placebo_pro",
    "var_fev1_remission",
    "var_fev1_exacerbation",
    "var_pro_remission",
    "var_pro_exacerbation",
    "rho_fev1_pro_remission",
    "rho_fev1_pro_exacerbation"
  )

  paper_specific_etas <- c(
    "etalfev1_remission",
    "etaldfev1_exacerbation",
    "etapro_remission",
    "etadpro_exacerbation",
    "etalogitp_remission_exacerbation"
  )

  population <- list(
    species = "None (methodology paper; simulated hypothetical COPD patients)",
    n_subjects = 500L,
    n_studies = 1L,
    age_range = "Not applicable (no demographic covariates were simulated)",
    weight_range = "Not applicable",
    sex_female_pct = NA_real_,
    disease_state = "Hypothetical chronic obstructive pulmonary disease with latent remission and exacerbation states",
    dose_range = "Hypothetical drug vs placebo (TRT = 1 / 0); no dose or concentration",
    regions = "Not applicable",
    scope_note = paste(
      "Filed under therapeuticArea/ because the model is a disease model of COPD",
      "with a hypothetical treatment indicator; there is no drug to file it",
      "under specificDrugs/."
    ),
    notes = paste(
      "Simulated design (Methods, Data): a placebo-controlled parallel-arm trial",
      "with 250 subjects on treatment and 250 on placebo, FEV1 and PRO measured",
      "weekly for 60 weeks (an alternative design measured FEV1 monthly). The",
      "Table 1 values are the authors' reference (scenario 1) simulation values,",
      "chosen for clinical plausibility; the paper's other 13 scenarios (Table 2)",
      "vary SLP, the transition probabilities, the IIV of p_remission_exacerbation",
      "and the correlation."
    )
  )

  ini({
    # Observed-variable parameters (Table 1; Online Appendix 1 THETA(1)-THETA(4))
    lfev1_remission <- fixed(log(2.00)); label("Log mode of FEV1 in remission (L)") # Table 1 'theta FEV1 R' = 2.00 (printed unit 'L/s')
    ldfev1_exacerbation <- fixed(log(0.25)); label("Log decrement of FEV1 from its remission value in exacerbation (L)") # Table 1 'theta FEV1 E' = 0.25, 'to be subtracted from FEV1 R'
    pro_remission <- fixed(2.50); label("Mode of PRO in remission at time 0 (unitless)") # Table 1 'theta PRO R' = 2.50
    dpro_exacerbation <- fixed(0.5); label("Increment of PRO over its remission value in exacerbation (unitless)") # Table 1 'theta PRO E' = 0.5, 'to be added to PRO R'

    # Placebo effect on PRO (Methods text below Eq. 4; Online Appendix 1 PRO1 line, hard-coded constants)
    pmax_pro <- fixed(0.2); label("Maximum fractional placebo decrease of PRO (fraction)") # Methods 'PE = 0.2'; Appendix 1 '1 - 0.2 * (1-EXP(...))'
    lthalf_placebo_pro <- fixed(log(10)); label("Log half-life of the PRO placebo effect (week)") # Methods 'PHL of 10 weeks'; Appendix 1 'LOG(2)/10*TIME'

    # Hidden-state parameters (Table 1; Eqs. 7, 9, 10; Online Appendix 1 THETA(5)-THETA(8))
    logitp_init_remission <- fixed(logit(0.90)); label("Logit probability of starting in remission (unitless)") # Table 1 'INIT' = 0.90
    logitp_remission_exacerbation <- fixed(logit(0.05)); label("Logit per-record probability of moving from remission to exacerbation on placebo (unitless)") # Table 1 'theta pi RE' = 0.05
    logitp_exacerbation_remission <- fixed(logit(0.15)); label("Logit per-record probability of moving from exacerbation to remission (unitless)") # Table 1 'theta pi ER' = 0.15
    cov_trt_logitp_remission_exacerbation <- fixed(1.00); label("Drug effect subtracted from logit(p_remission_exacerbation) when TRT = 1 (unitless)") # Table 1 'SLP' = 1.00

    # Residual variances and correlations (Table 1 'in both states'; Online Appendix 1
    # estimates one variance per state and variable, THETA(9)-THETA(12), and one
    # correlation per state, THETA(13)-THETA(14))
    var_fev1_remission <- fixed(0.015); label("Residual variance of FEV1 in remission (L^2)") # Table 1 'sigma2 FEV1' = 0.015
    var_fev1_exacerbation <- fixed(0.015); label("Residual variance of FEV1 in exacerbation (L^2)") # Table 1 'sigma2 FEV1' = 0.015
    var_pro_remission <- fixed(0.05); label("Residual variance of PRO in remission (unitless)") # Table 1 'sigma2 PRO' = 0.05
    var_pro_exacerbation <- fixed(0.05); label("Residual variance of PRO in exacerbation (unitless)") # Table 1 'sigma2 PRO' = 0.05
    rho_fev1_pro_remission <- fixed(-0.33); label("Correlation of the FEV1 and PRO residuals in remission (unitless)") # Table 1 'rho R and rho E' = -0.33
    rho_fev1_pro_exacerbation <- fixed(-0.33); label("Correlation of the FEV1 and PRO residuals in exacerbation (unitless)") # Table 1 'rho R and rho E' = -0.33

    # IIV (Table 1 variance parameters; Online Appendix 1 $OMEGA 1-4 and 6)
    etalfev1_remission ~ fixed(0.03) # Table 1 'omega2 FEV1 R' = 0.03
    etaldfev1_exacerbation ~ fixed(0.03) # Table 1 'omega2 FEV1 E' = 0.03
    etapro_remission ~ fixed(0.09) # Table 1 'omega2 PRO R' = 0.09
    etadpro_exacerbation ~ fixed(0.09) # Table 1 'omega2 PRO E' = 0.09
    etalogitp_remission_exacerbation ~ fixed(0.06) # Table 1 'omega2 pi RE' = 0.06
  })

  model({
    # Individual FEV1 in each state (Eqs. 1-2; log-normal mode and decrement)
    fev1_remission <- exp(lfev1_remission + etalfev1_remission)
    fev1_exacerbation <- fev1_remission - exp(ldfev1_exacerbation + etaldfev1_exacerbation)

    # Individual PRO in each state (Eqs. 3-4; additive IIV, placebo decline in both states)
    f_placebo_pro <- 1 - pmax_pro * (1 - exp(-log(2) / exp(lthalf_placebo_pro) * time))
    pro_remission_i <- (pro_remission + etapro_remission) * f_placebo_pro
    pro_exacerbation_i <- pro_remission_i + dpro_exacerbation + etadpro_exacerbation

    # Initial-state and transition probabilities (Eqs. 7, 9, 10)
    p_init_remission <- expit(logitp_init_remission)
    p_remission_exacerbation <- expit(logitp_remission_exacerbation + etalogitp_remission_exacerbation - TRT * cov_trt_logitp_remission_exacerbation)
    p_exacerbation_remission <- expit(logitp_exacerbation_remission)

    # Exact marginal probability of exacerbation at this record for the
    # subject's own parameters (Chapman-Kolmogorov forward step of Eq. 8)
    prob_prev <- lag(prob_exacerbation)
    if (is.na(prob_prev)) {
      prob_exacerbation <- 1 - p_init_remission
    } else {
      prob_exacerbation <- prob_prev * (1 - p_exacerbation_remission) + (1 - prob_prev) * p_remission_exacerbation
    }

    # Latent two-state chain (Eqs. 5, 7, 8): on the first record lag() is NA
    # and the subject starts in remission with probability p_init_remission;
    # on later records one transition is drawn per record.
    u_trans <- rxunif(0, 1)
    state_prev <- lag(state_exacerbation)
    state_exacerbation <- 0
    if (is.na(state_prev)) {
      if (u_trans > p_init_remission) state_exacerbation <- 1
    } else {
      state_exacerbation <- state_prev
      if (state_prev == 0) {
        if (u_trans <= p_remission_exacerbation) state_exacerbation <- 1
      }
      if (state_prev == 1) {
        if (u_trans <= p_exacerbation_remission) state_exacerbation <- 0
      }
    }

    # Bivariate normal emission (Eq. 6): state-specific means, variances and
    # correlation; the PRO residual is built from the FEV1 draw so that
    # cor(FEV1, PRO | state) = rho.
    fev1_pred <- fev1_remission
    pro_pred <- pro_remission_i
    sd_fev1 <- sqrt(var_fev1_remission)
    sd_pro <- sqrt(var_pro_remission)
    rho_fev1_pro <- rho_fev1_pro_remission
    if (state_exacerbation == 1) {
      fev1_pred <- fev1_exacerbation
      pro_pred <- pro_exacerbation_i
      sd_fev1 <- sqrt(var_fev1_exacerbation)
      sd_pro <- sqrt(var_pro_exacerbation)
      rho_fev1_pro <- rho_fev1_pro_exacerbation
    }
    z_fev1 <- rxnorm(0, 1)
    z_pro <- rxnorm(0, 1)
    FEV1 <- fev1_pred + sd_fev1 * z_fev1
    PRO <- pro_pred + sd_pro * (rho_fev1_pro * z_fev1 + sqrt(1 - rho_fev1_pro^2) * z_pro)
  })
}
