Kowalski_2008_SC75416_painrelief <- function() {
  description <- paste(
    "Logistic-normal (cumulative-logit) pain relief model of SC-75416, a",
    "selective COX-2 inhibitor, and rofecoxib in adults with acute pain after",
    "oral (dental) surgery (Kowalski 2008, Model IA; SC-75416 capsule study).",
    "The 5-point pain relief (PR) score (0 = none to 4 = complete) has",
    "cumulative logits logit P(PR >= m) = sum(beta_1..beta_m) + placebo(t) +",
    "drug(C) + eta, with an asymptotic-exponential placebo-time effect, an",
    "extra shift at the 24-h assessment, and an Emax drug effect shared by",
    "both drugs (common Emax, drug-specific EC50). The drug is supplied as",
    "time-varying plasma concentrations (CP_SC75416_NGML, CP_ROFECOXIB_NGML),",
    "not computed from a PK model. Fitted separately from the dropout model",
    "modellib('Kowalski_2008_SC75416_dropout') (Model IB); the two are used",
    "together to simulate LOCF-imputed pain relief and TOTPAR6.",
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
    dosing = "not applicable (drug enters through plasma concentration covariates)",
    concentration = "ng/mL (covariates CP_SC75416_NGML and CP_ROFECOXIB_NGML; the outputs are PR-score probabilities)"
  )

  covariateData <- list(
    CP_SC75416_NGML = list(
      description = "SC-75416 plasma concentration at the pain relief assessment time",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; 0 for subjects not given SC-75416. Kowalski 2008",
        "equation (4) uses the OBSERVED plasma concentration c_1ij (l = 1).",
        "Figure 2 shows the capsule profiles in dental patients and the",
        "oral-solution profiles in healthy volunteers that the paper used to",
        "predict oral-solution pain relief (median about 5,800-6,900 ng/mL",
        "from 0.5 to 6 h after 60 mg)."
      ),
      source_name = "c_1ij (SC-75416 plasma concentration)"
    ),
    CP_ROFECOXIB_NGML = list(
      description = "Rofecoxib plasma concentration at the pain relief assessment time",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; 0 for subjects not given rofecoxib. Rofecoxib was not",
        "measured in the study, so the paper used predictions from a",
        "one-compartment model with first-order absorption (ka = 0.781 1/h,",
        "CL/F = 4.43 L/h, V/F = 111 L) fitted to mean concentrations after",
        "50 mg rofecoxib (study P021, rofecoxib summary basis of approval)",
        "for c_2ij (Kowalski 2008 Methods, below equation (4))."
      ),
      source_name = "c_2ij (rofecoxib plasma concentration)"
    )
  )

  paper_specific_parameters <- c("pow_time_iiv")

  population <- list(
    species = "human",
    n_subjects = 248L,
    n_studies = 1L,
    disease_state = "Acute pain after oral (dental) surgery",
    dose_range = "Single oral dose of placebo, SC-75416 3, 10 or 60 mg (capsule), or rofecoxib 50 mg",
    regions = "Single centre (country not stated)",
    notes = paste(
      "Study SC-006 (Kowalski 2008 Table 5): parallel-group, placebo- and",
      "rofecoxib-controlled, about 50 patients per arm. PR was assessed at",
      "0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 12 and 24 h; rescue",
      "medication was allowed from 1 h. Demographics are not reported. Fit",
      "by NONMEM V (Laplacian) independently of the dropout model."
    )
  )

  ini({
    # Kowalski 2008 models logit P(PR >= m); the library convention is
    # logit P(PR <= m - 1) = -logit P(PR >= m). Hence logite0 = -beta_1 and
    # logitstep<k> = -beta_(k+1), and the placebo and drug terms enter
    # model() with a negative sign.
    logite0 <- 4.79
    label("Cumulative logit of P(PR <= 0) at time 0 without drug, -beta_1 (unitless)") # Table 1 Model IA: beta_1 = -4.79 (RSE 6.9%), sign-flipped
    logitstep1 <- 2.40
    label("Increment to the cumulative logit of P(PR <= 1), -beta_2 (unitless)") # Table 1 Model IA: beta_2 = -2.40 (RSE 5.4%), sign-flipped
    logitstep2 <- 2.01
    label("Increment to the cumulative logit of P(PR <= 2), -beta_3 (unitless)") # Table 1 Model IA: beta_3 = -2.01 (RSE 6.0%), sign-flipped
    logitstep3 <- 3.28
    label("Increment to the cumulative logit of P(PR <= 3), -beta_4 (unitless)") # Table 1 Model IA: beta_4 = -3.28 (RSE 4.6%), sign-flipped

    logit_placebo <- 7.43
    label("Asymptotic placebo-time shift of logit P(PR >= m), theta_1 (unitless)") # Table 1 Model IA: theta_1 = 7.43 (RSE 4.0%)
    lkplacebo <- log(0.386)
    label("Rate constant of the placebo-time effect, gamma (1/h)") # Table 1 Model IA: gamma = 0.386 1/h (RSE 8.6%)
    logit_placebo_t24 <- 1.55
    label("Additional shift of logit P(PR >= m) at the 24-h assessment, theta_2 (unitless)") # Table 1 Model IA: theta_2 = 1.55 (RSE 25.8%)

    lemax <- log(9.69)
    label("Maximum drug effect on logit P(PR >= m), common to all drugs, Emax (unitless)") # Table 1 Model IA: Emax = 9.69 (RSE 12.9%)
    lec50_sc75416 <- log(5500)
    label("SC-75416 plasma concentration giving half of Emax, EC50 (ng/mL)") # Table 1 Model IA: EC50 SC-75416 = 5500 ng/ml (RSE 25.5%)
    lec50_rofecoxib <- log(284)
    label("Rofecoxib plasma concentration giving half of Emax, EC50 (ng/mL)") # Table 1 Model IA: EC50 rofecoxib = 284 ng/ml (RSE 33.1%)

    # Equation (1) scales the patient random effect by t^chi. Table 1
    # reports no chi, so it is held at 0 (time-constant variance omega^2);
    # see the vignette for the effect of a non-zero value.
    pow_time_iiv <- fixed(0)
    label("Exponent chi of time scaling the logit random effect, eta * t^chi; not reported, held at 0 (unitless)") # Equation (1); not in Table 1 Model IA, so 0
    # Patient random effect on the logit scale, shared by every threshold
    # (equation (1) eta_i, variance omega^2).
    etalogite0 ~ 6.51 # Table 1 Model IA: omega^2 = 6.51 (RSE 16.1%)
  })

  model({
    emax <- exp(lemax)
    ec50_sc75416 <- exp(lec50_sc75416)
    ec50_rofecoxib <- exp(lec50_rofecoxib)
    kplacebo <- exp(lkplacebo)

    # Equation (2): placebo-time effect; I(t = 24) applied from the 24-h
    # assessment on (the last assessment of the study).
    ind_t24 <- 0
    if (t >= 24) {
      ind_t24 <- 1
    }
    placebo <- logit_placebo * (1 - exp(-kplacebo * t)) + logit_placebo_t24 * ind_t24

    # Equation (4): Emax drug effect with a common Emax and drug-specific
    # EC50. Each patient received one drug; the potency-scaled sum
    # reduces exactly to equation (4) for a single drug.
    conc_scaled <- CP_SC75416_NGML / ec50_sc75416 + CP_ROFECOXIB_NGML / ec50_rofecoxib
    drug <- emax * conc_scaled / (1 + conc_scaled)

    # Equation (1), written as logit P(PR <= 0).
    # The random effect is kept on its own mu-referenced line and then
    # scaled by t^chi (equation (1)); with chi = 0 the factor is 1 at every
    # time, including t = 0.
    logite0_i <- logite0 + etalogite0
    lp <- logite0 + (logite0_i - logite0) * t^pow_time_iiv - placebo - drug
    pcum0 <- expit(lp)
    pcum1 <- expit(lp + logitstep1)
    pcum2 <- expit(lp + logitstep1 + logitstep2)
    pcum3 <- expit(lp + logitstep1 + logitstep2 + logitstep3)
    p0 <- pcum0
    p1 <- pcum1 - pcum0
    p2 <- pcum2 - pcum1
    p3 <- pcum3 - pcum2
    p4 <- 1 - pcum3

    # Expected PR score for the patient (not a quantity the paper reports).
    pr_expected <- p1 + 2 * p2 + 3 * p3 + 4 * p4

    # rxode2 ordinal endpoint: simulated category k is PR score k - 1.
    score ~ c(p0, p1, p2, p3)
  })
}
