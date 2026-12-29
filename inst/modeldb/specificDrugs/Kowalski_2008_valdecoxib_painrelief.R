Kowalski_2008_valdecoxib_painrelief <- function() {
  description <- paste(
    "Logistic-normal (cumulative-logit) pain relief model of valdecoxib and",
    "ibuprofen in adults with acute pain after oral (dental) surgery, pooled",
    "from six valdecoxib studies (Kowalski 2008, Model IIA). The 5-point pain",
    "relief (PR) score (0 = none to 4 = complete) has cumulative logits",
    "logit P(PR >= m) = sum(beta_1..beta_m) + placebo(t) + drug(C) + eta,",
    "with an asymptotic-exponential placebo-time effect plus a linear term",
    "after tau = 13.2 h, and an Emax drug effect shared by all drugs (common",
    "Emax, drug-specific EC50). Drugs enter as time-varying plasma",
    "concentrations (CP_VALDECOXIB_NGML, CP_IBUPROFEN_NGML). SC-75416 enters",
    "through CP_SC75416_NGML with the EC50 of Model IA, as the paper did for",
    "its clinical trial simulations. Fitted separately from the dropout",
    "model modellib('Kowalski_2008_valdecoxib_dropout') (Model IIB).",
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
    concentration = "ng/mL (covariates CP_VALDECOXIB_NGML, CP_IBUPROFEN_NGML and CP_SC75416_NGML; the outputs are PR-score probabilities)"
  )

  covariateData <- list(
    CP_VALDECOXIB_NGML = list(
      description = "Valdecoxib plasma concentration at the pain relief assessment time",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; 0 for subjects not given valdecoxib. Kowalski 2008",
        "equation (4) uses the OBSERVED plasma concentration c_3ij (l = 3),",
        "measured regardless of rescue medication use. The concentrations",
        "are not reported in the paper."
      ),
      source_name = "c_3ij (valdecoxib plasma concentration)"
    ),
    CP_IBUPROFEN_NGML = list(
      description = "Ibuprofen plasma concentration at the pain relief assessment time",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; 0 for subjects not given ibuprofen. Kowalski 2008",
        "equation (4) uses the OBSERVED plasma concentration c_4ij (l = 4)",
        "after 400 mg ibuprofen. The concentrations are not reported in the",
        "paper."
      ),
      source_name = "c_4ij (ibuprofen plasma concentration)"
    ),
    CP_SC75416_NGML = list(
      description = "SC-75416 plasma concentration at the pain relief assessment time",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; 0 for subjects not given SC-75416. Not part of the",
        "Model IIA fit: the paper paired Model IIA/IIB with the SC-75416 EC50",
        "of Model IA and the healthy-volunteer oral-solution profile of",
        "Figure 2 (scaled in proportion to dose) for the TOTPAR6 predictions",
        "of Figure 6 and Tables 3 and 4."
      ),
      source_name = "c_1ij (SC-75416 plasma concentration)"
    )
  )

  paper_specific_parameters <- c(
    "chi_time",
    "ltlag_slope_placebo"
  )

  population <- list(
    species = "human",
    n_subjects = 1433L,
    n_studies = 6L,
    disease_state = "Acute pain after oral (dental) surgery",
    dose_range = "Single oral dose of placebo, valdecoxib 1-200 mg, or ibuprofen 400 mg",
    notes = paste(
      "Six parallel-group, placebo-controlled valdecoxib studies (Kowalski",
      "2008 Table 5): Valde-005 (354 patients), Valde-014 (352), Valde-035",
      "(302), Valde-058 (154), Valde-059 (150) and Valde-064 (121); three",
      "included ibuprofen 400 mg as active control. PR was assessed at 0.25,",
      "0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 16 and 24 h;",
      "rescue medication was allowed from 1 h. Demographics are not",
      "reported. Fit by NONMEM V (Laplacian) independently of the dropout",
      "model."
    )
  )

  ini({
    # Kowalski 2008 models logit P(PR >= m); the library convention is
    # logit P(PR <= m - 1) = -logit P(PR >= m). Hence logite0 = -beta_1 and
    # logitstep<k> = -beta_(k+1), and the placebo and drug terms enter
    # model() with a negative sign.
    logite0 <- 2.69
    label("Cumulative logit of P(PR <= 0) at time 0 without drug, -beta_1 (unitless)") # Table 1 Model IIA: beta_1 = -2.69 (RSE 4.1%), sign-flipped
    logitstep1 <- 2.89
    label("Increment to the cumulative logit of P(PR <= 1), -beta_2 (unitless)") # Table 1 Model IIA: beta_2 = -2.89 (RSE 1.7%), sign-flipped
    logitstep2 <- 1.49
    label("Increment to the cumulative logit of P(PR <= 2), -beta_3 (unitless)") # Table 1 Model IIA: beta_3 = -1.49 (RSE 2.0%), sign-flipped
    logitstep3 <- 3.39
    label("Increment to the cumulative logit of P(PR <= 3), -beta_4 (unitless)") # Table 1 Model IIA: beta_4 = -3.39 (RSE 1.5%), sign-flipped

    logit_placebo <- 4.31
    label("Asymptotic placebo-time shift of logit P(PR >= m), theta_1 (unitless)") # Table 1 Model IIA: theta_1 = 4.31 (RSE 3.5%)
    lkplacebo <- log(0.579)
    label("Rate constant of the placebo-time effect, gamma (1/h)") # Table 1 Model IIA: gamma = 0.579 1/h (RSE 6.7%)
    slope_placebo <- 0.143
    label("Linear placebo-time slope of logit P(PR >= m) after tau, theta_3 (1/h)") # Table 1 Model IIA: theta_3 = 0.143 (RSE 15.4%)
    ltlag_slope_placebo <- log(13.2)
    label("Time at which the linear placebo-time term starts, tau (h)") # Table 1 Model IIA: tau = 13.2 h (RSE 9.1%)

    lemax <- log(5.71)
    label("Maximum drug effect on logit P(PR >= m), common to all drugs, Emax (unitless)") # Table 1 Model IIA: Emax = 5.71 (RSE 4.0%)
    lec50_valdecoxib <- log(68.1)
    label("Valdecoxib plasma concentration giving half of Emax, EC50 (ng/mL)") # Table 1 Model IIA: EC50 valdecoxib = 68.1 ng/ml (RSE 8.1%)
    lec50_ibuprofen <- log(6840)
    label("Ibuprofen plasma concentration giving half of Emax, EC50 (ng/mL)") # Table 1 Model IIA: EC50 ibuprofen = 6840 ng/ml (RSE 13.2%)
    lec50_sc75416 <- fixed(log(5500))
    label("SC-75416 plasma concentration giving half of Emax, EC50, taken from Model IA (ng/mL)") # Table 1 Model IA: EC50 SC-75416 = 5500 ng/ml; Results 'Clinical trial simulations' uses it with Model IIA/IIB

    # Equation (1) scales the patient random effect by t^chi. Table 1
    # reports no chi, so it is held at 0 (time-constant variance omega^2);
    # see the vignette for the effect of a non-zero value.
    chi_time <- fixed(0)
    label("Exponent chi of time scaling the logit random effect, eta * t^chi; not reported, held at 0 (unitless)") # Equation (1); not in Table 1 Model IIA, so 0
    # Patient random effect on the logit scale, shared by every threshold
    # (equation (1) eta_i, variance omega^2).
    etalogite0 ~ 6.49 # Table 1 Model IIA: omega^2 = 6.49 (RSE 5.6%)
  })

  model({
    emax <- exp(lemax)
    ec50_valdecoxib <- exp(lec50_valdecoxib)
    ec50_ibuprofen <- exp(lec50_ibuprofen)
    ec50_sc75416 <- exp(lec50_sc75416)
    kplacebo <- exp(lkplacebo)
    tlag_slope_placebo <- exp(ltlag_slope_placebo)

    # Equation (3): placebo-time effect with the linear term (t - tau)+.
    t_after_tau <- 0
    if (t > tlag_slope_placebo) {
      t_after_tau <- t - tlag_slope_placebo
    }
    placebo <- logit_placebo * (1 - exp(-kplacebo * t)) + slope_placebo * t_after_tau

    # Equation (4): Emax drug effect with a common Emax and drug-specific
    # EC50. Each patient received one drug; the potency-scaled sum
    # reduces exactly to equation (4) for a single drug.
    conc_scaled <- CP_VALDECOXIB_NGML / ec50_valdecoxib +
      CP_IBUPROFEN_NGML / ec50_ibuprofen +
      CP_SC75416_NGML / ec50_sc75416
    drug <- emax * conc_scaled / (1 + conc_scaled)

    # Equation (1), written as logit P(PR <= 0).
    # The random effect is kept on its own mu-referenced line and then
    # scaled by t^chi (equation (1)); with chi = 0 the factor is 1 at every
    # time, including t = 0.
    logite0_i <- logite0 + etalogite0
    lp <- logite0 + (logite0_i - logite0) * t^chi_time - placebo - drug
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
