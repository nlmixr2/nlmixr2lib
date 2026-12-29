Mao_2013_levodopa_dyskinesia <- function() {
  description <- paste(
    "Proportional-odds (cumulative-logit) population PK/PD model of the",
    "investigator rating of ON/OFF and dyskinesia (1 = off/asleep, 2 = on",
    "without dyskinesia, 3 = on with non-troublesome dyskinesia, 4 = on with",
    "troublesome dyskinesia) after oral levodopa given as extended-release",
    "carbidopa-levodopa capsules (IPX066) or immediate-release",
    "carbidopa-levodopa in advanced Parkinson's disease with motor",
    "fluctuations (Mandema-Stanski method). logit P(rating >= k) =",
    "beta_2 + ... + beta_k + Emax * Ce^gamma / (EC50^gamma + Ce^gamma), with",
    "IIV on beta_3 and on Emax and dCe/dt = keo * (Cp - Ce). The model has no",
    "PK ODE: the observed plasma levodopa concentration CP_LEVODOPA_NGML is a",
    "required time-varying input."
  )
  reference <- paste(
    "Mao Z, Hsu A, Gupta S, Modi NB. Population pharmacodynamics of IPX066:",
    "an oral extended-release capsule formulation of carbidopa-levodopa, and",
    "immediate-release carbidopa-levodopa in patients with advanced",
    "Parkinson's disease. J Clin Pharmacol. 2013;53(5):523-531.",
    "doi:10.1002/jcph.63.",
    "Parameter estimates from Table 2; equations (1), (4) and (5).",
    "Sister models from the same paper:",
    "modellib('Mao_2013_levodopa_tapping'),",
    "modellib('Mao_2013_levodopa_updrs3')."
  )
  vignette <- "Mao_2013_levodopa"

  depends <- c("CP_LEVODOPA_NGML")

  units <- list(
    time = "h",
    dosing = "N/A (PD-only; the plasma levodopa concentration is a required input covariate)",
    concentration = "ng/mL (CP_LEVODOPA_NGML input covariate and the effect compartment); the observation is an ordinal investigator-rating category"
  )

  paper_specific_compartments <- c("onoff_dyskinesia_cat")

  compartmentData <- list(
    effect = list(
      analyte = "levodopa",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CP_LEVODOPA_NGML = list(
      description = "Plasma levodopa concentration driving the effect compartment. Time-varying; supplied per record.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Equation (1): 'ci(t) is the observed plasma LD concentration at time t for the i-th individual'. The source fitted the PD model to the observed levodopa concentrations, not to a PK model; supply measured or separately simulated concentrations, and set 0 before the first dose in a levodopa-free subject.",
      source_name = "ci(t)"
    )
  )

  covariatesDataExcluded <- list(
    FORM_LEVODOPA_ER = list(
      description = "Formulation indicator, IPX066 extended-release capsule versus immediate-release carbidopa-levodopa.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (IR CD-LD)",
      notes = "Examined (Methods, Covariate Model Selection); not in the final model (Table 2).",
      source_name = "treatment (IPX066 or IR CD-LD)"
    ),
    TREATMENT_DAY8 = list(
      description = "Treatment-day indicator, Day 8 (multiple dosing) versus Day 1 (single dose).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Day 1)",
      notes = "Examined (Methods, Covariate Model Selection); not in the final model (Table 2).",
      source_name = "treatment day (Day 1 or Day 8)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 27L,
    n_studies = 1L,
    sex_female_pct = 22,
    race_ethnicity = c(White = 89),
    disease_state = "Advanced idiopathic Parkinson's disease with motor fluctuations on a stable carbidopa-levodopa regimen; 85% at Hoehn and Yahr stage 2 or 3.",
    dose_range = "Open-label randomised two-period crossover: IPX066 (extended-release CD-LD capsules, CD:LD 1:4) approximately every 6 h from a conversion table, and IR CD-LD at the prestudy regimen, 8 days each; mean daily levodopa 3054.4 mg (IPX066) and 816.7 mg (IR CD-LD).",
    regions = "Not stated (multicenter Phase 2 study; Hauser 2011 Mov Disord).",
    notes = "Demographics are reported only briefly ('predominantly male (78%) and white (89%), with 85% at Hoehn and Yahr Stage 2 or 3', Results); the full baseline table is in Hauser et al. 2011 (Mov Disord 26:2246-2252). The investigator staff rated ON/OFF and dyskinesia every 30 min on Day 1 and every hour on Day 8; a sleeping subject was rated 1 (off)."
  )

  ini({
    # The paper models logit P(rating >= k) = beta_2 + ... + beta_k + drug.
    # The library convention is logit P(rating <= m) (logite0 + logitstep...),
    # so every threshold and the drug term change sign:
    #   logit P(rating <= 1) = -beta_2 - drug
    #   logit P(rating <= 2) = -beta_2 - beta_3 - drug
    #   logit P(rating <= 3) = -beta_2 - beta_3 - beta_4 - drug
    # beta_1 = 1 (fixed) is unused because P(rating >= 1) = 1 (Equation 4).
    logite0 <- 3.91; label("Cumulative logit of rating 1 (off) without drug, -beta_2 (unitless)") # Table 2 'beta2' = -3.91 (95% CI -5.16, -2.66); sign flipped
    logitstep1 <- 2.48; label("Threshold increment from rating <= 1 to rating <= 2, -beta_3 (unitless)") # Table 2 'beta3' = -2.48 (-3.61, -1.35); sign flipped
    logitstep2 <- 3.14; label("Threshold increment from rating <= 2 to rating <= 3, -beta_4 (unitless)") # Table 2 'beta4' = -3.14 (-4.29, -1.99); sign flipped

    lemax <- log(7.32); label("Maximum levodopa effect on the logit of a higher rating, Emax (unitless)") # Table 2 'Emax' = 7.32 (5.79, 9.23)
    lec50 <- log(601); label("Effect-site levodopa concentration giving half of Emax, EC50 (ng/mL)") # Table 2 'EC50 (ng/mL)' = 601 (471, 769); Results text prints 604
    lke0 <- log(1.55); label("Effect-compartment equilibration rate constant keo (1/h)") # Table 2 'keo (h-1)' = 1.55 (1.06, 2.28); half-life 0.45 h (Results)
    lhill <- log(2.1); label("Hill coefficient gamma of the sigmoid Emax (unitless)") # Table 2 'gamma' = 2.1 (1.5, 3.0)

    # Table 2 omegas are SDs (Equation 6: 'omega is the square root of the
    # variance'), so variance = omega^2.
    etalogitstep1 ~ 0.9216 # Table 2 'omega (beta3)' = 0.96; additive on beta_3; 0.96^2
    etalemax ~ 0.2704 # Table 2 'omega (log(Emax))' = 0.52; 0.52^2
  })

  model({
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)
    ke0 <- exp(lke0)
    hill <- exp(lhill)

    # Equation (1): biophase driven by the observed plasma levodopa concentration
    d/dt(effect) <- ke0 * (CP_LEVODOPA_NGML - effect)
    ce <- effect
    if (ce < 0) ce <- 0 # a non-integer Hill power of a round-off negative is NaN

    # Equation (4): the IIV on beta_3 enters every threshold from rating 3
    # upward; its sign is immaterial because eta is symmetric about 0.
    step1 <- logitstep1 + etalogitstep1
    drug <- emax * ce^hill / (ec50^hill + ce^hill)
    logit_le1 <- logite0 - drug
    logit_le2 <- logite0 + step1 - drug
    logit_le3 <- logite0 + step1 + logitstep2 - drug
    p_le1 <- expit(logit_le1)
    p_le2 <- expit(logit_le2)
    p_le3 <- expit(logit_le3)

    # Equation (5): category probabilities
    prob_off <- p_le1
    prob_on_nodyskinesia <- p_le2 - p_le1
    prob_on_dyskinesia_nontroublesome <- p_le3 - p_le2
    prob_on_dyskinesia_troublesome <- 1 - p_le3

    # Ordinal endpoint: category 1 = off/asleep, 2 = on without dyskinesia,
    # 3 = on with non-troublesome dyskinesia, 4 = on with troublesome dyskinesia.
    onoff_dyskinesia_cat ~ c(prob_off, prob_on_nodyskinesia, prob_on_dyskinesia_nontroublesome)
  })
}
