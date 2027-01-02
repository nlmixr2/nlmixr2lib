Toyoshima_2021_peficitinib_acr20 <- function() {
  description <- paste(
    "Two-state continuous-time Markov exposure-response model for the",
    "probability of an ACR20 response in Asian adults with rheumatoid",
    "arthritis treated with oral peficitinib or placebo (Toyoshima 2021,",
    "phase 2b RAJ1 and phase 3 RAJ3 / RAJ4). Patients start as",
    "non-responders and move between non-response and response with",
    "log-linear transition rates; the drug effect adds to the log rate into",
    "response and subtracts from the log rate out of it. The drug effect is",
    "a sigmoid Emax function of the individual steady-state AUC(0-24) of",
    "peficitinib with a first-order onset in time. Baseline DAS28-CRP and",
    "baseline total bilirubin lower the half-maximal AUC (power functions).",
    "Between-subject variability on the log rate into response. The state",
    "occupancy is solved as ODEs, so the output is each patient's",
    "probability of being an ACR20 responder."
  )
  reference <- paste(
    "Toyoshima J, Shibata M, Kaibara A, Kaneko Y, Izutsu H, Nishimura T.",
    "Exposure-response modeling of peficitinib efficacy in patients with",
    "rheumatoid arthritis. Pharmacol Res Perspect. 2021;9(3):e00744.",
    "doi:10.1002/prp2.744. The AUC covariate comes from the companion",
    "population PK model (Toyoshima_2021_peficitinib; Br J Clin Pharmacol",
    "2021;87(4):2014-2022, doi:10.1111/bcp.14605)."
  )
  vignette <- "Toyoshima_2021_peficitinib_exposure_response"
  units <- list(
    time = "week",
    dosing = "mg (peficitinib, given to the companion PK model that supplies AUC_PEFICITINIB)",
    concentration = "prob_acr20 (probability of an ACR20 response, 0-1; not a drug concentration)"
  )
  paper_specific_parameters <- c("lk_s_noresp_s_acr20", "lk_s_acr20_s_noresp")

  compartmentData <- list(
    s_noresp = list(
      analyte = "probability of being an ACR20 non-responder",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_acr20 = list(
      analyte = "probability of being an ACR20 responder",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )
  covariateData <- list(
    AUC_PEFICITINIB = list(
      description = "Individual steady-state AUC of peficitinib over the 24 h once-daily dosing interval",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual post hoc AUC24h at steady state from the companion",
        "population PK model (Toyoshima_2021_peficitinib; Methods 'Exposure",
        "parameters'). 0 for placebo. Time-fixed per treatment period; a",
        "placebo patient switched to peficitinib carries the new AUC from",
        "the switch onwards. Mean (SD) 251.9 (43.26), 507.4 (100.0), 1088",
        "(264.6) and 1702 (410.7) ng*h/mL at 25, 50, 100 and 150 mg once",
        "daily (Results 'Exposure parameters')."
      ),
      source_name = "AUC24h"
    ),
    SCORE_DAS28CRP = list(
      description = "Baseline 28-joint Disease Activity Score using C-reactive protein (DAS28-CRP)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-subject baseline value, time-fixed. Power effect on the",
        "half-maximal AUC, centred at 5.3 (Equation 15; the mean baseline",
        "value quoted in Results). Study means 5.28, 5.37 and 5.33 (Table 3)."
      ),
      source_name = "DAS28-CRP at baseline"
    ),
    TBILI = list(
      description = "Baseline total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-subject baseline value, time-fixed. Power effect on the",
        "half-maximal AUC, centred at 10 umol/L (Equation 15; the mean",
        "baseline value quoted in Results). Study means 10.4, 9.82 and 10.5",
        "umol/L (Table 3)."
      ),
      source_name = "total bilirubin at baseline"
    )
  )
  population <- list(
    species = "human",
    n_subjects = 1057L,
    n_studies = 3L,
    age_range = "20-86 years (study means 53-56.7)",
    weight_range = "29.9-117.4 kg (study means 56.7-58.7)",
    sex_female_pct = 74,
    race_ethnicity = c(Asian = 100),
    disease_state = paste(
      "Moderate-to-severe active rheumatoid arthritis: no concomitant DMARD",
      "(RAJ1), inadequate response to DMARDs (RAJ3) or to methotrexate on",
      "background methotrexate (RAJ4)"
    ),
    dose_range = paste(
      "Placebo or peficitinib 25, 50, 100 or 150 mg once daily for 12 weeks",
      "(RAJ1); placebo or 100 or 150 mg once daily for 52 weeks, placebo",
      "switched to 100 or 150 mg at week 12 or 28 (RAJ3, RAJ4)"
    ),
    regions = "Japan, Korea, Taiwan",
    notes = paste(
      "Table 1 and Table 3. 1106 patients dosed (281 + 307 + 518); the ACR20",
      "dataset held 9912 responses from 1057 patients. Patients on",
      "etanercept in RAJ3 were excluded; RAJ4 placebo responses after week",
      "28 were excluded. Fit in NONMEM 7.3 (FOCE with LAPLACIAN)."
    )
  )
  ini({
    # Transition-rate intercepts alpha0 and alpha1 (Equations 1-2) are on the
    # log scale already; the rates are per week (time is weeks, Equation 3).
    lk_s_noresp_s_acr20 <- -3.02; label("Log transition rate non-responder -> responder, placebo, alpha0 (1/week)") # Table 4 'Intercept of lambda01' = -3.02 (RSE 2.7%)
    lk_s_acr20_s_noresp <- -1.41; label("Log transition rate responder -> non-responder, placebo, alpha1 (1/week)") # Table 4 'Intercept of lambda10' = -1.41 (RSE 6.7%)
    lemax <- log(2.56); label("Maximum drug effect DE on the log transition rates (unitless)") # Table 4 'Emax' = 2.56 (RSE 8.6%)
    lauc50 <- log(693); label("Steady-state AUC24h giving half the maximum effect, EX50 (ng*h/mL)") # Table 4 'EX50 (ng.h/mL)' = 693 (RSE 9.0%); Equation 15
    lhill <- log(2.05); label("Hill coefficient of the AUC sigmoid (unitless)") # Table 4 'Hill coefficient' = 2.05 (RSE 22.4%)
    lkonset <- log(0.120); label("Onset rate constant of the drug effect, Keq (1/week)") # Table 4 'Keq' = 0.120 (RSE 10.6%)
    cov_das28crp_auc50 <- -1.09; label("Power exponent of baseline DAS28-CRP (/5.3) on EX50 (unitless)") # Table 4 'Covariate, DAS28-CRP on Emax' = -1.09; Equation 15 places it on EX50
    cov_tbili_auc50 <- -0.445; label("Power exponent of baseline total bilirubin on EX50 (1/10 umol/L)") # Table 4 'Covariate, total bilirubin on Emax' = -0.445; Equation 15 places it on EX50

    # IIV on lambda01, additive on the log-rate scale; Table 4 footnote
    # gives IIV as sqrt(exp(omega^2) - 1) = 239.9%.
    etalk_s_noresp_s_acr20 ~ 1.91 # Table 4 'Random effect of IIV on lambda01' omega^2 = 1.91 (RSE 11.0%)

    # Placeholder: the likelihood is categorical (observed state at each
    # visit given the previous one) and has no residual error.
    addSd_prob_acr20 <- fixed(0.001); label("Placeholder additive residual SD on prob_acr20; not from source (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    # Half-maximal AUC with baseline covariates (Equation 15).
    auc50 <- exp(lauc50) * (SCORE_DAS28CRP / 5.3)^cov_das28crp_auc50 *
      (TBILI / 10)^cov_tbili_auc50
    emax <- exp(lemax)
    hill <- exp(lhill)
    konset <- exp(lkonset)

    # Drug effect: sigmoid Emax of AUC24h with first-order onset in weeks
    # after the first dose (Equation 3).
    de <- emax * AUC_PEFICITINIB^hill / (auc50^hill + AUC_PEFICITINIB^hill) *
      (1 - exp(-konset * t))

    # Transition rates (Equations 1-2), IIV on lambda01 only.
    k_s_noresp_s_acr20 <- exp(lk_s_noresp_s_acr20 + etalk_s_noresp_s_acr20 + de)
    k_s_acr20_s_noresp <- exp(lk_s_acr20_s_noresp - de)

    # State occupancy: every patient is a non-responder at baseline.
    s_noresp(0) <- 1
    d/dt(s_noresp) <- -k_s_noresp_s_acr20 * s_noresp + k_s_acr20_s_noresp * s_acr20
    d/dt(s_acr20) <- k_s_noresp_s_acr20 * s_noresp - k_s_acr20_s_noresp * s_acr20

    prob_acr20 <- s_acr20
    prob_acr20 ~ add(addSd_prob_acr20)
  })
}
